// Created for Open CASCADE Technology.
// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include "../BRepSolidSweep/BRepSolidSweep_FiniteTopology.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_RoundedSector.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_RoundedCylinderSector.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_MovingRibbons.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_OrbitIntervals.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_RevolvingMotion.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_TorusPlaneTrim.hxx"
#include "../BRepSolidSweep/BRepSolidSweep_SharpPlaneTrim.hxx"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_Curve.hxx>
#include <Message_ProgressIndicator.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <BRepLib.hxx>
#include <BRepAlgoAPI_Check.hxx>
#include <BRepOffsetAPI_MakeSolidSweep.hxx>
#include <BRep_Builder.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <Geom2d_Line.hxx>
#include <gp_Dir2d.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <ElSLib.hxx>
#include <ElCLib.hxx>
#include <gp_Pnt2d.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <gp_Torus.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Cone.hxx>
#include <GC_MakeSegment.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Shell.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Lin.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <Standard_ConstructionError.hxx>
#include <TopAbs_State.hxx>
#include <TopExp_Explorer.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <optional>

namespace FiniteTopology = BRepSolidSweep::FiniteTopology;

TEST(BRepSolidSweep_OrbitIntervalsTest, OverlapRetainsExteriorSources)
{
  const auto aResult =
    BRepSolidSweep::SweepOrbitIntervals({{5.0, 6.0}, {2.0, 2.5}, {1.0, 4.0}}, 1.0);
  ASSERT_EQ(aResult.size(), 1u);
  EXPECT_DOUBLE_EQ(aResult[0].First, 1.0);
  EXPECT_DOUBLE_EQ(aResult[0].Last, 7.0);
  EXPECT_EQ(aResult[0].FirstSource, 2u);
  EXPECT_EQ(aResult[0].LastSource, 0u);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, ReverseSweepPreservesUncoveredGap)
{
  const auto aResult = BRepSolidSweep::SweepOrbitIntervals({{1.0, 2.0}, {8.0, 9.0}}, -2.0);
  ASSERT_EQ(aResult.size(), 2u);
  EXPECT_DOUBLE_EQ(aResult[0].First, -1.0);
  EXPECT_DOUBLE_EQ(aResult[0].Last, 2.0);
  EXPECT_DOUBLE_EQ(aResult[1].First, 6.0);
  EXPECT_DOUBLE_EQ(aResult[1].Last, 9.0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PointContactCanBeExposedOrBuried)
{
  const auto aResult =
    BRepSolidSweep::SweepOrbitIntervals({{1.0, 3.0}, {2.0, 2.0}, {9.0, 9.0}}, 4.0);
  ASSERT_EQ(aResult.size(), 2u);
  EXPECT_EQ(aResult[0].FirstSource, 0u);
  EXPECT_EQ(aResult[0].LastSource, 0u);
  EXPECT_DOUBLE_EQ(aResult[1].First, 9.0);
  EXPECT_DOUBLE_EQ(aResult[1].Last, 13.0);
  EXPECT_EQ(aResult[1].FirstSource, 2u);
  EXPECT_EQ(aResult[1].LastSource, 2u);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, FiniteContactBandUsesNearestInteriorVisits)
{
  const auto aBand = BRepSolidSweep::FiniteContactBand(
    {{-5.0, -4.0}, {-2.0, -1.5}, {-0.8, -0.8}, {0.7, 0.9}, {0.9, 0.9}, {2.0, 3.0}},
    2.0);
  ASSERT_TRUE(aBand.has_value());
  EXPECT_DOUBLE_EQ(aBand->First, 0.5);
  EXPECT_DOUBLE_EQ(aBand->Last, 0.7);
  const auto aReverse = BRepSolidSweep::FiniteContactBand(
    {{-3.0, -2.0}, {-0.9, -0.7}, {0.8, 0.8}, {1.5, 2.0}, {4.0, 5.0}},
    -2.0);
  ASSERT_TRUE(aReverse.has_value());
  EXPECT_DOUBLE_EQ(aReverse->First, -0.7);
  EXPECT_DOUBLE_EQ(aReverse->Last, -0.5);
  EXPECT_FALSE(BRepSolidSweep::FiniteContactBand({{-1.0, 0.1}}, 2.0));
  EXPECT_FALSE(BRepSolidSweep::FiniteContactBand({{-1.0, -0.5}, {0.6, 1.0}}, 2.0));
  EXPECT_FALSE(BRepSolidSweep::FiniteContactBand({{0.0, 1.0}}, 2.0));
  const auto aContactOnly =
    BRepSolidSweep::FiniteContactBand({{-2.0, -2.0}, {0.0, 0.0}, {2.0, 2.0}}, 2.0);
  ASSERT_TRUE(aContactOnly.has_value());
  EXPECT_DOUBLE_EQ(aContactOnly->First, 0.0);
  EXPECT_DOUBLE_EQ(aContactOnly->Last, 2.0);
  const auto aShortVisit = BRepSolidSweep::FiniteContactBand({{0.4, 0.40000000000001}}, 2.0);
  ASSERT_TRUE(aShortVisit.has_value());
  EXPECT_DOUBLE_EQ(aShortVisit->Last, 0.4);
  EXPECT_THROW(BRepSolidSweep::FiniteContactBand({}, 0.0), Standard_ConstructionError);
  EXPECT_THROW(BRepSolidSweep::FiniteContactBand({{2.0, 1.0}}, 2.0), Standard_ConstructionError);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarScrewOrbitSeparatesCloseCrossingsAndTangency)
{
  const gp_Pnt aPoint(1.0, 0.0, 0.0);
  const gp_Ax1 anAxis(gp::Origin(), gp::DZ());
  const double aPlaneX = 0.999999;
  const auto   anEvents =
    BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint,
                                              anAxis,
                                              0.0,
                                              gp_Pln(gp_Pnt(aPlaneX, 0.0, 0.0), gp::DX()),
                                              -1.0,
                                              1.0);
  ASSERT_EQ(anEvents.Crossings.size(), 2u);
  EXPECT_TRUE(anEvents.Unresolved.empty());
  EXPECT_NEAR(anEvents.Crossings[0].Lag, -std::acos(aPlaneX), 1e-10);
  EXPECT_NEAR(anEvents.Crossings[1].Lag, std::acos(aPlaneX), 1e-10);
  EXPECT_TRUE(anEvents.Crossings[0].Increasing);
  EXPECT_FALSE(anEvents.Crossings[1].Increasing);
  EXPECT_LT(anEvents.Crossings[0].RootBounds.Last, anEvents.Crossings[1].RootBounds.First);

  const auto aTangent = BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint,
                                                                  anAxis,
                                                                  0.0,
                                                                  gp_Pln(aPoint, gp::DX()),
                                                                  -1.0,
                                                                  1.0);
  EXPECT_TRUE(aTangent.Crossings.empty());
  EXPECT_FALSE(aTangent.Unresolved.empty());

  const auto anOutside =
    BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint,
                                              anAxis,
                                              0.0,
                                              gp_Pln(gp_Pnt(1.000001, 0.0, 0.0), gp::DX()),
                                              -1.0,
                                              1.0);
  EXPECT_TRUE(anOutside.Crossings.empty());
  EXPECT_TRUE(anOutside.Unresolved.empty());
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarScrewOrbitKeepsUnwrappedLinearAndCoincidentEvents)
{
  const gp_Pnt aPoint(1.0, 0.0, 1.0);
  const gp_Ax1 anAxis(gp::Origin(), gp::DZ());
  const double aPi      = std::acos(-1.0);
  const auto   anEvents = BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint,
                                                                    anAxis,
                                                                    0.3,
                                                                    gp_Pln(gp::Origin(), gp::DX()),
                                                                    -4.0 * aPi,
                                                                    4.0 * aPi);
  ASSERT_EQ(anEvents.Crossings.size(), 8u);
  EXPECT_TRUE(anEvents.Unresolved.empty());
  for (std::size_t anIndex = 0; anIndex < anEvents.Crossings.size(); ++anIndex)
  {
    EXPECT_NEAR(anEvents.Crossings[anIndex].Lag, (double(anIndex) - 3.5) * aPi, 1e-12);
  }

  const gp_Pln aPlane(gp::Origin(), gp::DZ());
  const auto   aLinear =
    BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint, anAxis, -1.0, aPlane, 0.0, 2.0);
  ASSERT_EQ(aLinear.Crossings.size(), 1u);
  EXPECT_NEAR(aLinear.Crossings.front().Lag, 1.0, 1e-12);
  EXPECT_FALSE(aLinear.Crossings.front().Increasing);
  EXPECT_TRUE(aLinear.Unresolved.empty());

  const auto anEndpoint =
    BRepSolidSweep::IntersectPlanarScrewOrbit(aPoint, anAxis, -1.0, aPlane, 1.0, 2.0);
  EXPECT_TRUE(anEndpoint.Crossings.empty());
  EXPECT_FALSE(anEndpoint.Unresolved.empty());

  const auto aCoincident = BRepSolidSweep::IntersectPlanarScrewOrbit(gp_Pnt(1.0, 0.0, 0.0),
                                                                     anAxis,
                                                                     0.0,
                                                                     aPlane,
                                                                     -1.0,
                                                                     1.0);
  EXPECT_TRUE(aCoincident.Crossings.empty());
  ASSERT_EQ(aCoincident.Unresolved.size(), 1u);
  EXPECT_DOUBLE_EQ(aCoincident.Unresolved.front().First, -1.0);
  EXPECT_DOUBLE_EQ(aCoincident.Unresolved.front().Last, 1.0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarScrewOrbitClassifiesFiniteFaceAndStrictVisit)
{
  const gp_Pnt aPoint(1.0, 0.0, 0.0);
  const gp_Ax1 anAxis(gp::Origin(), gp::DZ());
  const double aPlaneX = 0.9999;
  const auto aBox = BRepPrimAPI_MakeBox(gp_Pnt(aPlaneX, -0.2, -0.2), gp_Pnt(1.5, 0.2, 0.2)).Solid();
  BRepSolidSweep::OrbitIntersector anOracle(aBox, 1e-7);
  BRepSolidSweep::OrbitTrace       aTrace;
  const auto anInterior = anOracle.Occupied(aPoint, anAxis, 0.0, -1.0, 1.0, true, &aTrace);
  ASSERT_EQ(anInterior.size(), 1u);
  EXPECT_NEAR(anInterior.front().First, -std::acos(aPlaneX), 1e-10);
  EXPECT_NEAR(anInterior.front().Last, std::acos(aPlaneX), 1e-10);
  ASSERT_EQ(aTrace.Hits.Size(), 2);
  EXPECT_TRUE(aTrace.Hits.Value(0).IsolationBounds.has_value());
  EXPECT_TRUE(aTrace.Hits.Value(1).IsolationBounds.has_value());
  EXPECT_TRUE(aTrace.UnresolvedPlanarEvents.IsEmpty());
  EXPECT_TRUE(aTrace.UnresolvedClassification.IsEmpty());
  BRepClass3d_SolidClassifier aDirect(aBox);
  aDirect.Perform(aPoint, 1e-7);
  EXPECT_EQ(aDirect.State(), TopAbs_IN);

  const auto aTrimmedBox =
    BRepPrimAPI_MakeBox(gp_Pnt(aPlaneX, 0.05, -0.2), gp_Pnt(1.5, 0.1, 0.2)).Solid();
  BRepSolidSweep::OrbitIntersector aTrimmedOracle(aTrimmedBox, 1e-7);
  EXPECT_TRUE(aTrimmedOracle.Occupied(aPoint, anAxis, 0.0, -1.0, 1.0, true).empty());

  const auto aTangentBox =
    BRepPrimAPI_MakeBox(gp_Pnt(1.0, -0.2, -0.2), gp_Pnt(1.5, 0.2, 0.2)).Solid();
  BRepSolidSweep::OrbitIntersector aTangentOracle(aTangentBox, 1e-7);
  EXPECT_TRUE(aTangentOracle.Occupied(aPoint, anAxis, 0.0, -1.0, 1.0, true, &aTrace).empty());
  ASSERT_FALSE(aTrace.UnresolvedPlanarEvents.IsEmpty());
  EXPECT_TRUE(std::any_of(aTrace.UnresolvedPlanarEvents.begin(),
                          aTrace.UnresolvedPlanarEvents.end(),
                          [](const auto& theEvent) {
                            return theEvent.second.First <= 0.0 && theEvent.second.Last >= 0.0;
                          }));
}

TEST(BRepSolidSweep_OrbitIntervalsTest, StrictInteriorExcludesStationaryBoundary)
{
  const TopoDS_Solid aBox = BRepPrimAPI_MakeBox(gp_Pnt(0.0, -1.0, -1.0), 2.0, 2.0, 2.0).Solid();
  BRepSolidSweep::OrbitIntersector anIntersector(aBox, 1.0e-7);
  const gp_Ax1                     anAxis(gp::Origin(), gp::DZ());
  const auto aBoundary = anIntersector.Occupied(gp::Origin(), anAxis, 0.0, -1.0, 1.0);
  ASSERT_EQ(aBoundary.size(), 1u);
  BRepSolidSweep::OrbitTrace aTrace;
  EXPECT_TRUE(anIntersector.Occupied(gp::Origin(), anAxis, 0.0, -1.0, 1.0, true, &aTrace).empty());
  EXPECT_FALSE(aTrace.UnresolvedClassification.IsEmpty());
  const auto anInterior =
    anIntersector.Occupied(gp_Pnt(0.5, 0.0, 0.0), anAxis, 0.0, -1.0, 1.0, true);
  ASSERT_EQ(anInterior.size(), 1u);
  EXPECT_DOUBLE_EQ(anInterior[0].First, -1.0);
  EXPECT_DOUBLE_EQ(anInterior[0].Last, 1.0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, CurvedScrewOrbitIsolatesNarrowCylinderVisit)
{
  const gp_Pnt                     aPoint(1.0, 0.0, 0.0);
  const gp_Ax1                     anAxis(gp::Origin(), gp::DZ());
  const double                     aRadius = 0.5001;
  const gp_Ax2                     aFrame(gp_Pnt(1.5, 0.0, -0.5), gp::DZ());
  const auto                       aSolid = BRepPrimAPI_MakeCylinder(aFrame, aRadius, 1.0).Solid();
  const double                     anExpected = std::acos((3.25 - aRadius * aRadius) / 3.0);
  BRepSolidSweep::OrbitIntersector anOracle(aSolid, 1e-7);
  BRepSolidSweep::OrbitTrace       aTrace;
  const auto anInterior = anOracle.Occupied(aPoint, anAxis, 0.03, -1.0, 1.0, true, &aTrace);
  ASSERT_EQ(anInterior.size(), 1u);
  EXPECT_NEAR(anInterior.front().First, -anExpected, 1e-10);
  EXPECT_NEAR(anInterior.front().Last, anExpected, 1e-10);
  ASSERT_EQ(aTrace.Hits.Size(), 2);
  EXPECT_TRUE(aTrace.Hits.Value(0).IsolationBounds.has_value());
  EXPECT_TRUE(aTrace.Hits.Value(1).IsolationBounds.has_value());
  EXPECT_TRUE(aTrace.UnresolvedNonplanarEvents.IsEmpty());
  BRepClass3d_SolidClassifier aDirect(aSolid);
  aDirect.Perform(aPoint, 1e-7);
  EXPECT_EQ(aDirect.State(), TopAbs_IN);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, CurvedScrewOrbitSeparatesConeAndTorusCrossings)
{
  const gp_Pnt  aPoint(1.0, 0.0, 0.0);
  const gp_Ax1  anAxis(gp::Origin(), gp::DZ());
  const gp_Ax3  aFrame(gp_Pnt(1.45, 0.0, 0.0), gp::DZ());
  const gp_Cone aCone(aFrame, 0.2, 0.6);
  const auto    aConeFace =
    BRepBuilderAPI_MakeFace(aCone, 0.0, 2.0 * std::acos(-1.0), -0.2, 0.2).Face();
  const auto aConeEvents = BRepSolidSweep::IntersectCurvedScrewOrbit(aPoint,
                                                                     anAxis,
                                                                     0.0,
                                                                     BRepAdaptor_Surface(aConeFace),
                                                                     -1.0,
                                                                     1.0);
  ASSERT_EQ(aConeEvents.Crossings.size(), 2u);
  EXPECT_TRUE(aConeEvents.Unresolved.empty());
  const double aConeLag = std::acos((1.0 + 1.45 * 1.45 - 0.6 * 0.6) / 2.9);
  EXPECT_NEAR(aConeEvents.Crossings[0].Lag, -aConeLag, 1e-10);
  EXPECT_NEAR(aConeEvents.Crossings[1].Lag, aConeLag, 1e-10);

  const gp_Torus aTorus(aFrame, 0.6, 0.1);
  const auto     aTorusFace = BRepBuilderAPI_MakeFace(aTorus).Face();
  const auto     aTorusEvents =
    BRepSolidSweep::IntersectCurvedScrewOrbit(aPoint,
                                              anAxis,
                                              0.0,
                                              BRepAdaptor_Surface(aTorusFace),
                                              -1.0,
                                              1.0);
  ASSERT_EQ(aTorusEvents.Crossings.size(), 4u);
  EXPECT_TRUE(aTorusEvents.Unresolved.empty());
  const double anInnerLag = std::acos((1.0 + 1.45 * 1.45 - 0.5 * 0.5) / 2.9);
  const double anOuterLag = std::acos((1.0 + 1.45 * 1.45 - 0.7 * 0.7) / 2.9);
  EXPECT_NEAR(aTorusEvents.Crossings[0].Lag, -anOuterLag, 1e-10);
  EXPECT_NEAR(aTorusEvents.Crossings[1].Lag, -anInnerLag, 1e-10);
  EXPECT_NEAR(aTorusEvents.Crossings[2].Lag, anInnerLag, 1e-10);
  EXPECT_NEAR(aTorusEvents.Crossings[3].Lag, anOuterLag, 1e-10);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, CurvedScrewOrbitClassifiesResolvedPeriodicFaceChart)
{
  const double   aPi = std::acos(-1.0);
  const gp_Torus aTorus(gp_Ax3(gp::Origin(), gp::DZ()), 3.0, 0.1);
  const auto aFace = BRepBuilderAPI_MakeFace(aTorus, 0.0, 2.0 * aPi, 1.5 * aPi, 2.0 * aPi).Face();
  const BRepAdaptor_Surface aSurface(aFace);
  gp_Pnt2d                  anOutside(2.0, 1.169);
  EXPECT_EQ(BRepSolidSweep::ClassifyOrbitFace(aFace, aSurface, 1e-7, anOutside), TopAbs_OUT);
  gp_Pnt2d anInside(2.0, 5.069 - 2.0 * aPi);
  EXPECT_EQ(BRepSolidSweep::ClassifyOrbitFace(aFace, aSurface, 1e-7, anInside), TopAbs_IN);
  EXPECT_NEAR(anInside.Y(), 5.069, 1e-12);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, OrbitClassificationDistinguishesUnresolvedContact)
{
  const gp_Ax1 anAxis(gp::Origin(), gp::DZ());
  const gp_Pnt aPoint(1.0, 0.0, 0.0);
  const auto   aSolid = BRepPrimAPI_MakeBox(gp_Pnt(1.0, -0.2, -0.2), gp_Pnt(1.5, 0.2, 0.2)).Solid();
  BRepSolidSweep::OrbitIntersector anOracle(aSolid, 1e-7);
  BRepSolidSweep::OrbitTrace       aTrace;
  using State = BRepSolidSweep::OrbitOccupancyState;
  EXPECT_EQ(anOracle.Classify(aPoint, anAxis, 0.0, -1.0, 1.0, aTrace), State::Indeterminate);
  EXPECT_EQ(anOracle.Classify(gp_Pnt(0.9, 0.0, 0.0), anAxis, 0.0, -1.0, 1.0, aTrace),
            State::Exterior);
  EXPECT_EQ(anOracle.Classify(gp_Pnt(1.1, 0.0, 0.0), anAxis, 0.0, -1.0, 1.0, aTrace),
            State::Interior);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, OrbitKeyContractionDistinguishesNearbyRoots)
{
  using namespace BRepSolidSweep::OrbitSupportIsolation;
  const double aGap = 1.0e-8;
  // F(u, v) = (u^2 - gap^2, v). Each small box around one root
  // contracts, while a box containing both roots cannot certify uniqueness.
  const std::array<Interval, 2> anError{Interval(), Interval()};
  const auto                    aJacobian = [](Interval theU) {
    return std::array<std::array<Interval, 2>, 2>{
      {{Interval(2.0) * theU, Interval()}, {Interval(), Interval(1.0)}}};
  };
  const Interval aV(-aGap, aGap);
  for (double aRoot : {-aGap, aGap})
  {
    const Interval aU(aRoot - 0.1 * aGap, aRoot + 0.1 * aGap);
    EXPECT_TRUE(CertifyRootContraction(aU, aV, aRoot, 0.0, anError, aJacobian(aU)));
  }
  const Interval                aBoth(-2.0 * aGap, 2.0 * aGap);
  const std::array<Interval, 2> aBothError{Interval(-aGap * aGap), Interval()};
  EXPECT_FALSE(CertifyRootContraction(aBoth, aV, 0.0, 0.0, aBothError, aJacobian(aBoth)));
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RoundedSectorReadsSharedTopology)
{
  const double aPi          = std::acos(-1.0);
  const double aFrontRadius = 2.0, aBackRadius = 2.5;
  const double aLength = 0.9, aBackFillet = 0.05, aFrontFillet = 0.08;
  const auto   aRim = [](double theX, double theRadius, double theFillet, double theV) {
    return gp_Pnt(theX + theFillet * std::cos(theV), theRadius + theFillet * std::sin(theV), 0.0);
  };
  // Solve the common external tangent of the two fillet circles in the profile.
  const double            aDX = aLength - aFrontFillet - aBackFillet;
  const double            aDR = aFrontRadius - aBackRadius;
  const double            aV  = std::atan2(aDR, aDX) + aPi / 2.0
                                + std::asin((aFrontFillet - aBackFillet) / std::hypot(aDX, aDR));
  const gp_Pnt            aBackCap(0.0, aBackRadius, 0.0);
  const gp_Pnt            aFrontCap(aLength, aFrontRadius, 0.0);
  const gp_Pnt            aBackJoin  = aRim(aBackFillet, aBackRadius, aBackFillet, aV);
  const gp_Pnt            aFrontJoin = aRim(aLength - aFrontFillet, aFrontRadius, aFrontFillet, aV);
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(gp::Origin(), aBackCap).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(
              GC_MakeArcOfCircle(aBackCap,
                                 aRim(aBackFillet, aBackRadius, aBackFillet, 0.5 * (aPi + aV)),
                                 aBackJoin)
                .Value())
              .Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aBackJoin, aFrontJoin).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(
              GC_MakeArcOfCircle(aFrontJoin,
                                 aRim(aLength - aFrontFillet, aFrontRadius, aFrontFillet, 0.5 * aV),
                                 aFrontCap)
                .Value())
              .Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aFrontCap, gp_Pnt(aLength, 0.0, 0.0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(aLength, 0.0, 0.0), gp::Origin()).Edge());
  ASSERT_TRUE(aWire.IsDone());
  BRepPrimAPI_MakeRevol aSector(BRepBuilderAPI_MakeFace(aWire.Wire(), true).Face(),
                                gp_Ax1(gp::Origin(), gp::DX()),
                                0.8,
                                true);
  ASSERT_TRUE(aSector.IsDone());
  gp_Trsf aPlacement;
  aPlacement.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1., 2., 3.)), 0.6);
  aPlacement.SetTranslationPart(gp_Vec(1.0, -4.0, 2.0));
  const TopoDS_Shape aPlaced = BRepBuilderAPI_Transform(aSector.Shape(), aPlacement, true).Shape();
  TopExp_Explorer    anIt(aPlaced, TopAbs_SOLID);
  ASSERT_TRUE(anIt.More());
  const auto aDescriptor = BRepSolidSweep::ReadRoundedSector(TopoDS::Solid(anIt.Current()));
  EXPECT_NEAR(aDescriptor.Front.Radius, aFrontRadius, Precision::Confusion());
  EXPECT_NEAR(aDescriptor.Back.Radius, aBackRadius, Precision::Confusion());
  EXPECT_LT(aDescriptor.Back.Center.Distance(gp::Origin().Transformed(aPlacement)),
            Precision::Confusion());
  EXPECT_LT(aDescriptor.Front.Center.Distance(gp_Pnt(aLength, 0., 0.).Transformed(aPlacement)),
            Precision::Confusion());
  EXPECT_THROW(BRepSolidSweep::ReadRoundedSector(BRepPrimAPI_MakeBox(1., 2., 3.).Solid()),
               Standard_ConstructionError);
}

namespace
{
TopoDS_Solid makeObliqueRoundedSector(gp_Trsf& thePlacement)
{
  // Rounded frustum sector and exact screw placement of a folded planar cap.
  const double aPi    = std::acos(-1.0);
  const double aBack  = 2.996;
  const double aFront = 2.7096342664819448;
  const auto   aRim   = [](double theX, double theR, double theCorner, double theAngle) {
    return gp_Pnt(theX + theCorner * std::cos(theAngle),
                  theR + theCorner * std::sin(theAngle),
                  0.0);
  };
  const gp_Pnt            aBackPlane(0.0, aBack, 0.0);
  const gp_Pnt            aBackJoin  = aRim(0.004, aBack, 0.004, aPi / 3.0);
  const gp_Pnt            aFrontJoin = aRim(0.492, aFront, 0.008, aPi / 3.0);
  const gp_Pnt            aFrontPlane(0.5, aFront, 0.0);
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(gp::Origin(), aBackPlane).Edge());
  aWire.Add(
    BRepBuilderAPI_MakeEdge(
      GC_MakeArcOfCircle(aBackPlane, aRim(0.004, aBack, 0.004, 2.0 * aPi / 3.0), aBackJoin).Value())
      .Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aBackJoin, aFrontJoin).Edge());
  aWire.Add(
    BRepBuilderAPI_MakeEdge(
      GC_MakeArcOfCircle(aFrontJoin, aRim(0.492, aFront, 0.008, aPi / 6.0), aFrontPlane).Value())
      .Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aFrontPlane, gp_Pnt(0.5, 0.0, 0.0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0.5, 0.0, 0.0), gp::Origin()).Edge());
  if (!(aWire.IsDone()))
  {
    throw Standard_ConstructionError("Could not construct oblique rounded sector fixture");
  }
  BRepPrimAPI_MakeRevol aSector(BRepBuilderAPI_MakeFace(aWire.Wire(), true).Face(),
                                gp_Ax1(gp::Origin(), gp::DX()),
                                0.5560373448622036,
                                true);
  if (!(aSector.IsDone()))
  {
    throw Standard_ConstructionError("Could not construct oblique rounded sector fixture");
  }
  gp_Trsf aStart;
  aStart.SetRotation(gp_Ax1(gp::Origin(), gp::DX()), 0.07652811280175946);
  const gp_Pnt aBase(-0.60255619697036633, 2.0356984177067137, -2.0895493800196627);
  const gp_Dir aSpindle(-0.51503807491005427, 0.42238133763397023, 0.74587518192488711);
  const gp_Dir aRadial(0.0, -0.87016289738763375, 0.49276417484427426);
  const gp_Dir aThird     = aSpindle.Crossed(aRadial);
  gp_Trsf&     aPlacement = thePlacement;
  aPlacement.SetValues(aSpindle.X(),
                       aRadial.X(),
                       aThird.X(),
                       aBase.X(),
                       aSpindle.Y(),
                       aRadial.Y(),
                       aThird.Y(),
                       aBase.Y(),
                       aSpindle.Z(),
                       aRadial.Z(),
                       aThird.Z(),
                       aBase.Z());
  const TopoDS_Shape aPlaced =
    BRepBuilderAPI_Transform(aSector.Shape(), aPlacement * aStart, true).Shape();
  TopExp_Explorer anIt(aPlaced, TopAbs_SOLID);
  if (!(anIt.More()))
  {
    throw Standard_ConstructionError("Could not construct oblique rounded sector fixture");
  }
  const TopoDS_Solid aSource = TopoDS::Solid(anIt.Current());
  if (!(BRepCheck_Analyzer(aSource).IsValid()))
  {
    throw Standard_ConstructionError("Could not construct oblique rounded sector fixture");
  }
  return aSource;
}
} // namespace

TEST(BRepSolidSweep_OrbitIntervalsTest, RoundedSectorFindsFrontEvents)
{
  gp_Trsf            aPlacement;
  const TopoDS_Solid aSource = makeObliqueRoundedSector(aPlacement);
  const auto         aSector = BRepSolidSweep::ReadRoundedSector(aSource);
  const gp_Ax1       anAxis(gp::Origin(), gp::DX());
  const double       anAngle = 3.1869734859267345;
  const double       aRise   = 1.38 / anAngle;
  const auto         aChords =
    BRepSolidSweep::PlanarContact(aSector.FrontCap,
                                  BRepSolidSweep::ContactVelocity::Screw(anAxis, aRise));
  ASSERT_EQ(aChords.size(), 1u);
  const BRepAdaptor_Curve aCurve(aChords.front());
  const gp_Pnt            aFirst  = aCurve.Value(aCurve.FirstParameter());
  const gp_Pnt            aLast   = aCurve.Value(aCurve.LastParameter());
  const double            aRimLag = BRepSolidSweep::FindRoundedSectorFrontRim(aSector,
                                                                              aFirst,
                                                                              aLast,
                                                                              anAxis,
                                                                              aRise,
                                                                              anAngle,
                                                                              1.e-7);
  EXPECT_NEAR(aRimLag, 0.4850390072217181, 1.e-8);
  EXPECT_NEAR(BRepSolidSweep::FindRoundedSectorFrontRim(aSector,
                                                        aFirst,
                                                        aLast,
                                                        anAxis,
                                                        aRise,
                                                        2.0 * aRimLag,
                                                        1.e-7),
              aRimLag,
              1.e-8);
  const auto aTangency = BRepSolidSweep::FindRoundedSectorFrontTangency(aSource,
                                                                        aSector,
                                                                        aFirst,
                                                                        aLast,
                                                                        anAxis,
                                                                        aRise,
                                                                        aRimLag,
                                                                        anAngle,
                                                                        1.e-7);
  ASSERT_TRUE(aTangency.has_value());
  EXPECT_NEAR(aTangency->Lag, 0.4865546306, 1.e-7);
  EXPECT_NEAR(aTangency->Root.TemporalDerivative, 0., 1.e-6);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RoundedSectorFindsBackPlaneEvents)
{
  gp_Trsf            aPlacement;
  const TopoDS_Solid aSource = makeObliqueRoundedSector(aPlacement);
  const auto         aSector = BRepSolidSweep::ReadRoundedSector(aSource);
  const gp_Ax1       anAxis(gp::Origin(), gp::DX());
  const double       anAngle   = 3.1869734859267345;
  const double       aRise     = 1.38 / anAngle;
  const auto         aVelocity = BRepSolidSweep::ContactVelocity::Screw(anAxis, aRise);
  const gp_Torus     aTorus    = BRepAdaptor_Surface(aSector.BackTorus).Torus();
  const auto&        aDomain   = aSector.BackDomain;
  const double       aLowV     = BRepSolidSweep::RoundedSectorTorusSideContact(aSector.BackTorus,
                                                                               aDomain,
                                                                               aVelocity,
                                                                               aDomain.U0);
  const double       aHighV    = BRepSolidSweep::RoundedSectorTorusSideContact(aSector.BackTorus,
                                                                               aDomain,
                                                                               aVelocity,
                                                                               aDomain.U1);
  EXPECT_NEAR(aLowV - aDomain.V0, 0.518450222184, 1.e-8);
  EXPECT_NEAR(aHighV - aDomain.V0, 0.250230135699, 1.e-8);
  const gp_Circ aLowCircle =
    ElSLib::TorusUIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), aDomain.U0);
  const gp_Circ aHighCircle =
    ElSLib::TorusUIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), aDomain.U1);
  const BRepSolidSweep::SharpPlaneTrim::CircleGenerator aLowArc(aLowCircle, aDomain.V0, aLowV),
    aHighArc(aHighCircle, aDomain.V0, aHighV);
  BRepSolidSweep::OrbitIntersector anOracle(aSource, 1.e-7);
  const auto   aLowVisit  = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                  aSector.BackCap,
                                                                  aLowArc,
                                                                  aDomain.V0,
                                                                  aLowV,
                                                                  anAxis,
                                                                  aRise,
                                                                  anAngle,
                                                                  1.e-7,
                                                                  true);
  const auto   aHighVisit = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                  aSector.BackCap,
                                                                  aHighArc,
                                                                  aDomain.V0,
                                                                  aHighV,
                                                                  anAxis,
                                                                  aRise,
                                                                  anAngle,
                                                                  1.e-7,
                                                                  false);
  const gp_Pln aPlane     = BRepAdaptor_Surface(aSector.BackCap).Plane();
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aLow(aLowArc,
                                                                 aPlane,
                                                                 anAxis,
                                                                 aRise,
                                                                 aLowVisit.First,
                                                                 aLowVisit.Last);
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aHigh(aHighArc,
                                                                  aPlane,
                                                                  anAxis,
                                                                  aRise,
                                                                  aHighVisit.First,
                                                                  aHighVisit.Last);
  EXPECT_NEAR(aLow.Root(aDomain.V0), 1.31907811665, 1.e-8);
  EXPECT_NEAR(aLow.Root(aLowV), 1.32368603528, 1.e-8);
  EXPECT_NEAR(aHigh.Root(aDomain.V0), -1.89411110451, 1.e-8);
  EXPECT_NEAR(aHigh.Root(aHighV), -1.89285108317, 1.e-8);
  const BRepSolidSweep::SharpPlaneTrim::BackTorusGenerator aHighGenerator(aTorus,
                                                                          anAxis,
                                                                          aRise,
                                                                          true);
  const auto aRimVisit = BRepSolidSweep::RoundedSectorPlaneVisit(
    anOracle,
    aSector.BackCap,
    BRepSolidSweep::TorusPlaneTrim::Point(
      aHighGenerator.Evaluate(BRepSolidSweep::TorusPlaneTrim::Jet(0.))),
    anAxis,
    aRise,
    anAngle,
    1.e-7,
    false);
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aRim(aHighGenerator,
                                                                 aPlane,
                                                                 anAxis,
                                                                 aRise,
                                                                 aRimVisit.First,
                                                                 aRimVisit.Last);
  EXPECT_NEAR(aRim.Root(0.), -0.02851085069, 1.e-8);
  const BRepSolidSweep::SharpPlaneTrim::BackTorusGenerator aLowGenerator(aTorus,
                                                                         anAxis,
                                                                         aRise,
                                                                         false);
  const double aLowD = aLowV - aDomain.V0, aConeD = aDomain.V1 - aDomain.V0;
  const double aPad = 4.0 * Precision::Confusion() / aTorus.MinorRadius();
  const BRepSolidSweep::SharpPlaneTrim::LagPlaneBranch
               aLowBranch(aLowGenerator, aPlane, anAxis, aRise, aLowD - aPad, aConeD, false);
  const gp_Pln aSidePlane    = BRepAdaptor_Surface(aSector.HighSide).Plane();
  const auto   aSideDistance = [&](double theLag) {
    const double aD = aLowBranch.Root(theLag);
    using BRepSolidSweep::TorusPlaneTrim::Point;
    using BRepSolidSweep::TorusPlaneTrim::Jet;
    return gp_Vec(aSidePlane.Location(), Point(aLowBranch.Evaluate(Jet(theLag), Jet(aD)).Recontact))
      .Dot(gp_Vec(aSidePlane.Axis().Direction()));
  };
  double       aJLo = aLow.Root(aLowV), aJHi = std::min(1.99, anAngle);
  const double aJSign = aSideDistance(aJLo);
  ASSERT_LT(aJSign * aSideDistance(aJHi), 0.);
  for (int anIndex = 0; anIndex < 60; ++anIndex)
  {
    const double aMid = 0.5 * (aJLo + aJHi);
    if (aJSign * aSideDistance(aMid) > 0.)
    {
      aJLo = aMid;
    }
    else
    {
      aJHi = aMid;
    }
  }
  const double aJLag = 0.5 * (aJLo + aJHi), aJD = aLowBranch.Root(aJLag);
  EXPECT_NEAR(aJLag, 1.97620802530427, 1.e-8);
  EXPECT_NEAR(aJD, 0.734823835911563, 1.e-8);
  const double aHighArcStart = aHigh.Root(aDomain.V0);
  const double aLagPad       = 0.1 * (aHighArcStart + aJLag);
  const gp_Pnt aHighRim      = ElSLib::Value(aDomain.U1, aDomain.V0, aTorus);
  const gp_Dir aHighRadial(gp_Vec(aSector.Back.Center, aHighRim));
  const BRepSolidSweep::SharpPlaneTrim::RadialTorusBranch aRadialBranch(
    aSector.Back.Center,
    aHighRadial,
    aTorus,
    anAxis,
    aRise,
    std::max(-2.0, -aJLag - aLagPad),
    aHighArcStart + aLagPad);
  EXPECT_NEAR(aRadialBranch.Root(aJD), -aJLag, 1.e-8);
  EXPECT_NEAR(aRadialBranch.Root(0.), -1.971002002048315, 1.e-8);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RoundedSectorBuildsClosedEnvelope)
{
  gp_Trsf                      aPlacement;
  const TopoDS_Solid           aSource = makeObliqueRoundedSector(aPlacement);
  const gp_Ax1                 anAxis(gp::Origin(), gp::DX());
  const double                 anAngle = 3.1869734859267345, aRise = 1.38 / anAngle;
  const double                 aPi = std::acos(-1.0);
  BRepOffsetAPI_MakeSolidSweep aSweep(
    aSource,
    BRepOffsetAPI_MakeSolidSweep::ScrewMotion{anAxis, anAngle, 2.0 * aPi * aRise, 1.e-4});
  aSweep.Build();
  ASSERT_TRUE(aSweep.IsDone());
  const TopoDS_Solid aClosedCutter = aSweep.Solid();
  ASSERT_FALSE(aClosedCutter.IsNull());
  EXPECT_TRUE(BRepCheck_Analyzer(aClosedCutter).IsValid());
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces, anEdges, aVertices;
  TopExp::MapShapes(aClosedCutter, TopAbs_FACE, aFaces);
  TopExp::MapShapes(aClosedCutter, TopAbs_EDGE, anEdges);
  TopExp::MapShapes(aClosedCutter, TopAbs_VERTEX, aVertices);
  EXPECT_EQ(aFaces.Extent(), 24);
  EXPECT_EQ(anEdges.Extent(), 58);
  EXPECT_EQ(aVertices.Extent(), 36);
  BRepClass3d_SolidClassifier      aClassifier(aSource);
  BRepSolidSweep::OrbitIntersector anOracle(aSource, 1.e-7);
  BRepAlgoAPI_Check                aClosedCheck;
  aClosedCheck.SetData(aClosedCutter, false, true);
  aClosedCheck.SetRunParallel(true);
  aClosedCheck.Perform();
  ASSERT_TRUE(aClosedCheck.IsValid());
  GProp_GProps aCutterProperties;
  BRepGProp::VolumeProperties(aClosedCutter, aCutterProperties);
  EXPECT_GT(aCutterProperties.Mass(), 0.);
  BRepClass3d_SolidClassifier aCutterClassifier(aClosedCutter);
  for (double anAxial : {0.05, 0.25, 0.45})
  {
    for (double aRadius : {0.5, 1.5, 2.5, 2.65})
    {
      for (double aPhiFraction : {0.1, 0.5, 0.9})
      {
        const double aPhi      = 0.07652811280175946 + aPhiFraction * 0.5560373448622036;
        const gp_Pnt aInterior = gp_Pnt(anAxial, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi))
                                   .Transformed(aPlacement);
        aClassifier.Perform(aInterior, Precision::Confusion());
        ASSERT_EQ(aClassifier.State(), TopAbs_IN);
        for (double aTime : {0., 0.25 * anAngle, 0.5 * anAngle, 0.75 * anAngle, anAngle})
        {
          const gp_Pnt aMoved = aInterior.Rotated(anAxis, aTime)
                                  .Translated((aTime * aRise) * gp_Vec(anAxis.Direction()));
          aCutterClassifier.Perform(aMoved, Precision::Confusion());
          EXPECT_EQ(aCutterClassifier.State(), TopAbs_IN);
        }
      }
    }
  }
  const TopoDS_Solid aStock =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-0.01, 0., 0.), gp::DX()), 0.25, 3.).Solid();
  BRepAlgoAPI_Common             aStockCommon;
  NCollection_List<TopoDS_Shape> aStockArguments, aCutterTools;
  aStockArguments.Append(aStock);
  aCutterTools.Append(aClosedCutter);
  aStockCommon.SetArguments(aStockArguments);
  aStockCommon.SetTools(aCutterTools);
  aStockCommon.SetNonDestructive(true);
  aStockCommon.SetRunParallel(true);
  aStockCommon.Build();
  ASSERT_TRUE(aStockCommon.IsDone());
  ASSERT_FALSE(aStockCommon.HasErrors());
  ASSERT_TRUE(BRepCheck_Analyzer(aStockCommon.Shape()).IsValid());
  GProp_GProps aCommonProperties;
  BRepGProp::VolumeProperties(aStockCommon.Shape(), aCommonProperties);
  EXPECT_GT(aCommonProperties.Mass(), 0.);
  EXPECT_LT(aCommonProperties.Mass(), 3. * aPi * 0.25 * 0.25);
  BRepClass3d_SolidClassifier aCommonClassifier(aStockCommon.Shape());
  int                         anOccupiedWitnessCount = 0, anExteriorWitnessCount = 0;
  for (double anX : {0.1, 0.5, 1., 1.5, 2., 2.5})
  {
    for (double aRadius : {0.10, 0.20, 0.24})
    {
      for (int anIndex = 0; anIndex < 8; ++anIndex)
      {
        const double aPhi = 2. * aPi * anIndex / 8.;
        const gp_Pnt aPoint(anX, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi));
        const auto   aVisits    = anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, 0., true);
        const bool   isOccupied = !aVisits.empty();
        aCutterClassifier.Perform(aPoint, Precision::Confusion());
        aCommonClassifier.Perform(aPoint, Precision::Confusion());
        EXPECT_EQ(aCutterClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
          << anX << ' ' << aRadius << ' ' << aPhi;
        EXPECT_EQ(aCommonClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
          << anX << ' ' << aRadius << ' ' << aPhi;
        if (isOccupied)
        {
          ++anOccupiedWitnessCount;
        }
        else
        {
          ++anExteriorWitnessCount;
        }
      }
    }
  }
  EXPECT_EQ(anOccupiedWitnessCount, 28);
  EXPECT_EQ(anExteriorWitnessCount, 116);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, SharpRoundedSectorBuildsClosedEnvelope)
{
  // Exact meridian and placement of the captured six-face sector.
  const gp_Pnt aBase(-1.0301103282895869, 2.2190794662069799, -2.134020518355991);
  const gp_Pnt aRoundedCenter(-1.19642210860026, 2.346368016100902, -1.8882361970370876);
  const gp_Dir aSpindle(gp_Vec(aBase, aRoundedCenter));
  const gp_Dir aRadial(0.1724727994072498, -0.82216428299902244, 0.54249334118063619);
  const gp_Dir aThird  = aSpindle.Crossed(aRadial);
  const double aLength = aBase.Distance(aRoundedCenter);
  const double aSpan   = 0.27423211935181957;
  const double aCorner = 0.004, aRoundedRadius = 2.996;
  const gp_Pnt aSharp(0., 2.8164950911762938, 0.);
  const gp_Pnt aJoin(aLength - 1.5 * aCorner, aRoundedRadius + std::sqrt(0.75) * aCorner, 0.);
  const gp_Pnt aRounded(aLength, aRoundedRadius, 0.);
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(gp::Origin(), aSharp).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aSharp, aJoin).Edge());
  // The captured source has the opposite circle axis to the canonical chart.
  const double  aHalfPi = 0.5 * std::acos(-1.);
  const gp_Circ aSourceCircle(
    gp_Ax2(gp_Pnt(aLength - aCorner, aRoundedRadius, 0.), gp::DZ(), gp::DY()),
    aCorner);
  const occ::handle<Geom_Circle> aCircle = new Geom_Circle(aSourceCircle);
  BRepBuilderAPI_MakeEdge        anArc(aCircle, -aHalfPi, aHalfPi / 3.);
  ASSERT_TRUE(anArc.IsDone());
  aWire.Add(TopoDS::Edge(anArc.Edge().Reversed()));
  aWire.Add(BRepBuilderAPI_MakeEdge(aRounded, gp_Pnt(aLength, 0., 0.)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(aLength, 0., 0.), gp::Origin()).Edge());
  ASSERT_TRUE(aWire.IsDone());
  BRepPrimAPI_MakeRevol aSector(BRepBuilderAPI_MakeFace(aWire.Wire(), true).Face(),
                                gp_Ax1(gp::Origin(), gp::DX()),
                                aSpan,
                                true);
  ASSERT_TRUE(aSector.IsDone());
  gp_Trsf aPlacement;
  aPlacement.SetValues(aSpindle.X(),
                       aRadial.X(),
                       aThird.X(),
                       aBase.X(),
                       aSpindle.Y(),
                       aRadial.Y(),
                       aThird.Y(),
                       aBase.Y(),
                       aSpindle.Z(),
                       aRadial.Z(),
                       aThird.Z(),
                       aBase.Z());
  const TopoDS_Shape aPlaced = BRepBuilderAPI_Transform(aSector.Shape(), aPlacement, true).Shape();
  TopExp_Explorer    aSolids(aPlaced, TopAbs_SOLID);
  ASSERT_TRUE(aSolids.More());
  const TopoDS_Solid aSource = TopoDS::Solid(aSolids.Current());
  ASSERT_TRUE(BRepCheck_Analyzer(aSource).IsValid());
  const gp_Ax1                 anAxis(gp::Origin(), gp::DX());
  const double                 anAngle = 3.1869734859267345, aRise = 1.38 / anAngle;
  const double                 aPi = std::acos(-1.0);
  BRepOffsetAPI_MakeSolidSweep aSweep(
    aSource,
    BRepOffsetAPI_MakeSolidSweep::ScrewMotion{anAxis, anAngle, 2.0 * aPi * aRise, 1.e-4});
  aSweep.Build();
  ASSERT_TRUE(aSweep.IsDone());
  const TopoDS_Solid aClosedCutter = aSweep.Solid();
  ASSERT_FALSE(aClosedCutter.IsNull());
  EXPECT_TRUE(BRepCheck_Analyzer(aClosedCutter).IsValid());
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces, anEdges, aVertices;
  TopExp::MapShapes(aClosedCutter, TopAbs_FACE, aFaces);
  TopExp::MapShapes(aClosedCutter, TopAbs_EDGE, anEdges);
  TopExp::MapShapes(aClosedCutter, TopAbs_VERTEX, aVertices);
  EXPECT_EQ(aFaces.Extent(), 18);
  EXPECT_EQ(anEdges.Extent(), 41);
  EXPECT_EQ(aVertices.Extent(), 25);
  BRepClass3d_SolidClassifier      aClassifier(aSource);
  BRepSolidSweep::OrbitIntersector anOracle(aSource, 1.e-7);
  BRepAlgoAPI_Check                aClosedCheck;
  aClosedCheck.SetData(aClosedCutter, false, true);
  aClosedCheck.SetRunParallel(true);
  aClosedCheck.Perform();
  ASSERT_TRUE(aClosedCheck.IsValid());
  GProp_GProps aCutterProperties;
  BRepGProp::VolumeProperties(aClosedCutter, aCutterProperties);
  EXPECT_GT(aCutterProperties.Mass(), 0.);
  BRepClass3d_SolidClassifier aCutterClassifier(aClosedCutter);
  for (double anAxial : {0.1 * aLength, 0.5 * aLength, 0.9 * aLength})
  {
    for (double aRadius : {0.5, 1.5, 2.5, 2.65})
    {
      for (double aPhiFraction : {0.1, 0.5, 0.9})
      {
        const double aPhi      = aPhiFraction * aSpan;
        const gp_Pnt aInterior = gp_Pnt(anAxial, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi))
                                   .Transformed(aPlacement);
        aClassifier.Perform(aInterior, Precision::Confusion());
        ASSERT_EQ(aClassifier.State(), TopAbs_IN);
        for (double aTime : {0., 0.25 * anAngle, 0.5 * anAngle, 0.75 * anAngle, anAngle})
        {
          const gp_Pnt aMoved = aInterior.Rotated(anAxis, aTime)
                                  .Translated((aTime * aRise) * gp_Vec(anAxis.Direction()));
          aCutterClassifier.Perform(aMoved, Precision::Confusion());
          EXPECT_EQ(aCutterClassifier.State(), TopAbs_IN);
        }
      }
    }
  }
  const TopoDS_Solid aStock =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-0.01, 0., 0.), gp::DX()), 0.25, 3.).Solid();
  BRepAlgoAPI_Common             aStockCommon;
  NCollection_List<TopoDS_Shape> aStockArguments, aCutterTools;
  aStockArguments.Append(aStock);
  aCutterTools.Append(aClosedCutter);
  aStockCommon.SetArguments(aStockArguments);
  aStockCommon.SetTools(aCutterTools);
  aStockCommon.SetNonDestructive(true);
  aStockCommon.SetRunParallel(true);
  aStockCommon.Build();
  ASSERT_TRUE(aStockCommon.IsDone());
  ASSERT_FALSE(aStockCommon.HasErrors());
  ASSERT_TRUE(BRepCheck_Analyzer(aStockCommon.Shape()).IsValid());
  GProp_GProps aCommonProperties;
  BRepGProp::VolumeProperties(aStockCommon.Shape(), aCommonProperties);
  EXPECT_GT(aCommonProperties.Mass(), 0.);
  EXPECT_LT(aCommonProperties.Mass(), 3. * aPi * 0.25 * 0.25);
  BRepClass3d_SolidClassifier aCommonClassifier(aStockCommon.Shape());
  int                         anOccupiedWitnessCount = 0, anExteriorWitnessCount = 0;
  for (double anX : {0.1, 0.5, 1., 1.5, 2., 2.5})
  {
    for (double aRadius : {0.10, 0.20, 0.24})
    {
      for (int anIndex = 0; anIndex < 8; ++anIndex)
      {
        const double aPhi = 2. * aPi * anIndex / 8.;
        const gp_Pnt aPoint(anX, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi));
        const auto   aVisits    = anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, 0., true);
        const bool   isOccupied = !aVisits.empty();
        aCutterClassifier.Perform(aPoint, Precision::Confusion());
        aCommonClassifier.Perform(aPoint, Precision::Confusion());
        EXPECT_EQ(aCutterClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
          << anX << ' ' << aRadius << ' ' << aPhi;
        EXPECT_EQ(aCommonClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
          << anX << ' ' << aRadius << ' ' << aPhi;
        if (isOccupied)
        {
          ++anOccupiedWitnessCount;
        }
        else
        {
          ++anExteriorWitnessCount;
        }
      }
    }
  }
  EXPECT_GT(anOccupiedWitnessCount, 0);
  EXPECT_GT(anExteriorWitnessCount, 0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RoundedCylinderSectorCanonicalizesPeriodicSplit)
{
  const double aPi    = std::acos(-1.);
  const double aSpan  = 0.54482252095727446;
  const double aStart = 6.04697313019 - 2. * aPi;
  const gp_Pnt aBack(0., 2.996, 0.), aBackJoin(0.004, 3., 0.);
  const gp_Pnt aFrontJoin(0.492, 3., 0.), aFront(0.5, 2.992, 0.);
  const gp_Pnt aBackMiddle(0.004 - 0.004 / std::sqrt(2.), 2.996 + 0.004 / std::sqrt(2.), 0.);
  const gp_Pnt aFrontMiddle(0.492 + 0.008 / std::sqrt(2.), 2.992 + 0.008 / std::sqrt(2.), 0.);
  BRepBuilderAPI_MakeWire aMeridian;
  aMeridian.Add(BRepBuilderAPI_MakeEdge(gp::Origin(), aBack).Edge());
  aMeridian.Add(
    BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aBack, aBackMiddle, aBackJoin).Value()).Edge());
  aMeridian.Add(BRepBuilderAPI_MakeEdge(aBackJoin, aFrontJoin).Edge());
  aMeridian.Add(
    BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aFrontJoin, aFrontMiddle, aFront).Value()).Edge());
  aMeridian.Add(BRepBuilderAPI_MakeEdge(aFront, gp_Pnt(0.5, 0., 0.)).Edge());
  aMeridian.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0.5, 0., 0.), gp::Origin()).Edge());
  ASSERT_TRUE(aMeridian.IsDone());
  BRepPrimAPI_MakeRevol aFull(BRepBuilderAPI_MakeFace(aMeridian.Wire(), true).Face(),
                              gp_Ax1(gp::Origin(), gp::DX()),
                              2. * aPi,
                              true);
  ASSERT_TRUE(aFull.IsDone());
  BRepBuilderAPI_MakeWire aWedgeProfile;
  const gp_Pnt aW0(-0.1, 0., 0.), aW1(-0.1, 3.1, 0.), aW2(0.6, 3.1, 0.), aW3(0.6, 0., 0.);
  for (const auto& anEdge : {BRepBuilderAPI_MakeEdge(aW0, aW1).Edge(),
                             BRepBuilderAPI_MakeEdge(aW1, aW2).Edge(),
                             BRepBuilderAPI_MakeEdge(aW2, aW3).Edge(),
                             BRepBuilderAPI_MakeEdge(aW3, aW0).Edge()})
  {
    aWedgeProfile.Add(anEdge);
  }
  ASSERT_TRUE(aWedgeProfile.IsDone());
  BRepPrimAPI_MakeRevol aWedge(BRepBuilderAPI_MakeFace(aWedgeProfile.Wire(), true).Face(),
                               gp_Ax1(gp::Origin(), gp::DX()),
                               aSpan,
                               true);
  ASSERT_TRUE(aWedge.IsDone());
  gp_Trsf aRotation;
  aRotation.SetRotation(gp_Ax1(gp::Origin(), gp::DX()), aStart);
  const TopoDS_Shape aRotated = BRepBuilderAPI_Transform(aWedge.Shape(), aRotation, true).Shape();
  BRepAlgoAPI_Common aCommon(aFull.Shape(), aRotated);
  ASSERT_TRUE(aCommon.IsDone());
  ASSERT_FALSE(aCommon.HasErrors());
  const gp_Pnt aBase(0.56921145721545285, 0.093407046329811283, 3.1641547991292063);
  const gp_Dir aSpindle(0.4515516882267121, 0.88487513403181051, -0.11444243108127185);
  const gp_Dir aRadial(0., -0.1282634656500253, -0.99174012895488151);
  const gp_Dir aThird = aSpindle.Crossed(aRadial);
  gp_Trsf      aPlacement;
  aPlacement.SetValues(aSpindle.X(),
                       aRadial.X(),
                       aThird.X(),
                       aBase.X(),
                       aSpindle.Y(),
                       aRadial.Y(),
                       aThird.Y(),
                       aBase.Y(),
                       aSpindle.Z(),
                       aRadial.Z(),
                       aThird.Z(),
                       aBase.Z());
  const TopoDS_Shape aPlaced = BRepBuilderAPI_Transform(aCommon.Shape(), aPlacement, true).Shape();
  TopExp_Explorer    aSolids(aPlaced, TopAbs_SOLID);
  ASSERT_TRUE(aSolids.More());
  const TopoDS_Solid aSource = TopoDS::Solid(aSolids.Current());
  ASSERT_TRUE(BRepCheck_Analyzer(aSource).IsValid());
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aSource, TopAbs_FACE, aFaces);
  ASSERT_EQ(aFaces.Extent(), 10);
  const auto aVelocity  = BRepSolidSweep::ContactVelocity::Screw(gp_Ax1(gp::Origin(), gp::DX()),
                                                                 1.38 / 3.1869734859267345);
  const auto aCanonical = BRepSolidSweep::CanonicalizeRoundedCylinderSector(aSource, aVelocity);
  aFaces.Clear();
  TopExp::MapShapes(aCanonical.Source, TopAbs_FACE, aFaces);
  EXPECT_EQ(aFaces.Extent(), 7);
  EXPECT_NEAR(aCanonical.Span, aSpan, Precision::Confusion());
  EXPECT_TRUE(aCanonical.Spindle.Direction().IsOpposite(aSpindle, Precision::Angular()));
  EXPECT_TRUE(BRepCheck_Analyzer(aCanonical.Source).IsValid());
  BRepClass3d_SolidClassifier anOriginalClassifier(aSource),
    aCanonicalClassifier(aCanonical.Source);
  for (double anAxial : {0.02, 0.25, 0.48})
  {
    for (double aRadius : {0.1, 1.5, 2.95, 3.05})
    {
      for (double aPhi : {aStart - 0.1, aStart + 0.1, aStart + aSpan / 2., aStart + aSpan + 0.1})
      {
        const gp_Pnt aPoint = gp_Pnt(anAxial, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi))
                                .Transformed(aPlacement);
        anOriginalClassifier.Perform(aPoint, Precision::Confusion());
        aCanonicalClassifier.Perform(aPoint, Precision::Confusion());
        EXPECT_EQ(aCanonicalClassifier.State(), anOriginalClassifier.State());
      }
    }
  }
  // Independent near-end witnesses in the unequal fillet profile.
  for (const auto& aWitness : {std::array<double, 3>{0.001, 2.997, 1.},
                               std::array<double, 3>{0.001, 2.999, 0.},
                               std::array<double, 3>{0.499, 2.995, 1.},
                               std::array<double, 3>{0.499, 2.997, 0.}})
  {
    const double aPhi = aStart + aSpan / 2.;
    const gp_Pnt aPoint =
      gp_Pnt(aWitness[0], aWitness[1] * std::cos(aPhi), aWitness[1] * std::sin(aPhi))
        .Transformed(aPlacement);
    anOriginalClassifier.Perform(aPoint, Precision::Confusion());
    aCanonicalClassifier.Perform(aPoint, Precision::Confusion());
    const TopAbs_State aExpected = aWitness[2] == 1. ? TopAbs_IN : TopAbs_OUT;
    EXPECT_EQ(anOriginalClassifier.State(), aExpected);
    EXPECT_EQ(aCanonicalClassifier.State(), aExpected);
  }
  const BRepAdaptor_Surface aCylinder(aCanonical.Cylinder);
  const auto&               aDomain = aCanonical.CylinderDomain;
  const TopoDS_Edge         anIso = BRepBuilderAPI_MakeEdge(aCylinder.Value(aDomain.U0, aDomain.V0),
                                                            aCylinder.Value(aDomain.U0, aDomain.V1))
                                      .Edge();
  EXPECT_TRUE(
    BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anIso, aCanonical.Cylinder, 1.e-6));
}

TEST(BRepSolidSweep_OrbitIntervalsTest, ObliqueRoundedSectorFiniteCapVisibility)
{
  const double       aPi    = std::acos(-1.0);
  const double       aBack  = 2.996;
  const double       aFront = 2.7096342664819448;
  gp_Trsf            aPlacement;
  const TopoDS_Solid aSource           = makeObliqueRoundedSector(aPlacement);
  const gp_Pnt       aBase             = gp::Origin().Transformed(aPlacement);
  const gp_Dir       aSpindle          = gp::DX().Transformed(aPlacement);
  const auto         aSectorDescriptor = BRepSolidSweep::ReadRoundedSector(aSource);
  EXPECT_TRUE(aSectorDescriptor.Spindle.Direction().IsEqual(aSpindle, Precision::Angular()));
  const gp_Ax1 anAxis(gp::Origin(), gp::DX());
  const double anAngle = 3.1869734859267345;
  const double aRise   = 1.38 / anAngle;
  const gp_Pnt aContact =
    gp_Pnt(0.5, 2.5408640292950944, 0.6998494386919827).Transformed(aPlacement);
  BRepClass3d_SolidClassifier aClassifier(aSource);
  const auto                  aMoved = [&](double theLag) {
    return aContact.Rotated(anAxis, theLag)
      .Translated((theLag * aRise) * gp_Vec(anAxis.Direction()));
  };
  aClassifier.Perform(aMoved(0.29), 1.0e-7);
  ASSERT_EQ(aClassifier.State(), TopAbs_OUT);
  aClassifier.Perform(aMoved(0.31), 1.0e-7);
  ASSERT_EQ(aClassifier.State(), TopAbs_IN);
  BRepSolidSweep::OrbitIntersector anOracle(aSource, 1.0e-7);
  BRepSolidSweep::OrbitTrace       aTrace;
  const auto                       anInterior =
    anOracle.Occupied(aContact, anAxis, aRise, -anAngle, anAngle, true, &aTrace);
  const auto aBand = BRepSolidSweep::FiniteContactBand(anInterior, anAngle);
  ASSERT_TRUE(aBand.has_value());
  EXPECT_NEAR(aBand->First, 0.0, 1.0e-7);
  EXPECT_NEAR(aBand->Last, 0.3, 1.0e-6);
  bool isEntryFound = false;
  for (const BRepSolidSweep::OrbitHit& aHit : aTrace.Hits)
  {
    if (std::abs(aHit.Lag - 0.3) > 1.0e-6)
    {
      continue;
    }
    const BRepAdaptor_Surface aSupport(aHit.Face);
    EXPECT_EQ(aSupport.GetType(), GeomAbs_Plane);
    EXPECT_LT(aSupport.Value(aHit.UV.X(), aHit.UV.Y()).Distance(aMoved(0.3)), 1.0e-6);
    isEntryFound = true;
  }
  EXPECT_TRUE(isEntryFound);
  bool isInteriorFound = false;
  for (const BRepSolidSweep::OrbitSpan& aSpan : aTrace.Spans)
  {
    if (aSpan.Limits.First < 0.31 && 0.31 < aSpan.Limits.Last)
    {
      EXPECT_EQ(aSpan.State, TopAbs_IN);
      isInteriorFound = true;
    }
  }
  EXPECT_TRUE(isInteriorFound);
  const auto aVelocity   = BRepSolidSweep::ContactVelocity::Screw(anAxis, aRise);
  bool       isFoldFound = false;
  for (TopExp_Explorer aFaces(aSource, TopAbs_FACE); aFaces.More(); aFaces.Next())
  {
    const TopoDS_Face         aFace = TopoDS::Face(aFaces.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    if (!aFace.IsSame(aSectorDescriptor.FrontCap))
    {
      continue;
    }
    for (const TopoDS_Edge& anEdge : BRepSolidSweep::PlanarContact(aFace, aVelocity))
    {
      const BRepAdaptor_Curve aCurve(anEdge);
      const gp_Pnt            aFirst = aCurve.Value(aCurve.FirstParameter());
      const gp_Pnt            aLast  = aCurve.Value(aCurve.LastParameter());
      const auto aLocalBand = BRepSolidSweep::ExposedPlanarChord(aFirst, aLast, aSpindle, anAxis);
      ASSERT_TRUE(aLocalBand.has_value());
      const double aFold = aLocalBand->First > 0.0 ? aLocalBand->First : aLocalBand->Last;
      ASSERT_GT(aFold, 0.0);
      ASSERT_LT(aFold, 1.0);
      const gp_Pnt aLocalFold =
        aFirst.Translated(aFold * gp_Vec(aFirst, aLast)).Transformed(aPlacement.Inverted());
      EXPECT_NEAR(aLocalFold.X(), 0.5, 1.0e-7);
      EXPECT_NEAR(aLocalFold.Y(), 2.5408640292950944, 1.0e-7);
      EXPECT_NEAR(aLocalFold.Z(), 0.750518185351345, 1.0e-7);
      const auto aFoldFraction =
        BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, 0.0);
      ASSERT_TRUE(aFoldFraction.has_value());
      EXPECT_NEAR(*aFoldFraction, aFold, 1.0e-12);
      const auto aNearFold =
        BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, 1.0e-7);
      ASSERT_TRUE(aNearFold.has_value());
      EXPECT_NEAR(*aNearFold, aFold, 1.0e-6);
      EXPECT_FALSE(
        BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, 2.0 * aPi));
      EXPECT_FALSE(BRepSolidSweep::PlanarRecontactFraction(aFirst,
                                                           aLast,
                                                           aSpindle,
                                                           anAxis,
                                                           aRise,
                                                           2.0 * aPi + 0.3));
      const gp_Ax1 aReverseAxis(anAxis.Location(), anAxis.Direction().Reversed());
      for (double aLag : {0.3, 0.4850390072217181, 0.5})
      {
        const auto aFraction =
          BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, aLag);
        ASSERT_TRUE(aFraction.has_value());
        const auto aReversed = BRepSolidSweep::PlanarRecontactFraction(aFirst,
                                                                       aLast,
                                                                       aSpindle,
                                                                       aReverseAxis,
                                                                       aRise,
                                                                       -aLag);
        ASSERT_TRUE(aReversed.has_value());
        EXPECT_NEAR(*aFraction, *aReversed, 1.0e-12);
        const gp_Pnt aPoint = aFirst.Translated(*aFraction * gp_Vec(aFirst, aLast));
        const gp_Pnt aRecontact =
          aPoint.Rotated(anAxis, aLag).Translated((aRise * aLag) * gp_Vec(anAxis.Direction()));
        double aU, aV;
        ElSLib::Parameters(aSurface.Plane(), aRecontact, aU, aV);
        EXPECT_LT(aSurface.Value(aU, aV).Distance(aRecontact), 1.0e-9);
        const BRepClass_FaceClassifier aFaceClassifier(aFace, gp_Pnt2d(aU, aV), 1.0e-7);
        const gp_Pnt                   aLocal = aRecontact.Transformed(aPlacement.Inverted());
        if (aLag == 0.3)
        {
          EXPECT_LT(aPoint.Distance(aContact), 1.0e-9);
          EXPECT_EQ(aFaceClassifier.State(), TopAbs_IN);
          EXPECT_NEAR(aBand->Last, aLag, 1.0e-6);
        }
        else if (aLag < 0.5)
        {
          EXPECT_NEAR(std::hypot(aLocal.Y(), aLocal.Z()), aFront, 1.0e-9);
          EXPECT_EQ(aFaceClassifier.State(), TopAbs_ON);
        }
        else
        {
          EXPECT_GT(std::hypot(aLocal.Y(), aLocal.Z()), aFront);
          EXPECT_EQ(aFaceClassifier.State(), TopAbs_OUT);
        }
      }
      for (int anIndex = 1; anIndex <= 7; ++anIndex)
      {
        const double aLag = 0.1 + 0.3 * (anIndex - 1) / 6.0;
        const auto   aFraction =
          BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, aLag);
        ASSERT_TRUE(aFraction.has_value());
        const gp_Pnt aPoint   = aFirst.Translated(*aFraction * gp_Vec(aFirst, aLast));
        const auto   aVisible = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aVisible.has_value()) << aLag;
        EXPECT_NEAR(aVisible->First, 0.0, 1.0e-7) << aLag;
        EXPECT_NEAR(aVisible->Last, aLag, 1.0e-6) << aLag;
        // The common edge is exterior on both support sides and has occupied
        // material on the inward side of their normal bisector.
        const gp_Pnt aSharedPoint =
          aPoint.Rotated(anAxis, aLag).Translated((aRise * aLag) * gp_Vec(anAxis.Direction()));
        const gp_Vec aBisector =
          (gp_Vec(aSpindle) + gp_Vec(aSpindle.Rotated(anAxis, aLag))).Normalized();
        const gp_Pnt anOutside = aSharedPoint.Translated(2.5e-6 * aBisector);
        const gp_Pnt anInside  = aSharedPoint.Translated(-2.5e-6 * aBisector);
        EXPECT_TRUE(anOracle.Occupied(anOutside, anAxis, aRise, -anAngle, 0.0, true).empty())
          << aLag;
        EXPECT_FALSE(anOracle.Occupied(anInside, anAxis, aRise, -anAngle, 0.0, true).empty())
          << aLag;
      }
      constexpr double aTolerance = 1.0e-4;
      double           aCurveFirst, aCurveLast;
      const auto       aGeometry = BRep_Tool::Curve(anEdge, aCurveFirst, aCurveLast);
      const occ::handle<Geom_TrimmedCurve> aGenerator =
        new Geom_TrimmedCurve(aGeometry, aCurveFirst, aCurveLast);
      const auto        aRibbon = BRepSolidSweep::FitScrewContactRibbon(aGenerator,
                                                                        anAxis,
                                                                        aRise,
                                                                        anAngle,
                                                                        0.25 * aTolerance);
      const TopoDS_Face aRibbonFace =
        BRepBuilderAPI_MakeFace(aRibbon, Precision::Confusion()).Face();
      const TopoDS_Edge aShared = BRepSolidSweep::MakePlanarRecontactEdge(anEdge,
                                                                          aRibbonFace,
                                                                          aFace,
                                                                          anAxis,
                                                                          aRise,
                                                                          0.0,
                                                                          {0.1, 0.4},
                                                                          aTolerance);
      ASSERT_FALSE(aShared.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(aShared).IsValid());
      EXPECT_TRUE(BRep_Tool::SameParameter(aShared));
      EXPECT_TRUE(BRep_Tool::SameRange(aShared));
      for (TopExp_Explorer aVertices(aShared, TopAbs_VERTEX); aVertices.More(); aVertices.Next())
      {
        EXPECT_GE(BRep_Tool::Tolerance(TopoDS::Vertex(aVertices.Current())),
                  BRep_Tool::Tolerance(aShared));
      }
      const auto        aWrongRibbon = BRepSolidSweep::FitScrewContactRibbon(aGenerator,
                                                                             anAxis,
                                                                             aRise + 0.1,
                                                                             anAngle,
                                                                             0.25 * aTolerance);
      const TopoDS_Face aWrongFace =
        BRepBuilderAPI_MakeFace(aWrongRibbon, Precision::Confusion()).Face();
      EXPECT_THROW(BRepSolidSweep::MakePlanarRecontactEdge(anEdge,
                                                           aWrongFace,
                                                           aFace,
                                                           anAxis,
                                                           aRise,
                                                           0.0,
                                                           {0.1, 0.4},
                                                           aTolerance),
                   Standard_ConstructionError);
      EXPECT_THROW(BRepSolidSweep::MakePlanarRecontactEdge(anEdge,
                                                           aRibbonFace,
                                                           aFace,
                                                           anAxis,
                                                           aRise,
                                                           0.2,
                                                           {0.1, 0.4},
                                                           aTolerance),
                   Standard_ConstructionError);
      EXPECT_THROW(BRepSolidSweep::MakePlanarRecontactEdge(anEdge,
                                                           aRibbonFace,
                                                           aFace,
                                                           anAxis,
                                                           std::numeric_limits<double>::infinity(),
                                                           0.0,
                                                           {0.1, 0.4},
                                                           aTolerance),
                   Standard_ConstructionError);
      double     a3dFirst, a3dLast, aRibbonFirst, aRibbonLast, aCapFirst, aCapLast;
      const auto aSharedCurve = BRep_Tool::Curve(aShared, a3dFirst, a3dLast);
      const auto aRibbonCurve =
        BRep_Tool::CurveOnSurface(aShared, aRibbonFace, aRibbonFirst, aRibbonLast);
      const auto aCapCurve = BRep_Tool::CurveOnSurface(aShared, aFace, aCapFirst, aCapLast);
      ASSERT_FALSE(aSharedCurve.IsNull());
      ASSERT_FALSE(aRibbonCurve.IsNull());
      ASSERT_FALSE(aCapCurve.IsNull());
      EXPECT_DOUBLE_EQ(a3dFirst, 0.1);
      EXPECT_DOUBLE_EQ(a3dLast, 0.4);
      EXPECT_DOUBLE_EQ(aRibbonFirst, a3dFirst);
      EXPECT_DOUBLE_EQ(aRibbonLast, a3dLast);
      EXPECT_DOUBLE_EQ(aCapFirst, a3dFirst);
      EXPECT_DOUBLE_EQ(aCapLast, a3dLast);
      for (int anIndex = 0; anIndex <= 101; ++anIndex)
      {
        const double aLag = 0.1 + 0.3 * anIndex / 101.0;
        const auto   aFraction =
          BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, anAxis, aRise, aLag);
        ASSERT_TRUE(aFraction.has_value());
        const gp_Pnt   aExact    = aFirst.Translated(*aFraction * gp_Vec(aFirst, aLast))
                                     .Rotated(anAxis, aLag)
                                     .Translated((aRise * aLag) * gp_Vec(anAxis.Direction()));
        const gp_Pnt   aPoint    = aSharedCurve->Value(aLag);
        const gp_Pnt2d aRibbonUV = aRibbonCurve->Value(aLag);
        const gp_Pnt2d aCapUV    = aCapCurve->Value(aLag);
        EXPECT_LT(aPoint.Distance(aExact), aTolerance);
        EXPECT_LT(aPoint.Distance(aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y())), aTolerance);
        EXPECT_LT(aPoint.Distance(aSurface.Value(aCapUV.X(), aCapUV.Y())), 1.0e-9);
      }
      // Trace the same moving chord beyond the verified planar branch. Near
      // the rim the torus has two line roots, only one of which is a time entry.
      const auto aRootsAt = [&](double theLag) {
        return BRepSolidSweep::IntersectChordRecontacts(aSource,
                                                        aFirst,
                                                        aLast,
                                                        anAxis,
                                                        aRise,
                                                        theLag,
                                                        1.0e-7);
      };
      const auto aPlanarRoots = aRootsAt(0.3);
      bool       isPlanarRoot = false;
      for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aPlanarRoots)
      {
        if (aRoot.Face.IsSame(aFace))
        {
          const gp_Pnt aStationary = aFirst.Translated(aRoot.Fraction * gp_Vec(aFirst, aLast));
          EXPECT_LT(aStationary.Distance(aContact), 1.0e-7);
          isPlanarRoot = true;
        }
      }
      EXPECT_TRUE(isPlanarRoot);
      const double aDetectedRimLag = BRepSolidSweep::FindRoundedSectorFrontRim(aSectorDescriptor,
                                                                               aFirst,
                                                                               aLast,
                                                                               anAxis,
                                                                               aRise,
                                                                               anAngle,
                                                                               1.0e-7);
      EXPECT_NEAR(aDetectedRimLag, 0.4850390072217181, 1.0e-8);
      const auto aSeamRoots = aRootsAt(aDetectedRimLag);
      bool       isCapHit = false, isFilletHit = false;
      for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aSeamRoots)
      {
        const gp_Pnt aLocal = aFirst.Translated(aRoot.Fraction * gp_Vec(aFirst, aLast))
                                .Transformed(aPlacement.Inverted());
        if (std::abs(aLocal.Z() - 0.6681970099118104) > 1.0e-6)
        {
          continue;
        }
        const BRepAdaptor_Surface aSupport(aRoot.Face);
        isCapHit    = isCapHit || aRoot.Face.IsSame(aFace);
        isFilletHit = isFilletHit || aSupport.GetType() == GeomAbs_Torus;
        EXPECT_EQ(aRoot.State, TopAbs_ON);
      }
      EXPECT_TRUE(isCapHit);
      EXPECT_TRUE(isFilletHit);
      const auto                                        aFilletRoots = aRootsAt(0.4855);
      int                                               aFilletCount = 0;
      std::optional<BRepSolidSweep::ChordRecontactRoot> anEntryRoot;
      bool                                              isEntryRoot = false, isExitRoot = false;
      for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aFilletRoots)
      {
        const BRepAdaptor_Surface aSupport(aRoot.Face);
        if (aSupport.GetType() != GeomAbs_Torus
            || std::abs(aSupport.Torus().Location().Transformed(aPlacement.Inverted()).X() - 0.492)
                 > 1.0e-7)
        {
          continue;
        }
        ++aFilletCount;
        const gp_Pnt aStationary = aFirst.Translated(aRoot.Fraction * gp_Vec(aFirst, aLast));
        const gp_Pnt aLocal      = aStationary.Transformed(aPlacement.Inverted());
        if (aRoot.TemporalDerivative < 0.0)
        {
          EXPECT_NEAR(aLocal.Z(), 0.6681242032958472, 1.0e-6);
          EXPECT_NEAR(aRoot.TemporalDerivative, -0.00651383, 1.0e-5);
          const auto aBandAtEntry = BRepSolidSweep::FiniteContactBand(
            anOracle.Occupied(aStationary, anAxis, aRise, -anAngle, anAngle, true),
            anAngle);
          ASSERT_TRUE(aBandAtEntry.has_value());
          EXPECT_NEAR(aBandAtEntry->Last, 0.4855, 1.0e-6);
          anEntryRoot = aRoot;
          isEntryRoot = true;
        }
        else
        {
          EXPECT_NEAR(aLocal.Z(), 0.6705031244868783, 1.0e-6);
          EXPECT_NEAR(aRoot.TemporalDerivative, 0.03407186, 1.0e-5);
          isExitRoot = true;
        }
      }
      EXPECT_EQ(aFilletCount, 2);
      EXPECT_TRUE(isEntryRoot);
      EXPECT_TRUE(isExitRoot);
      ASSERT_TRUE(anEntryRoot.has_value());
      // A short torus branch can be certified between sampled chord roots.
      // The tube bound accounts for the full interval, not only the sampled hits.
      const gp_Torus aSourceTorus    = BRepAdaptor_Surface(anEntryRoot->Face).Torus();
      const double   aChordLength    = aFirst.Distance(aLast);
      const gp_Vec   aChordDirection = gp_Vec(aFirst, aLast) / aChordLength;
      const auto     aChordAt        = [&](double theLag) {
        const gp_Pnt aMovedFirst =
          aFirst.Rotated(anAxis, theLag).Translated((aRise * theLag) * gp_Vec(anAxis.Direction()));
        return gp_Lin(aMovedFirst, gp_Dir(aChordDirection.Rotated(anAxis, theLag)));
      };
      const auto aPolishedRoot = [&](double theLag) {
        std::optional<double> aResult;
        for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aRootsAt(theLag))
        {
          if (!aRoot.Face.IsEqual(anEntryRoot->Face)
              || (aRoot.ChordDerivative > 0.0) != (anEntryRoot->ChordDerivative > 0.0))
          {
            continue;
          }
          if (aResult)
          {
            throw Standard_ConstructionError("Ambiguous torus test branch");
          }
          aResult = BRepSolidSweep::PolishTorusChordRoot(aSourceTorus,
                                                         aChordAt(theLag),
                                                         aChordLength,
                                                         aRoot.Fraction * aChordLength);
        }
        if (!aResult)
        {
          throw Standard_ConstructionError("Missing torus test branch");
        }
        return *aResult;
      };
      constexpr double                    aRootTolerance = 1.0e-7;
      const BRepSolidSweep::OrbitInterval aShortBranch{0.4851, 0.4865};
      const double aZ0 = aPolishedRoot(aShortBranch.First), aZ1 = aPolishedRoot(aShortBranch.Last);
      EXPECT_FALSE(BRepSolidSweep::CertifyTorusChordSpan(aSourceTorus,
                                                         aFirst,
                                                         aLast,
                                                         anAxis,
                                                         aRise,
                                                         aShortBranch,
                                                         aZ0,
                                                         aZ1,
                                                         aRootTolerance));
      bool isCertified = false;
      for (int aCount = 2; aCount <= 4096 && !isCertified; aCount *= 2)
      {
        isCertified         = true;
        double aPreviousLag = aShortBranch.First, aPreviousZ = aZ0;
        for (int anIndex = 1; anIndex <= aCount; ++anIndex)
        {
          const double aLag =
            aShortBranch.First + (aShortBranch.Last - aShortBranch.First) * anIndex / aCount;
          const double aZ           = aPolishedRoot(aLag);
          const auto   aCertificate = BRepSolidSweep::CertifyTorusChordSpan(aSourceTorus,
                                                                            aFirst,
                                                                            aLast,
                                                                            anAxis,
                                                                            aRise,
                                                                            {aPreviousLag, aLag},
                                                                            aPreviousZ,
                                                                            aZ,
                                                                            aRootTolerance);
          if (!aCertificate)
          {
            isCertified = false;
            break;
          }
          const double aMidLag = 0.5 * (aPreviousLag + aLag);
          const double aMidZ   = aPolishedRoot(aMidLag);
          EXPECT_LT(std::abs(aMidZ - 0.5 * (aPreviousZ + aZ)), aRootTolerance);
          const auto aMovedPoint = [&](double theLag, double theZ) {
            const gp_Lin aLine = aChordAt(theLag);
            return aLine.Location().Translated(theZ * gp_Vec(aLine.Direction()));
          };
          const gp_Pnt aInterpolated =
            aMovedPoint(aPreviousLag, aPreviousZ)
              .Translated(0.5
                          * gp_Vec(aMovedPoint(aPreviousLag, aPreviousZ), aMovedPoint(aLag, aZ)));
          EXPECT_LT(aInterpolated.Distance(aMovedPoint(aMidLag, aMidZ)),
                    aCertificate->SpatialError);
          aPreviousLag = aLag;
          aPreviousZ   = aZ;
        }
      }
      EXPECT_TRUE(isCertified);
      const auto aTangency = BRepSolidSweep::FindRoundedSectorFrontTangency(aSource,
                                                                            aSectorDescriptor,
                                                                            aFirst,
                                                                            aLast,
                                                                            anAxis,
                                                                            aRise,
                                                                            aDetectedRimLag,
                                                                            anAngle,
                                                                            1.0e-7);
      ASSERT_TRUE(aTangency.has_value());
      EXPECT_NEAR(aTangency->Lag, 0.4865546306, 1.0e-7);
      EXPECT_NEAR(aTangency->Root.TemporalDerivative, 0.0, 1.0e-6);
      const gp_Pnt aTangencyPoint =
        aFirst.Translated(aTangency->Root.Fraction * gp_Vec(aFirst, aLast));
      EXPECT_NEAR(aTangencyPoint.Transformed(aPlacement.Inverted()).Z(), 0.66803533884, 1.0e-7);
      // Recover the second contact generator from its actual torus UV and the
      // normal-velocity root, independently of the moved planar chord fit.
      constexpr double aJoinTolerance = 1.0e-6;
      const double     aJoinLag       = aTangency->Lag;
      const gp_Pnt aMovedTangency = aTangencyPoint.Rotated(anAxis, aJoinLag)
                                      .Translated((aRise * aJoinLag) * gp_Vec(anAxis.Direction()));
      const BRepAdaptor_Surface aTorusSupport(aTangency->Root.Face);
      std::optional<gp_Pnt>     aTorusContact;
      gp_Pnt2d                  aContactUV;
      for (const auto& aRoot : BRepSolidSweep::RevolvedScrewContactRoots(aTangency->Root.Face,
                                                                         anAxis,
                                                                         aRise,
                                                                         aTangency->Root.UV.Y()))
      {
        if (!aRoot)
        {
          continue;
        }
        const gp_Pnt aCandidate = aTorusSupport.Value(*aRoot, aTangency->Root.UV.Y());
        if (aCandidate.Distance(aMovedTangency) < aJoinTolerance)
        {
          ASSERT_FALSE(aTorusContact.has_value());
          aTorusContact = aCandidate;
          aContactUV.SetCoord(*aRoot, aTangency->Root.UV.Y());
        }
      }
      ASSERT_TRUE(aTorusContact.has_value());
      const auto aBranchRoots = BRepSolidSweep::RevolvedScrewContactRoots(aTangency->Root.Face,
                                                                          anAxis,
                                                                          aRise,
                                                                          aContactUV.Y());
      int        aBranch      = -1;
      for (int anIndex = 0; anIndex < 2; ++anIndex)
      {
        if (aBranchRoots[anIndex] && std::abs(*aBranchRoots[anIndex] - aContactUV.X()) < 1.0e-7)
        {
          aBranch = anIndex;
        }
      }
      ASSERT_GE(aBranch, 0);
      const auto aReverseBranchRoots =
        BRepSolidSweep::RevolvedScrewContactRoots(aTangency->Root.Face,
                                                  aReverseAxis,
                                                  aRise,
                                                  aContactUV.Y());
      int aReverseBranch = -1;
      for (int anIndex = 0; anIndex < 2; ++anIndex)
      {
        if (aReverseBranchRoots[anIndex]
            && std::abs(*aReverseBranchRoots[anIndex] - aContactUV.X()) < 1.0e-7)
        {
          aReverseBranch = anIndex;
        }
      }
      ASSERT_GE(aReverseBranch, 0);
      const BRepSolidSweep::TorusPlaneTrim::Branch aScaled(aTorusSupport.Torus(),
                                                           aSurface.Plane(),
                                                           anAxis,
                                                           aRise,
                                                           *aTorusContact,
                                                           aJoinLag);
      EXPECT_NEAR(aScaled.RimK(), 0.15774456954517682, 1.0e-9);
      EXPECT_TRUE(aScaled.Matches(aTorusSupport.Torus(), aSurface.Plane(), anAxis, aRise));
      EXPECT_FALSE(aScaled.Matches(aTorusSupport.Torus(), aSurface.Plane(), anAxis, aRise + 0.01));
      EXPECT_NEAR(aScaled.Root(0.0), aScaled.RimK(), 1.0e-10);
      EXPECT_NEAR(aScaled.Root(aJoinLag), aScaled.EndK(), 1.0e-5);
      EXPECT_LT(aScaled.Generator(aScaled.Root(aJoinLag), aJoinLag).Distance(*aTorusContact),
                aJoinTolerance);
      EXPECT_LT(aScaled.Recontact(aScaled.Root(aJoinLag), aJoinLag).Distance(aTangencyPoint),
                aJoinTolerance);
      // The edge builder certifies the complete adaptive partition. Check the
      // isolated zero-lag limit and independent stationary plane residuals.
      constexpr double aSmallLag = 1.0e-5;
      EXPECT_TRUE(
        aScaled.Certify(0.0, aSmallLag, aScaled.Root(0.0), aScaled.Root(aSmallLag), 1.0e-7));
      for (int anIndex = 1; anIndex <= 31; ++anIndex)
      {
        const double aLag = aJoinLag * anIndex / 31.0;
        EXPECT_LT(aSurface.Plane().Distance(aScaled.Recontact(aScaled.Root(aLag), aLag)), 1.0e-9);
      }
      const double aCapMeridian = aTorusSupport.LastVParameter();
      for (const std::array<double, 3>& aExpected :
           {std::array<double, 3>{-0.4, 0.03474802350, 0.34423569138},
            std::array<double, 3>{-0.2, 0.02413775786, 0.34732336594},
            std::array<double, 3>{-0.1, 0.01388861061, 0.35041960856}})
      {
        const auto aComplement =
          BRepSolidSweep::RefineRevolvedPlaneRecontact(aTangency->Root.Face,
                                                       aBranch,
                                                       aFace,
                                                       anAxis,
                                                       aRise,
                                                       aExpected[0],
                                                       {aContactUV.Y(), aCapMeridian},
                                                       1.0e-7);
        ASSERT_TRUE(aComplement.has_value());
        EXPECT_NEAR(aCapMeridian - aComplement->GeneratorUV.Y(), aExpected[1], 1.0e-6);
        const gp_Pnt aLocalComplement = aComplement->SourcePoint.Transformed(aPlacement.Inverted());
        EXPECT_NEAR(std::atan2(aLocalComplement.Z(), aLocalComplement.Y()), aExpected[2], 1.0e-6);
        EXPECT_GT(aComplement->TemporalDerivative, 0.0);
        EXPECT_LT(aSurface.Value(aComplement->PlaneUV.X(), aComplement->PlaneUV.Y())
                    .Distance(aComplement->MovedPoint),
                  1.0e-7);
        const auto aComplementBand = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aComplement->SourcePoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aComplementBand.has_value());
        EXPECT_NEAR(aComplementBand->First, anAngle + aExpected[0], 1.0e-6);
        EXPECT_NEAR(aComplementBand->Last, anAngle, 1.0e-7);
        const auto aReverseComplement =
          BRepSolidSweep::RefineRevolvedPlaneRecontact(aTangency->Root.Face,
                                                       aReverseBranch,
                                                       aFace,
                                                       aReverseAxis,
                                                       aRise,
                                                       -aExpected[0],
                                                       {aContactUV.Y(), aCapMeridian},
                                                       1.0e-7);
        ASSERT_TRUE(aReverseComplement.has_value());
        EXPECT_LT(aReverseComplement->SourcePoint.Distance(aComplement->SourcePoint), 1.0e-7);
        EXPECT_LT(aReverseComplement->MovedPoint.Distance(aComplement->MovedPoint), 1.0e-7);
        EXPECT_NEAR(aReverseComplement->TemporalDerivative,
                    -aComplement->TemporalDerivative,
                    1.0e-7);
      }
      EXPECT_NEAR(BRepSolidSweep::RevolvedNormalSpeed(aTorusSupport,
                                                      aVelocity,
                                                      aContactUV.X(),
                                                      aContactUV.Y()),
                  0.0,
                  1.0e-10);
      const BRepSolidSweep::ScrewOrbitCoordinates anOrbitCoordinates(anAxis, aRise);
      EXPECT_LT(
        anOrbitCoordinates.Key(aTangencyPoint).Distance(anOrbitCoordinates.Key(*aTorusContact)),
        aJoinTolerance);
      EXPECT_NEAR(anOrbitCoordinates.Lag(aTangencyPoint, *aTorusContact), aJoinLag, 1.0e-6);
      const auto aPlanarVisible = BRepSolidSweep::FiniteContactBand(
        anOracle.Occupied(aTangencyPoint, anAxis, aRise, -anAngle, anAngle, true),
        anAngle);
      const auto aTorusVisible = BRepSolidSweep::FiniteContactBand(
        anOracle.Occupied(*aTorusContact, anAxis, aRise, -anAngle, anAngle, true),
        anAngle);
      ASSERT_TRUE(aPlanarVisible.has_value());
      ASSERT_TRUE(aTorusVisible.has_value());
      EXPECT_DOUBLE_EQ(aPlanarVisible->First, 0.0);
      EXPECT_DOUBLE_EQ(aPlanarVisible->Last, anAngle);
      EXPECT_DOUBLE_EQ(aTorusVisible->First, 0.0);
      EXPECT_DOUBLE_EQ(aTorusVisible->Last, anAngle);
      const auto aTightPlanarRibbon = BRepSolidSweep::FitScrewContactRibbon(aGenerator,
                                                                            anAxis,
                                                                            aRise,
                                                                            anAngle,
                                                                            0.05 * aJoinTolerance);
      const TopoDS_Face aTightPlanarFace =
        BRepBuilderAPI_MakeFace(aTightPlanarRibbon, Precision::Confusion()).Face();
      const TopoDS_Edge aFilletEdge = BRepSolidSweep::MakeTorusRecontactEdge(aSource,
                                                                             anEdge,
                                                                             aTightPlanarFace,
                                                                             *anEntryRoot,
                                                                             anAxis,
                                                                             aRise,
                                                                             aShortBranch,
                                                                             aJoinTolerance);
      ASSERT_FALSE(aFilletEdge.IsNull());
      EXPECT_THROW(BRepSolidSweep::MakeTorusRecontactEdge(aSource,
                                                          anEdge,
                                                          aTightPlanarFace,
                                                          *anEntryRoot,
                                                          anAxis,
                                                          aRise,
                                                          {0.48, 0.4865},
                                                          aJoinTolerance),
                   Standard_ConstructionError);
      EXPECT_THROW(BRepSolidSweep::MakeTorusRecontactEdge(aSource,
                                                          anEdge,
                                                          aTightPlanarFace,
                                                          *anEntryRoot,
                                                          anAxis,
                                                          aRise,
                                                          {0.4851, 0.4876},
                                                          aJoinTolerance),
                   Standard_ConstructionError);
      EXPECT_TRUE(BRepCheck_Analyzer(aFilletEdge).IsValid());
      EXPECT_TRUE(BRep_Tool::SameParameter(aFilletEdge));
      double aFilletFirst, aFilletLast, aFilletRibbonFirst, aFilletRibbonLast, aFilletSupportFirst,
        aFilletSupportLast;
      const auto aFilletCurve         = BRep_Tool::Curve(aFilletEdge, aFilletFirst, aFilletLast);
      const auto aFilletRibbonPCurve  = BRep_Tool::CurveOnSurface(aFilletEdge,
                                                                  aTightPlanarFace,
                                                                  aFilletRibbonFirst,
                                                                  aFilletRibbonLast);
      const auto aFilletSupportPCurve = BRep_Tool::CurveOnSurface(aFilletEdge,
                                                                  anEntryRoot->Face,
                                                                  aFilletSupportFirst,
                                                                  aFilletSupportLast);
      ASSERT_FALSE(aFilletCurve.IsNull());
      ASSERT_FALSE(aFilletRibbonPCurve.IsNull());
      ASSERT_FALSE(aFilletSupportPCurve.IsNull());
      EXPECT_DOUBLE_EQ(aFilletFirst, aShortBranch.First);
      EXPECT_DOUBLE_EQ(aFilletLast, aShortBranch.Last);
      EXPECT_DOUBLE_EQ(aFilletRibbonFirst, aFilletFirst);
      EXPECT_DOUBLE_EQ(aFilletRibbonLast, aFilletLast);
      EXPECT_DOUBLE_EQ(aFilletSupportFirst, aFilletFirst);
      EXPECT_DOUBLE_EQ(aFilletSupportLast, aFilletLast);
      for (int anIndex = 0; anIndex <= 103; ++anIndex)
      {
        const double aLag  = aFilletFirst + (aFilletLast - aFilletFirst) * anIndex / 103.0;
        const gp_Lin aLine = aChordAt(aLag);
        const gp_Pnt aExact =
          aLine.Location().Translated(aPolishedRoot(aLag) * gp_Vec(aLine.Direction()));
        const gp_Pnt   aPoint     = aFilletCurve->Value(aLag);
        const gp_Pnt2d aRibbonUV  = aFilletRibbonPCurve->Value(aLag),
                       aSupportUV = aFilletSupportPCurve->Value(aLag);
        EXPECT_LT(aPoint.Distance(aExact), aJoinTolerance);
        EXPECT_LT(aPoint.Distance(aTightPlanarRibbon->Value(aRibbonUV.X(), aRibbonUV.Y())),
                  aJoinTolerance);
        EXPECT_LT(aPoint.Distance(aTorusSupport.Value(aSupportUV.X(), aSupportUV.Y())),
                  aJoinTolerance);
        EXPECT_EQ(
          BRepClass_FaceClassifier(anEntryRoot->Face, aSupportUV, Precision::PConfusion()).State(),
          TopAbs_IN);
      }
      const auto aTorusGenerators = BRepSolidSweep::FitRevolvedGenerators(aTangency->Root.Face,
                                                                          aVelocity,
                                                                          0.05 * aJoinTolerance,
                                                                          513);
      occ::handle<Geom_BSplineCurve> aTorusGenerator;
      double                         aTorusU = 0.0;
      for (const auto& aCandidate : aTorusGenerators)
      {
        const GeomAPI_ProjectPointOnCurve aProject(*aTorusContact, aCandidate);
        if (aProject.NbPoints() > 0 && aProject.LowerDistance() < 0.2 * aJoinTolerance)
        {
          ASSERT_TRUE(aTorusGenerator.IsNull());
          aTorusGenerator = aCandidate;
          aTorusU         = aProject.LowerDistanceParameter();
        }
      }
      ASSERT_FALSE(aTorusGenerator.IsNull());
      const auto        aTorusRibbon = BRepSolidSweep::FitScrewContactRibbon(aTorusGenerator,
                                                                             anAxis,
                                                                             aRise,
                                                                             anAngle,
                                                                             0.05 * aJoinTolerance);
      const TopoDS_Face aTorusRibbonFace =
        BRepBuilderAPI_MakeFace(aTorusRibbon, Precision::Confusion()).Face();
      const double aPlanarU   = aCurveFirst + aTangency->Root.Fraction * (aCurveLast - aCurveFirst);
      const TopoDS_Edge aJoin = BRepSolidSweep::MakeScrewContactJoinEdge(aTightPlanarFace,
                                                                         aPlanarU,
                                                                         *aPlanarVisible,
                                                                         aTorusRibbonFace,
                                                                         aTorusU,
                                                                         *aTorusVisible,
                                                                         aTangencyPoint,
                                                                         anAxis,
                                                                         aRise,
                                                                         aJoinLag,
                                                                         aJoinTolerance);
      ASSERT_FALSE(aJoin.IsNull());
      EXPECT_THROW(BRepSolidSweep::MakeScrewContactJoinEdge(aTightPlanarFace,
                                                            aPlanarU,
                                                            {0.0, 0.1},
                                                            aTorusRibbonFace,
                                                            aTorusU,
                                                            *aTorusVisible,
                                                            aTangencyPoint,
                                                            anAxis,
                                                            aRise,
                                                            aJoinLag,
                                                            aJoinTolerance),
                   Standard_ConstructionError);
      EXPECT_THROW(BRepSolidSweep::MakeScrewContactJoinEdge(aTightPlanarFace,
                                                            aPlanarU,
                                                            *aPlanarVisible,
                                                            aTorusRibbonFace,
                                                            aTorusU,
                                                            *aTorusVisible,
                                                            aTangencyPoint,
                                                            anAxis,
                                                            aRise,
                                                            aJoinLag + 0.001,
                                                            aJoinTolerance),
                   Standard_ConstructionError);
      const TopoDS_Face aDuplicateFace =
        BRepBuilderAPI_MakeFace(aTightPlanarRibbon, Precision::Confusion()).Face();
      EXPECT_THROW(BRepSolidSweep::MakeScrewContactJoinEdge(aTightPlanarFace,
                                                            aPlanarU,
                                                            *aPlanarVisible,
                                                            aDuplicateFace,
                                                            aPlanarU,
                                                            *aPlanarVisible,
                                                            aTangencyPoint,
                                                            anAxis,
                                                            aRise,
                                                            0.0,
                                                            aJoinTolerance),
                   Standard_ConstructionError);
      EXPECT_TRUE(BRepCheck_Analyzer(aJoin).IsValid());
      EXPECT_TRUE(BRep_Tool::SameParameter(aJoin));
      EXPECT_TRUE(BRep_Tool::SameRange(aJoin));
      const TopoDS_Edge anOppositeUse = TopoDS::Edge(aJoin.Reversed());
      EXPECT_TRUE(aJoin.IsSame(anOppositeUse));
      EXPECT_NE(aJoin.Orientation(), anOppositeUse.Orientation());
      double     aJoinFirst, aJoinLast, aPlanarFirst, aPlanarLast, aTorusFirst, aTorusLast;
      const auto aJoinCurve = BRep_Tool::Curve(aJoin, aJoinFirst, aJoinLast);
      const auto aPlanarPCurve =
        BRep_Tool::CurveOnSurface(aJoin, aTightPlanarFace, aPlanarFirst, aPlanarLast);
      const auto aTorusPCurve =
        BRep_Tool::CurveOnSurface(aJoin, aTorusRibbonFace, aTorusFirst, aTorusLast);
      ASSERT_FALSE(aJoinCurve.IsNull());
      ASSERT_FALSE(aPlanarPCurve.IsNull());
      ASSERT_FALSE(aTorusPCurve.IsNull());
      EXPECT_DOUBLE_EQ(aJoinFirst, aJoinLag);
      EXPECT_DOUBLE_EQ(aJoinLast, anAngle);
      EXPECT_DOUBLE_EQ(aPlanarFirst, aJoinFirst);
      EXPECT_DOUBLE_EQ(aPlanarLast, aJoinLast);
      EXPECT_DOUBLE_EQ(aTorusFirst, aJoinFirst);
      EXPECT_DOUBLE_EQ(aTorusLast, aJoinLast);
      EXPECT_LT(aJoinCurve->Value(aJoinFirst).Distance(*aTorusContact), aJoinTolerance);
      EXPECT_LT(aJoinCurve->Value(aJoinLast).Distance(
                  aTangencyPoint.Rotated(anAxis, anAngle)
                    .Translated((aRise * anAngle) * gp_Vec(anAxis.Direction()))),
                aJoinTolerance);
      for (int anIndex = 0; anIndex <= 103; ++anIndex)
      {
        const double   aT        = aJoinFirst + (aJoinLast - aJoinFirst) * anIndex / 103.0;
        const gp_Pnt   aPoint    = aJoinCurve->Value(aT);
        const gp_Pnt2d aPlanarUV = aPlanarPCurve->Value(aT), aTorusUV = aTorusPCurve->Value(aT);
        EXPECT_LT(aPoint.Distance(aTightPlanarRibbon->Value(aPlanarUV.X(), aPlanarUV.Y())),
                  aJoinTolerance);
        EXPECT_LT(aPoint.Distance(aTorusRibbon->Value(aTorusUV.X(), aTorusUV.Y())), aJoinTolerance);
      }
      const double      aRimLagAtJoin = aDetectedRimLag;
      const TopoDS_Edge aPlanarRecontact =
        BRepSolidSweep::MakePlanarRecontactEdge(anEdge,
                                                aTightPlanarFace,
                                                aFace,
                                                anAxis,
                                                aRise,
                                                0.0,
                                                {0.0, aRimLagAtJoin},
                                                aJoinTolerance);
      ASSERT_FALSE(aPlanarRecontact.IsNull());
      TopoDS_Vertex aFoldVertex, aRimVertex, aJoinVertex, aTerminalVertex;
      TopExp::Vertices(aPlanarRecontact, aFoldVertex, aRimVertex, true);
      TopExp::Vertices(aJoin, aJoinVertex, aTerminalVertex, true);
      ASSERT_FALSE(aRimVertex.IsNull());
      ASSERT_FALSE(aJoinVertex.IsNull());
      const TopoDS_Edge aFullFilletEdge =
        BRepSolidSweep::MakeTorusRecontactEdge(aSource,
                                               anEdge,
                                               aTightPlanarFace,
                                               *anEntryRoot,
                                               anAxis,
                                               aRise,
                                               {aRimLagAtJoin, aJoinLag},
                                               aJoinTolerance,
                                               aRimVertex,
                                               aJoinVertex);
      ASSERT_FALSE(aFullFilletEdge.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(aFullFilletEdge).IsValid());
      TopoDS_Vertex aFilletStart, aFilletEnd;
      TopExp::Vertices(aFullFilletEdge, aFilletStart, aFilletEnd, true);
      EXPECT_TRUE(aFilletStart.IsSame(aRimVertex));
      EXPECT_TRUE(aFilletEnd.IsSame(aJoinVertex));
      // Construct the complete planar ribbon face using the shared recontact
      // chain and helix, plus the exact constant-parameter boundaries.
      const double aFoldU        = aCurveFirst + *aFoldFraction * (aCurveLast - aCurveFirst);
      const double anEndU        = aLocalBand->Last == 1.0 ? aCurveLast : aCurveFirst;
      const double anEndFraction = aLocalBand->Last == 1.0 ? 1.0 : 0.0;
      const auto   aVisibleAt    = [&](double theFraction) {
        const gp_Pnt aStationary = aFirst.Translated(theFraction * gp_Vec(aFirst, aLast));
        return BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aStationary, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
      };
      for (int anIndex = 1; anIndex <= 10; ++anIndex)
      {
        const double aFraction = *aFoldFraction + (anEndFraction - *aFoldFraction) * anIndex / 10.0;
        const auto   aBandOnStart = aVisibleAt(aFraction);
        ASSERT_TRUE(aBandOnStart.has_value()) << aFraction;
        EXPECT_NEAR(aBandOnStart->First, 0.0, 1.0e-7);
        const double aTerminalFraction =
          aTangency->Root.Fraction + (anEndFraction - aTangency->Root.Fraction) * anIndex / 10.0;
        const auto aBandOnTerminal = aVisibleAt(aTerminalFraction);
        ASSERT_TRUE(aBandOnTerminal.has_value());
        EXPECT_NEAR(aBandOnTerminal->Last, anAngle, 1.0e-7);
      }
      const auto aBandAtEnd = aVisibleAt(anEndFraction);
      ASSERT_TRUE(aBandAtEnd.has_value());
      EXPECT_NEAR(aBandAtEnd->First, 0.0, 1.0e-7);
      EXPECT_NEAR(aBandAtEnd->Last, anAngle, 1.0e-7);
      const TopoDS_Vertex aStartCorner =
        BRepBuilderAPI_MakeVertex(aTightPlanarRibbon->Value(anEndU, 0.0)).Vertex();
      const TopoDS_Vertex aTerminalCorner =
        BRepBuilderAPI_MakeVertex(aTightPlanarRibbon->Value(anEndU, anAngle)).Vertex();
      const TopoDS_Edge       aTerminalEdge = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                          aTightPlanarFace,
                                                                          false,
                                                                          anAngle,
                                                                          aPlanarU,
                                                                          anEndU,
                                                                          aTerminalVertex,
                                                                          aTerminalCorner,
                                                                          aJoinTolerance);
      const TopoDS_Edge       anOuterEdge   = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                          aTightPlanarFace,
                                                                          true,
                                                                          anEndU,
                                                                          anAngle,
                                                                          0.0,
                                                                          aTerminalCorner,
                                                                          aStartCorner,
                                                                          aJoinTolerance);
      const TopoDS_Edge       anInitialEdge = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                          aTightPlanarFace,
                                                                          false,
                                                                          0.0,
                                                                          anEndU,
                                                                          aFoldU,
                                                                          aStartCorner,
                                                                          aFoldVertex,
                                                                          aJoinTolerance);
      BRepBuilderAPI_MakeWire aTrimWire;
      for (const TopoDS_Edge& aBoundary :
           {aPlanarRecontact, aFullFilletEdge, aJoin, aTerminalEdge, anOuterEdge, anInitialEdge})
      {
        aTrimWire.Add(aBoundary);
        ASSERT_TRUE(aTrimWire.IsDone());
      }
      ASSERT_TRUE(aTrimWire.Wire().Closed());
      BRepBuilderAPI_MakeFace aTrimmedFace(aTightPlanarRibbon, aTrimWire.Wire(), true);
      ASSERT_TRUE(aTrimmedFace.IsDone());
      EXPECT_TRUE(BRepCheck_Analyzer(aTrimmedFace.Face()).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(aTrimmedFace.Face(), false, true).IsValid());
      gp_Trsf aTerminalPlacement;
      aTerminalPlacement.SetRotation(anAxis, anAngle);
      aTerminalPlacement.SetTranslationPart(gp_Vec(aTerminalPlacement.TranslationPart())
                                            + (aRise * anAngle) * gp_Vec(anAxis.Direction()));
      const TopoDS_Face aTerminalCapSupport =
        TopoDS::Face(aFace.Moved(TopLoc_Location(aTerminalPlacement)));
      const TopoDS_Vertex aTorusRimTerminal =
        BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(1.0, anAngle)).Vertex();
      const TopoDS_Edge aComplementEdge = BRepSolidSweep::TorusPlaneTrim::MakeComplementEdge(
        aScaled,
        aFace,
        aTangency->Root.Face,
        aTorusRibbonFace,
        aTerminalCapSupport,
        anAxis,
        aRise,
        anAngle,
        aCapMeridian - aTorusSupport.FirstVParameter(),
        aTorusU,
        aTorusRimTerminal,
        aTerminalVertex,
        aJoinTolerance);
      ASSERT_FALSE(aComplementEdge.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(aComplementEdge).IsValid());
      double aComplementFirst, aComplementLast, aComplementRibbonFirst, aComplementRibbonLast,
        aComplementPlaneFirst, aComplementPlaneLast;
      const auto aComplementCurve =
        BRep_Tool::Curve(aComplementEdge, aComplementFirst, aComplementLast);
      const auto aComplementRibbonPCurve = BRep_Tool::CurveOnSurface(aComplementEdge,
                                                                     aTorusRibbonFace,
                                                                     aComplementRibbonFirst,
                                                                     aComplementRibbonLast);
      const auto aComplementPlanePCurve  = BRep_Tool::CurveOnSurface(aComplementEdge,
                                                                     aTerminalCapSupport,
                                                                     aComplementPlaneFirst,
                                                                     aComplementPlaneLast);
      ASSERT_FALSE(aComplementCurve.IsNull());
      ASSERT_FALSE(aComplementRibbonPCurve.IsNull());
      ASSERT_FALSE(aComplementPlanePCurve.IsNull());
      EXPECT_DOUBLE_EQ(aComplementFirst, aComplementRibbonFirst);
      EXPECT_DOUBLE_EQ(aComplementLast, aComplementRibbonLast);
      EXPECT_DOUBLE_EQ(aComplementFirst, aComplementPlaneFirst);
      EXPECT_DOUBLE_EQ(aComplementLast, aComplementPlaneLast);
      for (int anIndex = 0; anIndex <= 37; ++anIndex)
      {
        const double aLag =
          aComplementFirst + (aComplementLast - aComplementFirst) * anIndex / 37.0;
        const gp_Pnt aExact =
          aScaled.Recontact(aScaled.Root(aLag), aLag).Transformed(aTerminalPlacement);
        const gp_Pnt   aPoint    = aComplementCurve->Value(aLag);
        const gp_Pnt2d aRibbonUV = aComplementRibbonPCurve->Value(aLag),
                       aPlaneUV  = aComplementPlanePCurve->Value(aLag);
        EXPECT_LT(aPoint.Distance(aExact), aJoinTolerance);
        EXPECT_LT(aPoint.Distance(aTorusRibbon->Value(aRibbonUV.X(), aRibbonUV.Y())),
                  aJoinTolerance);
        EXPECT_LT(aPoint.Distance(
                    BRepAdaptor_Surface(aTerminalCapSupport).Value(aPlaneUV.X(), aPlaneUV.Y())),
                  aJoinTolerance);
      }
      const TopoDS_Vertex aConeStart =
        BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(0.0, 0.0)).Vertex();
      const TopoDS_Vertex aConeEnd =
        BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(0.0, anAngle)).Vertex();
      const TopoDS_Edge       aTorusInitial  = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                           aTorusRibbonFace,
                                                                           false,
                                                                           0.0,
                                                                           aTorusU,
                                                                           0.0,
                                                                           aJoinVertex,
                                                                           aConeStart,
                                                                           aJoinTolerance);
      const TopoDS_Edge       aConeJoin      = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                           aTorusRibbonFace,
                                                                           true,
                                                                           0.0,
                                                                           0.0,
                                                                           anAngle,
                                                                           aConeStart,
                                                                           aConeEnd,
                                                                           aJoinTolerance);
      const TopoDS_Edge       aTorusTerminal = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                           aTorusRibbonFace,
                                                                           false,
                                                                           anAngle,
                                                                           0.0,
                                                                           1.0,
                                                                           aConeEnd,
                                                                           aTorusRimTerminal,
                                                                           aJoinTolerance);
      BRepBuilderAPI_MakeWire aTorusWire;
      for (const TopoDS_Edge& aBoundary : {TopoDS::Edge(aJoin.Reversed()),
                                           aTorusInitial,
                                           aConeJoin,
                                           aTorusTerminal,
                                           aComplementEdge})
      {
        aTorusWire.Add(aBoundary);
        ASSERT_TRUE(aTorusWire.IsDone());
      }
      ASSERT_TRUE(aTorusWire.Wire().Closed());
      BRepBuilderAPI_MakeFace aTrimmedTorus(aTorusRibbon, aTorusWire.Wire(), true);
      ASSERT_TRUE(aTrimmedTorus.IsDone());
      EXPECT_TRUE(BRepCheck_Analyzer(aTrimmedTorus.Face()).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(aTrimmedTorus.Face(), false, true).IsValid());
      // Split the original cap circle at the exact recontact vertices. The
      // endpoint skins consume the very same edges as the moving ribbons.
      gp_Circ aCapCircle;
      double  aCircleFirst = 0.0, aCircleLast = 0.0;
      bool    hasCircle = false;
      for (TopExp_Explorer anExplorer(aFace, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
      {
        const BRepAdaptor_Curve aCapCircleCurve(TopoDS::Edge(anExplorer.Current()));
        if (aCapCircleCurve.GetType() == GeomAbs_Circle)
        {
          ASSERT_FALSE(hasCircle);
          hasCircle    = true;
          aCapCircle   = aCapCircleCurve.Circle();
          aCircleFirst = aCapCircleCurve.FirstParameter();
          aCircleLast  = aCapCircleCurve.LastParameter();
        }
      }
      ASSERT_TRUE(hasCircle);
      const gp_Pnt        aCircleStart   = ElCLib::Value(aCircleFirst, aCapCircle);
      const gp_Pnt        aCircleEnd     = ElCLib::Value(aCircleLast, aCapCircle);
      const gp_Pnt        aP             = BRep_Tool::Pnt(aStartCorner);
      const gp_Pnt        aCenter        = aCapCircle.Location();
      const bool          isLowFirst     = aP.Distance(aCircleStart) < aP.Distance(aCircleEnd);
      const double        aLowParameter  = isLowFirst ? aCircleFirst : aCircleLast;
      const double        aHighParameter = isLowFirst ? aCircleLast : aCircleFirst;
      const TopoDS_Vertex aLowInitial =
        BRepBuilderAPI_MakeVertex(ElCLib::Value(aLowParameter, aCapCircle)).Vertex();
      const TopoDS_Vertex aHighTerminal =
        BRepBuilderAPI_MakeVertex(
          ElCLib::Value(aHighParameter, aCapCircle).Transformed(aTerminalPlacement))
          .Vertex();
      const TopoDS_Vertex aCenterTerminal =
        BRepBuilderAPI_MakeVertex(aCenter.Transformed(aTerminalPlacement)).Vertex();
      const auto aSplitArc =
        [&](const gp_Circ& theCircle, const TopoDS_Vertex& theFirst, const TopoDS_Vertex& theLast) {
          const auto aParameter = [&](const TopoDS_Vertex& theVertex) {
            double       aValue  = ElCLib::Parameter(theCircle, BRep_Tool::Pnt(theVertex));
            const double aPeriod = 2.0 * std::acos(-1.0);
            aValue += aPeriod * std::round((0.5 * (aCircleFirst + aCircleLast) - aValue) / aPeriod);
            return aValue;
          };
          const double aFirstParameter = aParameter(theFirst), aLastParameter = aParameter(theLast);
          const bool   isForward = aFirstParameter < aLastParameter;
          BRepBuilderAPI_MakeEdge aMaker(new Geom_Circle(theCircle),
                                         isForward ? theFirst : theLast,
                                         isForward ? theLast : theFirst,
                                         std::min(aFirstParameter, aLastParameter),
                                         std::max(aFirstParameter, aLastParameter));
          if (!aMaker.IsDone())
          {
            throw Standard_ConstructionError("Could not split source rim arc");
          }
          return isForward ? aMaker.Edge() : TopoDS::Edge(aMaker.Edge().Reversed());
        };
      const TopoDS_Edge anInitialRadial = BRepBuilderAPI_MakeEdge(aStartCorner, aLowInitial).Edge();
      const TopoDS_Edge anInitialRim    = aSplitArc(aCapCircle, aLowInitial, aRimVertex);
      const TopoDS_Edge aTerminalRadial =
        BRepBuilderAPI_MakeEdge(aCenterTerminal, aTerminalCorner).Edge();
      const TopoDS_Edge aTerminalRim =
        aSplitArc(aCapCircle.Transformed(aTerminalPlacement), aTorusRimTerminal, aHighTerminal);
      const TopoDS_Edge aTerminalHighRadial =
        BRepBuilderAPI_MakeEdge(aHighTerminal, aCenterTerminal).Edge();
      BRepBuilderAPI_MakeWire anInitialCapWire;
      for (const TopoDS_Edge& aBoundary : {anInitialRadial,
                                           anInitialRim,
                                           TopoDS::Edge(aPlanarRecontact.Reversed()),
                                           TopoDS::Edge(anInitialEdge.Reversed())})
      {
        anInitialCapWire.Add(aBoundary);
        ASSERT_TRUE(anInitialCapWire.IsDone());
      }
      ASSERT_TRUE(anInitialCapWire.Wire().Closed());
      BRepBuilderAPI_MakeFace anInitialCap(aSurface.Plane(), anInitialCapWire.Wire(), true);
      ASSERT_TRUE(anInitialCap.IsDone());
      EXPECT_TRUE(BRepCheck_Analyzer(anInitialCap.Face()).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anInitialCap.Face(), false, true).IsValid());
      BRepBuilderAPI_MakeWire aTerminalCapWire;
      for (const TopoDS_Edge& aBoundary : {aTerminalRadial,
                                           TopoDS::Edge(aTerminalEdge.Reversed()),
                                           TopoDS::Edge(aComplementEdge.Reversed()),
                                           aTerminalRim,
                                           aTerminalHighRadial})
      {
        aTerminalCapWire.Add(aBoundary);
        ASSERT_TRUE(aTerminalCapWire.IsDone());
      }
      ASSERT_TRUE(aTerminalCapWire.Wire().Closed());
      BRepBuilderAPI_MakeFace aTerminalCap(BRepAdaptor_Surface(aTerminalCapSupport).Plane(),
                                           aTerminalCapWire.Wire(),
                                           true);
      ASSERT_TRUE(aTerminalCap.IsDone());
      EXPECT_TRUE(BRepCheck_Analyzer(aTerminalCap.Face()).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(aTerminalCap.Face(), false, true).IsValid());
      const TopoDS_Face aSourceTorusFace = aSectorDescriptor.FrontTorus;
      ASSERT_TRUE(aSourceTorusFace.IsSame(aTangency->Root.Face));
      const TopoDS_Face aTerminalTorusFace =
        TopoDS::Face(aSourceTorusFace.Moved(TopLoc_Location(aTerminalPlacement)));
      const auto     aDomain     = BRepSolidSweep::RectangularTorusTrim(aSourceTorusFace);
      const gp_Torus aSkinTorus  = BRepAdaptor_Surface(aSourceTorusFace).Torus();
      const gp_Torus aMovedTorus = BRepAdaptor_Surface(aTerminalTorusFace).Torus();
      // The sector's low and high angular bounds come from its original
      // trim, with the choice checked against the cap's canonical corners.
      double aLowU = aDomain.U0, aHighU = aDomain.U1;
      if (ElSLib::Value(aLowU, aDomain.V1, aSkinTorus).Distance(BRep_Tool::Pnt(aLowInitial))
          > ElSLib::Value(aHighU, aDomain.V1, aSkinTorus).Distance(BRep_Tool::Pnt(aLowInitial)))
      {
        std::swap(aLowU, aHighU);
      }
      ASSERT_LT(ElSLib::Value(aLowU, aDomain.V1, aSkinTorus).Distance(BRep_Tool::Pnt(aLowInitial)),
                aJoinTolerance);
      ASSERT_LT(
        ElSLib::Value(aHighU, aDomain.V1, aMovedTorus).Distance(BRep_Tool::Pnt(aHighTerminal)),
        aJoinTolerance);
      double aGeneratorU, aGeneratorV;
      ElSLib::Parameters(aSkinTorus, BRep_Tool::Pnt(aConeStart), aGeneratorU, aGeneratorV);
      aGeneratorU +=
        2.0 * std::acos(-1.0)
        * std::round((0.5 * (aDomain.U0 + aDomain.U1) - aGeneratorU) / (2.0 * std::acos(-1.0)));
      ASSERT_GT(aGeneratorU, aDomain.U0);
      ASSERT_LT(aGeneratorU, aDomain.U1);
      const TopoDS_Vertex aLowCone =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aLowU, aDomain.V0, aSkinTorus)).Vertex();
      const TopoDS_Vertex aHighCone =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aHighU, aDomain.V0, aMovedTorus)).Vertex();
      const auto aTorusIso = [&](const gp_Torus&      theTorus,
                                 bool                 isConstantU,
                                 double               theConstant,
                                 double               theFirst,
                                 double               theLast,
                                 const TopoDS_Vertex& theFrom,
                                 const TopoDS_Vertex& theTo) {
        const occ::handle<Geom_ToroidalSurface> aSupport = new Geom_ToroidalSurface(theTorus);
        const auto aCurve = isConstantU ? aSupport->UIso(theConstant) : aSupport->VIso(theConstant);
        const bool isForward = theFirst < theLast;
        BRepBuilderAPI_MakeEdge aMaker(aCurve,
                                       isForward ? theFrom : theTo,
                                       isForward ? theTo : theFrom,
                                       std::min(theFirst, theLast),
                                       std::max(theFirst, theLast));
        if (!aMaker.IsDone())
        {
          throw Standard_ConstructionError("Could not split source torus iso");
        }
        return isForward ? aMaker.Edge() : TopoDS::Edge(aMaker.Edge().Reversed());
      };
      const TopoDS_Edge anInitialConeArc =
        aTorusIso(aSkinTorus, false, aDomain.V0, aLowU, aGeneratorU, aLowCone, aConeStart);
      const TopoDS_Edge anInitialSideArc =
        aTorusIso(aSkinTorus, true, aLowU, aDomain.V1, aDomain.V0, aLowInitial, aLowCone);
      const TopoDS_Edge aTerminalConeArc =
        aTorusIso(aMovedTorus, false, aDomain.V0, aGeneratorU, aHighU, aConeEnd, aHighCone);
      const TopoDS_Edge aTerminalSideArc =
        aTorusIso(aMovedTorus, true, aHighU, aDomain.V0, aDomain.V1, aHighCone, aHighTerminal);
      for (const TopoDS_Edge& anInitialTorusEdge :
           {anInitialConeArc, aTorusInitial, anInitialRim, anInitialSideArc})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachTorusPCurve(anInitialTorusEdge,
                                                                      aSourceTorusFace,
                                                                      aJoinTolerance));
      }
      for (const TopoDS_Edge& aTerminalTorusEdge :
           {aTerminalConeArc, aTerminalSideArc, aTerminalRim, aTorusTerminal})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachTorusPCurve(aTerminalTorusEdge,
                                                                      aTerminalTorusFace,
                                                                      aJoinTolerance));
      }
      BRepBuilderAPI_MakeWire anInitialTorusWire;
      for (const TopoDS_Edge& aBoundary : {anInitialConeArc,
                                           TopoDS::Edge(aTorusInitial.Reversed()),
                                           TopoDS::Edge(aFullFilletEdge.Reversed()),
                                           TopoDS::Edge(anInitialRim.Reversed()),
                                           anInitialSideArc})
      {
        anInitialTorusWire.Add(aBoundary);
        ASSERT_TRUE(anInitialTorusWire.IsDone());
      }
      BRepBuilderAPI_MakeWire aTerminalTorusWire;
      for (const TopoDS_Edge& aBoundary : {aTerminalConeArc,
                                           aTerminalSideArc,
                                           TopoDS::Edge(aTerminalRim.Reversed()),
                                           TopoDS::Edge(aTorusTerminal.Reversed())})
      {
        aTerminalTorusWire.Add(aBoundary);
        ASSERT_TRUE(aTerminalTorusWire.IsDone());
      }
      ASSERT_TRUE(anInitialTorusWire.Wire().Closed());
      ASSERT_TRUE(aTerminalTorusWire.Wire().Closed());
      const TopoDS_Face anInitialSkin =
        FiniteTopology::MakeSkin(aSourceTorusFace, anInitialTorusWire.Wire(), aJoinTolerance);
      const TopoDS_Face aTerminalSkin =
        FiniteTopology::MakeSkin(aTerminalTorusFace, aTerminalTorusWire.Wire(), aJoinTolerance);
      EXPECT_TRUE(BRepCheck_Analyzer(anInitialSkin).IsValid());
      EXPECT_TRUE(BRepCheck_Analyzer(aTerminalSkin).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anInitialSkin, false, true).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(aTerminalSkin, false, true).IsValid());
      // Anchor endpoint orientation to the original outward source faces, and
      // orient each moving ribbon by the shared boundary use.
      TopoDS_Face anOrientedInitialCap  = anInitialCap.Face(),
                  anOrientedTerminalCap = aTerminalCap.Face();
      anOrientedInitialCap.Orientation(aFace.Orientation());
      anOrientedTerminalCap.Orientation(aFace.Orientation());
      TopoDS_Face anOrientedInitialSkin = anInitialSkin, anOrientedTerminalSkin = aTerminalSkin;
      anOrientedInitialSkin.Orientation(aSourceTorusFace.Orientation());
      anOrientedTerminalSkin.Orientation(aSourceTorusFace.Orientation());
      TopoDS_Face anOrientedPlanarRibbon = aTrimmedFace.Face(),
                  anOrientedTorusRibbon  = aTrimmedTorus.Face();
      if (FiniteTopology::EdgeUse(anOrientedPlanarRibbon, aPlanarRecontact)
          == FiniteTopology::EdgeUse(anOrientedInitialCap, aPlanarRecontact))
      {
        anOrientedPlanarRibbon.Reverse();
      }
      if (FiniteTopology::EdgeUse(anOrientedTorusRibbon, aJoin)
          == FiniteTopology::EdgeUse(anOrientedPlanarRibbon, aJoin))
      {
        anOrientedTorusRibbon.Reverse();
      }
      const std::array<TopoDS_Face, 6> aPatchFaces = {anOrientedPlanarRibbon,
                                                      anOrientedTorusRibbon,
                                                      anOrientedInitialCap,
                                                      anOrientedTerminalCap,
                                                      anOrientedInitialSkin,
                                                      anOrientedTerminalSkin};
      BRep_Builder                     aPatchBuilder;
      TopoDS_Shell                     aPatch;
      aPatchBuilder.MakeShell(aPatch);
      for (const TopoDS_Face& aPatchFace : aPatchFaces)
      {
        EXPECT_TRUE(BRepCheck_Analyzer(aPatchFace).IsValid());
        aPatchBuilder.Add(aPatch, aPatchFace);
      }
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aPatchEdges, aPatchVertices;
      TopExp::MapShapes(aPatch, TopAbs_EDGE, aPatchEdges);
      TopExp::MapShapes(aPatch, TopAbs_VERTEX, aPatchVertices);
      EXPECT_EQ(aPatchEdges.Extent(), 19);
      EXPECT_EQ(aPatchVertices.Extent(), 14);
      int aSharedCount = 0, aBoundaryCount = 0;
      for (int anIndex = 1; anIndex <= aPatchEdges.Extent(); ++anIndex)
      {
        int aForwardCount = 0, aReverseCount = 0;
        for (TopExp_Explorer anExplorer(aPatch, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
        {
          if (!anExplorer.Current().IsSame(aPatchEdges(anIndex)))
          {
            continue;
          }
          if (anExplorer.Current().Orientation() == TopAbs_FORWARD)
          {
            ++aForwardCount;
          }
          if (anExplorer.Current().Orientation() == TopAbs_REVERSED)
          {
            ++aReverseCount;
          }
        }
        if (aForwardCount + aReverseCount == 1)
        {
          ++aBoundaryCount;
        }
        else
        {
          ++aSharedCount;
          EXPECT_EQ(aForwardCount, 1) << anIndex;
          EXPECT_EQ(aReverseCount, 1) << anIndex;
        }
      }
      EXPECT_EQ(aSharedCount, 10);
      EXPECT_EQ(aBoundaryCount, 9);
      BRepBuilderAPI_MakeWire anOuterPatchWire;
      for (const TopoDS_Edge& anOuterPatchEdge : {anInitialRadial,
                                                  anInitialSideArc,
                                                  anInitialConeArc,
                                                  aConeJoin,
                                                  aTerminalConeArc,
                                                  aTerminalSideArc,
                                                  aTerminalHighRadial,
                                                  aTerminalRadial,
                                                  anOuterEdge})
      {
        ASSERT_TRUE(aPatchEdges.Contains(anOuterPatchEdge));
        anOuterPatchWire.Add(anOuterPatchEdge);
        ASSERT_TRUE(anOuterPatchWire.IsDone());
      }
      EXPECT_TRUE(anOuterPatchWire.Wire().Closed());
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      // Extend the patch across the smooth cone and its exact endpoint skins.
      const TopoDS_Face aConeSource = aSectorDescriptor.Cone;
      const TopoDS_Face aConeMoved =
        TopoDS::Face(aConeSource.Moved(TopLoc_Location(aTerminalPlacement)));
      const auto    aConeDomain       = BRepSolidSweep::RectangularRevolvedTrim(aConeSource);
      const gp_Cone aConeSupport      = BRepAdaptor_Surface(aConeSource).Cone();
      const gp_Cone aConeMovedSupport = BRepAdaptor_Surface(aConeMoved).Cone();
      const auto    aConeGenerators =
        BRepSolidSweep::FitRevolvedGenerators(aConeSource, aVelocity, 0.05 * aJoinTolerance, 513);
      ASSERT_EQ(aConeGenerators.size(), 1u);
      const auto   aConeGenerator = aConeGenerators.front();
      const double aConeBackU     = aConeGenerator->FirstParameter(),
                   aConeFrontU    = aConeGenerator->LastParameter();
      ASSERT_LT(aConeGenerator->Value(aConeFrontU).Distance(BRep_Tool::Pnt(aConeStart)),
                0.1 * aJoinTolerance);
      const auto        aConeRibbon = BRepSolidSweep::FitScrewContactRibbon(aConeGenerator,
                                                                            anAxis,
                                                                            aRise,
                                                                            anAngle,
                                                                            0.05 * aJoinTolerance);
      const TopoDS_Face aConeRibbonSupport =
        BRepBuilderAPI_MakeFace(aConeRibbon, Precision::Confusion()).Face();
      // Synchronize an existing boundary with a second ribbon iso. The two
      // Hermite fits use the same exact screw trajectory and bounded error.
      FiniteTopology::AttachIso(aConeJoin,
                                aConeRibbonSupport,
                                gp_Pnt2d(aConeFrontU, 0.),
                                gp_Pnt2d(aConeFrontU, anAngle),
                                aJoinTolerance);
      const TopoDS_Vertex aBackGeneratorStart =
        BRepBuilderAPI_MakeVertex(aConeRibbon->Value(aConeBackU, 0.)).Vertex();
      const TopoDS_Vertex aBackGeneratorEnd =
        BRepBuilderAPI_MakeVertex(aConeRibbon->Value(aConeBackU, anAngle)).Vertex();
      const TopoDS_Edge       aConeInitial  = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                          aConeRibbonSupport,
                                                                          false,
                                                                          0.,
                                                                          aConeFrontU,
                                                                          aConeBackU,
                                                                          aConeStart,
                                                                          aBackGeneratorStart,
                                                                          aJoinTolerance);
      const TopoDS_Edge       aConeBackJoin = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                          aConeRibbonSupport,
                                                                          true,
                                                                          aConeBackU,
                                                                          0.,
                                                                          anAngle,
                                                                          aBackGeneratorStart,
                                                                          aBackGeneratorEnd,
                                                                          aJoinTolerance);
      const TopoDS_Edge       aConeTerminal = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                          aConeRibbonSupport,
                                                                          false,
                                                                          anAngle,
                                                                          aConeBackU,
                                                                          aConeFrontU,
                                                                          aBackGeneratorEnd,
                                                                          aConeEnd,
                                                                          aJoinTolerance);
      BRepBuilderAPI_MakeWire aConeRibbonWire;
      for (const TopoDS_Edge& aBoundary :
           {aConeInitial, aConeBackJoin, aConeTerminal, TopoDS::Edge(aConeJoin.Reversed())})
      {
        aConeRibbonWire.Add(aBoundary);
        ASSERT_TRUE(aConeRibbonWire.IsDone());
      }
      ASSERT_TRUE(aConeRibbonWire.Wire().Closed());
      BRepBuilderAPI_MakeFace aConeFace(aConeRibbon, aConeRibbonWire.Wire(), true);
      ASSERT_TRUE(aConeFace.IsDone());
      TopoDS_Face anOrientedCone = aConeFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedCone, aConeJoin)
          == FiniteTopology::EdgeUse(anOrientedTorusRibbon, aConeJoin))
      {
        anOrientedCone.Reverse();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedCone).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedCone, false, true).IsValid());
      double aConeBackAzimuth, aConeBackMeridian;
      ElSLib::Parameters(aConeSupport,
                         BRep_Tool::Pnt(aBackGeneratorStart),
                         aConeBackAzimuth,
                         aConeBackMeridian);
      aConeBackAzimuth +=
        2. * aPi
        * std::round((0.5 * (aConeDomain.U0 + aConeDomain.U1) - aConeBackAzimuth) / (2. * aPi));
      ASSERT_GT(aConeBackAzimuth, aConeDomain.U0);
      ASSERT_LT(aConeBackAzimuth, aConeDomain.U1);
      ASSERT_NEAR(aConeBackMeridian, aConeDomain.V0, aJoinTolerance);
      const TopoDS_Vertex aLowBackCone =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aConeDomain.U0, aConeDomain.V0, aConeSupport))
          .Vertex();
      const TopoDS_Vertex aHighBackCone =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aConeDomain.U1, aConeDomain.V0, aConeMovedSupport))
          .Vertex();
      ASSERT_LT(ElSLib::Value(aConeDomain.U0, aConeDomain.V1, aConeSupport)
                  .Distance(BRep_Tool::Pnt(aLowCone)),
                aJoinTolerance);
      ASSERT_LT(ElSLib::Value(aConeDomain.U1, aConeDomain.V1, aConeMovedSupport)
                  .Distance(BRep_Tool::Pnt(aHighCone)),
                aJoinTolerance);
      const occ::handle<Geom_ConicalSurface> anInitialConeSupport =
        new Geom_ConicalSurface(aConeSupport);
      const occ::handle<Geom_ConicalSurface> aTerminalConeSupport =
        new Geom_ConicalSurface(aConeMovedSupport);
      const TopoDS_Edge anInitialBackArc =
        BRepBuilderAPI_MakeEdge(anInitialConeSupport->VIso(aConeDomain.V0),
                                aLowBackCone,
                                aBackGeneratorStart,
                                aConeDomain.U0,
                                aConeBackAzimuth)
          .Edge();
      const TopoDS_Edge aTerminalBackArc =
        BRepBuilderAPI_MakeEdge(aTerminalConeSupport->VIso(aConeDomain.V0),
                                aBackGeneratorEnd,
                                aHighBackCone,
                                aConeBackAzimuth,
                                aConeDomain.U1)
          .Edge();
      const TopoDS_Edge anInitialConeSide = BRepBuilderAPI_MakeEdge(aLowCone, aLowBackCone).Edge();
      const TopoDS_Edge aTerminalConeSide =
        BRepBuilderAPI_MakeEdge(aHighBackCone, aHighCone).Edge();
      for (const TopoDS_Edge& anInitialConeEdge :
           {anInitialBackArc, aConeInitial, anInitialConeArc, anInitialConeSide})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anInitialConeEdge,
                                                                         aConeSource,
                                                                         aJoinTolerance));
      }
      for (const TopoDS_Edge& aTerminalConeEdge :
           {aTerminalBackArc, aTerminalConeSide, aTerminalConeArc, aConeTerminal})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(aTerminalConeEdge,
                                                                         aConeMoved,
                                                                         aJoinTolerance));
      }
      const TopoDS_Wire anInitialConeWire =
        FiniteTopology::MakeClosedWire({anInitialBackArc,
                                        TopoDS::Edge(aConeInitial.Reversed()),
                                        TopoDS::Edge(anInitialConeArc.Reversed()),
                                        anInitialConeSide});
      const TopoDS_Wire aTerminalConeWire =
        FiniteTopology::MakeClosedWire({aTerminalBackArc,
                                        aTerminalConeSide,
                                        TopoDS::Edge(aTerminalConeArc.Reversed()),
                                        TopoDS::Edge(aConeTerminal.Reversed())});
      TopoDS_Face anInitialConeSkin =
                    FiniteTopology::MakeSkin(aConeSource, anInitialConeWire, aJoinTolerance),
                  aTerminalConeSkin =
                    FiniteTopology::MakeSkin(aConeMoved, aTerminalConeWire, aJoinTolerance);
      anInitialConeSkin.Orientation(aConeSource.Orientation());
      aTerminalConeSkin.Orientation(aConeMoved.Orientation());
      EXPECT_TRUE(BRepCheck_Analyzer(anInitialConeSkin).IsValid());
      EXPECT_TRUE(BRepCheck_Analyzer(aTerminalConeSkin).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anInitialConeSkin, false, true).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(aTerminalConeSkin, false, true).IsValid());
      for (int anIndex = 1; anIndex <= 19; ++anIndex)
      {
        const double aV = aConeDomain.V0 + (aConeDomain.V1 - aConeDomain.V0) * anIndex / 20.;
        const auto   aRoots =
          BRepSolidSweep::RevolvedScrewContactRoots(aConeSource, anAxis, aRise, aV);
        int aRootCount = 0;
        for (const auto& aRoot : aRoots)
        {
          if (!aRoot)
          {
            continue;
          }
          ++aRootCount;
          const gp_Pnt aPoint           = ElSLib::Value(*aRoot, aV, aConeSupport);
          const auto   aConeContactBand = BRepSolidSweep::FiniteContactBand(
            anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, anAngle, true),
            anAngle);
          ASSERT_TRUE(aConeContactBand.has_value());
          EXPECT_NEAR(aConeContactBand->First, 0., 1.e-7);
          EXPECT_NEAR(aConeContactBand->Last, anAngle, 1.e-7);
          const GeomAPI_ProjectPointOnCurve aProject(aPoint, aConeGenerator);
          ASSERT_GT(aProject.NbPoints(), 0);
          EXPECT_LT(aProject.LowerDistance(), aJoinTolerance);
          const double aU = aProject.LowerDistanceParameter();
          EXPECT_EQ(BRepClass_FaceClassifier(anOrientedCone,
                                             gp_Pnt2d(aU, 0.5 * anAngle),
                                             Precision::PConfusion())
                      .State(),
                    TopAbs_IN);
        }
        EXPECT_EQ(aRootCount, 1);
      }
      // The low front radial edge and the spindle edge are sharp contacts
      // with no finite-motion interruption. Carry the shared helix at P and
      // the exact endpoint radial edge into the adjacent two ribbons.
      const TopoDS_Vertex aCenterInitial = BRepBuilderAPI_MakeVertex(aCenter).Vertex();
      const occ::handle<Geom_TrimmedCurve> aRadialGenerator = GC_MakeSegment(aCenter, aP).Value();
      const double                         aRadialFirst     = aRadialGenerator->FirstParameter(),
                                           aRadialLast      = aRadialGenerator->LastParameter();
      const auto aRadialRibbon = BRepSolidSweep::FitScrewContactRibbon(aRadialGenerator,
                                                                       anAxis,
                                                                       aRise,
                                                                       anAngle,
                                                                       0.05 * aJoinTolerance);
      const TopoDS_Face aRadialSupport =
        BRepBuilderAPI_MakeFace(aRadialRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(anOuterEdge,
                                aRadialSupport,
                                gp_Pnt2d(aRadialLast, 0.),
                                gp_Pnt2d(aRadialLast, anAngle),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aTerminalRadial,
                                aRadialSupport,
                                gp_Pnt2d(aRadialFirst, anAngle),
                                gp_Pnt2d(aRadialLast, anAngle),
                                aJoinTolerance);
      const TopoDS_Edge aRadialInitial = FiniteTopology::MakeIsoEdge(aRadialRibbon,
                                                                     aRadialSupport,
                                                                     false,
                                                                     0.,
                                                                     aRadialFirst,
                                                                     aRadialLast,
                                                                     aCenterInitial,
                                                                     aStartCorner,
                                                                     aJoinTolerance);
      const TopoDS_Edge aCenterJoin    = FiniteTopology::MakeIsoEdge(aRadialRibbon,
                                                                     aRadialSupport,
                                                                     true,
                                                                     aRadialFirst,
                                                                     0.,
                                                                     anAngle,
                                                                     aCenterInitial,
                                                                     aCenterTerminal,
                                                                     aJoinTolerance);
      const TopoDS_Wire aRadialWire =
        FiniteTopology::MakeClosedWire({aRadialInitial,
                                        TopoDS::Edge(anOuterEdge.Reversed()),
                                        TopoDS::Edge(aTerminalRadial.Reversed()),
                                        TopoDS::Edge(aCenterJoin.Reversed())});
      BRepBuilderAPI_MakeFace aRadialFace(aRadialRibbon, aRadialWire, true);
      ASSERT_TRUE(aRadialFace.IsDone());
      TopoDS_Face anOrientedRadial = aRadialFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedRadial, anOuterEdge)
          == FiniteTopology::EdgeUse(anOrientedPlanarRibbon, anOuterEdge))
      {
        anOrientedRadial.Reverse();
      }
      const TopoDS_Vertex aBackCenterInitial = BRepBuilderAPI_MakeVertex(aBase).Vertex();
      const TopoDS_Vertex aBackCenterTerminal =
        BRepBuilderAPI_MakeVertex(aBase.Transformed(aTerminalPlacement)).Vertex();
      const occ::handle<Geom_TrimmedCurve> aSpindleGenerator =
        GC_MakeSegment(aCenter, aBase).Value();
      const double aSpindleFirst  = aSpindleGenerator->FirstParameter(),
                   aSpindleLast   = aSpindleGenerator->LastParameter();
      const auto   aSpindleRibbon = BRepSolidSweep::FitScrewContactRibbon(aSpindleGenerator,
                                                                          anAxis,
                                                                          aRise,
                                                                          anAngle,
                                                                          0.05 * aJoinTolerance);
      const TopoDS_Face aSpindleRibbonSupport =
        BRepBuilderAPI_MakeFace(aSpindleRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(aCenterJoin,
                                aSpindleRibbonSupport,
                                gp_Pnt2d(aSpindleFirst, 0.),
                                gp_Pnt2d(aSpindleFirst, anAngle),
                                aJoinTolerance);
      const TopoDS_Edge aSpindleInitial  = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                       aSpindleRibbonSupport,
                                                                       false,
                                                                       0.,
                                                                       aSpindleFirst,
                                                                       aSpindleLast,
                                                                       aCenterInitial,
                                                                       aBackCenterInitial,
                                                                       aJoinTolerance);
      const TopoDS_Edge aSpindleBackJoin = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                       aSpindleRibbonSupport,
                                                                       true,
                                                                       aSpindleLast,
                                                                       0.,
                                                                       anAngle,
                                                                       aBackCenterInitial,
                                                                       aBackCenterTerminal,
                                                                       aJoinTolerance);
      const TopoDS_Edge aSpindleTerminal = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                       aSpindleRibbonSupport,
                                                                       false,
                                                                       anAngle,
                                                                       aSpindleLast,
                                                                       aSpindleFirst,
                                                                       aBackCenterTerminal,
                                                                       aCenterTerminal,
                                                                       aJoinTolerance);
      const TopoDS_Wire aSpindleWire =
        FiniteTopology::MakeClosedWire({aSpindleInitial,
                                        aSpindleBackJoin,
                                        aSpindleTerminal,
                                        TopoDS::Edge(aCenterJoin.Reversed())});
      BRepBuilderAPI_MakeFace aSpindleFace(aSpindleRibbon, aSpindleWire, true);
      ASSERT_TRUE(aSpindleFace.IsDone());
      TopoDS_Face anOrientedSpindle = aSpindleFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedSpindle, aCenterJoin)
          == FiniteTopology::EdgeUse(anOrientedRadial, aCenterJoin))
      {
        anOrientedSpindle.Reverse();
      }
      for (const auto& aSharpGenerator : {aRadialGenerator, aSpindleGenerator})
      {
        for (int anIndex = 1; anIndex <= 19; ++anIndex)
        {
          const double aParameter =
            aSharpGenerator->FirstParameter()
            + (aSharpGenerator->LastParameter() - aSharpGenerator->FirstParameter()) * anIndex
                / 20.;
          const auto aSharpContactBand = BRepSolidSweep::FiniteContactBand(
            anOracle
              .Occupied(aSharpGenerator->Value(aParameter), anAxis, aRise, -anAngle, anAngle, true),
            anAngle);
          ASSERT_TRUE(aSharpContactBand.has_value());
          EXPECT_NEAR(aSharpContactBand->First, 0., 1.e-7);
          EXPECT_NEAR(aSharpContactBand->Last, anAngle, 1.e-7);
        }
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedRadial).IsValid());
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedSpindle).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedRadial, false, true).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedSpindle, false, true).IsValid());
      // Both radial side planes keep the complete source region at one end.
      // Split their back edges at the actual normal-velocity roots so the
      // next contact patches can reuse these boundaries without sewing.
      const TopoDS_Face& aBackTorusFace = aSectorDescriptor.BackTorus;
      const TopoDS_Face& aBackPlaneFace = aSectorDescriptor.BackCap;
      const TopoDS_Face& aLowSideFace   = aSectorDescriptor.LowSide;
      const TopoDS_Face& aHighSideFace  = aSectorDescriptor.HighSide;
      const TopoDS_Face  aBackTorusMoved =
        TopoDS::Face(aBackTorusFace.Moved(TopLoc_Location(aTerminalPlacement)));
      const TopoDS_Face aHighSideMoved =
        TopoDS::Face(aHighSideFace.Moved(TopLoc_Location(aTerminalPlacement)));
      const auto     aBackDomain     = BRepSolidSweep::RectangularTorusTrim(aBackTorusFace);
      const gp_Torus aBackTorus      = BRepAdaptor_Surface(aBackTorusFace).Torus();
      const gp_Torus aBackMovedTorus = BRepAdaptor_Surface(aBackTorusMoved).Torus();
      ASSERT_LT(ElSLib::Value(aBackDomain.U0, aBackDomain.V1, aBackTorus)
                  .Distance(BRep_Tool::Pnt(aLowBackCone)),
                aJoinTolerance);
      ASSERT_LT(ElSLib::Value(aBackDomain.U1, aBackDomain.V1, aBackMovedTorus)
                  .Distance(BRep_Tool::Pnt(aHighBackCone)),
                aJoinTolerance);
      const double aLowBackFilletV  = BRepSolidSweep::RoundedSectorTorusSideContact(aBackTorusFace,
                                                                                    aBackDomain,
                                                                                    aVelocity,
                                                                                    aBackDomain.U0),
                   aHighBackFilletV = BRepSolidSweep::RoundedSectorTorusSideContact(aBackTorusFace,
                                                                                    aBackDomain,
                                                                                    aVelocity,
                                                                                    aBackDomain.U1);
      EXPECT_NEAR(aLowBackFilletV - aBackDomain.V0, 0.518450222184, 1.e-8);
      EXPECT_NEAR(aHighBackFilletV - aBackDomain.V0, 0.250230135699, 1.e-8);
      const TopoDS_Vertex aLowBackFillet =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U0, aLowBackFilletV, aBackTorus))
          .Vertex();
      const TopoDS_Vertex aHighBackFillet =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U1, aHighBackFilletV, aBackMovedTorus))
          .Vertex();
      const TopoDS_Vertex aLowBackRim =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U0, aBackDomain.V0, aBackTorus))
          .Vertex();
      const TopoDS_Vertex aHighBackRim =
        BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U1, aBackDomain.V0, aBackMovedTorus))
          .Vertex();
      gp_Vec aBackNormal(BRepAdaptor_Surface(aBackPlaneFace).Plane().Axis().Direction());
      if (aBackPlaneFace.Orientation() == TopAbs_REVERSED)
      {
        aBackNormal.Reverse();
      }
      const double aBackCenterSpeed = aBackNormal.Dot(aVelocity.At(aBase));
      const double aLowBackSpeed    = aBackNormal.Dot(aVelocity.At(BRep_Tool::Pnt(aLowBackRim)));
      ASSERT_LT(aBackCenterSpeed * aLowBackSpeed, 0.);
      const double aBackRadialFraction = aBackCenterSpeed / (aBackCenterSpeed - aLowBackSpeed);
      EXPECT_NEAR(aBackRadialFraction * aBack, 2.54832257981, 1.e-8);
      const TopoDS_Vertex aLowBackRadial =
        BRepBuilderAPI_MakeVertex(
          aBase.Translated(aBackRadialFraction * gp_Vec(aBase, BRep_Tool::Pnt(aLowBackRim))))
          .Vertex();
      const TopoDS_Edge anInitialBackFilletSide  = aTorusIso(aBackTorus,
                                                             true,
                                                             aBackDomain.U0,
                                                             aBackDomain.V1,
                                                             aLowBackFilletV,
                                                             aLowBackCone,
                                                             aLowBackFillet);
      const TopoDS_Edge anInitialBackFilletSharp = aTorusIso(aBackTorus,
                                                             true,
                                                             aBackDomain.U0,
                                                             aLowBackFilletV,
                                                             aBackDomain.V0,
                                                             aLowBackFillet,
                                                             aLowBackRim);
      const TopoDS_Edge anInitialBackRadialSharp =
        BRepBuilderAPI_MakeEdge(aLowBackRim, aLowBackRadial).Edge();
      const TopoDS_Edge anInitialBackRadial =
        BRepBuilderAPI_MakeEdge(aLowBackRadial, aBackCenterInitial).Edge();
      const TopoDS_Edge aTerminalBackFilletSide  = aTorusIso(aBackMovedTorus,
                                                             true,
                                                             aBackDomain.U1,
                                                             aHighBackFilletV,
                                                             aBackDomain.V1,
                                                             aHighBackFillet,
                                                             aHighBackCone);
      const TopoDS_Edge aTerminalBackFilletSharp = aTorusIso(aBackMovedTorus,
                                                             true,
                                                             aBackDomain.U1,
                                                             aBackDomain.V0,
                                                             aHighBackFilletV,
                                                             aHighBackRim,
                                                             aHighBackFillet);
      const TopoDS_Edge aTerminalBackRadial =
        BRepBuilderAPI_MakeEdge(aBackCenterTerminal, aHighBackRim).Edge();
      const TopoDS_Wire aLowSideWire =
        FiniteTopology::MakeClosedWire({aRadialInitial,
                                        anInitialRadial,
                                        anInitialSideArc,
                                        anInitialConeSide,
                                        anInitialBackFilletSide,
                                        anInitialBackFilletSharp,
                                        anInitialBackRadialSharp,
                                        anInitialBackRadial,
                                        TopoDS::Edge(aSpindleInitial.Reversed())});
      const TopoDS_Wire aHighSideWire =
        FiniteTopology::MakeClosedWire({aTerminalBackRadial,
                                        aTerminalBackFilletSharp,
                                        aTerminalBackFilletSide,
                                        aTerminalConeSide,
                                        aTerminalSideArc,
                                        aTerminalHighRadial,
                                        TopoDS::Edge(aSpindleTerminal.Reversed())});
      BRepBuilderAPI_MakeFace aLowSide(BRepAdaptor_Surface(aLowSideFace).Plane(),
                                       aLowSideWire,
                                       true);
      BRepBuilderAPI_MakeFace aHighSide(BRepAdaptor_Surface(aHighSideMoved).Plane(),
                                        aHighSideWire,
                                        true);
      ASSERT_TRUE(aLowSide.IsDone());
      ASSERT_TRUE(aHighSide.IsDone());
      TopoDS_Face anOrientedLowSide = aLowSide.Face(), anOrientedHighSide = aHighSide.Face();
      anOrientedLowSide.Orientation(aLowSideFace.Orientation());
      anOrientedHighSide.Orientation(aHighSideMoved.Orientation());
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedLowSide).IsValid());
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedHighSide).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedLowSide, false, true).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedHighSide, false, true).IsValid());
      for (const TopoDS_Face& aFacePatch : {anOrientedCone,
                                            anInitialConeSkin,
                                            aTerminalConeSkin,
                                            anOrientedRadial,
                                            anOrientedSpindle,
                                            anOrientedLowSide,
                                            anOrientedHighSide})
      {
        aPatchBuilder.Add(aPatch, aFacePatch);
      }
      aPatchEdges.Clear();
      aPatchVertices.Clear();
      TopExp::MapShapes(aPatch, TopAbs_EDGE, aPatchEdges);
      TopExp::MapShapes(aPatch, TopAbs_VERTEX, aPatchVertices);
      EXPECT_EQ(aPatchEdges.Extent(), 38);
      EXPECT_EQ(aPatchVertices.Extent(), 26);
      int anExtendedShared = 0, anExtendedBoundary = 0;
      for (int anIndex = 1; anIndex <= aPatchEdges.Extent(); ++anIndex)
      {
        int aForwardCount = 0, aReverseCount = 0;
        for (TopExp_Explorer anExplorer(aPatch, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
        {
          if (!anExplorer.Current().IsSame(aPatchEdges(anIndex)))
          {
            continue;
          }
          if (anExplorer.Current().Orientation() == TopAbs_FORWARD)
          {
            ++aForwardCount;
          }
          else if (anExplorer.Current().Orientation() == TopAbs_REVERSED)
          {
            ++aReverseCount;
          }
        }
        if (aForwardCount + aReverseCount == 1)
        {
          ++anExtendedBoundary;
        }
        else
        {
          ++anExtendedShared;
          EXPECT_EQ(aForwardCount, 1) << anIndex;
          EXPECT_EQ(aReverseCount, 1) << anIndex;
        }
      }
      EXPECT_EQ(anExtendedShared, 27);
      EXPECT_EQ(anExtendedBoundary, 11);
      const TopoDS_Wire aRemainingWire =
        FiniteTopology::MakeClosedWire({TopoDS::Edge(anInitialBackRadial.Reversed()),
                                        TopoDS::Edge(anInitialBackRadialSharp.Reversed()),
                                        TopoDS::Edge(anInitialBackFilletSharp.Reversed()),
                                        TopoDS::Edge(anInitialBackFilletSide.Reversed()),
                                        anInitialBackArc,
                                        aConeBackJoin,
                                        aTerminalBackArc,
                                        TopoDS::Edge(aTerminalBackFilletSide.Reversed()),
                                        TopoDS::Edge(aTerminalBackFilletSharp.Reversed()),
                                        TopoDS::Edge(aTerminalBackRadial.Reversed()),
                                        TopoDS::Edge(aSpindleBackJoin.Reversed())});
      EXPECT_TRUE(aRemainingWire.Closed());
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      // Verify both exact cone sector skins at stations on either side of
      // the contact root. The side planes are retained whole at one end.
      for (double aVFraction : {0.2, 0.5, 0.8})
      {
        const double aV = aConeDomain.V0 + aVFraction * (aConeDomain.V1 - aConeDomain.V0);
        const auto   aRoots =
          BRepSolidSweep::RevolvedScrewContactRoots(aConeSource, anAxis, aRise, aV);
        const auto aRoot = aRoots[0] ? aRoots[0] : aRoots[1];
        ASSERT_TRUE(aRoot.has_value());
        for (double aU : {0.5 * (aConeDomain.U0 + *aRoot), 0.5 * (aConeDomain.U1 + *aRoot)})
        {
          gp_Pnt aPoint;
          gp_Vec aDU, aDV;
          ElSLib::D1(aU, aV, aConeSupport, aPoint, aDU, aDV);
          gp_Vec aNormal = aDU.Crossed(aDV).Normalized();
          if (aConeSource.Orientation() == TopAbs_REVERSED)
          {
            aNormal.Reverse();
          }
          const double aSpeed    = aNormal.Dot(aVelocity.At(aPoint));
          const gp_Pnt anOutside = aPoint.Translated(2.5e-6 * aNormal);
          const bool   isInitial =
            aSpeed < 0. && anOracle.Occupied(anOutside, anAxis, aRise, -anAngle, 0., true).empty();
          const bool isTerminal =
            aSpeed > 0. && anOracle.Occupied(anOutside, anAxis, aRise, 0., anAngle, true).empty();
          EXPECT_NE(isInitial, isTerminal);
          EXPECT_EQ(
            BRepClass_FaceClassifier(anInitialConeSkin, gp_Pnt2d(aU, aV), Precision::PConfusion())
              .State(),
            isInitial ? TopAbs_IN : TopAbs_OUT);
          EXPECT_EQ(
            BRepClass_FaceClassifier(aTerminalConeSkin, gp_Pnt2d(aU, aV), Precision::PConfusion())
              .State(),
            isTerminal ? TopAbs_IN : TopAbs_OUT);
        }
      }
      for (bool isInitial : {true, false})
      {
        const TopoDS_Face&        aSourceSide = isInitial ? aLowSideFace : aHighSideFace;
        const TopoDS_Face&        aSkin       = isInitial ? anOrientedLowSide : anOrientedHighSide;
        const BRepAdaptor_Surface aSupport(aSourceSide), aSkinSupport(aSkin);
        gp_Vec                    aNormal(aSupport.Plane().Axis().Direction());
        if (aSourceSide.Orientation() == TopAbs_REVERSED)
        {
          aNormal.Reverse();
        }
        int aWitnessCount = 0;
        for (double aU : {0.15, 0.5, 0.85})
        {
          for (double aV : {0.15, 0.5, 0.85})
          {
            const double aSourceU = aSupport.FirstUParameter()
                                    + aU * (aSupport.LastUParameter() - aSupport.FirstUParameter());
            const double aSourceV = aSupport.FirstVParameter()
                                    + aV * (aSupport.LastVParameter() - aSupport.FirstVParameter());
            if (BRepClass_FaceClassifier(aSourceSide,
                                         gp_Pnt2d(aSourceU, aSourceV),
                                         Precision::PConfusion())
                  .State()
                != TopAbs_IN)
            {
              continue;
            }
            ++aWitnessCount;
            const gp_Pnt aPoint = aSupport.Value(aSourceU, aSourceV);
            const double aSpeed = aNormal.Dot(aVelocity.At(aPoint));
            EXPECT_GT(isInitial ? -aSpeed : aSpeed, 0.);
            EXPECT_TRUE(anOracle
                          .Occupied(aPoint.Translated(2.5e-6 * aNormal),
                                    anAxis,
                                    aRise,
                                    isInitial ? -anAngle : 0.,
                                    isInitial ? 0. : anAngle,
                                    true)
                          .empty());
            const gp_Pnt aPlacedPoint = isInitial ? aPoint : aPoint.Transformed(aTerminalPlacement);
            double       aSkinU, aSkinV;
            ElSLib::Parameters(aSkinSupport.Plane(), aPlacedPoint, aSkinU, aSkinV);
            EXPECT_EQ(
              BRepClass_FaceClassifier(aSkin, gp_Pnt2d(aSkinU, aSkinV), Precision::PConfusion())
                .State(),
              TopAbs_IN);
          }
        }
        EXPECT_GE(aWitnessCount, 3);
      }
      const auto aCheckAffinePCurve = [&](const TopoDS_Edge& theEdge,
                                          const TopoDS_Face& theSupport) {
        double     aFirst, aLast;
        const auto aCurve = occ::down_cast<Geom2d_BSplineCurve>(
          BRep_Tool::CurveOnSurface(theEdge, theSupport, aFirst, aLast));
        ASSERT_FALSE(aCurve.IsNull());
        EXPECT_EQ(aCurve->NbKnots(), 2);
        EXPECT_EQ(aCurve->Degree(), 1);
      };
      aCheckAffinePCurve(anInitialConeArc, aConeSource);
      aCheckAffinePCurve(aTerminalConeArc, aConeMoved);
      aCheckAffinePCurve(anInitialBackArc, aConeSource);
      aCheckAffinePCurve(aTerminalBackArc, aConeMoved);
      aCheckAffinePCurve(anInitialConeSide, aConeSource);
      aCheckAffinePCurve(aTerminalConeSide, aConeMoved);
      aCheckAffinePCurve(anInitialRim, aSourceTorusFace);
      aCheckAffinePCurve(aTerminalRim, aTerminalTorusFace);
      // The first back sharp contact is bounded by its start radial edge,
      // the exact helix of the back rim corner, and the planar recontact.
      const gp_Pnt                                     aBackRoot = BRep_Tool::Pnt(aLowBackRadial),
                                                       aBackRim  = BRep_Tool::Pnt(aLowBackRim);
      const BRepAdaptor_Surface                        aBackPlaneSupport(aBackPlaneFace);
      const BRepSolidSweep::SharpPlaneTrim::LineBranch aBackLine(aBackRoot,
                                                                 aBackRim,
                                                                 aBackPlaneSupport.Plane(),
                                                                 anAxis,
                                                                 aRise);
      const auto aBackRimBand = BRepSolidSweep::FiniteContactBand(
        anOracle.Occupied(aBackRim, anAxis, aRise, -anAngle, anAngle, true),
        anAngle);
      ASSERT_TRUE(aBackRimBand.has_value());
      ASSERT_NEAR(aBackRimBand->First, 0., 1.e-7);
      EXPECT_NEAR(aBackRimBand->Last, 1.31907811665, 1.e-8);
      const auto aBackRimVisit = BRepSolidSweep::RoundedSectorPlaneVisit(anOracle,
                                                                         aBackPlaneFace,
                                                                         aBackRim,
                                                                         anAxis,
                                                                         aRise,
                                                                         anAngle,
                                                                         1.e-7,
                                                                         true);
      double     aLo = aBackRimVisit.First, aHi = aBackRimVisit.Last;
      using BRepSolidSweep::TorusPlaneTrim::Jet;
      ASSERT_LT(aBackLine.Evaluate(Jet(aLo)).Fraction.Value.High, 1.);
      ASSERT_GT(aBackLine.Evaluate(Jet(aHi)).Fraction.Value.Low, 1.);
      for (int anIndex = 0; anIndex < 60; ++anIndex)
      {
        const double aMid = 0.5 * (aLo + aHi);
        if (aBackLine.Evaluate(Jet(aMid)).Fraction.Value.Mid() < 1.)
        {
          aLo = aMid;
        }
        else
        {
          aHi = aMid;
        }
      }
      const double                         aBackEntry = 0.5 * (aLo + aHi);
      const occ::handle<Geom_TrimmedCurve> aBackLineGenerator =
        GC_MakeSegment(aBackRoot, aBackRim).Value();
      const double aBackU0         = aBackLineGenerator->FirstParameter(),
                   aBackU1         = aBackLineGenerator->LastParameter();
      const auto   aBackLineRibbon = BRepSolidSweep::FitScrewContactRibbon(aBackLineGenerator,
                                                                           anAxis,
                                                                           aRise,
                                                                           anAngle,
                                                                           0.05 * aJoinTolerance);
      const TopoDS_Face aBackLineRibbonSupport =
        BRepBuilderAPI_MakeFace(aBackLineRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(anInitialBackRadialSharp,
                                aBackLineRibbonSupport,
                                gp_Pnt2d(aBackU1, 0.),
                                gp_Pnt2d(aBackU0, 0.),
                                aJoinTolerance);
      const TopoDS_Vertex aBackRimEntry =
        BRepBuilderAPI_MakeVertex(aBackRim.Rotated(anAxis, aBackEntry)
                                    .Translated((aBackEntry * aRise) * gp_Vec(anAxis.Direction())))
          .Vertex();
      const TopoDS_Edge aBackRimHelix = FiniteTopology::MakeIsoEdge(aBackLineRibbon,
                                                                    aBackLineRibbonSupport,
                                                                    true,
                                                                    aBackU1,
                                                                    0.,
                                                                    aBackEntry,
                                                                    aLowBackRim,
                                                                    aBackRimEntry,
                                                                    aJoinTolerance);
      const TopoDS_Edge aBackLineRecontact =
        BRepSolidSweep::SharpPlaneTrim::MakeLineEntryEdge(aBackLine,
                                                          aBackLineRibbonSupport,
                                                          aBackPlaneFace,
                                                          aBackU0,
                                                          aBackU1,
                                                          aBackEntry,
                                                          aLowBackRadial,
                                                          aBackRimEntry,
                                                          aJoinTolerance);
      ASSERT_FALSE(aBackLineRecontact.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(aBackLineRecontact).IsValid());
      const TopoDS_Wire aBackLineWire = FiniteTopology::MakeClosedWire(
        {anInitialBackRadialSharp, aBackLineRecontact, TopoDS::Edge(aBackRimHelix.Reversed())});
      BRepBuilderAPI_MakeFace aBackLineFace(aBackLineRibbon, aBackLineWire, true);
      ASSERT_TRUE(aBackLineFace.IsDone());
      TopoDS_Face anOrientedBackLine = aBackLineFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedBackLine, anInitialBackRadialSharp)
          == FiniteTopology::EdgeUse(anOrientedLowSide, anInitialBackRadialSharp))
      {
        anOrientedBackLine.Reverse();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedBackLine).IsValid());
      EXPECT_TRUE(BRepAlgoAPI_Check(anOrientedBackLine, false, true).IsValid());
      double     anEdgeFirst, anEdgeLast;
      const auto anEntryCurve = BRep_Tool::Curve(aBackLineRecontact, anEdgeFirst, anEdgeLast);
      ASSERT_FALSE(anEntryCurve.IsNull());
      for (int anIndex = 1; anIndex <= 29; ++anIndex)
      {
        const double aLag      = aBackEntry * anIndex / 30.;
        const auto   aRoot     = aBackLine.Evaluate(Jet(aLag));
        const double aFraction = aRoot.Fraction.Value.Mid();
        const gp_Pnt aBackGeneratorPoint =
          aBackRoot.Translated(aFraction * gp_Vec(aBackRoot, aBackRim));
        const auto aBackContactBand = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aBackGeneratorPoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aBackContactBand.has_value());
        EXPECT_NEAR(aBackContactBand->First, 0., 1.e-7);
        EXPECT_NEAR(aBackContactBand->Last, aLag, 1.e-7);
        EXPECT_LT(anEntryCurve->Value(aLag).Distance(
                    BRepSolidSweep::TorusPlaneTrim::Point(aRoot.Recontact)),
                  aJoinTolerance);
        const double aU = aBackU0 + aFraction * (aBackU1 - aBackU0);
        EXPECT_EQ(BRepClass_FaceClassifier(anOrientedBackLine,
                                           gp_Pnt2d(aU, 0.5 * aLag),
                                           Precision::PConfusion())
                    .State(),
                  TopAbs_IN);
        EXPECT_EQ(BRepClass_FaceClassifier(anOrientedBackLine,
                                           gp_Pnt2d(aU, 0.5 * (aLag + anAngle)),
                                           Precision::PConfusion())
                    .State(),
                  TopAbs_OUT);
      }
      aPatchBuilder.Add(aPatch, anOrientedBackLine);
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      aPatchEdges.Clear();
      aPatchVertices.Clear();
      TopExp::MapShapes(aPatch, TopAbs_EDGE, aPatchEdges);
      TopExp::MapShapes(aPatch, TopAbs_VERTEX, aPatchVertices);
      EXPECT_EQ(aPatchEdges.Extent(), 40);
      EXPECT_EQ(aPatchVertices.Extent(), 27);
      int aBackSharedCount = 0, aBackBoundaryCount = 0;
      for (int anIndex = 1; anIndex <= aPatchEdges.Extent(); ++anIndex)
      {
        int aForwardCount = 0, aReverseCount = 0;
        for (TopExp_Explorer anExplorer(aPatch, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
        {
          if (!anExplorer.Current().IsSame(aPatchEdges(anIndex)))
          {
            continue;
          }
          if (anExplorer.Current().Orientation() == TopAbs_FORWARD)
          {
            ++aForwardCount;
          }
          else if (anExplorer.Current().Orientation() == TopAbs_REVERSED)
          {
            ++aReverseCount;
          }
        }
        if (aForwardCount + aReverseCount == 1)
        {
          ++aBackBoundaryCount;
        }
        else
        {
          ++aBackSharedCount;
          EXPECT_EQ(aForwardCount, 1) << anIndex;
          EXPECT_EQ(aReverseCount, 1) << anIndex;
        }
      }
      EXPECT_EQ(aBackSharedCount, 28);
      EXPECT_EQ(aBackBoundaryCount, 12);
      EXPECT_NE(FiniteTopology::EdgeUse(anOrientedBackLine, anInitialBackRadialSharp),
                FiniteTopology::EdgeUse(anOrientedLowSide, anInitialBackRadialSharp));
      const TopoDS_Wire aBackRemainingWire =
        FiniteTopology::MakeClosedWire({TopoDS::Edge(anInitialBackRadial.Reversed()),
                                        aBackLineRecontact,
                                        TopoDS::Edge(aBackRimHelix.Reversed()),
                                        TopoDS::Edge(anInitialBackFilletSharp.Reversed()),
                                        TopoDS::Edge(anInitialBackFilletSide.Reversed()),
                                        anInitialBackArc,
                                        aConeBackJoin,
                                        aTerminalBackArc,
                                        TopoDS::Edge(aTerminalBackFilletSide.Reversed()),
                                        TopoDS::Edge(aTerminalBackFilletSharp.Reversed()),
                                        TopoDS::Edge(aTerminalBackRadial.Reversed()),
                                        TopoDS::Edge(aSpindleBackJoin.Reversed())});
      EXPECT_TRUE(aBackRemainingWire.Closed());
      // Both short back fillet contacts have isolated nonzero plane visits.
      // Preserve their original angle as the ribbon's first parameter.
      const TopoDS_Face aBackPlaneMoved =
        TopoDS::Face(aBackPlaneFace.Moved(TopLoc_Location(aTerminalPlacement)));
      const double  aBackV0     = aBackDomain.V0;
      const gp_Circ aLowCircle  = BRepAdaptor_Curve(anInitialBackFilletSharp).Circle();
      const gp_Circ aHighCircle = BRepAdaptor_Curve(aTerminalBackFilletSharp)
                                    .Circle()
                                    .Transformed(aTerminalPlacement.Inverted());
      const BRepSolidSweep::SharpPlaneTrim::CircleGenerator aLowArc(aLowCircle,
                                                                    aBackV0,
                                                                    aLowBackFilletV),
        aHighArc(aHighCircle, aBackV0, aHighBackFilletV);
      const auto aLowArcVisit  = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                       aBackPlaneFace,
                                                                       aLowArc,
                                                                       aBackV0,
                                                                       aLowBackFilletV,
                                                                       anAxis,
                                                                       aRise,
                                                                       anAngle,
                                                                       1.e-7,
                                                                       true);
      const auto aHighArcVisit = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                       aBackPlaneFace,
                                                                       aHighArc,
                                                                       aBackV0,
                                                                       aHighBackFilletV,
                                                                       anAxis,
                                                                       aRise,
                                                                       anAngle,
                                                                       1.e-7,
                                                                       false);
      const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aLowArcBranch(
        aLowArc,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        aLowArcVisit.First,
        aLowArcVisit.Last);
      const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aHighArcBranch(
        aHighArc,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        aHighArcVisit.First,
        aHighArcVisit.Last);
      const double aLowArcEnd    = aLowArcBranch.Root(aLowBackFilletV),
                   aHighArcStart = aHighArcBranch.Root(aBackV0),
                   aHighArcEnd   = aHighArcBranch.Root(aHighBackFilletV);
      EXPECT_NEAR(aLowArcBranch.Root(aBackV0), aBackEntry, 1.e-8);
      EXPECT_NEAR(aLowArcEnd, 1.32368603528, 1.e-8);
      EXPECT_NEAR(aHighArcStart, -1.89411110451, 1.e-8);
      EXPECT_NEAR(aHighArcEnd, -1.89285108317, 1.e-8);
      const auto aLowArcRibbon =
        BRepSolidSweep::FitScrewContactRibbon(aLowArc.Fit(0.05 * aJoinTolerance),
                                              anAxis,
                                              aRise,
                                              anAngle,
                                              0.05 * aJoinTolerance);
      const auto aHighArcRibbon =
        BRepSolidSweep::FitScrewContactRibbon(aHighArc.Fit(0.05 * aJoinTolerance),
                                              anAxis,
                                              aRise,
                                              anAngle,
                                              0.05 * aJoinTolerance);
      const TopoDS_Face aLowArcSupport =
                          BRepBuilderAPI_MakeFace(aLowArcRibbon, Precision::Confusion()).Face(),
                        aHighArcSupport =
                          BRepBuilderAPI_MakeFace(aHighArcRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(anInitialBackFilletSharp,
                                aLowArcSupport,
                                gp_Pnt2d(aBackV0, 0.),
                                gp_Pnt2d(aLowBackFilletV, 0.),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aBackRimHelix,
                                aLowArcSupport,
                                gp_Pnt2d(aBackV0, 0.),
                                gp_Pnt2d(aBackV0, aBackEntry),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aTerminalBackFilletSharp,
                                aHighArcSupport,
                                gp_Pnt2d(aBackV0, anAngle),
                                gp_Pnt2d(aHighBackFilletV, anAngle),
                                aJoinTolerance);
      const auto aMakeMovedVertex = [&](const gp_Pnt& thePoint, double theTime) {
        return BRepBuilderAPI_MakeVertex(
                 thePoint.Rotated(anAxis, theTime)
                   .Translated((theTime * aRise) * gp_Vec(anAxis.Direction())))
          .Vertex();
      };
      const TopoDS_Vertex aLowFilletEntry =
        aMakeMovedVertex(BRep_Tool::Pnt(aLowBackFillet), aLowArcEnd);
      const TopoDS_Vertex aHighRimExit =
        aMakeMovedVertex(BRep_Tool::Pnt(aHighBackRim).Transformed(aTerminalPlacement.Inverted()),
                         anAngle + aHighArcStart);
      const TopoDS_Vertex aHighFilletExit =
        aMakeMovedVertex(BRep_Tool::Pnt(aHighBackFillet).Transformed(aTerminalPlacement.Inverted()),
                         anAngle + aHighArcEnd);
      const TopoDS_Edge aLowFilletHelix  = FiniteTopology::MakeIsoEdge(aLowArcRibbon,
                                                                       aLowArcSupport,
                                                                       true,
                                                                       aLowBackFilletV,
                                                                       0.,
                                                                       aLowArcEnd,
                                                                       aLowBackFillet,
                                                                       aLowFilletEntry,
                                                                       aJoinTolerance);
      const TopoDS_Edge aHighRimHelix    = FiniteTopology::MakeIsoEdge(aHighArcRibbon,
                                                                       aHighArcSupport,
                                                                       true,
                                                                       aBackV0,
                                                                       anAngle + aHighArcStart,
                                                                       anAngle,
                                                                       aHighRimExit,
                                                                       aHighBackRim,
                                                                       aJoinTolerance);
      const TopoDS_Edge aHighFilletHelix = FiniteTopology::MakeIsoEdge(aHighArcRibbon,
                                                                       aHighArcSupport,
                                                                       true,
                                                                       aHighBackFilletV,
                                                                       anAngle + aHighArcEnd,
                                                                       anAngle,
                                                                       aHighFilletExit,
                                                                       aHighBackFillet,
                                                                       aJoinTolerance);
      const TopoDS_Edge aLowFilletRecontact =
        BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aLowArcBranch,
                                                              aBackPlaneFace,
                                                              aBackPlaneFace,
                                                              aLowArcSupport,
                                                              aBackV0,
                                                              aLowBackFilletV,
                                                              0.,
                                                              aBackRimEntry,
                                                              aLowFilletEntry,
                                                              aJoinTolerance);
      const TopoDS_Edge aHighFilletRecontact =
        BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aHighArcBranch,
                                                              aBackPlaneFace,
                                                              aBackPlaneMoved,
                                                              aHighArcSupport,
                                                              aBackV0,
                                                              aHighBackFilletV,
                                                              anAngle,
                                                              aHighRimExit,
                                                              aHighFilletExit,
                                                              aJoinTolerance);
      ASSERT_FALSE(aLowFilletRecontact.IsNull());
      ASSERT_FALSE(aHighFilletRecontact.IsNull());
      const TopoDS_Wire aLowArcWire =
        FiniteTopology::MakeClosedWire({aBackRimHelix,
                                        aLowFilletRecontact,
                                        TopoDS::Edge(aLowFilletHelix.Reversed()),
                                        anInitialBackFilletSharp});
      const TopoDS_Wire aHighArcWire =
        FiniteTopology::MakeClosedWire({aHighRimHelix,
                                        aTerminalBackFilletSharp,
                                        TopoDS::Edge(aHighFilletHelix.Reversed()),
                                        TopoDS::Edge(aHighFilletRecontact.Reversed())});
      BRepBuilderAPI_MakeFace aLowArcFace(aLowArcRibbon, aLowArcWire, true),
        aHighArcFace(aHighArcRibbon, aHighArcWire, true);
      ASSERT_TRUE(aLowArcFace.IsDone());
      ASSERT_TRUE(aHighArcFace.IsDone());
      TopoDS_Face anOrientedLowArc = aLowArcFace.Face(), anOrientedHighArc = aHighArcFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedLowArc, anInitialBackFilletSharp)
          == FiniteTopology::EdgeUse(anOrientedLowSide, anInitialBackFilletSharp))
      {
        anOrientedLowArc.Reverse();
      }
      if (FiniteTopology::EdgeUse(anOrientedHighArc, aTerminalBackFilletSharp)
          == FiniteTopology::EdgeUse(anOrientedHighSide, aTerminalBackFilletSharp))
      {
        anOrientedHighArc.Reverse();
      }
      EXPECT_NE(FiniteTopology::EdgeUse(anOrientedLowArc, aBackRimHelix),
                FiniteTopology::EdgeUse(anOrientedBackLine, aBackRimHelix));
      const auto aCheckArc = [&](const auto&        theBranch,
                                 const auto&        theGenerator,
                                 const TopoDS_Face& theFace,
                                 const TopoDS_Edge& theEdge,
                                 double             theLast,
                                 bool               isTerminal) {
        double     aFirst, aEnd;
        const auto aCurve = BRep_Tool::Curve(theEdge, aFirst, aEnd);
        ASSERT_FALSE(aCurve.IsNull());
        for (int anIndex = 1; anIndex < 19; ++anIndex)
        {
          const double aU   = aBackV0 + (theLast - aBackV0) * anIndex / 19.;
          const double aLag = theBranch.Root(aU);
          const gp_Pnt aGeneratorPoint =
            BRepSolidSweep::TorusPlaneTrim::Point(theGenerator.Evaluate(Jet(aU)));
          const auto aBand = BRepSolidSweep::FiniteContactBand(
            anOracle.Occupied(aGeneratorPoint, anAxis, aRise, -anAngle, anAngle, true),
            anAngle);
          ASSERT_TRUE(aBand.has_value());
          EXPECT_NEAR(aBand->First, isTerminal ? anAngle + aLag : 0., 1.e-7);
          EXPECT_NEAR(aBand->Last, isTerminal ? anAngle : aLag, 1.e-7);
          const gp_Pnt aExact =
            BRepSolidSweep::TorusPlaneTrim::Point(theBranch.Evaluate(Jet(aU), Jet(aLag)).Recontact);
          EXPECT_LT(aCurve->Value(aU).Distance(isTerminal ? aExact.Transformed(aTerminalPlacement)
                                                          : aExact),
                    aJoinTolerance);
          EXPECT_EQ(BRepClass_FaceClassifier(theFace,
                                             gp_Pnt2d(aU, 0.5 * (aBand->First + aBand->Last)),
                                             Precision::PConfusion())
                      .State(),
                    TopAbs_IN);
          EXPECT_EQ(BRepClass_FaceClassifier(
                      theFace,
                      gp_Pnt2d(aU, isTerminal ? 0.5 * aBand->First : 0.5 * (aBand->Last + anAngle)),
                      Precision::PConfusion())
                      .State(),
                    TopAbs_OUT);
        }
      };
      aCheckArc(aLowArcBranch,
                aLowArc,
                anOrientedLowArc,
                aLowFilletRecontact,
                aLowBackFilletV,
                false);
      aCheckArc(aHighArcBranch,
                aHighArc,
                anOrientedHighArc,
                aHighFilletRecontact,
                aHighBackFilletV,
                true);
      aPatchBuilder.Add(aPatch, anOrientedLowArc);
      aPatchBuilder.Add(aPatch, anOrientedHighArc);
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      aPatchEdges.Clear();
      aPatchVertices.Clear();
      TopExp::MapShapes(aPatch, TopAbs_EDGE, aPatchEdges);
      TopExp::MapShapes(aPatch, TopAbs_VERTEX, aPatchVertices);
      EXPECT_EQ(aPatchEdges.Extent(), 45);
      EXPECT_EQ(aPatchVertices.Extent(), 30);
      const TopoDS_Wire aRemainingBackArcs =
        FiniteTopology::MakeClosedWire({TopoDS::Edge(anInitialBackRadial.Reversed()),
                                        aBackLineRecontact,
                                        aLowFilletRecontact,
                                        TopoDS::Edge(aLowFilletHelix.Reversed()),
                                        TopoDS::Edge(anInitialBackFilletSide.Reversed()),
                                        anInitialBackArc,
                                        aConeBackJoin,
                                        aTerminalBackArc,
                                        TopoDS::Edge(aTerminalBackFilletSide.Reversed()),
                                        TopoDS::Edge(aHighFilletHelix.Reversed()),
                                        TopoDS::Edge(aHighFilletRecontact.Reversed()),
                                        aHighRimHelix,
                                        TopoDS::Edge(aTerminalBackRadial.Reversed()),
                                        TopoDS::Edge(aSpindleBackJoin.Reversed())});
      EXPECT_TRUE(aRemainingBackArcs.Closed());
      std::clog << "Back reconstruction: circular sharp contacts closed" << std::endl;
      // The low torus recontacts the initial cap up to the high radial
      // junction, while the high torus leaves from the terminal cap.
      const double aLowD = aLowBackFilletV - aBackV0, aHighD = aHighBackFilletV - aBackV0,
                   aConeD = aBackDomain.V1 - aBackV0;
      const BRepSolidSweep::SharpPlaneTrim::BackTorusGenerator aLowTorusGenerator(aBackTorus,
                                                                                  anAxis,
                                                                                  aRise,
                                                                                  false),
        aHighTorusGenerator(aBackTorus, anAxis, aRise, true);
      using BRepSolidSweep::TorusPlaneTrim::Point;
      EXPECT_LT(
        Point(aLowTorusGenerator.Evaluate(Jet(aLowD))).Distance(BRep_Tool::Pnt(aLowBackFillet)),
        aJoinTolerance);
      EXPECT_LT(Point(aLowTorusGenerator.Evaluate(Jet(aConeD)))
                  .Distance(BRep_Tool::Pnt(aBackGeneratorStart)),
                aJoinTolerance);
      EXPECT_LT(Point(aHighTorusGenerator.Evaluate(Jet(aHighD)))
                  .Transformed(aTerminalPlacement)
                  .Distance(BRep_Tool::Pnt(aHighBackFillet)),
                aJoinTolerance);
      const auto aBackGenerators = BRepSolidSweep::FitRevolvedGenerators(aBackTorusFace,
                                                                         aVelocity,
                                                                         0.05 * aJoinTolerance,
                                                                         513);
      ASSERT_EQ(aBackGenerators.size(), 2u);
      occ::handle<Geom_BSplineCurve> aLowTorusCurve, aHighTorusCurve;
      for (const auto& aBackTorusGenerator : aBackGenerators)
      {
        if (aBackTorusGenerator->Value(aBackTorusGenerator->FirstParameter())
              .Distance(BRep_Tool::Pnt(aLowBackFillet))
            < aJoinTolerance)
        {
          aLowTorusCurve = aBackTorusGenerator;
        }
        else if (aBackTorusGenerator->Value(aBackTorusGenerator->LastParameter())
                   .Transformed(aTerminalPlacement)
                   .Distance(BRep_Tool::Pnt(aHighBackFillet))
                 < aJoinTolerance)
        {
          aHighTorusCurve = aBackTorusGenerator;
        }
      }
      ASSERT_FALSE(aLowTorusCurve.IsNull());
      ASSERT_FALSE(aHighTorusCurve.IsNull());
      const auto aLowTorusRibbon  = BRepSolidSweep::FitScrewContactRibbon(aLowTorusCurve,
                                                                          anAxis,
                                                                          aRise,
                                                                          anAngle,
                                                                          0.05 * aJoinTolerance),
                 aHighTorusRibbon = BRepSolidSweep::FitScrewContactRibbon(aHighTorusCurve,
                                                                          anAxis,
                                                                          aRise,
                                                                          anAngle,
                                                                          0.05 * aJoinTolerance);
      const TopoDS_Face aLowTorusSupport =
                          BRepBuilderAPI_MakeFace(aLowTorusRibbon, Precision::Confusion()).Face(),
                        aHighTorusSupport =
                          BRepBuilderAPI_MakeFace(aHighTorusRibbon, Precision::Confusion()).Face();
      const auto        aLowMap = [&](double theD) {
        return 2. * std::asin(std::sqrt(std::clamp((theD - aLowD) / (aConeD - aLowD), 0., 1.)))
               / aPi;
      };
      const auto aHighMap = [&](double theD) {
        return 2. * std::asin(std::sqrt(std::clamp(theD / aHighD, 0., 1.))) / aPi;
      };
      ASSERT_NEAR(aLowTorusCurve->FirstParameter(), 0., Precision::PConfusion());
      ASSERT_NEAR(aLowTorusCurve->LastParameter(), 1., Precision::PConfusion());
      ASSERT_NEAR(aHighTorusCurve->FirstParameter(), 0., Precision::PConfusion());
      ASSERT_NEAR(aHighTorusCurve->LastParameter(), 1., Precision::PConfusion());
      const double aMeridianPad = 4.0 * Precision::Confusion() / aBackTorus.MinorRadius();
      const BRepSolidSweep::SharpPlaneTrim::LagPlaneBranch aLowTorusBranch(
        aLowTorusGenerator,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        aLowD - aMeridianPad,
        aConeD,
        false);
      const BRepSolidSweep::SharpPlaneTrim::LagPlaneBranch aHighTorusBranch(
        aHighTorusGenerator,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        -aMeridianPad,
        aHighD + aMeridianPad,
        true);
      EXPECT_NEAR(aLowTorusBranch.Root(aLowArcEnd), aLowD, 1.e-8);
      EXPECT_NEAR(aHighTorusBranch.Root(-aHighArcEnd), aHighD, 1.e-8);
      const auto aRimExitVisit =
        BRepSolidSweep::RoundedSectorPlaneVisit(anOracle,
                                                aBackPlaneFace,
                                                Point(aHighTorusGenerator.Evaluate(Jet(0.))),
                                                anAxis,
                                                aRise,
                                                anAngle,
                                                1.e-7,
                                                false);
      const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aRimExitBranch(
        aHighTorusGenerator,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        aRimExitVisit.First,
        aRimExitVisit.Last);
      const double aHighRimLag = aRimExitBranch.Root(0.);
      EXPECT_NEAR(aHighRimLag, -0.02851085069, 1.e-8);
      const gp_Pln aHighSourcePlane = BRepAdaptor_Surface(aHighSideFace).Plane();
      const auto   aJunctionSide    = [&](double theLag) {
        const double aD = aLowTorusBranch.Root(theLag);
        return gp_Vec(aHighSourcePlane.Location(),
                      Point(aLowTorusBranch.Evaluate(Jet(theLag), Jet(aD)).Recontact))
          .Dot(gp_Vec(aHighSourcePlane.Axis().Direction()));
      };
      double       aJLo = aLowArcEnd, aJHi = std::min(1.99, anAngle);
      const double aJStart = aJunctionSide(aJLo);
      ASSERT_LT(aJStart * aJunctionSide(aJHi), 0.);
      for (int anIndex = 0; anIndex < 60; ++anIndex)
      {
        const double aMid = 0.5 * (aJLo + aJHi);
        if (aJunctionSide(aMid) * aJStart > 0.)
        {
          aJLo = aMid;
        }
        else
        {
          aJHi = aMid;
        }
      }
      const double aJLag = 0.5 * (aJLo + aJHi), aJD = aLowTorusBranch.Root(aJLag),
                   aJU = aLowMap(aJD);
      EXPECT_NEAR(aJLag, 1.97620802530427, 1.e-8);
      EXPECT_NEAR(aJD, 0.734823835911563, 1.e-8);
      const gp_Pnt aJSource     = Point(aLowTorusGenerator.Evaluate(Jet(aJD)));
      const gp_Pnt aJStationary = Point(aLowTorusBranch.Evaluate(Jet(aJLag), Jet(aJD)).Recontact);
      const gp_Pnt aHighRimSource =
        BRep_Tool::Pnt(aHighBackRim).Transformed(aTerminalPlacement.Inverted());
      const gp_Vec aHighRadialDirection = gp_Vec(aBase, aHighRimSource).Normalized();
      const double aJRadius             = gp_Vec(aBase, aJStationary).Dot(aHighRadialDirection);
      EXPECT_NEAR(aJRadius, 2.92031353544699, 1.e-8);
      const gp_Pnt aJOnRadial = aBase.Translated(aJRadius * aHighRadialDirection);
      ASSERT_LT(aJOnRadial.Distance(aJStationary), aJoinTolerance);
      const TopoDS_Vertex aJunctionInitial      = BRepBuilderAPI_MakeVertex(aJOnRadial).Vertex(),
                          aJunctionTerminal     = aMakeMovedVertex(aJSource, anAngle);
      const gp_Pnt        aHighRimGenerator     = Point(aHighTorusGenerator.Evaluate(Jet(0.)));
      const TopoDS_Vertex aHighTorusRimTerminal = aMakeMovedVertex(aHighRimGenerator, anAngle),
                          aHighTorusRimExit =
                            aMakeMovedVertex(aHighRimGenerator, anAngle + aHighRimLag);
      FiniteTopology::AttachIso(aConeBackJoin,
                                aLowTorusSupport,
                                gp_Pnt2d(1., 0.),
                                gp_Pnt2d(1., anAngle),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aLowFilletHelix,
                                aLowTorusSupport,
                                gp_Pnt2d(0., 0.),
                                gp_Pnt2d(0., aLowArcEnd),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aHighFilletHelix,
                                aHighTorusSupport,
                                gp_Pnt2d(1., anAngle + aHighArcEnd),
                                gp_Pnt2d(1., anAngle),
                                aJoinTolerance);
      const TopoDS_Edge aLowTorusInitial   = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                         aLowTorusSupport,
                                                                         false,
                                                                         0.,
                                                                         1.,
                                                                         0.,
                                                                         aBackGeneratorStart,
                                                                         aLowBackFillet,
                                                                         aJoinTolerance);
      const TopoDS_Edge aLowTorusTerminal  = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                         aLowTorusSupport,
                                                                         false,
                                                                         anAngle,
                                                                         aJU,
                                                                         1.,
                                                                         aJunctionTerminal,
                                                                         aBackGeneratorEnd,
                                                                         aJoinTolerance);
      const TopoDS_Edge aLowTorusJoin      = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                         aLowTorusSupport,
                                                                         true,
                                                                         aJU,
                                                                         aJLag,
                                                                         anAngle,
                                                                         aJunctionInitial,
                                                                         aJunctionTerminal,
                                                                         aJoinTolerance);
      const TopoDS_Edge aHighTorusTerminal = FiniteTopology::MakeIsoEdge(aHighTorusRibbon,
                                                                         aHighTorusSupport,
                                                                         false,
                                                                         anAngle,
                                                                         1.,
                                                                         0.,
                                                                         aHighBackFillet,
                                                                         aHighTorusRimTerminal,
                                                                         aJoinTolerance);
      const TopoDS_Edge aHighTorusRimHelix = FiniteTopology::MakeIsoEdge(aHighTorusRibbon,
                                                                         aHighTorusSupport,
                                                                         true,
                                                                         0.,
                                                                         anAngle + aHighRimLag,
                                                                         anAngle,
                                                                         aHighTorusRimExit,
                                                                         aHighTorusRimTerminal,
                                                                         aJoinTolerance);
      const TopoDS_Edge aLowTorusRecontact = BRepSolidSweep::SharpPlaneTrim::MakeMappedPlaneEdge(
        aLowTorusBranch,
        aBackPlaneFace,
        aBackPlaneFace,
        aLowTorusSupport,
        aLowArcEnd,
        aJLag,
        0.,
        aLowFilletEntry,
        aJunctionInitial,
        aJoinTolerance,
        [&](double theLag, double theD) {
          return gp_Pnt2d(theLag == aLowArcEnd ? 0. : aLowMap(theD), theLag);
        });
      const TopoDS_Edge aHighTorusRecontact = BRepSolidSweep::SharpPlaneTrim::MakeMappedPlaneEdge(
        aHighTorusBranch,
        aBackPlaneFace,
        aBackPlaneMoved,
        aHighTorusSupport,
        -aHighRimLag,
        -aHighArcEnd,
        anAngle,
        aHighTorusRimExit,
        aHighFilletExit,
        aJoinTolerance,
        [&](double theLag, double theD) {
          return gp_Pnt2d(theLag == -aHighRimLag ? 0.
                                                 : (theLag == -aHighArcEnd ? 1. : aHighMap(theD)),
                          anAngle - theLag);
        });
      ASSERT_FALSE(aLowTorusRecontact.IsNull());
      ASSERT_FALSE(aHighTorusRecontact.IsNull());
      const TopoDS_Wire aLowTorusWire =
        FiniteTopology::MakeClosedWire({aLowTorusInitial,
                                        aLowFilletHelix,
                                        aLowTorusRecontact,
                                        aLowTorusJoin,
                                        aLowTorusTerminal,
                                        TopoDS::Edge(aConeBackJoin.Reversed())});
      const TopoDS_Wire aHighTorusWire =
        FiniteTopology::MakeClosedWire({aHighFilletHelix,
                                        aHighTorusTerminal,
                                        TopoDS::Edge(aHighTorusRimHelix.Reversed()),
                                        aHighTorusRecontact});
      BRepBuilderAPI_MakeFace aLowTorusFace(aLowTorusRibbon, aLowTorusWire, true),
        aHighTorusFace(aHighTorusRibbon, aHighTorusWire, true);
      ASSERT_TRUE(aLowTorusFace.IsDone());
      ASSERT_TRUE(aHighTorusFace.IsDone());
      TopoDS_Face anOrientedLowTorus  = aLowTorusFace.Face(),
                  anOrientedHighTorus = aHighTorusFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedLowTorus, aLowFilletHelix)
          == FiniteTopology::EdgeUse(anOrientedLowArc, aLowFilletHelix))
      {
        anOrientedLowTorus.Reverse();
      }
      if (FiniteTopology::EdgeUse(anOrientedHighTorus, aHighFilletHelix)
          == FiniteTopology::EdgeUse(anOrientedHighArc, aHighFilletHelix))
      {
        anOrientedHighTorus.Reverse();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedLowTorus).IsValid());
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedHighTorus).IsValid());
      const auto aCheckTorusTrace = [&](const auto&        theBranch,
                                        const auto&        theGenerator,
                                        const TopoDS_Edge& theEdge,
                                        double             theStart,
                                        double             theEnd,
                                        bool               isTerminal) {
        double     aFirst, aLast;
        const auto aCurve = BRep_Tool::Curve(theEdge, aFirst, aLast);
        ASSERT_FALSE(aCurve.IsNull());
        for (int anIndex = 1; anIndex < 19; ++anIndex)
        {
          const double aLag  = theStart + (theEnd - theStart) * anIndex / 19.;
          const double aD    = theBranch.Root(aLag);
          const auto   aBand = BRepSolidSweep::FiniteContactBand(
            anOracle.Occupied(Point(theGenerator.Evaluate(Jet(aD))),
                              anAxis,
                              aRise,
                              -anAngle,
                              anAngle,
                              true),
            anAngle);
          ASSERT_TRUE(aBand.has_value());
          EXPECT_NEAR(aBand->First, isTerminal ? anAngle - aLag : 0., 1.e-7);
          EXPECT_NEAR(aBand->Last, isTerminal ? anAngle : aLag, 1.e-7);
          const gp_Pnt aExact = Point(theBranch.Evaluate(Jet(aLag), Jet(aD)).Recontact);
          EXPECT_LT(aCurve->Value(aLag).Distance(isTerminal ? aExact.Transformed(aTerminalPlacement)
                                                            : aExact),
                    aJoinTolerance);
        }
      };
      aCheckTorusTrace(aLowTorusBranch,
                       aLowTorusGenerator,
                       aLowTorusRecontact,
                       aLowArcEnd,
                       aJLag,
                       false);
      aCheckTorusTrace(aHighTorusBranch,
                       aHighTorusGenerator,
                       aHighTorusRecontact,
                       -aHighRimLag,
                       -aHighArcEnd,
                       true);
      aPatchBuilder.Add(aPatch, anOrientedLowTorus);
      aPatchBuilder.Add(aPatch, anOrientedHighTorus);
      std::clog << "Back reconstruction: both torus ribbons closed" << std::endl;
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      // High radial ribbon: full until D, then the negative-lag exit crosses
      // the terminal torus before continuing on the terminal plane at Q.
      const double aRearLagPad = 0.1 * (aHighArcStart + aJLag);
      const BRepSolidSweep::SharpPlaneTrim::RadialTorusBranch aRadialTorusBranch(
        aBase,
        gp_Dir(aHighRadialDirection),
        aBackTorus,
        anAxis,
        aRise,
        std::max(-2.0, -aJLag - aRearLagPad),
        aHighArcStart + aRearLagPad);
      const double aQLag    = aRadialTorusBranch.Root(0.);
      const double aQRadius = aRadialTorusBranch.Evaluate(Jet(0.), Jet(aQLag)).Radius.Value.Mid();
      EXPECT_NEAR(aQLag, -1.971002002048315, 1.e-8);
      EXPECT_NEAR(aQRadius, 2.92251945184945, 1.e-8);
      EXPECT_NEAR(aRadialTorusBranch.Root(aJD), -aJLag, 1.e-8);
      const gp_Pnt aQSource = Point(aRadialTorusBranch.Evaluate(Jet(0.), Jet(aQLag)).Recontact);
      const TopoDS_Vertex aQTerminal =
        BRepBuilderAPI_MakeVertex(aQSource.Transformed(aTerminalPlacement)).Vertex();
      const BRepSolidSweep::SharpPlaneTrim::RadialGenerator aHighRadialGenerator(
        aBase,
        gp_Dir(aHighRadialDirection));
      const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aHighRadialPlane(
        aHighRadialGenerator,
        aBackPlaneSupport.Plane(),
        anAxis,
        aRise,
        std::max(-2.0, aQLag - aRearLagPad),
        aHighArcStart + aRearLagPad);
      EXPECT_NEAR(aHighRadialPlane.Root(aQRadius), aQLag, 1.e-8);
      EXPECT_NEAR(aHighRadialPlane.Root(aBack), aHighArcStart, 1.e-8);
      const occ::handle<Geom_TrimmedCurve> aHighRadialCurve =
        GC_MakeSegment(aBase, aHighRimSource).Value();
      ASSERT_NEAR(aHighRadialCurve->LastParameter(), aBack, 1.e-8);
      const auto aHighRadialRibbon = BRepSolidSweep::FitScrewContactRibbon(aHighRadialCurve,
                                                                           anAxis,
                                                                           aRise,
                                                                           anAngle,
                                                                           0.05 * aJoinTolerance);
      const TopoDS_Face aHighRadialSupport =
        BRepBuilderAPI_MakeFace(aHighRadialRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(aSpindleBackJoin,
                                aHighRadialSupport,
                                gp_Pnt2d(0., 0.),
                                gp_Pnt2d(0., anAngle),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aTerminalBackRadial,
                                aHighRadialSupport,
                                gp_Pnt2d(0., anAngle),
                                gp_Pnt2d(aBack, anAngle),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aHighRimHelix,
                                aHighRadialSupport,
                                gp_Pnt2d(aBack, anAngle + aHighArcStart),
                                gp_Pnt2d(aBack, anAngle),
                                aJoinTolerance);
      FiniteTopology::AttachIso(aLowTorusJoin,
                                aHighRadialSupport,
                                gp_Pnt2d(aJRadius, 0.),
                                gp_Pnt2d(aJRadius, anAngle - aJLag),
                                aJoinTolerance);
      const TopoDS_Edge aHighRadialInitial = FiniteTopology::MakeIsoEdge(aHighRadialRibbon,
                                                                         aHighRadialSupport,
                                                                         false,
                                                                         0.,
                                                                         0.,
                                                                         aJRadius,
                                                                         aBackCenterInitial,
                                                                         aJunctionInitial,
                                                                         aJoinTolerance);
      const TopoDS_Edge aHighRadialTorusRecontact =
        BRepSolidSweep::SharpPlaneTrim::MakeRadialTorusEdge(aRadialTorusBranch,
                                                            aBackTorusFace,
                                                            aBackTorusMoved,
                                                            aHighRadialSupport,
                                                            aJD,
                                                            anAngle,
                                                            aQTerminal,
                                                            aJunctionTerminal,
                                                            aJoinTolerance);
      const TopoDS_Edge aHighRadialPlaneRecontact =
        BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aHighRadialPlane,
                                                              aBackPlaneFace,
                                                              aBackPlaneMoved,
                                                              aHighRadialSupport,
                                                              aQRadius,
                                                              aBack,
                                                              anAngle,
                                                              aQTerminal,
                                                              aHighRimExit,
                                                              aJoinTolerance);
      ASSERT_FALSE(aHighRadialTorusRecontact.IsNull());
      ASSERT_FALSE(aHighRadialPlaneRecontact.IsNull());
      const TopoDS_Wire aHighRadialWire =
        FiniteTopology::MakeClosedWire({aSpindleBackJoin,
                                        aTerminalBackRadial,
                                        TopoDS::Edge(aHighRimHelix.Reversed()),
                                        TopoDS::Edge(aHighRadialPlaneRecontact.Reversed()),
                                        aHighRadialTorusRecontact,
                                        TopoDS::Edge(aLowTorusJoin.Reversed()),
                                        TopoDS::Edge(aHighRadialInitial.Reversed())});
      BRepBuilderAPI_MakeFace aHighRadialFace(aHighRadialRibbon, aHighRadialWire, true);
      ASSERT_TRUE(aHighRadialFace.IsDone());
      TopoDS_Face anOrientedHighRadial = aHighRadialFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedHighRadial, aTerminalBackRadial)
          == FiniteTopology::EdgeUse(anOrientedHighSide, aTerminalBackRadial))
      {
        anOrientedHighRadial.Reverse();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedHighRadial).IsValid());
      for (int anIndex = 1; anIndex < 19; ++anIndex)
      {
        const double aD                    = aJD * anIndex / 19.;
        const double aLag                  = aRadialTorusBranch.Root(aD);
        const auto   aRoot                 = aRadialTorusBranch.Evaluate(Jet(aD), Jet(aLag));
        const double aRadius               = aRoot.Radius.Value.Mid();
        const gp_Pnt aRadialGeneratorPoint = aBase.Translated(aRadius * aHighRadialDirection);
        const auto   aRadialContactBand    = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aRadialGeneratorPoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aRadialContactBand.has_value());
        EXPECT_NEAR(aRadialContactBand->First, anAngle + aLag, 1.e-7);
        EXPECT_NEAR(aRadialContactBand->Last, anAngle, 1.e-7);
        double     aRecontactFirst, aRecontactLast;
        const auto aRecontactCurve =
          BRep_Tool::Curve(aHighRadialTorusRecontact, aRecontactFirst, aRecontactLast);
        EXPECT_LT(aRecontactCurve->Value(aD).Distance(
                    Point(aRoot.Recontact).Transformed(aTerminalPlacement)),
                  aJoinTolerance);
      }
      aPatchBuilder.Add(aPatch, anOrientedHighRadial);
      std::clog << "Back reconstruction: high radial ribbon closed" << std::endl;
      EXPECT_TRUE(BRepCheck_Analyzer(aPatch).IsValid());
      // The folded back-plane contact ends at the same rim helix as the
      // high back torus. Its late visible strip closes at the limiting fold.
      const auto aBackChords = BRepSolidSweep::PlanarContact(aBackPlaneFace, aVelocity);
      ASSERT_EQ(aBackChords.size(), 1u);
      const TopoDS_Edge       aBackChord = aBackChords.front();
      const BRepAdaptor_Curve aBackChordAdaptor(aBackChord);
      const double            aBackChordFirst = aBackChordAdaptor.FirstParameter(),
                              aBackChordLast  = aBackChordAdaptor.LastParameter();
      const gp_Pnt            aBackChordP0    = aBackChordAdaptor.Value(aBackChordFirst),
                              aBackChordP1    = aBackChordAdaptor.Value(aBackChordLast);
      const auto aBackFoldFraction = BRepSolidSweep::PlanarRecontactFraction(aBackChordP0,
                                                                             aBackChordP1,
                                                                             gp_Dir(aBackNormal),
                                                                             anAxis,
                                                                             aRise,
                                                                             0.);
      ASSERT_TRUE(aBackFoldFraction.has_value());
      const double aBackFoldU =
        aBackChordFirst + *aBackFoldFraction * (aBackChordLast - aBackChordFirst);
      const bool isBackRimFirst =
        aBackChordP0.Distance(aHighRimGenerator) < aBackChordP1.Distance(aHighRimGenerator);
      const double aBackRimU = isBackRimFirst ? aBackChordFirst : aBackChordLast;
      ASSERT_LT(aBackChordAdaptor.Value(aBackRimU).Distance(aHighRimGenerator), aJoinTolerance);
      const auto aBackRimFraction = BRepSolidSweep::PlanarRecontactFraction(aBackChordP0,
                                                                            aBackChordP1,
                                                                            gp_Dir(aBackNormal),
                                                                            anAxis,
                                                                            aRise,
                                                                            aHighRimLag);
      ASSERT_TRUE(aBackRimFraction.has_value());
      EXPECT_NEAR(*aBackRimFraction, isBackRimFirst ? 0. : 1., 1.e-7);
      double                               aUnusedFirst, aUnusedLast;
      const occ::handle<Geom_TrimmedCurve> aBackPlanarGenerator =
        new Geom_TrimmedCurve(BRep_Tool::Curve(aBackChord, aUnusedFirst, aUnusedLast),
                              aBackChordFirst,
                              aBackChordLast);
      const auto aBackPlanarRibbon = BRepSolidSweep::FitScrewContactRibbon(aBackPlanarGenerator,
                                                                           anAxis,
                                                                           aRise,
                                                                           anAngle,
                                                                           0.05 * aJoinTolerance);
      const TopoDS_Face aBackPlanarSupport =
        BRepBuilderAPI_MakeFace(aBackPlanarRibbon, Precision::Confusion()).Face();
      FiniteTopology::AttachIso(aHighTorusRimHelix,
                                aBackPlanarSupport,
                                gp_Pnt2d(aBackRimU, anAngle + aHighRimLag),
                                gp_Pnt2d(aBackRimU, anAngle),
                                aJoinTolerance);
      const TopoDS_Vertex aBackFoldTerminal =
        aMakeMovedVertex(aBackChordAdaptor.Value(aBackFoldU), anAngle);
      const TopoDS_Edge aBackChordTerminal = FiniteTopology::MakeIsoEdge(aBackPlanarRibbon,
                                                                         aBackPlanarSupport,
                                                                         false,
                                                                         anAngle,
                                                                         aBackFoldU,
                                                                         aBackRimU,
                                                                         aBackFoldTerminal,
                                                                         aHighTorusRimTerminal,
                                                                         aJoinTolerance);
      const TopoDS_Edge aBackPlaneRecontact =
        BRepSolidSweep::MakePlanarRecontactEdge(aBackChord,
                                                aBackPlanarSupport,
                                                aBackPlaneMoved,
                                                anAxis,
                                                aRise,
                                                anAngle,
                                                {aHighRimLag, 0.},
                                                aJoinTolerance,
                                                {},
                                                aHighTorusRimExit,
                                                aBackFoldTerminal);
      ASSERT_FALSE(aBackPlaneRecontact.IsNull());
      const TopoDS_Wire aBackPlanarWire = FiniteTopology::MakeClosedWire(
        {aBackPlaneRecontact, aBackChordTerminal, TopoDS::Edge(aHighTorusRimHelix.Reversed())});
      BRepBuilderAPI_MakeFace aBackPlanarFace(aBackPlanarRibbon, aBackPlanarWire, true);
      ASSERT_TRUE(aBackPlanarFace.IsDone());
      TopoDS_Face anOrientedBackPlanar = aBackPlanarFace.Face();
      if (FiniteTopology::EdgeUse(anOrientedBackPlanar, aHighTorusRimHelix)
          == FiniteTopology::EdgeUse(anOrientedHighTorus, aHighTorusRimHelix))
      {
        anOrientedBackPlanar.Reverse();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(anOrientedBackPlanar).IsValid());
      for (int anIndex = 1; anIndex <= 9; ++anIndex)
      {
        const double aLag      = aHighRimLag * anIndex / 10.;
        const auto   aFraction = BRepSolidSweep::PlanarRecontactFraction(aBackChordP0,
                                                                         aBackChordP1,
                                                                         gp_Dir(aBackNormal),
                                                                         anAxis,
                                                                         aRise,
                                                                         aLag);
        ASSERT_TRUE(aFraction.has_value());
        const gp_Pnt aPoint =
          aBackChordP0.Translated(*aFraction * gp_Vec(aBackChordP0, aBackChordP1));
        const auto aBackPlanarBand = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aBackPlanarBand.has_value());
        EXPECT_NEAR(aBackPlanarBand->First, anAngle + aLag, 1.e-6);
        EXPECT_NEAR(aBackPlanarBand->Last, anAngle, 1.e-7);
        const double aU = aBackChordFirst + *aFraction * (aBackChordLast - aBackChordFirst);
        EXPECT_EQ(BRepClass_FaceClassifier(anOrientedBackPlanar,
                                           gp_Pnt2d(aU, anAngle + 0.5 * aLag),
                                           Precision::PConfusion())
                    .State(),
                  TopAbs_IN);
        EXPECT_EQ(BRepClass_FaceClassifier(anOrientedBackPlanar,
                                           gp_Pnt2d(aU, 0.5 * (anAngle + aLag)),
                                           Precision::PConfusion())
                    .State(),
                  TopAbs_OUT);
      }
      aPatchBuilder.Add(aPatch, anOrientedBackPlanar);
      // Reuse the original back plane and torus on the complete endpoint
      // regions; every edge is explicitly shared with an incident ribbon.
      const gp_Pnt2d aQBackUV =
        BRepSolidSweep::TorusParametersInRectangle(aBackTorus, aBackDomain, aQSource);
      const gp_Pnt2d aRBackUV =
        BRepSolidSweep::TorusParametersInRectangle(aBackTorus, aBackDomain, aHighRimGenerator);
      const TopoDS_Edge aBackTerminalRim = aTorusIso(aBackMovedTorus,
                                                     false,
                                                     aBackV0,
                                                     aRBackUV.X(),
                                                     aQBackUV.X(),
                                                     aHighTorusRimTerminal,
                                                     aQTerminal);
      const TopoDS_Wire aBackInitialPlaneWire =
        FiniteTopology::MakeClosedWire({aHighRadialInitial,
                                        TopoDS::Edge(aLowTorusRecontact.Reversed()),
                                        TopoDS::Edge(aLowFilletRecontact.Reversed()),
                                        TopoDS::Edge(aBackLineRecontact.Reversed()),
                                        anInitialBackRadial});
      const TopoDS_Wire aBackTerminalPlaneWire =
        FiniteTopology::MakeClosedWire({aBackChordTerminal,
                                        aBackTerminalRim,
                                        aHighRadialPlaneRecontact,
                                        aHighFilletRecontact,
                                        TopoDS::Edge(aHighTorusRecontact.Reversed()),
                                        aBackPlaneRecontact});
      BRepBuilderAPI_MakeFace aBackInitialPlaneSkin(aBackPlaneSupport.Plane(),
                                                    aBackInitialPlaneWire,
                                                    true),
        aBackTerminalPlaneSkin(BRepAdaptor_Surface(aBackPlaneMoved).Plane(),
                               aBackTerminalPlaneWire,
                               true);
      ASSERT_TRUE(aBackInitialPlaneSkin.IsDone());
      ASSERT_TRUE(aBackTerminalPlaneSkin.IsDone());
      TopoDS_Face anOrientedBackInitialPlane  = aBackInitialPlaneSkin.Face(),
                  anOrientedBackTerminalPlane = aBackTerminalPlaneSkin.Face();
      anOrientedBackInitialPlane.Orientation(aBackPlaneFace.Orientation());
      anOrientedBackTerminalPlane.Orientation(aBackPlaneMoved.Orientation());
      for (const TopoDS_Edge& anInitialBackTorusEdge :
           {aLowTorusInitial, anInitialBackArc, anInitialBackFilletSide})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anInitialBackTorusEdge,
                                                                         aBackTorusFace,
                                                                         aJoinTolerance));
      }
      for (const TopoDS_Edge& aTerminalBackTorusEdge : {aBackTerminalRim,
                                                        aHighTorusTerminal,
                                                        aTerminalBackFilletSide,
                                                        aTerminalBackArc,
                                                        aLowTorusTerminal})
      {
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(aTerminalBackTorusEdge,
                                                                         aBackTorusMoved,
                                                                         aJoinTolerance));
      }
      const TopoDS_Wire aBackInitialTorusWire =
        FiniteTopology::MakeClosedWire({TopoDS::Edge(aLowTorusInitial.Reversed()),
                                        TopoDS::Edge(anInitialBackArc.Reversed()),
                                        anInitialBackFilletSide});
      const TopoDS_Wire aBackTerminalTorusWire =
        FiniteTopology::MakeClosedWire({TopoDS::Edge(aBackTerminalRim.Reversed()),
                                        TopoDS::Edge(aHighTorusTerminal.Reversed()),
                                        aTerminalBackFilletSide,
                                        TopoDS::Edge(aTerminalBackArc.Reversed()),
                                        TopoDS::Edge(aLowTorusTerminal.Reversed()),
                                        TopoDS::Edge(aHighRadialTorusRecontact.Reversed())});
      TopoDS_Face anOrientedBackInitialTorus =
                    FiniteTopology::MakeSkin(aBackTorusFace, aBackInitialTorusWire, aJoinTolerance),
                  anOrientedBackTerminalTorus = FiniteTopology::MakeSkin(aBackTorusMoved,
                                                                         aBackTerminalTorusWire,
                                                                         aJoinTolerance);
      anOrientedBackInitialTorus.Orientation(aBackTorusFace.Orientation());
      anOrientedBackTerminalTorus.Orientation(aBackTorusMoved.Orientation());
      for (const TopoDS_Face& aPatchFace : {anOrientedBackInitialPlane,
                                            anOrientedBackTerminalPlane,
                                            anOrientedBackInitialTorus,
                                            anOrientedBackTerminalTorus})
      {
        EXPECT_TRUE(BRepCheck_Analyzer(aPatchFace).IsValid());
        aPatchBuilder.Add(aPatch, aPatchFace);
      }
      aPatchEdges.Clear();
      aPatchVertices.Clear();
      TopExp::MapShapes(aPatch, TopAbs_EDGE, aPatchEdges);
      TopExp::MapShapes(aPatch, TopAbs_VERTEX, aPatchVertices);
      EXPECT_EQ(aPatchEdges.Extent(), 58);
      EXPECT_EQ(aPatchVertices.Extent(), 36);
      int aFaceCount = 0;
      for (TopExp_Explorer anExplorer(aPatch, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
      {
        ++aFaceCount;
      }
      EXPECT_EQ(aFaceCount, 24);
      for (int anIndex = 1; anIndex <= aPatchEdges.Extent(); ++anIndex)
      {
        int aForwardCount = 0, aReverseCount = 0;
        for (TopExp_Explorer anExplorer(aPatch, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
        {
          if (anExplorer.Current().IsSame(aPatchEdges(anIndex)))
          {
            if (anExplorer.Current().Orientation() == TopAbs_FORWARD)
            {
              ++aForwardCount;
            }
            else if (anExplorer.Current().Orientation() == TopAbs_REVERSED)
            {
              ++aReverseCount;
            }
          }
        }
        EXPECT_EQ(aForwardCount, 1) << anIndex;
        EXPECT_EQ(aReverseCount, 1) << anIndex;
      }
      ASSERT_TRUE(BRep_Tool::IsClosed(aPatch));
      const TopoDS_Solid aClosedCutter = FiniteTopology::MakeClosedSolid(aPatch);
      std::clog << "Back reconstruction: closed solid valid, checking self-interference"
                << std::endl;
      BRepAlgoAPI_Check aClosedCheck;
      aClosedCheck.SetData(aClosedCutter, false, true);
      aClosedCheck.SetRunParallel(true);
      aClosedCheck.Perform();
      ASSERT_TRUE(aClosedCheck.IsValid());
      std::clog << "Back reconstruction: self-interference check passed" << std::endl;
      GProp_GProps aCutterProperties;
      BRepGProp::VolumeProperties(aClosedCutter, aCutterProperties);
      EXPECT_GT(aCutterProperties.Mass(), 0.);
      BRepClass3d_SolidClassifier aCutterClassifier(aClosedCutter);
      for (double anAxial : {0.05, 0.25, 0.45})
      {
        for (double aRadius : {0.5, 1.5, 2.5, 2.65})
        {
          for (double aPhiFraction : {0.1, 0.5, 0.9})
          {
            const double aPhi = 0.07652811280175946 + aPhiFraction * 0.5560373448622036;
            const gp_Pnt aInterior =
              gp_Pnt(anAxial, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi))
                .Transformed(aPlacement);
            aClassifier.Perform(aInterior, Precision::Confusion());
            ASSERT_EQ(aClassifier.State(), TopAbs_IN);
            for (double aTime : {0., 0.25 * anAngle, 0.5 * anAngle, 0.75 * anAngle, anAngle})
            {
              const gp_Pnt aMovedInterior =
                aInterior.Rotated(anAxis, aTime)
                  .Translated((aTime * aRise) * gp_Vec(anAxis.Direction()));
              aCutterClassifier.Perform(aMovedInterior, Precision::Confusion());
              EXPECT_EQ(aCutterClassifier.State(), TopAbs_IN);
            }
          }
        }
      }
      const TopoDS_Solid aStock =
        BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-0.01, 0., 0.), gp::DX()), 0.25, 3.).Solid();
      BRepAlgoAPI_Common             aStockCommon;
      NCollection_List<TopoDS_Shape> aStockArguments, aCutterTools;
      aStockArguments.Append(aStock);
      aCutterTools.Append(aClosedCutter);
      aStockCommon.SetArguments(aStockArguments);
      aStockCommon.SetTools(aCutterTools);
      aStockCommon.SetNonDestructive(true);
      aStockCommon.SetRunParallel(true);
      std::clog << "Back reconstruction: intersecting stock" << std::endl;
      aStockCommon.Build();
      std::clog << "Back reconstruction: stock intersection returned" << std::endl;
      ASSERT_TRUE(aStockCommon.IsDone());
      ASSERT_FALSE(aStockCommon.HasErrors());
      ASSERT_TRUE(BRepCheck_Analyzer(aStockCommon.Shape()).IsValid());
      GProp_GProps aCommonProperties;
      BRepGProp::VolumeProperties(aStockCommon.Shape(), aCommonProperties);
      EXPECT_GT(aCommonProperties.Mass(), 0.);
      EXPECT_LT(aCommonProperties.Mass(), 3. * aPi * 0.25 * 0.25);
      BRepClass3d_SolidClassifier aCommonClassifier(aStockCommon.Shape());
      int                         anOccupiedWitnessCount = 0, anExteriorWitnessCount = 0;
      for (double anX : {0.1, 0.5, 1., 1.5, 2., 2.5})
      {
        for (double aRadius : {0.10, 0.20, 0.24})
        {
          for (int anIndex = 0; anIndex < 8; ++anIndex)
          {
            const double aPhi = 2. * aPi * anIndex / 8.;
            const gp_Pnt aPoint(anX, aRadius * std::cos(aPhi), aRadius * std::sin(aPhi));
            const auto   aVisits    = anOracle.Occupied(aPoint, anAxis, aRise, -anAngle, 0., true);
            const bool   isOccupied = !aVisits.empty();
            aCutterClassifier.Perform(aPoint, Precision::Confusion());
            aCommonClassifier.Perform(aPoint, Precision::Confusion());
            EXPECT_EQ(aCutterClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
              << anX << ' ' << aRadius << ' ' << aPhi;
            EXPECT_EQ(aCommonClassifier.State(), isOccupied ? TopAbs_IN : TopAbs_OUT)
              << anX << ' ' << aRadius << ' ' << aPhi;
            if (isOccupied)
            {
              ++anOccupiedWitnessCount;
            }
            else
            {
              ++anExteriorWitnessCount;
            }
          }
        }
      }
      EXPECT_EQ(anOccupiedWitnessCount, 28);
      EXPECT_EQ(anExteriorWitnessCount, 116);
      // Independent inverse-motion witnesses on both original endpoint
      // supports. Local signed velocity also detects burial too shallow for
      // a finite outward-offset witness.
      for (double aU : {0.1, 0.29, 0.3, 0.31, 0.5, 0.7, 0.9})
      {
        for (double aV : {0.1, 0.3, 0.5, 0.7, 0.9})
        {
          const double aPhi        = aDomain.U0 + aU * (aDomain.U1 - aDomain.U0);
          const double aMeridian   = aDomain.V0 + aV * (aDomain.V1 - aDomain.V0);
          const gp_Pnt aTorusPoint = ElSLib::Value(aPhi, aMeridian, aSkinTorus);
          gp_Pnt       aPoint;
          gp_Vec       aDU, aDV;
          ElSLib::D1(aPhi, aMeridian, aSkinTorus, aPoint, aDU, aDV);
          gp_Vec aNormal = aDU.Crossed(aDV).Normalized();
          if (aSourceTorusFace.Orientation() == TopAbs_REVERSED)
          {
            aNormal.Reverse();
          }
          const gp_Pnt aTorusOutside = aTorusPoint.Translated(2.5e-6 * aNormal);
          const gp_Pnt aRimPoint     = ElSLib::Value(aPhi, aDomain.V1, aSkinTorus);
          const gp_Pnt aPlanePoint   = aCenter.Translated(aV * gp_Vec(aCenter, aRimPoint));
          const gp_Pnt aPlaneOutside = aPlanePoint.Translated(2.5e-6 * gp_Vec(aSpindle));
          double       aPlaneU, aPlaneV, aTerminalU, aTerminalV;
          ElSLib::Parameters(aSurface.Plane(), aPlanePoint, aPlaneU, aPlaneV);
          ElSLib::Parameters(BRepAdaptor_Surface(aTerminalCapSupport).Plane(),
                             aPlanePoint.Transformed(aTerminalPlacement),
                             aTerminalU,
                             aTerminalV);
          const gp_Vec anOmega(anAxis.Direction());
          const double aNormalSpeed =
            aNormal.Dot(anOmega.Crossed(gp_Vec(anAxis.Location(), aTorusPoint)) + aRise * anOmega);
          const bool isInitialTorusExposed =
            aNormalSpeed <= 0.0
            && anOracle.Occupied(aTorusOutside, anAxis, aRise, -anAngle, 0.0, true).empty();
          const bool isTerminalTorusExposed =
            aNormalSpeed >= 0.0
            && anOracle.Occupied(aTorusOutside, anAxis, aRise, 0.0, anAngle, true).empty();
          if (aU == 0.3 && aV == 0.1)
          {
            EXPECT_NEAR(aNormalSpeed, -0.0001411151728508142, 1.0e-10);
            const gp_Pnt aMovedTorusSample =
              aTorusPoint.Rotated(anAxis, 0.0001).Translated((aRise * 0.0001) * anOmega);
            const gp_Vec anOffset(aSkinTorus.Location(), aMovedTorusSample);
            const double aZ = anOffset.Dot(gp_Vec(aSkinTorus.Axis().Direction()));
            const double aR = (anOffset - aZ * gp_Vec(aSkinTorus.Axis().Direction())).Magnitude();
            EXPECT_NEAR(std::hypot(aR - aSkinTorus.MajorRadius(), aZ) - aSkinTorus.MinorRadius(),
                        -6.647655865e-9,
                        1.0e-10);
          }
          const bool isInitialPlaneExposed =
            anOracle.Occupied(aPlaneOutside, anAxis, aRise, -anAngle, 0.0, true).empty();
          const bool isTerminalPlaneExposed =
            anOracle.Occupied(aPlaneOutside, anAxis, aRise, 0.0, anAngle, true).empty();
          EXPECT_EQ(BRepClass_FaceClassifier(anInitialSkin,
                                             gp_Pnt2d(aPhi, aMeridian),
                                             Precision::PConfusion())
                      .State(),
                    isInitialTorusExposed ? TopAbs_IN : TopAbs_OUT)
            << aU << ' ' << aV;
          EXPECT_EQ(BRepClass_FaceClassifier(aTerminalSkin,
                                             gp_Pnt2d(aPhi, aMeridian),
                                             Precision::PConfusion())
                      .State(),
                    isTerminalTorusExposed ? TopAbs_IN : TopAbs_OUT)
            << aU << ' ' << aV;
          EXPECT_EQ(BRepClass_FaceClassifier(anInitialCap.Face(),
                                             gp_Pnt2d(aPlaneU, aPlaneV),
                                             Precision::PConfusion())
                      .State(),
                    isInitialPlaneExposed ? TopAbs_IN : TopAbs_OUT)
            << aU << ' ' << aV;
          EXPECT_EQ(BRepClass_FaceClassifier(aTerminalCap.Face(),
                                             gp_Pnt2d(aTerminalU, aTerminalV),
                                             Precision::PConfusion())
                      .State(),
                    isTerminalPlaneExposed ? TopAbs_IN : TopAbs_OUT)
            << aU << ' ' << aV;
        }
      }
      for (double aU : {0.1, 0.3, 0.5, 0.7, 0.85, 0.9, 0.95, 0.98})
      {
        const gp_Pnt aTorusGeneratorPoint = aTorusRibbon->Value(aU, 0.0);
        const auto   aTorusContactBand    = BRepSolidSweep::FiniteContactBand(
          anOracle.Occupied(aTorusGeneratorPoint, anAxis, aRise, -anAngle, anAngle, true),
          anAngle);
        ASSERT_TRUE(aTorusContactBand.has_value()) << aU;
        EXPECT_EQ(BRepClass_FaceClassifier(
                    aTrimmedTorus.Face(),
                    gp_Pnt2d(aU, 0.5 * (aTorusContactBand->First + aTorusContactBand->Last)),
                    Precision::PConfusion())
                    .State(),
                  TopAbs_IN)
          << aU;
        if (aTorusContactBand->First > 0.001)
        {
          EXPECT_EQ(BRepClass_FaceClassifier(aTrimmedTorus.Face(),
                                             gp_Pnt2d(aU, 0.5 * aTorusContactBand->First),
                                             Precision::PConfusion())
                      .State(),
                    TopAbs_OUT)
            << aU;
        }
      }
      for (int anIndex = 1; anIndex <= 10; ++anIndex)
      {
        const double aFraction = *aFoldFraction + (anEndFraction - *aFoldFraction) * anIndex / 11.0;
        const auto   aVisible  = aVisibleAt(aFraction);
        ASSERT_TRUE(aVisible.has_value());
        const double aU = aCurveFirst + aFraction * (aCurveLast - aCurveFirst);
        const double aT = 0.5 * (aVisible->First + aVisible->Last);
        EXPECT_EQ(
          BRepClass_FaceClassifier(aTrimmedFace.Face(), gp_Pnt2d(aU, aT), Precision::PConfusion())
            .State(),
          TopAbs_IN);
        if (aVisible->Last < anAngle - 0.001)
        {
          EXPECT_EQ(BRepClass_FaceClassifier(aTrimmedFace.Face(),
                                             gp_Pnt2d(aU, 0.5 * (aVisible->Last + anAngle)),
                                             Precision::PConfusion())
                      .State(),
                    TopAbs_OUT);
        }
      }
      gp_Pnt aTorusPoint;
      gp_Vec aTorusDu, aTorusDv;
      aTorusSupport.D1(aContactUV.X(), aContactUV.Y(), aTorusPoint, aTorusDu, aTorusDv);
      gp_Dir aTorusNormal(aTorusDu.Crossed(aTorusDv));
      if (aTangency->Root.Face.Orientation() == TopAbs_REVERSED)
      {
        aTorusNormal.Reverse();
      }
      for (int anIndex = 1; anIndex <= 3; ++anIndex)
      {
        const double aT = aJoinFirst + (aJoinLast - aJoinFirst) * anIndex / 4.0;
        const gp_Pnt aExact =
          aTangencyPoint.Rotated(anAxis, aT).Translated((aRise * aT) * gp_Vec(anAxis.Direction()));
        const gp_Vec aBisector = (gp_Vec(aSpindle.Rotated(anAxis, aT))
                                  + gp_Vec(aTorusNormal.Rotated(anAxis, aT - aJoinLag)))
                                   .Normalized();
        EXPECT_TRUE(anOracle
                      .Occupied(aExact.Translated(aJoinTolerance * aBisector),
                                anAxis,
                                aRise,
                                -anAngle,
                                0.0,
                                true)
                      .empty());
        EXPECT_FALSE(anOracle
                       .Occupied(aExact.Translated(-aJoinTolerance * aBisector),
                                 anAxis,
                                 aRise,
                                 -anAngle,
                                 0.0,
                                 true)
                       .empty());
      }
      EXPECT_THROW(BRepSolidSweep::RefineChordTemporalTangency(aSource,
                                                               aFirst,
                                                               aLast,
                                                               anAxis,
                                                               aRise,
                                                               *anEntryRoot,
                                                               {0.4865, 0.4876},
                                                               1.0e-7),
                   Standard_ConstructionError);
      const auto aReverseRoots  = BRepSolidSweep::IntersectChordRecontacts(aSource,
                                                                           aFirst,
                                                                           aLast,
                                                                           aReverseAxis,
                                                                           aRise,
                                                                           -0.4855,
                                                                           1.0e-7);
      bool       isReverseFound = false;
      for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aReverseRoots)
      {
        if (aRoot.Face.IsEqual(anEntryRoot->Face)
            && std::abs(aRoot.Fraction - anEntryRoot->Fraction) < 1.0e-7)
        {
          EXPECT_NEAR(aRoot.ChordDerivative, anEntryRoot->ChordDerivative, 1.0e-7);
          EXPECT_NEAR(aRoot.TemporalDerivative, -anEntryRoot->TemporalDerivative, 1.0e-7);
          isReverseFound = true;
        }
      }
      EXPECT_TRUE(isReverseFound);
      const auto aCountFillet = [&](double theLag) {
        int aCount = 0;
        for (const BRepSolidSweep::ChordRecontactRoot& aRoot : aRootsAt(theLag))
        {
          const BRepAdaptor_Surface aSupport(aRoot.Face);
          if (aSupport.GetType() == GeomAbs_Torus
              && std::abs(aSupport.Torus().Location().Transformed(aPlacement.Inverted()).X()
                          - 0.492)
                   <= 1.0e-7)
          {
            ++aCount;
          }
        }
        return aCount;
      };
      EXPECT_EQ(aCountFillet(0.4874), 2);
      EXPECT_EQ(aCountFillet(0.4876), 0);
      EXPECT_EQ(aCountFillet(0.49), 0);
      isFoldFound = true;
    }
  }
  ASSERT_TRUE(isFoldFound);

  // At this contact generator the plane recontact moves onto the rounded rim.
  const gp_Pnt aRimContact =
    gp_Pnt(0.5, 2.5408640292950944, 0.6681970099118104).Transformed(aPlacement);
  const double aRimLag   = 0.4850390072217181;
  const gp_Pnt aRimPoint = aRimContact.Rotated(anAxis, aRimLag)
                             .Translated((aRise * aRimLag) * gp_Vec(anAxis.Direction()))
                             .Transformed(aPlacement.Inverted());
  EXPECT_NEAR(aRimPoint.X(), 0.5, 1.0e-9);
  EXPECT_NEAR(std::hypot(aRimPoint.Y(), aRimPoint.Z()), aFront, 1.0e-9);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, ExactHelixIntersectsBox)
{
  const auto aBox = BRepPrimAPI_MakeBox(gp_Pnt(-2.0, 0.5, -4.0), 4.0, 1.0, 8.0).Solid();
  BRepSolidSweep::OrbitIntersector anIntersector(aBox, 1.0e-7);
  const double                     aPi = std::acos(-1.0);
  const auto aResult                   = anIntersector.Occupied(gp_Pnt(1.0, 0.0, 0.0),
                                                                gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1)),
                                                                0.25,
                                                                0.0,
                                                                4.0 * aPi);
  ASSERT_EQ(aResult.size(), 2u);
  EXPECT_NEAR(aResult[0].First, aPi / 6.0, 1.0e-7);
  EXPECT_NEAR(aResult[0].Last, 5.0 * aPi / 6.0, 1.0e-7);
  EXPECT_NEAR(aResult[1].First, 2.0 * aPi + aPi / 6.0, 1.0e-7);
  EXPECT_NEAR(aResult[1].Last, 2.0 * aPi + 5.0 * aPi / 6.0, 1.0e-7);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, NegativeRiseOnAxis)
{
  const auto aBox = BRepPrimAPI_MakeBox(gp_Pnt(-1.0, -1.0, -3.0), 2.0, 2.0, 2.0).Solid();
  BRepSolidSweep::OrbitIntersector anIntersector(aBox, 1.0e-7);
  const auto                       aResult =
    anIntersector.Occupied(gp_Pnt(), gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1)), -0.5, 0.0, 8.0);
  ASSERT_EQ(aResult.size(), 1u);
  EXPECT_NEAR(aResult[0].First, 2.0, 1.0e-7);
  EXPECT_NEAR(aResult[0].Last, 6.0, 1.0e-7);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarContactChordSplitsAtLocalFold)
{
  const gp_Ax1 anAxis(gp_Pnt(), gp_Dir(0, 0, 1));
  // On y=0 the x direction is tangent to the chord. With outward normal +X,
  // the zero-velocity chord instead lies on y=0 within an X-normal plane when
  // X is constant. Tilt the plane so the chord can span X while remaining a
  // contact line. Here y=0 and z=-x describe that contact line.
  const gp_Dir aNormal(1, 0, 1);
  const gp_Pnt aFirst(-1, 0, 1);
  const gp_Pnt aLast(3, 0, -3);
  const auto   aKept = BRepSolidSweep::ExposedPlanarChord(aFirst, aLast, aNormal, anAxis);
  ASSERT_TRUE(aKept.has_value());
  EXPECT_DOUBLE_EQ(aKept->First, 0.0);
  EXPECT_NEAR(aKept->Last, 0.25, 1e-15);
  const auto aReversed = BRepSolidSweep::ExposedPlanarChord(aLast, aFirst, aNormal, anAxis);
  ASSERT_TRUE(aReversed.has_value());
  EXPECT_NEAR(aReversed->First, 0.75, 1e-15);
  EXPECT_DOUBLE_EQ(aReversed->Last, 1.0);
  EXPECT_FALSE(BRepSolidSweep::ExposedPlanarChord(gp_Pnt(1, 0, -1), aLast, aNormal, anAxis));
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarContactNeutralChordIsRetained)
{
  const gp_Ax1 anAxis(gp_Pnt(), gp_Dir(0, 0, 1));
  const auto   aKept =
    BRepSolidSweep::ExposedPlanarChord(gp_Pnt(-1, 0, 0), gp_Pnt(1, 0, 0), gp_Dir(0, 0, 1), anAxis);
  ASSERT_TRUE(aKept.has_value());
  EXPECT_DOUBLE_EQ(aKept->First, 0.0);
  EXPECT_DOUBLE_EQ(aKept->Last, 1.0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, CurvedContactAccountsForSurfaceAcceleration)
{
  // Cylinder of radius two at (2,0,0), with angular and axial parameters.
  const gp_Dir aNormal(1, 0, 0);
  const gp_Vec aDu(0, 2, 0), aDv(0, 0, 1), aDuu(-2, 0, 0), aZero;
  const gp_Vec aVelocity(0, -2, -3);
  const auto   aClearance = [&](double theAcceleration) {
    return BRepSolidSweep::ContactClearanceAcceleration(aNormal,
                                                        aDu,
                                                        aDv,
                                                        aDuu,
                                                        aZero,
                                                        aZero,
                                                        aVelocity,
                                                        gp_Vec(theAcceleration, 0, 0));
  };
  EXPECT_DOUBLE_EQ(aClearance(0), 2);
  EXPECT_DOUBLE_EQ(aClearance(-2), 0);
  EXPECT_DOUBLE_EQ(aClearance(-3), -1);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, OrbitKeyAndLiftPreserveUnwrappedScrewMotion)
{
  const gp_Ax1 anAxis(gp_Pnt(1.0, 2.0, -3.0), gp_Dir(1.0, 2.0, 4.0));
  const gp_Pnt aPoint(3.0, -2.0, 0.1);
  const double anAngle = 19.25;
  for (const double aRise : {-0.7, 0.2})
  {
    const BRepSolidSweep::ScrewOrbitCoordinates aFrame(anAxis, aRise);
    const gp_Pnt                                aMoved =
      aPoint.Rotated(anAxis, anAngle).Translated((anAngle * aRise) * gp_Vec(anAxis.Direction()));
    const auto aKey = aFrame.Key(aPoint);
    EXPECT_LT(aFrame.Key(aMoved).Distance(aKey), 1e-12);
    EXPECT_LT(aFrame.Lift(aKey, aFrame.Axial(aMoved)).Distance(aMoved), 1e-12);
    EXPECT_NEAR(aFrame.Lag(aPoint, aMoved), anAngle, 1e-12);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, AnnularCapContactPreservesBore)
{
  const auto anAcross = BRepSolidSweep::AnnularContactSpans(1.0, 2.0, 0.0);
  ASSERT_EQ(anAcross.size(), 2u);
  EXPECT_EQ(anAcross[0], std::make_pair(-2.0, -1.0));
  EXPECT_EQ(anAcross[1], std::make_pair(1.0, 2.0));

  const auto aTangent = BRepSolidSweep::AnnularContactSpans(1.0, 2.0, -1.0);
  ASSERT_EQ(aTangent.size(), 1u);
  EXPECT_NEAR(aTangent[0].first, -std::sqrt(3.0), 1e-15);
  EXPECT_NEAR(aTangent[0].second, std::sqrt(3.0), 1e-15);
  EXPECT_TRUE(BRepSolidSweep::AnnularContactSpans(1.0, 2.0, 2.0).empty());
}

TEST(BRepSolidSweep_OrbitIntervalsTest, OffAxisOrbitIntersectsBothSidesOfAnnulus)
{
  const auto      anOuter = BRepPrimAPI_MakeCylinder(2.0, 4.0).Solid();
  const auto      anInner = BRepPrimAPI_MakeCylinder(1.0, 4.0).Solid();
  BRepAlgoAPI_Cut aCut(anOuter, anInner);
  ASSERT_FALSE(aCut.HasErrors());
  TopExp_Explorer aSolids(aCut.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(aSolids.More());
  BRepSolidSweep::OrbitIntersector anIntersector(TopoDS::Solid(aSolids.Current()), 1e-7);
  const double                     aTurn = 2.0 * std::acos(-1.0);
  const gp_Ax1                     anAxis(gp_Pnt(1.5, 0.0, 0.0), gp_Dir(0, 0, 1));
  const auto anIntervals = anIntersector.Occupied(gp_Pnt(2.5, 0.0, 1.0), anAxis, 0.15, 0.0, aTurn);
  ASSERT_EQ(anIntervals.size(), 2u);
  const double anOuterCrossing = std::acos(0.25);
  const double anInnerCrossing = std::acos(-0.75);
  EXPECT_NEAR(anIntervals[0].First, anOuterCrossing, 1e-7);
  EXPECT_NEAR(anIntervals[0].Last, anInnerCrossing, 1e-7);
  EXPECT_NEAR(anIntervals[1].First, aTurn - anInnerCrossing, 1e-7);
  EXPECT_NEAR(anIntervals[1].Last, aTurn - anOuterCrossing, 1e-7);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, PlanarScrewContactClipsBoreAndRadialSector)
{
  const double aPi = std::acos(-1.0);
  for (const double anAngle : {2.0 * aPi, aPi})
  {
    const auto      anOuter = BRepPrimAPI_MakeCylinder(2.0, 4.0, anAngle).Solid();
    const auto      anInner = BRepPrimAPI_MakeCylinder(1.0, 4.0, anAngle).Solid();
    BRepAlgoAPI_Cut aCut(anOuter, anInner);
    ASSERT_FALSE(aCut.HasErrors());

    TopoDS_Face aCap;
    for (TopExp_Explorer anExplorer(aCut.Shape(), TopAbs_FACE); anExplorer.More();
         anExplorer.Next())
    {
      const auto                aFace = TopoDS::Face(anExplorer.Current());
      const BRepAdaptor_Surface aSurface(aFace);
      if (aSurface.GetType() == GeomAbs_Plane
          && aSurface.Plane().Axis().Direction().IsParallel(gp::DZ(), Precision::Angular())
          && aSurface.Plane().Location().Z() < 1e-7)
      {
        aCap = aFace;
        break;
      }
    }
    ASSERT_FALSE(aCap.IsNull());
    // Normal velocity on the cap is y - 0.5 in this screw motion.
    const gp_Ax1 anAxis(gp_Pnt(0.0, 0.5, 0.0), gp::DX());
    const auto   aSpans = BRepSolidSweep::PlanarScrewContact(aCap, anAxis, 0.25);
    ASSERT_EQ(aSpans.size(), 2u);
    for (const auto& anEdge : aSpans)
    {
      BRepAdaptor_Curve aLine(anEdge);
      for (const double aT : {aLine.FirstParameter(), aLine.LastParameter()})
      {
        const gp_Pnt aP = aLine.Value(aT);
        EXPECT_NEAR(aP.Y(), 0.5, 1e-7);
        EXPECT_NEAR(aP.Z(), 0.0, 1e-7);
        EXPECT_NEAR(std::abs(aP.X()),
                    std::abs(aP.X()) < 1.0 ? std::sqrt(0.75) : std::sqrt(3.75),
                    1e-7);
      }
    }
    // The opposite contact line lies outside the half annulus.
    const auto aBeyondSector =
      BRepSolidSweep::PlanarScrewContact(aCap, gp_Ax1(gp_Pnt(0.0, -0.5, 0.0), gp::DX()), 0.25);
    EXPECT_EQ(aBeyondSector.size(), anAngle == aPi ? 0u : 2u);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvedContactRespectsCylinderSector)
{
  const double aPi = std::acos(-1.0);
  for (const double anAngle : {2.0 * aPi, aPi})
  {
    const auto  aCylinder = BRepPrimAPI_MakeCylinder(2.0, 4.0, anAngle).Solid();
    TopoDS_Face aLateral;
    for (TopExp_Explorer anExplorer(aCylinder, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
    {
      const auto aFace = TopoDS::Face(anExplorer.Current());
      if (BRepAdaptor_Surface(aFace).GetType() == GeomAbs_Cylinder)
      {
        aLateral = aFace;
      }
    }
    ASSERT_FALSE(aLateral.IsNull());

    const auto aRoots = BRepSolidSweep::RevolvedScrewContactAngles(aLateral, gp::OX(), 0.4, 1.2);
    ASSERT_EQ(aRoots.size(), anAngle == aPi ? 1u : 2u);
    EXPECT_NEAR(aRoots[0], std::atan2(0.4, 1.2), 1e-13);
    if (anAngle > aPi)
    {
      EXPECT_NEAR(aRoots[1], aRoots[0] + aPi, 1e-13);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvedContactSatisfiesNormalVelocityOnTorus)
{
  const double   aPi = std::acos(-1.0);
  const gp_Torus aTorus(gp_Ax3(), 3.0, 0.5);
  const auto aFace = BRepBuilderAPI_MakeFace(aTorus, 0.0, 2.0 * aPi, -0.5 * aPi, 0.5 * aPi).Face();
  const gp_Ax1        anAxis(gp_Pnt(0, 0.5, 0.2), gp::DX());
  constexpr double    aRise = 0.4;
  const gp_Vec        anOmega(anAxis.Direction());
  BRepAdaptor_Surface aSurface(aFace);
  for (const double aFraction : {0.35, 0.5, 0.67})
  {
    const double aV     = aSurface.FirstVParameter()
                          + aFraction * (aSurface.LastVParameter() - aSurface.FirstVParameter());
    const auto   aRoots = BRepSolidSweep::RevolvedScrewContactAngles(aFace, anAxis, aRise, aV);
    ASSERT_EQ(aRoots.size(), 2u);
    for (const double aU : aRoots)
    {
      gp_Pnt aPoint;
      gp_Vec aDu, aDv;
      aSurface.D1(aU, aV, aPoint, aDu, aDv);
      const auto aVelocity = anOmega.Crossed(gp_Vec(anAxis.Location(), aPoint)) + aRise * anOmega;
      EXPECT_NEAR(aDu.Crossed(aDv).Normalized().Dot(aVelocity), 0.0, 1e-12);
    }
  }
}

// Compare both representations against the existing independent closed-form
// contact root and its derivatives at identical off-knot parameters.
template <class Expected>
void CompareRegularContactDegrees(const TopoDS_Face&                     theFace,
                                  const BRepSolidSweep::ContactVelocity& theVelocity,
                                  const Expected&                        theExpected,
                                  const char*                            theFamily)
{
  const BRepAdaptor_Surface aSupport(theFace);
  const double aRadius = aSupport.GetType() == GeomAbs_Torus      ? aSupport.Torus().MajorRadius()
                         : aSupport.GetType() == GeomAbs_Cylinder ? aSupport.Cylinder().Radius()
                                                                  : aSupport.Cone().RefRadius();
  const std::array<double, 6> aNormalStations =
    aSupport.GetType() == GeomAbs_Torus      ? std::array<double, 6>{.001, .01, .2, .48, .75, .999}
    : aSupport.GetType() == GeomAbs_Cylinder ? std::array<double, 6>{.001, .01, .2, .5, .9, .999}
                                             : std::array<double, 6>{.001, .01, .2, .4, .75, .999};
  for (double aTolerance : {1.e-4, 1.e-6})
  {
    const auto aCubic =
      BRepSolidSweep::FitRevolvedGenerators(theFace, theVelocity, aTolerance, 513, {}, 3);
    const auto aQuintic =
      BRepSolidSweep::FitRevolvedGenerators(theFace, theVelocity, aTolerance, 513, {}, 5);
    const auto anAdaptive =
      BRepSolidSweep::FitRevolvedGenerators(theFace, theVelocity, aTolerance, 513, {}, 5, true);
    ASSERT_EQ(aCubic.size(), 2u);
    ASSERT_EQ(aQuintic.size(), 2u);
    ASSERT_EQ(anAdaptive.size(), 2u);
    for (double aSign : {-1., 1.})
    {
      gp_Pnt aStart;
      gp_Vec aUnused;
      theExpected(0., aSign, aStart, aUnused);
      const auto aBranch = [&](const auto& theCurves) {
        return theCurves[0]->StartPoint().Distance(aStart)
                   < theCurves[1]->StartPoint().Distance(aStart)
                 ? theCurves[0]
                 : theCurves[1];
      };
      const auto aC = aBranch(aCubic), aD = aBranch(aQuintic);
      const auto aE = aBranch(anAdaptive);
      ASSERT_TRUE(aE->Degree() == 3 || aE->Degree() == 5);
      const auto& aFixed = aE->Degree() == 3 ? aC : aD;
      EXPECT_EQ(aE->NbKnots(), aFixed->NbKnots());
      EXPECT_EQ(aE->NbPoles(), aFixed->NbPoles());
      std::cout << theFamily << " adaptive degree=" << aE->Degree() << " tolerance=" << aTolerance
                << " sign=" << aSign << " knots=" << aE->NbKnots() << " poles=" << aE->NbPoles()
                << std::endl;
      for (int aSample = 0; aSample < 31; ++aSample)
      {
        const double aParameter = (aSample + .371) / 31.;
        EXPECT_LE(aE->Value(aParameter).Distance(aFixed->Value(aParameter)), 1.e-12);
      }
      ASSERT_EQ(aD->Degree(), 5);
      ASSERT_EQ(aD->Continuity(), GeomAbs_C2);
      EXPECT_EQ(aD->NbPoles(), 3 * aD->NbKnots());
      EXPECT_LT(aD->NbPoles(), aC->NbPoles());
      for (int aKnot = 1; aKnot <= aD->NbKnots(); ++aKnot)
      {
        const double aU    = aD->Knot(aKnot);
        const int    aLast = aD->NbKnots();
        EXPECT_EQ(aD->Multiplicity(aKnot), aKnot == 1 || aKnot == aLast ? 6 : 3);
        gp_Pnt aReference;
        gp_Vec anExpectedD1, anExpectedD2;
        theExpected(aU, aSign, aReference, anExpectedD1, &anExpectedD2);
        for (int aSpan : {std::max(1, aKnot - 1), std::min(aKnot, aLast - 1)})
        {
          gp_Pnt aPoint;
          gp_Vec aD1, aD2;
          aD->LocalD2(aU, aSpan, aSpan + 1, aPoint, aD1, aD2);
          EXPECT_LE(aPoint.Distance(aReference), 1.e-10);
          EXPECT_LE((aD1 - anExpectedD1).Magnitude(),
                    1.e-8 * std::max(1., anExpectedD1.Magnitude()));
          EXPECT_LE((aD2 - anExpectedD2).Magnitude(),
                    1.e-6 * std::max(1., anExpectedD2.Magnitude()));
        }
      }
      std::array<std::array<double, 7>, 2> anErrors{};
      for (int aDegreeIndex = 0; aDegreeIndex < 2; ++aDegreeIndex)
      {
        const auto&   aCurve  = aDegreeIndex == 0 ? aC : aD;
        auto&         anError = anErrors[aDegreeIndex];
        constexpr int aCount  = 1021;
        for (int aIndex = 0; aIndex < aCount; ++aIndex)
        {
          const double aU = (aIndex + .371) / aCount;
          gp_Pnt       aPoint, anExpectedPoint;
          gp_Vec       aD1, aD2, anExpectedD1, anExpectedD2;
          theExpected(aU, aSign, anExpectedPoint, anExpectedD1, &anExpectedD2);
          aCurve->D2(aU, aPoint, aD1, aD2);
          const double aPosition = aPoint.Distance(anExpectedPoint);
          ASSERT_TRUE(std::isfinite(aPosition));
          anError[0] = std::max(anError[0], aPosition);
          anError[1] += aPosition * aPosition;
          if (aU > .005 && aU < .995)
          {
            const double aTangentError = aD1.Angle(anExpectedD1);
            const double aD2Error      = (aD2 - anExpectedD2).Magnitude();
            ASSERT_TRUE(std::isfinite(aTangentError));
            ASSERT_TRUE(std::isfinite(aD2Error));
            anError[2]              = std::max(anError[2], aTangentError);
            anError[3]              = std::max(anError[3], aD2Error);
            const double aCurvature = aD1.Crossed(aD2).Magnitude() / std::pow(aD1.Magnitude(), 3);
            const double anExpectedCurvature = anExpectedD1.Crossed(anExpectedD2).Magnitude()
                                               / std::pow(anExpectedD1.Magnitude(), 3);
            ASSERT_TRUE(std::isfinite(aCurvature));
            ASSERT_TRUE(std::isfinite(anExpectedCurvature));
            anError[4] = std::max(anError[4], std::abs(aCurvature - anExpectedCurvature));
          }
          const gp_Vec aNormal        = anExpectedD1.Crossed(theVelocity.At(anExpectedPoint));
          const gp_Vec anActualNormal = aD1.Crossed(theVelocity.At(aPoint));
          if (aNormal.Magnitude() > 1.e-10)
          {
            ASSERT_GT(anActualNormal.Magnitude(), 1.e-10);
            const double aNormalError = aNormal.Angle(anActualNormal);
            ASSERT_TRUE(std::isfinite(aNormalError));
            anError[5] = std::max(anError[5], aNormalError);
          }
        }
        anError[1] = std::sqrt(anError[1] / aCount);
        EXPECT_LE(anError[0], aTolerance);
        const gp_Ax1 anAxis(theVelocity.Origin, gp_Dir(theVelocity.Angular));
        const double aRise = theVelocity.Linear.Dot(gp_Vec(anAxis.Direction()));
        const auto   aRibbon =
          BRepSolidSweep::FitScrewContactRibbon(aCurve, anAxis, aRise, .35, aTolerance);
        ASSERT_FALSE(aRibbon.IsNull());
        EXPECT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aRibbon, 1.e-7).Face()).IsValid());
        for (double aU : aNormalStations)
        {
          gp_Pnt aReference;
          gp_Vec anExpectedD1;
          theExpected(aU, aSign, aReference, anExpectedD1);
          const gp_Vec aReferenceNormal = anExpectedD1.Crossed(theVelocity.At(aReference));
          for (double anAngle : {.0, .175, .35})
          {
            gp_Pnt aPoint;
            gp_Vec aDU, aDV;
            aRibbon->D1(aU, anAngle, aPoint, aDU, aDV);
            ASSERT_GT(aDU.Crossed(aDV).Magnitude(), gp::Resolution());
            ASSERT_GT(aReferenceNormal.Magnitude(), gp::Resolution());
            const double aNormalError =
              aDU.Crossed(aDV).Angle(aReferenceNormal.Rotated(anAxis, anAngle));
            ASSERT_TRUE(std::isfinite(aNormalError));
            anError[6] = std::max(anError[6], aNormalError);
          }
        }
        EXPECT_LE(anError[6], 10.0 * std::sqrt(aTolerance / aRadius));
        std::cout << theFamily << " degree=" << aCurve->Degree() << " tolerance=" << aTolerance
                  << " sign=" << aSign << " knots=" << aCurve->NbKnots()
                  << " poles=" << aCurve->NbPoles() << " pos=" << anError[0]
                  << " rms=" << anError[1] << " tangent=" << anError[2] << " D2=" << anError[3]
                  << " curvature=" << anError[4] << " normal=" << anError[5]
                  << " ribbonNormal=" << anError[6] << std::endl;
      }
      // The quintic representation is expected to improve derivative fidelity.
      EXPECT_LT(anErrors[1][2], anErrors[0][2]);
      EXPECT_LT(anErrors[1][3], anErrors[0][3]);
      EXPECT_LT(anErrors[1][4], anErrors[0][4]);
      EXPECT_LT(anErrors[1][5], anErrors[0][5]);
      if (BRepAdaptor_Surface(theFace).GetType() == GeomAbs_Cylinder && aTolerance == 1.e-6
          && aSign == 1.)
      {
        const TopoDS_Edge         anEdge = BRepBuilderAPI_MakeEdge(aD, .13, .89).Edge();
        const BRepAdaptor_Surface aFullSurface(theFace);
        const TopoDS_Face         aSkin = BRepBuilderAPI_MakeFace(aFullSurface.Cylinder(),
                                                                  0.,
                                                                  1.6,
                                                                  aFullSurface.FirstVParameter(),
                                                                  aFullSurface.LastVParameter())
                                            .Face();
        ASSERT_TRUE(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aSkin, 2.e-5));
        double     aFirst, aLast;
        const auto aPCurve = BRep_Tool::CurveOnSurface(anEdge, aSkin, aFirst, aLast);
        ASSERT_FALSE(aPCurve.IsNull());
        const BRepAdaptor_Surface aSurface(aSkin);
        for (int aSample = 0; aSample < 257; ++aSample)
        {
          const double   aU  = aFirst + (aLast - aFirst) * (aSample + .371) / 257.;
          const gp_Pnt2d aUV = aPCurve->Value(aU);
          EXPECT_LE(aD->Value(aU).Distance(aSurface.Value(aUV.X(), aUV.Y())), 2.e-5);
        }
      }
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, AdaptiveContactDegreePlansWithoutAlternativeCurves)
{
  constexpr double aTolerance = 1.e-6;
  for (double aScale : {1.e-8, 1.e-8 * 1.00001, 1.0, 1.00001})
  {
    const auto aBound = [&](double theLo, double theHi, int theDegree) {
      const double aH = theHi - theLo;
      // Exact sixth power y coordinate: fourth derivative <= 360 aScale,
      // sixth derivative is 720 aScale.
      return theDegree == 3 ? 360. * aScale * std::pow(aH, 4) / 384.
                            : 720. * aScale * std::pow(aH, 6) / 46080.;
    };
    const int aCubic   = BRepSolidSweep::PredictContactSpans(aBound, aTolerance, 513, {}, false, 3);
    const int aQuintic = BRepSolidSweep::PredictContactSpans(aBound, aTolerance, 513, {}, false, 5);
    const int aExpectedDegree = aScale < 1.e-6 ? 3 : 5;
    EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(aCubic, aQuintic, 2, 3, 5), aExpectedDegree);
    int        aJetEvaluations = 0;
    const auto aPoint  = [&](double theU) { return gp_Pnt(theU, aScale * std::pow(theU, 6), 0.); };
    const auto aSample = [&](double theU, int) {
      ++aJetEvaluations;
      return BRepSolidSweep::RevolvedContactSample{
        theU,
        aPoint(theU),
        gp_Vec(1., 6. * aScale * std::pow(theU, 5), 0.),
        gp_Vec(0., 30. * aScale * std::pow(theU, 4), 0.)};
    };
    const auto aCurve = BRepSolidSweep::FitRegularContactGenerator(aPoint,
                                                                   aSample,
                                                                   aBound,
                                                                   aTolerance,
                                                                   513,
                                                                   {},
                                                                   "capacity",
                                                                   "bound",
                                                                   "residual",
                                                                   false,
                                                                   5,
                                                                   true);
    ASSERT_FALSE(aCurve.IsNull());
    EXPECT_EQ(aCurve->Degree(), aExpectedDegree);
    EXPECT_EQ(aCurve->NbKnots() - 1, aExpectedDegree == 3 ? aCubic : aQuintic);
    EXPECT_EQ(aJetEvaluations, aCurve->NbKnots());
    for (int aIndex = 0; aIndex < 127; ++aIndex)
    {
      const double aU = (aIndex + .371) / 127.;
      EXPECT_LE(aCurve->Value(aU).Distance(aPoint(aU)), aTolerance);
    }
  }
  EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(1, 1, 2, 3, 5), 3);
  EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(3, 1, 2, 3, 5), 5);
  EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(3, 1, 2, 3, 3), 3);
  EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(0, 7, 2, 3, 3), 5);
  EXPECT_EQ(BRepSolidSweep::SelectHermiteDegree(0, 0, 2, 3, 5), 0);
  const auto aNonFinite = [](double, double, int) {
    return std::numeric_limits<double>::infinity();
  };
  EXPECT_EQ(BRepSolidSweep::PredictContactSpans(aNonFinite, aTolerance, 513, {}, false, 3), -1);
  const auto aTooCoarse = [](double, double, int) { return 1.; };
  EXPECT_EQ(BRepSolidSweep::PredictContactSpans(aTooCoarse, aTolerance, 2, {}, false, 3), 0);

  class CancelDuringPlanning : public Message_ProgressIndicator
  {
  public:
    void Cancel() { myCancelled = true; }

  protected:
    bool UserBreak() override { return myCancelled; }

    void Show(const Message_ProgressScope&, bool) override {}

  private:
    bool myCancelled = false;
  };

  const occ::handle<CancelDuringPlanning> aCancellation   = new CancelDuringPlanning;
  int                                     aBoundCalls     = 0;
  const auto                              aCancelledBound = [&](double, double, int) {
    ++aBoundCalls;
    aCancellation->Cancel();
    return 0.;
  };
  EXPECT_EQ(BRepSolidSweep::PredictContactSpans(aCancelledBound,
                                                aTolerance,
                                                513,
                                                aCancellation->Start(),
                                                false,
                                                3),
            0);
  EXPECT_EQ(aBoundCalls, 1);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, AdaptiveMotionSharesMixedDegreeBoundaries)
{
  const gp_Ax1     anAxis = gp::OX();
  constexpr double aRise = .2, aTolerance = 1.e-7, aJoinTolerance = 1.e-5;
  const gp_Pnt     aSource(0., 2., 0.);
  const gp_Pnt     aNeighborSource =
    aSource.Rotated(anAxis, .001).Translated((aRise * .001) * gp_Vec(anAxis.Direction()));
  const auto aGenerator = GC_MakeSegment(aSource, aSource.Translated(gp_Vec(1., 0., 0.))).Value();
  const auto aNeighborGenerator =
    GC_MakeSegment(aNeighborSource, aNeighborSource.Translated(gp_Vec(0., 1., 0.))).Value();
  const auto aShort =
    BRepSolidSweep::FitScrewContactRibbon(aGenerator, anAxis, aRise, .01, aTolerance, {}, 5, true);
  const auto aLong = BRepSolidSweep::FitScrewContactRibbon(aNeighborGenerator,
                                                           anAxis,
                                                           aRise,
                                                           1.3,
                                                           aTolerance,
                                                           {},
                                                           5,
                                                           true);
  ASSERT_FALSE(aShort.IsNull());
  ASSERT_FALSE(aLong.IsNull());
  EXPECT_EQ(aShort->VDegree(), 3);
  EXPECT_EQ(aLong->VDegree(), 5);
  EXPECT_EQ(aShort->NbVKnots() - 1, BRepSolidSweep::ScrewMotionSpanCount(2., .01, aTolerance, 3));
  EXPECT_NE(aShort->NbVKnots(), aLong->NbVKnots());
  const TopoDS_Face aShortFace = BRepBuilderAPI_MakeFace(aShort, 1.e-7).Face();
  const TopoDS_Face aLongFace  = BRepBuilderAPI_MakeFace(aLong, 1.e-7).Face();
  const double      aShortU = aShort->UKnot(1), aLongU = aLong->UKnot(1);
  const TopoDS_Edge aShared = BRepSolidSweep::MakeScrewContactJoinEdge(aShortFace,
                                                                       aShortU,
                                                                       {0., .01},
                                                                       aLongFace,
                                                                       aLongU,
                                                                       {0., 1.3},
                                                                       aSource,
                                                                       anAxis,
                                                                       aRise,
                                                                       .001,
                                                                       aJoinTolerance);
  ASSERT_FALSE(aShared.IsNull());
  const BRepAdaptor_Curve aCurve(aShared);
  for (const TopoDS_Face& aSupport : {aShortFace, aLongFace})
  {
    double     aFirst, aLast;
    const auto aPCurve = BRep_Tool::CurveOnSurface(aShared, aSupport, aFirst, aLast);
    ASSERT_FALSE(aPCurve.IsNull());
    const BRepAdaptor_Surface aSurface(aSupport);
    for (int aSample = 0; aSample < 31; ++aSample)
    {
      const double   aParameter = aFirst + (aLast - aFirst) * (aSample + .371) / 31.;
      const gp_Pnt2d aUV        = aPCurve->Value(aParameter);
      EXPECT_LE(aCurve.Value(aParameter).Distance(aSurface.Value(aUV.X(), aUV.Y())),
                aJoinTolerance);
    }
  }
  const auto anAligned =
    BRepSolidSweep::FitScrewContactRibbon(aGenerator, anAxis, aRise, .01, aTolerance, {}, 5);
  const TopoDS_Face anAlignedFace = BRepBuilderAPI_MakeFace(anAligned, 1.e-7).Face();
  const TopoDS_Edge anIso         = BRepBuilderAPI_MakeEdge(aShort->UIso(aShortU), 0., .01).Edge();
  BRepSolidSweep::FiniteTopology::AttachIso(anIso,
                                            anAlignedFace,
                                            gp_Pnt2d(anAligned->UKnot(1), 0.),
                                            gp_Pnt2d(anAligned->UKnot(1), .01),
                                            aJoinTolerance);
  double     aFirst, aLast;
  const auto aPCurve = BRep_Tool::CurveOnSurface(anIso, anAlignedFace, aFirst, aLast);
  ASSERT_FALSE(aPCurve.IsNull());
  for (int aSample = 0; aSample < 31; ++aSample)
  {
    const double   aParameter = aFirst + (aLast - aFirst) * (aSample + .371) / 31.;
    const gp_Pnt2d aUV        = aPCurve->Value(aParameter);
    EXPECT_LE(aShort->Value(aShortU, aParameter).Distance(anAligned->Value(aUV.X(), aUV.Y())),
              aJoinTolerance);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, QuinticBoundaryBoundsInteriorSecondDerivative)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 6);
  for (int aPole = 1; aPole <= 6; ++aPole)
  {
    aPoles(aPole) = gp_Pnt(.2 * aPole, std::max(0, aPole - 3), 0.);
  }
  const occ::handle<Geom_BezierCurve> anArc = new Geom_BezierCurve(aPoles);
  gp_Pnt                              aPoint;
  gp_Vec                              aD1, aD2;
  anArc->D2(0., aPoint, aD1, aD2);
  const double aFirst = aD2.Magnitude();
  anArc->D2(1., aPoint, aD1, aD2);
  const double aLast  = aD2.Magnitude();
  const double aBound = BRepSolidSweep::TorusPlaneTrim::BezierSecondDerivativeBound(anArc, 1.);
  double       aMax   = 0.;
  for (int aSample = 0; aSample <= 100; ++aSample)
  {
    anArc->D2(aSample / 100., aPoint, aD1, aD2);
    aMax = std::max(aMax, aD2.Magnitude());
  }
  EXPECT_GT(aMax, std::max(aFirst, aLast));
  EXPECT_LE(aMax, aBound);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RotatingTorusRefinesLocalizedContactCurvature)
{
  constexpr double  aMajor = 3.0, aMinor = 0.5, aRise = 0.4;
  const double      aPi = std::acos(-1.0);
  const gp_Torus    aTorus(gp_Ax3(), aMajor, aMinor);
  const TopoDS_Face aFace =
    BRepBuilderAPI_MakeFace(aTorus, 0.0, 2.0 * aPi, -0.5 * aPi, 0.5 * aPi).Face();
  const BRepAdaptor_Surface aSurface(aFace);
  const double aFirst = aSurface.FirstVParameter(), aSpan = aSurface.LastVParameter() - aFirst;
  const gp_Ax1 anAxis(gp_Pnt(0.0, 0.5, 0.2), gp::DX());
  const auto   aVelocity  = BRepSolidSweep::ContactVelocity::Screw(anAxis, aRise);
  const auto   anExpected = [&](double  theU,
                                double  theSign,
                                gp_Pnt& thePoint,
                                gp_Vec& theTangent,
                                gp_Vec* theAcceleration = nullptr) {
    const double   aV   = aFirst + aSpan * (1.0 - std::cos(aPi * theU)) / 2.0;
    const double   aDV  = aSpan * aPi * std::sin(aPi * theU) / 2.0;
    const double   aCos = std::cos(aV), aSin = std::sin(aV);
    const gp_Vec2d aW(aRise * aCos, 0.2 * aCos + aMajor * aSin);
    const gp_Vec2d aWV(-aRise * aSin, -0.2 * aSin + aMajor * aCos);
    const gp_Vec2d aJW(-aW.Y(), aW.X()), aJWV(-aWV.Y(), aWV.X());
    const double   aD = -0.5 * aSin, aDVSpeed = -0.5 * aCos;
    const double   aL = aW.SquareMagnitude(), aLV = 2.0 * aW.Dot(aWV);
    const double aGap = std::sqrt(aL - aD * aD), aGapV = (aLV - 2.0 * aD * aDVSpeed) / (2.0 * aGap);
    const gp_Vec2d anE = (-aD * aW + theSign * aGap * aJW) / aL;
    const gp_Vec2d anEV =
      (-aDVSpeed * aW - aD * aWV + theSign * (aGapV * aJW + aGap * aJWV) - aLV * anE) / aL;
    const double aRho = aMajor + aMinor * aCos, aRhoV = -aMinor * aSin;
    thePoint.SetCoord(aRho * anE.X(), aRho * anE.Y(), aMinor * aSin);
    theTangent.SetCoord(aDV * (aRhoV * anE.X() + aRho * anEV.X()),
                        aDV * (aRhoV * anE.Y() + aRho * anEV.Y()),
                        aDV * aMinor * aCos);
    if (theAcceleration != nullptr)
    {
      const double   aDDV   = aSpan * aPi * aPi * std::cos(aPi * theU) / 2.;
      const double   aLVV   = 2. * (aWV.SquareMagnitude() - aL);
      const double   aGapVV = (aLVV / 2. - aDVSpeed * aDVSpeed + aD * aD - aGapV * aGapV) / aGap;
      const gp_Vec2d anEVV =
        (2. * aD * aW - 2. * aDVSpeed * aWV + theSign * ((aGapVV - aGap) * aJW + 2. * aGapV * aJWV)
         - aLVV * anE - 2. * aLV * anEV)
        / aL;
      const gp_Vec2d anXY = aDDV * (aRhoV * anE + aRho * anEV)
                            + aDV * aDV * (-aMinor * aCos * anE + 2. * aRhoV * anEV + aRho * anEVV);
      theAcceleration->SetCoord(anXY.X(), anXY.Y(), aMinor * (aDDV * aCos - aDV * aDV * aSin));
    }
  };
  CompareRegularContactDegrees(aFace, aVelocity, anExpected, "Torus");
  int    aPreviousKnots = 0;
  double aPreviousError = std::numeric_limits<double>::infinity();
  for (double aTolerance : {1.0e-4, 1.0e-6})
  {
    const auto aCurves = BRepSolidSweep::FitRevolvedGenerators(aFace, aVelocity, aTolerance, 513);
    ASSERT_EQ(aCurves.size(), 2u);
    int    aTotalKnots = 0, aBranchSigns = 0;
    double aMaxError = 0.0;
    for (const auto& aCurve : aCurves)
    {
      gp_Pnt aPositive, aNegative;
      gp_Vec aUnused;
      anExpected(0.0, 1.0, aPositive, aUnused);
      anExpected(0.0, -1.0, aNegative, aUnused);
      const int aSign =
        aCurve->StartPoint().Distance(aPositive) < aCurve->StartPoint().Distance(aNegative) ? 1
                                                                                            : -1;
      aBranchSigns += aSign;
      gp_Pnt aPoint, aExpected;
      gp_Vec aTangent, anExpectedTangent;
      for (double aU : {0.0, 1.0})
      {
        anExpected(aU, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aU, aPoint, aTangent);
        EXPECT_LE(aPoint.Distance(aExpected), 1.0e-10);
        EXPECT_LE(aTangent.Magnitude(), 1.0e-9);
      }
      double        aWorst = 0.0, aSumSquared = 0.0, aWorstU = 0.0, aTangentError = 0.0;
      constexpr int aSamples = 1021;
      for (int anIndex = 0; anIndex < aSamples; ++anIndex)
      {
        const double aU = (anIndex + 0.371) / aSamples;
        anExpected(aU, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aU, aPoint, aTangent);
        const double anError = aPoint.Distance(aExpected);
        ASSERT_TRUE(std::isfinite(anError));
        aSumSquared += anError * anError;
        if (anError > aWorst)
        {
          aWorst  = anError;
          aWorstU = aU;
        }
        if (aU > 0.005 && aU < 0.995)
        {
          aTangentError = std::max(aTangentError, aTangent.Angle(anExpectedTangent));
        }
      }
      double aKnotError = 0.0, aKnotTangentError = 0.0;
      for (int anIndex = 2; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aU = aCurve->Knot(anIndex);
        anExpected(aU, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aU, aPoint, aTangent);
        const double anError          = aPoint.Distance(aExpected),
                     aDerivativeError = (aTangent - anExpectedTangent).Magnitude();
        ASSERT_TRUE(std::isfinite(anError));
        ASSERT_TRUE(std::isfinite(aDerivativeError));
        aKnotError        = std::max(anError, aKnotError);
        aKnotTangentError = std::max(aDerivativeError, aKnotTangentError);
      }
      EXPECT_LE(aKnotError, 1.0e-10);
      EXPECT_LE(aKnotTangentError, 1.0e-8);
      double aMinCenter = 1.0, aMaxEnd = 0.0;
      for (int anIndex = 1; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aLo = aCurve->Knot(anIndex), aHi = aCurve->Knot(anIndex + 1);
        if (aLo > 0.35 && aHi < 0.6)
        {
          aMinCenter = std::min(aMinCenter, aHi - aLo);
        }
        if (aLo > 0.8)
        {
          aMaxEnd = std::max(aMaxEnd, aHi - aLo);
        }
      }
      const auto aRibbon =
        BRepSolidSweep::FitScrewContactRibbon(aCurve, anAxis, aRise, 0.35, aTolerance);
      ASSERT_FALSE(aRibbon.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aRibbon, 1.0e-7).Face()).IsValid());
      double aNormalError = 0.0, aNormalU = 0.0, aNormalAngle = 0.0, aGeneratorNormalError = 0.0;
      for (double aU : {0.001, 0.01, 0.2, 0.48, 0.75, 0.999})
      {
        anExpected(aU, aSign, aExpected, anExpectedTangent);
        const gp_Vec aNormal = anExpectedTangent.Crossed(aVelocity.At(aExpected));
        for (double anAngle : {0.0, 0.175, 0.35})
        {
          gp_Pnt aRibbonPoint;
          gp_Vec aDU, aDV;
          aRibbon->D1(aU, anAngle, aRibbonPoint, aDU, aDV);
          const gp_Vec aFittedNormal = aDU.Crossed(aDV);
          ASSERT_GT(aNormal.Magnitude(), gp::Resolution());
          ASSERT_GT(aFittedNormal.Magnitude(), gp::Resolution());
          const double anError = aFittedNormal.Angle(aNormal.Rotated(anAxis, anAngle));
          if (anError > aNormalError)
          {
            aNormalError = anError;
            aNormalU     = aU;
            aNormalAngle = anAngle;
            gp_Pnt aGP;
            gp_Vec aGT;
            aCurve->D1(aU, aGP, aGT);
            aGeneratorNormalError = aGT.Crossed(aVelocity.At(aGP)).Angle(aNormal);
          }
        }
      }
      EXPECT_LE(aNormalError, 10.0 * std::sqrt(aTolerance / aMajor));
      std::cout << "Torus fit tolerance=" << aTolerance << " sign=" << aSign
                << " knots=" << aCurve->NbKnots() << " poles=" << aCurve->NbPoles()
                << " max=" << aWorst << " rms=" << std::sqrt(aSumSquared / aSamples)
                << " worstU=" << aWorstU << " tangent(rad)=" << aTangentError
                << " normal(rad)=" << aNormalError << " worstNormalU=" << aNormalU
                << " angle=" << aNormalAngle << " generatorNormal=" << aGeneratorNormalError
                << " centerStep=" << aMinCenter << " endStep=" << aMaxEnd << std::endl;
      EXPECT_LE(aWorst, aTolerance);
      EXPECT_LT(aMinCenter, 0.5 * aMaxEnd);
      aTotalKnots += aCurve->NbKnots();
      aMaxError = std::max(aMaxError, aWorst);
    }
    EXPECT_EQ(aBranchSigns, 0);
    EXPECT_GT(aTotalKnots, aPreviousKnots);
    EXPECT_LT(aMaxError, aPreviousError);
    aPreviousKnots = aTotalKnots;
    aPreviousError = aMaxError;
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, TorusContactRejectsMergedRootInterval)
{
  const double   aPi = std::acos(-1.0);
  const gp_Torus aTorus(gp_Ax3(), 3.0, 0.5);
  const auto     aVelocity =
    BRepSolidSweep::ContactVelocity::Screw(gp_Ax1(gp_Pnt(0.0, 4.0, 0.2), gp::DX()), 0.4);
  int        anEvaluations = 0;
  const auto aPointAt      = [&](double) {
    ++anEvaluations;
    return gp_Pnt();
  };
  // The axial normal-speed coefficient exceeds the transverse harmonic at
  // the meridian ends, so the full interval contains merged contact roots.
  EXPECT_TRUE(BRepSolidSweep::FitRegularTorusGenerator(aTorus,
                                                       aVelocity,
                                                       -0.5 * aPi,
                                                       0.5 * aPi,
                                                       aPointAt,
                                                       1.0e-6,
                                                       513,
                                                       {})
                .IsNull());
  EXPECT_EQ(anEvaluations, 0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, SharpContactChangesAtFaceNormalVelocityRoot)
{
  const auto  aBox = BRepPrimAPI_MakeBox(2.0, 2.0, 2.0).Solid();
  TopoDS_Face aRight, aTop;
  for (TopExp_Explorer anExplorer(aBox, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    const auto aFace  = TopoDS::Face(anExplorer.Current());
    const auto aPlane = BRepAdaptor_Surface(aFace).Plane();
    if (aPlane.Axis().Direction().IsParallel(gp::DX(), Precision::Angular())
        && std::abs(aPlane.Location().X() - 2.0) < 1e-7)
    {
      aRight = aFace;
    }
    if (aPlane.Axis().Direction().IsParallel(gp::DZ(), Precision::Angular())
        && std::abs(aPlane.Location().Z() - 2.0) < 1e-7)
    {
      aTop = aFace;
    }
  }
  ASSERT_FALSE(aRight.IsNull());
  ASSERT_FALSE(aTop.IsNull());
  TopoDS_Edge aShared;
  for (TopExp_Explorer aRightEdge(aRight, TopAbs_EDGE); aRightEdge.More(); aRightEdge.Next())
  {
    for (TopExp_Explorer aTopEdge(aTop, TopAbs_EDGE); aTopEdge.More(); aTopEdge.Next())
    {
      if (aRightEdge.Current().IsSame(aTopEdge.Current()))
      {
        aShared = TopoDS::Edge(aRightEdge.Current());
      }
    }
  }
  ASSERT_FALSE(aShared.IsNull());

  // On the right face n.v = rise, while on the top face n.v = y - 1.
  const gp_Ax1 anAxis(gp_Pnt(0.0, 1.0, 0.0), gp::DX());
  const auto   aSpans = BRepSolidSweep::SharpScrewContactSpans(aShared, aRight, aTop, anAxis, 0.25);
  ASSERT_EQ(aSpans.size(), 1u);
  const BRepAdaptor_Curve aSection(aShared);
  const double            aFirstY = aSection.Value(aSpans[0].first).Y();
  const double            aLastY  = aSection.Value(aSpans[0].second).Y();
  EXPECT_NEAR(std::min(aFirstY, aLastY), 0.0, 1e-7);
  EXPECT_NEAR(std::max(aFirstY, aLastY), 1.0, 1e-7);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, ScrewRibbonRetainsRationalGeneratorAndMotionTolerance)
{
  const occ::handle<Geom_Circle>       aCircle    = new Geom_Circle(gp_Ax2(), 2.0);
  const occ::handle<Geom_TrimmedCurve> aGenerator = new Geom_TrimmedCurve(aCircle, 0.1, 2.2);
  const gp_Ax1                         anAxis(gp_Pnt(1.1, -0.3, 0.7), gp_Dir(1.0, 2.0, 4.0));
  const gp_Vec                         aDirection(anAxis.Direction());
  constexpr double                     aRise = -0.4, anAngle = 5.8, aTolerance = 1e-6;
  const auto                           aRibbon =
    BRepSolidSweep::FitScrewContactRibbon(aGenerator, anAxis, aRise, anAngle, aTolerance);
  ASSERT_FALSE(aRibbon.IsNull());
  EXPECT_EQ(aRibbon->VDegree(), 5);
  double aU0, aU1, aV0, aV1;
  aRibbon->Bounds(aU0, aU1, aV0, aV1);
  EXPECT_DOUBLE_EQ(aV0, 0.0);
  EXPECT_DOUBLE_EQ(aV1, anAngle);
  ASSERT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aRibbon, 1e-7).Face()).IsValid());
  for (int aSampleIndex = 0; aSampleIndex <= 14; ++aSampleIndex)
  {
    const double aU     = aU0 + (aU1 - aU0) * aSampleIndex / 14.0;
    const auto   aStart = aRibbon->Value(aU, 0.0);
    EXPECT_NEAR(aStart.XYZ().Modulus(), 2.0, 1e-13);
    for (int aStationIndex = 0; aStationIndex <= 201; ++aStationIndex)
    {
      const double aT         = anAngle * aStationIndex / 201.0;
      const auto   anExpected = aStart.Rotated(anAxis, aT).Translated((aRise * aT) * aDirection);
      EXPECT_LE(aRibbon->Value(aU, aT).Distance(anExpected), aTolerance);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, QuinticScrewRibbonPreservesMotionDerivatives)
{
  const occ::handle<Geom_Circle>       aCircle    = new Geom_Circle(gp_Ax2(), 2.0);
  const occ::handle<Geom_TrimmedCurve> aGenerator = new Geom_TrimmedCurve(aCircle, 0.1, 2.2);
  const gp_Ax1                         anAxis(gp_Pnt(1.1, -0.3, 0.7), gp_Dir(1.0, 2.0, 4.0));
  const gp_Vec                         anOmega(anAxis.Direction());
  constexpr double                     aRise = -0.4, anAngle = 5.8, aTolerance = 1.0e-6;
  const auto                           aCubic =
    BRepSolidSweep::FitScrewContactRibbon(aGenerator, anAxis, aRise, anAngle, aTolerance, {}, 3);
  const auto aQuintic =
    BRepSolidSweep::FitScrewContactRibbon(aGenerator, anAxis, aRise, anAngle, aTolerance, {}, 5);
  ASSERT_FALSE(aCubic.IsNull());
  ASSERT_FALSE(aQuintic.IsNull());
  ASSERT_EQ(aQuintic->VDegree(), 5);
  EXPECT_LT(aQuintic->NbVPoles(), aCubic->NbVPoles());
  EXPECT_EQ(aQuintic->NbUPoles(), aCubic->NbUPoles());
  EXPECT_EQ(aQuintic->UDegree(), aCubic->UDegree());
  EXPECT_EQ(aQuintic->NbUKnots(), aCubic->NbUKnots());
  for (int i = 1; i <= aCubic->NbUPoles(); ++i)
  {
    EXPECT_DOUBLE_EQ(aQuintic->Weight(i, 1), aCubic->Weight(i, 1));
    EXPECT_DOUBLE_EQ(aQuintic->Pole(i, 1).Distance(aCubic->Pole(i, 1)), 0.0);
  }
  for (int i = 1; i <= aCubic->NbUKnots(); ++i)
  {
    EXPECT_DOUBLE_EQ(aQuintic->UKnot(i), aCubic->UKnot(i));
    EXPECT_EQ(aQuintic->UMultiplicity(i), aCubic->UMultiplicity(i));
  }
  ASSERT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aQuintic, 1e-7).Face()).IsValid());
  double aU0, aU1, aV0, aV1;
  aQuintic->Bounds(aU0, aU1, aV0, aV1);
  EXPECT_DOUBLE_EQ(aV0, 0.0);
  EXPECT_DOUBLE_EQ(aV1, anAngle);
  for (double aFraction : {0.173, 0.531, 0.827})
  {
    const double aU     = aU0 + (aU1 - aU0) * aFraction;
    const gp_Pnt aStart = aCubic->Value(aU, 0.0);
    gp_Pnt       aReference;
    gp_Vec       aSourceTangent, aUnused;
    aCubic->D1(aU, 0.0, aReference, aSourceTangent, aUnused);
    const auto aCheck = [&](const occ::handle<Geom_BSplineSurface>& theRibbon) {
      const auto aCurve = occ::down_cast<Geom_BSplineCurve>(theRibbon->UIso(aU));
      if (aCurve.IsNull())
      {
        ADD_FAILURE() << "Missing motion isocurve";
        return std::array<double, 4>{};
      }
      const auto aBound = BRepSolidSweep::ScrewTrajectoryError(aCurve, aStart, anAxis, aRise);
      EXPECT_TRUE(aBound.has_value());
      double aWorst = 0., aWorstTangent = 0., aWorstAcceleration = 0., aWorstNormal = 0.;
      for (int i = 0; i < 401; ++i)
      {
        const double aV        = anAngle * (i + 0.371) / 401.;
        const gp_Pnt aPosition = aStart.Rotated(anAxis, aV).Translated((aRise * aV) * anOmega);
        const gp_Vec aVelocity =
          anOmega.Crossed(gp_Vec(anAxis.Location(), aPosition)) + aRise * anOmega;
        const gp_Vec anAcceleration =
          anOmega.Crossed(anOmega.Crossed(gp_Vec(anAxis.Location(), aPosition)));
        gp_Pnt aPoint;
        gp_Vec aD1, aD2, aDU, aDV;
        aCurve->D2(aV, aPoint, aD1, aD2);
        aWorst             = std::max(aWorst, aPoint.Distance(aPosition));
        aWorstTangent      = std::max(aWorstTangent, (aD1 - aVelocity).Magnitude());
        aWorstAcceleration = std::max(aWorstAcceleration, (aD2 - anAcceleration).Magnitude());
        theRibbon->D1(aU, aV, aPoint, aDU, aDV);
        const gp_Vec aNormal = aSourceTangent.Rotated(anAxis, aV).Crossed(aVelocity);
        if (aNormal.Magnitude() > 1e-10)
        {
          EXPECT_GT(aDU.Crossed(aDV).Magnitude(), 1e-10);
        }
        if (aNormal.Magnitude() > 1e-10 && aDU.Crossed(aDV).Magnitude() > 1e-10)
        {
          aWorstNormal = std::max(aWorstNormal, aDU.Crossed(aDV).Angle(aNormal));
        }
      }
      EXPECT_LE(aWorst, aTolerance);
      if (aBound)
      {
        EXPECT_LE(aWorst, *aBound);
      }
      const auto aDamaged = occ::down_cast<Geom_BSplineCurve>(aCurve->Copy());
      aDamaged->SetPole(2, aDamaged->Pole(2).Translated(gp_Vec(0.0001, 0.0, 0.0)));
      const auto aDamagedBound =
        BRepSolidSweep::ScrewTrajectoryError(aDamaged, aStart, anAxis, aRise);
      EXPECT_TRUE(aDamagedBound.has_value());
      if (aDamagedBound)
      {
        EXPECT_GT(*aDamagedBound, aTolerance);
      }
      const auto anUnsupported = occ::down_cast<Geom_BSplineCurve>(aCurve->Copy());
      anUnsupported->IncreaseDegree(6);
      EXPECT_THROW(BRepSolidSweep::ScrewTrajectoryError(anUnsupported, aStart, anAxis, aRise),
                   Standard_ConstructionError);
      return std::array<double, 4>{aWorst, aWorstTangent, aWorstAcceleration, aWorstNormal};
    };
    const auto aCubicErrors = aCheck(aCubic), aQuinticErrors = aCheck(aQuintic);
    EXPECT_LT(aQuinticErrors[1], aCubicErrors[1]);
    EXPECT_LT(aQuinticErrors[2], aCubicErrors[2]);
    EXPECT_LT(aQuinticErrors[3], aCubicErrors[3]);
    const auto aCurve = occ::down_cast<Geom_BSplineCurve>(aQuintic->UIso(aU));
    for (int i = 1; i < aCurve->NbKnots(); ++i)
    {
      for (int j : {i, i + 1})
      {
        const double aV = aCurve->Knot(j);
        gp_Pnt       aPoint;
        gp_Vec       aD1, aD2;
        aCurve->LocalD2(aV, i, i + 1, aPoint, aD1, aD2);
        const gp_Pnt aExpected = aStart.Rotated(anAxis, aV).Translated((aRise * aV) * anOmega);
        EXPECT_LE(aPoint.Distance(aExpected), 1e-12);
        EXPECT_LE((aD1 - (anOmega.Crossed(gp_Vec(anAxis.Location(), aExpected)) + aRise * anOmega))
                    .Magnitude(),
                  1e-10);
        EXPECT_LE((aD2 - anOmega.Crossed(anOmega.Crossed(gp_Vec(anAxis.Location(), aExpected))))
                    .Magnitude(),
                  1e-9);
      }
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvedGeneratorStopsAtSectorBoundary)
{
  const gp_Cylinder aCylinder(gp_Ax3(), 2.0);
  const auto        aFace = BRepBuilderAPI_MakeFace(aCylinder, 0.0, 0.35, 0.0, 4.0).Face();
  const auto aCurves      = BRepSolidSweep::FitRevolvedScrewGenerators(aFace, gp::OX(), 0.4, 1e-6);
  ASSERT_EQ(aCurves.size(), 1u);
  const double aFirstV = 0.4 / std::tan(0.35);
  EXPECT_NEAR(aCurves[0]->StartPoint().Z(), aFirstV, 1e-7);
  EXPECT_NEAR(aCurves[0]->EndPoint().Z(), 4.0, 1e-7);
  for (int aSampleIndex = 0; aSampleIndex <= 76; ++aSampleIndex)
  {
    const auto aP = aCurves[0]->Value(aSampleIndex / 76.0);
    EXPECT_NEAR(std::hypot(aP.X(), aP.Y()), 2.0, 1e-6);
    EXPECT_NEAR(aP.X() * 0.4 - aP.Y() * aP.Z(), 0.0, 4e-6);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RotatingCylinderRefinesLocalizedContactCurvature)
{
  constexpr double  aRadius = 2.0, aRise = 0.05, aFirst = 0.02, aLast = 2.0;
  const double      aPi = std::acos(-1.0);
  const TopoDS_Face aFace =
    BRepBuilderAPI_MakeFace(gp_Cylinder(gp_Ax3(), aRadius), 0.0, 2.0 * aPi, aFirst, aLast).Face();
  const auto anExpected = [&](double  theT,
                              double  theSign,
                              gp_Pnt& thePoint,
                              gp_Vec& theTangent,
                              gp_Vec* theAcceleration = nullptr) {
    const double aV  = aFirst + (aLast - aFirst) * (1.0 - std::cos(aPi * theT)) / 2.0;
    const double aD  = std::hypot(aV, aRise);
    const double aDV = (aLast - aFirst) * aPi * std::sin(aPi * theT) / 2.0;
    thePoint.SetCoord(theSign * aRadius * aV / aD, theSign * aRadius * aRise / aD, aV);
    theTangent.SetCoord(theSign * aRadius * aRise * aRise * aDV / (aD * aD * aD),
                        -theSign * aRadius * aRise * aV * aDV / (aD * aD * aD),
                        aDV);
    if (theAcceleration != nullptr)
    {
      const double aDDV = (aLast - aFirst) * aPi * aPi * std::cos(aPi * theT) / 2.;
      const double aD3 = aD * aD * aD, aD5 = aD3 * aD * aD;
      theAcceleration->SetCoord(theSign * aRadius * aRise * aRise
                                  * (aDDV / aD3 - 3. * aV * aDV * aDV / aD5),
                                -theSign * aRadius * aRise
                                  * (aV * aDDV / aD3 + aDV * aDV * (1. / aD3 - 3. * aV * aV / aD5)),
                                aDDV);
    }
  };
  CompareRegularContactDegrees(aFace,
                               BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise),
                               anExpected,
                               "Cylinder");
  int    aPreviousKnots = 0;
  double aPreviousError = std::numeric_limits<double>::infinity();
  for (double aTolerance : {1.0e-4, 1.0e-6})
  {
    const auto aCurves =
      BRepSolidSweep::FitRevolvedGenerators(aFace,
                                            BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise),
                                            aTolerance,
                                            513);
    ASSERT_EQ(aCurves.size(), 2u);
    EXPECT_LT(aCurves.front()->StartPoint().X() * aCurves.back()->StartPoint().X(), 0.0);
    int    aTotalKnots = 0;
    double aMaxError   = 0.0;
    for (const auto& aCurve : aCurves)
    {
      const double aSign = std::copysign(1.0, aCurve->StartPoint().X());
      gp_Pnt       aPoint, aExpected;
      gp_Vec       aTangent, anExpectedTangent;
      for (double aT : {0.0, 1.0})
      {
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        EXPECT_LE(aPoint.Distance(aExpected), 1.0e-10);
        EXPECT_LE(aTangent.Magnitude(), 1.0e-9);
      }
      double        aWorst = 0.0, aSumSquared = 0.0, aWorstT = 0.0, aTangentError = 0.0;
      constexpr int aSamples = 1021;
      for (int anIndex = 0; anIndex < aSamples; ++anIndex)
      {
        const double aT = (anIndex + 0.371) / aSamples;
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        const double anError = aPoint.Distance(aExpected);
        ASSERT_TRUE(std::isfinite(anError));
        aSumSquared += anError * anError;
        if (anError > aWorst)
        {
          aWorst  = anError;
          aWorstT = aT;
        }
        if (aT > 0.005 && aT < 0.995)
        {
          aTangentError = std::max(aTangentError, aTangent.Angle(anExpectedTangent));
        }
      }
      for (int anIndex = 2; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aT = aCurve->Knot(anIndex);
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        EXPECT_LE(aPoint.Distance(aExpected), 1.0e-10);
        EXPECT_LE((aTangent - anExpectedTangent).Magnitude(), 1.0e-8);
      }
      double aMinEarly = 1.0, aMaxLate = 0.0;
      for (int anIndex = 1; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aLo = aCurve->Knot(anIndex), aHi = aCurve->Knot(anIndex + 1);
        if (aHi < 0.25)
        {
          aMinEarly = std::min(aMinEarly, aHi - aLo);
        }
        if (aLo > 0.75)
        {
          aMaxLate = std::max(aMaxLate, aHi - aLo);
        }
      }
      const auto aRibbon =
        BRepSolidSweep::FitScrewContactRibbon(aCurve, gp::OX(), aRise, 0.35, aTolerance);
      ASSERT_FALSE(aRibbon.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aRibbon, 1.0e-7).Face()).IsValid());
      double aNormalError = 0.0;
      for (double aT : {0.001, 0.01, 0.2, 0.5, 0.9, 0.999})
      {
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        const gp_Vec aMotion =
          BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise).At(aExpected);
        const gp_Vec aNormal = anExpectedTangent.Crossed(aMotion);
        for (double anAngle : {0.0, 0.175, 0.35})
        {
          gp_Pnt aRibbonPoint;
          gp_Vec aDU, aDV;
          aRibbon->D1(aT, anAngle, aRibbonPoint, aDU, aDV);
          const gp_Vec aFittedNormal = aDU.Crossed(aDV);
          ASSERT_GT(aNormal.Magnitude(), gp::Resolution());
          ASSERT_GT(aFittedNormal.Magnitude(), gp::Resolution());
          aNormalError =
            std::max(aNormalError, aFittedNormal.Angle(aNormal.Rotated(gp::OX(), anAngle)));
        }
      }
      EXPECT_LE(aNormalError, 10.0 * std::sqrt(aTolerance / aRadius));
      std::cout << "Cylinder fit tolerance=" << aTolerance << " sign=" << aSign
                << " knots=" << aCurve->NbKnots() << " poles=" << aCurve->NbPoles()
                << " max=" << aWorst << " rms=" << std::sqrt(aSumSquared / aSamples)
                << " worstT=" << aWorstT << " tangent(rad)=" << aTangentError
                << " normal(rad)=" << aNormalError << " earlyStep=" << aMinEarly
                << " lateStep=" << aMaxLate << std::endl;
      EXPECT_LE(aWorst, aTolerance);
      EXPECT_LT(aMinEarly, 0.5 * aMaxLate);
      aTotalKnots += aCurve->NbKnots();
      aMaxError = std::max(aMaxError, aWorst);
    }
    EXPECT_GT(aTotalKnots, aPreviousKnots);
    EXPECT_LT(aMaxError, aPreviousError);
    aPreviousKnots = aTotalKnots;
    aPreviousError = aMaxError;
  }
  EXPECT_THROW(
    BRepSolidSweep::FitRevolvedGenerators(aFace,
                                          BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise),
                                          1.0e-6,
                                          2),
    Standard_ConstructionError);

  EXPECT_THROW(
    BRepSolidSweep::FitRevolvedGenerators(aFace,
                                          BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise),
                                          1.e-6,
                                          2,
                                          {},
                                          5),
    Standard_ConstructionError);

  class CancelAtEvaluation : public Message_ProgressIndicator
  {
  public:
    void Cancel() { myCancelled = true; }

  protected:
    bool UserBreak() override { return myCancelled; }

    void Show(const Message_ProgressScope&, bool) override {}

  private:
    bool myCancelled = false;
  };

  for (int aDegree : {3, 5})
  {
    const occ::handle<CancelAtEvaluation> aCancellation = new CancelAtEvaluation;
    int                                   anEvaluations = 0;
    const auto                            aPointAt      = [&](double theT) {
      if (++anEvaluations == 5)
      {
        aCancellation->Cancel();
      }
      gp_Pnt aPoint;
      gp_Vec aTangent;
      anExpected(theT, 1.0, aPoint, aTangent);
      return aPoint;
    };
    EXPECT_TRUE(BRepSolidSweep::FitRegularCylinderGenerator(
                  gp_Cylinder(gp_Ax3(), aRadius),
                  BRepSolidSweep::ContactVelocity::Screw(gp::OX(), aRise),
                  aFirst,
                  aLast,
                  aPointAt,
                  1.0e-6,
                  513,
                  aCancellation->Start(),
                  aDegree)
                  .IsNull());
    EXPECT_EQ(anEvaluations, 5);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RotatingConeRefinesLocalizedContactCurvature)
{
  constexpr double  aRadius = 2.0, aSlope = -0.25, aRise = 0.08, aLast = 1.4;
  const double      aPi = std::acos(-1.0), aCos = std::sqrt(1.0 - aSlope * aSlope);
  const gp_Ax1      anAxis(gp::Origin(), gp_Dir(1.0, 0.0, 0.5));
  const gp_Cone     aCone(gp_Ax3(), std::asin(aSlope), aRadius);
  const TopoDS_Face aFace      = BRepBuilderAPI_MakeFace(aCone, 0.0, 2.0 * aPi, 0.0, aLast).Face();
  const auto        aVelocity  = BRepSolidSweep::ContactVelocity::Screw(anAxis, aRise);
  const auto        anExpected = [&](double  theT,
                                     double  theSign,
                                     gp_Pnt& thePoint,
                                     gp_Vec& theTangent,
                                     gp_Vec* theAcceleration = nullptr) {
    const double   aV       = aLast * (1.0 - std::cos(aPi * theT)) / 2.0;
    const double   aDV      = aLast * aPi * std::sin(aPi * theT) / 2.0;
    const double   anOmegaX = anAxis.Direction().X();
    const double   aD       = -aSlope * aRise * anAxis.Direction().Z();
    const gp_Vec2d aW(aCos * aRise * anOmegaX, -(aSlope * aRadius + aV) * anOmegaX);
    const gp_Vec2d aWV(0.0, -anOmegaX), aJW(-aW.Y(), aW.X()), aJWV(-aWV.Y(), aWV.X());
    const double   aL = aW.SquareMagnitude(), aLV = 2.0 * aW.Dot(aWV);
    const double   aGap = std::sqrt(aL - aD * aD), aGapV = aLV / (2.0 * aGap);
    const gp_Vec2d anE  = (-aD * aW + theSign * aGap * aJW) / aL;
    const gp_Vec2d anEV = (-aD * aWV + theSign * (aGapV * aJW + aGap * aJWV) - aLV * anE) / aL;
    const double   aRho = aRadius + aSlope * aV;
    thePoint.SetCoord(aRho * anE.X(), aRho * anE.Y(), aCos * aV);
    theTangent.SetCoord(aDV * (aSlope * anE.X() + aRho * anEV.X()),
                        aDV * (aSlope * anE.Y() + aRho * anEV.Y()),
                        aDV * aCos);
    if (theAcceleration != nullptr)
    {
      const double   aDDV   = aLast * aPi * aPi * std::cos(aPi * theT) / 2.;
      const double   aLVV   = 2. * aWV.SquareMagnitude();
      const double   aGapVV = (aLVV / 2. - aGapV * aGapV) / aGap;
      const gp_Vec2d anEVV =
        (theSign * (aGapVV * aJW + 2. * aGapV * aJWV) - aLVV * anE - 2. * aLV * anEV) / aL;
      const gp_Vec2d anXY =
        aDDV * (aSlope * anE + aRho * anEV) + aDV * aDV * (2. * aSlope * anEV + aRho * anEVV);
      theAcceleration->SetCoord(anXY.X(), anXY.Y(), aCos * aDDV);
    }
  };
  CompareRegularContactDegrees(aFace, aVelocity, anExpected, "Cone");
  int    aPreviousKnots = 0;
  double aPreviousError = std::numeric_limits<double>::infinity();
  for (double aTolerance : {1.0e-4, 1.0e-6})
  {
    const auto aCurves = BRepSolidSweep::FitRevolvedGenerators(aFace, aVelocity, aTolerance, 513);
    ASSERT_EQ(aCurves.size(), 2u);
    int    aTotalKnots = 0, aBranchSigns = 0;
    double aMaxError = 0.0;
    for (const auto& aCurve : aCurves)
    {
      gp_Pnt aPositive, aNegative;
      gp_Vec aUnused;
      anExpected(0.0, 1.0, aPositive, aUnused);
      anExpected(0.0, -1.0, aNegative, aUnused);
      const int aSign =
        aCurve->StartPoint().Distance(aPositive) < aCurve->StartPoint().Distance(aNegative) ? 1
                                                                                            : -1;
      aBranchSigns += aSign;
      gp_Pnt aPoint, aExpected;
      gp_Vec aTangent, anExpectedTangent;
      for (double aT : {0.0, 1.0})
      {
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        EXPECT_LE(aPoint.Distance(aExpected), 1.0e-10);
        EXPECT_LE(aTangent.Magnitude(), 1.0e-9);
      }
      double        aWorst = 0.0, aSumSquared = 0.0, aWorstT = 0.0, aTangentError = 0.0;
      constexpr int aSamples = 1021;
      for (int anIndex = 0; anIndex < aSamples; ++anIndex)
      {
        const double aT = (anIndex + 0.371) / aSamples;
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        const double anError = aPoint.Distance(aExpected);
        ASSERT_TRUE(std::isfinite(anError));
        aSumSquared += anError * anError;
        if (anError > aWorst)
        {
          aWorst  = anError;
          aWorstT = aT;
        }
        if (aT > 0.005 && aT < 0.995)
        {
          aTangentError = std::max(aTangentError, aTangent.Angle(anExpectedTangent));
        }
      }
      double aKnotError = 0.0, aKnotTangentError = 0.0;
      for (int anIndex = 2; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aT = aCurve->Knot(anIndex);
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        aCurve->D1(aT, aPoint, aTangent);
        const double anError          = aPoint.Distance(aExpected);
        const double aDerivativeError = (aTangent - anExpectedTangent).Magnitude();
        ASSERT_TRUE(std::isfinite(anError));
        ASSERT_TRUE(std::isfinite(aDerivativeError));
        aKnotError        = std::max(aKnotError, anError);
        aKnotTangentError = std::max(aKnotTangentError, aDerivativeError);
      }
      EXPECT_LE(aKnotError, 1.0e-10);
      EXPECT_LE(aKnotTangentError, 1.0e-8);
      double aMinCenter = 1.0, aMaxEnd = 0.0;
      for (int anIndex = 1; anIndex < aCurve->NbKnots(); ++anIndex)
      {
        const double aLo = aCurve->Knot(anIndex), aHi = aCurve->Knot(anIndex + 1);
        if (aLo > 0.30 && aHi < 0.55)
        {
          aMinCenter = std::min(aMinCenter, aHi - aLo);
        }
        if (aLo > 0.8)
        {
          aMaxEnd = std::max(aMaxEnd, aHi - aLo);
        }
      }
      const auto aRibbon =
        BRepSolidSweep::FitScrewContactRibbon(aCurve, anAxis, aRise, 0.35, aTolerance);
      ASSERT_FALSE(aRibbon.IsNull());
      EXPECT_TRUE(BRepCheck_Analyzer(BRepBuilderAPI_MakeFace(aRibbon, 1.0e-7).Face()).IsValid());
      double aNormalError = 0.0;
      for (double aT : {0.001, 0.01, 0.2, 0.4, 0.75, 0.999})
      {
        anExpected(aT, aSign, aExpected, anExpectedTangent);
        const gp_Vec aNormal = anExpectedTangent.Crossed(aVelocity.At(aExpected));
        for (double anAngle : {0.0, 0.175, 0.35})
        {
          gp_Pnt aRibbonPoint;
          gp_Vec aDU, aDV;
          aRibbon->D1(aT, anAngle, aRibbonPoint, aDU, aDV);
          const gp_Vec aFittedNormal = aDU.Crossed(aDV);
          ASSERT_GT(aNormal.Magnitude(), gp::Resolution());
          ASSERT_GT(aFittedNormal.Magnitude(), gp::Resolution());
          aNormalError =
            std::max(aNormalError, aFittedNormal.Angle(aNormal.Rotated(anAxis, anAngle)));
        }
      }
      EXPECT_LE(aNormalError, 10.0 * std::sqrt(aTolerance / aRadius));
      std::cout << "Cone fit tolerance=" << aTolerance << " sign=" << aSign
                << " knots=" << aCurve->NbKnots() << " poles=" << aCurve->NbPoles()
                << " max=" << aWorst << " rms=" << std::sqrt(aSumSquared / aSamples)
                << " worstT=" << aWorstT << " tangent(rad)=" << aTangentError
                << " normal(rad)=" << aNormalError << " centerStep=" << aMinCenter
                << " endStep=" << aMaxEnd << std::endl;
      EXPECT_LE(aWorst, aTolerance);
      EXPECT_LT(aMinCenter, 0.5 * aMaxEnd);
      aTotalKnots += aCurve->NbKnots();
      aMaxError = std::max(aMaxError, aWorst);
    }
    EXPECT_EQ(aBranchSigns, 0);
    EXPECT_GT(aTotalKnots, aPreviousKnots);
    EXPECT_LT(aMaxError, aPreviousError);
    aPreviousKnots = aTotalKnots;
    aPreviousError = aMaxError;
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, ConeContactRejectsIneligibleDerivativeBounds)
{
  const gp_Cone aCone(gp_Ax3(), std::asin(-0.25), 2.0);
  int           aPointEvaluations = 0;
  const auto    aPointAt          = [&](double) {
    ++aPointEvaluations;
    return gp_Pnt();
  };
  const auto aRegularVelocity =
    BRepSolidSweep::ContactVelocity::Screw(gp_Ax1(gp::Origin(), gp_Dir(1.0, 0.0, 0.5)), 0.08);
  // The requested interval crosses the cone apex.
  EXPECT_TRUE(BRepSolidSweep::FitRegularConeGenerator(aCone,
                                                      aRegularVelocity,
                                                      0.0,
                                                      8.1,
                                                      aPointAt,
                                                      1.0e-6,
                                                      513,
                                                      {})
                .IsNull());
  // With this angular direction the affine contact coefficients reach a
  // merged-root station within the requested meridian interval.
  const auto aFoldVelocity =
    BRepSolidSweep::ContactVelocity::Screw(gp_Ax1(gp::Origin(), gp_Dir(1.0, 0.0, 4.0)), 0.08);
  EXPECT_TRUE(BRepSolidSweep::FitRegularConeGenerator(aCone,
                                                      aFoldVelocity,
                                                      0.0,
                                                      1.4,
                                                      aPointAt,
                                                      1.0e-6,
                                                      513,
                                                      {})
                .IsNull());
  EXPECT_EQ(aPointEvaluations, 0);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RigidPlacementScrewReproducesIntermediatePoses)
{
  const gp_Ax1     anAxis(gp_Pnt(2.0, -4.0, 1.0), gp_Dir(0.4, 0.6, -1.2));
  constexpr double anAngle = 2.83, anAdvance = -0.5;
  gp_Trsf          anInitial;
  anInitial.SetTranslation(gp_Vec(1.3, 2.7, -9.0));
  const auto anAt = [&](double theFraction) {
    gp_Trsf aRotation, aTranslation;
    aRotation.SetRotation(anAxis, anAngle * theFraction);
    aTranslation.SetTranslation((anAdvance * theFraction) * gp_Vec(anAxis.Direction()));
    return aTranslation * aRotation;
  };
  const auto aSpan = BRepSolidSweep::ScrewBetweenPlacements(anInitial, anAt(1.0) * anInitial);
  EXPECT_NEAR(aSpan.Angle, anAngle, 1e-13);
  EXPECT_NEAR(aSpan.Advance, anAdvance, 1e-13);
  for (const double aFraction : {0.0, 0.1, 0.5, 1.0})
  {
    for (const auto& aP : {gp_Pnt(), gp_Pnt(1, 2, 3), gp_Pnt(-4, -2, 1)})
    {
      EXPECT_LT(
        aP.Transformed(aSpan.Transformation(aFraction)).Distance(aP.Transformed(anAt(aFraction))),
        1e-12);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RigidPlacementScrewRetainsPureTranslation)
{
  gp_Trsf aStart, anEnd;
  aStart.SetTranslation(gp_Vec(-2, 3, 7));
  anEnd.SetTranslation(gp_Vec(1, -2, 5));
  const auto aSpan = BRepSolidSweep::ScrewBetweenPlacements(aStart, anEnd);
  EXPECT_DOUBLE_EQ(aSpan.Angle, 0.0);
  EXPECT_LT(gp_Pnt().Transformed(aSpan.Transformation(0.5)).Distance(gp_Pnt(1.5, -2.5, -1.0)),
            1e-13);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvingDriftVelocityMatchesPoseDerivative)
{
  const gp_Ax1 anAxis(gp_Pnt(1.1, -1.7, 0.3), gp_Dir(1.0, 0.5, -3.0));
  const gp_Pnt aP(-2.0, -0.4, 0.7);
  for (const double aSlope : {-0.3, 0.0, 0.2})
  {
    const BRepSolidSweep::RevolvingMotion aMotion(anAxis, gp_Vec(1.0, 0.1, -0.05), 2.31, aSlope);
    for (const double aStation : {0.0, 0.4, 1.2})
    {
      constexpr double aDelta     = 1.0e-5;
      const auto       aBefore    = aP.Transformed(aMotion.Placement(aStation - aDelta));
      const auto       anAfter    = aP.Transformed(aMotion.Placement(aStation + aDelta));
      const auto       aCurrent   = aP.Transformed(aMotion.Placement(aStation));
      const gp_Vec     aNumerical = gp_Vec(aBefore, anAfter) / (2.0 * aDelta);
      EXPECT_LT((aNumerical - aMotion.Velocity(aStation).At(aCurrent)).Magnitude(), 6e-9);
      EXPECT_NEAR(aMotion.AngularRate(aStation), 2.31 / (1.0 + aSlope * aStation), 1e-14);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvingDriftWithAxialTranslationReducesToScrew)
{
  const gp_Pnt                          anInitial(0.0, 2.0, -1.0);
  const BRepSolidSweep::RevolvingMotion aMotion(gp::OX(), gp_Vec(1, 0, 0), -2.0, 0.0);
  const auto                            aPlaced = anInitial.Transformed(aMotion.Placement(0.75));
  const auto anExpected = anInitial.Rotated(gp::OX(), -1.5).Translated(gp_Vec(0.75, 0, 0));
  EXPECT_LT(aPlaced.Distance(anExpected), 1e-13);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RevolvingDriftInstantaneousScrewPullsBackVelocity)
{
  const gp_Ax1 anAxis(gp_Pnt(1, 2, 3), gp_Dir(0.5, -1.0, 0.0));
  const gp_Pnt aReference(2.0, 1.3, -0.7);
  for (const double aRate : {-2.2, 1.7})
  {
    const BRepSolidSweep::RevolvingMotion aMotion(anAxis, gp_Vec(1, 0.23, 0.1), aRate, 0.1);
    for (const double aStation : {0.0, 0.5, 1.1})
    {
      const auto aScrew = aMotion.ScrewAt(aStation);
      ASSERT_TRUE(aScrew.has_value());
      const gp_Vec aDirection(aScrew->Axis.Direction());
      const gp_Vec aSpeed = std::abs(aMotion.AngularRate(aStation))
                            * (aDirection.Crossed(gp_Vec(aScrew->Axis.Location(), aReference))
                               + aScrew->Rise * aDirection);
      EXPECT_LT((aSpeed - aMotion.ReferenceVelocity(aStation).At(aReference)).Magnitude(), 1e-13);
      const auto aPlacement = aMotion.Placement(aStation);
      EXPECT_LT((aSpeed.Transformed(aPlacement)
                 - aMotion.Velocity(aStation).At(aReference.Transformed(aPlacement)))
                  .Magnitude(),
                1e-13);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, TranslationFindsNarrowTorusContactAtTrim)
{
  constexpr double  aMajor = 2.5, aMinor = 0.015;
  const double      aV0 = 1.5 * std::acos(-1.0);
  const TopoDS_Face aFace =
    BRepBuilderAPI_MakeFace(gp_Torus(gp_Ax3(), aMajor, aMinor), -0.18, 0.18, aV0, aV0 + 1.0).Face();
  const BRepSolidSweep::ContactVelocity aVelocity{gp::Origin(), gp_Vec(), gp_Vec(1.0, 0.0, 0.017)};
  const auto aCurves = BRepSolidSweep::FitRevolvedGenerators(aFace, aVelocity, 1e-6);
  ASSERT_EQ(aCurves.size(), 2u);
  EXPECT_LE(aCurves.front()->StartPoint().Distance(aCurves.back()->StartPoint()), 1e-6);
  EXPECT_GT(aCurves.front()->EndPoint().Distance(aCurves.back()->EndPoint()), 0.8);
  for (const auto& aCurve : aCurves)
  {
    for (int aSampleIndex = 0; aSampleIndex <= 32; ++aSampleIndex)
    {
      const auto   aPoint = aCurve->Value(aSampleIndex / 32.0);
      const double aU     = std::atan2(aPoint.Y(), aPoint.X());
      const double aV     = std::atan2(aPoint.Z(), std::hypot(aPoint.X(), aPoint.Y()) - aMajor);
      EXPECT_NEAR(std::cos(aU) * std::cos(aV) + 0.017 * std::sin(aV), 0.0, 1e-4);
    }
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RejectsNonRigidScrewPlacements)
{
  const gp_Trsf anIdentity;
  gp_Trsf       aPlacement;
  aPlacement.SetScale(gp_Pnt(), 1.001);
  EXPECT_THROW(BRepSolidSweep::ScrewBetweenPlacements(anIdentity, aPlacement),
               Standard_ConstructionError);
  aPlacement.SetMirror(gp_Pnt());
  EXPECT_THROW(BRepSolidSweep::ScrewBetweenPlacements(aPlacement, anIdentity),
               Standard_ConstructionError);
  aPlacement.SetRotation(gp::OX(), std::numeric_limits<double>::quiet_NaN());
  EXPECT_THROW(BRepSolidSweep::ScrewBetweenPlacements(anIdentity, aPlacement),
               Standard_ConstructionError);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RejectsInvalidRevolvingMotion)
{
  const double aNaN       = std::numeric_limits<double>::quiet_NaN();
  const double anInfinity = std::numeric_limits<double>::infinity();
  EXPECT_THROW(
    BRepSolidSweep::RevolvingMotion(gp_Ax1(gp_Pnt(aNaN, 0.0, 0.0), gp::DZ()), gp_Vec(), 1.0, 0.0),
    Standard_ConstructionError);
  EXPECT_THROW(BRepSolidSweep::RevolvingMotion(gp::OZ(), gp_Vec(0.0, anInfinity, 0.0), 1.0, 0.0),
               Standard_ConstructionError);
  const BRepSolidSweep::RevolvingMotion aMotion(gp::OZ(), gp_Vec(1.0, 0.0, 0.0), 2.0, -0.5);
  EXPECT_THROW(aMotion.Placement(2.0), Standard_ConstructionError);
  EXPECT_THROW(aMotion.Placement(aNaN), Standard_ConstructionError);
  const BRepSolidSweep::RevolvingMotion aFastMotion(gp::OZ(),
                                                    gp_Vec(),
                                                    std::numeric_limits<double>::max(),
                                                    0.0);
  EXPECT_THROW(aFastMotion.Placement(2.0), Standard_ConstructionError);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, InverseTrajectoryRefinesPeriodicAlias)
{
  const double aTurn    = 2.0 * std::acos(-1.0);
  const auto   aPointAt = [=](double theTime) {
    return gp_Pnt(1.0, 0.0, 0.0).Rotated(gp::OZ(), 8.0 * aTurn * theTime);
  };
  // Every sample of the initial eight-interval interpolant is identical.
  for (int aStationIndex = 0; aStationIndex <= 8; ++aStationIndex)
  {
    EXPECT_LT(aPointAt(aStationIndex / 8.0).Distance(aPointAt(0.0)), 1.0e-12);
  }
  constexpr double aTolerance = 1.0e-2;
  const auto       aCurve     = BRepSolidSweep::FitInverseTrajectory(aPointAt, aTolerance);
  ASSERT_FALSE(aCurve.IsNull());
  for (int aSampleIndex = 0; aSampleIndex <= 512; ++aSampleIndex)
  {
    const double aTime = aSampleIndex / 512.0;
    EXPECT_LE(aCurve->Value(aTime).Distance(aPointAt(aTime)), aTolerance);
  }
}

TEST(BRepSolidSweep_OrbitIntervalsTest, InverseTrajectoryRejectsUnresolvedPeriodicAlias)
{
  const double aTurn    = 2.0 * std::acos(-1.0);
  const auto   aPointAt = [=](double theTime) {
    return gp_Pnt(1.0, 0.0, 0.0).Rotated(gp::OZ(), 512.0 * aTurn * theTime);
  };
  EXPECT_THROW(BRepSolidSweep::FitInverseTrajectory(aPointAt, 1.0e-5), Standard_ConstructionError);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, InverseTrajectoryFindsVisitBetweenPoses)
{
  const auto aBox     = BRepPrimAPI_MakeBox(gp_Pnt(0.5008, 0.0, 0.0), 0.0002, 1.0, 1.0).Solid();
  const auto aPointAt = [](double theTime) { return gp_Pnt(theTime, 0.5, 0.5); };
  BRepClass3d_SolidClassifier aClassifier(aBox);
  for (int aStationIndex = 0; aStationIndex <= 256; ++aStationIndex)
  {
    aClassifier.Perform(aPointAt(aStationIndex / 256.0), Precision::Confusion());
    ASSERT_EQ(aClassifier.State(), TopAbs_OUT);
  }

  const auto aCurve = BRepSolidSweep::FitInverseTrajectory(aPointAt, 1.0e-6);
  ASSERT_FALSE(aCurve.IsNull());
  const occ::handle<GeomAdaptor_Curve> anAdaptor = new GeomAdaptor_Curve(aCurve);
  IntCurvesFace_ShapeIntersector       anIntersector;
  anIntersector.Load(aBox, Precision::Confusion());
  anIntersector.Perform(anAdaptor, 0.0, 1.0);
  ASSERT_TRUE(anIntersector.IsDone());
  ASSERT_EQ(anIntersector.NbPnt(), 2);
  const double aMiddle = 0.5 * (anIntersector.WParameter(1) + anIntersector.WParameter(2));
  EXPECT_NEAR(aMiddle, 0.5009, 1.0e-7);
  aClassifier.Perform(aPointAt(aMiddle), Precision::Confusion());
  EXPECT_EQ(aClassifier.State(), TopAbs_IN);
}

TEST(BRepSolidSweep_OrbitIntervalsTest, RibbonFitRejectsSeparatedJunctions)
{
  const auto aGenerators = [](double theTime) {
    const gp_Vec aShift(0.0, 0.0, theTime);
    const gp_Pnt aFirst  = gp_Pnt(0.0, 0.0, 0.0).Translated(aShift);
    const gp_Pnt aSecond = gp_Pnt(1.0, 0.0, 0.0).Translated(aShift);
    const gp_Pnt aThird  = gp_Pnt(0.0, 1.0, 0.0).Translated(aShift);
    const auto   aBranch = theTime < 0.75 ? GC_MakeSegment(aSecond, aThird).Value()
                                          : GC_MakeSegment(aThird, aSecond).Value();
    return std::vector<BRepSolidSweep::MovingGenerator>{
      {GC_MakeSegment(aFirst, aSecond).Value(), 0, 1},
      {aBranch, 1, 2},
      {GC_MakeSegment(aThird, aFirst).Value(), 2, 0}};
  };
  EXPECT_THROW(BRepSolidSweep::FitMovingRibbons(aGenerators, 1.0e-5), Standard_ConstructionError);
}
