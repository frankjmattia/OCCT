// Created by: Frank J. Mattia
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

#include "../BRepSolidSweep/BRepSolidSweep_ScrewEnvelope.pxx"
#include <BRepSolidSweep_Sweep.hxx>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_Failure.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Torus.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <future>
#include <gtest/gtest.h>
#include <limits>
#include <string>
#include <vector>

namespace
{
const double THE_TOLERANCE = 1.0e-4;

TopoDS_Solid makeRoundedCylinder(const gp_Ax2& theFrame,
                                 double        theCrestRadius,
                                 double        theWidth,
                                 double        theCorner)
{
  const double aRadius = theCrestRadius - theCorner;
  const gp_Vec anAxis(theFrame.Direction());
  const auto aLocation = [&](double theZ) { return theFrame.Location().Translated(theZ * anAxis); };
  const auto anAxes    = [&](double theZ) {
    return gp_Ax3(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
  };

  BRepBuilderAPI_Sewing aSewing(1.0e-6);
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theCorner), aRadius, theCorner),
                                      0.0,
                                      2.0 * THE_PI,
                                      -0.5 * THE_PI,
                                      0.0)
                .Face());
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theWidth - theCorner), aRadius, theCorner),
                                      0.0,
                                      2.0 * THE_PI,
                                      0.0,
                                      0.5 * THE_PI)
                .Face());
  const double      aLength = theWidth - 2.0 * theCorner;
  const gp_Cylinder aCylinder(anAxes(theCorner), theCrestRadius);
  aSewing.Add(BRepBuilderAPI_MakeFace(aCylinder, 0.0, 2.0 * THE_PI, 0.0, aLength).Face());

  const auto anAddCap = [&](double theZ, double theRadius) {
    const gp_Ax2            aFrame(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
    BRepBuilderAPI_MakeEdge anEdge(gp_Circ(aFrame, theRadius));
    BRepBuilderAPI_MakeWire aWire(anEdge.Edge());
    aSewing.Add(BRepBuilderAPI_MakeFace(aWire.Wire()).Face());
  };
  anAddCap(0.0, aRadius);
  anAddCap(theWidth, aRadius);

  aSewing.Perform();
  const TopoDS_Shape& aShell = aSewing.SewedShape();
  if (aShell.IsNull() || aShell.ShapeType() != TopAbs_SHELL || aSewing.NbFreeEdges() != 0)
  {
    return {};
  }
  TopoDS_Solid aResult = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aShell)).Solid();
  if (!BRepLib::OrientClosedSolid(aResult) || !BRepCheck_Analyzer(aResult).IsValid())
  {
    return {};
  }
  return aResult;
}

TopoDS_Solid makeRoundedCylinder()
{
  return makeRoundedCylinder(gp_Ax2(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX()), 0.5, 0.4, 0.05);
}

BRepSolidSweep_Sweep::ScrewMotion roundedCylinderMotion()
{
  return {gp::OX(), THE_PI / 6.0, 4.0, THE_TOLERANCE};
}

void checkHermiteMotion()
{
  using BRepSolidSweep::HermiteScrewIntervals;
  const int aLimit = std::numeric_limits<int>::max();
  EXPECT_EQ(HermiteScrewIntervals(0.0, 3.0, 1.0e-6), 1);
  EXPECT_EQ(HermiteScrewIntervals(2.0, 0.0, 1.0e-6), 1);
  EXPECT_EQ(HermiteScrewIntervals(1.0, -1.0, 1.0e-6), aLimit);
  EXPECT_EQ(HermiteScrewIntervals(1.0, 1.0, 0.0), aLimit);
  EXPECT_EQ(HermiteScrewIntervals(std::numeric_limits<double>::infinity(), 1.0, 1.0e-6), aLimit);
  EXPECT_EQ(HermiteScrewIntervals(1.0, std::numeric_limits<double>::quiet_NaN(), 1.0e-6), aLimit);
  EXPECT_EQ(HermiteScrewIntervals(std::numeric_limits<double>::max(),
                                  std::numeric_limits<double>::max(),
                                  std::numeric_limits<double>::min()),
            aLimit);
  EXPECT_EQ(HermiteScrewIntervals(1.0,
                                  std::numeric_limits<double>::max(),
                                  std::numeric_limits<double>::max()),
            1);

  // Allow one conservative interval at an integer boundary of the log/exp estimate.
  for (const auto& aCase : {std::array<double, 4>{1.0, 384.0, 1.0, 1.0},
                            std::array<double, 4>{2.0, 384.0, 1.0, 2.0},
                            std::array<double, 4>{3.0, 384.0, 1.0, 3.0},
                            std::array<double, 4>{1.0, 6144.0, 1.0, 2.0},
                            std::array<double, 4>{1.0, 384.0, 0.0625, 2.0}})
  {
    const int aCount = HermiteScrewIntervals(aCase[0], aCase[1], aCase[2]);
    EXPECT_GE(aCount, aCase[3]);
    EXPECT_LE(aCount, aCase[3] + 1.0);
    EXPECT_LE(aCase[1] * std::pow(aCase[0] / aCount, 4) / 384.0, aCase[2] * (1.0 + 1.0e-12));
  }

  // Exercise actual trajectories about a displaced, inclined axis at positions
  // independent of the fitting and surface-validation sampling grids.
  const gp_Ax1     aMotionAxis(gp_Pnt(2.0, -3.0, 4.0), gp_Dir(1.0, 2.0, -1.0));
  const gp_Ax2     aFrame(aMotionAxis.Location(), aMotionAxis.Direction());
  const gp_Vec     anOmega(aMotionAxis.Direction());
  constexpr double aTolerance = 1.0e-6;
  for (const double aRadius : {0.0, 0.003, 3.7, 120.0})
  {
    for (const double anAngle : {-2.1, 2.1})
    {
      for (const double aRise : {-7.0, 0.0, 7.0})
      {
        const gp_Pnt aStart =
          aFrame.Location().Translated(aRadius * gp_Vec(aFrame.XDirection()) + 0.7 * anOmega);
        const auto aPosition = [&](double theStation) {
          return aStart.Rotated(aMotionAxis, theStation).Translated((aRise * theStation) * anOmega);
        };
        const auto aVelocity = [&](const gp_Pnt& thePoint) {
          return anOmega.Crossed(gp_Vec(aMotionAxis.Location(), thePoint)) + aRise * anOmega;
        };
        const int    aCount = HermiteScrewIntervals(anAngle, aRadius, aTolerance);
        const double aStep  = anAngle / aCount;
        EXPECT_LE(aRadius * std::pow(aStep, 4) / 384.0, aTolerance * (1.0 + 1.0e-12));
        for (int anIntervalIndex = 0; anIntervalIndex < aCount; ++anIntervalIndex)
        {
          const gp_Pnt aFirstPoint    = aPosition(anIntervalIndex * aStep),
                       aLastPoint     = aPosition((anIntervalIndex + 1) * aStep);
          const gp_Vec aFirstVelocity = aVelocity(aFirstPoint),
                       aLastVelocity  = aVelocity(aLastPoint);
          for (const double aS : {0.071, 0.213, 0.397, 0.5, 0.683, 0.919})
          {
            const double aS2 = aS * aS, aS3 = aS2 * aS;
            const gp_Pnt aFit =
              aFirstPoint.Translated((3.0 * aS2 - 2.0 * aS3) * gp_Vec(aFirstPoint, aLastPoint)
                                     + (aStep * (aS3 - 2.0 * aS2 + aS)) * aFirstVelocity
                                     + (aStep * (aS3 - aS2)) * aLastVelocity);
            const double anError = aFit.Distance(aPosition((anIntervalIndex + aS) * aStep));
            EXPECT_LE(anError, aTolerance * (1.0 + 1.0e-6));
          }
        }
      }
    }
  }
}

TopoDS_Solid buildRoundedEnvelope(const TopoDS_Solid&                      theBody,
                                  const BRepSolidSweep_Sweep::ScrewMotion& theMotion,
                                  ScrewFitContext&                         theContext)
{
  const auto aBody = readBody(theBody, theMotion);
  if (!aBody)
  {
    throw Standard_ConstructionError("Expected an axisymmetric test solid");
  }
  ScrewEnvelope anEnvelope(*aBody, theMotion, &theContext);
  if (!anEnvelope.HasTangentMeridian())
  {
    throw Standard_ConstructionError("Expected tangent joins in the test meridian");
  }
  return anEnvelope.build(theMotion.SurfaceTolerance);
}

bool checkCylinderContact(const TopoDS_Solid&                      theSwept,
                          const BRepSolidSweep_Sweep::ScrewMotion& theMotion)
{
  const double aRise     = theMotion.AdvancePerTurn / (2.0 * THE_PI);
  double       aWorst    = 0.0;
  int          aBranches = 0;
  for (TopExp_Explorer anExplorer(theSwept, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    const auto aSurface = occ::handle<Geom_BSplineSurface>::DownCast(
      BRep_Tool::Surface(TopoDS::Face(anExplorer.Current())));
    if (aSurface.IsNull() || aSurface->UDegree() != 3 || aSurface->VDegree() != 3)
    {
      continue;
    }
    const gp_Pnt aMiddle = aSurface->Value(0.5, 0.0);
    if (std::abs(aMiddle.Z() - 0.2) > THE_TOLERANCE
        || std::abs(std::hypot(aMiddle.X(), aMiddle.Y() - 1.0) - 0.5) > THE_TOLERANCE)
    {
      continue;
    }
    const double aSign = aMiddle.Y() > 1.0 ? 1.0 : -1.0;
    aBranches |= aSign > 0.0 ? 1 : 2;
    // The cylinder's normal is radial. Its contact equation gives this
    // independent closed form for each branch before applying the motion.
    for (const double aU : {0.037, 0.173, 0.319, 0.587, 0.761, 0.947})
    {
      for (const double aFraction : {0.113, 0.337, 0.619, 0.887})
      {
        const double aZ           = 0.05 + 0.3 * (0.5 * (1.0 - std::cos(THE_PI * aU)));
        const double aDenominator = std::hypot(aZ, aRise);
        const gp_Pnt aSource(aSign * 0.5 * aZ / aDenominator,
                             1.0 + aSign * 0.5 * aRise / aDenominator,
                             aZ);
        const double aT         = theMotion.Angle * aFraction;
        const gp_Pnt anExpected = aSource.Rotated(theMotion.Axis, aT)
                                    .Translated((aRise * aT) * gp_Vec(theMotion.Axis.Direction()));
        const double anError = aSurface->Value(aU, aT).Distance(anExpected);
        if (!std::isfinite(anError))
        {
          return false;
        }
        aWorst = std::max(aWorst, anError);
      }
    }
  }
  return aBranches == 3 && aWorst <= theMotion.SurfaceTolerance;
}

bool checkTorusContact(const TopoDS_Solid&                      theSwept,
                       const BRepSolidSweep_Sweep::ScrewMotion& theMotion)
{
  const double          aRise = theMotion.AdvancePerTurn / (2.0 * THE_PI);
  std::array<double, 2> anEvents{}, aWorst{};
  std::array<int, 2>    aBranches{};
  const auto            aCoefficients = [&](int theKind, double theV) {
    const double aRadialNormal = std::cos(theV), anAxialNormal = std::sin(theV);
    const double aRadius = 0.45 + 0.05 * aRadialNormal,
                 aHeight = (theKind == 0 ? 0.05 : 0.35) + 0.05 * anAxialNormal;
    return std::array<double, 5>{aRadialNormal * aRise,
                                 anAxialNormal * aRadius - aRadialNormal * aHeight,
                                 anAxialNormal,
                                 aRadius,
                                 aHeight};
  };
  for (int aKind = 0; aKind < 2; ++aKind)
  {
    double aLo = aKind == 0 ? -0.5 * THE_PI : 0.0, aHi = aKind == 0 ? 0.0 : 0.5 * THE_PI;
    // Independently locate the contact birth/exit from the world-XY equation
    // A*cos(phi) + B*sin(phi) + C = 0 on each known quarter torus.
    for (int anIteration = 0; anIteration < 60; ++anIteration)
    {
      const double aMid     = 0.5 * (aLo + aHi);
      const auto   aC       = aCoefficients(aKind, aMid);
      const bool   aPresent = aC[0] * aC[0] + aC[1] * aC[1] >= aC[2] * aC[2];
      if (aPresent == (aKind == 1))
      {
        aLo = aMid;
      }
      else
      {
        aHi = aMid;
      }
    }
    anEvents[aKind] = aKind == 0 ? aHi : aLo;
  }
  const auto aSource = [&](int theKind, double theU, double theBranch) {
    const double anEased = 0.5 * (1.0 - std::cos(THE_PI * theU));
    const double aV =
      theKind == 0 ? anEvents[theKind] * (1.0 - anEased) : anEvents[theKind] * anEased;
    const auto   aC = aCoefficients(theKind, aV);
    const double aPhi =
      std::atan2(aC[1], aC[0])
      + theBranch * std::acos(std::clamp(-aC[2] / std::hypot(aC[0], aC[1]), -1.0, 1.0));
    return gp_Pnt(aC[3] * std::cos(aPhi), 1.0 + aC[3] * std::sin(aPhi), aC[4]);
  };
  for (TopExp_Explorer anExplorer(theSwept, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    const auto aSurface = occ::handle<Geom_BSplineSurface>::DownCast(
      BRep_Tool::Surface(TopoDS::Face(anExplorer.Current())));
    if (aSurface.IsNull() || aSurface->UDegree() != 3 || aSurface->VDegree() != 3)
    {
      continue;
    }
    const gp_Pnt aMiddle = aSurface->Value(0.5, 0.0);
    if (!(aMiddle.Z() < 0.1 || aMiddle.Z() > 0.3))
    {
      continue;
    }
    const int    aKind = aMiddle.Z() < 0.1 ? 0 : 1;
    const double aBranch =
      aMiddle.Distance(aSource(aKind, 0.5, 1.0)) < aMiddle.Distance(aSource(aKind, 0.5, -1.0))
        ? 1.0
        : -1.0;
    aBranches[aKind] |= aBranch > 0.0 ? 1 : 2;
    for (const double aU : {0.0, 0.037, 0.173, 0.319, 0.587, 0.761, 0.947, 1.0})
    {
      for (const double aFraction : {0.113, 0.337, 0.619, 0.887})
      {
        const double aT         = theMotion.Angle * aFraction;
        const gp_Pnt anExpected = aSource(aKind, aU, aBranch)
                                    .Rotated(theMotion.Axis, aT)
                                    .Translated((aRise * aT) * gp_Vec(theMotion.Axis.Direction()));
        const double anError = aSurface->Value(aU, aT).Distance(anExpected);
        if (!std::isfinite(anError))
        {
          return false;
        }
        aWorst[aKind] = std::max(aWorst[aKind], anError);
      }
    }
  }
  return aBranches[0] == 3 && aBranches[1] == 3
         && std::max(aWorst[0], aWorst[1]) <= theMotion.SurfaceTolerance;
}
} // namespace

TEST(BRepSolidSweep_ChordFit, ChordAndCubicMotionBounds)
{
  constexpr double aRadius = 53.5;
  EXPECT_EQ(BRepSolidSweep::ChordIntervals(2.0 * THE_PI * aRadius, aRadius, 0.005), 230);
  EXPECT_EQ(
    BRepSolidSweep::ChordIntervals(12.0, std::numeric_limits<double>::infinity(), THE_TOLERANCE),
    1);
  EXPECT_EQ(BRepSolidSweep::ChordIntervals(1.0e176, 1.0e250, 1.0e100), 4);
  EXPECT_EQ(BRepSolidSweep::ChordIntervals(9.4e-175, 1.0e-175, 1.0e-175), 5);
  checkHermiteMotion();
}

TEST(BRepSolidSweep_ChordFit, CurvatureGuessSettlesRoundedCylinder)
{
  const TopoDS_Solid aBody = makeRoundedCylinder();
  ASSERT_FALSE(aBody.IsNull());
  const auto         aMotion = roundedCylinderMotion();
  ScrewFitContext    aContext;
  const TopoDS_Solid aSolid = buildRoundedEnvelope(aBody, aMotion, aContext);
  ASSERT_FALSE(aSolid.IsNull());
  EXPECT_TRUE(BRepCheck_Analyzer(aSolid).IsValid());
  EXPECT_TRUE(checkCylinderContact(aSolid, aMotion));
  EXPECT_TRUE(checkTorusContact(aSolid, aMotion));
  int aCylinders = 0;
  int aTori      = 0;
  for (const ScrewPatchFit& aFit : aContext.Fits)
  {
    EXPECT_LE(aFit.CoarseDeviation, THE_TOLERANCE);
    EXPECT_LE(aFit.DenseDeviation, THE_TOLERANCE);
    EXPECT_LT(aFit.AcceptedMeridian, aFit.UniformMeridian);
    EXPECT_LE(aFit.AcceptedScrew, aFit.UniformScrew);
    if (aFit.SurfaceType == GeomAbs_Cylinder)
    {
      ++aCylinders;
      EXPECT_EQ(aFit.SurfaceMeridian, 1);
      EXPECT_GT(aFit.ContactMeridian, 2);
      EXPECT_LE(aFit.AcceptedMeridian, 2 * aFit.ContactMeridian);
    }
    if (aFit.SurfaceType == GeomAbs_Torus)
    {
      ++aTori;
      EXPECT_GT(aFit.SurfaceMeridian, 1);
      EXPECT_EQ(aFit.ProposedMeridian, aFit.SurfaceMeridian);
      EXPECT_LE(aFit.AcceptedMeridian, 2 * aFit.SurfaceMeridian);
    }
  }
  EXPECT_EQ(aCylinders, 2);
  EXPECT_EQ(aTori, 4);
}

TEST(BRepSolidSweep_ChordFit, ConcurrentSweepContexts)
{
  std::promise<void> aStart;
  const auto         aReady = aStart.get_future().share();
  const auto         aRun   = [&](ScrewStationSchedule theSchedule) {
    aReady.wait();
    const TopoDS_Solid aBody = makeRoundedCylinder();
    if (aBody.IsNull())
    {
      throw Standard_ConstructionError("Expected a rounded cylinder");
    }
    ScrewFitContext    aContext{theSchedule, {}};
    const TopoDS_Solid aSolid = buildRoundedEnvelope(aBody, roundedCylinderMotion(), aContext);
    if (aSolid.IsNull() || !BRepCheck_Analyzer(aSolid).IsValid())
    {
      throw Standard_ConstructionError("Expected a valid screw envelope");
    }
    return aContext.Fits;
  };
  auto aUniformFuture = std::async(std::launch::async, aRun, ScrewStationSchedule::Uniform);
  auto aCurvedFuture  = std::async(std::launch::async, aRun, ScrewStationSchedule::Curvature);
  auto aPublicFuture  = std::async(std::launch::async, [&] {
    aReady.wait();
    return BRepSolidSweep_Sweep::Sweep(makeRoundedCylinder(), roundedCylinderMotion());
  });

  aStart.set_value();
  const auto         aUniform     = aUniformFuture.get();
  const auto         aCurved      = aCurvedFuture.get();
  const TopoDS_Solid aPublicSolid = aPublicFuture.get();
  ASSERT_FALSE(aPublicSolid.IsNull());
  EXPECT_TRUE(BRepCheck_Analyzer(aPublicSolid).IsValid());
  BRepClass3d_SolidClassifier aClassifier(aPublicSolid);
  for (const double aFraction : {0.0, 0.5, 1.0})
  {
    const auto   aMotion = roundedCylinderMotion();
    const double aTime   = aFraction * aMotion.Angle;
    const gp_Pnt aCenter =
      gp_Pnt(0.0, 1.0, 0.2)
        .Rotated(aMotion.Axis, aTime)
        .Translated((aTime * aMotion.AdvancePerTurn / (2.0 * THE_PI)) * gp_Vec(gp::DX()));
    aClassifier.Perform(aCenter, Precision::Confusion());
    EXPECT_EQ(aClassifier.State(), TopAbs_IN);
  }
  ASSERT_EQ(aUniform.size(), 6u);
  ASSERT_EQ(aCurved.size(), aUniform.size());
  for (std::size_t aBoundaryIndex = 0; aBoundaryIndex < aUniform.size(); ++aBoundaryIndex)
  {
    EXPECT_EQ(aUniform[aBoundaryIndex].SurfaceType, aCurved[aBoundaryIndex].SurfaceType);
    EXPECT_EQ(aUniform[aBoundaryIndex].Attempts, 1);
    EXPECT_EQ(aUniform[aBoundaryIndex].AcceptedMeridian, aUniform[aBoundaryIndex].UniformMeridian);
    EXPECT_EQ(aUniform[aBoundaryIndex].AcceptedScrew, aUniform[aBoundaryIndex].UniformScrew);
    EXPECT_LE(aUniform[aBoundaryIndex].DenseDeviation, THE_TOLERANCE);
    EXPECT_LT(aCurved[aBoundaryIndex].AcceptedMeridian, aUniform[aBoundaryIndex].AcceptedMeridian);
    EXPECT_LT(aCurved[aBoundaryIndex].AcceptedScrew, aUniform[aBoundaryIndex].AcceptedScrew);
  }
}

TEST(BRepSolidSweep_ChordFit, ContactEventsBetweenUniformStations)
{
  // An almost coaxial screw has a short contact span centered at v = 0.
  // This face locates the entire span between two cells of a 128-cell scan.
  constexpr double  anOffset = 0.01;
  const gp_Pnt      aBase(anOffset, 0.0, 0.0);
  const gp_Ax1      aBodyAxis(aBase, gp::DZ());
  const gp_Torus    aSupport(gp_Ax3(aBase, gp::DZ(), gp::DX()), 0.45, 0.05);
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aSupport, 0.0, 2.0 * THE_PI, -0.3, 0.6).Face();
  const AxisymmetricBody aBody{aBase, gp::DZ(), 0.4, 0.45, 0.45, 0.5, {{aFace, aBodyAxis, 0.5}}};
  const BRepSolidSweep_Sweep::ScrewMotion aMotion{gp::OZ(),
                                                  THE_PI / 6.0,
                                                  20.0 * THE_PI,
                                                  THE_TOLERANCE};
  ScrewEnvelope                           anEnvelope(aBody, aMotion);
  const auto                              aBoundaries = anEnvelope.ContactBoundaries(0);
  ASSERT_EQ(aBoundaries.size(), 4u);
  const double anExpected = std::atan(anOffset / 10.0);
  EXPECT_NEAR(anEnvelope.meridianParameter(0, aBoundaries[1]), 2.0 * THE_PI - anExpected, 1.0e-12);
  EXPECT_NEAR(anEnvelope.meridianParameter(0, aBoundaries[2]), 2.0 * THE_PI + anExpected, 1.0e-12);
  EXPECT_GT(anEnvelope.discriminant(0, 0.5 * (aBoundaries[1] + aBoundaries[2])), 0.0);
  for (int aSampleIndex = 0; aSampleIndex <= 128; ++aSampleIndex)
  {
    EXPECT_LT(anEnvelope.discriminant(0, aSampleIndex / 128.0), 0.0);
  }
}

TEST(BRepSolidSweep_ChordFit, TangentContactEvent)
{
  // This torus and inclined screw have a zero discriminant at a local minimum.
  // The negative gap that opens with a small offset separates two contacts.
  const double anOffset = 0.45 / std::sqrt(2.0);
  for (const double aFactor : {1.0, 1.0000001})
  {
    const gp_Pnt      aBase(0.0, aFactor * anOffset, 0.0);
    const gp_Pnt      aCenter(0.0, aBase.Y(), 1.0);
    const gp_Ax1      aBodyAxis(aBase, gp::DZ());
    const gp_Torus    aSupport(gp_Ax3(aCenter, gp::DZ(), gp::DX()), 0.45, 0.05);
    const TopoDS_Face aFace =
      BRepBuilderAPI_MakeFace(aSupport, 0.0, 2.0 * THE_PI, 0.0, 0.5 * THE_PI).Face();
    const AxisymmetricBody aBody{aBase, gp::DZ(), 1.1, 0.45, 0.45, 0.5, {{aFace, aBodyAxis, 0.5}}};
    const BRepSolidSweep_Sweep::ScrewMotion aMotion{gp::OX(),
                                                    THE_PI / 6.0,
                                                    2.0 * THE_PI,
                                                    THE_TOLERANCE};
    ScrewEnvelope                           anEnvelope(aBody, aMotion);
    const auto                              aBoundaries = anEnvelope.ContactBoundaries(0);
    const double                            anExpected  = std::atan(2.0 / 0.45);
    if (aFactor == 1.0)
    {
      ASSERT_EQ(aBoundaries.size(), 3u);
      EXPECT_NEAR(anEnvelope.meridianParameter(0, aBoundaries[1]), anExpected, 1.0e-12);
    }
    else
    {
      ASSERT_EQ(aBoundaries.size(), 4u);
      EXPECT_LT(anEnvelope.meridianParameter(0, aBoundaries[1]), anExpected);
      EXPECT_GT(anEnvelope.meridianParameter(0, aBoundaries[2]), anExpected);
      EXPECT_LT(aBoundaries[2] - aBoundaries[1], 1.0 / 128.0);
    }
  }
}

TEST(BRepSolidSweep_ChordFit, ContactBranchesAgreeWithEndpointAtEvents)
{
  const auto aMotion = roundedCylinderMotion();
  const auto aBody   = readBody(makeRoundedCylinder(), aMotion);
  ASSERT_TRUE(aBody.has_value());
  ScrewEnvelope anEnvelope(*aBody, aMotion);
  int           anEventCount = 0;
  for (int aPart = 0; aPart < int(anEnvelope.bands.size()); ++aPart)
  {
    const auto aBoundaries = anEnvelope.ContactBoundaries(aPart);
    for (std::size_t aBoundaryIndex = 1; aBoundaryIndex + 1 < aBoundaries.size(); ++aBoundaryIndex)
    {
      ++anEventCount;
      const double aStation = aBoundaries[aBoundaryIndex];
      const gp_Pnt aContact =
        anEnvelope.contact(aPart, aStation, aBoundaries[aBoundaryIndex + 1], -1, 0.0);
      EXPECT_LT(aContact.Distance(
                  anEnvelope.contact(aPart, aBoundaries[aBoundaryIndex - 1], aStation, 1, 1.0)),
                1.0e-12);
      for (const bool isEnd : {false, true})
      {
        const double aTime      = isEnd ? aMotion.Angle : 0.0;
        const auto   aSupport   = anEnvelope.endpointSurface(aPart, aTime);
        const gp_Pnt anExpected = anEnvelope.pose(aContact, aTime);
        for (const bool isUpper : {false, true})
        {
          const gp_Pnt2d aUV = anEnvelope.uv(aPart, aStation, isEnd, isUpper, true);
          EXPECT_LT(aSupport->Value(aUV.X(), aUV.Y()).Distance(anExpected), 1.0e-12);
        }
      }
    }
  }
  EXPECT_EQ(anEventCount, 2);
}

TEST(BRepSolidSweep_ChordFit, ZeroScrewReturnsValidInput)
{
  const TopoDS_Solid aBox    = BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Solid();
  auto               aMotion = roundedCylinderMotion();
  aMotion.Angle              = 0.0;
  EXPECT_TRUE(BRepSolidSweep_Sweep::Sweep(aBox, aMotion).IsSame(aBox));
  EXPECT_THROW(BRepSolidSweep_Sweep::Sweep(TopoDS_Solid(), aMotion), Standard_ConstructionError);

  TopoDS_Solid anEmptySolid;
  BRep_Builder().MakeSolid(anEmptySolid);
  ASSERT_FALSE(anEmptySolid.IsNull());
  EXPECT_THROW(BRepSolidSweep_Sweep::Sweep(anEmptySolid, aMotion), Standard_ConstructionError);

  aMotion.SurfaceTolerance = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(BRepSolidSweep_Sweep::Sweep(aBox, aMotion), Standard_ConstructionError);
}

TEST(BRepSolidSweep_ChordFit, SharpAxisymmetricScrewUsesGeneralContact)
{
  const gp_Ax2                      aFrame(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX());
  const auto                        aMotion = roundedCylinderMotion();
  const std::array<TopoDS_Solid, 2> aBodies = {
    BRepPrimAPI_MakeCylinder(aFrame, 0.5, 0.4).Solid(),
    BRepPrimAPI_MakeCone(aFrame, 0.5, 0.35, 0.4).Solid()};
  for (const TopoDS_Solid& aBody : aBodies)
  {
    const auto aSpecializedBody = readBody(aBody, aMotion);
    ASSERT_TRUE(aSpecializedBody.has_value());
    ScrewEnvelope anEnvelope(*aSpecializedBody, aMotion);
    EXPECT_FALSE(anEnvelope.HasTangentMeridian());
    const TopoDS_Solid aSolid = BRepSolidSweep_Sweep::Sweep(aBody, aMotion);
    ASSERT_FALSE(aSolid.IsNull());
    EXPECT_TRUE(BRepCheck_Analyzer(aSolid).IsValid());
  }
}

TEST(BRepSolidSweep_ChordFit, ContactCapacityUsesRemainingMotionBudget)
{
  constexpr double   aScale = 750.0;
  const gp_Ax2       aFrame(gp_Pnt(0.0, aScale, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = makeRoundedCylinder(aFrame, 0.5 * aScale, 0.4 * aScale, 0.05 * aScale);
  ASSERT_FALSE(aBody.IsNull());

  const BRepSolidSweep_Sweep::ScrewMotion aMotion{gp::OX(),
                                                  THE_PI / 6.0,
                                                  4.0 * aScale,
                                                  THE_TOLERANCE};
  ScrewFitContext                         aContext;
  const TopoDS_Solid                      aSwept = buildRoundedEnvelope(aBody, aMotion, aContext);
  ASSERT_FALSE(aSwept.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aSwept).IsValid());

  // Compare the scaled result with the same independent contact equations,
  // keeping the requested model-space tolerance after normalization.
  gp_Trsf aNormalization;
  aNormalization.SetScale(gp_Pnt(), 1.0 / aScale);
  BRepBuilderAPI_Transform                aNormalized(aSwept, aNormalization, true);
  const auto                              aResult = TopoDS::Solid(aNormalized.Shape());
  const BRepSolidSweep_Sweep::ScrewMotion aReference{gp::OX(),
                                                     aMotion.Angle,
                                                     4.0,
                                                     THE_TOLERANCE / aScale};
  EXPECT_TRUE(checkCylinderContact(aResult, aReference));
  EXPECT_TRUE(checkTorusContact(aResult, aReference));
}
