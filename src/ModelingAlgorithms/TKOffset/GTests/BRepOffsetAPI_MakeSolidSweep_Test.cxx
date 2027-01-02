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

#include <gtest/gtest.h>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Check.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepOffsetAPI_MakeSolidSweep.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressIndicator.hxx>
#include <NCollection_List.hxx>
#include <Standard_ConstructionError.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Torus.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <Precision.hxx>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <future>
#include <limits>
#include <vector>

namespace
{
class CancelSweep : public Message_ProgressIndicator
{
public:
  explicit CancelSweep(bool theBeforeBuild)
      : myCancel(theBeforeBuild)
  {
  }

protected:
  bool UserBreak() override { return myCancel.load(); }

  void Show(const Message_ProgressScope&, bool) override
  {
    if (GetPosition() < 1.0)
    {
      myCancel.store(true);
    }
  }

private:
  std::atomic_bool myCancel;
};

double volume(const TopoDS_Shape& theShape, double theTolerance = 1.0e-9)
{
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(theShape, aProperties, theTolerance);
  return aProperties.Mass();
}

std::vector<double> subshapeTolerances(const TopoDS_Solid& theBody)
{
  std::vector<double> aTolerances;
  for (TopExp_Explorer aFace(theBody, TopAbs_FACE); aFace.More(); aFace.Next())
  {
    aTolerances.push_back(BRep_Tool::Tolerance(TopoDS::Face(aFace.Current())));
  }
  for (TopExp_Explorer anEdge(theBody, TopAbs_EDGE); anEdge.More(); anEdge.Next())
  {
    aTolerances.push_back(BRep_Tool::Tolerance(TopoDS::Edge(anEdge.Current())));
  }
  for (TopExp_Explorer aVertex(theBody, TopAbs_VERTEX); aVertex.More(); aVertex.Next())
  {
    aTolerances.push_back(BRep_Tool::Tolerance(TopoDS::Vertex(aVertex.Current())));
  }
  return aTolerances;
}

TopoDS_Solid makeRoundedFrustum(const gp_Ax2& theFrame,
                                double        theCrestRadius,
                                double        theWidth,
                                double        theTaper,
                                double        theBackCorner,
                                double        theFrontCorner)
{
  const double aPi          = std::acos(-1.0);
  const double aBackRadius  = theCrestRadius - theBackCorner;
  const double aFrontRadius = aBackRadius + (theBackCorner - theFrontCorner) / std::cos(theTaper)
                              + (theBackCorner - theWidth + theFrontCorner) * std::tan(theTaper);
  const gp_Vec anAxis(theFrame.Direction());
  const auto aLocation = [&](double theZ) { return theFrame.Location().Translated(theZ * anAxis); };
  const auto anAxes    = [&](double theZ) {
    return gp_Ax3(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
  };

  BRepBuilderAPI_Sewing aSewing(1.0e-6);
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theBackCorner), aBackRadius, theBackCorner),
                                      0.0,
                                      2.0 * aPi,
                                      -0.5 * aPi,
                                      theTaper)
                .Face());
  aSewing.Add(BRepBuilderAPI_MakeFace(
                gp_Torus(anAxes(theWidth - theFrontCorner), aFrontRadius, theFrontCorner),
                0.0,
                2.0 * aPi,
                theTaper,
                0.5 * aPi)
                .Face());

  const double aBackZ  = theBackCorner * (1.0 + std::sin(theTaper));
  const double aFrontZ = theWidth - theFrontCorner * (1.0 - std::sin(theTaper));
  const double aLength = (aFrontZ - aBackZ) / std::cos(theTaper);
  if (theTaper == 0.0)
  {
    const gp_Cylinder aCylinder(anAxes(aBackZ), theCrestRadius);
    aSewing.Add(BRepBuilderAPI_MakeFace(aCylinder, 0.0, 2.0 * aPi, 0.0, aLength).Face());
  }
  else
  {
    const gp_Cone aCone(anAxes(aBackZ),
                        -theTaper,
                        aBackRadius + theBackCorner * std::cos(theTaper));
    // Two tangent conical faces exercise a different topology from the cylinder.
    aSewing.Add(BRepBuilderAPI_MakeFace(aCone, 0.0, 2.0 * aPi, 0.0, 0.5 * aLength).Face());
    aSewing.Add(BRepBuilderAPI_MakeFace(aCone, 0.0, 2.0 * aPi, 0.5 * aLength, aLength).Face());
  }

  const auto anAddCap = [&](double theZ, double theRadius) {
    const gp_Ax2            aFrame(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
    BRepBuilderAPI_MakeEdge anEdge(gp_Circ(aFrame, theRadius));
    BRepBuilderAPI_MakeWire aWire(anEdge.Edge());
    aSewing.Add(BRepBuilderAPI_MakeFace(aWire.Wire()).Face());
  };
  anAddCap(0.0, aBackRadius);
  anAddCap(theWidth, aFrontRadius);

  aSewing.Perform();
  const TopoDS_Shape& aShell = aSewing.SewedShape();
  if (aShell.IsNull() || aShell.ShapeType() != TopAbs_SHELL || aSewing.NbFreeEdges() != 0)
  {
    return {};
  }
  TopoDS_Solid aResult = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aShell)).Solid();
  if (!BRepLib::OrientClosedSolid(aResult))
  {
    return {};
  }
  return aResult;
}
} // namespace

TEST(BRepOffsetAPI_MakeSolidSweepTest, AxisymmetricBodiesAlongScrewMotion)
{
  const double aPi   = std::acos(-1.0);
  const double aTilt = aPi / 7.0;
  const gp_Dir aBodyAxis(std::sin(aTilt), 0.0, std::cos(aTilt));
  const gp_Pnt aBase(170.0, 0.0, 0.0);
  const gp_Ax1 anAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const double aWidth    = 9.6;
  const double anAdvance = 360.0;
  for (const double aTaper : {0.0, aPi / 9.0})
  {
    SCOPED_TRACE(aTaper);
    const TopoDS_Solid aBody =
      makeRoundedFrustum(gp_Ax2(aBase, aBodyAxis), 39.4, aWidth, aTaper, 0.65, 1.1);
    ASSERT_FALSE(aBody.IsNull());

    const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
      aBody,
      BRepOffsetAPI_MakeSolidSweep::ScrewMotion{anAxis, 2.5 * aPi, anAdvance, 0.0001});
    ASSERT_FALSE(aResult.IsNull());
    ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

    const double aStation = 2.25 * aPi;
    const gp_Pnt aCenter =
      aBase.Translated(0.5 * aWidth * gp_Vec(aBodyAxis))
        .Rotated(anAxis, aStation)
        .Translated((anAdvance * aStation / (2.0 * aPi)) * gp_Vec(anAxis.Direction()));
    BRepClass3d_SolidClassifier aClassifier(aResult, aCenter, 1.0e-7);
    EXPECT_EQ(aClassifier.State(), TopAbs_IN);
    aClassifier.Perform(gp_Pnt(0.0, 0.0, aCenter.Z()), 1.0e-7);
    EXPECT_EQ(aClassifier.State(), TopAbs_OUT);
  }
}

//=================================================================================================

TEST(BRepOffsetAPI_MakeSolidSweepTest, ObliqueRoundedSectorScrewIntersection)
{
  // An oblique rounded sector with intersecting locally exposed contact faces.
  const double aPi       = std::acos(-1.0);
  const double aDiagonal = std::sqrt(0.5);
  const gp_Pnt aBase(0.56921145721545285, 0.093407046329811338, 3.1641547991292063);
  const gp_Dir anAxis(0.4515516882267121, 0.88487513403181051, -0.11444243108127185);
  const gp_Dir aRadial(0., -0.1282634656500253, -0.99174012895488139);
  const gp_Dir aThird = anAxis.Crossed(aRadial);
  gp_Trsf      aPlacement;
  aPlacement.SetValues(anAxis.X(),
                       aRadial.X(),
                       aThird.X(),
                       aBase.X(),
                       anAxis.Y(),
                       aRadial.Y(),
                       aThird.Y(),
                       aBase.Y(),
                       anAxis.Z(),
                       aRadial.Z(),
                       aThird.Z(),
                       aBase.Z());

  const std::array<gp_Pnt, 8> aPoints{gp_Pnt(0., 0., 0.),
                                      gp_Pnt(0., 2.625, 0.),
                                      gp_Pnt(0., 2.996, 0.),
                                      gp_Pnt(0.004, 3., 0.),
                                      gp_Pnt(0.492, 3., 0.),
                                      gp_Pnt(0.5, 2.992, 0.),
                                      gp_Pnt(0.5, 2.625, 0.),
                                      gp_Pnt(0.5, 0., 0.)};
  BRepBuilderAPI_MakeWire     aWire;
  for (size_t anIndex = 0; anIndex < aPoints.size(); ++anIndex)
  {
    const gp_Pnt& aFirst = aPoints[anIndex];
    const gp_Pnt& aLast  = aPoints[(anIndex + 1) % aPoints.size()];
    if (anIndex == 2)
    {
      const gp_Pnt aMid(0.004 * (1. - aDiagonal), 2.996 + 0.004 * aDiagonal, 0.);
      aWire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aFirst, aMid, aLast).Value()).Edge());
    }
    else if (anIndex == 4)
    {
      const gp_Pnt aMid(0.492 + 0.008 * aDiagonal, 2.992 + 0.008 * aDiagonal, 0.);
      aWire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aFirst, aMid, aLast).Value()).Edge());
    }
    else
    {
      aWire.Add(BRepBuilderAPI_MakeEdge(aFirst, aLast).Edge());
    }
  }
  ASSERT_TRUE(aWire.IsDone());
  const TopoDS_Face  aMeridian = BRepBuilderAPI_MakeFace(aWire.Wire(), true).Face();
  const TopoDS_Shape aFull =
    BRepPrimAPI_MakeRevol(aMeridian, gp_Ax1(gp::Origin(), gp::DX()), true).Shape();
  const double       aStart   = -0.03619908349209248;
  const double       anExtent = 0.13620563023931867;
  const gp_Ax2       aWedgeAxes(gp_Pnt(-0.02, 0., 0.),
                                gp::DX(),
                                gp_Dir(0., std::cos(aStart), std::sin(aStart)));
  const TopoDS_Shape aWedge = BRepPrimAPI_MakeCylinder(aWedgeAxes, 3.1, 0.54, anExtent).Shape();

  BRepAlgoAPI_Common             aSector;
  NCollection_List<TopoDS_Shape> anArguments, aTools;
  anArguments.Append(BRepBuilderAPI_Transform(aFull, aPlacement, true).Shape());
  aTools.Append(BRepBuilderAPI_Transform(aWedge, aPlacement, true).Shape());
  aSector.SetArguments(anArguments);
  aSector.SetTools(aTools);
  aSector.SetNonDestructive(true);
  aSector.SetFuzzyValue(Precision::Confusion());
  aSector.Build();
  ASSERT_TRUE(aSector.IsDone());
  TopExp_Explorer aSourceExp(aSector.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(aSourceExp.More());
  const TopoDS_Solid aSource = TopoDS::Solid(aSourceExp.Current());
  ASSERT_TRUE(BRepAlgoAPI_Check(aSource, false, true).IsValid());
  const double aSourceVolume     = volume(aSource);
  const auto   aSourceTolerances = subshapeTolerances(aSource);

  const gp_Ax1 aScrewAxis(gp::Origin(), gp::DX());
  const double aTravel = 1.38;
  const double anAngle = 3.1869734859267345;
  const gp_Pnt aWitness(0.9888611377423817, -0.06944197915919195, 0.13521024935430884);
  for (double aTravelAt : {0.2361388622576183, 0.2861388622576183})
  {
    const gp_Pnt aLocalWitness = aWitness.Translated(gp_Vec(-aTravelAt, 0., 0.))
                                   .Rotated(aScrewAxis, -anAngle * aTravelAt / aTravel);
    EXPECT_EQ(BRepClass3d_SolidClassifier(aSource, aLocalWitness, 1.e-7).State(), TopAbs_IN);
  }
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{aScrewAxis,
                                                          anAngle,
                                                          2. * aPi * aTravel / anAngle,
                                                          1.e-4};
  BRepOffsetAPI_MakeSolidSweep                    aBuilder(aSource, aMotion);
  const occ::handle<CancelSweep>                  aCancellation = new CancelSweep(false);
  aBuilder.Build(aCancellation->Start());
  EXPECT_FALSE(aBuilder.IsDone());
  aBuilder.Build();
  ASSERT_TRUE(aBuilder.IsDone());
  const TopoDS_Solid aSwept = aBuilder.Solid();
  ASSERT_FALSE(aSwept.IsNull());
  EXPECT_GT(volume(aSwept), 0.0);
  EXPECT_NEAR(volume(aSource), aSourceVolume, 1.e-9);
  EXPECT_EQ(subshapeTolerances(aSource), aSourceTolerances);
  EXPECT_TRUE(BRepCheck_Analyzer(aSwept).IsValid());
  EXPECT_TRUE(BRepAlgoAPI_Check(aSwept, false, true).IsValid());
  EXPECT_EQ(BRepClass3d_SolidClassifier(aSwept, aWitness, 1.e-7).State(), TopAbs_IN);
  const gp_Pnt aRetained(0.625, 0.05437621203, 0.14194092985);
  EXPECT_EQ(BRepClass3d_SolidClassifier(aSwept, aRetained, 1.e-7).State(), TopAbs_OUT);
  EXPECT_EQ(BRepClass3d_SolidClassifier(aSwept, gp_Pnt(1., 20., 0.), 1.e-7).State(), TopAbs_OUT);

  const TopoDS_Solid aStock =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-0.01, 0., 0.), gp::DX()), 0.25, 3.).Solid();
  BRepAlgoAPI_Common aClip;
  anArguments.Clear();
  aTools.Clear();
  anArguments.Append(aStock);
  aTools.Append(aSwept);
  aClip.SetArguments(anArguments);
  aClip.SetTools(aTools);
  aClip.SetNonDestructive(true);
  aClip.SetFuzzyValue(Precision::Confusion());
  aClip.Build();
  ASSERT_TRUE(aClip.IsDone());
  ASSERT_TRUE(TopExp_Explorer(aClip.Shape(), TopAbs_SOLID).More());
  EXPECT_TRUE(BRepCheck_Analyzer(aClip.Shape()).IsValid());
  EXPECT_EQ(BRepClass3d_SolidClassifier(aClip.Shape(), aWitness, 1.e-7).State(), TopAbs_IN);
  EXPECT_EQ(BRepClass3d_SolidClassifier(aClip.Shape(), aRetained, 1.e-7).State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, RejectsInvalidTranslationInputs)
{
  const TopoDS_Solid aBox = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();
  const double       aNaN = std::numeric_limits<double>::quiet_NaN();
  const double       aMax = std::numeric_limits<double>::max();
  const gp_Vec       aTranslation(1.0, 0.0, 0.0);
  TopoDS_Solid       anEmpty;
  BRep_Builder().MakeSolid(anEmpty);
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(TopoDS_Solid(), aTranslation),
               Standard_ConstructionError);
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(anEmpty, gp_Vec()), Standard_ConstructionError);
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, gp_Vec(aNaN, 0.0, 0.0)),
               Standard_ConstructionError);
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, gp_Vec(aMax, aMax, 0.0)),
               Standard_ConstructionError);
  EXPECT_THROW(
    BRepOffsetAPI_MakeSolidSweep::Sweep(BRepPrimAPI_MakeSphere(1.0).Solid(), aTranslation),
    Standard_ConstructionError);

  NCollection_Sequence<gp_Vec> anOffsets;
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, anOffsets), Standard_ConstructionError);
  anOffsets.Append(gp_Vec(-aMax, 0.0, 0.0));
  anOffsets.Append(gp_Vec(aMax, 0.0, 0.0));
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, anOffsets), Standard_ConstructionError);
  anOffsets.Append(gp_Vec(0.0, aNaN, 0.0));
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, anOffsets), Standard_ConstructionError);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, StationaryAndSingleOffsetMotions)
{
  const TopoDS_Solid aBox = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();
  EXPECT_TRUE(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, gp_Vec()).IsEqual(aBox));

  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec());
  anOffsets.Append(gp_Vec());
  EXPECT_TRUE(BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, anOffsets).IsEqual(aBox));

  anOffsets.Clear();
  anOffsets.Append(gp_Vec(4.0, -2.0, 1.0));
  const TopoDS_Solid aPlaced = BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, anOffsets);
  EXPECT_TRUE(aPlaced.IsPartner(aBox));
  EXPECT_TRUE(BRepCheck_Analyzer(aPlaced).IsValid());
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aPlaced, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 24.0, 1.0e-9);
  EXPECT_LT(aProperties.CentreOfMass().Distance(gp_Pnt(5.0, -0.5, 3.0)), 1.0e-9);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, BuilderCanRetryCancelledBuild)
{
  const TopoDS_Solid           aBox = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();
  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec());
  anOffsets.Append(gp_Vec(4.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, 4.0, 0.0));
  BRepOffsetAPI_MakeSolidSweep aBuilder(aBox, anOffsets);
  EXPECT_FALSE(aBuilder.IsDone());

  const occ::handle<CancelSweep> aPreCancelled = new CancelSweep(true);
  aBuilder.Build(aPreCancelled->Start());
  EXPECT_FALSE(aBuilder.IsDone());

  const TopoDS_Solid aFirstResult = aBuilder.Solid();
  ASSERT_TRUE(aBuilder.IsDone());
  const TopoDS_Shape& aStoredResult = aBuilder.Shape();

  const occ::handle<CancelSweep> aCancelledDuringBuild = new CancelSweep(false);
  aBuilder.Build(aCancelledDuringBuild->Start());
  EXPECT_FALSE(aBuilder.IsDone());
  EXPECT_TRUE(aStoredResult.IsNull());

  aBuilder.Build();
  ASSERT_TRUE(aBuilder.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aBuilder.Solid()).IsValid());
  EXPECT_NEAR(volume(aBuilder.Solid()), volume(aFirstResult), 1.0e-8);

  BRepOffsetAPI_MakeSolidSweep anInvalid(aBox, NCollection_Sequence<gp_Vec>());
  EXPECT_THROW(anInvalid.Build(), Standard_ConstructionError);
  EXPECT_FALSE(anInvalid.IsDone());
  EXPECT_THROW(anInvalid.Shape(), Standard_ConstructionError);
  EXPECT_FALSE(anInvalid.IsDone());
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, ConcurrentObliqueSweepsPreserveCylinder)
{
  const TopoDS_Solid        aBody       = BRepPrimAPI_MakeCylinder(2.0, 3.0).Solid();
  const std::vector<double> aTolerances = subshapeTolerances(aBody);
  const gp_Vec              aMotion(4.0, 0.0, 2.0);
  std::future<TopoDS_Solid> aSecondSweep  = std::async(std::launch::async, [&] {
    return BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  });
  const TopoDS_Solid        aResult       = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  const TopoDS_Solid        aSecondResult = aSecondSweep.get();
  EXPECT_EQ(subshapeTolerances(aBody), aTolerances);
  EXPECT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
  ASSERT_TRUE(BRepCheck_Analyzer(aSecondResult).IsValid());
  EXPECT_NEAR(volume(aResult), volume(aSecondResult), 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, BoxAlongX)
{
  const TopoDS_Solid aBody = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();

  const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(4.0, 0.0, 0.0));

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 72.0, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, BoxAlongDiagonal)
{
  const TopoDS_Solid aBody = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();

  const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(4.0, -5.0, 0.0));

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 112.0, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, TetrahedronAlongZ)
{
  const gp_Pnt anOrigin(0.0, 0.0, 0.0);
  const gp_Pnt anX(3.0, 0.0, 0.0);
  const gp_Pnt anY(0.0, 4.0, 0.0);
  const gp_Pnt aZ(0.0, 0.0, 2.0);

  BRepBuilderAPI_Sewing aSewing;
  const auto            anAddTriangle =
    [&aSewing](const gp_Pnt& theFirst, const gp_Pnt& theSecond, const gp_Pnt& theThird) {
      BRepBuilderAPI_MakePolygon aTriangle(theFirst, theSecond, theThird, true);
      aSewing.Add(BRepBuilderAPI_MakeFace(aTriangle.Wire()).Face());
    };
  anAddTriangle(anOrigin, anY, anX);
  anAddTriangle(anOrigin, anX, aZ);
  anAddTriangle(anOrigin, aZ, anY);
  anAddTriangle(anX, anY, aZ);
  aSewing.Perform();
  const TopoDS_Shape& aShell = aSewing.SewedShape();
  ASSERT_FALSE(aShell.IsNull());
  ASSERT_EQ(aShell.ShapeType(), TopAbs_SHELL);
  TopoDS_Solid aBody = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aShell)).Solid();
  ASSERT_TRUE(BRepLib::OrientClosedSolid(aBody));
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());

  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(0.0, 0.0, 5.0));
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // The tetrahedron has volume 4, and its XY projection has area 6.
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 4.0 + 5.0 * 6.0, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, BoxAlongRetracingPolyline)
{
  const TopoDS_Solid aBody = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();

  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec(0.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(1.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(7.0, 0.0, 0.0));
  const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, anOffsets);

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 108.0, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, BoxAlongCrossingPolyline)
{
  const TopoDS_Solid aBody = BRepPrimAPI_MakeBox(2.0, 3.0, 4.0).Solid();

  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec(0.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(8.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(8.0, 8.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, 8.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, -4.0, 0.0));
  const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, anOffsets);

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // The four XY footprints have areas 30, 22, 18 and 30. The three
  // corners and the crossing each share 6 square units, with no triple overlap.
  const double aVolume = (30.0 + 22.0 + 18.0 + 30.0 - 4.0 * 6.0) * 4.0;
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), aVolume, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongTransverseLine)
{
  const double       aRadius = 2.0;
  const double       aHeight = 3.0;
  const double       aTravel = 5.0;
  const TopoDS_Solid aBody   = BRepPrimAPI_MakeCylinder(aRadius, aHeight).Solid();

  const TopoDS_Solid aResult =
    BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(aTravel, 0.0, 0.0));

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // The footprint is a disk plus the rectangle between the two semicircular ends.
  const double aVolume = aHeight * (std::acos(-1.0) * aRadius * aRadius + 2.0 * aRadius * aTravel);
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), aVolume, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongAxis)
{
  const double       aRadius = 2.0;
  const double       aHeight = 3.0;
  const double       aTravel = 5.0;
  const TopoDS_Solid aBody   = BRepPrimAPI_MakeCylinder(aRadius, aHeight).Solid();
  const TopoDS_Solid aResult =
    BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(0.0, 0.0, aTravel));

  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(),
              std::acos(-1.0) * aRadius * aRadius * (aHeight + aTravel),
              1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongObliqueLine)
{
  const TopoDS_Solid aBody   = BRepPrimAPI_MakeCylinder(2.0, 3.0).Solid();
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(5.0, 0.0, 4.0));
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 28.0 * std::acos(-1.0) + 60.0, 1.0e-8);

  // A horizontal leg would fill this point before the cylinder rises.
  BRepClass3d_SolidClassifier aClassifier(aResult, gp_Pnt(6.0, 0.0, 1.0), 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, ZeroRateCylinderSweepHasObliqueTranslationVolume)
{
  const TopoDS_Solid aBody = BRepPrimAPI_MakeCylinder(2.0, 3.0).Solid();
  const BRepOffsetAPI_MakeSolidSweep::RevolvingMotion aMotion{gp::OX(),
                                                              gp_Vec(2.5, 0.0, 2.0),
                                                              0.0,
                                                              0.0,
                                                              2.0,
                                                              1.0e-6};
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties, 1.0e-9);
  // Added volume is travel times the cylinder's projected area normal to travel.
  EXPECT_NEAR(aProperties.Mass(), 28.0 * std::acos(-1.0) + 60.0, 1.0e-5);
  BRepClass3d_SolidClassifier aClassifier(aResult, gp_Pnt(6.0, 0.0, 1.0), 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, ZeroRateRoundedFrustumSweepCoversIntermediatePositions)
{
  const TopoDS_Solid aBody = makeRoundedFrustum(gp_Ax2(gp::Origin(), gp::DZ()),
                                                2.5,
                                                0.5,
                                                std::acos(-1.0) / 4.0,
                                                0.004,
                                                0.008);
  ASSERT_FALSE(aBody.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
  const gp_Vec                                        aTravel(0.25, 0.0, 0.00375);
  const BRepOffsetAPI_MakeSolidSweep::RevolvingMotion aMotion{gp::OX(),
                                                              aTravel,
                                                              0.0,
                                                              0.0,
                                                              1.0,
                                                              1.0e-4};
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // This point is inside the translated frustum at mid-sweep and outside both end placements.
  const gp_Pnt                aMidPoint(0.125, 2.498, 0.006);
  BRepClass3d_SolidClassifier aSource(aBody);
  aSource.Perform(aMidPoint.Translated(-0.5 * aTravel), 1.0e-7);
  ASSERT_EQ(aSource.State(), TopAbs_IN);
  for (const double aFraction : {0.0, 1.0})
  {
    aSource.Perform(aMidPoint.Translated(-aFraction * aTravel), 1.0e-7);
    ASSERT_EQ(aSource.State(), TopAbs_OUT);
  }
  BRepClass3d_SolidClassifier aSweep(aResult);
  aSweep.Perform(aMidPoint, 1.0e-7);
  EXPECT_EQ(aSweep.State(), TopAbs_IN);
  // Translation has zero Y component, so the crest radius still bounds Y.
  aSweep.Perform(gp_Pnt(0.125, 2.501, 0.006), 1.0e-7);
  EXPECT_EQ(aSweep.State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, NearlyTransverseRoundedFrustumKeepsContinuousContact)
{
  const TopoDS_Solid aBody = makeRoundedFrustum(gp_Ax2(gp::Origin(), gp::DZ()),
                                                2.5,
                                                0.5,
                                                std::acos(-1.0) / 4.0,
                                                0.004,
                                                0.008);
  ASSERT_FALSE(aBody.IsNull());
  // A small axial component concentrates the contact curve's turn near one end.
  const gp_Vec                                        aTravel(-0.000080, 0.249999, 0.000759);
  const BRepOffsetAPI_MakeSolidSweep::RevolvingMotion aMotion{gp::OX(),
                                                              aTravel,
                                                              0.0,
                                                              0.0,
                                                              1.0,
                                                              1.0e-4};
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  const gp_Pnt                anInside = gp_Pnt(2.498, 0.0, 0.004125).Translated(0.5 * aTravel);
  BRepClass3d_SolidClassifier aSource(aBody);
  aSource.Perform(anInside.Translated(-0.5 * aTravel), 1.0e-7);
  ASSERT_EQ(aSource.State(), TopAbs_IN);
  for (double aFraction : {0.0, 1.0})
  {
    aSource.Perform(anInside.Translated(-aFraction * aTravel), 1.0e-7);
    ASSERT_EQ(aSource.State(), TopAbs_OUT);
  }
  BRepClass3d_SolidClassifier aSweep(aResult);
  aSweep.Perform(anInside, 1.0e-7);
  EXPECT_EQ(aSweep.State(), TopAbs_IN);
  aSweep.Perform(gp_Pnt(2.501, anInside.Y(), anInside.Z()), 1.0e-7);
  EXPECT_EQ(aSweep.State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongObliqueRetrace)
{
  const TopoDS_Solid           aBody = BRepPrimAPI_MakeCylinder(2.0, 3.0).Solid();
  const gp_Vec                 anEnd(10.0, 0.0, 8.0);
  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec(0.0, 0.0, 0.0));
  anOffsets.Append(0.5 * anEnd);
  anOffsets.Append(0.25 * anEnd);
  anOffsets.Append(anEnd);

  const TopoDS_Solid aResult    = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, anOffsets);
  const TopoDS_Solid aReference = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, anEnd);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), 44.0 * std::acos(-1.0) + 120.0, 1.0e-8);

  // Each cut must leave zero material. Equal volume alone cannot detect a shift.
  BRepAlgoAPI_Cut anExtra(aResult, aReference);
  BRepAlgoAPI_Cut aMissing(aReference, aResult);
  ASSERT_FALSE(anExtra.HasErrors());
  ASSERT_FALSE(aMissing.HasErrors());
  EXPECT_FALSE(TopExp_Explorer(anExtra.Shape(), TopAbs_SOLID).More());
  EXPECT_FALSE(TopExp_Explorer(aMissing.Shape(), TopAbs_SOLID).More());
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongCrossingPolyline)
{
  const TopoDS_Solid           aBody = BRepPrimAPI_MakeCylinder(1.0, 3.0).Solid();
  NCollection_Sequence<gp_Vec> anOffsets;
  anOffsets.Append(gp_Vec(0.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(8.0, 0.0, 0.0));
  anOffsets.Append(gp_Vec(8.0, 8.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, 8.0, 0.0));
  anOffsets.Append(gp_Vec(4.0, -4.0, 0.0));
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, anOffsets);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // The crossing is interior, all four legs survive, and the loop stays open inside.
  BRepClass3d_SolidClassifier aClassifier(aResult);
  for (const gp_Pnt& aPoint : {gp_Pnt(4.0, 0.0, 1.5),
                               gp_Pnt(2.0, 0.0, 1.5),
                               gp_Pnt(8.0, 4.0, 1.5),
                               gp_Pnt(6.0, 8.0, 1.5),
                               gp_Pnt(4.0, -3.0, 1.5)})
  {
    aClassifier.Perform(aPoint, 1.0e-7);
    EXPECT_EQ(aClassifier.State(), TopAbs_IN);
  }
  aClassifier.Perform(gp_Pnt(6.0, 4.0, 1.5), 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_OUT);

  int          aHorizontalFaces = 0;
  const gp_Dir aVertical(0.0, 0.0, 1.0);
  for (TopExp_Explorer anExplorer(aResult, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    const BRepAdaptor_Surface aSurface(TopoDS::Face(anExplorer.Current()));
    if (aSurface.GetType() == GeomAbs_Plane
        && aSurface.Plane().Axis().Direction().IsParallel(aVertical, 1.0e-12))
    {
      ++aHorizontalFaces;
    }
  }
  EXPECT_EQ(aHorizontalFaces, 2);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, RejectsUnboundedOrInvalidHelicalPaths)
{
  using HelicalTranslation = BRepOffsetAPI_MakeSolidSweep::HelicalTranslation;
  const gp_Ax1       aPathAxis(gp_Pnt(), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(6.0, 0.0, 0.0), aPathAxis.Direction()), 1.0, 2.0)
      .Solid();
  const double aMax       = std::numeric_limits<double>::max();
  const double aNaN       = std::numeric_limits<double>::quiet_NaN();
  const double anInfinity = std::numeric_limits<double>::infinity();
  const gp_Ax1 aDistantAxis(gp_Pnt(aMax, 0.0, 0.0), aPathAxis.Direction());
  for (const HelicalTranslation& aMotion : {HelicalTranslation{aPathAxis, aMax, 5.0},
                                            HelicalTranslation{aPathAxis, -aMax, 5.0},
                                            HelicalTranslation{aPathAxis, 1.0e9, 5.0},
                                            HelicalTranslation{aPathAxis, aNaN, 5.0},
                                            HelicalTranslation{aPathAxis, 1.0, aMax},
                                            HelicalTranslation{aPathAxis, 1.0, anInfinity},
                                            HelicalTranslation{aPathAxis, 1.0, 5.0, 0.0},
                                            HelicalTranslation{aPathAxis, 1.0, 5.0, aNaN},
                                            HelicalTranslation{aDistantAxis, 1.0, 5.0}})
  {
    EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion), Standard_ConstructionError);
  }
  // This tilted path stays within the turn limit but exceeds the number of
  // allowed spans after adding the axial-velocity sign changes.
  const TopoDS_Solid aTilted =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(6.0, 0.0, 0.0), gp_Dir(0.6, 0.0, 0.8)), 1.0, 2.0)
      .Solid();
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(
                 aTilted,
                 HelicalTranslation{aPathAxis, 130.0 * std::acos(-1.0), 1.0}),
               Standard_ConstructionError);
  EXPECT_THROW(
    BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, HelicalTranslation{aPathAxis, 0.6, 5.0, 1.0e-25}),
    Standard_ConstructionError);
  EXPECT_TRUE(BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, HelicalTranslation{aPathAxis, 0.0, 5.0})
                .IsEqual(aBody));
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CoaxialHelixMatchesStraightTranslation)
{
  const gp_Ax1       aPathAxis(gp_Pnt(), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody = BRepPrimAPI_MakeCylinder(1.0, 2.0).Solid();
  const double       aTurn = 2.0 * std::acos(-1.0);
  const BRepOffsetAPI_MakeSolidSweep::HelicalTranslation aMotion{aPathAxis, -aTurn, -3.0};
  const TopoDS_Solid aHelix = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  const TopoDS_Solid aLine  = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, gp_Vec(0.0, 0.0, -3.0));
  ASSERT_TRUE(BRepCheck_Analyzer(aHelix).IsValid());
  EXPECT_NEAR(volume(aHelix), volume(aLine), 1.0e-9);
  BRepClass3d_SolidClassifier aClassifier(aHelix, gp_Pnt(0.0, 0.0, -2.5), 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_IN);
  aClassifier.Perform(gp_Pnt(0.0, 0.0, 3.0), 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_OUT);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, HelixSupportsDownstreamCut)
{
  const gp_Ax1       aPathAxis(gp_Pnt(), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(6.0, 0.0, 0.0), aPathAxis.Direction()), 1.0, 3.0)
      .Solid();
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::HelicalTranslation{aPathAxis, 1.3, 12.0});
  const TopoDS_Solid aTool = BRepPrimAPI_MakeBox(gp_Pnt(5.8, -0.4, -0.5), 0.4, 0.3, 1.0).Solid();
  NCollection_List<TopoDS_Shape> anArguments;
  anArguments.Append(aResult);
  NCollection_List<TopoDS_Shape> aTools;
  aTools.Append(aTool);
  BRepAlgoAPI_Cut aCut;
  aCut.SetNonDestructive(true);
  aCut.SetArguments(anArguments);
  aCut.SetTools(aTools);
  aCut.Build();
  ASSERT_TRUE(aCut.IsDone());
  ASSERT_FALSE(aCut.HasErrors());
  ASSERT_TRUE(BRepCheck_Analyzer(aCut.Shape()).IsValid());
  TopExp_Explorer aSolid(aCut.Shape(), TopAbs_SOLID);
  ASSERT_TRUE(aSolid.More());
  aSolid.Next();
  EXPECT_FALSE(aSolid.More());
  // The tool crosses the starting cap, removing half the box.
  EXPECT_NEAR(volume(aResult) - volume(aCut.Shape()), 0.4 * 0.3 * 0.5, 1.0e-6);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, TiltedCylinderAlongHelix)
{
  const double       aPi   = std::acos(-1.0);
  const double       aTilt = 25.0 * aPi / 180.0;
  const gp_Dir       aBodyAxis(std::sin(aTilt), 0.0, std::cos(aTilt));
  const gp_Ax1       aPathAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(8.0, 0.0, 0.0), aBodyAxis), 2.0, 3.0).Solid();

  const TopoDS_Solid aHalfTurn = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::HelicalTranslation{aPathAxis, aPi, 16.0});
  ASSERT_FALSE(aHalfTurn.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aHalfTurn).IsValid());
  GProp_GProps aHalfTurnProperties;
  BRepGProp::VolumeProperties(aHalfTurn, aHalfTurnProperties);
  EXPECT_NEAR(aHalfTurnProperties.Mass(), 386.521, 0.01); // Standalone prototype baseline.

  const TopoDS_Solid aLongSweep = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::HelicalTranslation{aPathAxis, 2.5 * aPi, 16.0});
  ASSERT_FALSE(aLongSweep.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aLongSweep).IsValid());
  GProp_GProps aLongSweepProperties;
  BRepGProp::VolumeProperties(aLongSweep, aLongSweepProperties);
  EXPECT_GT(aLongSweepProperties.Mass(), 2.0 * aHalfTurnProperties.Mass());

  // The center at 405 degrees lies beyond the first turn.
  const double                aStation = 2.25 * aPi;
  const gp_Pnt                aBase(8.0 * std::cos(aStation), 8.0 * std::sin(aStation), 18.0);
  const gp_Pnt                aCenter = aBase.Translated(1.5 * gp_Vec(aBodyAxis));
  BRepClass3d_SolidClassifier aClassifier(aLongSweep, aCenter, 1.0e-7);
  EXPECT_EQ(aClassifier.State(), TopAbs_IN);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, UprightNonOverlappingHelixUsesOneSpan)
{
  const double       aPi = std::acos(-1.0);
  const gp_Ax1       aPathAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(8.0, 0.0, 0.0), aPathAxis.Direction()), 2.0, 3.0)
      .Solid();
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::HelicalTranslation{aPathAxis, 2.5 * aPi, 16.0});
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  int aFaceCount = 0;
  for (TopExp_Explorer aFace(aResult, TopAbs_FACE); aFace.More(); aFace.Next())
  {
    ++aFaceCount;
  }
  EXPECT_EQ(aFaceCount, 10); // Six envelope patches and four endpoint faces.

  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties, 1.0e-9);
  EXPECT_NEAR(aProperties.Mass(), 332.0 * aPi, 0.002);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, OverlappingHelixHasNoHalfTurnSection)
{
  const double       aPi = std::acos(-1.0);
  const gp_Ax1       aPathAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(8.0, 0.0, 0.0), aPathAxis.Direction()), 2.0, 3.0)
      .Solid();
  const TopoDS_Solid aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::HelicalTranslation{aPathAxis, 2.5 * aPi, 2.0});
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  bool hasInnerWall = false;
  bool hasOuterWall = false;
  for (TopExp_Explorer aFace(aResult, TopAbs_FACE); aFace.More(); aFace.Next())
  {
    const BRepAdaptor_Surface aSurface(TopoDS::Face(aFace.Current()));
    if (aSurface.GetType() == GeomAbs_Cylinder)
    {
      const double aRadius = aSurface.Cylinder().Radius();
      hasInnerWall         = hasInnerWall || std::abs(aRadius - 6.0) < 1.0e-7;
      hasOuterWall         = hasOuterWall || std::abs(aRadius - 10.0) < 1.0e-7;
    }
  }
  EXPECT_TRUE(hasInnerWall);
  EXPECT_TRUE(hasOuterWall);

  // At the old artificial half-turn cut, both cap rings were on the left.
  for (TopExp_Explorer anEdge(aResult, TopAbs_EDGE); anEdge.More(); anEdge.Next())
  {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anEdge.Current()));
    const double            aFirst  = aCurve.FirstParameter();
    const double            aLength = aCurve.LastParameter() - aFirst;
    for (const double aLevel : {1.0, 4.0})
    {
      bool isSection = true;
      for (const double aFraction : {0.25, 0.5, 0.75})
      {
        const gp_Pnt aPoint = aCurve.Value(aFirst + aFraction * aLength);
        isSection = isSection && aPoint.X() < -5.5 && std::abs(aPoint.Z() - aLevel) < 1.0e-6;
      }
      EXPECT_FALSE(isSection);
    }
  }
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CircularPathCanBeReversed)
{
  using CircularTranslation = BRepOffsetAPI_MakeSolidSweep::CircularTranslation;
  const gp_Ax1       aPathAxis(gp_Pnt(), gp_Dir(0.0, 0.0, 1.0));
  const double       aQuarterTurn = 0.5 * std::acos(-1.0);
  const TopoDS_Solid aStart =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(6.0, 0.0, 0.0), aPathAxis.Direction()), 1.0, 2.0)
      .Solid();
  const TopoDS_Solid anEnd =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 6.0, 0.0), aPathAxis.Direction()), 1.0, 2.0)
      .Solid();
  const TopoDS_Solid aForward =
    BRepOffsetAPI_MakeSolidSweep::Sweep(aStart, CircularTranslation{aPathAxis, aQuarterTurn});
  const TopoDS_Solid aBackward =
    BRepOffsetAPI_MakeSolidSweep::Sweep(anEnd, CircularTranslation{aPathAxis, -aQuarterTurn});
  ASSERT_TRUE(BRepCheck_Analyzer(aForward).IsValid());
  ASSERT_TRUE(BRepCheck_Analyzer(aBackward).IsValid());
  EXPECT_NEAR(volume(aForward), volume(aBackward), 1.0e-8);
  BRepClass3d_SolidClassifier aForwardClassifier(aForward);
  BRepClass3d_SolidClassifier aBackwardClassifier(aBackward);
  for (const gp_Pnt& aPoint : {gp_Pnt(6.0, 0.0, 1.0),
                               gp_Pnt(0.0, 6.0, 1.0),
                               gp_Pnt(4.0, 4.0, 1.0),
                               gp_Pnt(2.0, 2.0, 1.0),
                               gp_Pnt(-4.0, 4.0, 1.0)})
  {
    aForwardClassifier.Perform(aPoint, 1.0e-7);
    aBackwardClassifier.Perform(aPoint, 1.0e-7);
    EXPECT_EQ(aForwardClassifier.State(), aBackwardClassifier.State());
  }
  EXPECT_TRUE(BRepOffsetAPI_MakeSolidSweep::Sweep(aStart, CircularTranslation{aPathAxis, 0.0})
                .IsEqual(aStart));
  EXPECT_THROW(
    BRepOffsetAPI_MakeSolidSweep::Sweep(aStart, CircularTranslation{aPathAxis, 3.0 * aQuarterTurn}),
    Standard_ConstructionError);
  const gp_Ax1 aSkewAxis(gp_Pnt(), gp_Dir(1.0, 0.0, 0.0));
  EXPECT_THROW(
    BRepOffsetAPI_MakeSolidSweep::Sweep(aStart, CircularTranslation{aSkewAxis, aQuarterTurn}),
    Standard_ConstructionError);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongQuarterCircle)
{
  const double       aRadius     = 2.0;
  const double       aHeight     = 3.0;
  const double       aPathRadius = 8.0;
  const double       aPi         = std::acos(-1.0);
  const double       anAngle     = aPi / 2.0;
  const gp_Ax2       aFrame(gp_Pnt(aPathRadius, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Solid aBody = BRepPrimAPI_MakeCylinder(aFrame, aRadius, aHeight).Solid();
  const gp_Ax1       aPathAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
  const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
    aBody,
    BRepOffsetAPI_MakeSolidSweep::CircularTranslation{aPathAxis, anAngle});

  ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  // The footprint is an annular sector and two semicircular end caps.
  const double aVolume =
    aHeight * (2.0 * aRadius * aPathRadius * anAngle + aPi * aRadius * aRadius);
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(aResult, aProperties);
  EXPECT_NEAR(aProperties.Mass(), aVolume, 1.0e-8);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CylinderAlongTightSemicircle)
{
  const double aRadius = 2.0;
  const double aHeight = 3.0;
  const double aPi     = std::acos(-1.0);
  const gp_Ax1 aPathAxis(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));

  for (const double aPathRadius : {1.0, 2.0})
  {
    SCOPED_TRACE(aPathRadius);
    const gp_Ax2       aFrame(gp_Pnt(aPathRadius, 0.0, 0.0), aPathAxis.Direction());
    const TopoDS_Solid aBody   = BRepPrimAPI_MakeCylinder(aFrame, aRadius, aHeight).Solid();
    const TopoDS_Shape aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(
      aBody,
      BRepOffsetAPI_MakeSolidSweep::CircularTranslation{aPathAxis, aPi});

    ASSERT_EQ(aResult.ShapeType(), TopAbs_SOLID);
    ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

    // Above the X axis the footprint is a half disk. Below it, it is
    // half the union of the endpoint disks, including their lens overlap.
    const double anOuterRadius = aPathRadius + aRadius;
    const double aDiskOverlap =
      2.0 * aRadius * aRadius * std::acos(aPathRadius / aRadius)
      - 2.0 * aPathRadius * std::sqrt(aRadius * aRadius - aPathRadius * aPathRadius);
    const double anArea =
      0.5 * (aPi * anOuterRadius * anOuterRadius + 2.0 * aPi * aRadius * aRadius - aDiskOverlap);
    GProp_GProps aProperties;
    BRepGProp::VolumeProperties(aResult, aProperties);
    EXPECT_NEAR(aProperties.Mass(), anArea * aHeight, 1.0e-8);
  }
}

namespace
{
void checkRevolvingBox(double theRadialDrift)
{
  const TopoDS_Solid aBox    = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 2.0, 0.0), 1.0, 1.0, 1.0).Solid();
  constexpr double   aLength = 1.4;
  constexpr double   aRate   = 0.32;
  constexpr double   aSlope  = 0.10;
  const BRepOffsetAPI_MakeSolidSweep::RevolvingMotion aMotion{gp::OX(),
                                                              gp_Vec(1.0, theRadialDrift, -0.05),
                                                              aRate,
                                                              aSlope,
                                                              aLength,
                                                              1e-5};
  const auto aSweep = BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, aMotion);
  ASSERT_TRUE(BRepCheck_Analyzer(aSweep).IsValid());
  EXPECT_TRUE(BRepAlgoAPI_Check(aSweep, false, true).IsValid());
  BRepAlgoAPI_Common anInitialCommon(aBox, aSweep);
  ASSERT_TRUE(anInitialCommon.IsDone());
  EXPECT_NEAR(volume(anInitialCommon.Shape()), volume(aBox), 1.0e-6);
  BRepClass3d_SolidClassifier aClassifier(aSweep);
  int                         anInside = 0, anOutside = 0;
  for (double anX : {0.19, 0.6, 1.2, 1.65, 2.2})
  {
    for (double aY : {1.7, 2.26, 2.53, 2.89, 3.26, 3.5})
    {
      for (double aZ : {-0.2, 0.32, 0.82, 1.27, 1.81, 2.1})
      {
        const gp_Pnt aPoint(anX, aY, aZ);
        double       aDistance = 10.0;
        for (int aStationIndex = 0; aStationIndex <= 1024; ++aStationIndex)
        {
          const double aT     = aLength * aStationIndex / 1024.0;
          const double aPhase = (aRate / aSlope) * std::log(1.0 + aSlope * aT);
          const double aYLocal =
            aY * std::cos(aPhase) + aZ * std::sin(aPhase) - theRadialDrift * aT;
          const double aZLocal  = aZ * std::cos(aPhase) - aY * std::sin(aPhase) + 0.05 * aT;
          const double anXLocal = anX - aT;
          aDistance             = std::min(
            aDistance,
            std::max(
              {-anXLocal, anXLocal - 1.0, 2.0 - aYLocal, aYLocal - 3.0, -aZLocal, aZLocal - 1.0}));
        }
        // Discard samples within the maximum change between adjacent poses.
        if (std::abs(aDistance) < 0.003)
        {
          continue;
        }
        aClassifier.Perform(aPoint, 1e-6);
        if (aDistance < 0.0)
        {
          ++anInside;
          EXPECT_EQ(aClassifier.State(), TopAbs_IN) << anX << ", " << aY << ", " << aZ;
        }
        else
        {
          ++anOutside;
          EXPECT_EQ(aClassifier.State(), TopAbs_OUT);
        }
      }
    }
  }
  EXPECT_GT(anInside, 20);
  EXPECT_GT(anOutside, 20);
}
} // namespace

TEST(BRepOffsetAPI_MakeSolidSweepTest, RevolvingBoxWithRadialDrift)
{
  checkRevolvingBox(0.50);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, RevolvingBoxTrimsBuriedContactFold)
{
  checkRevolvingBox(0.18);
}

namespace
{
void checkCurvedRigidSweep(bool theRotates)
{
  const TopoDS_Solid                              aBox = BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Solid();
  constexpr double                                aLength = 1.4;
  const BRepOffsetAPI_MakeSolidSweep::RigidMotion aMotion{
    [=](double theStation) {
      const double aT     = theStation - 2.0;
      const double aPitch = theRotates ? 0.04 * aT * aT : 0.0;
      const double aYaw   = theRotates ? 0.1 * aT : 0.0;
      gp_Trsf      aPitchRotation, aYawRotation, aTranslation;
      aPitchRotation.SetRotation(gp::OY(), aPitch);
      aYawRotation.SetRotation(gp::OZ(), aYaw);
      aTranslation.SetTranslation(gp_Vec(1.3 * aT - 0.3,
                                         0.45 * aT + 0.05 * aT * aT + 0.16,
                                         0.38 * aT + 0.10 * aT * aT + 0.1));
      const gp_Vec anAngular =
        theRotates ? gp_Vec(-0.08 * aT * std::sin(aYaw), 0.08 * aT * std::cos(aYaw), 0.1)
                   : gp_Vec();
      return BRepOffsetAPI_MakeSolidSweep::RigidPose{aTranslation * aYawRotation * aPitchRotation,
                                                     anAngular,
                                                     gp_Vec(1.3, 0.45 + 0.1 * aT, 0.38 + 0.2 * aT)};
    },
    2.0,
    2.0 + aLength,
    1e-5};
  const auto aSweep = BRepOffsetAPI_MakeSolidSweep::Sweep(aBox, aMotion);
  ASSERT_TRUE(BRepCheck_Analyzer(aSweep).IsValid());
  for (TopExp_Explorer anIt(aSweep, TopAbs_SHELL); anIt.More(); anIt.Next())
  {
    EXPECT_TRUE(BRep_Tool::IsClosed(anIt.Current()));
  }

  BRepClass3d_SolidClassifier aClassifier(aSweep);
  int                         anInside = 0, anOutside = 0;
  for (double anX : {-0.4, 0.12, 0.51, 0.87, 1.27, 1.76, 2.11, 2.3})
  {
    for (double aY : {0.17, 0.41, 0.72, 1.13, 1.56, 1.82})
    {
      for (double aZ : {0.12, 0.37, 0.81, 1.06, 1.42, 1.84})
      {
        double aDistance = 10.0;
        for (int aStationIndex = 0; aStationIndex <= 1024; ++aStationIndex)
        {
          const double aT       = aLength * aStationIndex / 1024.0;
          const double aYaw     = theRotates ? 0.1 * aT : 0.0;
          const double aPitch   = theRotates ? 0.04 * aT * aT : 0.0;
          const double aDx      = anX - (1.3 * aT - 0.3);
          const double aDy      = aY - (0.45 * aT + 0.05 * aT * aT + 0.16);
          const double aDz      = aZ - (0.38 * aT + 0.10 * aT * aT + 0.1);
          const double aTurnedX = std::cos(aYaw) * aDx + std::sin(aYaw) * aDy;
          const double aLocalX  = std::cos(aPitch) * aTurnedX - std::sin(aPitch) * aDz;
          const double aLocalY  = std::cos(aYaw) * aDy - std::sin(aYaw) * aDx;
          const double aLocalZ  = std::sin(aPitch) * aTurnedX + std::cos(aPitch) * aDz;
          aDistance             = std::min(
            aDistance,
            std::max({-aLocalX, aLocalX - 1.0, -aLocalY, aLocalY - 1.0, -aLocalZ, aLocalZ - 1.0}));
        }
        // Exclude points within the change possible between two sampled poses.
        if (std::abs(aDistance) < 0.004)
        {
          continue;
        }
        aClassifier.Perform(gp_Pnt(anX, aY, aZ), 1e-6);
        anInside += aDistance < 0.0;
        anOutside += aDistance > 0.0;
        EXPECT_EQ(aClassifier.State(), aDistance < 0.0 ? TopAbs_IN : TopAbs_OUT)
          << anX << ", " << aY << ", " << aZ;
      }
    }
  }
  EXPECT_GT(anInside, 20);
  EXPECT_GT(anOutside, 20);
}
} // namespace

TEST(BRepOffsetAPI_MakeSolidSweepTest, CurvedTranslationWithFixedOrientation)
{
  checkCurvedRigidSweep(false);
}

TEST(BRepOffsetAPI_MakeSolidSweepTest, CurvedMotionWithChangingRotationAxis)
{
  checkCurvedRigidSweep(true);
}
