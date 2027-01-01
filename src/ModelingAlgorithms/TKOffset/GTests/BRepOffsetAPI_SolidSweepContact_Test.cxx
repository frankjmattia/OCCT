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

#include <BOPAlgo_CheckerSI.hxx>
#include <BOPDS_DS.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepOffsetAPI_MakeSolidSweep.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Message_ProgressScope.hxx>
#include <NCollection_List.hxx>
#include <Standard_ConstructionError.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Torus.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <string_view>

namespace
{
using RigidMotion = BRepOffsetAPI_MakeSolidSweep::RigidMotion;
using RigidPose   = BRepOffsetAPI_MakeSolidSweep::RigidPose;

RigidPose translatingPose(double theStation)
{
  const gp_Vec aVelocity(1.0, 0.4, 0.2);
  gp_Trsf      aPlacement;
  aPlacement.SetTranslation(theStation * aVelocity);
  return {aPlacement, gp_Vec(), aVelocity};
}

double solidVolume(const TopoDS_Shape& theShape)
{
  GProp_GProps aProperties;
  BRepGProp::VolumeProperties(theShape, aProperties, 1.0e-9);
  return aProperties.Mass();
}

TopoDS_Solid makeRoundedCylinder(const gp_Ax2& theFrame,
                                 double        theCrestRadius,
                                 double        theWidth,
                                 double        theCorner)
{
  const double aPi     = std::acos(-1.0);
  const double aRadius = theCrestRadius - theCorner;
  const gp_Vec anAxis(theFrame.Direction());
  const auto aLocation = [&](double theZ) { return theFrame.Location().Translated(theZ * anAxis); };
  const auto anAxes    = [&](double theZ) {
    return gp_Ax3(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
  };

  BRepBuilderAPI_Sewing aSewing(1.0e-6);
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theCorner), aRadius, theCorner),
                                      0.0,
                                      2.0 * aPi,
                                      -0.5 * aPi,
                                      0.0)
                .Face());
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theWidth - theCorner), aRadius, theCorner),
                                      0.0,
                                      2.0 * aPi,
                                      0.0,
                                      0.5 * aPi)
                .Face());
  const double      aLength = theWidth - 2.0 * theCorner;
  const gp_Cylinder aCylinder(anAxes(theCorner), theCrestRadius);
  aSewing.Add(BRepBuilderAPI_MakeFace(aCylinder, 0.0, 2.0 * aPi, 0.0, aLength).Face());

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

} // namespace

TEST(BRepOffsetAPI_SolidSweepContactTest, RejectsInvalidRigidMotion)
{
  const auto   aBody      = BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Solid();
  const double aNaN       = std::numeric_limits<double>::quiet_NaN();
  const double anInfinity = std::numeric_limits<double>::infinity();
  const auto   aSweep     = [&](const RigidMotion& theMotion) {
    return BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, theMotion);
  };

  EXPECT_THROW(aSweep(RigidMotion{}), Standard_ConstructionError);
  EXPECT_THROW(aSweep({translatingPose, 1.0, 0.0}), Standard_ConstructionError);
  EXPECT_THROW(aSweep({translatingPose, 0.0, anInfinity}), Standard_ConstructionError);
  EXPECT_THROW(aSweep({translatingPose, 0.0, 1.0, aNaN}), Standard_ConstructionError);
  EXPECT_THROW(aSweep({[](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.Placement.SetMirror(gp_Pnt());
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.Placement.SetScale(gp_Pnt(), 2.0);
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[=](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.Placement.SetScale(gp_Pnt(), aNaN);
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[=](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.Placement.SetRotation(gp::OZ(), aNaN);
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[=](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.Placement.SetTranslationPart(gp_Vec(0.0, aNaN, 0.0));
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[=](double theStation) {
                 auto aPose = translatingPose(theStation);
                 aPose.OriginVelocity.SetX(anInfinity);
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[=](double theStation) {
                 auto aPose = translatingPose(theStation);
                 if (theStation == 0.5)
                 {
                   aPose.AngularVelocity.SetZ(aNaN);
                 }
                 return aPose;
               }}),
               Standard_ConstructionError);
  EXPECT_THROW(aSweep({[](double theStation) {
                 auto aPose = translatingPose(theStation);
                 if (theStation == 0.5)
                 {
                   aPose.OriginVelocity = gp_Vec();
                 }
                 return aPose;
               }}),
               Standard_ConstructionError);
}

TEST(BRepOffsetAPI_SolidSweepContactTest, TranslatedAndRotatedInitialPlacement)
{
  const auto   aBody = BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Solid();
  const gp_Vec aTravel(1.0, 0.4, 0.2);
  gp_Trsf      aStart;
  aStart.SetRotation(gp::OZ(), 0.3);
  aStart.SetTranslationPart(gp_Vec(2.0, -0.5, 0.8));

  const RigidMotion aMotion{
    [&](double theStation) {
      const auto aPose = translatingPose(theStation - 2.5);
      return RigidPose{aStart * aPose.Placement, gp_Vec(), aTravel.Transformed(aStart)};
    },
    2.5,
    3.5,
    1.0e-5};
  const auto aResult = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  ASSERT_FALSE(aResult.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
  const auto aReference = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aTravel);
  EXPECT_NEAR(solidVolume(aResult), solidVolume(aReference), 1.0e-7);

  BRepClass3d_SolidClassifier aReferenceClassifier(aReference);
  BRepClass3d_SolidClassifier aResultClassifier(aResult);
  for (const auto& aProbe : {gp_Pnt(0.1, 0.9, 0.9),
                             gp_Pnt(1.6, 0.7, 0.5),
                             gp_Pnt(1.9, 0.2, 0.7),
                             gp_Pnt(-0.2, 0.2, 0.2)})
  {
    aReferenceClassifier.Perform(aProbe, 1.0e-7);
    aResultClassifier.Perform(aProbe.Transformed(aStart), 1.0e-7);
    EXPECT_EQ(aReferenceClassifier.State(), aResultClassifier.State());
  }
}

TEST(BRepOffsetAPI_SolidSweepContactTest, RejectsChangingContactLoop)
{
  const auto        aBody = BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Solid();
  const RigidMotion aMotion{[](double theStation) {
    auto aPose = translatingPose(theStation);
    aPose.Placement.SetTranslationPart(
      gp_Vec(theStation, 0.4 * theStation, theStation * (1.0 - theStation)));
    aPose.OriginVelocity = gp_Vec(1.0, 0.4, 1.0 - 2.0 * theStation);
    return aPose;
  }};
  EXPECT_THROW(BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion), Standard_ConstructionError);
}

TEST(BRepOffsetAPI_SolidSweepContactTest, RevolvingAndRigidMotionAgree)
{
  const auto       aBody = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 2.0, 0.0), 1.0, 1.0, 1.0).Solid();
  constexpr double aRate = 0.32, aSlope = 0.10, aLength = 1.4;
  const gp_Vec     aDrift(1.0, 0.50, -0.05);
  const BRepOffsetAPI_MakeSolidSweep::RevolvingMotion aRevolvingMotion{gp::OX(),
                                                                       aDrift,
                                                                       aRate,
                                                                       aSlope,
                                                                       aLength,
                                                                       1.0e-5};
  const RigidMotion                                   aRigidMotion{
    [&](double theStation) {
      const double aPhase = aRate * std::log1p(aSlope * theStation) / aSlope;
      const gp_Vec anAngular(aRate / (1.0 + aSlope * theStation), 0.0, 0.0);
      gp_Trsf      aRotation, aTranslation;
      aRotation.SetRotation(gp::OX(), aPhase);
      aTranslation.SetTranslation(theStation * aDrift);
      const auto   aPlacement = aRotation * aTranslation;
      const gp_Vec aVelocity =
        anAngular.Crossed(gp_Vec(aPlacement.TranslationPart())) + aDrift.Transformed(aRotation);
      return RigidPose{aPlacement, anAngular, aVelocity};
    },
    0.0,
    aLength,
    1.0e-5};
  const auto aRevolving = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aRevolvingMotion);
  const auto aRigid     = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aRigidMotion);
  ASSERT_FALSE(aRevolving.IsNull());
  ASSERT_FALSE(aRigid.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aRevolving).IsValid());
  ASSERT_TRUE(BRepCheck_Analyzer(aRigid).IsValid());
  EXPECT_NEAR(solidVolume(aRevolving), solidVolume(aRigid), 1.0e-6);

  BRepClass3d_SolidClassifier aRevolvingClassifier(aRevolving);
  BRepClass3d_SolidClassifier aRigidClassifier(aRigid);
  for (const auto& aProbe : {gp_Pnt(0.1, 2.1, 0.9),
                             gp_Pnt(1.2, 2.6, 1.1),
                             gp_Pnt(0.4, 3.5, 0.1),
                             gp_Pnt(-0.2, 2.2, 0.2)})
  {
    aRevolvingClassifier.Perform(aProbe, 1.0e-7);
    aRigidClassifier.Perform(aProbe, 1.0e-7);
    EXPECT_EQ(aRevolvingClassifier.State(), aRigidClassifier.State());
  }
}

namespace
{
void checkSweepSelfInterference(const TopoDS_Solid& theSweep)
{
  NCollection_List<TopoDS_Shape> anArguments;
  anArguments.Append(theSweep);
  BOPAlgo_CheckerSI aChecker;
  aChecker.SetArguments(anArguments);
  aChecker.SetNonDestructive(true);
  aChecker.SetLevelOfCheck(5);
  aChecker.Perform();
  ASSERT_FALSE(aChecker.HasErrors());
  ASSERT_NE(aChecker.PDS(), nullptr);
  const BOPDS_DS& aData = aChecker.DS();
  for (const BOPDS_Pair& aPair : aData.Interferences())
  {
    int aFirst, aSecond;
    aPair.Indices(aFirst, aSecond);
    EXPECT_TRUE(aData.IsNewShape(aFirst) || aData.IsNewShape(aSecond))
      << "Interference between sweep subshapes " << aFirst << " and " << aSecond;
  }
}

void checkRoundedCut(double        theScale,
                     double        theBoxY,
                     bool          theRepeat,
                     const gp_Vec& theOffset = gp_Vec())
{
  const double aPi = std::acos(-1.0);
  const gp_Ax2 aFrame(gp_Pnt(0.0, theScale, 0.0).Translated(theOffset), gp::DZ(), gp::DX());
  const auto   aBody = makeRoundedCylinder(aFrame, 0.5 * theScale, 0.4 * theScale, 0.05 * theScale);
  ASSERT_FALSE(aBody.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());

  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{
    gp_Ax1(gp::Origin().Translated(theOffset), gp::DX()),
    aPi / 6.0,
    4.0 * theScale,
    1.0e-4 * theScale};
  const TopoDS_Solid aSweep = BRepOffsetAPI_MakeSolidSweep::Sweep(aBody, aMotion);
  ASSERT_FALSE(aSweep.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aSweep).IsValid());
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
  checkSweepSelfInterference(aSweep);
  const TopoDS_Solid aBox =
    BRepPrimAPI_MakeBox(
      gp_Pnt(-0.2 * theScale, theBoxY * theScale, -0.1 * theScale).Translated(theOffset),
      0.8 * theScale,
      0.7 * theScale,
      1.2 * theScale)
      .Solid();

  double    aRetainedVolume = 0.0;
  const int aRuns           = theRepeat ? 3 : 1;
  for (int aRun = 0; aRun < aRuns; ++aRun)
  {
    SCOPED_TRACE(aRun);
    NCollection_List<TopoDS_Shape> anArguments, aTools;
    anArguments.Append(aBox);
    aTools.Append(aSweep);
    BRepAlgoAPI_Cut aCut;
    aCut.SetArguments(anArguments);
    aCut.SetTools(aTools);
    aCut.SetNonDestructive(aRun < 2);
    aCut.Build();
    ASSERT_FALSE(aCut.HasErrors());
    ASSERT_FALSE(aCut.Shape().IsNull());
    ASSERT_TRUE(BRepCheck_Analyzer(aCut.Shape()).IsValid());
    ASSERT_TRUE(BRepCheck_Analyzer(aBox).IsValid());
    ASSERT_TRUE(BRepCheck_Analyzer(aSweep).IsValid());
    ASSERT_TRUE(TopExp_Explorer(aCut.Shape(), TopAbs_SOLID).More());
    if (aCut.Shape().ShapeType() == TopAbs_COMPOUND)
    {
      for (TopoDS_Iterator anIt(aCut.Shape()); anIt.More(); anIt.Next())
      {
        EXPECT_EQ(anIt.Value().ShapeType(), TopAbs_SOLID);
      }
    }
    const double aVolume = solidVolume(aCut.Shape());
    EXPECT_GT(aVolume, 0.0);
    EXPECT_LT(aVolume, solidVolume(aBox));
    if (aRun != 0)
    {
      EXPECT_NEAR(aVolume, aRetainedVolume, 1.0e-6 * theScale * theScale * theScale);
      continue;
    }
    aRetainedVolume = aVolume;
    BRepClass3d_SolidClassifier aClassifier(aCut.Shape());

    // Classify away from the tolerance band using the analytic rounded
    // profile in every sampled inverse screw placement.
    constexpr int                     aStations = 512;
    std::array<double, aStations + 1> aCos, aSin, anAdvance;
    for (int anIndex = 0; anIndex <= aStations; ++anIndex)
    {
      const double aPhase = aMotion.Angle * anIndex / aStations;
      aCos[anIndex]       = std::cos(aPhase);
      aSin[anIndex]       = std::sin(aPhase);
      anAdvance[anIndex]  = 4.0 * aPhase / (2.0 * aPi);
    }
    int aMaterial = 0;
    int aVoid     = 0;
    for (double anX : {-0.183, -0.124, -0.035, 0.062, 0.16, 0.25, 0.34, 0.43, 0.52, 0.586})
    {
      for (double aYFromBox : {0.025, 0.098, 0.203, 0.277, 0.384, 0.479, 0.582, 0.675})
      {
        const double aY = theBoxY + aYFromBox;
        for (double aZ : {-0.075,
                          0.025,
                          0.168,
                          0.244,
                          0.315,
                          0.381,
                          0.455,
                          0.534,
                          0.618,
                          0.734,
                          0.836,
                          0.891,
                          0.969,
                          1.078})
        {
          double aClearance = 1.0;
          for (int anIndex = 0; anIndex <= aStations; ++anIndex)
          {
            const double aLocalY       = aY * aCos[anIndex] + aZ * aSin[anIndex] - 1.0;
            const double aLocalZ       = aZ * aCos[anIndex] - aY * aSin[anIndex];
            const double aRadial       = std::hypot(anX - anAdvance[anIndex], aLocalY);
            const double aRadialOffset = std::max(0.0, aRadial - 0.45);
            const double anAxialOffset = std::max({0.0, 0.05 - aLocalZ, aLocalZ - 0.35});
            aClearance = std::min(aClearance, std::hypot(aRadialOffset, anAxialOffset) - 0.05);
          }
          if (std::abs(aClearance) < 0.004)
          {
            continue;
          }

          const bool hasMaterial = aClearance > 0.0;
          aMaterial += hasMaterial ? 1 : 0;
          aVoid += hasMaterial ? 0 : 1;
          aClassifier.Perform(
            gp_Pnt(anX * theScale, aY * theScale, aZ * theScale).Translated(theOffset),
            1.0e-7);
          EXPECT_EQ(aClassifier.State(), hasMaterial ? TopAbs_IN : TopAbs_OUT)
            << anX << ", " << aY << ", " << aZ;
        }
      }
    }
    EXPECT_GT(aMaterial, 100);
    EXPECT_GT(aVoid, 100);
  }
}
} // namespace

TEST(BRepOffsetAPI_SolidSweepContactTest, RoundedScrewCut)
{
  checkRoundedCut(1.0, 0.7, true);
}

TEST(BRepOffsetAPI_SolidSweepContactTest, RoundedScrewCutPerturbationAndScale)
{
  checkRoundedCut(1.0, 0.701, false);
  checkRoundedCut(2.0, 0.7, false);
}

TEST(BRepOffsetAPI_SolidSweepContactTest, RoundedScrewCutTranslatedAndScaled)
{
  checkRoundedCut(1.7, 0.7, false, gp_Vec(0.2, -0.3, 0.4));
}

TEST(BRepOffsetAPI_SolidSweepContactTest, GeneralScrewBuildCanBeCancelledAndRetried)
{
  class CancelOnProgress : public Message_ProgressIndicator
  {
  protected:
    bool UserBreak() override { return myCancel.load(); }

    void Show(const Message_ProgressScope&, bool) override
    {
      if (GetPosition() > 0.0 && GetPosition() < 1.0)
      {
        myCancel.store(true);
      }
    }

  private:
    std::atomic_bool myCancel{false};
  };

  const gp_Ax2       aFrame(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = BRepPrimAPI_MakeCylinder(aFrame, 0.5, 0.4).Solid();
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{gp::OX(),
                                                          std::acos(-1.0) / 6.0,
                                                          4.0,
                                                          1.0e-4};
  BRepOffsetAPI_MakeSolidSweep                    aBuilder(aBody, aMotion);
  const occ::handle<CancelOnProgress>             aProgress = new CancelOnProgress;
  aBuilder.Build(aProgress->Start());
  EXPECT_FALSE(aBuilder.IsDone());

  aBuilder.Build();
  ASSERT_TRUE(aBuilder.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aBuilder.Solid()).IsValid());
  EXPECT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
}

namespace
{
struct CancellationStage
{
  const char* Name;
  const char* Ancestor;
};

class CancelInSweepStage : public Message_ProgressIndicator
{
public:
  explicit CancelInSweepStage(const CancellationStage& theStage)
      : myStage(theStage)
  {
  }

  bool WasReached() const { return myCancel.load(); }

protected:
  bool UserBreak() override { return myCancel.load(); }

  void Show(const Message_ProgressScope& theScope, bool) override
  {
    // Only arm cancellation after work has advanced inside the requested stage.
    // A scope's closing report alone would not exercise cancellation in that stage.
    for (const Message_ProgressScope* aScope = &theScope; aScope != nullptr;
         aScope                              = aScope->Parent())
    {
      if (aScope->Name() == nullptr || std::string_view(aScope->Name()) != myStage.Name
          || aScope->Value() <= 0.0 || aScope->Value() >= aScope->MaxValue())
      {
        continue;
      }

      for (const Message_ProgressScope* aParent = aScope->Parent(); aParent != nullptr;
           aParent                              = aParent->Parent())
      {
        if (aParent->Name() != nullptr && std::string_view(aParent->Name()) == myStage.Ancestor)
        {
          myCancel.store(true);
          return;
        }
      }
    }
  }

private:
  CancellationStage myStage;
  std::atomic_bool  myCancel{false};
};

template <std::size_t N>
void checkSpecializedCancellation(const TopoDS_Solid&                              theBody,
                                  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion& theMotion,
                                  const std::array<CancellationStage, N>&          theStages)
{
  ASSERT_FALSE(theBody.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(theBody).IsValid());
  BRepOffsetAPI_MakeSolidSweep aBuilder(theBody, theMotion);
  aBuilder.Build();
  ASSERT_TRUE(aBuilder.IsDone());
  const TopoDS_Solid  aReference    = aBuilder.Solid();
  const TopoDS_Shape& aStoredResult = aBuilder.Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aReference).IsValid());

  for (const CancellationStage& aStage : theStages)
  {
    SCOPED_TRACE(aStage.Name);
    const occ::handle<CancelInSweepStage> aProgress = new CancelInSweepStage(aStage);
    ASSERT_NO_THROW(aBuilder.Build(aProgress->Start()));
    ASSERT_TRUE(aProgress->WasReached());
    EXPECT_FALSE(aBuilder.IsDone());
    EXPECT_TRUE(aStoredResult.IsNull());

    ASSERT_NO_THROW(aBuilder.Build());
    ASSERT_TRUE(aBuilder.IsDone());
    ASSERT_TRUE(BRepCheck_Analyzer(aBuilder.Solid()).IsValid());
    EXPECT_NEAR(solidVolume(aBuilder.Solid()), solidVolume(aReference), 1.0e-7);
    EXPECT_TRUE(BRepCheck_Analyzer(theBody).IsValid());
  }
}
} // namespace

TEST(BRepOffsetAPI_SolidSweepContactTest, CheckedScrewValidatesFinalResultAndCancels)
{
  const TopoDS_Solid                              aBox = BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Solid();
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aZeroMotion{gp::OX(), 0.0, 4.0, 1.0e-4};
  const TopoDS_Solid                              aResult =
    BRepOffsetAPI_MakeSolidSweep::SweepChecked(aBox, aZeroMotion, Message_ProgressRange());
  ASSERT_FALSE(aResult.IsNull());
  EXPECT_TRUE(aResult.IsEqual(aBox));

  const occ::handle<CancelInSweepStage> aCancellation =
    new CancelInSweepStage({"Analyze shapes", "Validate screw result"});
  EXPECT_TRUE(
    BRepOffsetAPI_MakeSolidSweep::SweepChecked(aBox, aZeroMotion, aCancellation->Start()).IsNull());
  EXPECT_TRUE(aCancellation->WasReached());

  const gp_Ax2       aFrame(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = BRepPrimAPI_MakeCylinder(aFrame, 0.5, 0.4).Solid();
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{gp::OX(),
                                                          std::acos(-1.0) / 6.0,
                                                          4.0,
                                                          1.0e-4};
  try
  {
    BRepOffsetAPI_MakeSolidSweep::SweepChecked(aBody, aMotion, Message_ProgressRange());
    FAIL() << "Expected final validation to reject the interfering generic sweep";
  }
  catch (const Standard_ConstructionError& anError)
  {
    EXPECT_STREQ(anError.what(), "Peripheral screw sweep failed final validation");
  }
}

TEST(BRepOffsetAPI_SolidSweepContactTest, SpecializedScrewFitAndSewCanBeCancelledAndRetried)
{
  const gp_Ax2       aFrame(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = makeRoundedCylinder(aFrame, 0.5, 0.4, 0.05);
  // A larger advance retains both branches of the cylindrical contact band.
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{gp::OX(),
                                                          std::acos(-1.0) / 6.0,
                                                          8.0,
                                                          1.0e-4};
  checkSpecializedCancellation(
    aBody,
    aMotion,
    std::array<CancellationStage, 2>{
      {{"Fit screw contact ribbons", "Build screw envelope"}, {"Sewing", "Sew screw envelope"}}});
}

TEST(BRepOffsetAPI_SolidSweepContactTest, BuriedScrewTrimCanBeCancelledAndRetried)
{
  const gp_Ax2       aFrame(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = makeRoundedCylinder(aFrame, 0.5, 0.4, 0.05);
  // The same motion as RoundedScrewCut enters the buried-branch trim path.
  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{gp::OX(),
                                                          std::acos(-1.0) / 6.0,
                                                          4.0,
                                                          1.0e-4};
  checkSpecializedCancellation(aBody,
                               aMotion,
                               std::array<CancellationStage, 2>{
                                 {{"Fit screw contact ribbons", "Build and trim screw envelope"},
                                  {"Trim sweep envelope", "Build and trim screw envelope"}}});
}

TEST(BRepOffsetAPI_SolidSweepContactTest, SpecializedScrewCapJoinCanBeCancelled)
{
  // Move the screw axis close enough to the cylinder that the axial
  // velocity changes sign across its caps, selecting the cap-trim path.
  const gp_Ax2       aFrame(gp_Pnt(0.0, 0.3, 0.0), gp::DZ(), gp::DX());
  const TopoDS_Solid aBody = makeRoundedCylinder(aFrame, 0.5, 0.4, 0.05);
  ASSERT_FALSE(aBody.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());

  const BRepOffsetAPI_MakeSolidSweep::ScrewMotion aMotion{gp::OX(),
                                                          std::acos(-1.0) / 6.0,
                                                          4.0,
                                                          1.0e-4};
  BRepOffsetAPI_MakeSolidSweep                    aBuilder(aBody, aMotion);
  const occ::handle<CancelInSweepStage>           aProgress =
    new CancelInSweepStage({"Find screw cap trim joins", "Trim screw envelope"});
  ASSERT_NO_THROW(aBuilder.Build(aProgress->Start()));
  ASSERT_TRUE(aProgress->WasReached());
  EXPECT_FALSE(aBuilder.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
}
