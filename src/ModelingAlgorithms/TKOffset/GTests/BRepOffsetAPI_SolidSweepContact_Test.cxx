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
