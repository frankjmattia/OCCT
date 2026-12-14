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
#include <BRep_Tool.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <Geom_BSplineSurface.hxx>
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
const double kPi        = std::acos(-1.0);
const double kTolerance = 1.0e-4;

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
                                      2.0 * kPi,
                                      -0.5 * kPi,
                                      0.0)
                .Face());
  aSewing.Add(BRepBuilderAPI_MakeFace(gp_Torus(anAxes(theWidth - theCorner), aRadius, theCorner),
                                      0.0,
                                      2.0 * kPi,
                                      0.0,
                                      0.5 * kPi)
                .Face());
  const double      aLength = theWidth - 2.0 * theCorner;
  const gp_Cylinder aCylinder(anAxes(theCorner), theCrestRadius);
  aSewing.Add(BRepBuilderAPI_MakeFace(aCylinder, 0.0, 2.0 * kPi, 0.0, aLength).Face());

  const auto addCap = [&](double theZ, double theRadius) {
    const gp_Ax2            aFrame(aLocation(theZ), theFrame.Direction(), theFrame.XDirection());
    BRepBuilderAPI_MakeEdge anEdge(gp_Circ(aFrame, theRadius));
    BRepBuilderAPI_MakeWire aWire(anEdge.Edge());
    aSewing.Add(BRepBuilderAPI_MakeFace(aWire.Wire()).Face());
  };
  addCap(0.0, aRadius);
  addCap(theWidth, aRadius);

  aSewing.Perform();
  const TopoDS_Shape& aShell = aSewing.SewedShape();
  if (aShell.IsNull() || aShell.ShapeType() != TopAbs_SHELL || aSewing.NbFreeEdges() != 0)
    return {};
  TopoDS_Solid aResult = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aShell)).Solid();
  if (!BRepLib::OrientClosedSolid(aResult) || !BRepCheck_Analyzer(aResult).IsValid())
    return {};
  return aResult;
}

TopoDS_Solid makeRoundedCylinder()
{
  return makeRoundedCylinder(gp_Ax2(gp_Pnt(0.0, 1.0, 0.0), gp::DZ(), gp::DX()), 0.5, 0.4, 0.05);
}

BRepSolidSweep_Sweep::ScrewMotion roundedCylinderMotion()
{
  return {gp::OX(), kPi / 6.0, 4.0, kTolerance};
}

TopoDS_Solid buildRoundedEnvelope(const TopoDS_Solid&                      theBody,
                                  const BRepSolidSweep_Sweep::ScrewMotion& theMotion,
                                  ScrewFitContext&                         theContext)
{
  ScrewEnvelope anEnvelope(readBody(theBody, theMotion), theMotion, &theContext);
  return anEnvelope.build(theMotion.SurfaceTolerance);
}


} // namespace

TEST(BRepSolidSweep_ChordFit, ConcurrentSweepContexts)
{
  std::promise<void> aStart;
  const auto         aReady = aStart.get_future().share();
  const auto         run    = [&](ScrewStationSchedule theSchedule) {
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
  auto aUniformFuture = std::async(std::launch::async, run, ScrewStationSchedule::Uniform);
  auto aCurvedFuture  = std::async(std::launch::async, run, ScrewStationSchedule::Curvature);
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
        .Translated((aTime * aMotion.AdvancePerTurn / (2.0 * kPi)) * gp_Vec(gp::DX()));
    aClassifier.Perform(aCenter, Precision::Confusion());
    EXPECT_EQ(aClassifier.State(), TopAbs_IN);
  }
  ASSERT_EQ(aUniform.size(), 6u);
  ASSERT_EQ(aCurved.size(), aUniform.size());
  for (std::size_t i = 0; i < aUniform.size(); ++i)
  {
    EXPECT_EQ(aUniform[i].SurfaceType, aCurved[i].SurfaceType);
    EXPECT_EQ(aUniform[i].Attempts, 1);
    EXPECT_EQ(aUniform[i].AcceptedMeridian, aUniform[i].UniformMeridian);
    EXPECT_EQ(aUniform[i].AcceptedScrew, aUniform[i].UniformScrew);
    EXPECT_LE(aUniform[i].DenseDeviation, kTolerance);
    EXPECT_LT(aCurved[i].AcceptedMeridian, aUniform[i].AcceptedMeridian);
    EXPECT_NE(aCurved[i].AcceptedScrew, aUniform[i].AcceptedScrew);
  }
}
