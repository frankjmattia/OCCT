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

#include "BRepSolidSweep_ScrewEnvelope.pxx"

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Builder.hxx>
#include <GeomAPI.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomProjLib.hxx>
#include <Geom_Plane.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_HSequence.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <gp.hxx>

namespace
{
#include "BRepSolidSweep_ScrewTrim.pxx"
} // namespace

TopoDS_Solid BRepSolidSweep_BuildContactEnvelope(const TopoDS_Solid&                      theSolid,
                                                 const BRepSolidSweep_Sweep::ScrewMotion& theMotion,
                                                 const Message_ProgressRange&             theRange);

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid& theSolid, const ScrewMotion& theMotion)
{
  return Sweep(theSolid, theMotion, Message_ProgressRange());
}

//=================================================================================================

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&          theSolid,
                                         const ScrewMotion&           theMotion,
                                         const Message_ProgressRange& theRange)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  const gp_Pnt& anOrigin   = theMotion.Axis.Location();
  const gp_Dir& aDirection = theMotion.Axis.Direction();
  if (!std::isfinite(theMotion.Angle) || theMotion.Angle < 0.0 || theMotion.Angle > 4.0 * pi
      || !std::isfinite(theMotion.AdvancePerTurn) || !std::isfinite(theMotion.SurfaceTolerance)
      || theMotion.SurfaceTolerance <= Precision::Confusion() || !std::isfinite(anOrigin.X())
      || !std::isfinite(anOrigin.Y()) || !std::isfinite(anOrigin.Z())
      || !std::isfinite(aDirection.X()) || !std::isfinite(aDirection.Y())
      || !std::isfinite(aDirection.Z())
      || !std::isfinite(theMotion.Angle * (theMotion.AdvancePerTurn / (2.0 * pi))))
  {
    throw Standard_ConstructionError("Invalid screw motion or surface tolerance");
  }
  if (theSolid.IsNull() || !BRepCheck_Analyzer(theSolid).IsValid())
  {
    throw Standard_ConstructionError("Expected a valid solid for screw sweep");
  }
  if (theMotion.Angle <= Precision::Angular())
  {
    return theRange.More() ? theSolid : TopoDS_Solid();
  }
  const auto aBody = readBody(theSolid, theMotion);
  if (!aBody)
  {
    return BRepSolidSweep_BuildContactEnvelope(theSolid, theMotion, theRange);
  }
  ScrewEnvelope anEnvelope(*aBody, theMotion);
  if (!anEnvelope.HasTangentMeridian())
  {
    return BRepSolidSweep_BuildContactEnvelope(theSolid, theMotion, theRange);
  }
  const gp_Vec aVelocity =
    anEnvelope.vertical.Crossed(gp_Vec(anEnvelope.rotation.Location(), anEnvelope.base))
    + anEnvelope.rise * anEnvelope.vertical;
  const bool needsCapTrim =
    anEnvelope.axis.Dot(aVelocity)
    <= anEnvelope.maxRadius * anEnvelope.axis.Crossed(anEnvelope.vertical).Magnitude()
         + Precision::Confusion();
  if (needsCapTrim && std::abs(anEnvelope.rise) > Precision::Confusion())
  {
    IntersectingScrewEnvelope aTrimmed(*aBody, theMotion);
    return aTrimmed.buildTrimmed(theSolid, theMotion.SurfaceTolerance, theRange);
  }
  return anEnvelope.build(theMotion.SurfaceTolerance, theRange);
}
