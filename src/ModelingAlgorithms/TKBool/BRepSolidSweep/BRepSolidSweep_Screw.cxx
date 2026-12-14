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

namespace
{
#include "BRepSolidSweep_ScrewTrim.pxx"
} // namespace

TopoDS_Solid BRepSolidSweep_BuildContactEnvelope(
  const TopoDS_Solid&                      theSolid,
  const BRepSolidSweep_Sweep::ScrewMotion& theMotion);

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid& theSolid, const ScrewMotion& theMotion)
{
  BRepSolidSweep::ClearScrewPatchFits();
  if (!std::isfinite(theMotion.Angle) || theMotion.Angle < 0.0 || theMotion.Angle > 4.0 * pi
      || !std::isfinite(theMotion.AdvancePerTurn) || !std::isfinite(theMotion.SurfaceTolerance)
      || theMotion.SurfaceTolerance <= Precision::Confusion())
  {
    throw Standard_ConstructionError("Invalid screw motion or surface tolerance");
  }
  std::optional<AxisymmetricBody> aBody;
  try
  {
    aBody.emplace(readBody(theSolid, theMotion));
  }
  catch (const Standard_ConstructionError&)
  {
    return BRepSolidSweep_BuildContactEnvelope(theSolid, theMotion);
  }
  const auto& body = *aBody;
  if (theMotion.Angle <= Precision::Angular())
  {
    return theSolid;
  }
  ScrewEnvelope envelope(body, theMotion);
  const gp_Vec  aVelocity =
    envelope.vertical.Crossed(gp_Vec(envelope.rotation.Location(), envelope.base))
    + envelope.rise * envelope.vertical;
  const bool needsCapTrim =
    envelope.axis.Dot(aVelocity)
    <= envelope.maxRadius * envelope.axis.Crossed(envelope.vertical).Magnitude()
         + Precision::Confusion();
  if (needsCapTrim && std::abs(envelope.rise) > Precision::Confusion())
  {
    IntersectingScrewEnvelope trimmed(body, theMotion);
    return trimmed.buildTrimmed(theSolid, theMotion.SurfaceTolerance);
  }

  return envelope.build(theMotion.SurfaceTolerance);
}
