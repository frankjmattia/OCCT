// Created for Open CASCADE Technology.
// Copyright (c) 2027 OPEN CASCADE SAS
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

#ifndef _BRepSolidSweep_SharpRoundedSector_HeaderFile
#define _BRepSolidSweep_SharpRoundedSector_HeaderFile

#include "BRepSolidSweep_RoundedSector.hxx"

#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <Geom_Circle.hxx>
#include <GProp_GProps.hxx>

namespace BRepSolidSweep
{
struct SharpRoundedSector
{
  RoundedSector Faces;
  TopoDS_Edge   SharpRim;
  TopoDS_Edge   ConeJoin;
  TopoDS_Edge   RoundedRim;
  gp_Dir        LowRadial;
  gp_Dir        HighRadial;
  double        Span;
};

//! Recognize the six-face sector with a sharp cap at one end and a tangent
//! toroidal fillet at the other. This does not depend on axial or angular chart
//! directions of the original faces.
inline SharpRoundedSector ReadSharpRoundedSector(const TopoDS_Solid& theSolid)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(theSolid, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVertices;
  TopExp::MapShapes(theSolid, TopAbs_VERTEX, aVertices);
  if (anEdgeFaces.Extent() != 12 || aVertices.Extent() != 8)
  {
    throw Standard_ConstructionError("Sharp rounded sector edge or vertex count mismatch");
  }
  for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
  {
    if (anEdgeFaces.FindFromIndex(anIndex).Size() != 2)
    {
      throw Standard_ConstructionError("Sharp rounded sector boundary is not manifold");
    }
  }
  SharpRoundedSector         aResult{};
  auto&                      aFaces = aResult.Faces;
  std::array<TopoDS_Face, 2> aCaps, aSides;
  int                        aCapCount = 0, aSideCount = 0;
  for (TopExp_Explorer anIt(theSolid, TopAbs_FACE); anIt.More(); anIt.Next())
  {
    const TopoDS_Face         aFace = TopoDS::Face(anIt.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    int                       anEdgeCount = 0;
    for (TopExp_Explorer anEdge(aFace, TopAbs_EDGE); anEdge.More(); anEdge.Next())
    {
      ++anEdgeCount;
    }
    if (aSurface.GetType() == GeomAbs_Plane && anEdgeCount == 3 && aCapCount < 2)
    {
      aCaps[aCapCount++] = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Plane && anEdgeCount == 5 && aSideCount < 2)
    {
      aSides[aSideCount++] = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Torus && anEdgeCount == 4 && aFaces.FrontTorus.IsNull())
    {
      aFaces.FrontTorus = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Cone && anEdgeCount == 4 && aFaces.Cone.IsNull())
    {
      aFaces.Cone = aFace;
    }
    else
    {
      throw Standard_ConstructionError("Unexpected sharp rounded sector face type");
    }
  }
  if (aCapCount != 2 || aSideCount != 2 || aFaces.FrontTorus.IsNull() || aFaces.Cone.IsNull())
  {
    throw Standard_ConstructionError("Sharp rounded sector face count mismatch");
  }
  const auto aSharedEdge = [&](const TopoDS_Face& theFirst, const TopoDS_Face& theSecond) {
    TopoDS_Edge aResultEdge;
    for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
    {
      bool hasFirst = false, hasSecond = false;
      for (const TopoDS_Shape& aFace : anEdgeFaces.FindFromIndex(anIndex))
      {
        hasFirst  = hasFirst || aFace.IsSame(theFirst);
        hasSecond = hasSecond || aFace.IsSame(theSecond);
      }
      if (hasFirst && hasSecond)
      {
        if (!aResultEdge.IsNull())
        {
          throw Standard_ConstructionError("Ambiguous sharp rounded sector adjacency");
        }
        aResultEdge = TopoDS::Edge(anEdgeFaces.FindKey(anIndex));
      }
    }
    return aResultEdge;
  };
  const int aFrontIndex = aSharedEdge(aCaps[0], aFaces.FrontTorus).IsNull() ? 1 : 0;
  aFaces.FrontCap       = aCaps[aFrontIndex];
  aFaces.BackCap        = aCaps[1 - aFrontIndex];
  aResult.RoundedRim    = aSharedEdge(aFaces.FrontCap, aFaces.FrontTorus);
  aResult.SharpRim      = aSharedEdge(aFaces.BackCap, aFaces.Cone);
  aResult.ConeJoin      = aSharedEdge(aFaces.Cone, aFaces.FrontTorus);
  if (aResult.RoundedRim.IsNull() || aResult.SharpRim.IsNull() || aResult.ConeJoin.IsNull()
      || aSharedEdge(aSides[0], aSides[1]).IsNull())
  {
    throw Standard_ConstructionError("Sharp rounded sector profile is not connected");
  }
  aFaces.Front = TorusPlaneTrim::VerifiedCapSector(aFaces.FrontCap);
  aFaces.Back  = TorusPlaneTrim::VerifiedCapSector(aFaces.BackCap);
  if (aFaces.Front.Center.Distance(aFaces.Back.Center) <= Precision::Confusion())
  {
    throw Standard_ConstructionError("Sharp rounded sector cap centers coincide");
  }
  aFaces.Spindle =
    gp_Ax1(aFaces.Back.Center, gp_Dir(gp_Vec(aFaces.Back.Center, aFaces.Front.Center)));
  const gp_Vec aDirection(aFaces.Spindle.Direction());
  gp_Vec       aLow  = aFaces.Front.Inward0.Crossed(aDirection);
  gp_Vec       aHigh = aDirection.Crossed(aFaces.Front.Inward1);
  if (!(aLow.Dot(aFaces.Front.Inward1) > 0. && aHigh.Dot(aFaces.Front.Inward0) > 0.))
  {
    aLow  = aFaces.Front.Inward1.Crossed(aDirection);
    aHigh = aDirection.Crossed(aFaces.Front.Inward0);
  }
  aResult.LowRadial  = gp_Dir(aLow);
  aResult.HighRadial = gp_Dir(aHigh);
  aResult.Span       = std::atan2(aDirection.Dot(aLow.Crossed(aHigh)), aLow.Dot(aHigh));
  if (!(aResult.Span > 0. && aResult.Span < std::acos(-1.0)))
  {
    throw Standard_ConstructionError("Invalid sharp rounded sector azimuth span");
  }
  const gp_Pnt aLowPoint = aFaces.Front.Center.Translated(aFaces.Front.Radius * aLow);
  const int    aLowIndex =
    BRepAdaptor_Surface(aSides[0]).Plane().Distance(aLowPoint) <= Precision::Confusion() ? 0 : 1;
  aFaces.LowSide  = aSides[aLowIndex];
  aFaces.HighSide = aSides[1 - aLowIndex];
  // A radial plane must contain both cap centers and the matching ray at
  // both caps. This excludes twisted or displaced side trims.
  for (bool isLow : {true, false})
  {
    const TopoDS_Face& aSide = isLow ? aFaces.LowSide : aFaces.HighSide;
    const gp_Vec       aRay(isLow ? aResult.LowRadial : aResult.HighRadial);
    const gp_Pln       aPlane = BRepAdaptor_Surface(aSide).Plane();
    for (const auto& aCap : {aFaces.Front, aFaces.Back})
    {
      if (aPlane.Distance(aCap.Center) > Precision::Confusion()
          || aPlane.Distance(aCap.Center.Translated(aCap.Radius * aRay)) > Precision::Confusion())
      {
        throw Standard_ConstructionError("Sharp rounded sector side is not radial about both caps");
      }
    }
  }
  for (const TopoDS_Face& aSide : aSides)
  {
    for (const TopoDS_Face& aFace :
         {aFaces.FrontCap, aFaces.FrontTorus, aFaces.Cone, aFaces.BackCap})
    {
      if (aSharedEdge(aSide, aFace).IsNull())
      {
        throw Standard_ConstructionError(
          "Sharp rounded sector side does not span the full profile");
      }
    }
  }
  aFaces.FrontDomain    = RectangularTorusTrim(aFaces.FrontTorus);
  aFaces.ConeDomain     = RectangularRevolvedTrim(aFaces.Cone);
  const gp_Torus aTorus = BRepAdaptor_Surface(aFaces.FrontTorus).Torus();
  const gp_Cone  aCone  = BRepAdaptor_Surface(aFaces.Cone).Cone();
  const double   aTol   = Precision::Confusion();
  if (aTorus.Location().Distance(aFaces.Front.Center.Translated(-aTorus.MinorRadius() * aDirection))
        > aTol
      || std::abs(aTorus.MajorRadius() - aFaces.Front.Radius) > aTol
      || !aTorus.Axis().Direction().IsParallel(aFaces.Spindle.Direction(), Precision::Angular())
      || !aCone.Axis().Direction().IsParallel(aFaces.Spindle.Direction(), Precision::Angular())
      || gp_Lin(aCone.Axis()).Distance(aFaces.Back.Center) > aTol)
  {
    throw Standard_ConstructionError(
      "Sharp rounded sector supports do not share the verified spindle");
  }
  for (const TopoDS_Edge& anEdge : {aResult.RoundedRim, aResult.ConeJoin, aResult.SharpRim})
  {
    const BRepAdaptor_Curve aCurve(anEdge);
    if (aCurve.GetType() != GeomAbs_Circle
        || !aCurve.Circle().Axis().Direction().IsParallel(aFaces.Spindle.Direction(),
                                                          Precision::Angular())
        || gp_Lin(aFaces.Spindle).Distance(aCurve.Circle().Location()) > aTol
        || std::abs((aCurve.LastParameter() - aCurve.FirstParameter()) - aResult.Span)
             > Precision::Angular())
    {
      throw Standard_ConstructionError(
        "Sharp rounded sector does not have full circular profile joins");
    }
  }
  // The shared circular edges must terminate on the same two rays, with
  // exact cap centers and radii at the two ends.
  const auto aVerifyRim = [&](const TopoDS_Edge& theEdge,
                              const gp_Pnt&      theCenter,
                              double             theRadius) {
    const BRepAdaptor_Curve aCurve(theEdge);
    const gp_Circ           aCircle = aCurve.Circle();
    if (aCircle.Location().Distance(theCenter) > aTol
        || std::abs(aCircle.Radius() - theRadius) > aTol)
    {
      throw Standard_ConstructionError("Sharp rounded sector rim does not match its cap");
    }
    const gp_Pnt aFirst   = aCurve.Value(aCurve.FirstParameter());
    const gp_Pnt aLast    = aCurve.Value(aCurve.LastParameter());
    const gp_Pnt aLowEnd  = theCenter.Translated(theRadius * gp_Vec(aResult.LowRadial));
    const gp_Pnt aHighEnd = theCenter.Translated(theRadius * gp_Vec(aResult.HighRadial));
    if (!((aFirst.Distance(aLowEnd) <= aTol && aLast.Distance(aHighEnd) <= aTol)
          || (aFirst.Distance(aHighEnd) <= aTol && aLast.Distance(aLowEnd) <= aTol)))
    {
      throw Standard_ConstructionError("Sharp rounded sector rim does not meet both radial sides");
    }
  };
  aVerifyRim(aResult.RoundedRim, aFaces.Front.Center, aFaces.Front.Radius);
  aVerifyRim(aResult.SharpRim, aFaces.Back.Center, aFaces.Back.Radius);
  const gp_Circ aJoin = BRepAdaptor_Curve(aResult.ConeJoin).Circle();
  aVerifyRim(aResult.ConeJoin, aJoin.Location(), aJoin.Radius());
  return aResult;
}

struct CanonicalSharpRoundedSector
{
  TopoDS_Solid       Source;
  SharpRoundedSector Sector;
};

//! Reparameterize the exact supported meridian about the verified spindle.
//! The source cap centers, cap radii, tangent-circle center and the cone join
//! define every resulting edge. No fitted geometry is introduced.
inline CanonicalSharpRoundedSector CanonicalizeSharpRoundedSector(
  const TopoDS_Solid&       theSolid,
  const SharpRoundedSector& theOriginal)
{
  const auto&    aFaces = theOriginal.Faces;
  const gp_Vec   aRadial(theOriginal.LowRadial);
  const gp_Dir   aSpindle    = aFaces.Spindle.Direction();
  const gp_Torus aTorus      = BRepAdaptor_Surface(aFaces.FrontTorus).Torus();
  const gp_Circ  aJoinCircle = BRepAdaptor_Curve(theOriginal.ConeJoin).Circle();
  const gp_Pnt   aJoin       = aJoinCircle.Location().Translated(aJoinCircle.Radius() * aRadial);
  const gp_Pnt   aSharp      = aFaces.Back.Center.Translated(aFaces.Back.Radius * aRadial);
  const gp_Pnt   aRounded    = aFaces.Front.Center.Translated(aFaces.Front.Radius * aRadial);
  const gp_Pnt   aMeridianCenter = aTorus.Location().Translated(aTorus.MajorRadius() * aRadial);
  const gp_Circ  aMeridian(
    gp_Ax2(aMeridianCenter, theOriginal.LowRadial.Crossed(aSpindle), theOriginal.LowRadial),
    aTorus.MinorRadius());
  const double aPi    = std::acos(-1.0);
  const double aJoinV = std::remainder(ElCLib::Parameter(aMeridian, aJoin), 2.0 * aPi);
  if (!(aJoinV > -0.5 * aPi && aJoinV < 0.5 * aPi)
      || ElCLib::Value(aJoinV, aMeridian).Distance(aJoin) > Precision::Confusion()
      || ElCLib::Value(0.5 * aPi, aMeridian).Distance(aRounded) > Precision::Confusion())
  {
    throw Standard_ConstructionError("Sharp rounded sector meridian endpoints are inconsistent");
  }
  gp_Pnt aPoint;
  gp_Vec aTangent;
  ElCLib::D1(aJoinV, aMeridian, aPoint, aTangent);
  if (!gp_Dir(gp_Vec(aSharp, aJoin)).IsEqual(gp_Dir(aTangent), Precision::Angular()))
  {
    throw Standard_ConstructionError("Sharp rounded sector cone and fillet are not tangent");
  }
  const occ::handle<Geom_Circle> aCircle = new Geom_Circle(aMeridian);
  BRepBuilderAPI_MakeEdge        aArc(aCircle, aJoinV, 0.5 * aPi);
  if (!aArc.IsDone())
  {
    throw Standard_ConstructionError("Could not construct the canonical meridian fillet");
  }
  BRepBuilderAPI_MakeWire aWire;
  for (const TopoDS_Edge& anEdge :
       {BRepBuilderAPI_MakeEdge(aFaces.Back.Center, aSharp).Edge(),
        BRepBuilderAPI_MakeEdge(aSharp, aJoin).Edge(),
        aArc.Edge(),
        BRepBuilderAPI_MakeEdge(aRounded, aFaces.Front.Center).Edge(),
        BRepBuilderAPI_MakeEdge(aFaces.Front.Center, aFaces.Back.Center).Edge()})
  {
    aWire.Add(anEdge);
    if (!aWire.IsDone())
    {
      throw Standard_ConstructionError("Could not join the canonical meridian");
    }
  }
  BRepBuilderAPI_MakeFace aMeridianFace(aWire.Wire(), true);
  if (!aMeridianFace.IsDone())
  {
    throw Standard_ConstructionError("Could not construct the canonical meridian face");
  }
  BRepPrimAPI_MakeRevol aRevol(aMeridianFace.Face(), aFaces.Spindle, theOriginal.Span, true);
  if (!aRevol.IsDone())
  {
    throw Standard_ConstructionError("Could not revolve the canonical meridian");
  }
  TopExp_Explorer aSolids(aRevol.Shape(), TopAbs_SOLID);
  if (!aSolids.More())
  {
    throw Standard_ConstructionError("Canonical meridian revolution is not a solid");
  }
  TopoDS_Solid aSolid = TopoDS::Solid(aSolids.Current());
  aSolids.Next();
  if (aSolids.More() || !BRepLib::OrientClosedSolid(aSolid)
      || !BRepCheck_Analyzer(aSolid).IsValid())
  {
    throw Standard_ConstructionError("Invalid canonical sharp rounded sector");
  }
  const auto     aSector         = ReadSharpRoundedSector(aSolid);
  const auto&    aCanonical      = aSector.Faces;
  const gp_Torus aCanonicalTorus = BRepAdaptor_Surface(aCanonical.FrontTorus).Torus();
  if (!aCanonicalTorus.Axis().Direction().IsEqual(aSpindle, Precision::Angular())
      || std::abs(std::remainder(aCanonical.FrontDomain.V1 - 0.5 * aPi, 2.0 * aPi))
           > Precision::PConfusion()
      || !aSector.LowRadial.IsEqual(theOriginal.LowRadial, Precision::Angular())
      || !aSector.HighRadial.IsEqual(theOriginal.HighRadial, Precision::Angular()))
  {
    throw Standard_ConstructionError("Canonical sharp rounded sector charts are inconsistent");
  }
  GProp_GProps anOriginalVolume, aCanonicalVolume, anArea;
  BRepGProp::VolumeProperties(theSolid, anOriginalVolume, 1.e-9);
  BRepGProp::VolumeProperties(aSolid, aCanonicalVolume, 1.e-9);
  BRepGProp::SurfaceProperties(theSolid, anArea, 1.e-9);
  if (!(anOriginalVolume.Mass() > 0. && aCanonicalVolume.Mass() > 0.)
      || std::abs(anOriginalVolume.Mass() - aCanonicalVolume.Mass())
           > anArea.Mass() * Precision::Confusion())
  {
    throw Standard_ConstructionError("Canonical meridian does not preserve the source volume");
  }
  return {aSolid, aSector};
}
} // namespace BRepSolidSweep

#endif
