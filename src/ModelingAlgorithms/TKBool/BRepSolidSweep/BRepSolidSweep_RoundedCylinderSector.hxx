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

#ifndef _BRepSolidSweep_RoundedCylinderSector_HeaderFile
#define _BRepSolidSweep_RoundedCylinderSector_HeaderFile

#include "BRepSolidSweep_RoundedSector.hxx"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <Geom_Circle.hxx>
#include <GProp_GProps.hxx>

namespace BRepSolidSweep
{
//! Cylindrical profile with two tangent circular fillets and a finite azimuth.
//! The canonical solid has one chart per revolved support.
struct RoundedCylinderSector
{
  TopoDS_Solid              Source;
  TopoDS_Face               BackCap, FrontCap, BackTorus, FrontTorus, Cylinder, LowSide, HighSide;
  TorusPlaneTrim::CapSector Back, Front;
  gp_Ax1                    Spindle;
  gp_Dir                    LowRadial, HighRadial;
  double                    Span;
  TorusTrimRectangle        BackDomain, FrontDomain, CylinderDomain;
};

//! Re-revolve the exact meridian of a rounded cylindrical sector. A source
//! chart may be split by a periodic seam, but its angular coverage must be
//! complete on each analytic support.
inline RoundedCylinderSector CanonicalizeRoundedCylinderSector(const TopoDS_Solid&    theSolid,
                                                               const ContactVelocity& theVelocity)
{
  const double                          aTol = Precision::Confusion();
  std::array<TopoDS_Face, 4>            aPlanes;
  NCollection_LinearVector<TopoDS_Face> aCylinders, aTori;
  int                                   aPlaneCount = 0;
  for (TopExp_Explorer anIt(theSolid, TopAbs_FACE); anIt.More(); anIt.Next())
  {
    const TopoDS_Face         aFace = TopoDS::Face(anIt.Current());
    const BRepAdaptor_Surface aSupport(aFace);
    switch (aSupport.GetType())
    {
      case GeomAbs_Plane:
        if (aPlaneCount >= 4)
        {
          throw Standard_ConstructionError("Too many cylinder sector planes");
        }
        aPlanes[aPlaneCount++] = aFace;
        break;
      case GeomAbs_Cylinder:
        aCylinders.Append(aFace);
        break;
      case GeomAbs_Torus:
        aTori.Append(aFace);
        break;
      default:
        throw Standard_ConstructionError("Unsupported rounded cylinder sector support");
    }
  }
  if (aPlaneCount != 4 || aCylinders.IsEmpty() || aCylinders.Size() > 2
      || aTori.Size() != 2 * aCylinders.Size())
  {
    throw Standard_ConstructionError("Unexpected rounded cylinder sector topology");
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(theSolid, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVertices;
  TopExp::MapShapes(theSolid, TopAbs_VERTEX, aVertices);
  if (anEdgeFaces.Extent() != (aCylinders.Size() == 1 ? 15 : 22)
      || aVertices.Extent() != (aCylinders.Size() == 1 ? 10 : 14))
  {
    throw Standard_ConstructionError("Unexpected rounded cylinder sector edge or vertex count");
  }
  for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
  {
    if (anEdgeFaces.FindFromIndex(anIndex).Size() != 2)
    {
      throw Standard_ConstructionError("Rounded cylinder sector is not manifold");
    }
  }
  const gp_Cylinder          aCylinder = BRepAdaptor_Surface(aCylinders[0]).Cylinder();
  const double               aRadius   = aCylinder.Radius();
  std::array<TopoDS_Face, 2> aCaps, aSides;
  int                        aCapCount = 0, aSideCount = 0;
  for (const auto& aPlaneFace : aPlanes)
  {
    const gp_Pln aPlane = BRepAdaptor_Surface(aPlaneFace).Plane();
    if (aPlane.Axis().Direction().IsParallel(aCylinder.Axis().Direction(), Precision::Angular()))
    {
      if (aCapCount >= 2)
      {
        throw Standard_ConstructionError("Unexpected cylinder cap count");
      }
      aCaps[aCapCount++] = aPlaneFace;
    }
    else
    {
      if (aSideCount >= 2
          || !aPlane.Axis().Direction().IsNormal(aCylinder.Axis().Direction(),
                                                 Precision::Angular()))
      {
        throw Standard_ConstructionError("Cylinder sector sides must be radial");
      }
      aSides[aSideCount++] = aPlaneFace;
    }
  }
  if (aCapCount != 2 || aSideCount != 2)
  {
    throw Standard_ConstructionError("Missing rounded cylinder cap or side");
  }

  RoundedCylinderSector aResult{};
  bool                  hasOrientation = false;
  for (int aBackIndex : {0, 1})
  {
    aResult.Back  = TorusPlaneTrim::VerifiedCapSector(aCaps[aBackIndex]);
    aResult.Front = TorusPlaneTrim::VerifiedCapSector(aCaps[1 - aBackIndex]);
    aResult.Spindle =
      gp_Ax1(aResult.Back.Center, gp_Dir(gp_Vec(aResult.Back.Center, aResult.Front.Center)));
    const gp_Vec anAxis(aResult.Spindle.Direction());
    gp_Vec       aLow  = aResult.Front.Inward0.Crossed(anAxis);
    gp_Vec       aHigh = anAxis.Crossed(aResult.Front.Inward1);
    if (!(aLow.Dot(aResult.Front.Inward1) > 0. && aHigh.Dot(aResult.Front.Inward0) > 0.))
    {
      aLow  = aResult.Front.Inward1.Crossed(anAxis);
      aHigh = anAxis.Crossed(aResult.Front.Inward0);
    }
    aResult.LowRadial  = gp_Dir(aLow);
    aResult.HighRadial = gp_Dir(aHigh);
    aResult.Span       = std::atan2(anAxis.Dot(aLow.Crossed(aHigh)), aLow.Dot(aHigh));
    if (!(aResult.Span > 0. && aResult.Span < std::acos(-1.0)))
    {
      continue;
    }
    const gp_Pnt aLowPoint = aResult.Front.Center.Translated(aResult.Front.Radius * aLow);
    const int    aLowIndex =
      BRepAdaptor_Surface(aSides[0]).Plane().Distance(aLowPoint) <= aTol ? 0 : 1;
    aResult.LowSide  = aSides[aLowIndex];
    aResult.HighSide = aSides[1 - aLowIndex];
    bool hasSigns    = true;
    for (bool isLow : {true, false})
    {
      const auto&  aSide = isLow ? aResult.LowSide : aResult.HighSide;
      const gp_Vec aRay(isLow ? aResult.LowRadial : aResult.HighRadial);
      const gp_Pln aPlane = BRepAdaptor_Surface(aSide).Plane();
      gp_Vec       aNormal(aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection()));
      if (aSide.Orientation() == TopAbs_REVERSED)
      {
        aNormal.Reverse();
      }
      for (const auto& aCap : {aResult.Back, aResult.Front})
      {
        if (aPlane.Distance(aCap.Center) > aTol
            || aPlane.Distance(aCap.Center.Translated(aCap.Radius * aRay)) > aTol)
        {
          throw Standard_ConstructionError("Cylinder sector side does not contain both cap rays");
        }
        for (double aR : {0., aRadius})
        {
          const double aSpeed = aNormal.Dot(theVelocity.At(aCap.Center.Translated(aR * aRay)));
          hasSigns            = hasSigns && (isLow ? aSpeed < -aTol : aSpeed > aTol);
        }
      }
    }
    if (hasSigns)
    {
      hasOrientation = true;
      break;
    }
  }
  if (!hasOrientation)
  {
    throw Standard_ConstructionError(
      "Rounded cylinder sector has unsupported radial side contacts");
  }
  const gp_Vec anAxis(aResult.Spindle.Direction()), aLow(aResult.LowRadial);
  const double aLength     = aResult.Back.Center.Distance(aResult.Front.Center);
  const double aBackMinor  = aRadius - aResult.Back.Radius;
  const double aFrontMinor = aRadius - aResult.Front.Radius;
  if (!(aBackMinor > aTol && aFrontMinor > aTol && aLength > aBackMinor + aFrontMinor))
  {
    throw Standard_ConstructionError("Invalid tangent rounded cylinder profile");
  }

  // Verify angular coverage by actual support points. This joins seams only
  // in parameter space, with no shape healing or fuzzy union.
  const double anAngularTol = std::max(Precision::Angular(), aTol / aRadius);
  using Interval            = std::pair<double, double>;
  NCollection_LinearVector<Interval> aBackCoverage, aFrontCoverage, aCylinderCoverage;
  const auto                         anAngleAt = [&](const gp_Pnt& thePoint) {
    const gp_Vec anOffset(aResult.Back.Center, thePoint);
    const gp_Vec aRadial = anOffset - anOffset.Dot(anAxis) * anAxis;
    double       aValue  = std::atan2(anAxis.Dot(aLow.Crossed(aRadial)), aLow.Dot(aRadial));
    if (aValue < -anAngularTol || aValue > aResult.Span + anAngularTol)
    {
      throw Standard_ConstructionError("Rounded cylinder chart exceeds the radial span");
    }
    return std::clamp(aValue, 0., aResult.Span);
  };
  const auto aChartInterval = [&](const BRepAdaptor_Surface& theSupport,
                                  const TorusTrimRectangle&  theDomain) {
    const double aV     = 0.5 * (theDomain.V0 + theDomain.V1);
    const double aFirst = anAngleAt(theSupport.Value(theDomain.U0, aV));
    const double aLast  = anAngleAt(theSupport.Value(theDomain.U1, aV));
    const double aMin = std::min(aFirst, aLast), aMax = std::max(aFirst, aLast);
    const double aMid = anAngleAt(theSupport.Value(0.5 * (theDomain.U0 + theDomain.U1), aV));
    if (std::abs(aMax - aMin - (theDomain.U1 - theDomain.U0)) > anAngularTol
        || std::abs(aMid - 0.5 * (aMin + aMax)) > anAngularTol)
    {
      throw Standard_ConstructionError("Rounded cylinder chart has inconsistent azimuth coverage");
    }
    return Interval{aMin, aMax};
  };
  for (const auto& aFace : aCylinders)
  {
    const BRepAdaptor_Surface aSupport(aFace);
    const gp_Cylinder         aCurrent = aSupport.Cylinder();
    const auto                aDomain  = RectangularRevolvedTrim(aFace);
    if (std::abs(aCurrent.Radius() - aRadius) > aTol
        || !aCurrent.Axis().Direction().IsParallel(aResult.Spindle.Direction(),
                                                   Precision::Angular())
        || gp_Lin(aCurrent.Axis()).Distance(aResult.Back.Center) > aTol)
    {
      throw Standard_ConstructionError("Cylinder sector has different lateral supports");
    }
    const double aFirst =
      gp_Vec(aResult.Back.Center, aSupport.Value(aDomain.U0, aDomain.V0)).Dot(anAxis);
    const double aLast =
      gp_Vec(aResult.Back.Center, aSupport.Value(aDomain.U0, aDomain.V1)).Dot(anAxis);
    if (std::abs(std::min(aFirst, aLast) - aBackMinor) > aTol
        || std::abs(std::max(aFirst, aLast) - (aLength - aFrontMinor)) > aTol)
    {
      throw Standard_ConstructionError("Cylinder sector lateral chart does not join both fillets");
    }
    aCylinderCoverage.Append(aChartInterval(aSupport, aDomain));
  }
  const gp_Pnt aBackTorusCenter  = aResult.Back.Center.Translated(aBackMinor * anAxis);
  const gp_Pnt aFrontTorusCenter = aResult.Front.Center.Translated(-aFrontMinor * anAxis);
  for (const auto& aFace : aTori)
  {
    const BRepAdaptor_Surface aSupport(aFace);
    const gp_Torus            aTorus  = aSupport.Torus();
    const auto                aDomain = RectangularTorusTrim(aFace);
    const bool                isBack  = aTorus.Location().Distance(aBackTorusCenter) <= aTol;
    const auto&               aCap    = isBack ? aResult.Back : aResult.Front;
    const double              aMinor  = isBack ? aBackMinor : aFrontMinor;
    if ((!isBack && aTorus.Location().Distance(aFrontTorusCenter) > aTol)
        || std::abs(aTorus.MajorRadius() - aCap.Radius) > aTol
        || std::abs(aTorus.MinorRadius() - aMinor) > aTol
        || !aTorus.Axis().Direction().IsParallel(aResult.Spindle.Direction(), Precision::Angular())
        || std::abs((aDomain.V1 - aDomain.V0) - 0.5 * std::acos(-1.)) > Precision::Angular())
    {
      throw Standard_ConstructionError("Rounded cylinder sector has unsupported fillet geometry");
    }
    const gp_Pnt aCapPoint = aCap.Center.Translated(aCap.Radius * aLow);
    const gp_Pnt aJoin =
      aCap.Center.Translated((isBack ? aMinor : -aMinor) * anAxis + aRadius * aLow);
    const gp_Pnt aFirst              = aSupport.Value(aDomain.U0, aDomain.V0);
    const gp_Pnt aLast               = aSupport.Value(aDomain.U0, aDomain.V1);
    const auto   aMatchesAxialRadius = [&](const gp_Pnt& theA, const gp_Pnt& theB) {
      const gp_Vec a(gp_Vec(aResult.Back.Center, theA)), b(gp_Vec(aResult.Back.Center, theB));
      return std::abs(a.Dot(anAxis) - b.Dot(anAxis)) <= aTol
             && std::abs(anAxis.Crossed(a).Magnitude() - anAxis.Crossed(b).Magnitude()) <= aTol;
    };
    if (!((aMatchesAxialRadius(aFirst, aCapPoint) && aMatchesAxialRadius(aLast, aJoin))
          || (aMatchesAxialRadius(aLast, aCapPoint) && aMatchesAxialRadius(aFirst, aJoin))))
    {
      throw Standard_ConstructionError("Fillet chart does not join cap and cylinder");
    }
    (isBack ? aBackCoverage : aFrontCoverage).Append(aChartInterval(aSupport, aDomain));
  }
  for (auto* aCoverage : {&aBackCoverage, &aFrontCoverage, &aCylinderCoverage})
  {
    std::sort(aCoverage->begin(), aCoverage->end());
    double aCovered = 0.;
    for (const auto& anInterval : *aCoverage)
    {
      if (std::abs(anInterval.first - aCovered) > anAngularTol)
      {
        throw Standard_ConstructionError("Rounded cylinder chart coverage has a gap or overlap");
      }
      aCovered = anInterval.second;
    }
    if (std::abs(aCovered - aResult.Span) > anAngularTol)
    {
      throw Standard_ConstructionError("Rounded cylinder chart coverage is incomplete");
    }
  }

  const gp_Dir  aCircleAxis = aResult.LowRadial.Crossed(aResult.Spindle.Direction());
  const gp_Pnt  aBackRim    = aResult.Back.Center.Translated(aResult.Back.Radius * aLow);
  const gp_Pnt  aFrontRim   = aResult.Front.Center.Translated(aResult.Front.Radius * aLow);
  const gp_Pnt  aBackJoin   = aBackTorusCenter.Translated(aRadius * aLow);
  const gp_Pnt  aFrontJoin  = aFrontTorusCenter.Translated(aRadius * aLow);
  const gp_Circ aBackCircle(
    gp_Ax2(aBackTorusCenter.Translated(aResult.Back.Radius * aLow), aCircleAxis, aResult.LowRadial),
    aBackMinor);
  const gp_Circ aFrontCircle(gp_Ax2(aFrontTorusCenter.Translated(aResult.Front.Radius * aLow),
                                    aCircleAxis,
                                    aResult.LowRadial),
                             aFrontMinor);
  const occ::handle<Geom_Circle> aBackCurve  = new Geom_Circle(aBackCircle);
  const occ::handle<Geom_Circle> aFrontCurve = new Geom_Circle(aFrontCircle);
  const double                   aHalfPi     = 0.5 * std::acos(-1.);
  BRepBuilderAPI_MakeWire        aWire;
  for (const TopoDS_Edge& anEdge :
       {BRepBuilderAPI_MakeEdge(aResult.Back.Center, aBackRim).Edge(),
        BRepBuilderAPI_MakeEdge(aBackCurve, -aHalfPi, 0.).Edge(),
        BRepBuilderAPI_MakeEdge(aBackJoin, aFrontJoin).Edge(),
        BRepBuilderAPI_MakeEdge(aFrontCurve, 0., aHalfPi).Edge(),
        BRepBuilderAPI_MakeEdge(aFrontRim, aResult.Front.Center).Edge(),
        BRepBuilderAPI_MakeEdge(aResult.Front.Center, aResult.Back.Center).Edge()})
  {
    aWire.Add(anEdge);
    if (!aWire.IsDone())
    {
      throw Standard_ConstructionError("Could not join rounded cylinder meridian");
    }
  }
  BRepBuilderAPI_MakeFace aMeridian(aWire.Wire(), true);
  if (!aMeridian.IsDone())
  {
    throw Standard_ConstructionError("Could not construct rounded cylinder meridian");
  }
  BRepPrimAPI_MakeRevol aRevol(aMeridian.Face(), aResult.Spindle, aResult.Span, true);
  if (!aRevol.IsDone())
  {
    throw Standard_ConstructionError("Could not revolve rounded cylinder meridian");
  }
  TopExp_Explorer aSolids(aRevol.Shape(), TopAbs_SOLID);
  if (!aSolids.More())
  {
    throw Standard_ConstructionError("Rounded cylinder meridian is not a solid");
  }
  aResult.Source = TopoDS::Solid(aSolids.Current());
  aSolids.Next();
  if (aSolids.More() || !BRepLib::OrientClosedSolid(aResult.Source)
      || !BRepCheck_Analyzer(aResult.Source).IsValid())
  {
    throw Standard_ConstructionError("Invalid canonical rounded cylinder sector");
  }
  const auto aSelectSide = [&](const gp_Pln& thePlane, const gp_Pnt& thePoint) {
    return thePlane.Distance(thePoint) <= aTol;
  };
  aResult.LowSide.Nullify();
  aResult.HighSide.Nullify();
  for (TopExp_Explorer anIt(aResult.Source, TopAbs_FACE); anIt.More(); anIt.Next())
  {
    const TopoDS_Face         aFace = TopoDS::Face(anIt.Current());
    const BRepAdaptor_Surface aSupport(aFace);
    if (aSupport.GetType() == GeomAbs_Cylinder)
    {
      aResult.Cylinder       = aFace;
      aResult.CylinderDomain = RectangularRevolvedTrim(aFace);
    }
    else if (aSupport.GetType() == GeomAbs_Torus)
    {
      const gp_Torus aTorus = aSupport.Torus();
      if (aTorus.Location().Distance(aBackTorusCenter) <= aTol)
      {
        aResult.BackTorus  = aFace;
        aResult.BackDomain = RectangularTorusTrim(aFace);
      }
      else
      {
        aResult.FrontTorus  = aFace;
        aResult.FrontDomain = RectangularTorusTrim(aFace);
      }
    }
    else if (aSupport.GetType() == GeomAbs_Plane)
    {
      const gp_Pln aPlane = aSupport.Plane();
      if (aPlane.Axis().Direction().IsParallel(aResult.Spindle.Direction(), Precision::Angular()))
      {
        if (aSelectSide(aPlane, aResult.Back.Center))
        {
          aResult.BackCap = aFace;
        }
        else
        {
          aResult.FrontCap = aFace;
        }
      }
      else if (aSelectSide(aPlane, aBackRim))
      {
        aResult.LowSide = aFace;
      }
      else
      {
        aResult.HighSide = aFace;
      }
    }
  }
  if (aResult.BackCap.IsNull() || aResult.FrontCap.IsNull() || aResult.BackTorus.IsNull()
      || aResult.FrontTorus.IsNull() || aResult.Cylinder.IsNull() || aResult.LowSide.IsNull()
      || aResult.HighSide.IsNull())
  {
    throw Standard_ConstructionError("Canonical rounded cylinder sector has incomplete supports");
  }
  aResult.Back  = TorusPlaneTrim::VerifiedCapSector(aResult.BackCap);
  aResult.Front = TorusPlaneTrim::VerifiedCapSector(aResult.FrontCap);
  GProp_GProps aOriginalVolume, aResultVolume, anArea;
  BRepGProp::VolumeProperties(theSolid, aOriginalVolume, 1.e-9);
  BRepGProp::VolumeProperties(aResult.Source, aResultVolume, 1.e-9);
  BRepGProp::SurfaceProperties(theSolid, anArea, 1.e-9);
  if (!(aOriginalVolume.Mass() > 0. && aResultVolume.Mass() > 0.)
      || std::abs(aOriginalVolume.Mass() - aResultVolume.Mass()) > anArea.Mass() * aTol)
  {
    throw Standard_ConstructionError("Canonical rounded cylinder sector does not preserve volume");
  }
  return aResult;
}
} // namespace BRepSolidSweep

#endif
