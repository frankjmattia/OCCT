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
#include "BRepSolidSweep_SharpPlaneTrim.hxx"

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

struct RoundedCylinderFrontEvents
{
  SharpPlaneTrim::GeneratorJoin Join, PositiveRim, NegativeRim;
  double                        LowLimit, HighLimit;
};

//! Find the two fillet generators meeting each other before the front cap.
//! Discover the join brackets from finite visibility on the canonical source,
//! then refine their common orbit analytically.
inline std::optional<RoundedCylinderFrontEvents> FindRoundedCylinderFrontEvents(
  const RoundedCylinderSector& theSector,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  using SharpPlaneTrim::BackTorusGenerator;
  using SharpPlaneTrim::GeneratorJoin;
  using SharpPlaneTrim::RefineGeneratorJoin;
  using TorusPlaneTrim::Cross;
  using TorusPlaneTrim::Jet;
  using TorusPlaneTrim::Point;
  using TorusPlaneTrim::Series;
  using TorusPlaneTrim::ToVector;
  using TorusPlaneTrim::Vector;
  const BRepAdaptor_Surface aSurface(theSector.FrontTorus);
  const gp_Torus            aSupport = aSurface.Torus();
  gp_Torus                  aTorus   = aSupport;
  aTorus.SetAxis(gp_Ax1(aTorus.Location(), theSector.Spindle.Direction().Reversed()));
  const BackTorusGenerator aLow(aTorus, theAxis, theRise, false);
  const BackTorusGenerator aHigh(aTorus, theAxis, theRise, true);
  auto aStations = RevolvedTrimContactStations(theSector.FrontTorus,
                                               aSurface,
                                               ContactVelocity::Screw(theAxis, theRise));
  for (double& aStation : aStations)
  {
    aStation = std::abs(aSurface.LastVParameter() - aStation);
  }
  std::sort(aStations.begin(), aStations.end());
  const auto aDomain = [&](const BackTorusGenerator& theGenerator) {
    double aLimit = 0.;
    for (size_t anIndex = 1; anIndex < aStations.size(); ++anIndex)
    {
      if (aStations[anIndex] - aStations[anIndex - 1] <= Precision::PConfusion())
      {
        continue;
      }
      const double       aD  = 0.5 * (aStations[anIndex - 1] + aStations[anIndex]);
      const gp_Pnt2d     aUV = TorusParametersInRectangle(aSupport,
                                                          theSector.FrontDomain,
                                                          Point(theGenerator.Evaluate(Jet(aD))));
      const TopAbs_State aState =
        BRepClass_FaceClassifier(theSector.FrontTorus, aUV, Precision::PConfusion()).State();
      if (aState != TopAbs_IN && aState != TopAbs_ON)
      {
        break;
      }
      aLimit = aStations[anIndex];
    }
    if (!(aLimit > Precision::PConfusion()))
    {
      throw Standard_ConstructionError("Front fillet generator has no continuous trimmed domain");
    }
    return aLimit;
  };

  OrbitIntersector anOracle(theSector.Source, Precision::Confusion());
  const double     aLowLimit = aDomain(aLow), aHighLimit = aDomain(aHigh);
  const auto       aBracket = [&](const BackTorusGenerator& theGenerator,
                                  double                    theLimit,
                                  bool                      isLate) -> std::optional<OrbitInterval> {
    constexpr int         aSamples = 48;
    std::optional<double> aFull;
    for (int anIndex = aSamples - 1; anIndex > 0; --anIndex)
    {
      if (theRange.UserBreak())
      {
        return std::nullopt;
      }
      const double aD     = theLimit * anIndex / aSamples;
      const gp_Pnt aPoint = Point(theGenerator.Evaluate(Jet(aD)));
      const auto   aBand =
        FiniteContactBand(anOracle.Occupied(aPoint, theAxis, theRise, -theAngle, theAngle, true),
                          theAngle);
      if (!aBand)
      {
        continue;
      }
      if (aBand->First <= Precision::PConfusion()
          && aBand->Last >= theAngle - Precision::PConfusion())
      {
        aFull = aD;
      }
      else if (aFull
               && (isLate ? aBand->First > Precision::PConfusion()
                          : aBand->Last < theAngle - Precision::PConfusion()))
      {
        return OrbitInterval{aD, *aFull};
      }
    }
    throw Standard_ConstructionError("Could not bracket finite front fillet join");
  };
  const auto aLowBracket  = aBracket(aLow, aLowLimit, false);
  const auto aHighBracket = aBracket(aHigh, aHighLimit, true);
  if (!aLowBracket || !aHighBracket)
  {
    return std::nullopt;
  }
  const auto aFirst  = [&](const Jet& theD) { return aLow.Evaluate(theD); };
  const auto aSecond = [&](const Jet& theD) { return aHigh.Evaluate(theD); };
  const auto aJoin   = RefineGeneratorJoin(aFirst,
                                           aSecond,
                                           theAxis,
                                           theRise,
                                           *aLowBracket,
                                           *aHighBracket,
                                           theTolerance);
  if (!(aJoin.Lag > 0. && aJoin.Lag < theAngle))
  {
    throw Standard_ConstructionError("Invalid finite front fillet join lag");
  }
  const Vector aRimCenter = ToVector(gp_Vec(gp::Origin(), theSector.Front.Center));
  const Vector aRimX      = ToVector(gp_Vec(theSector.LowRadial));
  const Vector aRimY      = Cross(ToVector(gp_Vec(theSector.Spindle.Direction())), aRimX);
  const auto   aRim       = [&](const Jet& theU) {
    return aRimCenter
           + theSector.Front.Radius
               * (Series(theU, 0, false) * aRimX + Series(theU, 1, true) * aRimY);
  };
  const auto aFindRim = [&](const BackTorusGenerator& theGenerator,
                            double                    theJoinD,
                            const gp_Pnt&             theTargetAtJoin,
                            double                    theJoinLag) -> std::optional<GeneratorJoin> {
    const double aJoinU =
      TorusParametersInRectangle(aSupport, theSector.FrontDomain, theTargetAtJoin).X();
    const auto aGenerator = [&](const Jet& theD) { return theGenerator.Evaluate(theD); };
    // Start with a local continuation from the neighboring generator join.
    // Expand only until both the source meridian and the target azimuth can
    // resolve the same rim event. Reject a root from a different lag branch.
    for (double aFraction = 1. / 32.; aFraction <= 1.; aFraction *= 2.)
    {
      if (theRange.UserBreak())
      {
        return std::nullopt;
      }
      try
      {
        const OrbitInterval aMeridian{theJoinD * (1. - aFraction), theJoinD};
        const OrbitInterval anAzimuth{
          std::max(0., aJoinU - aFraction * theSector.Span),
          std::min(theSector.Span, aJoinU + aFraction * theSector.Span)};
        const auto aRoot = RefineGeneratorJoin(aGenerator,
                                               aRim,
                                               theAxis,
                                               theRise,
                                               aMeridian,
                                               anAzimuth,
                                               theTolerance);
        if (aRoot.Lag * theJoinLag > 0. && std::abs(aRoot.Lag) < std::abs(theJoinLag))
        {
          return aRoot;
        }
      }
      catch (const Standard_ConstructionError&)
      {
        // The local search bracket does not contain an isolated rim root.
      }
    }
    throw Standard_ConstructionError("Could not continue front fillet recontact to the rim");
  };
  const auto aPositiveRim = aFindRim(aLow, aJoin.First, aJoin.SecondPoint, aJoin.Lag);
  const auto aNegativeRim = aFindRim(aHigh, aJoin.Second, aJoin.FirstPoint, -aJoin.Lag);
  if (!aPositiveRim || !aNegativeRim)
  {
    return std::nullopt;
  }
  return RoundedCylinderFrontEvents{aJoin, *aPositiveRim, *aNegativeRim, aLowLimit, aHighLimit};
}

struct RoundedCylinderBackEvents
{
  SharpPlaneTrim::GeneratorJoin Join, Rim;
  gp_Pnt                        ChordStart, ChordEnd;
  double                        Fold, LongLimit, ShortLimit;
  bool                          LongHigh;
};

//! Find the exposed back chord and its neighboring long fillet generator.
inline std::optional<RoundedCylinderBackEvents> FindRoundedCylinderBackEvents(
  const RoundedCylinderSector& theSector,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  using SharpPlaneTrim::BackTorusGenerator;
  using SharpPlaneTrim::RefineGeneratorJoin;
  using TorusPlaneTrim::Cross;
  using TorusPlaneTrim::Jet;
  using TorusPlaneTrim::Point;
  using TorusPlaneTrim::Series;
  using TorusPlaneTrim::ToVector;
  using TorusPlaneTrim::Vector;
  const auto aVelocity = ContactVelocity::Screw(theAxis, theRise);
  const auto aChords   = PlanarContact(theSector.BackCap, aVelocity);
  if (aChords.size() != 1)
  {
    throw Standard_ConstructionError("Expected one rounded cylinder back chord");
  }
  const BRepAdaptor_Curve aChord(aChords.front());
  gp_Pnt                  aStart  = aChord.Value(aChord.FirstParameter()),
                          anEnd   = aChord.Value(aChord.LastParameter());
  const gp_Dir            aNormal = theSector.Spindle.Direction().Reversed();
  auto                    aLocal  = ExposedPlanarChord(aStart, anEnd, aNormal, theAxis);
  if (!aLocal || (aLocal->First == 0. && aLocal->Last == 1.))
  {
    throw Standard_ConstructionError("Expected an interior fold of the back chord");
  }
  if (aLocal->First > 0.)
  {
    std::swap(aStart, anEnd);
    aLocal = OrbitInterval{0., 1. - aLocal->First};
  }
  const double              aFold = aLocal->Last;
  const BRepAdaptor_Surface aSurface(theSector.BackTorus);
  const gp_Torus            aSupport = aSurface.Torus();
  gp_Torus                  aTorus   = aSupport;
  aTorus.SetAxis(gp_Ax1(aTorus.Location(), theSector.Spindle.Direction()));
  const BackTorusGenerator aLow(aTorus, theAxis, theRise, false),
    aHigh(aTorus, theAxis, theRise, true);
  const bool  isLongHigh = Point(aHigh.Evaluate(Jet(0.))).Distance(anEnd) < theTolerance;
  const auto& aLong      = isLongHigh ? aHigh : aLow;
  const auto& aShort     = isLongHigh ? aLow : aHigh;
  if (Point(aLong.Evaluate(Jet(0.))).Distance(anEnd) > theTolerance
      || Point(aShort.Evaluate(Jet(0.))).Distance(aStart) > theTolerance)
  {
    throw Standard_ConstructionError("Back fillet generators do not meet the chord endpoints");
  }
  auto       aStations = RevolvedTrimContactStations(theSector.BackTorus, aSurface, aVelocity);
  const auto aLimit    = [&](const BackTorusGenerator& theGenerator) {
    double aD = 0.;
    for (size_t anIndex = 1; anIndex < aStations.size(); ++anIndex)
    {
      if (aStations[anIndex] - aStations[anIndex - 1] <= Precision::PConfusion())
      {
        continue;
      }
      const double aMid =
        0.5 * (aStations[anIndex] + aStations[anIndex - 1]) - aSurface.FirstVParameter();
      const gp_Pnt2d     aUV = TorusParametersInRectangle(aSupport,
                                                          theSector.BackDomain,
                                                          Point(theGenerator.Evaluate(Jet(aMid))));
      const TopAbs_State aState =
        BRepClass_FaceClassifier(theSector.BackTorus, aUV, Precision::PConfusion()).State();
      if (aState != TopAbs_IN && aState != TopAbs_ON)
      {
        break;
      }
      aD = aStations[anIndex] - aSurface.FirstVParameter();
    }
    return aD;
  };
  const double aLongLimit = aLimit(aLong), aShortLimit = aLimit(aShort);
  if (!(aLongLimit > aShortLimit && aShortLimit > Precision::PConfusion()))
  {
    throw Standard_ConstructionError("Could not resolve the two back fillet generator domains");
  }
  const Vector aOrigin    = ToVector(gp_Vec(gp::Origin(), aStart));
  const Vector aDirection = ToVector(gp_Vec(aStart, anEnd));
  const auto   aLine = [&](const Jet& theFraction) { return aOrigin + theFraction * aDirection; };
  const auto   aGenerator = [&](const Jet& theD) { return aLong.Evaluate(theD); };
  OrbitIntersector anOracle(theSector.Source, Precision::Confusion());
  const auto       aBandAt = [&](const gp_Pnt& thePoint) {
    return FiniteContactBand(
      anOracle.Occupied(thePoint, theAxis, theRise, -theAngle, theAngle, true),
      theAngle);
  };
  constexpr int                aSamples = 48;
  std::optional<double>        aFull;
  std::optional<OrbitInterval> aGeneratorBracket, aChordBracket;
  for (int anIndex = aSamples - 1; anIndex > 0; --anIndex)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    const double aD    = aLongLimit * anIndex / aSamples;
    const auto   aBand = aBandAt(Point(aGenerator(Jet(aD))));
    if (aBand && aBand->First <= Precision::PConfusion()
        && aBand->Last >= theAngle - Precision::PConfusion())
    {
      aFull = aD;
    }
    else if (aBand && aFull && aBand->Last < theAngle - Precision::PConfusion())
    {
      aGeneratorBracket = OrbitInterval{aD, *aFull};
      break;
    }
  }
  aFull.reset();
  for (int anIndex = 1; anIndex < aSamples; ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    const double aFraction = aFold * anIndex / aSamples;
    const auto   aBand     = aBandAt(Point(aLine(Jet(aFraction))));
    if (aBand && aBand->First <= Precision::PConfusion()
        && aBand->Last >= theAngle - Precision::PConfusion())
    {
      aFull = aFraction;
    }
    else if (aBand && aFull && aBand->First > Precision::PConfusion())
    {
      aChordBracket = OrbitInterval{*aFull, aFraction};
      break;
    }
  }
  if (!aChordBracket || !aGeneratorBracket)
  {
    throw Standard_ConstructionError("Could not bracket the back chord and fillet join");
  }
  const auto aJoin = RefineGeneratorJoin(aGenerator,
                                         aLine,
                                         theAxis,
                                         theRise,
                                         *aGeneratorBracket,
                                         *aChordBracket,
                                         theTolerance);
  if (!(aJoin.Lag > 0. && aJoin.Lag < theAngle))
  {
    throw Standard_ConstructionError("Invalid finite back fillet and chord join lag");
  }
  const Vector aRimCenter = ToVector(gp_Vec(gp::Origin(), theSector.Back.Center));
  const Vector aRimX      = ToVector(gp_Vec(theSector.LowRadial));
  const Vector aRimY      = Cross(ToVector(gp_Vec(theSector.Spindle.Direction())), aRimX);
  const auto   aRim       = [&](const Jet& theU) {
    return aRimCenter
           + theSector.Back.Radius
               * (Series(theU, 0, false) * aRimX + Series(theU, 1, true) * aRimY);
  };
  const double aJoinU =
    TorusParametersInRectangle(aSupport, theSector.BackDomain, aJoin.FirstPoint).X();
  for (double aFraction = 1. / 32.; aFraction <= 1.; aFraction *= 2.)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    try
    {
      const auto aRoot =
        RefineGeneratorJoin(aLine,
                            aRim,
                            theAxis,
                            theRise,
                            {aJoin.Second, aJoin.Second + aFraction * (aFold - aJoin.Second)},
                            {std::max(0., aJoinU - aFraction * theSector.Span),
                             std::min(theSector.Span, aJoinU + aFraction * theSector.Span)},
                            theTolerance);
      if (aRoot.Lag < 0. && aRoot.Lag > -aJoin.Lag)
      {
        return RoundedCylinderBackEvents{aJoin,
                                         aRoot,
                                         aStart,
                                         anEnd,
                                         aFold,
                                         aLongLimit,
                                         aShortLimit,
                                         isLongHigh};
      }
    }
    catch (const Standard_ConstructionError&)
    {
      // The local search bracket does not yet contain the rim crossing.
    }
  }
  throw Standard_ConstructionError("Could not continue the back chord recontact to its rim");
}
} // namespace BRepSolidSweep

#endif
