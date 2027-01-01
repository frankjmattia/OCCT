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

#ifndef _BRepSolidSweep_RoundedSector_HeaderFile
#define _BRepSolidSweep_RoundedSector_HeaderFile

#include "BRepSolidSweep_SharpPlaneTrim.hxx"

#include <gp_Lin.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>

namespace BRepSolidSweep
{
//! Source faces and verified parameter domains of a filled rounded frustum sector.
struct RoundedSector
{
  TopoDS_Face               FrontCap;
  TopoDS_Face               FrontTorus;
  TopoDS_Face               Cone;
  TopoDS_Face               BackTorus;
  TopoDS_Face               BackCap;
  TopoDS_Face               LowSide;
  TopoDS_Face               HighSide;
  TorusPlaneTrim::CapSector Front;
  TorusPlaneTrim::CapSector Back;
  TorusTrimRectangle        FrontDomain;
  TorusTrimRectangle        ConeDomain;
  TorusTrimRectangle        BackDomain;
  gp_Ax1                    Spindle;
};

//! Read the seven-face sector family from shared topology and support geometry.
//! Reject split charts and ambiguous face roles before building any new topology.
inline RoundedSector ReadRoundedSector(const TopoDS_Solid& theSolid)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(theSolid, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVertices;
  TopExp::MapShapes(theSolid, TopAbs_VERTEX, aVertices);
  if (anEdgeFaces.Extent() != 15 || aVertices.Extent() != 10)
  {
    throw Standard_ConstructionError("Rounded sector edge or vertex count mismatch");
  }
  for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
  {
    if (anEdgeFaces.FindFromIndex(anIndex).Size() != 2)
    {
      throw Standard_ConstructionError("Rounded sector edge adjacency is not manifold");
    }
  }

  RoundedSector              aResult{};
  std::array<TopoDS_Face, 2> aCaps, aTori, aSides;
  int                        aCapCount = 0, aTorusCount = 0, aSideCount = 0;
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
    else if (aSurface.GetType() == GeomAbs_Plane && anEdgeCount == 6 && aSideCount < 2)
    {
      aSides[aSideCount++] = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Torus && anEdgeCount == 4 && aTorusCount < 2)
    {
      aTori[aTorusCount++] = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Cone && anEdgeCount == 4 && aResult.Cone.IsNull())
    {
      aResult.Cone = aFace;
    }
    else
    {
      throw Standard_ConstructionError("Unexpected rounded sector face type or edge count");
    }
  }
  if (aCapCount != 2 || aSideCount != 2 || aTorusCount != 2 || aResult.Cone.IsNull())
  {
    throw Standard_ConstructionError("Rounded sector face counts do not match");
  }

  const auto aCap0            = TorusPlaneTrim::VerifiedCapSector(aCaps[0]);
  const auto aCap1            = TorusPlaneTrim::VerifiedCapSector(aCaps[1]);
  const auto aSharedEdgeCount = [&](const TopoDS_Face& theFirst, const TopoDS_Face& theSecond) {
    int aCount = 0;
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
        ++aCount;
      }
    }
    return aCount;
  };
  const double aTolerance = Precision::Confusion();
  aResult.ConeDomain      = RectangularRevolvedTrim(aResult.Cone);
  const BRepAdaptor_Surface aConeSupport(aResult.Cone);
  const gp_Cone             aCone = aConeSupport.Cone();
  const gp_Pnt aConeBack  = aConeSupport.Value(aResult.ConeDomain.U0, aResult.ConeDomain.V0);
  const gp_Pnt aConeFront = aConeSupport.Value(aResult.ConeDomain.U0, aResult.ConeDomain.V1);
  const gp_Lin aConeAxis(aCone.Axis());
  if (!(aConeAxis.Distance(aConeBack) > aConeAxis.Distance(aConeFront) + aTolerance))
  {
    throw Standard_ConstructionError("Rounded sector cone chart does not taper toward V1");
  }

  const auto                aDomain0 = RectangularTorusTrim(aTori[0]);
  const auto                aDomain1 = RectangularTorusTrim(aTori[1]);
  const BRepAdaptor_Surface aTorus0(aTori[0]);
  const int                 aFrontTorusIndex =
    aTorus0.Value(aDomain0.U0, aDomain0.V0).Distance(aConeFront) <= aTolerance ? 0 : 1;
  aResult.FrontTorus    = aTori[aFrontTorusIndex];
  aResult.BackTorus     = aTori[1 - aFrontTorusIndex];
  aResult.FrontDomain   = aFrontTorusIndex == 0 ? aDomain0 : aDomain1;
  aResult.BackDomain    = aFrontTorusIndex == 0 ? aDomain1 : aDomain0;
  const int aFrontIndex = aSharedEdgeCount(aCaps[0], aResult.FrontTorus) == 1 ? 0 : 1;
  aResult.FrontCap      = aCaps[aFrontIndex];
  aResult.BackCap       = aCaps[1 - aFrontIndex];
  aResult.Front         = aFrontIndex == 0 ? aCap0 : aCap1;
  aResult.Back          = aFrontIndex == 0 ? aCap1 : aCap0;
  if (aSharedEdgeCount(aResult.FrontCap, aResult.FrontTorus) != 1
      || aSharedEdgeCount(aResult.BackCap, aResult.BackTorus) != 1
      || aSharedEdgeCount(aResult.FrontTorus, aResult.Cone) != 1
      || aSharedEdgeCount(aResult.BackTorus, aResult.Cone) != 1
      || aSharedEdgeCount(aSides[0], aSides[1]) != 1
      || aResult.Front.Center.Distance(aResult.Back.Center) <= aTolerance)
  {
    throw Standard_ConstructionError(
      "Rounded sector face adjacency does not match the profile chain");
  }
  aResult.Spindle =
    gp_Ax1(aResult.Back.Center, gp_Dir(gp_Vec(aResult.Back.Center, aResult.Front.Center)));
  const gp_Dir aDirection = aResult.Spindle.Direction();
  if (!aCone.Axis().Direction().IsEqual(aDirection, Precision::Angular())
      || aConeAxis.Distance(aResult.Back.Center) > aTolerance
      || aConeAxis.Distance(aResult.Front.Center) > aTolerance)
  {
    throw Standard_ConstructionError("Rounded sector cone axis is inconsistent with cap centers");
  }
  const auto aOutward =
    [](const TopoDS_Face& theFace, const gp_Dir& theDirection, const gp_Pnt& thePoint) {
      const gp_Pln aPlane  = BRepAdaptor_Surface(theFace).Plane();
      gp_Dir       aNormal = aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection());
      if (theFace.Orientation() == TopAbs_REVERSED)
      {
        aNormal.Reverse();
      }
      return aNormal.IsEqual(theDirection, Precision::Angular())
             && aPlane.Distance(thePoint) <= Precision::Confusion();
    };
  if (!aOutward(aResult.FrontCap, aDirection, aResult.Front.Center)
      || !aOutward(aResult.BackCap, aDirection.Reversed(), aResult.Back.Center))
  {
    throw Standard_ConstructionError("Rounded sector cap normals are inconsistent");
  }
  const auto aVerifyTorus = [&](const TopoDS_Face&               theFace,
                                const TorusTrimRectangle&        theDomain,
                                const TorusPlaneTrim::CapSector& theCap,
                                bool                             isFront) {
    const BRepAdaptor_Surface aSupport(theFace);
    const gp_Torus            aTorus = aSupport.Torus();
    const double              aCapV  = isFront ? theDomain.V1 : theDomain.V0;
    const double              aJoinV = isFront ? theDomain.V0 : theDomain.V1;
    const double              aConeV = isFront ? aResult.ConeDomain.V1 : aResult.ConeDomain.V0;
    const gp_Pnt              aExpectedCenter =
      theCap.Center.Translated((isFront ? -1.0 : 1.0) * aTorus.MinorRadius() * gp_Vec(aDirection));
    if (!aTorus.Axis().Direction().IsEqual(aDirection, Precision::Angular())
        || !aTorus.Position().Direct() || aTorus.Location().Distance(aExpectedCenter) > aTolerance
        || std::abs(aTorus.MajorRadius() - theCap.Radius) > aTolerance
        || std::abs(std::sin(aCapV) - (isFront ? 1.0 : -1.0)) > Precision::Angular()
        || std::abs(std::cos(aCapV)) > Precision::Angular())
    {
      throw Standard_ConstructionError("Rounded sector torus does not meet the cap tangentially");
    }
    for (double aFraction : {0.0, 1.0})
    {
      const double aU = theDomain.U0 + aFraction * (theDomain.U1 - theDomain.U0);
      const double aConeU =
        aResult.ConeDomain.U0 + aFraction * (aResult.ConeDomain.U1 - aResult.ConeDomain.U0);
      gp_Pnt aPoint, aConePoint;
      gp_Vec aDU, aDV, aConeDU, aConeDV;
      aSupport.D1(aU, aJoinV, aPoint, aDU, aDV);
      aConeSupport.D1(aConeU, aConeV, aConePoint, aConeDU, aConeDV);
      gp_Vec aNormal     = aDU.Crossed(aDV);
      gp_Vec aConeNormal = aConeDU.Crossed(aConeDV);
      if (theFace.Orientation() == TopAbs_REVERSED)
      {
        aNormal.Reverse();
      }
      if (aResult.Cone.Orientation() == TopAbs_REVERSED)
      {
        aConeNormal.Reverse();
      }
      if (aPoint.Distance(aConePoint) > aTolerance
          || !gp_Dir(aNormal).IsEqual(gp_Dir(aConeNormal), Precision::Angular()))
      {
        throw Standard_ConstructionError("Rounded sector torus-cone join does not match");
      }
    }
  };
  aVerifyTorus(aResult.FrontTorus, aResult.FrontDomain, aResult.Front, true);
  aVerifyTorus(aResult.BackTorus, aResult.BackDomain, aResult.Back, false);
  const BRepAdaptor_Surface aFrontSupport(aResult.FrontTorus);
  const gp_Pnt              aLowPoint =
    aFrontSupport.Value(aResult.FrontDomain.U0,
                        0.5 * (aResult.FrontDomain.V0 + aResult.FrontDomain.V1));
  const int aLowIndex =
    BRepAdaptor_Surface(aSides[0]).Plane().Distance(aLowPoint) <= aTolerance ? 0 : 1;
  aResult.LowSide            = aSides[aLowIndex];
  aResult.HighSide           = aSides[1 - aLowIndex];
  const double aMiddleU      = 0.5 * (aResult.FrontDomain.U0 + aResult.FrontDomain.U1);
  const gp_Pnt anInteriorRim = aFrontSupport.Value(aMiddleU, aResult.FrontDomain.V1);
  const gp_Vec aLowRadial(aResult.Front.Center,
                          aFrontSupport.Value(aResult.FrontDomain.U0, aResult.FrontDomain.V1));
  const gp_Vec aHighRadial(aResult.Front.Center,
                           aFrontSupport.Value(aResult.FrontDomain.U1, aResult.FrontDomain.V1));
  if (!(aDirection.Dot(gp_Dir(aLowRadial.Crossed(aHighRadial))) > 0.0)
      || !(aResult.FrontDomain.U1 - aResult.FrontDomain.U0 < std::acos(-1.0)))
  {
    throw Standard_ConstructionError("Rounded sector azimuth orientation is inconsistent");
  }
  for (const TopoDS_Face& aSide : aSides)
  {
    const gp_Pln aPlane  = BRepAdaptor_Surface(aSide).Plane();
    gp_Dir       aNormal = aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection());
    if (aSide.Orientation() == TopAbs_REVERSED)
    {
      aNormal.Reverse();
    }
    if (!(gp_Vec(aResult.Front.Center, anInteriorRim).Dot(gp_Vec(aNormal)) < -aTolerance))
    {
      throw Standard_ConstructionError("Rounded sector side normal does not face out");
    }
    if (aPlane.Distance(aResult.Front.Center) > aTolerance
        || aPlane.Distance(aResult.Back.Center) > aTolerance)
    {
      throw Standard_ConstructionError("Rounded sector sides do not pass through spindle");
    }
    for (const TopoDS_Face& aFace :
         {aResult.FrontCap, aResult.FrontTorus, aResult.Cone, aResult.BackTorus, aResult.BackCap})
    {
      if (aSharedEdgeCount(aSide, aFace) != 1)
      {
        throw Standard_ConstructionError("Rounded sector side adjacency does not match profile");
      }
    }
  }
  const auto aVerifySides = [&](const TopoDS_Face& theFace, const TorusTrimRectangle& theDomain) {
    const BRepAdaptor_Surface aSupport(theFace);
    const double              aV = 0.5 * (theDomain.V0 + theDomain.V1);
    if (BRepAdaptor_Surface(aResult.LowSide).Plane().Distance(aSupport.Value(theDomain.U0, aV))
          > aTolerance
        || BRepAdaptor_Surface(aResult.HighSide).Plane().Distance(aSupport.Value(theDomain.U1, aV))
             > aTolerance)
    {
      throw Standard_ConstructionError("Rounded sector charts do not share the same radial sides");
    }
  };
  aVerifySides(aResult.FrontTorus, aResult.FrontDomain);
  aVerifySides(aResult.Cone, aResult.ConeDomain);
  aVerifySides(aResult.BackTorus, aResult.BackDomain);
  return aResult;
}

//! The endpoint side patches in the rounded-sector graph require one signed
//! normal velocity over each complete planar side. Velocity is affine in
//! space, so the bounding rectangle corners enclose it over the entire face.
inline bool HasRoundedSectorSideSigns(const RoundedSector&   theSector,
                                      const ContactVelocity& theVelocity)
{
  const gp_Torus aFront = BRepAdaptor_Surface(theSector.FrontTorus).Torus();
  double aRadius = std::max(theSector.Back.Radius, aFront.MajorRadius() + aFront.MinorRadius());
  if (!theSector.BackTorus.IsNull())
  {
    const gp_Torus aBack = BRepAdaptor_Surface(theSector.BackTorus).Torus();
    aRadius              = std::max(aRadius, aBack.MajorRadius() + aBack.MinorRadius());
  }
  for (bool isLow : {true, false})
  {
    const TopoDS_Face& aSide  = isLow ? theSector.LowSide : theSector.HighSide;
    const gp_Pln       aPlane = BRepAdaptor_Surface(aSide).Plane();
    gp_Vec aNormal(aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection()));
    if (aSide.Orientation() == TopAbs_REVERSED)
    {
      aNormal.Reverse();
    }
    const double aU      = isLow ? theSector.FrontDomain.U0 : theSector.FrontDomain.U1;
    const gp_Vec aRadial = (std::cos(aU) * gp_Vec(aFront.Position().XDirection())
                            + std::sin(aU) * gp_Vec(aFront.Position().YDirection()));
    for (const gp_Pnt& aCenter : {theSector.Front.Center, theSector.Back.Center})
    {
      for (double aR : {0., aRadius})
      {
        const double aSpeed = aNormal.Dot(theVelocity.At(aCenter.Translated(aR * aRadial)));
        if (!(isLow ? aSpeed < -Precision::Confusion() : aSpeed > Precision::Confusion()))
        {
          return false;
        }
      }
    }
  }
  return true;
}

//! Find the first outward crossing of the cap circle on the positive planar
//! recontact branch. Interval bounds discard spans without a root and isolate
//! a monotone crossing before returning the numerical event.
inline double FindRoundedSectorFrontRim(const RoundedSector&         theSector,
                                        const gp_Pnt&                theFirst,
                                        const gp_Pnt&                theLast,
                                        const gp_Ax1&                theAxis,
                                        double                       theRise,
                                        double                       theAngle,
                                        double                       theTolerance,
                                        const Message_ProgressRange& theRange = {})
{
  using namespace TorusPlaneTrim;
  if (!std::isfinite(theRise) || !std::isfinite(theAngle) || !(theAngle > 0.)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion())
  {
    throw Standard_ConstructionError("Invalid rounded sector rim search");
  }
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Vec aNormal(theSector.Spindle.Direction());
  const gp_Pln aPlane = BRepAdaptor_Surface(theSector.FrontCap).Plane();
  const gp_Vec aFirstOffset(theAxis.Location(), theFirst);
  const gp_Vec aLastOffset(theAxis.Location(), theLast);
  for (const gp_Pnt& aPoint : {theFirst, theLast})
  {
    const gp_Vec aVelocity =
      anOmega.Crossed(gp_Vec(theAxis.Location(), aPoint)) + theRise * anOmega;
    if (aPlane.Distance(aPoint) > theTolerance || std::abs(aVelocity.Dot(aNormal)) > theTolerance)
    {
      throw Standard_ConstructionError("Rounded sector rim search requires a planar contact chord");
    }
  }
  const Vector anAxis            = ToVector(anOmega);
  const Vector aNormalVector     = ToVector(aNormal);
  const Vector anOffset          = ToVector(aFirstOffset);
  const Vector aChord            = ToVector(gp_Vec(theFirst, theLast));
  const Vector aCenter           = ToVector(gp_Vec(theAxis.Location(), theSector.Front.Center));
  const auto   aRadialProjection = [&](const Vector& theOffset) {
    return Dot(aNormalVector, theOffset - Dot(theOffset, anAxis) * anAxis);
  };
  const Jet aFirst    = aRadialProjection(anOffset);
  const Jet aDelta    = aRadialProjection(ToVector(aLastOffset)) - aFirst;
  const Jet anAdvance = theRise * Dot(aNormalVector, anAxis);
  if ((aDelta.Value.Low <= 0. && aDelta.Value.High >= 0.)
      || (anAdvance.Value.Low <= 0. && anAdvance.Value.High >= 0.))
  {
    throw Standard_ConstructionError("Unresolved planar sector rim event");
  }
  const Jet  aRadius         = theSector.Front.Radius;
  const auto aRadiusEquation = [&](Jet theLag) {
    const Jet    aRatio    = Series(theLag, 3, true) / Series(theLag, 2, false);
    const Jet    aFraction = (anAdvance * aRatio - aFirst) / aDelta;
    const Vector aPoint    = anOffset + aFraction * aChord;
    const Jet    anAxial   = Dot(aPoint, anAxis);
    const Vector aRadial   = aPoint - anAxial * anAxis;
    const Vector aMoved = (anAxial + theRise * theLag) * anAxis + Series(theLag, 0, false) * aRadial
                          + Series(theLag, 1, true) * Cross(anAxis, aRadial) - aCenter;
    return Dot(aMoved, aMoved) - aRadius * aRadius;
  };
  if (!(aRadiusEquation(Jet(0.)).Value.High < 0.))
  {
    throw Standard_ConstructionError("Planar fold is outside the sector rim");
  }

  // The existing continuous planar boundary fit supports lags strictly below
  // pi/2. A later contact belongs to a different envelope construction.
  const double aLimit = std::min(theAngle, std::nextafter(0.5 * std::acos(-1.), 0.));
  NCollection_LinearVector<OrbitInterval> aPending;
  aPending.Append({0., aLimit});
  int aCount = 0;
  while (!aPending.IsEmpty())
  {
    if (theRange.UserBreak())
    {
      throw Standard_ConstructionError("Cancelled rounded sector rim search");
    }
    if (++aCount > 4096)
    {
      throw Standard_ConstructionError("Could not isolate first rounded sector rim crossing");
    }
    const OrbitInterval aSpan = aPending.Last();
    aPending.EraseLast();
    const Jet anEquation = aRadiusEquation(Jet(Interval(aSpan.First, aSpan.Last), Interval(1.)));
    if (anEquation.Value.High < 0.)
    {
      continue;
    }
    if (anEquation.Derivative.Low > 0. && aRadiusEquation(Jet(aSpan.First)).Value.High < 0.
        && aRadiusEquation(Jet(aSpan.Last)).Value.Low > 0.)
    {
      const double aLag =
        SharpPlaneTrim::SolveBracketedRoot(aRadiusEquation, aSpan.First, aSpan.Last);
      const auto aFraction = PlanarRecontactFraction(theFirst,
                                                     theLast,
                                                     theSector.Spindle.Direction(),
                                                     theAxis,
                                                     theRise,
                                                     aLag);
      if (!aFraction)
      {
        throw Standard_ConstructionError("Rounded sector rim crossing left the chord");
      }
      const gp_Pnt aPoint = theFirst.Translated(*aFraction * gp_Vec(theFirst, theLast))
                              .Rotated(theAxis, aLag)
                              .Translated((theRise * aLag) * anOmega);
      const gp_Vec aCapRadial(theSector.Front.Center, aPoint);
      if (aPlane.Distance(aPoint) > theTolerance
          || std::abs(aCapRadial.Magnitude() - theSector.Front.Radius) > theTolerance
          || aCapRadial.Dot(theSector.Front.Inward0) <= theTolerance
          || aCapRadial.Dot(theSector.Front.Inward1) <= theTolerance)
      {
        throw Standard_ConstructionError("Rounded sector rim crossing is outside its finite arc");
      }
      return aLag;
    }
    const double aMiddle = 0.5 * (aSpan.First + aSpan.Last);
    if (!(aSpan.First < aMiddle && aMiddle < aSpan.Last))
    {
      throw Standard_ConstructionError("Rounded sector rim crossing exceeds angular precision");
    }
    const Interval aMidValue = aRadiusEquation(Jet(aMiddle)).Value;
    const double   anOverlap =
      aMidValue.Low <= 0. && aMidValue.High >= 0. ? 0.125 * (aSpan.Last - aSpan.First) : 0.;
    aPending.Append({aMiddle - anOverlap, aSpan.Last});
    aPending.Append({aSpan.First, aMiddle + anOverlap});
  }
  throw Standard_ConstructionError("Planar recontact does not reach the rounded sector rim");
}

//! Certify that the signed temporal derivative increases along the isolated
//! torus/chord branch. The derivative uses the implicit chord distance
//! z'=-F_t/F_z rather than differentiating the interpolated root samples.
inline bool RoundedSectorTangencyIncreases(const gp_Torus&                  theTorus,
                                           const TorusChordSpanCertificate& theCertificate,
                                           const gp_Ax1&                    theAxis,
                                           const gp_Vec&                    theChordDirection,
                                           double                           theRise,
                                           const OrbitInterval&             theSpan,
                                           bool                             isReversed)
{
  using namespace TorusPlaneTrim;
  const double aTube      = theCertificate.TubeRadius;
  const double aMiddleLag = 0.5 * (theSpan.First + theSpan.Last);
  const double aHalfSpan  = 0.5 * (theSpan.Last - theSpan.First);
  const Vector anOmega    = ToVector(gp_Vec(theAxis.Direction()));
  const Vector aTorusAxis = ToVector(gp_Vec(theTorus.Axis().Direction()));
  const Vector anOrigin   = ToVector(gp_Vec(theTorus.Location(), theAxis.Location()));
  const gp_Vec aMiddleOffset(theTorus.Location(), theCertificate.Middle);
  const gp_Vec aMiddleDirection = theChordDirection.Rotated(theAxis, aMiddleLag);
  Vector       aPoint, aDirection;
  for (int anIndex = 0; anIndex < 3; ++anIndex)
  {
    const double aCoordinate = aMiddleOffset.Coord(anIndex + 1);
    const double aComponent  = aMiddleDirection.Coord(anIndex + 1);
    aPoint[anIndex]          = Jet(Enclose(aCoordinate - aTube, aCoordinate + aTube));
    aDirection[anIndex]      = Jet(Enclose(aComponent - aHalfSpan, aComponent + aHalfSpan));
  }
  const auto aGradient = [&](const Vector& thePoint) {
    const Jet    anAxial = Dot(thePoint, aTorusAxis);
    const Vector aRadial = thePoint - anAxial * aTorusAxis;
    const Jet    aRho2   = Dot(aRadial, aRadial);
    if (!(aRho2.Value.Low > 0.))
    {
      throw Standard_ConstructionError("Unresolved torus tangency radial distance");
    }
    const Jet aRho        = SquareRoot(aRho2);
    const Jet aRingRadial = aRho - theTorus.MajorRadius();
    const Jet aRing2      = aRingRadial * aRingRadial + anAxial * anAxial;
    if (!(aRing2.Value.Low > 0.))
    {
      throw Standard_ConstructionError("Unresolved torus tangency ring distance");
    }
    const Jet aRing = SquareRoot(aRing2);
    return (aRingRadial / (aRing * aRho)) * aRadial + (anAxial / aRing) * aTorusAxis;
  };
  const auto aVelocity = [&](const Vector& thePoint) {
    return Cross(anOmega, thePoint - anOrigin) + theRise * anOmega;
  };
  const Vector aNormal = aGradient(aPoint);
  const Jet    aFz     = Dot(aNormal, aDirection);
  if (aFz.Value.Low <= 0. && aFz.Value.High >= 0.)
  {
    return false;
  }
  const Jet    aFt              = Dot(aNormal, aVelocity(aPoint));
  const Vector aPointDerivative = aVelocity(aPoint) + (-aFt / aFz) * aDirection;
  for (int anIndex = 0; anIndex < 3; ++anIndex)
  {
    aPoint[anIndex].Derivative = aPointDerivative[anIndex].Value;
  }
  const Jet aTemporal = Dot(aGradient(aPoint), aVelocity(aPoint));
  return isReversed ? aTemporal.Derivative.High < 0. : aTemporal.Derivative.Low > 0.;
}

//! Continue the isolated front-cap recontact onto the adjoining torus until
//! it reaches the temporal tangency. Derive the search step from the smaller
//! geometric feature and preserve the chord-root derivative sign.
inline std::optional<ChordTemporalTangency> FindRoundedSectorFrontTangency(
  const TopoDS_Solid&          theSource,
  const RoundedSector&         theSector,
  const gp_Pnt&                theFirst,
  const gp_Pnt&                theLast,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theRimLag,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  const auto aRimFraction = PlanarRecontactFraction(theFirst,
                                                    theLast,
                                                    theSector.Spindle.Direction(),
                                                    theAxis,
                                                    theRise,
                                                    theRimLag);
  if (!aRimFraction || !(theRimLag > 0. && theRimLag < theAngle)
      || !(theTolerance >= Precision::Confusion()))
  {
    throw Standard_ConstructionError("Invalid rounded sector torus continuation");
  }
  const gp_Vec   anOmega(theAxis.Direction());
  const gp_Vec   aChord(theFirst, theLast);
  const double   aLength = aChord.Magnitude();
  const gp_Torus aTorus  = BRepAdaptor_Surface(theSector.FrontTorus).Torus();
  const double aSpeed = std::max(anOmega.Crossed(gp_Vec(theAxis.Location(), theFirst)).Magnitude(),
                                 anOmega.Crossed(gp_Vec(theAxis.Location(), theLast)).Magnitude())
                        + std::abs(theRise);
  if (!(aLength > theTolerance && aSpeed > theTolerance))
  {
    throw Standard_ConstructionError("Degenerate rounded sector torus continuation");
  }
  const auto aRimRoots = IntersectChordRecontacts(theSource,
                                                  theFirst,
                                                  theLast,
                                                  theAxis,
                                                  theRise,
                                                  theRimLag,
                                                  theTolerance,
                                                  theRange);
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  bool                              hasCap = false;
  std::optional<ChordRecontactRoot> aRimRoot;
  for (const ChordRecontactRoot& aRoot : aRimRoots)
  {
    if (std::abs(aRoot.Fraction - *aRimFraction) * aLength > theTolerance
        || aRoot.State != TopAbs_ON)
    {
      continue;
    }
    if (aRoot.Face.IsSame(theSector.FrontCap))
    {
      hasCap = true;
    }
    if (aRoot.Face.IsSame(theSector.FrontTorus))
    {
      if (aRimRoot)
      {
        throw Standard_ConstructionError("Ambiguous rounded sector rim root");
      }
      aRimRoot = aRoot;
    }
  }
  if (!hasCap || !aRimRoot || !(aRimRoot->TemporalDerivative < 0.)
      || std::abs(aRimRoot->ChordDerivative) <= theTolerance)
  {
    throw Standard_ConstructionError("Rounded sector rim does not have an isolated temporal entry");
  }
  const bool         isPositive = aRimRoot->ChordDerivative > 0.;
  const double       aMaxStep   = aTorus.MinorRadius() / (8.0 * aSpeed);
  double             aLag = theRimLag, aStep = aMaxStep;
  ChordRecontactRoot aPrevious = *aRimRoot;
  const auto         aRootAt   = [&](double theLag) -> std::optional<ChordRecontactRoot> {
    std::optional<ChordRecontactRoot> aResult;
    for (const ChordRecontactRoot& aRoot : IntersectChordRecontacts(theSource,
                                                                    theFirst,
                                                                    theLast,
                                                                    theAxis,
                                                                    theRise,
                                                                    theLag,
                                                                    theTolerance,
                                                                    theRange))
    {
      if (!aRoot.Face.IsSame(theSector.FrontTorus) || aRoot.State != TopAbs_IN
          || std::abs(aRoot.ChordDerivative) <= theTolerance
          || (aRoot.ChordDerivative > 0.) != isPositive)
      {
        continue;
      }
      if (aResult)
      {
        throw Standard_ConstructionError("Ambiguous rounded sector torus root");
      }
      aResult = aRoot;
    }
    return aResult;
  };
  const auto aPolished = [&](const ChordRecontactRoot& theRoot, double theLag) {
    const gp_Pnt aMoved =
      theFirst.Rotated(theAxis, theLag).Translated((theRise * theLag) * anOmega);
    return PolishTorusChordRoot(aTorus,
                                gp_Lin(aMoved, gp_Dir(aChord.Rotated(theAxis, theLag))),
                                aLength,
                                theRoot.Fraction * aLength);
  };
  double aPreviousZ = aPolished(aPrevious, aLag);
  for (int anIteration = 0; anIteration < 8192 && aLag < theAngle; ++anIteration)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    const double aNextLag = std::min(theAngle, aLag + aStep);
    if (!(aLag < aNextLag) || aStep * aSpeed < theTolerance * 0.01)
    {
      throw Standard_ConstructionError("Could not isolate rounded sector torus recontact");
    }
    const auto aNext = aRootAt(aNextLag);
    if (!aNext)
    {
      aStep *= 0.5;
      continue;
    }
    const double aNextZ       = aPolished(*aNext, aNextLag);
    const auto   aCertificate = CertifyTorusChordSpan(aTorus,
                                                      theFirst,
                                                      theLast,
                                                      theAxis,
                                                      theRise,
                                                      {aLag, aNextLag},
                                                      aPreviousZ,
                                                      aNextZ,
                                                      theTolerance);
    if (!aCertificate)
    {
      aStep *= 0.5;
      continue;
    }
    const bool isReversed   = theSector.FrontTorus.Orientation() == TopAbs_REVERSED;
    const bool isIncreasing = RoundedSectorTangencyIncreases(aTorus,
                                                             *aCertificate,
                                                             theAxis,
                                                             aChord / aLength,
                                                             theRise,
                                                             {aLag, aNextLag},
                                                             isReversed);
    if (aNext->TemporalDerivative > 0. && aPrevious.State == TopAbs_IN && isIncreasing)
    {
      // Continue the certified root to roundoff. The complementary generator
      // construction shares this exact contact and is sensitive to the lag
      // uncertainty of a spatially bounded intersection result.
      const auto aPolishedRoot = [&](double theLag, ChordRecontactRoot theRoot) {
        const double aZ        = aPolished(theRoot, theLag);
        const gp_Pnt aMoved    = theFirst.Translated((aZ / aLength) * aChord)
                                   .Rotated(theAxis, theLag)
                                   .Translated((theRise * theLag) * anOmega);
        const auto   aDistance = TorusDistance(aTorus, aMoved);
        const double aSign     = isReversed ? -1. : 1.;
        theRoot.Fraction       = aZ / aLength;
        theRoot.UV             = TorusParametersInRectangle(aTorus, theSector.FrontDomain, aMoved);
        theRoot.TemporalDerivative =
          aSign
          * aDistance.Gradient.Dot(anOmega.Crossed(gp_Vec(theAxis.Location(), aMoved))
                                   + theRise * anOmega);
        theRoot.ChordDerivative = aSign * aDistance.Gradient.Dot(aChord.Rotated(theAxis, theLag));
        if (BRepClass_FaceClassifier(theRoot.Face, theRoot.UV, Precision::PConfusion()).State()
            != TopAbs_IN)
        {
          throw Standard_ConstructionError("Polished rounded sector tangency left its face");
        }
        return theRoot;
      };
      double aLow = aLag, aHigh = aNextLag;
      auto   aLowRoot  = aPolishedRoot(aLow, aPrevious);
      auto   aHighRoot = aPolishedRoot(aHigh, *aNext);
      if (!(aLowRoot.TemporalDerivative < 0. && aHighRoot.TemporalDerivative > 0.))
      {
        throw Standard_ConstructionError("Polished rounded sector tangency is not bracketed");
      }
      for (int anIndex = 0; anIndex < 64; ++anIndex)
      {
        if (theRange.UserBreak())
        {
          return std::nullopt;
        }
        const double aMiddle = 0.5 * (aLow + aHigh);
        if (!(aLow < aMiddle && aMiddle < aHigh))
        {
          break;
        }
        const auto aRoot = aRootAt(aMiddle);
        if (!aRoot)
        {
          throw Standard_ConstructionError("Rounded sector tangency root disappeared");
        }
        const auto aPolishedMiddle = aPolishedRoot(aMiddle, *aRoot);
        if (aPolishedMiddle.TemporalDerivative < 0.)
        {
          aLow     = aMiddle;
          aLowRoot = aPolishedMiddle;
        }
        else
        {
          aHigh     = aMiddle;
          aHighRoot = aPolishedMiddle;
        }
      }
      return std::abs(aLowRoot.TemporalDerivative) < std::abs(aHighRoot.TemporalDerivative)
               ? ChordTemporalTangency{aLow, aLowRoot, {aLow, aHigh}}
               : ChordTemporalTangency{aHigh, aHighRoot, {aLow, aHigh}};
    }
    if (aNext->TemporalDerivative >= 0.)
    {
      aStep *= 0.5;
      continue;
    }
    // Bound the signed temporal derivative along an isolated torus root tube.
    const gp_Pnt& aMiddle = aCertificate->Middle;
    const gp_Vec  aVelocity =
      anOmega.Crossed(gp_Vec(theAxis.Location(), aMiddle)) + theRise * anOmega;
    const auto   aDistance = TorusDistance(aTorus, aMiddle);
    const double aTube     = aCertificate->TubeRadius;
    const double aHessian =
      1.0 / std::min(aCertificate->RadialDistance - aTube, aCertificate->RingDistance - aTube);
    const double aSign = theSector.FrontTorus.Orientation() == TopAbs_REVERSED ? -1. : 1.;
    const double aUpper =
      aSign * aDistance.Gradient.Dot(aVelocity) + aTube * (1.0 + aHessian * aVelocity.Magnitude());
    if (!(aUpper < 0.) && !isIncreasing)
    {
      aStep *= 0.5;
      continue;
    }
    aLag       = aNextLag;
    aPrevious  = *aNext;
    aPreviousZ = aNextZ;
    aStep      = std::min(aMaxStep, 2.0 * aStep);
  }
  throw Standard_ConstructionError("Rounded sector torus continuation did not reach tangency");
}

//! Isolate the side/meridian normal-velocity root of a ring torus. The tube
//! radius part of the screw velocity is perpendicular to the torus normal, so
//! the normal velocity at fixed azimuth is exactly A*cos(v)+B*sin(v).
inline double RoundedSectorTorusSideContact(const TopoDS_Face&        theFace,
                                            const TorusTrimRectangle& theDomain,
                                            const ContactVelocity&    theVelocity,
                                            double                    theU)
{
  const gp_Torus aTorus  = BRepAdaptor_Surface(theFace).Torus();
  const gp_Vec   aRadial = std::cos(theU) * gp_Vec(aTorus.Position().XDirection())
                           + std::sin(theU) * gp_Vec(aTorus.Position().YDirection());
  const gp_Vec   aSpindle(aTorus.Axis().Direction());
  const gp_Pnt   aCenter   = aTorus.Location().Translated(aTorus.MajorRadius() * aRadial);
  const gp_Vec   aVelocity = theVelocity.At(aCenter);
  const double   aA = aRadial.Dot(aVelocity), aB = aSpindle.Dot(aVelocity);
  if (!(std::hypot(aA, aB) > Precision::Confusion()))
  {
    throw Standard_ConstructionError("Rounded sector torus side contact is not isolated");
  }
  const double aPi      = std::acos(-1.0);
  const double aNominal = std::atan2(-aA, aB);
  const double aRoot    = aNominal + aPi * std::ceil((theDomain.V0 - aNominal) / aPi);
  if (!(aRoot > theDomain.V0 && aRoot < theDomain.V1) || aRoot + aPi <= theDomain.V1)
  {
    throw Standard_ConstructionError("Rounded sector torus side has no unique interior contact");
  }
  return aRoot;
}

//! A finite recontact at the occupied-band boundary with the specified face
//! provenance. A conservative local lag bracket is derived from the spatial
//! intersection tolerance and the normal velocity at the contact.
inline OrbitInterval RoundedSectorPlaneVisit(OrbitIntersector&  theOracle,
                                             const TopoDS_Face& thePlane,
                                             const gp_Pnt&      thePoint,
                                             const gp_Ax1&      theAxis,
                                             double             theRise,
                                             double             theAngle,
                                             double             theTolerance,
                                             bool               isEntry)
{
  OrbitTrace aTrace;
  const auto aBand = FiniteContactBand(
    theOracle.Occupied(thePoint, theAxis, theRise, -theAngle, theAngle, true, &aTrace),
    theAngle);
  if (!aBand
      || (isEntry ? aBand->First > Precision::PConfusion()
                  : aBand->Last < theAngle - Precision::PConfusion()))
  {
    throw Standard_ConstructionError("Rounded sector contact has an unexpected finite band");
  }
  const double aLag = isEntry ? aBand->Last : aBand->First - theAngle;
  if (!(std::abs(aLag) > Precision::PConfusion() && std::abs(aLag) < std::min(theAngle, 2.0)))
  {
    throw Standard_ConstructionError("Rounded sector plane visit is not isolated");
  }
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Pnt aMoved = thePoint.Rotated(theAxis, aLag).Translated((theRise * aLag) * anOmega);
  const gp_Pln aPlane = BRepAdaptor_Surface(thePlane).Plane();
  gp_Vec       aNormal(aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection()));
  if (thePlane.Orientation() == TopAbs_REVERSED)
  {
    aNormal.Reverse();
  }
  const double aSpeed =
    (anOmega.Crossed(gp_Vec(theAxis.Location(), aMoved)) + theRise * anOmega).Dot(aNormal);
  if (!(isEntry ? aSpeed < -theTolerance : aSpeed > theTolerance))
  {
    throw Standard_ConstructionError(
      "Rounded sector plane visit has an unexpected normal velocity");
  }
  const double aMargin = 8.0 * theTolerance / std::abs(aSpeed);
  const double aLagRoundoff =
    64.0 * std::numeric_limits<double>::epsilon() * std::max({1.0, theAngle, std::abs(aLag)});
  bool hasPlane = false;
  for (const OrbitHit& aHit : aTrace.Hits)
  {
    if (std::abs(aHit.Lag - aLag) <= aLagRoundoff && aHit.Face.IsSame(thePlane)
        && (aHit.State == TopAbs_IN || aHit.State == TopAbs_ON)
        && BRepAdaptor_Surface(thePlane).Value(aHit.UV.X(), aHit.UV.Y()).Distance(aMoved)
             <= theTolerance)
    {
      hasPlane = true;
    }
  }
  double aU, aV;
  ElSLib::Parameters(aPlane, aMoved, aU, aV);
  const TopAbs_State aState =
    BRepClass_FaceClassifier(thePlane, gp_Pnt2d(aU, aV), theTolerance).State();
  if (!hasPlane || aPlane.Distance(aMoved) > theTolerance
      || (aState != TopAbs_IN && aState != TopAbs_ON))
  {
    throw Standard_ConstructionError("Rounded sector finite band does not meet the expected plane");
  }
  const double aLow = aLag - aMargin, aHigh = aLag + aMargin;
  if (!(aLow * aHigh > 0. && aLow >= -2. && aHigh <= 2.))
  {
    throw Standard_ConstructionError(
      "Rounded sector plane visit bracket crosses an unsupported limit");
  }
  return {aLow, aHigh};
}

//! Enclose the plane visit along the endpoints of a short sharp arc. The
//! subsequent continuous edge certificate rejects intermediate roots which
//! leave this bracket or change sign/face.
inline OrbitInterval RoundedSectorArcVisit(OrbitIntersector&                      theOracle,
                                           const TopoDS_Face&                     thePlane,
                                           const SharpPlaneTrim::CircleGenerator& theArc,
                                           double                                 theFirst,
                                           double                                 theLast,
                                           const gp_Ax1&                          theAxis,
                                           double                                 theRise,
                                           double                                 theAngle,
                                           double                                 theTolerance,
                                           bool                                   isEntry)
{
  const OrbitInterval aFirst =
    RoundedSectorPlaneVisit(theOracle,
                            thePlane,
                            TorusPlaneTrim::Point(theArc.Evaluate(TorusPlaneTrim::Jet(theFirst))),
                            theAxis,
                            theRise,
                            theAngle,
                            theTolerance,
                            isEntry);
  const OrbitInterval aLast =
    RoundedSectorPlaneVisit(theOracle,
                            thePlane,
                            TorusPlaneTrim::Point(theArc.Evaluate(TorusPlaneTrim::Jet(theLast))),
                            theAxis,
                            theRise,
                            theAngle,
                            theTolerance,
                            isEntry);
  const double aLow  = std::min(aFirst.First, aLast.First);
  const double aHigh = std::max(aFirst.Last, aLast.Last);
  const double aPad  = aHigh - aLow;
  return {std::max(isEntry ? 0.5 * aLow : -2.0, aLow - aPad),
          std::min(isEntry ? 2.0 : 0.5 * aHigh, aHigh + aPad)};
}
} // namespace BRepSolidSweep

#endif
