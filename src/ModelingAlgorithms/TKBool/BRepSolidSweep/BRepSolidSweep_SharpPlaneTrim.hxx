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

#ifndef _BRepSolidSweep_SharpPlaneTrim_HeaderFile
#define _BRepSolidSweep_SharpPlaneTrim_HeaderFile

#include "BRepSolidSweep_TorusPlaneTrim.hxx"

namespace BRepSolidSweep
{
namespace SharpPlaneTrim
{
using TorusPlaneTrim::Cross;
using TorusPlaneTrim::Dot;
using TorusPlaneTrim::Interval;
using TorusPlaneTrim::Jet;
using TorusPlaneTrim::Point;
using TorusPlaneTrim::Series;
using TorusPlaneTrim::ToVector;
using TorusPlaneTrim::Vector;

//! Scaled recontact with the plane containing a sharp straight generator.
//! The plane equation is affine in generator fraction after division by lag.
//! Its finite limit at lag zero is the local normal-velocity root.
class LineBranch
{
public:
  struct Evaluation
  {
    Jet    Fraction;
    Vector Recontact;
  };

  LineBranch(const gp_Pnt& theFirst,
             const gp_Pnt& theLast,
             const gp_Pln& thePlane,
             const gp_Ax1& theAxis,
             double        theRise)
      : myFirst(ToVector(gp_Vec(gp::Origin(), theFirst))
                - ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myDirection(ToVector(gp_Vec(gp::Origin(), theLast))
                    - ToVector(gp_Vec(gp::Origin(), theFirst))),
        myNormal(ToVector(gp_Vec(thePlane.Axis().Direction()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction()))),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myRise(theRise),
        myPlane(thePlane)
  {
    const double aRoundoff = 256. * std::numeric_limits<double>::epsilon()
                             * std::max({1.,
                                         theFirst.XYZ().Modulus(),
                                         theLast.XYZ().Modulus(),
                                         thePlane.Location().XYZ().Modulus()});
    if (thePlane.Distance(theFirst) > aRoundoff || thePlane.Distance(theLast) > aRoundoff
        || theFirst.Distance(theLast) <= Precision::Confusion() || !std::isfinite(theRise))
    {
      throw Standard_ConstructionError("Invalid sharp line plane recontact supports");
    }
  }

  bool MatchesPlane(const gp_Pln& thePlane) const
  {
    const double aRoundoff =
      256. * std::numeric_limits<double>::epsilon()
      * std::max({1., myPlane.Location().XYZ().Modulus(), thePlane.Location().XYZ().Modulus()});
    return myPlane.Distance(thePlane.Location()) < aRoundoff
           && gp_Vec(myPlane.Axis().Direction())
                  .Crossed(gp_Vec(thePlane.Axis().Direction()))
                  .Magnitude()
                < 256. * std::numeric_limits<double>::epsilon();
  }

  Evaluation Evaluate(const Jet& theLag) const
  {
    const Jet  aSinc           = Series(theLag, 1, false);
    const Jet  aCosc           = Series(theLag, 2, false);
    const auto aScaledDistance = [&](const Vector& thePoint) {
      const Vector aRadial = thePoint - Dot(thePoint, myOmega) * myOmega;
      return aSinc * Dot(myNormal, Cross(myOmega, thePoint))
             - theLag * aCosc * Dot(myNormal, aRadial);
    };
    const Jet aFraction =
      -(aScaledDistance(myFirst) + myRise * Dot(myNormal, myOmega)) / aScaledDistance(myDirection);
    const Vector aPoint  = myFirst + aFraction * myDirection;
    const Vector aAxial  = Dot(aPoint, myOmega) * myOmega;
    const Vector aRadial = aPoint - aAxial;
    const Vector aMoved  = aAxial + Series(theLag, 0, false) * aRadial
                           + Series(theLag, 1, true) * Cross(myOmega, aRadial)
                           + (myRise * theLag) * myOmega + myOrigin;
    return {aFraction, aMoved};
  }

private:
  Vector myFirst, myDirection, myNormal, myOmega, myOrigin;
  double myRise;
  gp_Pln myPlane;
};

//! Fit the recontact of an exposed straight sharp edge with the stationary
//! sector plane. The first point is the zero-lag root; the last point is the
//! generator endpoint, transported through its independently found entry.
//! Each span certifies monotonic generator fraction and a spatial error
//! bound, plus the actual trimmed cap and lifted ribbon pcurve.
inline TopoDS_Edge MakeLineEntryEdge(const LineBranch&            theBranch,
                                     const TopoDS_Face&           theRibbonFace,
                                     const TopoDS_Face&           thePlaneFace,
                                     double                       theFirstU,
                                     double                       theLastU,
                                     double                       theLagEnd,
                                     const TopoDS_Vertex&         theFirstVertex,
                                     const TopoDS_Vertex&         theLastVertex,
                                     double                       theTolerance,
                                     const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return {};
  }
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbonFace));
  if (aRibbon.IsNull() || !(theLagEnd > 0. && theLagEnd <= 2.) || !(theLastU > theFirstU)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || theFirstVertex.IsNull() || theLastVertex.IsNull())
  {
    throw Standard_ConstructionError("Invalid sharp line entry trim");
  }
  const BRepAdaptor_Surface aPlaneSupport(thePlaneFace);
  const auto                aSector = TorusPlaneTrim::VerifiedCapSector(thePlaneFace);
  const gp_Pln              aPlane  = aPlaneSupport.Plane();
  const BRepAdaptor_Surface aRibbonSupport(theRibbonFace);
  if (!theBranch.MatchesPlane(aPlane)
      || theFirstU < aRibbonSupport.FirstUParameter() - Precision::PConfusion()
      || theLastU > aRibbonSupport.LastUParameter() + Precision::PConfusion()
      || aRibbonSupport.FirstVParameter() > Precision::PConfusion()
      || theLagEnd > aRibbonSupport.LastVParameter() + Precision::PConfusion()
      || BRep_Tool::Tolerance(theFirstVertex) > theTolerance
      || BRep_Tool::Tolerance(theLastVertex) > theTolerance)
  {
    throw Standard_ConstructionError("Sharp line trim does not match the certified domain");
  }
  const TorusPlaneTrim::RibbonBounds aBounds(aRibbon);

  struct Node
  {
    double   Lag;
    double   Fraction;
    gp_Pnt   Exact;
    gp_Pnt   Point;
    gp_Pnt2d RibbonUV;
    gp_Pnt2d PlaneUV;
  };

  const auto aMakeNode = [&](double theLag) {
    const auto   aValue    = theBranch.Evaluate(Jet(theLag));
    const double aFraction = aValue.Fraction.Value.Mid();
    if (aFraction < -Precision::PConfusion() || aFraction > 1. + Precision::PConfusion())
    {
      throw Standard_ConstructionError("Sharp plane root leaves the finite generator");
    }
    const gp_Pnt aExact = Point(aValue.Recontact);
    double       aU, aV;
    ElSLib::Parameters(aPlane, aExact, aU, aV);
    const gp_Pnt       aPoint = aPlaneSupport.Value(aU, aV);
    const gp_Pnt2d     aPlaneUV(aU, aV);
    const gp_Pnt2d     aRibbonUV(theFirstU + (theLastU - theFirstU) * std::clamp(aFraction, 0., 1.),
                                 theLag);
    const TopAbs_State aState =
      BRepClass_FaceClassifier(thePlaneFace, aPlaneUV, Precision::PConfusion()).State();
    if (aExact.Distance(aPoint) > Precision::Confusion()
        || (aState != TopAbs_IN && aState != TopAbs_ON)
        || aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y()).Distance(aPoint) > 0.4 * theTolerance)
    {
      throw Standard_ConstructionError("Sharp line entry does not meet the cap and ribbon");
    }
    return Node{theLag, aFraction, aExact, aPoint, aRibbonUV, aPlaneUV};
  };
  const Node aStart = aMakeNode(0.), anEnd = aMakeNode(theLagEnd);
  if (std::abs(aStart.Fraction) > Precision::PConfusion()
      || std::abs(anEnd.Fraction - 1.) > Precision::PConfusion()
      || aStart.Point.Distance(BRep_Tool::Pnt(theFirstVertex)) > theTolerance
      || anEnd.Point.Distance(BRep_Tool::Pnt(theLastVertex)) > theTolerance)
  {
    throw Standard_ConstructionError("Sharp line entry does not meet the shared endpoints");
  }
  using Span = std::pair<Node, Node>;
  NCollection_LinearVector<Span> aStack;
  NCollection_LinearVector<Node> aNodes;
  Node                           aNext = anEnd;
  for (int anIndex = 15; anIndex >= 0; --anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const Node aPrevious = anIndex == 0 ? aStart : aMakeNode(theLagEnd * anIndex / 16.);
    aStack.Append(Span(aPrevious, aNext));
    aNext = aPrevious;
  }
  aNodes.Append(aStart);
  while (!aStack.IsEmpty())
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const Span aSpan = aStack.Last();
    aStack.EraseLast();
    const Node&    aFirst       = aSpan.first;
    const Node&    aLast        = aSpan.second;
    const Interval aH           = Interval(aLast.Lag) - Interval(aFirst.Lag);
    const auto     aTube        = theBranch.Evaluate(Jet(Interval(aFirst.Lag, aLast.Lag), 1.));
    const Vector   aRadial      = aTube.Recontact - ToVector(gp_Vec(gp::Origin(), aSector.Center));
    const auto     aSide0       = Dot(aRadial, ToVector(aSector.Inward0));
    const auto     aSide1       = Dot(aRadial, ToVector(aSector.Inward1));
    const double   aRadiusBound = aSector.Radius - Precision::Confusion();
    const Vector   aSecant      = Jet(Interval(1.) / aH)
                                  * (ToVector(gp_Vec(gp::Origin(), aLast.Exact))
                                     - ToVector(gp_Vec(gp::Origin(), aFirst.Exact)));
    Vector         aResidual;
    for (int anIndex = 0; anIndex < 3; ++anIndex)
    {
      aResidual[anIndex].Derivative = aTube.Recontact[anIndex].Derivative - aSecant[anIndex].Value;
    }
    const double aSpatialError =
      (aH * 0.5 * Interval(TorusPlaneTrim::DerivativeNorm(aResidual))).High
      + std::max(aFirst.Exact.Distance(aFirst.Point), aLast.Exact.Distance(aLast.Point)) + 1.e-12;
    const bool isAccepted =
      aTube.Fraction.Derivative.Low > 0.
      && (aSide0.Value.Low > Precision::Confusion() || aSide0.Derivative.Low > 0.)
      && (aSide1.Value.Low > Precision::Confusion() || aSide1.Derivative.Low > 0.)
      && Dot(aRadial, aRadial).Value.High < aRadiusBound * aRadiusBound
      && aSpatialError < theTolerance
      && aBounds.Error(aFirst.RibbonUV, aLast.RibbonUV, aFirst.Point, aLast.Point) < theTolerance;
    if (isAccepted)
    {
      aNodes.Append(aLast);
      continue;
    }
    const double aMiddle = 0.5 * (aFirst.Lag + aLast.Lag);
    if (aNodes.Size() + aStack.Size() > 16384 || !(aMiddle > aFirst.Lag && aMiddle < aLast.Lag))
    {
      throw Standard_ConstructionError("Sharp line entry exceeded fitting capacity");
    }
    const Node aMid = aMakeNode(aMiddle);
    aStack.Append(Span(aMid, aLast));
    aStack.Append(Span(aFirst, aMid));
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), aPlanePoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const Node& aNode      = aNodes[anIndex - 1];
    aPoints(anIndex)       = aNode.Point;
    aRibbonPoints(anIndex) = aNode.RibbonUV;
    aPlanePoints(anIndex)  = aNode.PlaneUV;
    aKnots(anIndex)        = aNode.Lag;
    aMults(anIndex)        = anIndex == 1 || anIndex == aCount ? 2 : 1;
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  const occ::handle<Geom_BSplineCurve>   aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aRibbonCurve = new Geom2d_BSplineCurve(aRibbonPoints,
                                                                                aKnots,
                                                                                aMults,
                                                                                1),
                                         aPlaneCurve =
                                           new Geom2d_BSplineCurve(aPlanePoints, aKnots, aMults, 1);
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aCurve, theFirstVertex, theLastVertex, 0., theLagEnd);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not construct sharp entry edge");
  }
  const TopoDS_Edge anEdge = anEdgeBuilder.Edge();
  BRep_Builder      aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbonFace, theTolerance);
  aBuilder.UpdateEdge(anEdge, aPlaneCurve, thePlaneFace, theTolerance);
  aBuilder.Range(anEdge, theRibbonFace, 0., theLagEnd);
  aBuilder.Range(anEdge, thePlaneFace, 0., theLagEnd);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  aBuilder.UpdateVertex(theFirstVertex, theTolerance);
  aBuilder.UpdateVertex(theLastVertex, theTolerance);
  return anEdge;
}
} // namespace SharpPlaneTrim
} // namespace BRepSolidSweep
#endif
