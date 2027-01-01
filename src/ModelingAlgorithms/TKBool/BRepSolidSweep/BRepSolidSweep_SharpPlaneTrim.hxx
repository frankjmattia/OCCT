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
#include <ElCLib.hxx>
#include <cstdio>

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

//! A safeguarded Newton estimate inside an isolated signed bracket. The
//! later span certificate encloses the exact root, independently of this
//! numerical estimate and the number of Newton iterations needed.
template <class Evaluator>
double SolveBracketedRoot(Evaluator theEvaluator, double theLow, double theHigh)
{
  double         aLow = theLow, aHigh = theHigh;
  const Interval aF0 = theEvaluator(Jet(aLow)).Value, aF1 = theEvaluator(Jet(aHigh)).Value;
  if (!((aF0.High < 0. && aF1.Low > 0.) || (aF0.Low > 0. && aF1.High < 0.)))
  {
    throw Standard_ConstructionError("Recontact root is not bracketed");
  }
  double aParameter = 0.5 * (aLow + aHigh);
  for (int anIndex = 0; anIndex < 64; ++anIndex)
  {
    const Jet aF = theEvaluator(Jet(aParameter, 1.));
    if (aF.Value.Low <= 0. && aF.Value.High >= 0.)
    {
      return aParameter;
    }
    if ((aF.Value.Mid() < 0.) == (aF0.Mid() < 0.))
    {
      aLow = aParameter;
    }
    else
    {
      aHigh = aParameter;
    }
    const double aDerivative = aF.Derivative.Mid();
    const double anEstimate  = aDerivative != 0. && std::isfinite(aDerivative)
                                 ? aParameter - aF.Value.Mid() / aDerivative
                                 : 0.5 * (aLow + aHigh);
    aParameter = anEstimate > aLow && anEstimate < aHigh ? anEstimate : 0.5 * (aLow + aHigh);
  }
  return 0.5 * (aLow + aHigh);
}

//! Bound the discrepancy between a vector enclosure and its midpoint.
inline double EnclosureRadius(const Vector& thePoint)
{
  Interval aSquared;
  for (const Jet& aCoordinate : thePoint)
  {
    const Interval aDeviation = aCoordinate.Value - Interval(aCoordinate.Value.Mid());
    aSquared = aSquared + Interval(aDeviation.AbsMax()) * Interval(aDeviation.AbsMax());
  }
  return std::nextafter(std::sqrt(aSquared.High), std::numeric_limits<double>::infinity());
}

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

//! Angle-preserving source circle. The cubic Hermite generator has a
//! uniform fourth-derivative error bound, including at the source vertices.
class CircleGenerator
{
public:
  CircleGenerator(const gp_Circ& theCircle, double theFirst, double theLast)
      : myCircle(theCircle),
        myFirst(theFirst),
        myLast(theLast)
  {
    if (!(theLast > theFirst && theLast - theFirst <= 2.))
    {
      throw Standard_ConstructionError("Invalid short circular contact generator");
    }
    gp_Pnt aPoint;
    gp_Vec aTangent;
    ElCLib::D1(theFirst, theCircle, aPoint, aTangent);
    myCenter  = ToVector(gp_Vec(gp::Origin(), theCircle.Location()));
    myRadial  = ToVector(gp_Vec(theCircle.Location(), aPoint));
    myTangent = ToVector(aTangent);
  }

  Vector Evaluate(const Jet& theParameter) const
  {
    const Jet aDelta = theParameter - myFirst;
    return myCenter + Series(aDelta, 0, false) * myRadial + Series(aDelta, 1, true) * myTangent;
  }

  bool IsInPlane(const gp_Pln& thePlane) const
  {
    const double aRoundoff = 256. * std::numeric_limits<double>::epsilon()
                             * std::max({1.,
                                         myCircle.Location().XYZ().Modulus(),
                                         thePlane.Location().XYZ().Modulus(),
                                         myCircle.Radius()});
    return thePlane.Distance(myCircle.Location()) <= aRoundoff
           && myCircle.Radius()
                  * gp_Vec(myCircle.Axis().Direction())
                      .Crossed(gp_Vec(thePlane.Axis().Direction()))
                      .Magnitude()
                <= aRoundoff;
  }

  occ::handle<Geom_BSplineCurve> Fit(double theTolerance) const
  {
    if (!(theTolerance > 0.) || !std::isfinite(theTolerance) || !(myCircle.Radius() > 0.))
    {
      throw Standard_ConstructionError("Invalid circular contact fit tolerance");
    }
    const double aRequired =
      std::ceil((myLast - myFirst) / std::sqrt(std::sqrt(384. * theTolerance / myCircle.Radius())));
    if (!(aRequired <= 4096.))
    {
      throw Standard_ConstructionError("Circular contact fit exceeds capacity");
    }
    const int                  aCount = std::max(1, int(aRequired));
    NCollection_Array1<gp_Pnt> aPoles(1, 3 * aCount + 1);
    NCollection_Array1<double> aKnots(1, aCount + 1);
    NCollection_Array1<int>    aMults(1, aCount + 1);
    for (int anIndex = 0; anIndex <= aCount; ++anIndex)
    {
      const double aParameter =
        anIndex == aCount ? myLast : myFirst + (myLast - myFirst) * anIndex / aCount;
      gp_Pnt aPoint;
      gp_Vec aD1;
      ElCLib::D1(aParameter, myCircle, aPoint, aD1);
      aKnots(anIndex + 1)     = aParameter;
      aMults(anIndex + 1)     = anIndex == 0 || anIndex == aCount ? 4 : 3;
      aPoles(3 * anIndex + 1) = aPoint;
      if (anIndex > 0)
      {
        aPoles(3 * anIndex) = aPoint.Translated(-(aParameter - aKnots(anIndex)) / 3. * aD1);
      }
      if (anIndex < aCount)
      {
        const double aNext =
          anIndex + 1 == aCount ? myLast : myFirst + (myLast - myFirst) * (anIndex + 1) / aCount;
        aPoles(3 * anIndex + 2) = aPoint.Translated((aNext - aParameter) / 3. * aD1);
      }
    }
    return new Geom_BSplineCurve(aPoles, aKnots, aMults, 3);
  }

private:
  gp_Circ myCircle;
  double  myFirst, myLast;
  Vector  myCenter, myRadial, myTangent;
};

//! Plane recontact of a circular sharp edge contained in that plane. Divide
//! the signed plane distance by the lag analytically to retain the unique
//! nonzero visit and its limiting zero-lag normal-velocity root.
class RimPlaneBranch
{
public:
  RimPlaneBranch(const CircleGenerator& theGenerator,
                 const gp_Pln&          thePlane,
                 const gp_Ax1&          theAxis,
                 double                 theRise,
                 double                 theLastU,
                 double                 theLagLimit)
      : myGenerator(theGenerator),
        myPlane(thePlane),
        myAxis(theAxis),
        myRise(theRise),
        myLastU(theLastU),
        myLagLimit(theLagLimit),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myNormal(ToVector(gp_Vec(thePlane.Axis().Direction()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction())))
  {
    if (!(theLagLimit > 0. && theLagLimit < 2.) || !std::isfinite(theRise)
        || !myGenerator.IsInPlane(thePlane))
    {
      throw Standard_ConstructionError("Invalid circular rim plane branch");
    }
    const Jet aLimit = Evaluate(Jet(myLastU), Jet(0.)).Equation;
    if (!(aLimit.Value.Low <= 0. && aLimit.Value.High >= 0.))
    {
      throw Standard_ConstructionError("Circular rim does not end at zero normal velocity");
    }
  }

  struct Evaluation
  {
    Jet    Equation;
    Vector Recontact;
  };

  Evaluation Evaluate(const Jet& theU, const Jet& theLag) const
  {
    const Vector aPoint  = myGenerator.Evaluate(theU) - myOrigin;
    const Vector aAxial  = Dot(aPoint, myOmega) * myOmega;
    const Vector aRadial = aPoint - aAxial;
    const Vector aCross  = Cross(myOmega, aRadial);
    const Jet anEquation = Dot(myNormal,
                               Series(theLag, 1, false) * aCross
                                 - theLag * Series(theLag, 2, false) * aRadial + myRise * myOmega);
    const Vector aMoved  = myOrigin + aAxial + Series(theLag, 0, false) * aRadial
                           + Series(theLag, 1, true) * aCross + (myRise * theLag) * myOmega;
    return {anEquation, aMoved};
  }

  double Root(double theU) const
  {
    if (theU == myLastU)
    {
      return 0.;
    }
    return SolveBracketedRoot(
      [&](const Jet& theLag) { return Evaluate(Jet(theU), theLag).Equation; },
      -0.125 * myLagLimit,
      myLagLimit);
  }

  const gp_Pln& Plane() const { return myPlane; }

  const gp_Ax1& Axis() const { return myAxis; }

  double Rise() const { return myRise; }

private:
  CircleGenerator myGenerator;
  gp_Pln          myPlane;
  gp_Ax1          myAxis;
  double          myRise, myLastU, myLagLimit;
  Vector          myOrigin, myNormal, myOmega;
};
class BackTorusGenerator;

//! An isolated nonzero-lag plane recontact for an analytic generator. The
//! generator parameter is independent; the lag is solved within a signed
//! bracket and certified by the implicit normal velocity over each span.
template <class Generator>
class ImplicitPlaneBranch
{
public:
  struct Evaluation
  {
    Jet    Equation;
    Vector Recontact;
  };

  ImplicitPlaneBranch(const Generator& theGenerator,
                      const gp_Pln&    thePlane,
                      const gp_Ax1&    theAxis,
                      double           theRise,
                      double           theLagLow,
                      double           theLagHigh)
      : myGenerator(theGenerator),
        myPlane(thePlane),
        myAxis(theAxis),
        myRise(theRise),
        myLagLow(theLagLow),
        myLagHigh(theLagHigh),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myNormal(ToVector(gp_Vec(thePlane.Axis().Direction()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction()))),
        myPlaneOrigin(ToVector(gp_Vec(gp::Origin(), thePlane.Location())))
  {
    if (!(theLagLow < theLagHigh && theLagLow >= -2. && theLagHigh <= 2.
          && (theLagLow > 0. || theLagHigh < 0.))
        || !std::isfinite(theRise))
    {
      throw Standard_ConstructionError("Invalid implicit plane recontact bracket");
    }
    if constexpr (std::is_same_v<Generator, BackTorusGenerator>)
    {
      if (!myGenerator.Matches(thePlane, theAxis, theRise))
      {
        throw Standard_ConstructionError(
          "Conditioned torus branch requires its own rim plane and screw");
      }
    }
  }

  Evaluation Evaluate(const Jet& theU, const Jet& theLag) const
  {
    const Vector aPoint  = myGenerator.Evaluate(theU) - myOrigin;
    const Vector aAxial  = Dot(aPoint, myOmega) * myOmega;
    const Vector aRadial = aPoint - aAxial;
    const Vector aMoved  = myOrigin + aAxial + Series(theLag, 0, false) * aRadial
                           + Series(theLag, 1, true) * Cross(myOmega, aRadial)
                           + (myRise * theLag) * myOmega;
    if constexpr (std::is_same_v<Generator, BackTorusGenerator>)
    {
      return {myGenerator.PlaneEquation(theU, theLag), aMoved};
    }
    else
    {
      return {Dot(myNormal, aMoved - myPlaneOrigin), aMoved};
    }
  }

  double Root(double theU) const
  {
    return SolveBracketedRoot(
      [&](const Jet& theLag) { return Evaluate(Jet(theU), theLag).Equation; },
      myLagLow,
      myLagHigh);
  }

  const gp_Pln& Plane() const { return myPlane; }

  const gp_Ax1& Axis() const { return myAxis; }

  double Rise() const { return myRise; }

private:
  Generator myGenerator;
  gp_Pln    myPlane;
  gp_Ax1    myAxis;
  double    myRise, myLagLow, myLagHigh;
  Vector    myOrigin, myNormal, myOmega, myPlaneOrigin;
};

//! The two normal-velocity roots on a back-rim ring torus. Parameter d is
//! the meridian distance from its planar rim (V=3*pi/2). The root sign is
//! fixed for the entire generator and its recontact continuation.
class BackTorusGenerator
{
public:
  BackTorusGenerator(const gp_Torus& theTorus, const gp_Ax1& theAxis, double theRise, bool isHigh)
      : myMajor(theTorus.MajorRadius()),
        myMinor(theTorus.MinorRadius()),
        myCenter(ToVector(gp_Vec(gp::Origin(), theTorus.Location()))),
        mySpindle(ToVector(gp_Vec(theTorus.Axis().Direction()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction()))),
        myVelocity(Cross(myOmega, myCenter - ToVector(gp_Vec(gp::Origin(), theAxis.Location())))
                   + theRise * myOmega),
        mySign(isHigh ? 1. : -1.),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myRise(theRise),
        myAxis(theAxis),
        myTorus(theTorus)
  {
    if (!(myMajor > myMinor && myMinor > 0. && std::isfinite(theRise)))
    {
      throw Standard_ConstructionError("Invalid back torus contact generator");
    }
  }

  Vector Evaluate(const Jet& theD) const
  {
    // A shifted trigonometric chart keeps the entire meridian within the
    // certified short-series domain, including the back cone junction.
    const Jet    aSin = theD.Value.AbsMax() <= 2. ? Series(theD, 1, true)
                                                  : Series(theD - 1., 1, true) * std::cos(1.)
                                                      + Series(theD - 1., 0, false) * std::sin(1.);
    const Jet    aCos = theD.Value.AbsMax() <= 2. ? Series(theD, 0, false)
                                                  : Series(theD - 1., 0, false) * std::cos(1.)
                                                      - Series(theD - 1., 1, true) * std::sin(1.);
    const Jet    aK   = -aCos * Dot(mySpindle, myVelocity);
    const Vector aB0  = aSin * myVelocity - (myMajor * aCos) * Cross(mySpindle, myOmega);
    const Vector aB   = aB0 - Dot(aB0, mySpindle) * mySpindle;
    const Jet    aB2  = Dot(aB, aB);
    const Vector anE =
      (-aK / aB2) * aB
      + (mySign * TorusPlaneTrim::SquareRoot(aB2 - aK * aK) / aB2) * Cross(mySpindle, aB);
    return myCenter + (myMajor + myMinor * aSin) * anE - (myMinor * aCos) * mySpindle;
  }

  bool Matches(const gp_Pln& thePlane, const gp_Ax1& theAxis, double theRise) const
  {
    const gp_Pnt aRimCenter =
      myTorus.Location().Translated(-myMinor * gp_Vec(myTorus.Axis().Direction()));
    constexpr double anAngularRoundoff = 256. * std::numeric_limits<double>::epsilon();
    const double     aRoundoff         = anAngularRoundoff
                                         * std::max({1.,
                                                     aRimCenter.XYZ().Modulus(),
                                                     thePlane.Location().XYZ().Modulus(),
                                                     myAxis.Location().XYZ().Modulus()});
    return thePlane.Distance(aRimCenter) < aRoundoff
           && gp_Vec(thePlane.Axis().Direction())
                  .Crossed(gp_Vec(myTorus.Axis().Direction()))
                  .Magnitude()
                < anAngularRoundoff
           && myAxis.Location().Distance(theAxis.Location()) < aRoundoff
           && (gp_Vec(myAxis.Direction()) - gp_Vec(theAxis.Direction())).Magnitude()
                < anAngularRoundoff
           && std::abs(myRise - theRise) < aRoundoff;
  }

  Jet PlaneEquation(const Jet& theD, const Jet& theLag) const
  {
    // The low branch is separated from the limiting zero-lag rim. The direct
    // distance avoids the conditioned equation's tangent singularity at
    // d=pi/2 and permits a bracket extending to the cone junction.
    if (mySign < 0.)
    {
      const Vector aG      = Evaluate(theD) - myOrigin;
      const Vector anAxial = Dot(aG, myOmega) * myOmega;
      const Vector aRadial = aG - anAxial;
      const Vector aMoved  = anAxial + Series(theLag, 0, false) * aRadial
                             + Series(theLag, 1, true) * Cross(myOmega, aRadial)
                             + (myRise * theLag) * myOmega;
      return Dot(mySpindle, aMoved - (myCenter - myOrigin - myMinor * mySpindle));
    }
    const Jet    aSin = Series(theD, 1, true), aCos = Series(theD, 0, false);
    const Vector aG        = Evaluate(theD) - myOrigin;
    const Vector anE       = (Jet(1.) / (myMajor + myMinor * aSin))
                             * (aG - (myCenter - myOrigin) + (myMinor * aCos) * mySpindle);
    const Vector aRadial   = aG - Dot(aG, myOmega) * myOmega;
    const Vector aCross    = Cross(myOmega, aG);
    const Vector aVelocity = aCross + myRise * myOmega;
    return myMinor * theD * theD * Series(theD, 2, false)
           + theLag * (aSin / aCos) * Dot(anE, aVelocity)
           - theLag * theLag * Series(theLag, 2, false) * Dot(mySpindle, aRadial)
           - theLag * theLag * theLag * Series(theLag, 3, false) * Dot(mySpindle, aCross);
  }

private:
  double   myMajor, myMinor;
  Vector   myCenter, mySpindle, myOmega, myVelocity;
  double   mySign;
  Vector   myOrigin;
  double   myRise;
  gp_Ax1   myAxis;
  gp_Torus myTorus;
};

//! Trace the return of a contact generator to a stationary torus.
//! Use lag as the independent parameter: the temporal derivative
//! vanishes at the join of two contact ribbons, while the source meridian
//! derivative remains regular.
template <class Generator>
class TorusGeneratorRecontact
{
public:
  struct Evaluation
  {
    Jet    Equation;
    Vector Generator, Recontact;
  };

  TorusGeneratorRecontact(const Generator& theGenerator,
                          const gp_Torus&  theTorus,
                          const gp_Ax1&    theAxis,
                          double           theRise)
      : myGenerator(theGenerator),
        myCenter(ToVector(gp_Vec(gp::Origin(), theTorus.Location()))),
        mySpindle(ToVector(gp_Vec(theTorus.Axis().Direction()))),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction()))),
        myMajor(theTorus.MajorRadius()),
        myMinor(theTorus.MinorRadius()),
        myRise(theRise)
  {
  }

  Evaluation Evaluate(const Jet& theMeridian, const Jet& theLag) const
  {
    const Vector aGenerator    = myGenerator(theMeridian);
    const Vector anOffset      = aGenerator - myOrigin;
    const Vector anAxial       = Dot(anOffset, myOmega) * myOmega;
    const Vector aRadial       = anOffset - anAxial;
    const Vector aMoved        = myOrigin + anAxial + Series(theLag, 0, false) * aRadial
                                 + Series(theLag, 1, true) * Cross(myOmega, aRadial)
                                 + (myRise * theLag) * myOmega;
    const Vector aTarget       = aMoved - myCenter;
    const Jet    anHeight      = Dot(aTarget, mySpindle);
    const Vector aTargetRadial = aTarget - anHeight * mySpindle;
    const Jet    aRadius       = TorusPlaneTrim::SquareRoot(Dot(aTargetRadial, aTargetRadial));
    const Jet    aRingRadius   = aRadius - myMajor;
    return {aRingRadius * aRingRadius + anHeight * anHeight - myMinor * myMinor,
            aGenerator,
            aMoved};
  }

  double Root(double theLag, double theLow, double theHigh) const
  {
    return SolveBracketedRoot(
      [&](const Jet& theMeridian) { return Evaluate(theMeridian, Jet(theLag)).Equation; },
      theLow,
      theHigh);
  }

private:
  Generator myGenerator;
  Vector    myCenter, mySpindle, myOrigin, myOmega;
  double    myMajor, myMinor, myRise;
};

struct GeneratorJoin
{
  double First, Second, Lag;
  gp_Pnt FirstPoint, SecondPoint;
};

//! Shared trim of a swept generator and a stationary (or endpoint-placed)
//! torus. Lag is the independent coordinate even at a temporal tangency.
template <class Generator, class RibbonMap>
TopoDS_Edge MakeGeneratorTorusEdge(const TorusGeneratorRecontact<Generator>& theBranch,
                                   OrbitInterval                             theLag,
                                   OrbitInterval                             theParameter,
                                   const TopoDS_Face&                        theSourceTorus,
                                   const TopoDS_Face&                        theTargetTorus,
                                   const TopoDS_Face&                        theRibbonFace,
                                   const gp_Ax1&                             theAxis,
                                   double                                    theRise,
                                   double                                    theOffset,
                                   const TopoDS_Vertex&                      theFirstVertex,
                                   const TopoDS_Vertex&                      theLastVertex,
                                   double                                    theTolerance,
                                   RibbonMap                                 theRibbonMap,
                                   const Message_ProgressRange&              theRange = {})
{
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbonFace));
  if (aRibbon.IsNull() || !(theLag.Last > theLag.First) || !(theParameter.Last > theParameter.First)
      || theFirstVertex.IsNull() || theLastVertex.IsNull()
      || !(theTolerance >= Precision::Confusion()))
  {
    throw Standard_ConstructionError("Invalid torus generator edge supports");
  }
  const auto                aDomain = RectangularTorusTrim(theSourceTorus);
  const BRepAdaptor_Surface aSourceSupport(theSourceTorus), aTargetSupport(theTargetTorus),
    aRibbonSupport(theRibbonFace);
  const gp_Torus                     aSource = aSourceSupport.Torus();
  const TorusPlaneTrim::RibbonBounds aBounds(aRibbon);
  const gp_Vec                       aMotionAxis(theAxis.Direction());
  const auto                         aTransport = [&](const gp_Pnt& thePoint) {
    return thePoint.Rotated(theAxis, theOffset).Translated((theRise * theOffset) * aMotionAxis);
  };
  const Vector aCenter  = ToVector(gp_Vec(gp::Origin(), aSource.Location()));
  const Vector aSpindle = ToVector(gp_Vec(aSource.Axis().Direction()));
  const gp_Vec aX(aSource.Position().XDirection()), aY(aSource.Position().YDirection());
  const gp_Vec aNormal = aX.Crossed(aY);
  const Vector anInward0 =
    ToVector(aNormal.Crossed(std::cos(aDomain.U0) * aX + std::sin(aDomain.U0) * aY));
  const Vector anInward1 =
    ToVector((std::cos(aDomain.U1) * aX + std::sin(aDomain.U1) * aY).Crossed(aNormal));
  const double anAxialSign = std::sin(0.5 * (aDomain.V0 + aDomain.V1)) > 0. ? 1. : -1.;

  struct Node
  {
    double   Lag, Parameter, EvaluationError;
    gp_Pnt   Stationary, Position;
    gp_Pnt2d RibbonUV, TorusUV;
  };

  const auto aNode = [&](double theT) {
    const double       aParameter  = theBranch.Root(theT, theParameter.First, theParameter.Last);
    const auto         aValue      = theBranch.Evaluate(Jet(aParameter), Jet(theT));
    const gp_Pnt       aStationary = Point(aValue.Recontact);
    const gp_Pnt2d     aTorusUV    = TorusParametersInRectangle(aSource, aDomain, aStationary);
    const gp_Pnt2d     aRibbonUV   = theRibbonMap(aParameter, theOffset + theT);
    const gp_Pnt       aPosition   = aTargetSupport.Value(aTorusUV.X(), aTorusUV.Y());
    const TopAbs_State aState =
      BRepClass_FaceClassifier(theSourceTorus, aTorusUV, Precision::PConfusion()).State();
    if ((aState != TopAbs_IN && aState != TopAbs_ON)
        || aPosition.Distance(aTransport(aStationary)) > 0.1 * theTolerance
        || aRibbonUV.X() < aRibbonSupport.FirstUParameter() - Precision::PConfusion()
        || aRibbonUV.X() > aRibbonSupport.LastUParameter() + Precision::PConfusion()
        || aRibbonUV.Y() < aRibbonSupport.FirstVParameter() - Precision::PConfusion()
        || aRibbonUV.Y() > aRibbonSupport.LastVParameter() + Precision::PConfusion()
        || aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y()).Distance(aPosition) > 0.5 * theTolerance)
    {
      throw Standard_ConstructionError("Generator recontact leaves its torus or ribbon support");
    }
    return Node{theT,
                aParameter,
                EnclosureRadius(aValue.Recontact),
                aStationary,
                aPosition,
                aRibbonUV,
                aTorusUV};
  };
  const Node aStart = aNode(theLag.First), anEnd = aNode(theLag.Last);
  if (aStart.Position.Distance(BRep_Tool::Pnt(theFirstVertex)) > theTolerance
      || anEnd.Position.Distance(BRep_Tool::Pnt(theLastVertex)) > theTolerance)
  {
    throw Standard_ConstructionError("Torus generator edge misses a shared endpoint");
  }
  using Span = std::pair<Node, Node>;
  NCollection_LinearVector<Span> aStack;
  NCollection_LinearVector<Node> aNodes;
  aStack.Append(Span(aStart, anEnd));
  aNodes.Append(aStart);
  while (!aStack.IsEmpty())
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const Span aSpan = aStack.Last();
    aStack.EraseLast();
    const Node&      aFirst = aSpan.first;
    const Node&      aLast  = aSpan.second;
    const Interval   aT(aFirst.Lag, aLast.Lag), aH = Interval(aLast.Lag) - Interval(aFirst.Lag);
    const Interval   aD(std::min(aFirst.Parameter, aLast.Parameter),
                        std::max(aFirst.Parameter, aLast.Parameter));
    constexpr double aMaxRootError = 1.e-7;
    const auto       anInitial =
      theBranch.Evaluate(Jet(aD + Interval(-aMaxRootError, aMaxRootError), 1.), Jet(aT));
    const double aSpeed = TorusPlaneTrim::DerivativeNorm(anInitial.Recontact);
    const double aRootError =
      std::min(aMaxRootError, 0.25 * theTolerance / std::max(aSpeed, Precision::Confusion()));
    const Interval aTubeD  = aD + Interval(-aRootError, aRootError);
    const Interval aSlope  = (Interval(aLast.Parameter) - Interval(aFirst.Parameter)) / aH;
    const auto     aAcross = theBranch.Evaluate(Jet(aTubeD, 1.), Jet(aT));
    const auto     aAlong  = theBranch.Evaluate(Jet(aD, aSlope, 0.), Jet(aT, 1., 0.));
    const double   anEndpointResidual =
      std::max(theBranch.Evaluate(Jet(aFirst.Parameter), Jet(aFirst.Lag)).Equation.Value.AbsMax(),
               theBranch.Evaluate(Jet(aLast.Parameter), Jet(aLast.Lag)).Equation.Value.AbsMax());
    const double aResidualBound =
      (Interval(anEndpointResidual) + aH * aH * 0.125 * Interval(aAlong.Equation.Second.AbsMax()))
        .High;
    const Interval aFp        = aAcross.Equation.Derivative;
    const double   aLower     = std::max(aFp.Low, -aFp.High);
    bool           isAccepted = false;
    if (aLower > 0. && aResidualBound < (Interval(aLower) * Interval(aRootError)).Low)
    {
      const Interval aFt     = theBranch.Evaluate(Jet(aTubeD), Jet(aT, 1.)).Equation.Derivative;
      const Vector   aTube   = theBranch.Evaluate(Jet(aTubeD, -aFt / aFp), Jet(aT, 1.)).Recontact;
      const Vector   aRadial = aTube - aCenter;
      const Jet      anAxial = Dot(aRadial, aSpindle);
      const Vector   aTransverse = aRadial - anAxial * aSpindle;
      const Jet      aRadialExtent =
        Dot(aTransverse, aTransverse) - aSource.MajorRadius() * aSource.MajorRadius();
      const auto isInDomain = [](const Jet& theValue) {
        // Both endpoints have already been classified on the trimmed face.
        return theValue.Value.Low >= 0. || theValue.Derivative.Low > 0.
               || theValue.Derivative.High < 0.;
      };
      Vector aCurvature;
      for (int anIndex = 0; anIndex < 3; ++anIndex)
      {
        aCurvature[anIndex].Derivative = aAlong.Recontact[anIndex].Second;
      }
      const double aSpatialError =
        (Interval(aRootError) * Interval(TorusPlaneTrim::DerivativeNorm(aAcross.Recontact))
         + aH * aH * 0.125 * Interval(TorusPlaneTrim::DerivativeNorm(aCurvature)))
          .High
        + std::max(aTransport(aFirst.Stationary).Distance(aFirst.Position),
                   aTransport(aLast.Stationary).Distance(aLast.Position))
        + std::max(aFirst.EvaluationError, aLast.EvaluationError) + 1.e-12;
      const double aDU         = std::abs(aLast.TorusUV.X() - aFirst.TorusUV.X());
      const double aDV         = std::abs(aLast.TorusUV.Y() - aFirst.TorusUV.Y());
      const double aMinor      = aSource.MinorRadius();
      const double aTorusError = ((aSource.MajorRadius() + aMinor) * aDU * aDU
                                  + 2. * aMinor * aDU * aDV + aMinor * aDV * aDV)
                                   / 8.
                                 + 1.e-12;
      isAccepted =
        isInDomain(Dot(aRadial, anInward0)) && isInDomain(Dot(aRadial, anInward1))
        && isInDomain(anAxialSign * anAxial) && isInDomain(aRadialExtent)
        && aSpatialError < theTolerance && aTorusError < theTolerance
        && aBounds.Error(aFirst.RibbonUV, aLast.RibbonUV, aFirst.Position, aLast.Position)
             < theTolerance;
    }
    if (isAccepted)
    {
      aNodes.Append(aLast);
      continue;
    }
    const double aMid = 0.5 * (aFirst.Lag + aLast.Lag);
    if (aNodes.Size() + aStack.Size() > 32768 || !(aMid > aFirst.Lag && aMid < aLast.Lag))
    {
      throw Standard_ConstructionError("Torus generator edge exceeds certified fitting capacity");
    }
    const Node aMiddle = aNode(aMid);
    aStack.Append(Span(aMiddle, aLast));
    aStack.Append(Span(aFirst, aMiddle));
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), aTorusPoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const Node& aCurrent   = aNodes[anIndex - 1];
    aPoints(anIndex)       = aCurrent.Position;
    aRibbonPoints(anIndex) = aCurrent.RibbonUV;
    aTorusPoints(anIndex)  = aCurrent.TorusUV;
    aKnots(anIndex)        = aCurrent.Lag;
    aMults(anIndex)        = anIndex == 1 || anIndex == aCount ? 2 : 1;
  }
  const occ::handle<Geom_BSplineCurve>   aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aRibbonCurve = new Geom2d_BSplineCurve(aRibbonPoints,
                                                                                aKnots,
                                                                                aMults,
                                                                                1),
                                         aTorusCurve =
                                           new Geom2d_BSplineCurve(aTorusPoints, aKnots, aMults, 1);
  BRepBuilderAPI_MakeEdge                anEdgeBuilder(aCurve,
                                                       theFirstVertex,
                                                       theLastVertex,
                                                       theLag.First,
                                                       theLag.Last);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not construct generator torus edge");
  }
  const TopoDS_Edge anEdge = anEdgeBuilder.Edge();
  BRep_Builder      aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbonFace, theTolerance);
  aBuilder.UpdateEdge(anEdge, aTorusCurve, theTargetTorus, theTolerance);
  aBuilder.Range(anEdge, theRibbonFace, theLag.First, theLag.Last);
  aBuilder.Range(anEdge, theTargetTorus, theLag.First, theLag.Last);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  aBuilder.UpdateVertex(theFirstVertex, theTolerance);
  aBuilder.UpdateVertex(theLastVertex, theTolerance);
  return anEdge;
}

//! Refine the intersection of two stationary generator orbit keys inside
//! brackets isolated by finite visibility changes. A join is accepted only
//! if the generators coincide after applying the recovered signed motion.
template <class FirstGenerator, class SecondGenerator>
GeneratorJoin RefineGeneratorJoin(const FirstGenerator&  theFirst,
                                  const SecondGenerator& theSecond,
                                  const gp_Ax1&          theAxis,
                                  double                 theRise,
                                  OrbitInterval          theFirstRange,
                                  OrbitInterval          theSecondRange,
                                  double                 theTolerance)
{
  if (!(theFirstRange.First < theFirstRange.Last && theSecondRange.First < theSecondRange.Last
        && std::isfinite(theRise) && theRise != 0.))
  {
    throw Standard_ConstructionError("Invalid contact join brackets");
  }
  const gp_Ax2 aFrame(theAxis.Location(), theAxis.Direction());
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Vec anX(aFrame.XDirection()), anY(aFrame.YDirection());
  const auto   aDerivative = [](const Vector& theValue) {
    return gp_Vec(theValue[0].Derivative.Mid(),
                  theValue[1].Derivative.Mid(),
                  theValue[2].Derivative.Mid());
  };
  double aFirst  = 0.5 * (theFirstRange.First + theFirstRange.Last);
  double aSecond = 0.5 * (theSecondRange.First + theSecondRange.Last);
  for (int anIteration = 0; anIteration < 48; ++anIteration)
  {
    const Vector aFirstValue  = theFirst(Jet(aFirst, 1.));
    const Vector aSecondValue = theSecond(Jet(aSecond, 1.));
    const gp_Pnt aP = Point(aFirstValue), aQ = Point(aSecondValue);
    const double aLag   = gp_Vec(aP, aQ).Dot(anOmega) / theRise;
    const gp_Pnt aMoved = aP.Rotated(theAxis, aLag).Translated((theRise * aLag) * anOmega);
    const gp_Vec aResidual(aQ, aMoved);
    const gp_Vec aVelocity    = ContactVelocity::Screw(theAxis, theRise).At(aMoved);
    const gp_Vec aPDerivative = aDerivative(aFirstValue);
    const gp_Vec aQDerivative = aDerivative(aSecondValue);
    const gp_Vec aColumn0 =
      aPDerivative.Rotated(theAxis, aLag) - (aPDerivative.Dot(anOmega) / theRise) * aVelocity;
    const gp_Vec aColumn1 = (aQDerivative.Dot(anOmega) / theRise) * aVelocity - aQDerivative;
    const double aDet =
      aColumn0.Dot(anX) * aColumn1.Dot(anY) - aColumn0.Dot(anY) * aColumn1.Dot(anX);
    if (!std::isfinite(aDet) || std::abs(aDet) <= gp::Resolution())
    {
      throw Standard_ConstructionError("Contact join is not transverse in orbit coordinates");
    }
    const double aRoundoff = 256. * std::numeric_limits<double>::epsilon()
                             * std::max({1., aP.XYZ().Modulus(), aQ.XYZ().Modulus()});
    if (aResidual.Magnitude() <= std::max(aRoundoff, std::min(1.e-11, 0.01 * theTolerance)))
    {
      return {aFirst, aSecond, aLag, aP, aQ};
    }
    const double aStep0 =
      (aResidual.Dot(anY) * aColumn1.Dot(anX) - aResidual.Dot(anX) * aColumn1.Dot(anY)) / aDet;
    const double aStep1 =
      (aResidual.Dot(anX) * aColumn0.Dot(anY) - aResidual.Dot(anY) * aColumn0.Dot(anX)) / aDet;
    bool isAccepted = false;
    for (double aScale = 1.; aScale >= 1. / 1024.; aScale *= 0.5)
    {
      const double anUpdated0 = aFirst + aScale * aStep0;
      const double anUpdated1 = aSecond + aScale * aStep1;
      if (!(anUpdated0 > theFirstRange.First && anUpdated0 < theFirstRange.Last
            && anUpdated1 > theSecondRange.First && anUpdated1 < theSecondRange.Last))
      {
        continue;
      }
      const gp_Pnt anUpdatedP   = Point(theFirst(Jet(anUpdated0)));
      const gp_Pnt anUpdatedQ   = Point(theSecond(Jet(anUpdated1)));
      const double anUpdatedLag = gp_Vec(anUpdatedP, anUpdatedQ).Dot(anOmega) / theRise;
      if (anUpdatedP.Rotated(theAxis, anUpdatedLag)
            .Translated((theRise * anUpdatedLag) * anOmega)
            .Distance(anUpdatedQ)
          < aResidual.Magnitude())
      {
        aFirst     = anUpdated0;
        aSecond    = anUpdated1;
        isAccepted = true;
        break;
      }
    }
    if (!isAccepted)
    {
      throw Standard_ConstructionError("Could not refine bracketed contact join");
    }
  }
  throw Standard_ConstructionError("Contact join did not converge");
}

//! Continue a plane recontact with signed lag as independent parameter.
//! This avoids the vanishing temporal derivative at a limiting rim event.
template <class Generator>
class LagPlaneBranch
{
public:
  LagPlaneBranch(const Generator& theGenerator,
                 const gp_Pln&    thePlane,
                 const gp_Ax1&    theAxis,
                 double           theRise,
                 double           theLow,
                 double           theHigh,
                 bool             isNegative)
      : myBranch(theGenerator,
                 thePlane,
                 theAxis,
                 theRise,
                 isNegative ? -1.99 : 0.000001,
                 isNegative ? -0.000001 : 1.99),
        myLow(theLow),
        myHigh(theHigh),
        mySign(isNegative ? -1. : 1.)
  {
    if (!(theHigh > theLow))
    {
      throw Standard_ConstructionError("Invalid generator recontact bracket");
    }
  }

  auto Evaluate(const Jet& theLag, const Jet& theGeneratorParameter) const
  {
    return myBranch.Evaluate(theGeneratorParameter, mySign * theLag);
  }

  double Root(double theLag) const
  {
    return SolveBracketedRoot(
      [&](const Jet& theParameter) { return Evaluate(Jet(theLag), theParameter).Equation; },
      myLow,
      myHigh);
  }

  const gp_Pln& Plane() const { return myBranch.Plane(); }

  const gp_Ax1& Axis() const { return myBranch.Axis(); }

  double Rise() const { return myBranch.Rise(); }

private:
  ImplicitPlaneBranch<Generator> myBranch;
  double                         myLow, myHigh, mySign;
};

//! Adapt the scaled rim-plane continuation to lag magnitude as its curve
//! parameter, retaining the original screw for endpoint placement.
class ScaledRimPlaneBranch
{
public:
  ScaledRimPlaneBranch(const gp_Torus& theTorus,
                       const gp_Pln&   thePlane,
                       const gp_Ax1&   theAxis,
                       double          theRise,
                       const gp_Pnt&   theSeed,
                       double          theSignedLag)
      : myBranch(theTorus,
                 thePlane,
                 theSignedLag > 0. ? gp_Ax1(theAxis.Location(), theAxis.Direction().Reversed())
                                   : theAxis,
                 theRise,
                 theSeed,
                 std::abs(theSignedLag)),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myAxis(theAxis),
        myPlane(thePlane),
        myRise(theRise)
  {
  }

  TorusPlaneTrim::Evaluation Evaluate(const Jet& theLag, const Jet& theK) const
  {
    auto aValue      = myBranch.Evaluate(theK, theLag);
    aValue.Generator = aValue.Generator + myOrigin;
    aValue.Recontact = aValue.Recontact + myOrigin;
    return aValue;
  }

  double Root(double theLag) const { return myBranch.Root(theLag); }

  const gp_Ax1& Axis() const { return myAxis; }

  const gp_Pln& Plane() const { return myPlane; }

  double Rise() const { return myRise; }

private:
  TorusPlaneTrim::Branch myBranch;
  Vector                 myOrigin;
  gp_Ax1                 myAxis;
  gp_Pln                 myPlane;
  double                 myRise;
};

//! Certified simultaneous spatial and pcurve fit of a plane recontact.
//! The stationary plane is transported by the time offset for terminal exits.
template <class Branch, class RibbonMap>
TopoDS_Edge MakeMappedPlaneEdge(const Branch&                theBranch,
                                const TopoDS_Face&           theSourcePlaneFace,
                                const TopoDS_Face&           theTargetPlaneFace,
                                const TopoDS_Face&           theRibbonFace,
                                double                       theFirst,
                                double                       theLast,
                                double                       theTimeOffset,
                                const TopoDS_Vertex&         theFirstVertex,
                                const TopoDS_Vertex&         theLastVertex,
                                double                       theTolerance,
                                RibbonMap                    theRibbonMap,
                                const Message_ProgressRange& theRange = {})
{
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbonFace));
  if (aRibbon.IsNull() || !(theLast > theFirst) || !(theTolerance >= Precision::Confusion())
      || theFirstVertex.IsNull() || theLastVertex.IsNull())
  {
    throw Standard_ConstructionError("Invalid implicit plane edge supports");
  }
  const auto                aSector = TorusPlaneTrim::VerifiedCapSector(theSourcePlaneFace);
  const BRepAdaptor_Surface aPlaneSupport(theTargetPlaneFace), aRibbonSupport(theRibbonFace);
  const gp_Pln              aPlane       = aPlaneSupport.Plane();
  const gp_Pln              aSourcePlane = BRepAdaptor_Surface(theSourcePlaneFace).Plane();
  const gp_Pln              anExpectedPlane =
    aSourcePlane.Rotated(theBranch.Axis(), theTimeOffset)
      .Translated((theTimeOffset * theBranch.Rise()) * gp_Vec(theBranch.Axis().Direction()));
  const double aRoundoff =
    256. * std::numeric_limits<double>::epsilon()
    * std::max({1., aPlane.Location().XYZ().Modulus(), anExpectedPlane.Location().XYZ().Modulus()});
  if (theBranch.Plane().Distance(aSourcePlane.Location()) > aRoundoff
      || gp_Vec(theBranch.Plane().Axis().Direction())
             .Crossed(gp_Vec(aSourcePlane.Axis().Direction()))
             .Magnitude()
           > 256. * std::numeric_limits<double>::epsilon()
      || aPlane.Distance(anExpectedPlane.Location()) > aRoundoff
      || gp_Vec(aPlane.Axis().Direction())
             .Crossed(gp_Vec(anExpectedPlane.Axis().Direction()))
             .Magnitude()
           > 256. * std::numeric_limits<double>::epsilon())
  {
    throw Standard_ConstructionError(
      "Implicit plane edge does not match its source and target planes");
  }
  const auto   aTargetSector = TorusPlaneTrim::VerifiedCapSector(theTargetPlaneFace);
  const gp_Pnt anExpectedCenter =
    aSector.Center.Rotated(theBranch.Axis(), theTimeOffset)
      .Translated((theTimeOffset * theBranch.Rise()) * gp_Vec(theBranch.Axis().Direction()));
  const gp_Vec     anExpectedSide0   = aSector.Inward0.Rotated(theBranch.Axis(), theTimeOffset),
                   anExpectedSide1   = aSector.Inward1.Rotated(theBranch.Axis(), theTimeOffset);
  constexpr double anAngularRoundoff = 256. * std::numeric_limits<double>::epsilon();
  const bool       hasDirectSides =
    (aTargetSector.Inward0 - anExpectedSide0).Magnitude() < anAngularRoundoff
    && (aTargetSector.Inward1 - anExpectedSide1).Magnitude() < anAngularRoundoff;
  const bool hasSwappedSides =
    (aTargetSector.Inward1 - anExpectedSide0).Magnitude() < anAngularRoundoff
    && (aTargetSector.Inward0 - anExpectedSide1).Magnitude() < anAngularRoundoff;
  if (!(hasDirectSides || hasSwappedSides)
      || aTargetSector.Center.Distance(anExpectedCenter) > aRoundoff
      || std::abs(aTargetSector.Radius - aSector.Radius) > aRoundoff)
  {
    throw Standard_ConstructionError("Implicit plane trim is not the transported source sector");
  }
  const TorusPlaneTrim::RibbonBounds aBounds(aRibbon);
  const auto                         aTransport = [&](const gp_Pnt& thePoint) {
    return thePoint.Rotated(theBranch.Axis(), theTimeOffset)
      .Translated((theTimeOffset * theBranch.Rise()) * gp_Vec(theBranch.Axis().Direction()));
  };

  struct Node
  {
    double   U, Lag, EvaluationError;
    gp_Pnt   Stationary, Position;
    gp_Pnt2d RibbonUV, PlaneUV;
  };

  const auto aNode = [&](double theU) {
    const double aLag             = theBranch.Root(theU);
    const Vector aStationaryValue = theBranch.Evaluate(Jet(theU), Jet(aLag)).Recontact;
    const gp_Pnt aStationary      = Point(aStationaryValue);
    const gp_Pnt aTransported     = aTransport(aStationary);
    double       aU, aV;
    ElSLib::Parameters(aPlane, aTransported, aU, aV);
    const gp_Pnt       aPosition = aPlaneSupport.Value(aU, aV);
    const gp_Pnt2d     aPlaneUV(aU, aV), aRibbonUV = theRibbonMap(theU, aLag);
    const TopAbs_State aState =
      BRepClass_FaceClassifier(theTargetPlaneFace, aPlaneUV, Precision::PConfusion()).State();
    if (aTransported.Distance(aPosition) > Precision::Confusion()
        || (aState != TopAbs_IN && aState != TopAbs_ON)
        || aRibbonUV.X() < aRibbonSupport.FirstUParameter() - Precision::PConfusion()
        || aRibbonUV.X() > aRibbonSupport.LastUParameter() + Precision::PConfusion()
        || aRibbonUV.Y() < aRibbonSupport.FirstVParameter() - Precision::PConfusion()
        || aRibbonUV.Y() > aRibbonSupport.LastVParameter() + Precision::PConfusion()
        || aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y()).Distance(aPosition) > 0.5 * theTolerance)
    {
      throw Standard_ConstructionError("Implicit plane recontact leaves its supports");
    }
    return Node{theU,
                aLag,
                EnclosureRadius(aStationaryValue),
                aStationary,
                aPosition,
                aRibbonUV,
                aPlaneUV};
  };
  const Node aStart = aNode(theFirst), anEnd = aNode(theLast);
  if (aStart.Position.Distance(BRep_Tool::Pnt(theFirstVertex)) > theTolerance
      || anEnd.Position.Distance(BRep_Tool::Pnt(theLastVertex)) > theTolerance)
  {
    throw Standard_ConstructionError("Implicit plane edge misses shared endpoints");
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
    const Node aPrevious =
      anIndex == 0 ? aStart : aNode(theFirst + (theLast - theFirst) * anIndex / 16.);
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
    const Node&      aFirst = aSpan.first;
    const Node&      aLast  = aSpan.second;
    const Interval   aU(aFirst.U, aLast.U), aH = Interval(aLast.U) - Interval(aFirst.U);
    const Interval   aT(std::min(aFirst.Lag, aLast.Lag), std::max(aFirst.Lag, aLast.Lag));
    constexpr double aMaxRootError   = 1.e-7;
    const Interval   anInitialTube   = aT + Interval(-aMaxRootError, aMaxRootError);
    const auto       anInitialAcross = theBranch.Evaluate(Jet(aU), Jet(anInitialTube, 1.));
    const double     aSpeed          = TorusPlaneTrim::DerivativeNorm(anInitialAcross.Recontact);
    const double     aRootError =
      std::min(aMaxRootError, 0.25 * theTolerance / std::max(aSpeed, Precision::Confusion()));
    const Interval aTT     = aT + Interval(-aRootError, aRootError);
    const Interval aSlope  = (Interval(aLast.Lag) - Interval(aFirst.Lag)) / aH;
    const auto     aAcross = theBranch.Evaluate(Jet(aU), Jet(aTT, 1.));
    const auto     aAlong  = theBranch.Evaluate(Jet(aU, 1., 0.), Jet(aT, aSlope, 0.));
    const Interval aMiddle = theBranch
                               .Evaluate(Jet((Interval(aFirst.U) + Interval(aLast.U)) * 0.5),
                                         Jet((Interval(aFirst.Lag) + Interval(aLast.Lag)) * 0.5))
                               .Equation.Value;
    const double   anEndpointResidual =
      std::max(theBranch.Evaluate(Jet(aFirst.U), Jet(aFirst.Lag)).Equation.Value.AbsMax(),
               theBranch.Evaluate(Jet(aLast.U), Jet(aLast.Lag)).Equation.Value.AbsMax());
    const double aResidualBound = std::min(
      (Interval(aMiddle.AbsMax()) + aH * 0.5 * Interval(aAlong.Equation.Derivative.AbsMax())).High,
      (Interval(anEndpointResidual) + aH * aH * 0.125 * Interval(aAlong.Equation.Second.AbsMax()))
        .High);
    const Interval aFt    = aAcross.Equation.Derivative;
    const double   aLower = std::max(aFt.Low, -aFt.High);
    const bool     hasRoot =
      aLower > 0. && aResidualBound < (Interval(aLower) * Interval(aRootError)).Low;
    bool   isAccepted = false, isInDomain = false;
    double aSpatialError = 0., aLiftError = 0.;
    if (hasRoot)
    {
      const auto   aPartial = theBranch.Evaluate(Jet(aU, 1.), Jet(aTT)).Equation.Derivative;
      const auto   aTube    = theBranch.Evaluate(Jet(aU, 1.), Jet(aTT, -aPartial / aFt)).Recontact;
      const Vector aRadial  = aTube - ToVector(gp_Vec(gp::Origin(), aSector.Center));
      const double aRadius  = aSector.Radius - Precision::Confusion();
      Vector       aResidual;
      for (int anIndex = 0; anIndex < 3; ++anIndex)
      {
        aResidual[anIndex].Derivative = aAlong.Recontact[anIndex].Second;
      }
      aSpatialError =
        (Interval(aRootError) * Interval(TorusPlaneTrim::DerivativeNorm(aAcross.Recontact))
         + aH * aH * 0.125 * Interval(TorusPlaneTrim::DerivativeNorm(aResidual)))
          .High
        + std::max(aTransport(aFirst.Stationary).Distance(aFirst.Position),
                   aTransport(aLast.Stationary).Distance(aLast.Position))
        + std::max(aFirst.EvaluationError, aLast.EvaluationError) + 1.e-12;
      const auto aSide0     = Dot(aRadial, ToVector(aSector.Inward0));
      const auto aSide1     = Dot(aRadial, ToVector(aSector.Inward1));
      const auto aRadius2   = Dot(aRadial, aRadial);
      const auto isMonotone = [](const Jet& theValue) {
        return theValue.Derivative.Low > 0. || theValue.Derivative.High < 0.;
      };
      isInDomain = (aSide0.Value.Low > Precision::Confusion() || isMonotone(aSide0))
                   && (aSide1.Value.Low > Precision::Confusion() || isMonotone(aSide1))
                   && (aRadius2.Value.High < aRadius * aRadius || isMonotone(aRadius2));
      aLiftError = aBounds.Error(aFirst.RibbonUV, aLast.RibbonUV, aFirst.Position, aLast.Position);
      isAccepted = isInDomain && aSpatialError < theTolerance && aLiftError < theTolerance;
    }
    if (isAccepted)
    {
      aNodes.Append(aLast);
      continue;
    }
    const double aMid = 0.5 * (aFirst.U + aLast.U);
    if (aNodes.Size() + aStack.Size() > 32768 || !(aMid > aFirst.U && aMid < aLast.U))
    {
      char aMessage[256];
      std::snprintf(aMessage,
                    sizeof(aMessage),
                    "Implicit plane edge cannot certify span [%.17g,%.17g], root=%d domain=%d "
                    "spatial=%g lift=%g",
                    aFirst.U,
                    aLast.U,
                    int(hasRoot),
                    int(isInDomain),
                    aSpatialError,
                    aLiftError);
      throw Standard_ConstructionError(aMessage);
    }
    const Node aMiddleNode = aNode(aMid);
    aStack.Append(Span(aMiddleNode, aLast));
    aStack.Append(Span(aFirst, aMiddleNode));
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), aPlanePoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const Node& aCurrent   = aNodes[anIndex - 1];
    aPoints(anIndex)       = aCurrent.Position;
    aRibbonPoints(anIndex) = aCurrent.RibbonUV;
    aPlanePoints(anIndex)  = aCurrent.PlaneUV;
    aKnots(anIndex)        = aCurrent.U;
    aMults(anIndex)        = anIndex == 1 || anIndex == aCount ? 2 : 1;
  }
  const occ::handle<Geom_BSplineCurve>   aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aRibbonCurve = new Geom2d_BSplineCurve(aRibbonPoints,
                                                                                aKnots,
                                                                                aMults,
                                                                                1),
                                         aPlaneCurve =
                                           new Geom2d_BSplineCurve(aPlanePoints, aKnots, aMults, 1);
  if (theRange.UserBreak())
  {
    return {};
  }
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aCurve, theFirstVertex, theLastVertex, theFirst, theLast);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not construct implicit plane edge");
  }
  const TopoDS_Edge anEdge = anEdgeBuilder.Edge();
  BRep_Builder      aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbonFace, theTolerance);
  aBuilder.UpdateEdge(anEdge, aPlaneCurve, theTargetPlaneFace, theTolerance);
  aBuilder.Range(anEdge, theRibbonFace, theFirst, theLast);
  aBuilder.Range(anEdge, theTargetPlaneFace, theFirst, theLast);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  aBuilder.UpdateVertex(theFirstVertex, theTolerance);
  aBuilder.UpdateVertex(theLastVertex, theTolerance);
  return anEdge;
}

template <class Generator>
TopoDS_Edge MakeImplicitPlaneEdge(const ImplicitPlaneBranch<Generator>& theBranch,
                                  const TopoDS_Face&                    theSourcePlaneFace,
                                  const TopoDS_Face&                    theTargetPlaneFace,
                                  const TopoDS_Face&                    theRibbonFace,
                                  double                                theFirst,
                                  double                                theLast,
                                  double                                theTimeOffset,
                                  const TopoDS_Vertex&                  theFirstVertex,
                                  const TopoDS_Vertex&                  theLastVertex,
                                  double                                theTolerance,
                                  const Message_ProgressRange&          theRange = {})
{
  return MakeMappedPlaneEdge(
    theBranch,
    theSourcePlaneFace,
    theTargetPlaneFace,
    theRibbonFace,
    theFirst,
    theLast,
    theTimeOffset,
    theFirstVertex,
    theLastVertex,
    theTolerance,
    [&](double theU, double theLag) { return gp_Pnt2d(theU, theTimeOffset + theLag); },
    theRange);
}

//! A radial generator parameterized by its physical distance from the axis.
class RadialGenerator
{
public:
  RadialGenerator(const gp_Pnt& theCenter, const gp_Dir& theDirection)
      : myCenter(ToVector(gp_Vec(gp::Origin(), theCenter))),
        myDirection(ToVector(gp_Vec(theDirection)))
  {
  }

  Vector Evaluate(const Jet& theRadius) const { return myCenter + theRadius * myDirection; }

private:
  Vector myCenter, myDirection;
};

//! Recontact of a radial line with a torus near its planar rim. At a fixed
//! meridian d, the axial equation eliminates the source radius exactly;
//! the remaining radial equation has an isolated signed-lag root.
class RadialTorusBranch
{
public:
  struct Evaluation
  {
    Jet    Equation, Radius;
    Vector Recontact;
  };

  RadialTorusBranch(const gp_Pnt&   theBase,
                    const gp_Dir&   theRadial,
                    const gp_Torus& theTorus,
                    const gp_Ax1&   theAxis,
                    double          theRise,
                    double          theLagLow,
                    double          theLagHigh)
      : myBase(ToVector(gp_Vec(gp::Origin(), theBase))),
        myRadial(ToVector(gp_Vec(theRadial))),
        mySpindle(ToVector(gp_Vec(theTorus.Axis().Direction()))),
        myOmega(ToVector(gp_Vec(theAxis.Direction()))),
        myOrigin(ToVector(gp_Vec(gp::Origin(), theAxis.Location()))),
        myMajor(theTorus.MajorRadius()),
        myMinor(theTorus.MinorRadius()),
        myRise(theRise),
        myLow(theLagLow),
        myHigh(theLagHigh),
        myAxis(theAxis),
        myTorus(theTorus)
  {
    const double aRoundoff =
      256. * std::numeric_limits<double>::epsilon()
      * std::max({1., theBase.XYZ().Modulus(), theTorus.Location().XYZ().Modulus()});
    if (!(myMajor > myMinor && myMinor > 0. && myLow < myHigh && myLow >= -2. && myHigh < 0.)
        || !std::isfinite(theRise)
        || theBase.Distance(
             theTorus.Location().Translated(-myMinor * gp_Vec(theTorus.Axis().Direction())))
             > aRoundoff)
    {
      throw Standard_ConstructionError("Invalid radial torus recontact supports");
    }
  }

  Evaluation Evaluate(const Jet& theD, const Jet& theLag) const
  {
    const auto aRotate = [&](const Vector& theVector) {
      const Vector aAxial = Dot(theVector, myOmega) * myOmega;
      const Vector aPerp  = theVector - aAxial;
      return aAxial + Series(theLag, 0, false) * aPerp
             + Series(theLag, 1, true) * Cross(myOmega, aPerp);
    };
    const Vector aP = myOrigin + aRotate(myBase - myOrigin) + (myRise * theLag) * myOmega - myBase;
    const Vector aD = aRotate(myRadial);
    const Jet    anAxial     = myMinor * theD * theD * Series(theD, 2, false);
    const Jet    aRadial     = myMajor + myMinor * Series(theD, 1, true);
    const Jet    aRadius     = (anAxial - Dot(mySpindle, aP)) / Dot(mySpindle, aD);
    const Vector aQ          = aP + aRadius * aD;
    const Vector aTransverse = aQ - anAxial * mySpindle;
    return {Dot(aTransverse, aTransverse) - aRadial * aRadial, aRadius, myBase + aQ};
  }

  double Root(double theD) const
  {
    return SolveBracketedRoot(
      [&](const Jet& theLag) { return Evaluate(Jet(theD), theLag).Equation; },
      myLow,
      myHigh);
  }

  const gp_Ax1& Axis() const { return myAxis; }

  const gp_Torus& Torus() const { return myTorus; }

  double Rise() const { return myRise; }

private:
  Vector   myBase, myRadial, mySpindle, myOmega, myOrigin;
  double   myMajor, myMinor, myRise, myLow, myHigh;
  gp_Ax1   myAxis;
  gp_Torus myTorus;
};

//! Fit the common radial ribbon / terminal torus boundary. Certify the
//! implicit lag, both spatial lifts, and the unwrapped source torus domain.
inline TopoDS_Edge MakeRadialTorusEdge(const RadialTorusBranch&     theBranch,
                                       const TopoDS_Face&           theSourceTorus,
                                       const TopoDS_Face&           theTargetTorus,
                                       const TopoDS_Face&           theRibbonFace,
                                       double                       theLastD,
                                       double                       theTimeOffset,
                                       const TopoDS_Vertex&         theFirstVertex,
                                       const TopoDS_Vertex&         theLastVertex,
                                       double                       theTolerance,
                                       const Message_ProgressRange& theRange = {})
{
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbonFace));
  if (aRibbon.IsNull() || !(theLastD > 0. && theLastD < 2.)
      || !(theTolerance >= Precision::Confusion()) || theFirstVertex.IsNull()
      || theLastVertex.IsNull())
  {
    throw Standard_ConstructionError("Invalid radial torus edge inputs");
  }
  const auto                aDomain       = BRepSolidSweep::RectangularTorusTrim(theSourceTorus),
                            aTargetDomain = BRepSolidSweep::RectangularTorusTrim(theTargetTorus);
  const BRepAdaptor_Surface aSupport(theTargetTorus), aRibbonSupport(theRibbonFace);
  const gp_Torus aSource = BRepAdaptor_Surface(theSourceTorus).Torus(), aTarget = aSupport.Torus();
  const gp_Torus anExpected =
    aSource.Rotated(theBranch.Axis(), theTimeOffset)
      .Translated((theTimeOffset * theBranch.Rise()) * gp_Vec(theBranch.Axis().Direction()));
  const double aRoundoff =
    256. * std::numeric_limits<double>::epsilon()
    * std::max({1., aTarget.Location().XYZ().Modulus(), anExpected.Location().XYZ().Modulus()});
  const auto isSameTorus = [&](const gp_Torus& theFirst, const gp_Torus& theSecond) {
    return theFirst.Location().Distance(theSecond.Location()) < aRoundoff
           && std::abs(theFirst.MajorRadius() - theSecond.MajorRadius()) < aRoundoff
           && std::abs(theFirst.MinorRadius() - theSecond.MinorRadius()) < aRoundoff
           && (gp_Vec(theFirst.Position().XDirection()) - gp_Vec(theSecond.Position().XDirection()))
                  .Magnitude()
                < 256. * std::numeric_limits<double>::epsilon()
           && (gp_Vec(theFirst.Position().YDirection()) - gp_Vec(theSecond.Position().YDirection()))
                  .Magnitude()
                < 256. * std::numeric_limits<double>::epsilon()
           && (gp_Vec(theFirst.Axis().Direction()) - gp_Vec(theSecond.Axis().Direction()))
                  .Magnitude()
                < 256. * std::numeric_limits<double>::epsilon();
  };
  if (!isSameTorus(aSource, theBranch.Torus()) || !isSameTorus(aTarget, anExpected)
      || std::abs(aDomain.U0 - aTargetDomain.U0) > Precision::PConfusion()
      || std::abs(aDomain.U1 - aTargetDomain.U1) > Precision::PConfusion()
      || std::abs(aDomain.V0 - aTargetDomain.V0) > Precision::PConfusion()
      || std::abs(aDomain.V1 - aTargetDomain.V1) > Precision::PConfusion()
      || theLastD > aDomain.V1 - aDomain.V0
      || std::abs(aDomain.V0 - 1.5 * std::acos(-1.)) > Precision::PConfusion())
  {
    throw Standard_ConstructionError("Radial torus edge must preserve the transported chart");
  }
  const gp_Vec aX(aSource.Position().XDirection()), aY(aSource.Position().YDirection());
  const gp_Vec aNormal = aX.Crossed(aY);
  const Vector anInward0 =
    ToVector(aNormal.Crossed(std::cos(aDomain.U0) * aX + std::sin(aDomain.U0) * aY));
  const Vector anInward1 =
    ToVector((std::cos(aDomain.U1) * aX + std::sin(aDomain.U1) * aY).Crossed(aNormal));
  const Vector                       aCenter = ToVector(gp_Vec(gp::Origin(), aSource.Location()));
  const TorusPlaneTrim::RibbonBounds aBounds(aRibbon);
  const auto                         aTransport = [&](const gp_Pnt& thePoint) {
    return thePoint.Rotated(theBranch.Axis(), theTimeOffset)
      .Translated((theTimeOffset * theBranch.Rise()) * gp_Vec(theBranch.Axis().Direction()));
  };

  struct Node
  {
    double   D, Lag, EvaluationError;
    gp_Pnt   Stationary, Position;
    gp_Pnt2d RibbonUV, TorusUV;
  };

  const auto aNode = [&](double theD) {
    const double   aLag        = theBranch.Root(theD);
    const auto     aRoot       = theBranch.Evaluate(Jet(theD), Jet(aLag));
    const gp_Pnt   aStationary = Point(aRoot.Recontact);
    const gp_Pnt2d aSourceUV =
      BRepSolidSweep::TorusParametersInRectangle(aSource, aDomain, aStationary);
    const gp_Pnt2d aTorusUV(aSourceUV.X(), aDomain.V0 + theD),
      aRibbonUV(aRoot.Radius.Value.Mid(), theTimeOffset + aLag);
    const gp_Pnt       aPosition = aSupport.Value(aTorusUV.X(), aTorusUV.Y());
    const TopAbs_State aState =
      BRepClass_FaceClassifier(theTargetTorus, aTorusUV, Precision::PConfusion()).State();
    if (std::abs(aSourceUV.Y() - aTorusUV.Y()) > 0.1 * theTolerance / aSource.MinorRadius()
        || aPosition.Distance(aTransport(aStationary)) > Precision::Confusion()
        || (aState != TopAbs_IN && aState != TopAbs_ON)
        || aRibbonUV.X() < aRibbonSupport.FirstUParameter() - Precision::PConfusion()
        || aRibbonUV.X() > aRibbonSupport.LastUParameter() + Precision::PConfusion()
        || aRibbonUV.Y() < aRibbonSupport.FirstVParameter() - Precision::PConfusion()
        || aRibbonUV.Y() > aRibbonSupport.LastVParameter() + Precision::PConfusion()
        || aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y()).Distance(aPosition) > 0.5 * theTolerance)
    {
      throw Standard_ConstructionError("Radial torus recontact leaves a support");
    }
    return Node{theD,
                aLag,
                EnclosureRadius(aRoot.Recontact),
                aStationary,
                aPosition,
                aRibbonUV,
                aTorusUV};
  };
  const Node aStart = aNode(0.), anEnd = aNode(theLastD);
  if (aStart.Position.Distance(BRep_Tool::Pnt(theFirstVertex)) > theTolerance
      || anEnd.Position.Distance(BRep_Tool::Pnt(theLastVertex)) > theTolerance)
  {
    throw Standard_ConstructionError("Radial torus edge misses shared endpoints");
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
    const Node aPrevious = anIndex == 0 ? aStart : aNode(theLastD * anIndex / 16.);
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
    const Node&      aFirst = aSpan.first;
    const Node&      aLast  = aSpan.second;
    const Interval   aD(aFirst.D, aLast.D), aH = Interval(aLast.D) - Interval(aFirst.D);
    const Interval   aT(std::min(aFirst.Lag, aLast.Lag), std::max(aFirst.Lag, aLast.Lag));
    constexpr double aRootError = 1.e-7;
    const Interval   aTT        = aT + Interval(-aRootError, aRootError);
    const Interval   aSlope     = (Interval(aLast.Lag) - Interval(aFirst.Lag)) / aH;
    const auto       aAcross    = theBranch.Evaluate(Jet(aD), Jet(aTT, 1.));
    const auto       aAlong     = theBranch.Evaluate(Jet(aD, 1., 0.), Jet(aT, aSlope, 0.));
    const Interval   aMiddle = theBranch
                                 .Evaluate(Jet((Interval(aFirst.D) + Interval(aLast.D)) * 0.5),
                                           Jet((Interval(aFirst.Lag) + Interval(aLast.Lag)) * 0.5))
                                 .Equation.Value;
    const double     anEndpointResidual =
      std::max(theBranch.Evaluate(Jet(aFirst.D), Jet(aFirst.Lag)).Equation.Value.AbsMax(),
               theBranch.Evaluate(Jet(aLast.D), Jet(aLast.Lag)).Equation.Value.AbsMax());
    const double aResidualBound = std::min(
      (Interval(aMiddle.AbsMax()) + aH * 0.5 * Interval(aAlong.Equation.Derivative.AbsMax())).High,
      (Interval(anEndpointResidual) + aH * aH * 0.125 * Interval(aAlong.Equation.Second.AbsMax()))
        .High);
    const Interval aFt        = aAcross.Equation.Derivative;
    const double   aLower     = std::max(aFt.Low, -aFt.High);
    bool           isAccepted = false;
    if (aLower > 0. && aResidualBound < (Interval(aLower) * Interval(aRootError)).Low)
    {
      const auto   aTube   = theBranch.Evaluate(Jet(aD), Jet(aTT));
      const Vector aRadial = aTube.Recontact - aCenter;
      Vector       aResidual;
      for (int anIndex = 0; anIndex < 3; ++anIndex)
      {
        aResidual[anIndex].Derivative = aAlong.Recontact[anIndex].Second;
      }
      const double aError =
        (Interval(aRootError) * Interval(TorusPlaneTrim::DerivativeNorm(aAcross.Recontact))
         + aH * aH * 0.125 * Interval(TorusPlaneTrim::DerivativeNorm(aResidual)))
          .High
        + std::max(aTransport(aFirst.Stationary).Distance(aFirst.Position),
                   aTransport(aLast.Stationary).Distance(aLast.Position))
        + std::max(aFirst.EvaluationError, aLast.EvaluationError) + 1.e-12;
      const double aDU = std::abs(aLast.TorusUV.X() - aFirst.TorusUV.X()), aDV = aLast.D - aFirst.D;
      const double aMinor      = aSource.MinorRadius();
      const double aTorusError = ((aSource.MajorRadius() + aMinor) * aDU * aDU
                                  + 2. * aMinor * aDU * aDV + aMinor * aDV * aDV)
                                   / 8.
                                 + 1.e-12;
      isAccepted =
        Dot(aRadial, anInward0).Value.Low > Precision::Confusion()
        && Dot(aRadial, anInward1).Value.Low > Precision::Confusion()
        && aTube.Radius.Value.Low > aRibbonSupport.FirstUParameter()
        && aTube.Radius.Value.High < aRibbonSupport.LastUParameter() && aError < theTolerance
        && aTorusError < theTolerance
        && aBounds.Error(aFirst.RibbonUV, aLast.RibbonUV, aFirst.Position, aLast.Position)
             < theTolerance;
    }
    if (isAccepted)
    {
      aNodes.Append(aLast);
      continue;
    }
    const double aMid = 0.5 * (aFirst.D + aLast.D);
    if (aNodes.Size() + aStack.Size() > 32768 || !(aMid > aFirst.D && aMid < aLast.D))
    {
      throw Standard_ConstructionError("Radial torus edge exceeds certified fitting capacity");
    }
    const Node aMiddleNode = aNode(aMid);
    aStack.Append(Span(aMiddleNode, aLast));
    aStack.Append(Span(aFirst, aMiddleNode));
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), aTorusPoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const Node& aCurrent   = aNodes[anIndex - 1];
    aPoints(anIndex)       = aCurrent.Position;
    aRibbonPoints(anIndex) = aCurrent.RibbonUV;
    aTorusPoints(anIndex)  = aCurrent.TorusUV;
    aKnots(anIndex)        = aCurrent.D;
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
                                         aTorusCurve =
                                           new Geom2d_BSplineCurve(aTorusPoints, aKnots, aMults, 1);
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aCurve, theFirstVertex, theLastVertex, 0., theLastD);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not construct radial torus edge");
  }
  const TopoDS_Edge anEdge = anEdgeBuilder.Edge();
  BRep_Builder      aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbonFace, theTolerance);
  aBuilder.UpdateEdge(anEdge, aTorusCurve, theTargetTorus, theTolerance);
  aBuilder.Range(anEdge, theRibbonFace, 0., theLastD);
  aBuilder.Range(anEdge, theTargetTorus, 0., theLastD);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  aBuilder.UpdateVertex(theFirstVertex, theTolerance);
  aBuilder.UpdateVertex(theLastVertex, theTolerance);
  return anEdge;
}
} // namespace SharpPlaneTrim
} // namespace BRepSolidSweep
#endif
