// Created for Open CASCADE Technology.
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

#ifndef _BRepSolidSweep_TorusPlaneTrim_HeaderFile
#define _BRepSolidSweep_TorusPlaneTrim_HeaderFile

#include "BRepSolidSweep_OrbitIntervals.hxx"

#include <Geom_BezierSurface.hxx>
#include <GeomConvert_BSplineSurfaceToBezierSurface.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_LinearVector.hxx>
#include <gp_Vec.hxx>
#include <gp_Circ.hxx>
#include <TopoDS_Wire.hxx>
#include <TopExp_Explorer.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>

namespace BRepSolidSweep
{
namespace TorusPlaneTrim
{
//! Outward-rounded arithmetic for the short analytic recontact branch.
struct Interval
{
  double Low;
  double High;

  Interval(double theValue = 0.0)
      : Low(theValue),
        High(theValue)
  {
  }

  Interval(double theLow, double theHigh)
      : Low(theLow),
        High(theHigh)
  {
  }

  double AbsMax() const { return std::max(std::abs(Low), std::abs(High)); }

  double Mid() const { return Low + (High - Low) * 0.5; }
};

inline Interval Enclose(double theLow, double theHigh)
{
  return {std::nextafter(theLow, -std::numeric_limits<double>::infinity()),
          std::nextafter(theHigh, std::numeric_limits<double>::infinity())};
}

inline Interval operator+(Interval theLeft, Interval theRight)
{
  return Enclose(theLeft.Low + theRight.Low, theLeft.High + theRight.High);
}

inline Interval operator-(Interval theLeft, Interval theRight)
{
  return Enclose(theLeft.Low - theRight.High, theLeft.High - theRight.Low);
}

inline Interval operator-(Interval theLeft)
{
  return {-theLeft.High, -theLeft.Low};
}

inline Interval operator*(Interval theLeft, Interval theRight)
{
  const auto aProducts = std::minmax({theLeft.Low * theRight.Low,
                                      theLeft.Low * theRight.High,
                                      theLeft.High * theRight.Low,
                                      theLeft.High * theRight.High});
  return Enclose(aProducts.first, aProducts.second);
}

inline Interval operator/(Interval theLeft, Interval theRight)
{
  if (theRight.Low <= 0.0 && theRight.High >= 0.0)
  {
    throw Standard_ConstructionError("Nonisolated torus plane interval");
  }
  return theLeft * Enclose(1.0 / theRight.High, 1.0 / theRight.Low);
}

inline Interval SquareRoot(Interval theLeft)
{
  if (!(theLeft.Low > 0.0))
  {
    throw Standard_ConstructionError("Unresolved torus contact discriminant");
  }
  return Enclose(std::sqrt(theLeft.Low), std::sqrt(theLeft.High));
}

//! Directional derivatives propagated through outward-rounded intervals.
//! Second derivatives are optional, for bounded interpolation along a span.
struct Jet
{
  Interval Value;
  Interval Derivative;
  Interval Second;
  bool     HasSecond = false;

  Jet(double theValue = 0.)
      : Value(theValue)
  {
  }

  Jet(Interval theValue, Interval theDerivative = {})
      : Value(theValue),
        Derivative(theDerivative)
  {
  }

  Jet(Interval theValue, Interval theDerivative, Interval theSecond)
      : Value(theValue),
        Derivative(theDerivative),
        Second(theSecond),
        HasSecond(true)
  {
  }
};

inline Jet operator+(Jet theLeft, Jet theRight)
{
  Jet aResult(theLeft.Value + theRight.Value, theLeft.Derivative + theRight.Derivative);
  if (theLeft.HasSecond || theRight.HasSecond)
  {
    aResult.Second    = theLeft.Second + theRight.Second;
    aResult.HasSecond = true;
  }
  return aResult;
}

inline Jet operator-(Jet theLeft, Jet theRight)
{
  Jet aResult(theLeft.Value - theRight.Value, theLeft.Derivative - theRight.Derivative);
  if (theLeft.HasSecond || theRight.HasSecond)
  {
    aResult.Second    = theLeft.Second - theRight.Second;
    aResult.HasSecond = true;
  }
  return aResult;
}

inline Jet operator-(Jet theLeft)
{
  Jet aResult(-theLeft.Value, -theLeft.Derivative);
  if (theLeft.HasSecond)
  {
    aResult.Second    = -theLeft.Second;
    aResult.HasSecond = true;
  }
  return aResult;
}

inline Jet operator*(Jet theLeft, Jet theRight)
{
  Jet aResult(theLeft.Value * theRight.Value,
              theLeft.Derivative * theRight.Value + theLeft.Value * theRight.Derivative);
  if (theLeft.HasSecond || theRight.HasSecond)
  {
    aResult.Second = theLeft.Second * theRight.Value + 2. * theLeft.Derivative * theRight.Derivative
                     + theLeft.Value * theRight.Second;
    aResult.HasSecond = true;
  }
  return aResult;
}

inline Jet operator/(Jet theLeft, Jet theRight)
{
  Jet aResult(theLeft.Value / theRight.Value,
              (theLeft.Derivative * theRight.Value - theLeft.Value * theRight.Derivative)
                / (theRight.Value * theRight.Value));
  if (theLeft.HasSecond || theRight.HasSecond)
  {
    aResult.Second    = (theLeft.Second - aResult.Value * theRight.Second
                         - 2. * aResult.Derivative * theRight.Derivative)
                        / theRight.Value;
    aResult.HasSecond = true;
  }
  return aResult;
}

inline Jet SquareRoot(Jet theLeft)
{
  const Interval aRoot = SquareRoot(theLeft.Value);
  Jet            aResult(aRoot, theLeft.Derivative / (2. * aRoot));
  if (theLeft.HasSecond)
  {
    aResult.Second = (theLeft.Second - 2. * aResult.Derivative * aResult.Derivative) / (2. * aRoot);
    aResult.HasSecond = true;
  }
  return aResult;
}

//! Eight alternating terms suffice on |x| <= 0.6 and twelve on |x| <= 2.
//! The first omitted term and its derivative in x are below 1e-14.
//! Enclose the larger factorials with outward-rounded multiplication.
inline Jet Series(Jet theX, int theOffset, bool theOdd)
{
  if (theX.Value.AbsMax() > 2.0)
  {
    throw Standard_ConstructionError("Torus plane series argument outside certified range");
  }
  // Coefficients do not depend on the interval. Keep their outward-rounded
  // enclosures once rather than rebuilding factorials for every root test.
  static const auto THE_COEFFICIENTS = []() {
    std::array<std::array<Interval, 12>, 4> aTable;
    for (int anOffset = 0; anOffset < 4; ++anOffset)
    {
      for (int anIndex = 0; anIndex < 12; ++anIndex)
      {
        const int      aFactorialIndex = 2 * anIndex + anOffset;
        const Interval aSign(anIndex % 2 == 0 ? 1. : -1.);
        if (aFactorialIndex <= 17)
        {
          double aFactorial = 1.;
          for (int aFactor = 2; aFactor <= aFactorialIndex; ++aFactor)
          {
            aFactorial *= aFactor;
          }
          aTable[anOffset][anIndex] = aSign / Interval(aFactorial);
        }
        else
        {
          Interval aFactorial = 1.;
          for (int aFactor = 2; aFactor <= aFactorialIndex; ++aFactor)
          {
            aFactorial = aFactorial * Interval(aFactor);
          }
          aTable[anOffset][anIndex] = aSign / aFactorial;
        }
      }
    }
    return aTable;
  }();
  if (theOffset < 0 || theOffset >= 4)
  {
    throw Standard_ConstructionError("Unsupported short trigonometric series");
  }
  const auto aCoefficient = [&](int theIndex) {
    return Jet(THE_COEFFICIENTS[theOffset][theIndex]);
  };
  const Jet aSquare  = theX * theX;
  const int aHighest = theX.Value.AbsMax() <= 0.6 ? 7 : 11;
  Jet       aResult  = aCoefficient(aHighest);
  for (int anIndex = aHighest - 1; anIndex >= 0; --anIndex)
  {
    aResult = aResult * aSquare + aCoefficient(anIndex);
  }
  if (theOdd)
  {
    aResult = aResult * theX;
  }
  const Interval aRemainder(-1.0e-14, 1.0e-14);
  if (theX.HasSecond)
  {
    const Interval aSecondRemainder(-2.e-14, 2.e-14);
    return {aResult.Value + aRemainder,
            aResult.Derivative + aRemainder * theX.Derivative,
            aResult.Second + aSecondRemainder * theX.Derivative * theX.Derivative
              + aRemainder * theX.Second};
  }
  return {aResult.Value + aRemainder, aResult.Derivative + aRemainder * theX.Derivative};
}

using Vector = std::array<Jet, 3>;

inline Vector ToVector(const gp_Vec& theVector)
{
  return {theVector.X(), theVector.Y(), theVector.Z()};
}

inline Vector operator+(const Vector& theLeft, const Vector& theRight)
{
  return {theLeft[0] + theRight[0], theLeft[1] + theRight[1], theLeft[2] + theRight[2]};
}

inline Vector operator-(const Vector& theLeft, const Vector& theRight)
{
  return {theLeft[0] - theRight[0], theLeft[1] - theRight[1], theLeft[2] - theRight[2]};
}

inline Vector operator*(Jet theLeft, const Vector& theRight)
{
  return {theLeft * theRight[0], theLeft * theRight[1], theLeft * theRight[2]};
}

inline Jet Dot(const Vector& theLeft, const Vector& theRight)
{
  return theLeft[0] * theRight[0] + theLeft[1] * theRight[1] + theLeft[2] * theRight[2];
}

inline Vector Cross(const Vector& theLeft, const Vector& theRight)
{
  return {theLeft[1] * theRight[2] - theLeft[2] * theRight[1],
          theLeft[2] * theRight[0] - theLeft[0] * theRight[2],
          theLeft[0] * theRight[1] - theLeft[1] * theRight[0]};
}

inline double DerivativeNorm(const Vector& theVector)
{
  return std::hypot(theVector[0].Derivative.AbsMax(),
                    theVector[1].Derivative.AbsMax(),
                    theVector[2].Derivative.AbsMax());
}

inline gp_Pnt Point(const Vector& theVector)
{
  return {theVector[0].Value.Mid(), theVector[1].Value.Mid(), theVector[2].Value.Mid()};
}

struct Evaluation
{
  Jet    Equation;
  Vector Generator;
  Vector Recontact;
};

//! Analytic front-rim torus contact, scaled with alpha=k*s and s=-lag.
//! The small positive root continues through s=0 without subtracting
//! coincident plane coordinates or dividing by the vanishing lag.
class Branch
{
public:
  Branch(const gp_Torus& theTorus,
         const gp_Pln&   thePlane,
         const gp_Ax1&   theAxis,
         double          theRise,
         const gp_Pnt&   theSeed,
         double          theSeedLag)
      : myTorus(theTorus),
        myPlane(thePlane),
        myAxis(theAxis),
        myRise(theRise),
        myEnd(theSeedLag)
  {
    const gp_Vec aCenter(theAxis.Location(), theTorus.Location());
    const gp_Vec anOmega(theAxis.Direction());
    gp_Vec       aNormal(theTorus.Axis().Direction());
    if (aNormal.Dot(gp_Vec(theTorus.Location(), thePlane.Location())) < 0.0)
    {
      aNormal.Reverse();
    }
    const gp_Vec aCapCenter = gp_Vec(theTorus.Location(), thePlane.Location());
    const double aRoundoff =
      256.0 * std::numeric_limits<double>::epsilon()
      * std::max({1.0, theTorus.MajorRadius(), aCapCenter.Magnitude(), aCenter.Magnitude()});
    if (!(theTorus.MajorRadius() > theTorus.MinorRadius() && theTorus.MinorRadius() > 0.0)
        || aNormal.Crossed(gp_Vec(thePlane.Axis().Direction())).Magnitude() > aRoundoff
        || std::abs(aCapCenter.Dot(aNormal) - theTorus.MinorRadius()) > aRoundoff
        || !(myEnd > 0.0 && myEnd <= 2.0))
    {
      throw Standard_ConstructionError("Expected a short ring torus to rim-plane branch");
    }
    myNormal         = ToVector(aNormal);
    myOmega          = ToVector(anOmega);
    myWorldOrigin    = ToVector(gp_Vec(gp::Origin(), theAxis.Location()));
    myCenter         = ToVector(gp_Vec(gp::Origin(), theTorus.Location())) - myWorldOrigin;
    myCenterVelocity = Cross(myOmega, myCenter) + theRise * myOmega;
    myK              = Dot(myNormal, myCenterVelocity);
    const gp_Vec aSeedOffset(theTorus.Location(), theSeed);
    const gp_Vec aRadial = aSeedOffset - aNormal.Dot(aSeedOffset) * aNormal;
    const double anAlpha =
      std::atan2(aRadial.Magnitude() - theTorus.MajorRadius(), aNormal.Dot(aSeedOffset));
    if (!(anAlpha > 0.0 && anAlpha < 0.5 * std::acos(-1.0)))
    {
      throw Standard_ConstructionError("Seed is outside short torus rim branch");
    }
    myEndK                = anAlpha / myEnd;
    const gp_Vec aL       = std::tan(anAlpha) * (anOmega.Crossed(aCenter) + theRise * anOmega)
                            + theTorus.MajorRadius() * aNormal.Crossed(anOmega);
    mySign                = aRadial.Dot(aNormal.Crossed(aL)) > 0.0 ? 1.0 : -1.0;
    const Evaluation aRim = Evaluate(Jet(0.0), Jet(0.0));
    const gp_Vec     aG0(theAxis.Location(), Point(aRim.Generator + myWorldOrigin));
    const gp_Vec anE0 = (aG0 - aCenter - theTorus.MinorRadius() * aNormal) / theTorus.MajorRadius();
    const double aA   = aNormal.Dot(aG0 - aG0.Dot(anOmega) * anOmega);
    const double aB   = anE0.Dot(anOmega.Crossed(aG0) + theRise * anOmega);
    const double aDiscriminant = aB * aB - theTorus.MinorRadius() * aA;
    if (!(aDiscriminant > 0.0 && aB > 0.0))
    {
      throw Standard_ConstructionError("No isolated positive rim limit");
    }
    myRimK = aA / (aB + std::sqrt(aDiscriminant));
    if (!(myRimK > 0.0 && myEndK > 0.0
          && 1.5 * std::max(myRimK, myEndK) * myEnd < 0.5 * std::acos(-1.0)))
    {
      throw Standard_ConstructionError("Invalid positive scaled recontact root");
    }
  }

  //! Check that the caller supplies the same analytic supports and screw as
  //! the scaled branch. The source chart may have a different angular origin.
  bool Matches(const gp_Torus& theTorus,
               const gp_Pln&   thePlane,
               const gp_Ax1&   theAxis,
               double          theRise) const
  {
    const double aRoundoff = 256.0 * std::numeric_limits<double>::epsilon()
                             * std::max({1.0,
                                         myTorus.Location().XYZ().Modulus(),
                                         myTorus.MajorRadius(),
                                         myAxis.Location().XYZ().Modulus()});
    return myTorus.Location().Distance(theTorus.Location()) < aRoundoff
           && std::abs(myTorus.MajorRadius() - theTorus.MajorRadius()) < aRoundoff
           && std::abs(myTorus.MinorRadius() - theTorus.MinorRadius()) < aRoundoff
           && gp_Vec(myTorus.Axis().Direction())
                  .Crossed(gp_Vec(theTorus.Axis().Direction()))
                  .Magnitude()
                < aRoundoff
           && myPlane.Distance(thePlane.Location()) < aRoundoff
           && gp_Vec(myPlane.Axis().Direction())
                  .Crossed(gp_Vec(thePlane.Axis().Direction()))
                  .Magnitude()
                < aRoundoff
           && myAxis.Location().Distance(theAxis.Location()) < aRoundoff
           && (gp_Vec(myAxis.Direction()) - gp_Vec(theAxis.Direction())).Magnitude() < aRoundoff
           && std::abs(myRise - theRise) < aRoundoff;
  }

  Evaluation Evaluate(Jet theK, Jet theS) const
  {
    const Jet    aAlpha    = theK * theS;
    const Jet    aSinAlpha = Series(aAlpha, 1, true);
    const Jet    aCosAlpha = Series(aAlpha, 0, false);
    const Vector aL0 =
      (aSinAlpha / aCosAlpha) * myCenterVelocity + myTorus.MajorRadius() * Cross(myNormal, myOmega);
    const Vector aL  = aL0 - Dot(aL0, myNormal) * myNormal;
    const Jet    aL2 = Dot(aL, aL);
    const Vector anE =
      (-myK / aL2) * aL + (mySign * SquareRoot(aL2 - myK * myK) / aL2) * Cross(myNormal, aL);
    const Vector aG = myCenter + (myTorus.MajorRadius() + myTorus.MinorRadius() * aSinAlpha) * anE
                      + (myTorus.MinorRadius() * aCosAlpha) * myNormal;
    const Vector aV = Cross(myOmega, aG) + myRise * myOmega;
    const Vector aRadial = aG - Dot(aG, myOmega) * myOmega;
    const Jet    aA      = Dot(myNormal, aRadial);
    const Jet    aB      = Dot(anE, aV);
    const Jet    aEquation =
      -myTorus.MinorRadius() * theK * theK * Series(aAlpha, 2, false) - aA * Series(theS, 2, false)
      + theK * (Series(aAlpha, 1, false) / aCosAlpha) * aB * Series(theS, 1, false)
      - (myRise * Dot(myNormal, myOmega)) * Series(theS, 3, true);
    const Vector aQ = Dot(aG, myOmega) * myOmega + Series(theS, 0, false) * aRadial
                      - Series(theS, 1, true) * Cross(myOmega, aRadial) - (myRise * theS) * myOmega;
    return {aEquation, aG, aQ};
  }

  double RimK() const { return myRimK; }

  double EndK() const { return myEndK; }

  double End() const { return myEnd; }

  gp_Pnt Generator(double theK, double theS) const
  {
    return Point(Evaluate(Jet(theK), Jet(theS)).Generator + myWorldOrigin);
  }

  gp_Pnt Recontact(double theK, double theS) const
  {
    return Point(Evaluate(Jet(theK), Jet(theS)).Recontact + myWorldOrigin);
  }

  double Root(double theS) const
  {
    if (!(theS >= 0.0 && theS <= myEnd))
    {
      throw Standard_ConstructionError("Scaled torus plane parameter outside branch");
    }
    double aLow = 0.5 * std::min(myEndK, myRimK), aHigh = 1.5 * std::max(myEndK, myRimK);
    if (!(Evaluate(Jet(aLow), Jet(theS)).Equation.Value.High < 0.0
          && Evaluate(Jet(aHigh), Jet(theS)).Equation.Value.Low > 0.0))
    {
      throw Standard_ConstructionError("Scaled torus plane root is not bracketed");
    }
    double aK = myRimK + (myEndK - myRimK) * theS / myEnd;
    for (int anIndex = 0; anIndex < 80; ++anIndex)
    {
      const auto aEvaluation = Evaluate(Jet(Interval(aK), 1.0), Jet(theS)).Equation;
      const auto aF          = aEvaluation.Value;
      if (aHigh - aLow < 1.0e-12 || (aF.Low <= 0.0 && aF.High >= 0.0))
      {
        return aK;
      }
      if (aF.High < 0.0)
      {
        aLow = aK;
      }
      else
      {
        aHigh = aK;
      }
      const double aNext = aK - aF.Mid() / aEvaluation.Derivative.Mid();
      aK                 = aNext > aLow && aNext < aHigh ? aNext : 0.5 * (aLow + aHigh);
    }
    throw Standard_ConstructionError("Scaled torus plane root did not converge");
  }

  //! Continuous root enclosure around a line in (s,k). Bound the residual
  //! in centered form to preserve cancellation of the two first derivatives.
  bool Certify(double theS0, double theS1, double theK0, double theK1, double theKError) const
  {
    if (!(0.0 <= theS0 && theS0 < theS1 && theS1 <= myEnd) || !(theKError > 0.0)
        || !std::isfinite(theKError) || !(std::min(theK0, theK1) > theKError))
    {
      throw Standard_ConstructionError("Invalid scaled torus plane interval");
    }
    const Interval aS(theS0, theS1);
    const Interval aK(std::min(theK0, theK1), std::max(theK0, theK1));
    const Interval aTube       = aK + Interval(-theKError, theKError);
    const auto     aDerivative = Evaluate(Jet(aTube, 1.0), Jet(aS)).Equation.Derivative;
    const Interval aH          = Interval(theS1) - Interval(theS0);
    const auto     aAlong =
      Evaluate(Jet(aK, (Interval(theK1) - Interval(theK0)) / aH), Jet(aS, 1.0)).Equation.Derivative;
    const auto aMiddle = Evaluate(Jet((Interval(theK0) + Interval(theK1)) * 0.5),
                                  Jet((Interval(theS0) + Interval(theS1)) * 0.5))
                           .Equation.Value;
    return aDerivative.Low > 0.0
           && (Interval(aMiddle.AbsMax()) + aH * 0.5 * Interval(aAlong.AbsMax())).High
                < (Interval(aDerivative.Low) * Interval(theKError)).Low;
  }

  Evaluation OnTube(double theS0, double theS1, double theK0, double theK1, double theError) const
  {
    const Interval aS(theS0, theS1);
    const Interval aK =
      Interval(std::min(theK0, theK1), std::max(theK0, theK1)) + Interval(-theError, theError);
    const Interval aGk = Evaluate(Jet(aK, 1.0), Jet(aS)).Equation.Derivative;
    const Interval aGs = Evaluate(Jet(aK), Jet(aS, 1.0)).Equation.Derivative;
    if (!(aGk.Low > 0.0))
    {
      throw Standard_ConstructionError("Nonisolated scaled recontact tube");
    }
    Evaluation aResult = Evaluate(Jet(aK, -aGs / aGk), Jet(aS, 1.0));
    aResult.Generator  = aResult.Generator + myWorldOrigin;
    aResult.Recontact  = aResult.Recontact + myWorldOrigin;
    return aResult;
  }

  //! Bound exact branch distance to the line between projected endpoint values.
  double ChordError(double        theS0,
                    double        theS1,
                    double        theK0,
                    double        theK1,
                    double        theKError,
                    const gp_Pnt& theQ0,
                    const gp_Pnt& theQ1) const
  {
    const Interval aS(theS0, theS1);
    const Interval aK(std::min(theK0, theK1), std::max(theK0, theK1));
    const Interval aH = Interval(theS1) - Interval(theS0);
    const auto     aAlong =
      Evaluate(Jet(aK, (Interval(theK1) - Interval(theK0)) / aH), Jet(aS, 1.0)).Recontact;
    const auto aAcross =
      Evaluate(Jet(aK + Interval(-theKError, theKError), 1.0), Jet(aS)).Recontact;
    const Vector aSecant =
      Jet(Interval(1.0) / aH)
      * (ToVector(gp_Vec(gp::Origin(), theQ1)) - ToVector(gp_Vec(gp::Origin(), theQ0)));
    Vector aResidual;
    for (int anIndex = 0; anIndex < 3; ++anIndex)
    {
      aResidual[anIndex].Derivative = aAlong[anIndex].Derivative - aSecant[anIndex].Value;
    }
    const double aProjectedError =
      std::max(Recontact(theK0, theS0).Distance(theQ0), Recontact(theK1, theS1).Distance(theQ1));
    return (Interval(theKError) * Interval(DerivativeNorm(aAcross))
            + aH * 0.5 * Interval(DerivativeNorm(aResidual)) + Interval(aProjectedError)
            + Interval(1.0e-12))
      .High;
  }

private:
  gp_Torus myTorus;
  gp_Pln   myPlane;
  gp_Ax1   myAxis;
  double   myRise;
  double   myEnd;
  double   myEndK;
  double   myRimK;
  Jet      myK;
  double   mySign;
  Vector   myNormal, myOmega, myCenter, myCenterVelocity, myWorldOrigin;
};

//! Conservative second-derivative bounds on each nonrational Bezier patch.
class RibbonBounds
{
public:
  explicit RibbonBounds(const occ::handle<Geom_BSplineSurface>& theRibbon)
      : myRibbon(theRibbon),
        myU(1, theRibbon->NbUKnots()),
        myV(1, theRibbon->NbVKnots()),
        myBounds(1, theRibbon->NbUKnots() - 1, 1, theRibbon->NbVKnots() - 1)
  {
    if (theRibbon->IsURational() || theRibbon->IsVRational() || theRibbon->IsUPeriodic()
        || theRibbon->IsVPeriodic())
    {
      throw Standard_ConstructionError("Expected nonrational nonperiodic fitted ribbon");
    }
    GeomConvert_BSplineSurfaceToBezierSurface aConvert(theRibbon);
    aConvert.UKnots(myU);
    aConvert.VKnots(myV);
    for (int aI = 1; aI <= aConvert.NbUPatches(); ++aI)
    {
      for (int aJ = 1; aJ <= aConvert.NbVPatches(); ++aJ)
      {
        const auto aPatch = aConvert.Patch(aI, aJ);
        const int  aP = aPatch->UDegree(), aQ = aPatch->VDegree();
        double     aUU = 0.0, aUV = 0.0, aVV = 0.0;
        for (int aUIndex = 1; aUIndex <= aPatch->NbUPoles(); ++aUIndex)
        {
          for (int aVIndex = 1; aVIndex <= aPatch->NbVPoles(); ++aVIndex)
          {
            if (aUIndex + 2 <= aPatch->NbUPoles())
            {
              aUU = std::max(
                aUU,
                (gp_Vec(aPatch->Pole(aUIndex + 1, aVIndex), aPatch->Pole(aUIndex + 2, aVIndex))
                 - gp_Vec(aPatch->Pole(aUIndex, aVIndex), aPatch->Pole(aUIndex + 1, aVIndex)))
                  .Magnitude());
            }
            if (aVIndex + 2 <= aPatch->NbVPoles())
            {
              aVV = std::max(
                aVV,
                (gp_Vec(aPatch->Pole(aUIndex, aVIndex + 1), aPatch->Pole(aUIndex, aVIndex + 2))
                 - gp_Vec(aPatch->Pole(aUIndex, aVIndex), aPatch->Pole(aUIndex, aVIndex + 1)))
                  .Magnitude());
            }
            if (aUIndex + 1 <= aPatch->NbUPoles() && aVIndex + 1 <= aPatch->NbVPoles())
            {
              aUV = std::max(
                aUV,
                (gp_Vec(aPatch->Pole(aUIndex, aVIndex + 1), aPatch->Pole(aUIndex + 1, aVIndex + 1))
                 - gp_Vec(aPatch->Pole(aUIndex, aVIndex), aPatch->Pole(aUIndex + 1, aVIndex)))
                  .Magnitude());
            }
          }
        }
        myBounds(aI, aJ) = {aP * (aP - 1.0) * aUU, aP * aQ * aUV, aQ * (aQ - 1.0) * aVV};
      }
    }
  }

  //! Bound the difference between the linear 3D edge and the ribbon lifted
  //! from its linear pcurve. Split at every crossed surface knot.
  double Error(const gp_Pnt2d& theUV0,
               const gp_Pnt2d& theUV1,
               const gp_Pnt&   theP0,
               const gp_Pnt&   theP1) const
  {
    NCollection_LinearVector<double> aCuts;
    aCuts.Append(0.0);
    aCuts.Append(1.0);
    const double aDU = theUV1.X() - theUV0.X(), aDV = theUV1.Y() - theUV0.Y();
    const auto   addCuts =
      [&](const NCollection_Array1<double>& theKnots, double theStart, double theDelta) {
        if (theDelta == 0.0)
        {
          return;
        }
        for (int anIndex = theKnots.Lower() + 1; anIndex < theKnots.Upper(); ++anIndex)
        {
          const double aT = (theKnots(anIndex) - theStart) / theDelta;
          if (aT > 0.0 && aT < 1.0)
          {
            aCuts.Append(aT);
          }
        }
      };
    addCuts(myU, theUV0.X(), aDU);
    addCuts(myV, theUV0.Y(), aDV);
    std::sort(aCuts.begin(), aCuts.end());
    const auto indexAt = [](const NCollection_Array1<double>& theKnots, double theValue) {
      for (int anIndex = theKnots.Lower(); anIndex < theKnots.Upper(); ++anIndex)
      {
        if (theValue >= theKnots(anIndex) && theValue <= theKnots(anIndex + 1))
        {
          return anIndex;
        }
      }
      throw Standard_ConstructionError("Complement pcurve outside fitted ribbon domain");
    };
    const auto errorAt = [&](double theT) {
      const gp_Pnt aPoint = theP0.Translated(theT * gp_Vec(theP0, theP1));
      return aPoint.Distance(myRibbon->Value(theUV0.X() + theT * aDU, theUV0.Y() + theT * aDV));
    };
    double anError = 0.0;
    for (size_t anIndex = 1; anIndex < aCuts.Size(); ++anIndex)
    {
      const double aT0 = aCuts[anIndex - 1], aT1 = aCuts[anIndex];
      if (aT0 == aT1)
      {
        continue;
      }
      const double aMid   = 0.5 * (aT0 + aT1);
      const int    aI     = indexAt(myU, theUV0.X() + aMid * aDU),
                   aJ     = indexAt(myV, theUV0.Y() + aMid * aDV);
      const double aU     = (aT1 - aT0) * std::abs(aDU) / (myU(aI + 1) - myU(aI));
      const double aV     = (aT1 - aT0) * std::abs(aDV) / (myV(aJ + 1) - myV(aJ));
      const auto&  aBound = myBounds(aI, aJ);
      anError =
        std::max(anError,
                 std::max(errorAt(aT0), errorAt(aT1))
                   + (aU * aU * aBound[0] + 2.0 * aU * aV * aBound[1] + aV * aV * aBound[2]) / 8.0
                   + 1.0e-12);
    }
    return anError;
  }

private:
  occ::handle<Geom_BSplineSurface>          myRibbon;
  NCollection_Array1<double>                myU, myV;
  NCollection_Array2<std::array<double, 3>> myBounds;
};

//! The exact front cap in this branch is a circular sector with two radial
//! edges. Verify its actual trim before using the convex domain certificate.
struct CapSector
{
  gp_Pnt Center;
  gp_Vec Inward0;
  gp_Vec Inward1;
  double Radius;
};

inline CapSector VerifiedCapSector(const TopoDS_Face& theFace)
{
  const BRepAdaptor_Surface aSurface(theFace);
  if (aSurface.GetType() != GeomAbs_Plane || !BRepCheck_Analyzer(theFace).IsValid())
  {
    throw Standard_ConstructionError("Expected a valid planar sector cap");
  }
  TopExp_Explorer aWires(theFace, TopAbs_WIRE);
  if (!aWires.More())
  {
    throw Standard_ConstructionError("Sector cap has no wire");
  }
  const TopoDS_Wire aWire = TopoDS::Wire(aWires.Current());
  aWires.Next();
  if (aWires.More())
  {
    throw Standard_ConstructionError("Sector cap has multiple wires");
  }

  struct Arc
  {
    gp_Pnt First, Last, Middle;
    double Span;
  };

  std::optional<gp_Circ>                              aCircle;
  NCollection_LinearVector<Arc>                       anArcs;
  NCollection_LinearVector<std::pair<gp_Pnt, gp_Pnt>> aLines;
  for (TopExp_Explorer anIt(aWire, TopAbs_EDGE); anIt.More(); anIt.Next())
  {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anIt.Current()));
    const double            aFirst = aCurve.FirstParameter(), aLast = aCurve.LastParameter();
    if (aCurve.GetType() == GeomAbs_Circle && aLast - aFirst > 0.
        && aLast - aFirst < std::acos(-1.0))
    {
      const gp_Circ aCurrent = aCurve.Circle();
      if (aCircle
          && (aCurrent.Location().Distance(aCircle->Location()) > Precision::Confusion()
              || std::abs(aCurrent.Radius() - aCircle->Radius()) > Precision::Confusion()
              || !aCurrent.Axis().Direction().IsParallel(aCircle->Axis().Direction(),
                                                         Precision::Angular())))
      {
        throw Standard_ConstructionError("Sector cap circular edges have different supports");
      }
      if (!aCircle)
      {
        aCircle = aCurrent;
      }
      anArcs.Append({aCurve.Value(aFirst),
                     aCurve.Value(aLast),
                     aCurve.Value(0.5 * (aFirst + aLast)),
                     aLast - aFirst});
    }
    else if (aCurve.GetType() == GeomAbs_Line)
    {
      aLines.Append(std::make_pair(aCurve.Value(aFirst), aCurve.Value(aLast)));
    }
    else
    {
      throw Standard_ConstructionError("Cap is not a circular sector");
    }
  }
  if (!aCircle || aLines.Size() != 2 || anArcs.IsEmpty())
  {
    throw Standard_ConstructionError("Cap is not a circular sector with two radial edges");
  }
  const gp_Pnt aCenter    = aCircle->Location();
  const auto   aRadialEnd = [&](const std::pair<gp_Pnt, gp_Pnt>& theLine) {
    gp_Pnt anEnd;
    if (theLine.first.Distance(aCenter) <= Precision::Confusion())
    {
      anEnd = theLine.second;
    }
    else if (theLine.second.Distance(aCenter) <= Precision::Confusion())
    {
      anEnd = theLine.first;
    }
    else
    {
      throw Standard_ConstructionError("Sector line does not meet circle center");
    }
    if (std::abs(anEnd.Distance(aCenter) - aCircle->Radius()) > Precision::Confusion())
    {
      throw Standard_ConstructionError("Sector radial line does not meet the circle");
    }
    return anEnd;
  };
  const gp_Pnt aArc0 = aRadialEnd(aLines[0]), aArc1 = aRadialEnd(aLines[1]);
  const gp_Vec aRay0 = gp_Vec(aCenter, aArc0).Normalized();
  const gp_Vec aRay1 = gp_Vec(aCenter, aArc1).Normalized();
  const double aSpan = aRay0.Angle(aRay1);
  if (!(aSpan > Precision::Angular() && aSpan < std::acos(-1.0) - Precision::Angular()))
  {
    throw Standard_ConstructionError("Invalid circular sector span");
  }
  const gp_Vec anAxis = aRay0.Crossed(aRay1).Normalized();
  const double anAngularTolerance =
    std::max(Precision::Angular(), Precision::Confusion() / aCircle->Radius());
  const auto aParameter = [&](const gp_Pnt& thePoint) {
    const gp_Vec aRay(aCenter, thePoint);
    const double anAngle = std::atan2(anAxis.Dot(aRay0.Crossed(aRay)), aRay0.Dot(aRay));
    if (anAngle < -anAngularTolerance || anAngle > aSpan + anAngularTolerance)
    {
      throw Standard_ConstructionError("Sector circular edge is outside its radial span");
    }
    return std::clamp(anAngle, 0., aSpan);
  };
  NCollection_LinearVector<std::pair<double, double>> anIntervals;
  for (const Arc& anArc : anArcs)
  {
    const double aFirst = aParameter(anArc.First), aLast = aParameter(anArc.Last);
    const double aLow = std::min(aFirst, aLast), aHigh = std::max(aFirst, aLast);
    const double aMiddle = aParameter(anArc.Middle);
    if (std::abs((aHigh - aLow) - anArc.Span) > anAngularTolerance
        || std::abs(aMiddle - 0.5 * (aLow + aHigh)) > anAngularTolerance)
    {
      throw Standard_ConstructionError("Sector circular edge has inconsistent coverage");
    }
    anIntervals.Append({aLow, aHigh});
  }
  std::sort(anIntervals.begin(), anIntervals.end());
  double aCovered = 0.;
  for (const auto& anInterval : anIntervals)
  {
    if (std::abs(anInterval.first - aCovered) > anAngularTolerance)
    {
      throw Standard_ConstructionError("Sector circular edges leave a gap or overlap");
    }
    aCovered = anInterval.second;
  }
  if (std::abs(aCovered - aSpan) > anAngularTolerance)
  {
    throw Standard_ConstructionError("Sector circular edges do not cover the radial span");
  }
  const gp_Pnt aMid = aCenter.Translated(aCircle->Radius() * (aRay0 + aRay1).Normalized());
  const gp_Vec aNormal(aSurface.Plane().Axis().Direction());
  gp_Vec       anInward0 = aNormal.Crossed(gp_Vec(aCenter, aArc0)).Normalized();
  gp_Vec       anInward1 = aNormal.Crossed(gp_Vec(aCenter, aArc1)).Normalized();
  const gp_Vec aMiddle(aCenter, aMid);
  if (anInward0.Dot(aMiddle) < 0.0)
  {
    anInward0.Reverse();
  }
  if (anInward1.Dot(aMiddle) < 0.0)
  {
    anInward1.Reverse();
  }
  return {aCenter, anInward0, anInward1, aCircle->Radius()};
}

inline bool InSectorTube(const Vector& thePoint, const CapSector& theSector)
{
  const Vector aRadial  = thePoint - ToVector(gp_Vec(gp::Origin(), theSector.Center));
  const auto   aRadius2 = Dot(aRadial, aRadial);
  const double aMargin  = Precision::Confusion();
  return Dot(aRadial, ToVector(theSector.Inward0)).Value.Low > aMargin
         && Dot(aRadial, ToVector(theSector.Inward1)).Value.Low > aMargin
         && (aRadius2.Value.High < (theSector.Radius - aMargin) * (theSector.Radius - aMargin)
             || aRadius2.Derivative.High < 0.0);
}

//! Fit a synchronized pcurve on the actual cone or torus for an existing endpoint
//! boundary. Each span is bounded by the two spatial chord errors and the
//! projection residual; sharing the input edge preserves its topology.
//! Bound the second derivative on a nonrational Bezier arc in the original
//! knot parameter. All points in the derivative curve lie in the convex
//! hull of its control differences, including extrema inside the span.
inline double BezierSecondDerivativeBound(const occ::handle<Geom_BezierCurve>& theArc,
                                          double                               theWidth)
{
  const int aDegree = theArc->Degree();
  double    aBound  = 0.0;
  for (int aPole = 1; aPole <= aDegree - 1; ++aPole)
  {
    const gp_Vec aFirst(theArc->Pole(aPole), theArc->Pole(aPole + 1));
    const gp_Vec aSecond(theArc->Pole(aPole + 1), theArc->Pole(aPole + 2));
    aBound = std::max(aBound, (aSecond - aFirst).Magnitude());
  }
  return aDegree * (aDegree - 1) * aBound / (theWidth * theWidth);
}

inline bool AttachRevolvedPCurve(const TopoDS_Edge&           theEdge,
                                 const TopoDS_Face&           theFace,
                                 double                       theTolerance,
                                 const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return false;
  }
  if (!std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || BRep_Tool::Tolerance(theEdge) > theTolerance)
  {
    throw Standard_ConstructionError("Invalid endpoint pcurve tolerance");
  }
  const BRepAdaptor_Curve   aCurve(theEdge);
  const BRepAdaptor_Surface aSupport(theFace);
  const auto                aDomain    = RectangularRevolvedTrim(theFace);
  const bool                isTorus    = aSupport.GetType() == GeomAbs_Torus;
  const bool                isCylinder = aSupport.GetType() == GeomAbs_Cylinder;
  const gp_Torus            aTorus     = isTorus ? aSupport.Torus() : gp_Torus();
  const gp_Cylinder         aCylinder  = isCylinder ? aSupport.Cylinder() : gp_Cylinder();
  const gp_Cone             aCone      = isTorus || isCylinder ? gp_Cone() : aSupport.Cone();
  const double              aSin       = isTorus || isCylinder ? 0.0 : std::sin(aCone.SemiAngle());
  const double aRadiusBound   = isTorus ? aTorus.MajorRadius() + aTorus.MinorRadius()
                                : isCylinder
                                  ? aCylinder.Radius()
                                  : std::max(std::abs(aCone.RefRadius() + aDomain.V0 * aSin),
                                             std::abs(aCone.RefRadius() + aDomain.V1 * aSin));
  const double aMixedBound    = isTorus ? aTorus.MinorRadius() : std::abs(aSin);
  const double aMeridianBound = isTorus ? aTorus.MinorRadius() : 0.0;
  const auto   aSpline =
    aCurve.GetType() == GeomAbs_BSplineCurve ? aCurve.BSpline() : occ::handle<Geom_BSplineCurve>();
  if ((!aSpline.IsNull()
       && ((aSpline->Degree() > 3 && aSpline->Degree() != 5) || aSpline->IsRational()))
      || (aSpline.IsNull() && aCurve.GetType() != GeomAbs_Circle
          && aCurve.GetType() != GeomAbs_Line))
  {
    throw Standard_ConstructionError("Unsupported endpoint boundary curve");
  }

  struct Node
  {
    double   Parameter;
    gp_Pnt2d UV;
    double   Residual;
  };

  const auto aNode = [&](double theParameter) {
    const gp_Pnt aPoint = aCurve.Value(theParameter);
    double       aU, aV;
    if (isTorus)
    {
      ElSLib::Parameters(aTorus, aPoint, aU, aV);
    }
    else if (isCylinder)
    {
      ElSLib::Parameters(aCylinder, aPoint, aU, aV);
    }
    else
    {
      ElSLib::Parameters(aCone, aPoint, aU, aV);
    }
    const double aTurn = 2.0 * std::acos(-1.0);
    aU += aTurn * std::round((0.5 * (aDomain.U0 + aDomain.U1) - aU) / aTurn);
    if (isTorus)
    {
      aV += aTurn * std::round((0.5 * (aDomain.V0 + aDomain.V1) - aV) / aTurn);
    }
    aU = std::clamp(aU, aDomain.U0, aDomain.U1);
    aV = std::clamp(aV, aDomain.V0, aDomain.V1);
    return Node{theParameter, gp_Pnt2d(aU, aV), aPoint.Distance(aSupport.Value(aU, aV))};
  };
  NCollection_LinearVector<Node> aNodes;
  aNodes.Append(aNode(aCurve.FirstParameter()));
  // An exact source iso curve requires only an affine pcurve. Prove its
  // spatial agreement before accepting it; otherwise retain the bounded
  // subdivision used for fitted generators. This also avoids thousands of
  // unnecessary pcurve spans on the original rim circles.
  bool hasExactIso = false;
  if (aSpline.IsNull())
  {
    Node       aFirstNode = aNodes.Last(), aLastNode = aNode(aCurve.LastParameter());
    const bool isConstantU =
      std::abs(aFirstNode.UV.X() - aLastNode.UV.X()) <= Precision::PConfusion();
    const bool isConstantV =
      std::abs(aFirstNode.UV.Y() - aLastNode.UV.Y()) <= Precision::PConfusion();
    if (isConstantU != isConstantV)
    {
      if (isConstantU)
      {
        const double aU = 0.5 * (aFirstNode.UV.X() + aLastNode.UV.X());
        aFirstNode.UV.SetX(aU);
        aLastNode.UV.SetX(aU);
      }
      else
      {
        const double aV = 0.5 * (aFirstNode.UV.Y() + aLastNode.UV.Y());
        aFirstNode.UV.SetY(aV);
        aLastNode.UV.SetY(aV);
      }
      const double aSpan = aLastNode.Parameter - aFirstNode.Parameter;
      const double aRate =
        (isConstantU ? aLastNode.UV.Y() - aFirstNode.UV.Y() : aLastNode.UV.X() - aFirstNode.UV.X())
        / aSpan;
      if (aCurve.GetType() == GeomAbs_Line && !isTorus && isConstantU)
      {
        // Both lifts are affine in the existing edge parameter.
        hasExactIso = std::max(aCurve.Value(aFirstNode.Parameter)
                                 .Distance(aSupport.Value(aFirstNode.UV.X(), aFirstNode.UV.Y())),
                               aCurve.Value(aLastNode.Parameter)
                                 .Distance(aSupport.Value(aLastNode.UV.X(), aLastNode.UV.Y())))
                        + 1.e-12
                      < theTolerance;
      }
      else if (aCurve.GetType() == GeomAbs_Circle && (isTorus || isConstantV))
      {
        gp_Pnt aPoint, aIsoPoint;
        gp_Vec aTangent, aDU, aDV, aDUU, aDVV, aDUV;
        aCurve.D1(aFirstNode.Parameter, aPoint, aTangent);
        aSupport.D2(aFirstNode.UV.X(), aFirstNode.UV.Y(), aIsoPoint, aDU, aDV, aDUU, aDVV, aDUV);
        const gp_Pnt aCenter          = aCurve.Circle().Location();
        const gp_Pnt anIsoCenter      = aIsoPoint.Translated(isConstantU ? aDVV : aDUU);
        const gp_Vec anIsoUnitTangent = (aRate > 0. ? 1. : -1.) * (isConstantU ? aDV : aDU);
        const double aError =
          aCenter.Distance(anIsoCenter)
          + (gp_Vec(aCenter, aPoint) - gp_Vec(anIsoCenter, aIsoPoint)).Magnitude()
          + (aTangent - anIsoUnitTangent).Magnitude()
          + std::abs(std::abs(aRate) - 1.) * aSpan * anIsoUnitTangent.Magnitude();
        hasExactIso = aError + 1.e-12 < theTolerance;
      }
      if (hasExactIso)
      {
        aNodes[0] = aFirstNode;
        aNodes.Append(aLastNode);
      }
    }
  }
  const auto aFit = [&](double theEnd, double theD2) {
    using Span = std::pair<Node, Node>;
    NCollection_LinearVector<Span> aStack;
    aStack.Append(Span(aNodes.Last(), aNode(theEnd)));
    while (!aStack.IsEmpty())
    {
      if (theRange.UserBreak())
      {
        return false;
      }
      const Span aSpan = aStack.Last();
      aStack.EraseLast();
      const Node&  aFirstNode = aSpan.first;
      const Node&  aLastNode  = aSpan.second;
      const double aH         = aLastNode.Parameter - aFirstNode.Parameter;
      const double aDU        = aLastNode.UV.X() - aFirstNode.UV.X(),
                   aDV        = aLastNode.UV.Y() - aFirstNode.UV.Y();
      const double aError = std::max(aFirstNode.Residual, aLastNode.Residual)
                            + (theD2 * aH * aH + aRadiusBound * aDU * aDU
                               + 2 * aMixedBound * std::abs(aDU * aDV) + aMeridianBound * aDV * aDV)
                                / 8.0;
      if (aError + 1.0e-12 < theTolerance)
      {
        aNodes.Append(aLastNode);
        continue;
      }
      const double aMiddle = 0.5 * (aFirstNode.Parameter + aLastNode.Parameter);
      if (aNodes.Size() + aStack.Size() > 32768
          || !(aMiddle > aFirstNode.Parameter && aMiddle < aLastNode.Parameter)
          || std::max(aFirstNode.Residual, aLastNode.Residual) >= theTolerance)
      {
        throw Standard_ConstructionError("Endpoint pcurve fitting exceeded tolerance");
      }
      const Node aMid = aNode(aMiddle);
      aStack.Append(Span(aMid, aLastNode));
      aStack.Append(Span(aFirstNode, aMid));
    }
    return true;
  };
  if (hasExactIso)
  {
    // The two-node affine pcurve is already certified.
  }
  else if (aSpline.IsNull())
  {
    if (!aFit(aCurve.LastParameter(),
              aCurve.GetType() == GeomAbs_Circle ? aCurve.Circle().Radius() : 0.0))
    {
      return false;
    }
  }
  else
  {
    std::optional<GeomConvert_BSplineCurveToBezierCurve> anArcs;
    if (aSpline->Degree() == 5)
    {
      anArcs.emplace(aSpline);
      if (anArcs->NbArcs() != aSpline->NbKnots() - 1)
      {
        throw Standard_ConstructionError("Unresolved endpoint boundary spans");
      }
    }
    for (int anIndex = 1; anIndex < aSpline->NbKnots(); ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return false;
      }
      const double aFirst = std::max(aCurve.FirstParameter(), aSpline->Knot(anIndex));
      const double aLast  = std::min(aCurve.LastParameter(), aSpline->Knot(anIndex + 1));
      if (aLast <= aFirst)
      {
        continue;
      }
      double aBound;
      if (anArcs)
      {
        aBound = BezierSecondDerivativeBound(anArcs->Arc(anIndex),
                                             aSpline->Knot(anIndex + 1) - aSpline->Knot(anIndex));
      }
      else
      {
        gp_Pnt aPoint;
        gp_Vec aD1, aD2, anEndD2;
        aSpline->LocalD2(aFirst, anIndex, anIndex + 1, aPoint, aD1, aD2);
        aSpline->LocalD2(aLast, anIndex, anIndex + 1, aPoint, aD1, anEndD2);
        aBound = std::max(aD2.Magnitude(), anEndD2.Magnitude());
      }
      if (!std::isfinite(aBound))
      {
        throw Standard_ConstructionError("Non-finite endpoint boundary derivative");
      }
      if (!aFit(aLast, aBound))
      {
        return false;
      }
    }
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt2d> aPoles(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const Node& aCurrentNode = aNodes[anIndex - 1];
    aPoles(anIndex)          = aCurrentNode.UV;
    aKnots(anIndex)          = aCurrentNode.Parameter;
    aMults(anIndex)          = anIndex == 1 || anIndex == aCount ? 2 : 1;
  }
  const occ::handle<Geom2d_BSplineCurve> aPCurve =
    new Geom2d_BSplineCurve(aPoles, aKnots, aMults, 1);
  if (theRange.UserBreak())
  {
    return false;
  }
  BRep_Builder aBuilder;
  aBuilder.UpdateEdge(theEdge, aPCurve, theFace, theTolerance);
  aBuilder.Range(theEdge, theFace, aCurve.FirstParameter(), aCurve.LastParameter());
  aBuilder.SameRange(theEdge, true);
  aBuilder.SameParameter(theEdge, true);
  for (TopExp_Explorer anExplorer(theEdge, TopAbs_VERTEX); anExplorer.More(); anExplorer.Next())
  {
    aBuilder.UpdateVertex(TopoDS::Vertex(anExplorer.Current()), BRep_Tool::Tolerance(theEdge));
  }
  return true;
}

inline bool AttachTorusPCurve(const TopoDS_Edge&           theEdge,
                              const TopoDS_Face&           theFace,
                              double                       theTolerance,
                              const Message_ProgressRange& theRange = {})
{
  if (BRepAdaptor_Surface(theFace).GetType() != GeomAbs_Torus)
  {
    throw Standard_ConstructionError("Expected a torus endpoint support");
  }
  return AttachRevolvedPCurve(theEdge, theFace, theTolerance, theRange);
}

struct TrimNode
{
  double   S;
  double   K;
  gp_Pnt   SourcePlanePoint;
  gp_Pnt   Point;
  gp_Pnt2d RibbonUV;
  gp_Pnt2d PlaneUV;
};

//! Construct the complementary edge from the exact rim to the shared helix
//! endpoint. The source torus generator in this branch is the full meridian
//! cosine-parameterized fit; every node is independently checked against it.
inline TopoDS_Edge MakeComplementEdge(const Branch&                theBranch,
                                      const TopoDS_Face&           theSourceCap,
                                      const TopoDS_Face&           theSourceTorus,
                                      const TopoDS_Face&           theRibbonFace,
                                      const TopoDS_Face&           theTerminalPlaneFace,
                                      const gp_Ax1&                theAxis,
                                      double                       theRise,
                                      double                       theAngle,
                                      double                       theMeridianSpan,
                                      double                       theJoinU,
                                      const TopoDS_Vertex&         theRimVertex,
                                      const TopoDS_Vertex&         theJoinVertex,
                                      double                       theTolerance,
                                      const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return {};
  }
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbonFace));
  const BRepAdaptor_Surface aPlaneSupport(theTerminalPlaneFace);
  if (aRibbon.IsNull() || aPlaneSupport.GetType() != GeomAbs_Plane || !(theMeridianSpan > 0.0)
      || !(theJoinU > 0.0 && theJoinU < 1.0) || !(theAngle > theBranch.End())
      || theRimVertex.IsNull() || theJoinVertex.IsNull() || theTolerance < Precision::Confusion())
  {
    throw Standard_ConstructionError("Invalid complementary torus trim inputs");
  }
  const gp_Pln              aPlane = aPlaneSupport.Plane();
  const gp_Vec              anOmega(theAxis.Direction());
  const CapSector           aSector = VerifiedCapSector(theSourceCap);
  const BRepAdaptor_Surface aSourceTorus(theSourceTorus);
  const auto                aDomain = RectangularTorusTrim(theSourceTorus);
  if (aSourceTorus.GetType() != GeomAbs_Torus
      || std::abs(std::remainder(aDomain.V1 - 0.5 * std::acos(-1.0), 2.0 * std::acos(-1.0)))
           > Precision::PConfusion()
      || aDomain.U1 - aDomain.U0 >= std::acos(-1.0))
  {
    throw Standard_ConstructionError("Expected upper-rim rectangular torus chart");
  }
  const gp_Torus aTorus       = aSourceTorus.Torus();
  const gp_Pln   aSourcePlane = BRepAdaptor_Surface(theSourceCap).Plane();
  const gp_Pln   anExpectedPlane =
    aSourcePlane.Rotated(theAxis, theAngle).Translated((theRise * theAngle) * anOmega);
  const double aSupportRoundoff = 256.0 * std::numeric_limits<double>::epsilon()
                                  * std::max(1.0, anExpectedPlane.Location().XYZ().Modulus());
  if (!theBranch.Matches(aTorus, aSourcePlane, theAxis, theRise)
      || aPlane.Distance(anExpectedPlane.Location()) > aSupportRoundoff
      || gp_Vec(aPlane.Axis().Direction())
             .Crossed(gp_Vec(anExpectedPlane.Axis().Direction()))
             .Magnitude()
           > aSupportRoundoff
      || !std::isfinite(theTolerance) || BRep_Tool::Tolerance(theRimVertex) > theTolerance
      || BRep_Tool::Tolerance(theJoinVertex) > theTolerance)
  {
    throw Standard_ConstructionError(
      "Complement frame or endpoint tolerance differs from certified branch");
  }
  const CapSector aTerminalSector   = VerifiedCapSector(theTerminalPlaneFace);
  const gp_Vec    anExpectedInward0 = aSector.Inward0.Rotated(theAxis, theAngle);
  const gp_Vec    anExpectedInward1 = aSector.Inward1.Rotated(theAxis, theAngle);
  const gp_Pnt    anExpectedCenter =
    aSector.Center.Rotated(theAxis, theAngle).Translated((theRise * theAngle) * anOmega);
  const bool hasDirectSides =
    (aTerminalSector.Inward0 - anExpectedInward0).Magnitude() < aSupportRoundoff
    && (aTerminalSector.Inward1 - anExpectedInward1).Magnitude() < aSupportRoundoff;
  const bool hasSwappedSides =
    (aTerminalSector.Inward0 - anExpectedInward1).Magnitude() < aSupportRoundoff
    && (aTerminalSector.Inward1 - anExpectedInward0).Magnitude() < aSupportRoundoff;
  if (!(hasDirectSides || hasSwappedSides)
      || aTerminalSector.Center.Distance(anExpectedCenter) > aSupportRoundoff
      || std::abs(aTerminalSector.Radius - aSector.Radius) > aSupportRoundoff
      || std::abs(theMeridianSpan - (aDomain.V1 - aDomain.V0)) > Precision::PConfusion())
  {
    throw Standard_ConstructionError("Complement trim is not the transported source sector");
  }
  const gp_Vec aTorusNormal(aTorus.Position().XDirection().Crossed(aTorus.Position().YDirection()));
  const gp_Vec aTorusX(aTorus.Position().XDirection()), aTorusY(aTorus.Position().YDirection());
  const gp_Vec aRay0        = std::cos(aDomain.U0) * aTorusX + std::sin(aDomain.U0) * aTorusY;
  const gp_Vec aRay1        = std::cos(aDomain.U1) * aTorusX + std::sin(aDomain.U1) * aTorusY;
  const Vector anInward0    = ToVector(aTorusNormal.Crossed(aRay0));
  const Vector anInward1    = ToVector(aRay1.Crossed(aTorusNormal));
  const Vector aTorusCenter = ToVector(gp_Vec(gp::Origin(), aTorus.Location()));
  const RibbonBounds aBounds(aRibbon);
  const auto         aMakeNode = [&](double theS) {
    const double aK      = theBranch.Root(theS);
    const double anAlpha = aK * theS;
    const double anU =
      theS == 0.0
        ? 1.0
        : (theS == theBranch.End()
             ? theJoinU
             : 1.0 - 2.0 * std::asin(std::sqrt(anAlpha / theMeridianSpan)) / std::acos(-1.0));
    const gp_Pnt aGenerator = theBranch.Generator(aK, theS);
    if (aRibbon->Value(anU, 0.0).Distance(aGenerator) > 0.4 * theTolerance)
    {
      throw Standard_ConstructionError("Complement leaves analytic fitted torus generator");
    }
    const gp_Pnt aQ     = theBranch.Recontact(aK, theS);
    const gp_Pnt aMoved = aQ.Rotated(theAxis, theAngle).Translated((theRise * theAngle) * anOmega);
    double       aU, aV;
    ElSLib::Parameters(aPlane, aMoved, aU, aV);
    const gp_Pnt       aPoint = aPlaneSupport.Value(aU, aV);
    const gp_Pnt2d     aRibbonUV(anU, theAngle - theS);
    const gp_Pnt2d     aPlaneUV(aU, aV);
    const TopAbs_State aState =
      BRepClass_FaceClassifier(theTerminalPlaneFace, aPlaneUV, Precision::PConfusion()).State();
    if (aMoved.Distance(aPoint) > Precision::Confusion() || aState == TopAbs_OUT
        || aState == TopAbs_UNKNOWN)
    {
      throw Standard_ConstructionError("Complement leaves terminal plane");
    }
    return TrimNode{theS, aK, aQ, aPoint, aRibbonUV, aPlaneUV};
  };
  const TrimNode aStart = aMakeNode(0.0), anEnd = aMakeNode(theBranch.End());
  const double   aRoundoff = 256.0 * std::numeric_limits<double>::epsilon()
                             * std::max(1.0, aSector.Center.XYZ().Modulus() + aSector.Radius);
  if (std::abs(aStart.SourcePlanePoint.Distance(aSector.Center) - aSector.Radius) > aRoundoff
      || std::abs(aSector.Radius - aTorus.MajorRadius()) > aRoundoff
      || aSector.Center.Distance(
           aTorus.Location().Translated(aTorus.MinorRadius() * gp_Vec(aTorus.Axis().Direction())))
           > aRoundoff)
  {
    throw Standard_ConstructionError("Complement cap and torus do not share the source rim");
  }
  if (aStart.Point.Distance(BRep_Tool::Pnt(theRimVertex)) > theTolerance
      || anEnd.Point.Distance(BRep_Tool::Pnt(theJoinVertex)) > theTolerance)
  {
    throw Standard_ConstructionError("Complement does not meet shared vertices");
  }
  using Span = std::pair<TrimNode, TrimNode>;
  NCollection_LinearVector<Span>     aStack;
  NCollection_LinearVector<TrimNode> aNodes;
  TrimNode                           aNext = anEnd;
  for (int anIndex = 15; anIndex >= 0; --anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const TrimNode aPrevious = anIndex == 0 ? aStart : aMakeNode(theBranch.End() * anIndex / 16.0);
    aStack.Append(Span(aPrevious, aNext));
    aNext = aPrevious;
  }
  aNodes.Append(aStart);
  constexpr double aKError = 1.0e-7;
  while (!aStack.IsEmpty())
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const Span aSpan = aStack.Last();
    aStack.EraseLast();
    const TrimNode& aFirstNode = aSpan.first;
    const TrimNode& aLastNode  = aSpan.second;
    bool            isAccepted = false;
    if (theBranch.Certify(aFirstNode.S, aLastNode.S, aFirstNode.K, aLastNode.K, aKError))
    {
      const double anExactError = theBranch.ChordError(aFirstNode.S,
                                                       aLastNode.S,
                                                       aFirstNode.K,
                                                       aLastNode.K,
                                                       aKError,
                                                       aFirstNode.SourcePlanePoint,
                                                       aLastNode.SourcePlanePoint);
      const double aFitError =
        aBounds.Error(aFirstNode.RibbonUV, aLastNode.RibbonUV, aFirstNode.Point, aLastNode.Point);
      const Evaluation aTube =
        theBranch.OnTube(aFirstNode.S, aLastNode.S, aFirstNode.K, aLastNode.K, aKError);
      const Vector aTorusOffset = aTube.Generator - aTorusCenter;
      const double aAlphaMax    = (std::max(aFirstNode.K, aLastNode.K) + aKError) * aLastNode.S;
      isAccepted = anExactError + Precision::Confusion() < theTolerance && aFitError < theTolerance
                   && InSectorTube(aTube.Recontact, aSector)
                   && Dot(aTorusOffset, anInward0).Value.Low > Precision::Confusion()
                   && Dot(aTorusOffset, anInward1).Value.Low > Precision::Confusion()
                   && aAlphaMax < aDomain.V1 - aDomain.V0 - Precision::PConfusion();
    }
    if (isAccepted)
    {
      aNodes.Append(aLastNode);
      continue;
    }
    if (aNodes.Size() + aStack.Size() > 8192)
    {
      throw Standard_ConstructionError("Complementary torus edge exceeded fitting capacity");
    }
    const double aMid = 0.5 * (aFirstNode.S + aLastNode.S);
    if (!(aMid > aFirstNode.S && aMid < aLastNode.S))
    {
      throw Standard_ConstructionError("Complementary torus edge exceeded lag precision");
    }
    const TrimNode aMiddle = aMakeNode(aMid);
    aStack.Append(Span(aMiddle, aLastNode));
    aStack.Append(Span(aFirstNode, aMiddle));
  }
  const int                    aCount = static_cast<int>(aNodes.Size());
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), aPlanePoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    const auto& aNode      = aNodes[anIndex - 1];
    aPoints(anIndex)       = aNode.Point;
    aRibbonPoints(anIndex) = aNode.RibbonUV;
    aPlanePoints(anIndex)  = aNode.PlaneUV;
    aKnots(anIndex)        = aNode.S;
    aMults(anIndex)        = anIndex == 1 || anIndex == aCount ? 2 : 1;
  }
  const occ::handle<Geom_BSplineCurve>   aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aRibbonCurve =
    new Geom2d_BSplineCurve(aRibbonPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aPlaneCurve =
    new Geom2d_BSplineCurve(aPlanePoints, aKnots, aMults, 1);
  if (theRange.UserBreak())
  {
    return {};
  }
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aCurve, theRimVertex, theJoinVertex, 0.0, theBranch.End());
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not build shared complementary edge");
  }
  TopoDS_Edge  anEdge = anEdgeBuilder.Edge();
  BRep_Builder aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbonFace, theTolerance);
  aBuilder.UpdateEdge(anEdge, aPlaneCurve, theTerminalPlaneFace, theTolerance);
  aBuilder.Range(anEdge, theRibbonFace, 0.0, theBranch.End());
  aBuilder.Range(anEdge, theTerminalPlaneFace, 0.0, theBranch.End());
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  aBuilder.UpdateVertex(theRimVertex, theTolerance);
  aBuilder.UpdateVertex(theJoinVertex, theTolerance);
  return anEdge;
}
} // namespace TorusPlaneTrim
} // namespace BRepSolidSweep
#endif
