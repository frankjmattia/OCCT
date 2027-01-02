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

#ifndef _BRepSolidSweep_OrbitIntervals_HeaderFile
#define _BRepSolidSweep_OrbitIntervals_HeaderFile

#include <Adaptor3d_CurveOnSurface.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRep_Builder.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <ElSLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Message_ProgressScope.hxx>
#include <NCollection_Array1.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_Curve.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTools.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <TopLoc_Location.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <GeomConvert_BSplineCurveToBezierCurve.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <NCollection_HArray1.hxx>
#include <array>
#include <Geom_BSplineSurface.hxx>
#include <GeomConvert.hxx>
#include <NCollection_Array2.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <IntCurvesFace_Intersector.hxx>
#include <gp_Lin.hxx>
#include <gp_Torus.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <IntCurveSurface_TransitionOnCurve.hxx>
#include <NCollection_LinearVector.hxx>
#include <TopAbs_State.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <Precision.hxx>
#include <Standard_ConstructionError.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax3.hxx>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>
#include <optional>
#include <utility>
#include <type_traits>

namespace BRepSolidSweep
{
//! Check all coordinates before using a placement in rigid motion calculations.
inline bool IsRigidPlacement(const gp_Trsf& thePlacement)
{
  constexpr double aTolerance = 64.0 * std::numeric_limits<double>::epsilon();
  const double     aScale     = thePlacement.ScaleFactor();
  if (!std::isfinite(aScale) || std::abs(aScale - 1.0) > aTolerance)
  {
    return false;
  }

  const gp_Mat aRotation = thePlacement.HVectorialPart();
  for (int anIndex = 1; anIndex <= 3; ++anIndex)
  {
    if (!std::isfinite(thePlacement.TranslationPart().Coord(anIndex)))
    {
      return false;
    }
    for (int aSecondIndex = 1; aSecondIndex <= 3; ++aSecondIndex)
    {
      if (!std::isfinite(aRotation.Value(anIndex, aSecondIndex)))
      {
        return false;
      }
    }
  }

  if (!(std::abs(aRotation.Determinant() - 1.0) <= aTolerance))
  {
    return false;
  }
  const gp_Mat aGram = aRotation.Transposed() * aRotation;
  for (int anIndex = 1; anIndex <= 3; ++anIndex)
  {
    for (int aSecondIndex = 1; aSecondIndex <= 3; ++aSecondIndex)
    {
      if (!(std::abs(aGram.Value(anIndex, aSecondIndex) - (anIndex == aSecondIndex ? 1.0 : 0.0))
            <= aTolerance))
      {
        return false;
      }
    }
  }
  return true;
}

//! Principal rigid screw joining two placements. Angles are in [0, pi].
//! For a zero-angle span, only Translation is defined geometrically.
struct ScrewPlacementSpan
{
  gp_Ax1 Axis;
  double Angle;
  double Advance;
  gp_Vec Translation;

  gp_Trsf Transformation(double theFraction) const
  {
    gp_Trsf aResult;
    if (Angle == 0.0)
    {
      aResult.SetTranslation(theFraction * Translation);
      return aResult;
    }

    aResult.SetRotation(Axis, theFraction * Angle);
    gp_Trsf anAdvance;
    anAdvance.SetTranslation((theFraction * Advance) * gp_Vec(Axis.Direction()));
    aResult.PreMultiply(anAdvance);
    return aResult;
  }
};

inline ScrewPlacementSpan ScrewBetweenPlacements(const gp_Trsf& theStart, const gp_Trsf& theEnd)
{
  if (!IsRigidPlacement(theStart) || !IsRigidPlacement(theEnd))
  {
    throw Standard_ConstructionError("Screw placements must be rigid and orientation-preserving");
  }

  const gp_Trsf aRelative = theEnd * theStart.Inverted();
  if (!IsRigidPlacement(aRelative))
  {
    throw Standard_ConstructionError("Relative screw placement is not finite and rigid");
  }
  const gp_Vec aTranslation(aRelative.TranslationPart());
  gp_XYZ       anAxis;
  double       anAngle;
  if (!aRelative.GetRotation(anAxis, anAngle) || std::abs(anAngle) <= Precision::Angular())
  {
    return {gp_Ax1(), 0.0, 0.0, aTranslation};
  }

  if (anAngle < 0.0)
  {
    anAxis.Reverse();
    anAngle = -anAngle;
  }
  const double aPi = std::acos(-1.0);
  if (anAngle > aPi)
  {
    anAxis.Reverse();
    anAngle = 2.0 * aPi - anAngle;
  }

  const gp_Dir aDirection(anAxis);
  const gp_Vec aUnit(aDirection);
  const double anAdvance   = aTranslation.Dot(aUnit);
  const gp_Vec aTransverse = aTranslation - anAdvance * aUnit;
  const gp_Vec aCenter = 0.5 * (aTransverse + aUnit.Crossed(aTransverse) / std::tan(0.5 * anAngle));
  return {gp_Ax1(gp_Pnt(aCenter.XYZ()), aDirection), anAngle, anAdvance, aTranslation};
}

//! Occupied angular interval of the stationary solid on an unwrapped screw orbit.
//! A point contact is represented by equal First and Last values.
struct OrbitInterval
{
  double First;
  double Last;
};

//! Second derivative of signed distance along the inverse trajectory at a
//! regular tangential contact. The surface derivatives and motion derivatives
//! must be expressed in the same frame.
inline double ContactClearanceAcceleration(const gp_Dir& theOutward,
                                           const gp_Vec& theDu,
                                           const gp_Vec& theDv,
                                           const gp_Vec& theDuu,
                                           const gp_Vec& theDuv,
                                           const gp_Vec& theDvv,
                                           const gp_Vec& theVelocity,
                                           const gp_Vec& theAcceleration)
{
  const gp_Vec aCross             = theDu.Crossed(theDv);
  const double aMetricDeterminant = aCross.SquareMagnitude();
  if (!(aMetricDeterminant > gp::Resolution()))
  {
    throw Standard_ConstructionError("Singular surface at screw contact");
  }

  // Recover the parameter velocity of the tangent trajectory using the
  // reciprocal basis. Subtract the surface's normal acceleration.
  const double aU                   = theVelocity.Crossed(theDv).Dot(aCross) / aMetricDeterminant;
  const double aV                   = theDu.Crossed(theVelocity).Dot(aCross) / aMetricDeterminant;
  const gp_Vec aSurfaceAcceleration = aU * aU * theDuu + 2.0 * aU * aV * theDuv + aV * aV * theDvv;
  return gp_Vec(theOutward).Dot(theAcceleration - aSurfaceAcceleration);
}

//! Material spans of a line on an annular face. Coordinates are measured
//! along the line from its closest point to the common center. A tangent
//! to the bore leaves one connected span; a tangent to the outer edge
//! has no positive-length span to sweep.
inline std::vector<std::pair<double, double>> AnnularContactSpans(double theInnerRadius,
                                                                  double theOuterRadius,
                                                                  double theOffset)
{
  if (!std::isfinite(theInnerRadius) || !std::isfinite(theOuterRadius) || !std::isfinite(theOffset)
      || theInnerRadius < 0.0 || theOuterRadius <= theInnerRadius)
  {
    throw Standard_ConstructionError("Invalid annular contact geometry");
  }

  const double aDistance = std::abs(theOffset);
  if (aDistance >= theOuterRadius)
  {
    return {};
  }

  const auto aHalfChord = [&](double theRadius) {
    return std::sqrt((theRadius - aDistance) * (theRadius + aDistance));
  };
  const double anOuter = aHalfChord(theOuterRadius);
  if (aDistance >= theInnerRadius)
  {
    return {{-anOuter, anOuter}};
  }

  const double anInner = aHalfChord(theInnerRadius);
  return {{-anOuter, -anInner}, {anInner, anOuter}};
}

//! Affine velocity in the initial solid's reference frame.
struct ContactVelocity
{
  gp_Pnt Origin;
  gp_Vec Angular;
  gp_Vec Linear;

  gp_Vec At(const gp_Pnt& thePoint) const
  {
    return Angular.Crossed(gp_Vec(Origin, thePoint)) + Linear;
  }

  static ContactVelocity Screw(const gp_Ax1& theAxis, double theRise)
  {
    const gp_Vec anAngular(theAxis.Direction());
    return {theAxis.Location(), anAngular, theRise * anAngular};
  }
};

//! Portions of the zero-normal-velocity line that lie on a trimmed planar face.
//! An identically tangent plane contributes no isolated contact line.
inline std::vector<TopoDS_Edge> PlanarContact(const TopoDS_Face&     theFace,
                                              const ContactVelocity& theVelocity)
{
  const BRepAdaptor_Surface aSurface(theFace);
  if (aSurface.GetType() != GeomAbs_Plane)
  {
    throw Standard_ConstructionError("Expected a planar screw contact face");
  }

  const gp_Pln aPlane = aSurface.Plane();
  const gp_Vec aNormal(aPlane.Axis().Direction());
  const gp_Vec aGradient = aNormal.Crossed(theVelocity.Angular);
  if (aGradient.SquareMagnitude() <= (Precision::Angular() * Precision::Angular()))
  {
    return {};
  }

  const gp_Vec aVelocity     = theVelocity.At(aPlane.Location());
  const gp_Pnt aContactPoint = aPlane.Location().Translated(
    (-aNormal.Dot(aVelocity) / aGradient.SquareMagnitude()) * aGradient);
  BRepAlgoAPI_Section aSection(theFace, gp_Pln(aContactPoint, gp_Dir(aGradient)), false);
  aSection.Build();
  if (!aSection.IsDone() || aSection.HasErrors())
  {
    throw Standard_ConstructionError("Could not intersect planar screw contact with face trims");
  }

  std::vector<TopoDS_Edge> anEdges;
  for (TopExp_Explorer anExplorer(aSection.Shape(), TopAbs_EDGE); anExplorer.More();
       anExplorer.Next())
  {
    anEdges.push_back(TopoDS::Edge(anExplorer.Current()));
  }
  return anEdges;
}

inline std::vector<TopoDS_Edge> PlanarScrewContact(const TopoDS_Face& theFace,
                                                   const gp_Ax1&      theAxis,
                                                   double             theRise)
{
  return PlanarContact(theFace, ContactVelocity::Screw(theAxis, theRise));
}

inline double RevolvedNormalSpeed(const BRepAdaptor_Surface& theSurface,
                                  const ContactVelocity&     theVelocity,
                                  double                     theU,
                                  double                     theV)
{
  gp_Pnt aPoint;
  gp_Vec aDu, aDv;
  theSurface.D1(theU, theV, aPoint, aDu, aDv);
  const gp_Vec aNormal = aDu.Crossed(aDv);
  if (aNormal.SquareMagnitude() <= gp::Resolution())
  {
    throw Standard_ConstructionError("Singular revolved contact station");
  }
  return aNormal.Normalized().Dot(theVelocity.At(aPoint));
}

//! Isolated roots of the normal velocity on a regular cylinder, cone or
//! torus at a given meridian parameter. Roots are expressed in the face's
//! UV chart, including its angular phase and trimming wires.
inline std::array<std::optional<double>, 2> RevolvedContactRoots(const TopoDS_Face&     theFace,
                                                                 const ContactVelocity& theVelocity,
                                                                 double                 theV)
{
  const BRepAdaptor_Surface aSurface(theFace);
  const auto                aType = aSurface.GetType();
  if (aType != GeomAbs_Cylinder && aType != GeomAbs_Cone && aType != GeomAbs_Torus)
  {
    throw Standard_ConstructionError("Expected a cylinder, cone or torus at screw contact");
  }

  const auto   aFirst       = aSurface.FirstUParameter();
  const auto   aLast        = aSurface.LastUParameter();
  const double aPi          = std::acos(-1.0);
  const double aPeriod      = 2.0 * aPi;
  const auto   aNormalSpeed = [&](double theU) {
    return RevolvedNormalSpeed(aSurface, theVelocity, theU, theV);
  };

  // Along a parallel the rotated normal and position yield only the
  // constant and first harmonic terms of the normal velocity.
  const double aZero       = aNormalSpeed(aFirst);
  const double aHalf       = aNormalSpeed(aFirst + aPi);
  const double aConstant   = 0.5 * (aZero + aHalf);
  const double aCosine     = 0.5 * (aZero - aHalf);
  const double aSine       = aNormalSpeed(aFirst + 0.5 * aPi) - aConstant;
  const double anAmplitude = std::hypot(aCosine, aSine);
  if (anAmplitude <= Precision::Confusion() || std::abs(aConstant) > anAmplitude)
  {
    return {};
  }

  const double aPhase     = aFirst + std::atan2(aSine, aCosine);
  const double aHalfWidth = std::acos(std::clamp(-aConstant / anAmplitude, -1.0, 1.0));
  std::array<std::optional<double>, 2> aResult;
  for (int anIndex = 0; anIndex < 2; ++anIndex)
  {
    const double aBranch = aPhase + (anIndex == 0 ? -aHalfWidth : aHalfWidth);
    const double aRoot =
      aBranch + aPeriod * std::ceil((aFirst - aBranch - Precision::Angular()) / aPeriod);
    if (aRoot > aLast + Precision::Angular())
    {
      continue;
    }

    const double                   aU = std::clamp(aRoot, aFirst, aLast);
    const BRepClass_FaceClassifier aClassifier(theFace,
                                               gp_Pnt2d(aU, theV),
                                               Precision::PConfusion());
    if (aClassifier.State() == TopAbs_IN || aClassifier.State() == TopAbs_ON)
    {
      aResult[anIndex] = aU;
    }
  }
  return aResult;
}

inline std::array<std::optional<double>, 2> RevolvedScrewContactRoots(const TopoDS_Face& theFace,
                                                                      const gp_Ax1&      theAxis,
                                                                      double             theRise,
                                                                      double             theV)
{
  return RevolvedContactRoots(theFace, ContactVelocity::Screw(theAxis, theRise), theV);
}

inline std::vector<double> RevolvedScrewContactAngles(const TopoDS_Face& theFace,
                                                      const gp_Ax1&      theAxis,
                                                      double             theRise,
                                                      double             theV)
{
  std::vector<double> aResult;
  for (const auto& aRoot : RevolvedScrewContactRoots(theFace, theAxis, theRise, theV))
  {
    if (aRoot)
    {
      aResult.push_back(*aRoot);
    }
  }
  std::sort(aResult.begin(), aResult.end());
  if (aResult.size() == 2 && aResult[1] - aResult[0] <= Precision::Angular())
  {
    aResult.pop_back();
  }
  return aResult;
}

//! Locate normal-velocity crossings on the trimming wires. Sampling the
//! meridian alone can miss a whole contact branch in a narrow face sector.
inline std::vector<double> RevolvedTrimContactStations(const TopoDS_Face&         theFace,
                                                       const BRepAdaptor_Surface& theSurface,
                                                       const ContactVelocity&     theVelocity)
{
  std::vector<double> aStations{theSurface.FirstVParameter(), theSurface.LastVParameter()};
  for (TopExp_Explorer anIt(theFace, TopAbs_EDGE); anIt.More(); anIt.Next())
  {
    double     aFirst, aLast;
    const auto aPCurve =
      BRep_Tool::CurveOnSurface(TopoDS::Edge(anIt.Current()), theFace, aFirst, aLast);
    if (aPCurve.IsNull())
    {
      continue;
    }
    const auto aSpeedAt = [&](double theParameter) {
      const auto aUV = aPCurve->Value(theParameter);
      gp_Pnt     aPoint;
      gp_Vec     aDu, aDv;
      theSurface.D1(aUV.X(), aUV.Y(), aPoint, aDu, aDv);
      return aDu.Crossed(aDv).Dot(theVelocity.At(aPoint));
    };
    constexpr int aSamples  = 32;
    double        aPrevious = aSpeedAt(aFirst);
    for (int anIndex = 1; anIndex <= aSamples; ++anIndex)
    {
      const double aT       = aFirst + (aLast - aFirst) * anIndex / aSamples;
      const double aCurrent = aSpeedAt(aT);
      if ((aCurrent < 0.0) != (aPrevious < 0.0))
      {
        double aLo = aFirst + (aLast - aFirst) * (anIndex - 1) / aSamples, aHi = aT;
        for (int aSecondIndex = 0; aSecondIndex < 48 && aHi - aLo > Precision::PConfusion();
             ++aSecondIndex)
        {
          const double aMid = 0.5 * (aLo + aHi);
          if ((aSpeedAt(aMid) < 0.0) == (aPrevious < 0.0))
          {
            aLo = aMid;
          }
          else
          {
            aHi = aMid;
          }
        }
        aStations.push_back(std::clamp(aPCurve->Value(0.5 * (aLo + aHi)).Y(),
                                       theSurface.FirstVParameter(),
                                       theSurface.LastVParameter()));
      }
      aPrevious = aCurrent;
    }
  }
  std::sort(aStations.begin(), aStations.end());
  return aStations;
}

struct RevolvedContactSample
{
  double Parameter;
  gp_Pnt Point;
  gp_Vec Tangent;
  gp_Vec Acceleration;
};

//! Fourth-derivative Hermite error bound after the existing cosine easing.
inline double EasedContactHermiteBound(double theSpan,
                                       double theLo,
                                       double theHi,
                                       double theM1,
                                       double theM2,
                                       double theM3,
                                       double theM4)
{
  const double aPi = std::acos(-1.0);
  const double aSin =
    theLo <= 0.5 && theHi >= 0.5 ? 1.0 : std::max(std::sin(aPi * theLo), std::sin(aPi * theHi));
  const double aCos = std::max(std::abs(std::cos(aPi * theLo)), std::abs(std::cos(aPi * theHi)));
  const double aV1  = theSpan * aPi * aSin / 2.0;
  const double aV2  = theSpan * aPi * aPi * aCos / 2.0;
  const double aV3  = aPi * aPi * aV1;
  const double aV4  = aPi * aPi * aV2;
  const double aM4t = theM4 * aV1 * aV1 * aV1 * aV1 + 6.0 * theM3 * aV1 * aV1 * aV2
                      + 3.0 * theM2 * aV2 * aV2 + 4.0 * theM2 * aV1 * aV3 + theM1 * aV4;
  const double aH2  = (theHi - theLo) * (theHi - theLo);
  return aM4t * aH2 * aH2 / 384.0;
}

//! Sixth-derivative bound for the same normalized cosine-eased meridian.
inline double EasedQuinticContactBound(double                       theSpan,
                                       double                       theLo,
                                       double                       theHi,
                                       const std::array<double, 7>& theM)
{
  const double aPi = std::acos(-1.0);
  const double aSin =
    theLo <= 0.5 && theHi >= 0.5 ? 1.0 : std::max(std::sin(aPi * theLo), std::sin(aPi * theHi));
  const double aCos = std::max(std::abs(std::cos(aPi * theLo)), std::abs(std::cos(aPi * theHi)));
  const double aV1  = theSpan * aPi * aSin / 2.0;
  const double aV2  = theSpan * aPi * aPi * aCos / 2.0;
  const double aV3 = aPi * aPi * aV1, aV4 = aPi * aPi * aV2;
  const double aV5 = aPi * aPi * aV3, aV6 = aPi * aPi * aV4;
  const double aV1Squared = aV1 * aV1;
  const double aV2Squared = aV2 * aV2;
  const double aM6 =
    theM[1] * aV6 + theM[2] * (6.0 * aV1 * aV5 + 15.0 * aV2 * aV4 + 10.0 * aV3 * aV3)
    + theM[3] * (15.0 * aV1Squared * aV4 + 60.0 * aV1 * aV2 * aV3 + 15.0 * aV2Squared * aV2)
    + theM[4] * (20.0 * aV1Squared * aV1 * aV3 + 45.0 * aV1Squared * aV2Squared)
    + 15.0 * theM[5] * aV1Squared * aV1Squared * aV2
    + theM[6] * aV1Squared * aV1Squared * aV1Squared;
  const double aH2 = (theHi - theLo) * (theHi - theLo);
  return aM6 * aH2 * aH2 * aH2 / 46080.0;
}

//! Quintic blossom with three repeated station parameters and remaining
//! arguments at signed offsets from the station. Shared endpoint jets
//! determine this value independently of which neighboring span is used.
inline gp_Pnt QuinticContactControl(const RevolvedContactSample& theStation,
                                    double                       theX,
                                    double                       theY)
{
  return theStation.Point.Translated(((theX + theY) / 5.0) * theStation.Tangent
                                     + (theX * theY / 20.0) * theStation.Acceleration);
}

inline std::array<gp_Pnt, 6> QuinticContactControls(const RevolvedContactSample& theA,
                                                    const RevolvedContactSample& theB)
{
  const double aH = theB.Parameter - theA.Parameter;
  return {theA.Point,
          QuinticContactControl(theA, 0.0, aH),
          QuinticContactControl(theA, aH, aH),
          QuinticContactControl(theB, -aH, -aH),
          QuinticContactControl(theB, -aH, 0.0),
          theB.Point};
}

//! Compare the two feasible Hermite representations using their actual knot
//! multiplicities and a sampling/support work proxy. The proxy is not a
//! prediction of elapsed time; a tradeoff or tie retains the qualified degree.
inline int SelectHermiteDegree(int theCubicSpans,
                               int theQuinticSpans,
                               int theCubicMultiplicity,
                               int theQuinticMultiplicity,
                               int thePreferredDegree)
{
  if (theCubicSpans <= 0 || theQuinticSpans <= 0)
  {
    return theCubicSpans > 0 ? 3 : theQuinticSpans > 0 ? 5 : 0;
  }
  const long long aCubicPoles =
    4 + static_cast<long long>(theCubicSpans - 1) * theCubicMultiplicity;
  const long long aQuinticPoles =
    6 + static_cast<long long>(theQuinticSpans - 1) * theQuinticMultiplicity;
  // Intersection sampling commonly scales with degree times distinct knots.
  // Include the number of locally contributing polynomial controls.
  const long long aCubicWork   = 3 * (static_cast<long long>(theCubicSpans) + 1) * 4;
  const long long aQuinticWork = 5 * (static_cast<long long>(theQuinticSpans) + 1) * 6;
  if (aCubicPoles < aQuinticPoles && aCubicWork < aQuinticWork)
  {
    return 3;
  }
  if (aQuinticPoles < aCubicPoles && aQuinticWork < aCubicWork)
  {
    return 5;
  }
  return thePreferredDegree;
}

//! Predict adaptive spans using only the same mathematical bounds as the
//! fitter. Independent point witnesses may require further refinement.
template <class ErrorBound>
int PredictContactSpans(const ErrorBound&            theErrorBound,
                        double                       theTolerance,
                        int                          theMaxSamples,
                        const Message_ProgressRange& theRange,
                        bool                         theRefineEnds,
                        int                          theDegree)
{
  if (theMaxSamples < 2 || theRange.UserBreak())
  {
    return 0;
  }
  int        aCount            = 1;
  bool       hasNonFiniteBound = false;
  const auto aPlan =
    [&](const auto& thePlan, double theLo, double theHi, bool theAllowEndpointRefinement) -> bool {
    if (theRange.UserBreak())
    {
      return false;
    }
    const double aBound = theErrorBound(theLo, theHi, theDegree);
    if (!std::isfinite(aBound))
    {
      hasNonFiniteBound = true;
      return false;
    }
    if (theRange.UserBreak())
    {
      return false;
    }
    bool aRefineEnds = theAllowEndpointRefinement;
    if (aBound <= 0.5 * theTolerance)
    {
      if (aRefineEnds && (theLo == 0.0 || theHi == 1.0))
      {
        aRefineEnds = false;
      }
      else
      {
        return true;
      }
    }
    const double aMid = theLo + (theHi - theLo) / 2.0;
    if (aCount >= theMaxSamples - 1 || aMid - theLo <= Precision::PConfusion()
        || theHi - aMid <= Precision::PConfusion())
    {
      return false;
    }
    ++aCount;
    return thePlan(thePlan, theLo, aMid, aRefineEnds) && thePlan(thePlan, aMid, theHi, aRefineEnds);
  };
  if (aPlan(aPlan, 0.0, 1.0, theRefineEnds))
  {
    return aCount;
  }
  return hasNonFiniteBound ? -1 : 0;
}

//! Local Hermite construction after contact-branch regularity is established.

template <class PointEvaluator, class SampleEvaluator, class ErrorBound>
occ::handle<Geom_BSplineCurve> FitRegularContactGenerator(const PointEvaluator&  thePointAt,
                                                          const SampleEvaluator& theSampleAt,
                                                          const ErrorBound&      theErrorBound,
                                                          double                 theTolerance,
                                                          int                    theMaxSamples,
                                                          const Message_ProgressRange& theRange,
                                                          const char* theCapacityError,
                                                          const char* theBoundError,
                                                          const char* theResidualError,
                                                          bool        theRefineEnds   = false,
                                                          int         theDegree       = 3,
                                                          bool        theSelectDegree = false)
{
  if (theDegree != 3 && theDegree != 5)
  {
    throw Standard_ConstructionError("Unsupported contact generator degree");
  }
  if (theMaxSamples < 2)
  {
    throw Standard_ConstructionError(theCapacityError);
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  int aDegree = theDegree;
  if (theSelectDegree)
  {
    const int aCubicSpans =
      PredictContactSpans(theErrorBound, theTolerance, theMaxSamples, theRange, theRefineEnds, 3);
    const int aQuinticSpans =
      PredictContactSpans(theErrorBound, theTolerance, theMaxSamples, theRange, theRefineEnds, 5);
    if (theRange.UserBreak())
    {
      return {};
    }
    aDegree = SelectHermiteDegree(aCubicSpans, aQuinticSpans, 2, 3, theDegree);
    if (aDegree == 0)
    {
      throw Standard_ConstructionError(aCubicSpans < 0 || aQuinticSpans < 0 ? theBoundError
                                                                            : theCapacityError);
    }
  }
  const RevolvedContactSample aFirst = theSampleAt(0.0, aDegree);
  if (theRange.UserBreak())
  {
    return {};
  }
  const RevolvedContactSample            aLast = theSampleAt(1.0, aDegree);
  std::vector<RevolvedContactSample>     aSamples{aFirst};
  std::vector<std::pair<double, gp_Pnt>> aWitnesses;
  int                                    aStationCount = 2;
  const auto                             aRefine = [&](const auto&                  theRefine,
                                                       const RevolvedContactSample& theA,
                                                       const RevolvedContactSample& theB,
                                                       bool                         theAllowEndpointRefinement) -> bool {
    if (theRange.UserBreak())
    {
      return false;
    }
    const double aH     = theB.Parameter - theA.Parameter;
    const double aBound = theErrorBound(theA.Parameter, theB.Parameter, aDegree);
    if (theRange.UserBreak())
    {
      return false;
    }
    bool aRefineEnds = theAllowEndpointRefinement;
    if (!std::isfinite(aBound))
    {
      throw Standard_ConstructionError(theBoundError);
    }
    if (aBound <= 0.5 * theTolerance)
    {
      const gp_XYZ aP0 = theA.Point.XYZ();
      const gp_XYZ aP1 = aP0 + (aH / 3.0) * theA.Tangent.XYZ();
      const gp_XYZ aP3 = theB.Point.XYZ();
      const gp_XYZ aP2 = aP3 - (aH / 3.0) * theB.Tangent.XYZ();
      const auto   aQuintic =
        aDegree == 5 ? QuinticContactControls(theA, theB) : std::array<gp_Pnt, 6>{};
      std::array<std::pair<double, gp_Pnt>, 5> aSpanWitnesses;
      int                                      anIndex    = 0;
      bool                                     isAccurate = true;
      for (double aT : {0.21132486540518713, 0.25, 0.5, 0.75, 0.78867513459481287})
      {
        if (theRange.UserBreak())
        {
          return false;
        }
        const double aS = 1.0 - aT, aParameter = theA.Parameter + aH * aT;
        const gp_Pnt aPoint = thePointAt(aParameter);
        gp_Pnt       aFitted;
        if (aDegree == 5)
        {
          auto aControls = aQuintic;
          for (int aLevel = 5; aLevel > 0; --aLevel)
          {
            for (int aPole = 0; aPole < aLevel; ++aPole)
            {
              aControls[aPole] =
                gp_Pnt(aS * aControls[aPole].XYZ() + aT * aControls[aPole + 1].XYZ());
            }
          }
          aFitted = aControls[0];
        }
        else
        {
          aFitted = gp_Pnt(aS * aS * aS * aP0 + 3.0 * aT * aS * aS * aP1 + 3.0 * aT * aT * aS * aP2
                           + aT * aT * aT * aP3);
        }
        if (!(aFitted.Distance(aPoint) <= theTolerance))
        {
          isAccurate = false;
          break;
        }
        aSpanWitnesses[anIndex++] = {aParameter, aPoint};
      }
      if (isAccurate)
      {
        if (aRefineEnds && (theA.Parameter == 0.0 || theB.Parameter == 1.0))
        {
          // At an eased endpoint the speed vanishes. One extra subdivision
          // reduces the leading one-sided tangent-direction error.
          aRefineEnds = false;
        }
        else
        {
          aSamples.push_back(theB);
          aWitnesses.insert(aWitnesses.end(), aSpanWitnesses.begin(), aSpanWitnesses.end());
          return true;
        }
      }
    }
    const double aMid = theA.Parameter + aH / 2.0;
    if (aStationCount >= theMaxSamples || aMid - theA.Parameter <= Precision::PConfusion()
        || theB.Parameter - aMid <= Precision::PConfusion())
    {
      throw Standard_ConstructionError(theCapacityError);
    }
    ++aStationCount;
    const RevolvedContactSample aMiddle = theSampleAt(aMid, aDegree);
    return theRefine(theRefine, theA, aMiddle, aRefineEnds)
           && theRefine(theRefine, aMiddle, theB, aRefineEnds);
  };
  if (!aRefine(aRefine, aFirst, aLast, theRefineEnds))
  {
    return {};
  }

  const int                  aCount           = static_cast<int>(aSamples.size());
  const int                  aPolesPerStation = aDegree == 5 ? 3 : 2;
  NCollection_Array1<gp_Pnt> aPoles(1, aPolesPerStation * aCount);
  NCollection_Array1<double> aKnots(1, aCount);
  NCollection_Array1<int>    aMults(1, aCount);
  for (int anIndex = 0; anIndex < aCount; ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const RevolvedContactSample& aStation = aSamples[anIndex];
    aKnots(anIndex + 1)                   = aStation.Parameter;
    aMults(anIndex + 1) = anIndex == 0 || anIndex == aCount - 1 ? aDegree + 1 : aPolesPerStation;
    const double aLeft  = anIndex == 0 ? 0.0 : aSamples[anIndex - 1].Parameter - aStation.Parameter;
    const double aRight =
      anIndex == aCount - 1 ? 0.0 : aSamples[anIndex + 1].Parameter - aStation.Parameter;
    if (aDegree == 5)
    {
      aPoles(3 * anIndex + 1) = QuinticContactControl(aStation, aLeft, aLeft);
      aPoles(3 * anIndex + 2) = QuinticContactControl(aStation, aLeft, aRight);
      aPoles(3 * anIndex + 3) = QuinticContactControl(aStation, aRight, aRight);
    }
    else
    {
      // Double interior knots reproduce adjacent C1 cubic Hermite spans.
      aPoles(2 * anIndex + 1) = aStation.Point.Translated((aLeft / 3.0) * aStation.Tangent);
      aPoles(2 * anIndex + 2) = aStation.Point.Translated((aRight / 3.0) * aStation.Tangent);
    }
  }
  const occ::handle<Geom_BSplineCurve> aCurve =
    new Geom_BSplineCurve(aPoles, aKnots, aMults, aDegree);
  if (aDegree == 5)
  {
    // Exact knot insertion should recover the intended quintic Bezier nets.
    // Reserve part of the existing fit tolerance for numerical construction.
    GeomConvert_BSplineCurveToBezierCurve anArcs(aCurve);
    if (anArcs.NbArcs() != aCount - 1)
    {
      throw Standard_ConstructionError(theResidualError);
    }
    for (int anIndex = 1; anIndex < aCount; ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return {};
      }
      const auto aControls = QuinticContactControls(aSamples[anIndex - 1], aSamples[anIndex]);
      const auto anArc     = anArcs.Arc(anIndex);
      for (int aPole = 1; aPole <= 6; ++aPole)
      {
        if (!(anArc->Pole(aPole).Distance(aControls[aPole - 1]) <= 0.25 * theTolerance))
        {
          throw Standard_ConstructionError(theResidualError);
        }
      }
    }
  }
  for (const auto& aWitness : aWitnesses)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    if (!(aCurve->Value(aWitness.first).Distance(aWitness.second) <= theTolerance))
    {
      throw Standard_ConstructionError(theResidualError);
    }
  }
  return theRange.More() ? aCurve : occ::handle<Geom_BSplineCurve>();
}

//! Fit an isolated cylindrical contact branch in its existing eased meridian
//! parameter. A null result without cancellation means the branch is not
//! sufficiently regular for the derivative bound.
template <class PointEvaluator>
occ::handle<Geom_BSplineCurve> FitRegularCylinderGenerator(const gp_Cylinder&     theCylinder,
                                                           const ContactVelocity& theVelocity,
                                                           double                 theFirst,
                                                           double                 theLast,
                                                           const PointEvaluator&  thePointAt,
                                                           double                 theTolerance,
                                                           int                    theMaxSamples,
                                                           const Message_ProgressRange& theRange,
                                                           int  theDegree       = 3,
                                                           bool theSelectDegree = false)
{
  if (theDegree != 3 && theDegree != 5)
  {
    throw Standard_ConstructionError("Unsupported contact generator degree");
  }
  const gp_Ax3&  aFrame = theCylinder.Position();
  const gp_Vec   anX(aFrame.XDirection()), aY(aFrame.YDirection()), anAxis(aFrame.Direction());
  const double   aRadius = theCylinder.Radius(), aSpan = theLast - theFirst;
  const gp_Pnt   aCenter             = aFrame.Location().Translated(theFirst * anAxis);
  const gp_Vec   aVelocity           = theVelocity.At(aCenter);
  const gp_Vec   aVelocityDerivative = theVelocity.Angular.Crossed(anAxis);
  const gp_Vec2d aW0(aVelocity.Dot(anX), aVelocity.Dot(aY));
  const gp_Vec2d aSlope(aVelocityDerivative.Dot(anX), aVelocityDerivative.Dot(aY));
  const double   aSlopeLength = aSlope.Magnitude();
  const double   aMargin =
    64.0 * std::numeric_limits<double>::epsilon()
    * (theVelocity.Angular.Magnitude() * (theVelocity.Origin.Distance(aCenter) + aSpan)
       + theVelocity.Linear.Magnitude() + aW0.Magnitude());
  const auto aLowerAmplitude = [&](double theLo, double theHi) {
    const double aClosest =
      aSlopeLength > 0.0 ? std::clamp(-aW0.Dot(aSlope / aSlopeLength) / aSlopeLength, theLo, theHi)
                         : theLo;
    return (aW0 + aClosest * aSlope).Magnitude() - aMargin;
  };
  if (!(aLowerAmplitude(0.0, aSpan) > Precision::Confusion()))
  {
    return {};
  }
  const double aPi        = std::acos(-1.0);
  const auto   anOffsetAt = [&](double theT) { return aSpan * (1.0 - std::cos(aPi * theT)) / 2.0; };

  const auto aSampleAt = [&](double theT, int theFitDegree) {
    const gp_Pnt aPoint = thePointAt(theT);
    if (theFitDegree == 3 && (theT == 0.0 || theT == 1.0))
    {
      return RevolvedContactSample{theT, aPoint, gp_Vec()};
    }
    const double   anOffset    = anOffsetAt(theT);
    const gp_Vec2d aW          = aW0 + anOffset * aSlope;
    const double   anAmplitude = aW.Magnitude();
    const double   aPhi        = (aW / anAmplitude).Crossed(aSlope) / anAmplitude;
    const gp_Vec   aRadial(aCenter.Translated(anOffset * anAxis), aPoint);
    const gp_Vec   aCircumferential = -aRadial.Dot(aY) * anX + aRadial.Dot(anX) * aY;
    const double   aV               = aSpan * aPi * std::sin(aPi * theT) / 2.0;
    const gp_Vec   aTangent         = anAxis + aPhi * aCircumferential;
    if (theFitDegree == 3)
    {
      return RevolvedContactSample{theT, aPoint, aV * aTangent};
    }
    const double aV1            = theT == 0.0 || theT == 1.0 ? 0.0 : aV;
    const double aV2            = aSpan * aPi * aPi * std::cos(aPi * theT) / 2.0;
    const gp_Vec aRadialXY      = aRadial.Dot(anX) * anX + aRadial.Dot(aY) * aY;
    const double aPhi2          = -2.0 * aPhi * (aW / anAmplitude).Dot(aSlope / anAmplitude);
    const gp_Vec anAcceleration = aPhi2 * aCircumferential - (aPhi * aPhi) * aRadialXY;
    return RevolvedContactSample{theT,
                                 aPoint,
                                 aV1 * aTangent,
                                 (aV1 * aV1) * anAcceleration + aV2 * aTangent};
  };
  const auto anErrorBound = [&](double theLo, double theHi, int theFitDegree) {
    // For a regular affine complex velocity w, phi=Im(log(w)) plus a
    // constant. The kth derivative of its unit direction is bounded by
    // k! * (|w'| / min|w|)^k. Compose with the eased meridian via chain rule.
    const double aQ  = aSlopeLength / aLowerAmplitude(anOffsetAt(theLo), anOffsetAt(theHi));
    const double aM1 = 1.0 + aRadius * aQ;
    const double aM2 = 2.0 * aRadius * aQ * aQ;
    const double aM3 = 3.0 * aQ * aM2;
    const double aM4 = 4.0 * aQ * aM3;
    if (theFitDegree == 5)
    {
      const double aM5 = 5.0 * aQ * aM4;
      return EasedQuinticContactBound(aSpan,
                                      theLo,
                                      theHi,
                                      {0.0, aM1, aM2, aM3, aM4, aM5, 6.0 * aQ * aM5});
    }
    return EasedContactHermiteBound(aSpan, theLo, theHi, aM1, aM2, aM3, aM4);
  };
  return FitRegularContactGenerator(thePointAt,
                                    aSampleAt,
                                    anErrorBound,
                                    theTolerance,
                                    theMaxSamples,
                                    theRange,
                                    "Cylindrical contact exceeded fitting capacity",
                                    "Non-finite cylindrical contact fit bound",
                                    "Cylindrical contact generator missed the fit tolerance",
                                    false,
                                    theDegree,
                                    theSelectDegree);
}

//! Fit a regular cone contact branch using its signed slant meridian.
//! Keep the legacy fit for an apex or a potentially merged contact root.
template <class PointEvaluator>
occ::handle<Geom_BSplineCurve> FitRegularConeGenerator(const gp_Cone&               theCone,
                                                       const ContactVelocity&       theVelocity,
                                                       double                       theFirst,
                                                       double                       theLast,
                                                       const PointEvaluator&        thePointAt,
                                                       double                       theTolerance,
                                                       int                          theMaxSamples,
                                                       const Message_ProgressRange& theRange,
                                                       int                          theDegree = 3,
                                                       bool theSelectDegree = false)
{
  if (theDegree != 3 && theDegree != 5)
  {
    throw Standard_ConstructionError("Unsupported contact generator degree");
  }
  const gp_Ax3& aFrame = theCone.Position();
  const gp_Vec  anX(aFrame.XDirection()), aY(aFrame.YDirection()), anAxis(aFrame.Direction());
  const double  aSin = std::sin(theCone.SemiAngle()), aCos = std::cos(theCone.SemiAngle());
  const double  aRefRadius = theCone.RefRadius(), aSpan = theLast - theFirst;
  const double  aFirstRadius = aRefRadius + aSin * theFirst;
  const double  aLastRadius  = aRefRadius + aSin * theLast;
  const double  aRadiusMargin =
    64.0 * std::numeric_limits<double>::epsilon()
    * (std::abs(aRefRadius) + std::abs(aSin * theFirst) + std::abs(aSin * theLast));
  if (!(std::min(aFirstRadius, aLastRadius) - aRadiusMargin > Precision::Confusion()))
  {
    return {};
  }

  // The cone's unit normal is cos(alpha)*e - sin(alpha)*Z with e the
  // radial unit vector in the actual chart. The normal speed is W(v).e+D.
  const gp_Pnt&  anOrigin            = aFrame.Location();
  const gp_Vec   aVelocity           = theVelocity.At(anOrigin);
  const gp_Vec   aVelocityDerivative = theVelocity.Angular.Crossed(anAxis);
  const gp_Vec2d aSlope(aVelocityDerivative.Dot(anX), aVelocityDerivative.Dot(aY));
  const gp_Vec2d aW0          = aCos * gp_Vec2d(aVelocity.Dot(anX), aVelocity.Dot(aY))
                                + (aSin * aRefRadius + theFirst) * aSlope;
  const double   aD           = -aSin * aVelocity.Dot(anAxis);
  const double   aSlopeLength = aSlope.Magnitude();
  const double aMargin = 64.0 * std::numeric_limits<double>::epsilon()
                         * (theVelocity.Angular.Magnitude()
                              * (theVelocity.Origin.Distance(anOrigin) + std::abs(aSin * aRefRadius)
                                 + std::max(std::abs(theFirst), std::abs(theLast)))
                            + theVelocity.Linear.Magnitude() + aW0.Magnitude() + std::abs(aD));
  const double anAbsD  = std::abs(aD) + aMargin;
  const auto   aLowerGap = [&](double theLo, double theHi) {
    const double aClosest =
      aSlopeLength > 0.0 ? std::clamp(-aW0.Dot(aSlope / aSlopeLength) / aSlopeLength, theLo, theHi)
                         : theLo;
    const double aMinAmplitude = (aW0 + aClosest * aSlope).Magnitude() - aMargin;
    return aMinAmplitude - anAbsD > Precision::Confusion()
             ? std::sqrt(aMinAmplitude - anAbsD) * std::sqrt(aMinAmplitude + anAbsD)
             : 0.0;
  };
  const double aBranchGap = aLowerGap(0.0, aSpan);
  if (!(aBranchGap > Precision::Confusion()) || !std::isfinite(aBranchGap))
  {
    return {};
  }

  const double aPi        = std::acos(-1.0);
  const auto   anOffsetAt = [&](double theT) { return aSpan * (1.0 - std::cos(aPi * theT)) / 2.0; };
  const gp_Pnt aCenter    = anOrigin.Translated((aCos * theFirst) * anAxis);
  const auto   aSampleAt  = [&](double theT, int theFitDegree) {
    const gp_Pnt aPoint = thePointAt(theT);
    if (theFitDegree == 3 && (theT == 0.0 || theT == 1.0))
    {
      return RevolvedContactSample{theT, aPoint, gp_Vec()};
    }
    const double   anOffset = anOffsetAt(theT);
    const double   aRadius  = aFirstRadius + aSin * anOffset;
    const gp_Vec   aRadial(aCenter.Translated((aCos * anOffset) * anAxis), aPoint);
    const gp_Vec2d anE(aRadial.Dot(anX) / aRadius, aRadial.Dot(aY) / aRadius);
    const gp_Vec2d aT(-anE.Y(), anE.X());
    const gp_Vec2d aW           = aW0 + anOffset * aSlope;
    const double   aDenominator = aW.Dot(aT);
    if (!(std::abs(aDenominator) > Precision::Confusion()) || !std::isfinite(aDenominator))
    {
      throw Standard_ConstructionError("Non-finite or singular conical contact tangent");
    }
    const double aPhi     = -aSlope.Dot(anE) / aDenominator;
    const gp_Vec aTangent = aCos * anAxis + aSin * (anE.X() * anX + anE.Y() * aY)
                            + (aRadius * aPhi) * (aT.X() * anX + aT.Y() * aY);
    const double aV       = aSpan * aPi * std::sin(aPi * theT) / 2.0;
    if (theFitDegree == 3)
    {
      return RevolvedContactSample{theT, aPoint, aV * aTangent};
    }
    const double aV1   = theT == 0.0 || theT == 1.0 ? 0.0 : aV;
    const double aV2   = aSpan * aPi * aPi * std::cos(aPi * theT) / 2.0;
    const double aPhi2 = -(2.0 * aPhi * aSlope.Dot(aT) - aPhi * aPhi * aW.Dot(anE)) / aDenominator;
    const gp_Vec anAcceleration =
      (-aRadius * aPhi * aPhi) * (anE.X() * anX + anE.Y() * aY)
      + (2.0 * aSin * aPhi + aRadius * aPhi2) * (aT.X() * anX + aT.Y() * aY);
    return RevolvedContactSample{theT,
                                 aPoint,
                                 aV1 * aTangent,
                                 (aV1 * aV1) * anAcceleration + aV2 * aTangent};
  };
  const auto anErrorBound = [&](double theLo, double theHi, int theFitDegree) {
    const double aLo = anOffsetAt(theLo), aHi = anOffsetAt(theHi);
    const double aGap = aLowerGap(aLo, aHi);
    const double aMaxRadius =
      std::max(aFirstRadius + aSin * aLo, aFirstRadius + aSin * aHi) + aRadiusMargin;
    // From e.e=1, bound the radial component of each derivative e^(k).
    // W.e=-D and affine W give its tangential component via the root gap.
    constexpr int         aBinomial[7][7] = {{1},
                                             {1, 1},
                                             {1, 2, 1},
                                             {1, 3, 3, 1},
                                             {1, 4, 6, 4, 1},
                                             {1, 5, 10, 10, 5, 1},
                                             {1, 6, 15, 20, 15, 6, 1}};
    std::array<double, 7> anE{1.0};
    for (int aK = 1; aK <= theFitDegree + 1; ++aK)
    {
      double aRadial = 0.0;
      for (int aJ = 1; aJ < aK; ++aJ)
      {
        aRadial += 0.5 * aBinomial[aK][aJ] * anE[aJ] * anE[aK - aJ];
      }
      const double aTangent = (aK * aSlopeLength * anE[aK - 1] + anAbsD * aRadial) / aGap;
      anE[aK]               = std::hypot(aRadial, aTangent);
    }
    const double aM1      = 1.0 + aMaxRadius * anE[1];
    const double anAbsSin = std::abs(aSin);
    const double aM2      = aMaxRadius * anE[2] + 2.0 * anAbsSin * anE[1];
    const double aM3      = aMaxRadius * anE[3] + 3.0 * anAbsSin * anE[2];
    const double aM4      = aMaxRadius * anE[4] + 4.0 * anAbsSin * anE[3];
    if (theFitDegree == 5)
    {
      return EasedQuinticContactBound(aSpan,
                                      theLo,
                                      theHi,
                                      {0.0,
                                       aM1,
                                       aM2,
                                       aM3,
                                       aM4,
                                       aMaxRadius * anE[5] + 5.0 * anAbsSin * anE[4],
                                       aMaxRadius * anE[6] + 6.0 * anAbsSin * anE[5]});
    }
    return EasedContactHermiteBound(aSpan, theLo, theHi, aM1, aM2, aM3, aM4);
  };
  return FitRegularContactGenerator(thePointAt,
                                    aSampleAt,
                                    anErrorBound,
                                    theTolerance,
                                    theMaxSamples,
                                    theRange,
                                    "Conical contact exceeded fitting capacity",
                                    "Non-finite conical contact fit bound",
                                    "Conical contact generator missed the fit tolerance",
                                    false,
                                    theDegree,
                                    theSelectDegree);
}

//! Range of a constant plus one harmonic on an angular interval.
inline std::pair<double, double> ContactHarmonicRange(double theConstant,
                                                      double theCos,
                                                      double theSin,
                                                      double theFirst,
                                                      double theLast)
{
  const double aPi = std::acos(-1.0), aPeriod = 2.0 * aPi;
  const double anAmplitude = std::hypot(theCos, theSin);
  if (anAmplitude == 0.0)
  {
    return {theConstant, theConstant};
  }
  if (theLast - theFirst >= aPeriod)
  {
    return {theConstant - anAmplitude, theConstant + anAmplitude};
  }
  const auto aValue = [&](double theAngle) {
    return theConstant + theCos * std::cos(theAngle) + theSin * std::sin(theAngle);
  };
  const double aFirstValue = aValue(theFirst), aLastValue = aValue(theLast);
  double       aMin = std::min(aFirstValue, aLastValue), aMax = std::max(aFirstValue, aLastValue);
  const double aPhase = std::atan2(theSin, theCos);
  const double anAngleMargin =
    64.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(theFirst) + std::abs(theLast));
  const auto containsExtremum = [&](double thePhase) {
    const double anAngle =
      thePhase + aPeriod * std::ceil((theFirst - anAngleMargin - thePhase) / aPeriod);
    return anAngle <= theLast + anAngleMargin;
  };
  if (containsExtremum(aPhase))
  {
    aMax = theConstant + anAmplitude;
  }
  if (containsExtremum(aPhase + aPi))
  {
    aMin = theConstant - anAmplitude;
  }
  return {aMin, aMax};
}

namespace TorusContactFit
{
//! Outward-expanded intervals for the local fourth-derivative certificate.
struct Interval
{
  double Low  = 0.0;
  double High = 0.0;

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
};

inline Interval Enclose(double theLow, double theHigh)
{
  return {std::nextafter(theLow, -std::numeric_limits<double>::infinity()),
          std::nextafter(theHigh, std::numeric_limits<double>::infinity())};
}

inline Interval operator+(Interval theA, Interval theB)
{
  return Enclose(theA.Low + theB.Low, theA.High + theB.High);
}

inline Interval operator-(Interval theA, Interval theB)
{
  return Enclose(theA.Low - theB.High, theA.High - theB.Low);
}

inline Interval operator*(Interval theA, Interval theB)
{
  const auto aLimits = std::minmax(
    {theA.Low * theB.Low, theA.Low * theB.High, theA.High * theB.Low, theA.High * theB.High});
  return Enclose(aLimits.first, aLimits.second);
}

inline Interval operator/(Interval theA, Interval theB)
{
  if (!(theB.Low > 0.0))
  {
    throw Standard_ConstructionError("Unresolved toroidal contact interval denominator");
  }
  return theA * Enclose(1.0 / theB.High, 1.0 / theB.Low);
}

//! Taylor coefficients enclose derivatives divided by their factorials.
template <std::size_t N>
using Series = std::array<Interval, N>;

template <std::size_t N>
inline Series<N> operator+(const Series<N>& theA, const Series<N>& theB)
{
  Series<N> aResult;
  for (int aK = 0; aK < static_cast<int>(N); ++aK)
  {
    aResult[aK] = theA[aK] + theB[aK];
  }
  return aResult;
}

template <std::size_t N>
inline Series<N> operator-(const Series<N>& theA, const Series<N>& theB)
{
  Series<N> aResult;
  for (int aK = 0; aK < static_cast<int>(N); ++aK)
  {
    aResult[aK] = theA[aK] - theB[aK];
  }
  return aResult;
}

template <std::size_t N>
inline Series<N> operator*(Interval theScale, const Series<N>& theSeries)
{
  Series<N> aResult;
  for (int aK = 0; aK < static_cast<int>(N); ++aK)
  {
    aResult[aK] = theScale * theSeries[aK];
  }
  return aResult;
}

template <std::size_t N>
inline Series<N> operator*(const Series<N>& theA, const Series<N>& theB)
{
  Series<N> aResult{};
  for (int aK = 0; aK < static_cast<int>(N); ++aK)
  {
    for (int aJ = 0; aJ <= aK; ++aJ)
    {
      aResult[aK] = aResult[aK] + theA[aJ] * theB[aK - aJ];
    }
  }
  return aResult;
}

template <std::size_t N>
inline Series<N> Divide(const Series<N>& theA, const Series<N>& theB)
{
  Series<N> aResult{};
  for (int aK = 0; aK < static_cast<int>(N); ++aK)
  {
    Interval aRemainder = theA[aK];
    for (int aJ = 1; aJ <= aK; ++aJ)
    {
      aRemainder = aRemainder - theB[aJ] * aResult[aK - aJ];
    }
    aResult[aK] = aRemainder / theB[0];
  }
  return aResult;
}

template <std::size_t N>
inline Series<N> SquareRoot(const Series<N>& theSeries)
{
  Series<N> aResult{};
  if (!(theSeries[0].Low > 0.0))
  {
    throw Standard_ConstructionError("Unresolved toroidal contact interval discriminant");
  }
  aResult[0] = Enclose(std::sqrt(theSeries[0].Low), std::sqrt(theSeries[0].High));
  for (int aK = 1; aK < static_cast<int>(N); ++aK)
  {
    Interval aRemainder = theSeries[aK];
    for (int aJ = 1; aJ < aK; ++aJ)
    {
      aRemainder = aRemainder - aResult[aJ] * aResult[aK - aJ];
    }
    aResult[aK] = aRemainder / (Interval(2.0) * aResult[0]);
  }
  return aResult;
}

// Derive sin(v(u)) and cos(v(u)) from S'=C*v' and C'=-S*v'.
template <std::size_t N>
inline std::pair<Series<N>, Series<N>> SinCos(const Series<N>& theV)
{
  Series<N>    aSin{}, aCos{};
  const double aMargin = 64.0 * std::numeric_limits<double>::epsilon() * (1.0 + theV[0].AbsMax());
  const auto   aS      = ContactHarmonicRange(0.0, 0.0, 1.0, theV[0].Low, theV[0].High);
  const auto   aC      = ContactHarmonicRange(0.0, 1.0, 0.0, theV[0].Low, theV[0].High);
  aSin[0]              = Enclose(aS.first - aMargin, aS.second + aMargin);
  aCos[0]              = Enclose(aC.first - aMargin, aC.second + aMargin);
  for (int aK = 1; aK < static_cast<int>(N); ++aK)
  {
    Interval aSine{}, aCosine{};
    for (int aJ = 1; aJ <= aK; ++aJ)
    {
      aSine   = aSine + Interval(aJ) * theV[aJ] * aCos[aK - aJ];
      aCosine = aCosine - Interval(aJ) * theV[aJ] * aSin[aK - aJ];
    }
    aSin[aK] = aSine / Interval(aK);
    aCos[aK] = aCosine / Interval(aK);
  }
  return {aSin, aCos};
}
} // namespace TorusContactFit

//! Fit a regular ring-torus contact branch in the eased meridian angle.
//! Contact roots that may merge anywhere on the branch retain the legacy fit.
template <class PointEvaluator>
occ::handle<Geom_BSplineCurve> FitRegularTorusGenerator(const gp_Torus&              theTorus,
                                                        const ContactVelocity&       theVelocity,
                                                        double                       theFirst,
                                                        double                       theLast,
                                                        const PointEvaluator&        thePointAt,
                                                        double                       theTolerance,
                                                        int                          theMaxSamples,
                                                        const Message_ProgressRange& theRange,
                                                        int                          theDegree = 3,
                                                        bool theSelectDegree = false)
{
  if (theDegree != 3 && theDegree != 5)
  {
    throw Standard_ConstructionError("Unsupported contact generator degree");
  }
  const gp_Ax3& aFrame = theTorus.Position();
  const gp_Vec  anX(aFrame.XDirection()), aY(aFrame.YDirection()), anAxis(aFrame.Direction());
  const double  aMajor = theTorus.MajorRadius(), aMinor = theTorus.MinorRadius();
  const double  aSpan         = theLast - theFirst;
  const double  anEpsilon     = 64.0 * std::numeric_limits<double>::epsilon();
  const double  aRadiusMargin = anEpsilon * (aMajor + aMinor);
  if (!(aMinor > Precision::Confusion() && aMajor - aMinor > aRadiusMargin && aSpan > 0.0)
      || ContactHarmonicRange(aMajor, aMinor, 0.0, theFirst, theLast).first - aRadiusMargin
           <= Precision::Confusion())
  {
    return {};
  }

  // The minor-radius terms cancel in the normal speed W(v).e+D(v).
  const gp_Pnt&  anOrigin            = aFrame.Location();
  const gp_Vec   aVelocity           = theVelocity.At(anOrigin);
  const gp_Vec   aVelocityDerivative = -aMajor * theVelocity.Angular.Crossed(anAxis);
  const gp_Vec2d anUnscaledA(aVelocity.Dot(anX), aVelocity.Dot(aY));
  const gp_Vec2d anUnscaledB(aVelocityDerivative.Dot(anX), aVelocityDerivative.Dot(aY));
  const double   anUnscaledC = aVelocity.Dot(anAxis);
  const double   aScale      = std::max({std::abs(anUnscaledA.X()),
                                         std::abs(anUnscaledA.Y()),
                                         std::abs(anUnscaledB.X()),
                                         std::abs(anUnscaledB.Y()),
                                         std::abs(anUnscaledC)});
  if (!(aScale > 0.0) || !std::isfinite(aScale))
  {
    return {};
  }
  const gp_Vec2d anA = anUnscaledA / aScale, aB = anUnscaledB / aScale;
  const double   aC = anUnscaledC / aScale;
  const double   aMargin =
    anEpsilon
    * (1.0
       + (theVelocity.Angular.Magnitude() * (theVelocity.Origin.Distance(anOrigin) + aMajor)
          + theVelocity.Linear.Magnitude())
           / aScale);
  // The scaled coefficient vectors have components of magnitude at most one.
  // Include an allowance for coefficient and harmonic evaluation roundoff.
  const double aSquareMargin = 32.0 * aMargin * (1.0 + aMargin);
  const double aAA = anA.SquareMagnitude(), aBB = aB.SquareMagnitude(), aCC = aC * aC;
  const double aWC = 0.5 * (aAA - aBB), aWS = anA.Dot(aB), aW0 = 0.5 * (aAA + aBB);
  const double aG0 = aW0 - 0.5 * aCC, aGC = aWC + 0.5 * aCC;
  const auto   aGap = [&](double theLo, double theHi) {
    const double aLowerG =
      ContactHarmonicRange(aG0, aGC, aWS, 2.0 * theLo, 2.0 * theHi).first - aSquareMargin;
    return aLowerG > 0.0 ? std::sqrt(aLowerG) : 0.0;
  };
  const auto aWUpper = [&](double theLo, double theHi, bool theDerivative) {
    return std::sqrt(std::max(0.0,
                              ContactHarmonicRange(aW0,
                                                   theDerivative ? -aWC : aWC,
                                                   theDerivative ? -aWS : aWS,
                                                   2.0 * theLo,
                                                   2.0 * theHi)
                                  .second
                                + aSquareMargin));
  };
  const auto aTrigUpper = [&](double theLo, double theHi, bool theCos) {
    return std::sqrt(
      std::max(0.0,
               ContactHarmonicRange(0.5, theCos ? 0.5 : -0.5, 0.0, 2.0 * theLo, 2.0 * theHi).second
                 + anEpsilon));
  };
  const double aBranchGap = aGap(theFirst, theLast);
  const double aSumUpper  = aWUpper(theFirst, theLast, false)
                            + (std::abs(aC) + aMargin) * aTrigUpper(theFirst, theLast, false);
  // G/(|W|+|D|) bounds the original root solver's amplitude-minus-abs(D).
  if (!(aBranchGap * aScale > Precision::Confusion()) || !std::isfinite(aBranchGap)
      || !(aBranchGap * aBranchGap / aSumUpper * aScale > Precision::Confusion()))
  {
    return {};
  }

  const double aPi         = std::acos(-1.0);
  const auto   aMeridianAt = [&](double theT) {
    return theT == 0.0   ? theFirst
           : theT == 1.0 ? theLast
                         : theFirst + aSpan * (1.0 - std::cos(aPi * theT)) / 2.0;
  };
  if (theRange.UserBreak())
  {
    return {};
  }
  const double aMidV   = aMeridianAt(0.5);
  const double aMidSin = std::sin(aMidV), aMidCos = std::cos(aMidV);
  const double aMidRadius = aMajor + aMinor * aMidCos;
  const gp_Vec aMidRadial(anOrigin.Translated((aMinor * aMidSin) * anAxis), thePointAt(0.5));
  if (theRange.UserBreak())
  {
    return {};
  }
  const gp_Vec2d aMidE(aMidRadial.Dot(anX) / aMidRadius, aMidRadial.Dot(aY) / aMidRadius);
  const double   aMidDet = (aMidCos * anA + aMidSin * aB).Crossed(aMidE);
  if (!std::isfinite(aMidDet) || !(std::abs(aMidDet) >= 0.5 * aGap(aMidV, aMidV))
      || !(std::abs(aMidDet) * aScale > Precision::Confusion()))
  {
    throw Standard_ConstructionError("Unresolved toroidal contact branch sign");
  }
  const double aRootSign = std::copysign(1.0, aMidDet);
  const auto   aSampleAt = [&](double theT, int theFitDegree) {
    const gp_Pnt aPoint = thePointAt(theT);
    if (theFitDegree == 3 && (theT == 0.0 || theT == 1.0))
    {
      return RevolvedContactSample{theT, aPoint, gp_Vec()};
    }
    const double   aV = aMeridianAt(theT), aCos = std::cos(aV), aSin = std::sin(aV);
    const double   aRadius = aMajor + aMinor * aCos;
    const gp_Vec   aRadial(anOrigin.Translated((aMinor * aSin) * anAxis), aPoint);
    const gp_Vec2d anE(aRadial.Dot(anX) / aRadius, aRadial.Dot(aY) / aRadius);
    const gp_Vec2d aT(-anE.Y(), anE.X());
    const gp_Vec2d aW = aCos * anA + aSin * aB, aWV = -aSin * anA + aCos * aB;
    const double   aDenominator = aW.Dot(aT);
    if (!(std::abs(aDenominator) * aScale > Precision::Confusion()) || !std::isfinite(aDenominator)
        || !(aRootSign * aDenominator < 0.0))
    {
      throw Standard_ConstructionError("Non-finite or singular toroidal contact tangent");
    }
    const double aPhi     = -(aWV.Dot(anE) + aC * aCos) / aDenominator;
    const gp_Vec aTangent = (-aMinor * aSin) * (anE.X() * anX + anE.Y() * aY)
                            + (aRadius * aPhi) * (aT.X() * anX + aT.Y() * aY)
                            + (aMinor * aCos) * anAxis;
    const double aV1 = theT == 0.0 || theT == 1.0 ? 0.0 : aSpan * aPi * std::sin(aPi * theT) / 2.0;
    if (theFitDegree == 3)
    {
      return RevolvedContactSample{theT, aPoint, aV1 * aTangent};
    }
    const double aV2 = aSpan * aPi * aPi * std::cos(aPi * theT) / 2.0;
    const double aPhi2 =
      -(-aW.Dot(anE) + 2.0 * aPhi * aWV.Dot(aT) - aPhi * aPhi * aW.Dot(anE) - aC * aSin)
      / aDenominator;
    const gp_Vec anAcceleration =
      (-aMinor * aCos - aRadius * aPhi * aPhi) * (anE.X() * anX + anE.Y() * aY)
      + (-2.0 * aMinor * aSin * aPhi + aRadius * aPhi2) * (aT.X() * anX + aT.Y() * aY)
      - (aMinor * aSin) * anAxis;
    return RevolvedContactSample{theT,
                                 aPoint,
                                 aV1 * aTangent,
                                 (aV1 * aV1) * anAcceleration + aV2 * aTangent};
  };

  // The norm recurrence below is inexpensive but can lose cancellations
  // between large harmonic terms. Enclose the fourth Taylor coefficient of
  // the explicit root in the actual eased parameter when it needs tightening.
  const auto aTaylorCoefficientBound = [&](double theLo, double theHi, auto theOrder) {
    constexpr int anOrder = decltype(theOrder)::value;
    using ContactSeries   = TorusContactFit::Series<anOrder + 1>;
    using namespace TorusContactFit;
    const auto aURange = [&](double theCos, double theSin) {
      const auto aLimits = ContactHarmonicRange(0.0, theCos, theSin, aPi * theLo, aPi * theHi);
      return Enclose(aLimits.first - anEpsilon, aLimits.second + anEpsilon);
    };
    const Interval aSinU = aURange(0.0, 1.0), aCosU = aURange(1.0, 0.0);
    const double   aLo = aMeridianAt(theLo), aHi = aMeridianAt(theHi);
    ContactSeries  aV{Enclose(aLo, aHi),
                      Interval(aSpan * aPi / 2.0) * aSinU,
                      Interval(aSpan * aPi * aPi / 4.0) * aCosU,
                      Interval(-aSpan * aPi * aPi * aPi / 12.0) * aSinU,
                      Interval(-aSpan * aPi * aPi * aPi * aPi / 48.0) * aCosU};
    if constexpr (anOrder == 6)
    {
      aV[5] = Interval(aSpan * std::pow(aPi, 5) / 240.0) * aSinU;
      aV[6] = Interval(aSpan * std::pow(aPi, 6) / 1440.0) * aCosU;
    }
    const auto [aSinV, aCosV] = SinCos(aV);
    const auto aCoefficient   = [&](double theValue) {
      return Enclose(theValue - aMargin, theValue + aMargin);
    };
    const ContactSeries aWX     = aCoefficient(anA.X()) * aCosV + aCoefficient(aB.X()) * aSinV;
    const ContactSeries aWY     = aCoefficient(anA.Y()) * aCosV + aCoefficient(aB.Y()) * aSinV;
    const ContactSeries aD      = aCoefficient(aC) * aSinV;
    ContactSeries       aH      = aWX * aWX + aWY * aWY;
    ContactSeries       aG      = aH - aD * aD;
    const auto          aHRange = ContactHarmonicRange(aW0, aWC, aWS, 2.0 * aLo, 2.0 * aHi);
    const auto          aGRange = ContactHarmonicRange(aG0, aGC, aWS, 2.0 * aLo, 2.0 * aHi);
    aH[0] = Enclose(aHRange.first - aSquareMargin, aHRange.second + aSquareMargin);
    aG[0] = Enclose(aGRange.first - aSquareMargin, aGRange.second + aSquareMargin);
    const ContactSeries aSignedGap = Interval(aRootSign) * SquareRoot(aG);
    const ContactSeries anEX       = Divide(Interval(-1.0) * (aD * aWX) - aSignedGap * aWY, aH);
    const ContactSeries anEY       = Divide(Interval(-1.0) * (aD * aWY) + aSignedGap * aWX, aH);
    ContactSeries       aRho = Enclose(aMinor - aRadiusMargin, aMinor + aRadiusMargin) * aCosV;
    aRho[0]                  = aRho[0] + Interval(aMajor);
    const ContactSeries aZ   = Enclose(aMinor - aRadiusMargin, aMinor + aRadiusMargin) * aSinV;
    return std::hypot((aRho * anEX)[anOrder].AbsMax(),
                      (aRho * anEY)[anOrder].AbsMax(),
                      aZ[anOrder].AbsMax());
  };
  const auto anErrorBound = [&](double theLo, double theHi, int theFitDegree) {
    const double aLo = aMeridianAt(theLo), aHi = aMeridianAt(theHi);
    const double aLocalGap = aGap(aLo, aHi);
    const double aMaxRadius =
      ContactHarmonicRange(aMajor, aMinor, 0.0, aLo, aHi).second + aRadiusMargin;
    const double aSin = aTrigUpper(aLo, aHi, false), aCos = aTrigUpper(aLo, aHi, true);
    const std::array<double, 2> aWB{aWUpper(aLo, aHi, false), aWUpper(aLo, aHi, true)};
    const std::array<double, 2> aDB{(std::abs(aC) + aMargin) * aSin,
                                    (std::abs(aC) + aMargin) * aCos};
    const std::array<double, 2> aRhoB{aMinor * aCos, aMinor * aSin};
    constexpr int               aBinomial[7][7] = {{1},
                                                   {1, 1},
                                                   {1, 2, 1},
                                                   {1, 3, 3, 1},
                                                   {1, 4, 6, 4, 1},
                                                   {1, 5, 10, 10, 5, 1},
                                                   {1, 6, 15, 20, 15, 6, 1}};
    std::array<double, 7>       anE{1.0}, aM{};
    for (int aK = 1; aK <= theFitDegree + 1; ++aK)
    {
      double aRadial  = 0.0;
      double aTangent = aDB[aK % 2];
      for (int aJ = 1; aJ < aK; ++aJ)
      {
        aRadial += 0.5 * aBinomial[aK][aJ] * anE[aJ] * anE[aK - aJ];
      }
      for (int aJ = 1; aJ <= aK; ++aJ)
      {
        aTangent += aBinomial[aK][aJ] * aWB[aJ % 2] * anE[aK - aJ];
      }
      anE[aK] = std::hypot(aRadial, (aTangent + aDB[0] * aRadial) / aLocalGap);
      // The pure meridian derivatives have combined spatial norm r.
      aM[aK] = aMinor + aMaxRadius * anE[aK];
      for (int aJ = 1; aJ < aK; ++aJ)
      {
        aM[aK] += aBinomial[aK][aJ] * aRhoB[aJ % 2] * anE[aK - aJ];
      }
    }
    const double aCoarseBound =
      theFitDegree == 5 ? EasedQuinticContactBound(aSpan, theLo, theHi, aM)
                        : EasedContactHermiteBound(aSpan, theLo, theHi, aM[1], aM[2], aM[3], aM[4]);
    if (aCoarseBound <= 0.5 * theTolerance)
    {
      return aCoarseBound;
    }
    const double aH = theHi - theLo, aH2 = aH * aH;
    const double aFactor        = theFitDegree == 5 ? aH2 * aH2 * aH2 / 64.0 : aH2 * aH2 / 16.0;
    const auto   aCoefficientAt = [&](double theFirst, double theLast) {
      return theFitDegree == 5
               ? aTaylorCoefficientBound(theFirst, theLast, std::integral_constant<int, 6>{})
               : aTaylorCoefficientBound(theFirst, theLast, std::integral_constant<int, 4>{});
    };
    double aBound = std::min(aCoarseBound, aFactor * aCoefficientAt(theLo, theHi));
    // Subdivide the derivative enclosure only. The Hermite span and its
    // width remain unchanged, and these subcells do not introduce knots.
    for (int aCount : {2, 4})
    {
      if (aBound <= 0.5 * theTolerance || theRange.UserBreak())
      {
        break;
      }
      double aMax       = 0.0;
      bool   isAccurate = true;
      for (int anIndex = 0; anIndex < aCount; ++anIndex)
      {
        const double aSubLo    = theLo + aH * anIndex / aCount;
        const double aSubHi    = theLo + aH * (anIndex + 1) / aCount;
        const double aSubBound = aFactor * aCoefficientAt(aSubLo, aSubHi);
        if (!(aSubBound <= 0.5 * theTolerance))
        {
          isAccurate = false;
          break;
        }
        aMax = std::max(aMax, aSubBound);
      }
      if (isAccurate)
      {
        aBound = std::min(aBound, aMax);
      }
    }
    return aBound;
  };
  return FitRegularContactGenerator(thePointAt,
                                    aSampleAt,
                                    anErrorBound,
                                    theTolerance,
                                    theMaxSamples,
                                    theRange,
                                    "Toroidal contact exceeded fitting capacity",
                                    "Non-finite toroidal contact fit bound",
                                    "Toroidal contact generator missed the fit tolerance",
                                    true,
                                    theDegree,
                                    theSelectDegree);
}

//! Fit contact generators on trimmed analytic surfaces of revolution.
//! Contact birth and exit events are bracketed in the meridian parameter.
//! Surface fitting is checked between knots against the analytic roots.
inline std::vector<occ::handle<Geom_BSplineCurve>> FitRevolvedGenerators(
  const TopoDS_Face&           theFace,
  const ContactVelocity&       theVelocity,
  double                       theTolerance,
  int                          theMaxSamples      = 257,
  const Message_ProgressRange& theRange           = {},
  int                          theGeneratorDegree = 3,
  bool                         theSelectDegree    = false)
{
  if (theGeneratorDegree != 3 && theGeneratorDegree != 5)
  {
    throw Standard_ConstructionError("Unsupported contact generator degree");
  }
  if (!std::isfinite(theTolerance) || theTolerance <= 0.0)
  {
    throw Standard_ConstructionError("Invalid revolved contact fit tolerance");
  }

  const BRepAdaptor_Surface aSurface(theFace);
  const double              aFirst = aSurface.FirstVParameter(), aLast = aSurface.LastVParameter();
  const double              aPi     = std::acos(-1.0);
  auto                      aProbes = RevolvedTrimContactStations(theFace, aSurface, theVelocity);
  const size_t              aTrimCount = aProbes.size();
  for (size_t anIndex = 1; anIndex < aTrimCount; ++anIndex)
  {
    aProbes.push_back(0.5 * (aProbes[anIndex - 1] + aProbes[anIndex]));
  }
  constexpr int aScanCount = 128;
  for (int anIndex = 1; anIndex < aScanCount; ++anIndex)
  {
    aProbes.push_back(aFirst + (aLast - aFirst) * anIndex / aScanCount);
  }
  std::sort(aProbes.begin(), aProbes.end());
  aProbes.erase(std::unique(aProbes.begin(), aProbes.end()), aProbes.end());
  std::vector<occ::handle<Geom_BSplineCurve>> aGenerators;
  for (int aBranch = 0; aBranch < 2; ++aBranch)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const auto aRoot = [&](double theV) {
      return RevolvedContactRoots(theFace, theVelocity, theV)[aBranch];
    };
    std::vector<double> aLimits{aFirst};
    bool                aPrevious = aRoot(aFirst).has_value();
    for (size_t anIndex = 1; anIndex < aProbes.size(); ++anIndex)
    {
      const double aV       = aProbes[anIndex];
      const bool   aPresent = aRoot(aV).has_value();
      if (aPresent != aPrevious)
      {
        double aLo = aProbes[anIndex - 1], aHi = aV;
        // A merging pair approaches its endpoint as a square root of the
        // meridian distance. Resolve the event down to machine precision.
        for (int aSecondIndex = 0; aSecondIndex < 64; ++aSecondIndex)
        {
          const double aMid = (aLo + aHi) * 0.5;
          if (aMid == aLo || aMid == aHi)
          {
            break;
          }
          if (aRoot(aMid).has_value() == aPrevious)
          {
            aLo = aMid;
          }
          else
          {
            aHi = aMid;
          }
        }
        // Use the side where the branch is defined.
        aLimits.push_back(aPresent ? aHi : aLo);
      }
      aPrevious = aPresent;
    }
    aLimits.push_back(aLast);

    for (std::size_t anIndex = 1; anIndex < aLimits.size(); ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return {};
      }
      const double anA = aLimits[anIndex - 1], aB = aLimits[anIndex];
      if (aB - anA <= Precision::PConfusion() || !aRoot(0.5 * (anA + aB)))
      {
        continue;
      }
      const auto aStartU = aRoot(anA), anEndU = aRoot(aB);
      if (!aStartU || !anEndU)
      {
        throw Standard_ConstructionError("Could not evaluate revolved contact ends");
      }
      const double aUSpan     = std::abs(*anEndU - *aStartU);
      const bool   useAzimuth = aB - anA < 0.01 * aUSpan && aUSpan < aPi;
      const auto   aPointAt   = [&](double theU) {
        if (useAzimuth)
        {
          if (theU <= 0.0)
          {
            return aSurface.Value(*aStartU, anA);
          }
          if (theU >= 1.0)
          {
            return aSurface.Value(*anEndU, aB);
          }
          const double aU  = *aStartU + theU * (*anEndU - *aStartU);
          double       aLo = anA, aHi = aB;
          const double aSpeedLo = RevolvedNormalSpeed(aSurface, theVelocity, aU, aLo);
          const double aSpeedHi = RevolvedNormalSpeed(aSurface, theVelocity, aU, aHi);
          if ((aSpeedLo < 0.0) == (aSpeedHi < 0.0))
          {
            throw Standard_ConstructionError("Could not bracket near-parallel revolved contact");
          }
          for (int anIndex = 0; anIndex < 48 && aHi - aLo > Precision::PConfusion(); ++anIndex)
          {
            const double aMid = 0.5 * (aLo + aHi);
            if ((RevolvedNormalSpeed(aSurface, theVelocity, aU, aMid) < 0.0) == (aSpeedLo < 0.0))
            {
              aLo = aMid;
            }
            else
            {
              aHi = aMid;
            }
          }
          return aSurface.Value(aU, 0.5 * (aLo + aHi));
        }
        const double aV = theU <= 0.0   ? anA
                          : theU >= 1.0 ? aB
                                        : anA + (aB - anA) * (0.5 * (1.0 - std::cos(aPi * theU)));
        const auto   aU = aRoot(aV);
        if (!aU)
        {
          throw Standard_ConstructionError("Revolved contact branch left supporting face");
        }
        return aSurface.Value(*aU, aV);
      };

      occ::handle<Geom_BSplineCurve> aCurve;
      if (aSurface.GetType() == GeomAbs_Cylinder && !useAzimuth
          && theVelocity.Angular.SquareMagnitude() > 0.0)
      {
        aCurve = FitRegularCylinderGenerator(aSurface.Cylinder(),
                                             theVelocity,
                                             anA,
                                             aB,
                                             aPointAt,
                                             theTolerance,
                                             theMaxSamples,
                                             theRange,
                                             theGeneratorDegree,
                                             theSelectDegree);
        if (theRange.UserBreak())
        {
          return {};
        }
        if (!aCurve.IsNull())
        {
          aGenerators.push_back(aCurve);
          continue;
        }
      }
      else if (aSurface.GetType() == GeomAbs_Cone && !useAzimuth
               && theVelocity.Angular.SquareMagnitude() > 0.0)
      {
        aCurve = FitRegularConeGenerator(aSurface.Cone(),
                                         theVelocity,
                                         anA,
                                         aB,
                                         aPointAt,
                                         theTolerance,
                                         theMaxSamples,
                                         theRange,
                                         theGeneratorDegree,
                                         theSelectDegree);
        if (theRange.UserBreak())
        {
          return {};
        }
        if (!aCurve.IsNull())
        {
          aGenerators.push_back(aCurve);
          continue;
        }
      }
      else if (aSurface.GetType() == GeomAbs_Torus && !useAzimuth
               && theVelocity.Angular.SquareMagnitude() > 0.0)
      {
        aCurve = FitRegularTorusGenerator(aSurface.Torus(),
                                          theVelocity,
                                          anA,
                                          aB,
                                          aPointAt,
                                          theTolerance,
                                          theMaxSamples,
                                          theRange,
                                          theGeneratorDegree,
                                          theSelectDegree);
        if (theRange.UserBreak())
        {
          return {};
        }
        if (!aCurve.IsNull())
        {
          aGenerators.push_back(aCurve);
          continue;
        }
      }
      for (int aCount = 17; aCount <= theMaxSamples; aCount = 2 * aCount - 1)
      {
        if (theRange.UserBreak())
        {
          return {};
        }
        const auto aPoints =
          occ::handle<NCollection_HArray1<gp_Pnt>>(new NCollection_HArray1<gp_Pnt>(1, aCount));
        const auto aParameters =
          occ::handle<NCollection_HArray1<double>>(new NCollection_HArray1<double>(1, aCount));
        for (int aSecondIndex = 1; aSecondIndex <= aCount; ++aSecondIndex)
        {
          const double aU = double(aSecondIndex - 1) / (aCount - 1);
          aParameters->SetValue(aSecondIndex, aU);
          aPoints->SetValue(aSecondIndex, aPointAt(aU));
        }
        GeomAPI_Interpolate aFit(aPoints, aParameters, false, Precision::Confusion());
        aFit.Perform();
        if (!aFit.IsDone())
        {
          continue;
        }

        double anError = 0.0;
        for (int aSecondIndex = 1; aSecondIndex < 4 * (aCount - 1); ++aSecondIndex)
        {
          const double aU = double(aSecondIndex) / (4 * (aCount - 1));
          anError         = std::max(anError, aFit.Curve()->Value(aU).Distance(aPointAt(aU)));
        }
        if (anError <= theTolerance)
        {
          aCurve = aFit.Curve();
          break;
        }
      }
      if (aCurve.IsNull() && theVelocity.Angular.SquareMagnitude() == 0.0)
      {
        // A nearly transverse translation can concentrate the contact turn
        // near one end. Refine failing spans without crowding the whole branch.
        std::vector<double> aKnots;
        for (int aSecondIndex = 0; aSecondIndex <= 16; ++aSecondIndex)
        {
          aKnots.push_back(double(aSecondIndex) / 16.0);
        }
        while (aKnots.size() <= static_cast<size_t>(theMaxSamples))
        {
          if (theRange.UserBreak())
          {
            return {};
          }
          const int  aCount = static_cast<int>(aKnots.size());
          const auto aPoints =
            occ::handle<NCollection_HArray1<gp_Pnt>>(new NCollection_HArray1<gp_Pnt>(1, aCount));
          const auto aParameters =
            occ::handle<NCollection_HArray1<double>>(new NCollection_HArray1<double>(1, aCount));
          for (int aSecondIndex = 1; aSecondIndex <= aCount; ++aSecondIndex)
          {
            aParameters->SetValue(aSecondIndex, aKnots[aSecondIndex - 1]);
            aPoints->SetValue(aSecondIndex, aPointAt(aKnots[aSecondIndex - 1]));
          }
          GeomAPI_Interpolate aFit(aPoints, aParameters, false, Precision::Confusion());
          aFit.Perform();
          if (!aFit.IsDone())
          {
            break;
          }

          bool                isAccurate = true;
          std::vector<double> aRefined{aKnots.front()};
          for (int aSecondIndex = 1; aSecondIndex < aCount; ++aSecondIndex)
          {
            const double aLeft = aKnots[aSecondIndex - 1], aRight = aKnots[aSecondIndex];
            double       anError = theTolerance;
            double       aWorst  = aLeft;
            for (double aFraction : {0.25, 0.5, 0.75})
            {
              const double aU         = aLeft + (aRight - aLeft) * aFraction;
              const auto   aPoint     = aPointAt(aU);
              const double aDeviation = aFit.Curve()->Value(aU).Distance(aPoint);
              if (aDeviation > anError
                  && aPoint.Distance(aPoints->Value(aSecondIndex)) > Precision::Confusion()
                  && aPoint.Distance(aPoints->Value(aSecondIndex + 1)) > Precision::Confusion())
              {
                anError = aDeviation;
                aWorst  = aU;
              }
              isAccurate = isAccurate && aDeviation <= theTolerance;
            }
            if (aWorst > aLeft)
            {
              aRefined.push_back(aWorst);
            }
            aRefined.push_back(aRight);
          }
          if (isAccurate)
          {
            aCurve = aFit.Curve();
            break;
          }
          if (aRefined.size() == aKnots.size())
          {
            break;
          }
          aKnots = std::move(aRefined);
        }
      }
      if (aCurve.IsNull())
      {
        throw Standard_ConstructionError("Revolved contact generator missed the fit tolerance");
      }
      aGenerators.push_back(aCurve);
    }
  }
  return aGenerators;
}

inline std::vector<occ::handle<Geom_BSplineCurve>> FitRevolvedScrewGenerators(
  const TopoDS_Face& theFace,
  const gp_Ax1&      theAxis,
  double             theRise,
  double             theTolerance)
{
  return FitRevolvedGenerators(theFace, ContactVelocity::Screw(theAxis, theRise), theTolerance);
}

//! Candidate spans on a manifold sharp edge where the two incident face
//! normals have opposite velocities. Parameters belong to the 3D edge.
//! The caller must still reject locally concave and globally buried spans.
inline std::vector<std::pair<double, double>> SharpContactSpans(const TopoDS_Edge& theEdge,
                                                                const TopoDS_Face& theFirstFace,
                                                                const TopoDS_Face& theSecondFace,
                                                                const ContactVelocity& theVelocity)
{
  if (theFirstFace.IsSame(theSecondFace) || BRep_Tool::Degenerated(theEdge))
  {
    return {};
  }
  if (!BRep_Tool::SameParameter(theEdge))
  {
    throw Standard_ConstructionError("Screw contact edge requires same-parameter pcurves");
  }

  const BRepAdaptor_Curve   anEdge(theEdge);
  const BRepAdaptor_Surface aFirstSurface(theFirstFace), aSecondSurface(theSecondFace);
  double                    aFirst, aLast;
  const auto aFirstPCurve  = BRep_Tool::CurveOnSurface(theEdge, theFirstFace, aFirst, aLast);
  const auto aSecondPCurve = BRep_Tool::CurveOnSurface(theEdge, theSecondFace, aFirst, aLast);
  if (aFirstPCurve.IsNull() || aSecondPCurve.IsNull())
  {
    throw Standard_ConstructionError("Missing screw contact pcurve");
  }

  aFirst                  = anEdge.FirstParameter();
  aLast                   = anEdge.LastParameter();
  const auto aNormalSpeed = [&](bool theOnFirst, double theT) {
    const auto&    aFace    = theOnFirst ? theFirstFace : theSecondFace;
    const auto&    aSurface = theOnFirst ? aFirstSurface : aSecondSurface;
    const auto&    aPCurve  = theOnFirst ? aFirstPCurve : aSecondPCurve;
    const gp_Pnt2d aUV      = aPCurve->Value(theT);
    gp_Pnt         aPoint;
    gp_Vec         aDu, aDv;
    aSurface.D1(aUV.X(), aUV.Y(), aPoint, aDu, aDv);
    gp_Vec aNormal = aDu.Crossed(aDv);
    if (aNormal.SquareMagnitude() <= gp::Resolution())
    {
      return 0.0;
    }
    aNormal.Normalize();
    if (aFace.Orientation() == TopAbs_REVERSED)
    {
      aNormal.Reverse();
    }
    return aNormal.Dot(theVelocity.At(anEdge.Value(theT)));
  };

  std::vector<double> aBreaks{aFirst, aLast};
  constexpr int       aSamples = 64;
  for (const bool anOnFirst : {true, false})
  {
    double aPrevious = aNormalSpeed(anOnFirst, aFirst);
    for (int anIndex = 1; anIndex <= aSamples; ++anIndex)
    {
      const double aU       = aFirst + (aLast - aFirst) * anIndex / aSamples;
      const double aCurrent = aNormalSpeed(anOnFirst, aU);
      if ((aPrevious < 0.0) != (aCurrent < 0.0))
      {
        double aLo = aFirst + (aLast - aFirst) * (anIndex - 1) / aSamples, aHi = aU;
        for (int aSecondIndex = 0; aSecondIndex < 48 && aHi - aLo > Precision::PConfusion();
             ++aSecondIndex)
        {
          const double aMid = (aLo + aHi) * 0.5;
          if ((aNormalSpeed(anOnFirst, aMid) < 0.0) == (aPrevious < 0.0))
          {
            aLo = aMid;
          }
          else
          {
            aHi = aMid;
          }
        }
        aBreaks.push_back((aLo + aHi) * 0.5);
      }
      aPrevious = aCurrent;
    }
  }

  std::sort(aBreaks.begin(), aBreaks.end());
  std::vector<std::pair<double, double>> aResult;
  for (std::size_t anIndex = 1; anIndex < aBreaks.size(); ++anIndex)
  {
    const double aLo = aBreaks[anIndex - 1], aHi = aBreaks[anIndex];
    if (aHi - aLo <= Precision::PConfusion())
    {
      continue;
    }
    const double aMid = (aLo + aHi) * 0.5;
    const double anA = aNormalSpeed(true, aMid), aB = aNormalSpeed(false, aMid);
    if (std::min(anA, aB) >= -Precision::Confusion() || std::max(anA, aB) <= Precision::Confusion())
    {
      continue;
    }

    if (!aResult.empty() && aLo - aResult.back().second <= Precision::PConfusion())
    {
      aResult.back().second = aHi;
    }
    else
    {
      aResult.emplace_back(aLo, aHi);
    }
  }
  return aResult;
}

inline std::vector<std::pair<double, double>> SharpScrewContactSpans(
  const TopoDS_Edge& theEdge,
  const TopoDS_Face& theFirstFace,
  const TopoDS_Face& theSecondFace,
  const gp_Ax1&      theAxis,
  double             theRise)
{
  return SharpContactSpans(theEdge,
                           theFirstFace,
                           theSecondFace,
                           ContactVelocity::Screw(theAxis, theRise));
}

//! Cubic or quintic endpoint Hermite controls of a constant screw trajectory.
//! The motion parameter is angle in radians; the second derivative has no
//! contribution from the constant axial advance.
inline std::array<gp_Pnt, 6> ScrewHermiteControls(const gp_Pnt& theStart,
                                                  const gp_Pnt& theEnd,
                                                  const gp_Ax1& theAxis,
                                                  double        theRise,
                                                  double        theStep,
                                                  int           theDegree)
{
  const gp_Vec anOmega(theAxis.Direction());
  const auto   aVelocity = [&](const gp_Pnt& thePoint) {
    return anOmega.Crossed(gp_Vec(theAxis.Location(), thePoint)) + theRise * anOmega;
  };
  if (theDegree == 3)
  {
    return {theStart,
            theStart.Translated((theStep / 3.0) * aVelocity(theStart)),
            theEnd.Translated((-theStep / 3.0) * aVelocity(theEnd)),
            theEnd,
            gp_Pnt(),
            gp_Pnt()};
  }
  const auto anAcceleration = [&](const gp_Pnt& thePoint) {
    return anOmega.Crossed(anOmega.Crossed(gp_Vec(theAxis.Location(), thePoint)));
  };
  const double aStep2 = theStep * theStep;
  return {theStart,
          theStart.Translated((theStep / 5.0) * aVelocity(theStart)),
          theStart.Translated((2.0 * theStep / 5.0) * aVelocity(theStart)
                              + (aStep2 / 20.0) * anAcceleration(theStart)),
          theEnd.Translated((-2.0 * theStep / 5.0) * aVelocity(theEnd)
                            + (aStep2 / 20.0) * anAcceleration(theEnd)),
          theEnd.Translated((-theStep / 5.0) * aVelocity(theEnd)),
          theEnd};
}

//! Projection of the Hermite remainder onto any unit direction gives the
//! same spatial bound. For a constant screw all even derivatives of order
//! at least two have magnitude equal to the orbital radius.
inline double ScrewHermiteError(double theRadius, double theStep, int theDegree)
{
  return theDegree == 3 ? theRadius * std::pow(theStep, 4) / 384.0
                        : theRadius * std::pow(theStep, 6) / 46080.0;
}

//! Count angular Hermite spans using the same error bound and capacity as
//! the actual ribbon construction. Zero denotes an infeasible candidate.
inline int ScrewMotionSpanCount(double theRadius,
                                double theAngle,
                                double theTolerance,
                                int    theDegree)
{
  const double aPi = std::acos(-1.0);
  const double aStepLimit =
    theRadius == 0.0
      ? aPi / 4.0
      : std::min(aPi / 4.0,
                 theDegree == 3 ? std::sqrt(std::sqrt((384.0 * theTolerance) / theRadius))
                                : std::sqrt(std::cbrt((46080.0 * theTolerance) / theRadius)));
  const double aRequired = std::ceil(theAngle / aStepLimit);
  if (!(aRequired <= 4096.0))
  {
    return 0;
  }
  int          aCount      = std::max(1, int(aRequired));
  const double aStepMargin = 2.0 * std::numeric_limits<double>::epsilon() * theAngle;
  if (theDegree == 5
      && ScrewHermiteError(theRadius, theAngle / aCount + aStepMargin, theDegree) > theTolerance)
  {
    if (++aCount > 4096)
    {
      return 0;
    }
  }
  const double aStep         = theAngle / aCount;
  const double aTerminalStep = theAngle - (aCount - 1) * aStep;
  if (theDegree == 5 && ScrewHermiteError(theRadius, aTerminalStep, theDegree) > theTolerance)
  {
    return 0;
  }
  return aCount;
}

//! Sweep a contact generator continuously along a screw motion. The
//! generator's rational control polygon and weights are retained exactly.
//! Cubic or quintic Hermite motion fits bound the approximation by
//! radius * step^4 / 384 or radius * step^6 / 46080 respectively, using the maximum pole radius.
inline occ::handle<Geom_BSplineSurface> FitScrewContactRibbon(
  const occ::handle<Geom_Curve>& theGenerator,
  const gp_Ax1&                  theAxis,
  double                         theRise,
  double                         theAngle,
  double                         theTolerance,
  const Message_ProgressRange&   theRange        = {},
  int                            theMotionDegree = 5,
  bool                           theSelectDegree = false)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (theGenerator.IsNull() || !std::isfinite(theRise) || !std::isfinite(theAngle)
      || theAngle <= Precision::Angular() || !std::isfinite(theTolerance) || theTolerance <= 0.0
      || (theMotionDegree != 3 && theMotionDegree != 5))
  {
    throw Standard_ConstructionError("Invalid screw contact ribbon input");
  }

  const auto aGenerator = GeomConvert::CurveToBSplineCurve(theGenerator);
  if (aGenerator->IsPeriodic())
  {
    aGenerator->SetNotPeriodic();
  }
  const gp_Vec anOmega(theAxis.Direction());
  double       aRadius = 0.0;
  for (int anIndex = 1; anIndex <= aGenerator->NbPoles(); ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const gp_Vec aDisplacement(theAxis.Location(), aGenerator->Pole(anIndex));
    aRadius = std::max(aRadius, anOmega.Crossed(aDisplacement).Magnitude());
  }

  int aDegree = theMotionDegree;
  if (theSelectDegree)
  {
    const int aCubicSpans   = ScrewMotionSpanCount(aRadius, theAngle, theTolerance, 3);
    const int aQuinticSpans = ScrewMotionSpanCount(aRadius, theAngle, theTolerance, 5);
    aDegree = SelectHermiteDegree(aCubicSpans, aQuinticSpans, 3, 5, theMotionDegree);
  }
  const int aCount =
    aDegree == 0 ? 0 : ScrewMotionSpanCount(aRadius, theAngle, theTolerance, aDegree);
  if (aCount == 0)
  {
    throw Standard_ConstructionError("Screw contact ribbon exceeded fitting capacity");
  }
  const double aStep = theAngle / aCount;

  NCollection_Array1<double> aKnots(1, aCount + 1);
  NCollection_Array1<int>    aMults(1, aCount + 1);
  for (int aSecondIndex = 0; aSecondIndex <= aCount; ++aSecondIndex)
  {
    aKnots(aSecondIndex + 1) = aSecondIndex == aCount ? theAngle : aSecondIndex * aStep;
    if (aDegree == 5 && aSecondIndex > 0
        && ScrewHermiteError(aRadius, aKnots(aSecondIndex + 1) - aKnots(aSecondIndex), aDegree)
             > theTolerance)
    {
      throw Standard_ConstructionError("Screw contact ribbon missed the fit tolerance");
    }
    aMults(aSecondIndex + 1) = aSecondIndex == 0 || aSecondIndex == aCount ? aDegree + 1 : aDegree;
  }

  NCollection_Array2<gp_Pnt> aPoles(1, aGenerator->NbPoles(), 1, aDegree * aCount + 1);
  NCollection_Array2<double> aWeights(1, aGenerator->NbPoles(), 1, aDegree * aCount + 1);
  for (int anIndex = 1; anIndex <= aGenerator->NbPoles(); ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const gp_Pnt aPole     = aGenerator->Pole(anIndex);
    gp_Pnt       aPrevious = aPole;
    aPoles(anIndex, 1)     = aPole;
    aWeights(anIndex, 1)   = aGenerator->Weight(anIndex);
    for (int aSecondIndex = 1; aSecondIndex <= aCount; ++aSecondIndex)
    {
      const double aT        = aKnots(aSecondIndex + 1);
      const gp_Pnt aPosition = aPole.Rotated(theAxis, aT).Translated((theRise * aT) * anOmega);
      const double aH        = aDegree == 3 ? aStep : aT - aKnots(aSecondIndex);
      const auto   aControls =
        ScrewHermiteControls(aPrevious, aPosition, theAxis, theRise, aH, aDegree);
      for (int aControl = 1; aControl <= aDegree; ++aControl)
      {
        const int aPoleIndex          = aDegree * (aSecondIndex - 1) + aControl + 1;
        aPoles(anIndex, aPoleIndex)   = aControls[aControl];
        aWeights(anIndex, aPoleIndex) = aGenerator->Weight(anIndex);
      }
      aPrevious = aPosition;
    }
  }

  return new Geom_BSplineSurface(aPoles,
                                 aWeights,
                                 aGenerator->Knots(),
                                 aKnots,
                                 aGenerator->Multiplicities(),
                                 aMults,
                                 aGenerator->Degree(),
                                 aDegree);
}

//! Retain the part of a planar contact chord without a strict local fold.
//! Both endpoints must satisfy the contact condition n dot velocity = 0.
//! The signed plane distance along the inverse orbit has second derivative
//! n dot (w cross (w cross (p - origin))). Axial advance has zero second
//! derivative. Negative distance is inside the solid, for an outward normal.
//! Zero is kept for higher-order and finite-motion classification.
inline std::optional<OrbitInterval> ExposedPlanarChord(const gp_Pnt& theFirst,
                                                       const gp_Pnt& theLast,
                                                       const gp_Dir& theOutward,
                                                       const gp_Ax1& theAxis)
{
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Vec aNormal(theOutward);
  const auto   aSecondDerivative = [&](const gp_Pnt& thePoint) {
    return aNormal.Dot(anOmega.Crossed(anOmega.Crossed(gp_Vec(theAxis.Location(), thePoint))));
  };
  const double aFirst = aSecondDerivative(theFirst);
  const double aLast  = aSecondDerivative(theLast);
  if (aFirst >= 0.0 && aLast >= 0.0)
  {
    return OrbitInterval{0.0, 1.0};
  }
  if (aFirst <= 0.0 && aLast <= 0.0)
  {
    return std::nullopt;
  }
  const double aRoot = aFirst / (aFirst - aLast);
  return aFirst > 0.0 ? OrbitInterval{0.0, aRoot} : OrbitInterval{aRoot, 1.0};
}

//! Fraction on a planar screw contact chord whose point returns to the same
//! infinite plane after the signed lag. The chord endpoints satisfy zero normal
//! velocity. Zero lag denotes the limiting fold; cap bounds must be checked by
//! the caller. Nonisolated planar branches require a different construction.
inline std::optional<double> PlanarRecontactFraction(const gp_Pnt& theFirst,
                                                     const gp_Pnt& theLast,
                                                     const gp_Dir& theOutward,
                                                     const gp_Ax1& theAxis,
                                                     double        theRise,
                                                     double        theLag)
{
  if (!std::isfinite(theRise) || !std::isfinite(theLag))
  {
    throw Standard_ConstructionError("Invalid planar screw recontact motion");
  }
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Vec aNormal(theOutward);
  const auto   aRadialDistance = [&](const gp_Pnt& thePoint) {
    const gp_Vec anOffset(theAxis.Location(), thePoint);
    return aNormal.Dot(anOffset - anOffset.Dot(anOmega) * anOmega);
  };
  const double aFirst    = aRadialDistance(theFirst);
  const double aLast     = aRadialDistance(theLast);
  const double aDelta    = aLast - aFirst;
  const double anAdvance = theRise * aNormal.Dot(anOmega);
  if (!std::isfinite(aDelta) || !std::isfinite(anAdvance) || aDelta == 0.0 || anAdvance == 0.0)
  {
    throw Standard_ConstructionError("Planar screw recontact is not isolated");
  }

  // Signed plane distance is A*(cos(lag)-1) + advance*(lag-sin(lag)).
  // Preserve the unwrapped lag in the numerator and avoid cancellation at zero.
  double aRatio;
  if (std::abs(theLag) < 0.01)
  {
    const double aSquare = theLag * theLag;
    aRatio               = theLag * (1.0 / 3.0 + aSquare * (1.0 / 90.0 + aSquare / 2520.0));
  }
  else
  {
    const double aReduced = std::remainder(theLag, 2.0 * std::acos(-1.0));
    if (aReduced == 0.0)
    {
      return std::nullopt;
    }
    const double aSinHalf = std::sin(0.5 * aReduced);
    aRatio                = (theLag - std::sin(aReduced)) / (2.0 * aSinHalf * aSinHalf);
  }
  const double aFraction = (anAdvance * aRatio - aFirst) / aDelta;
  if (!std::isfinite(aFraction))
  {
    throw Standard_ConstructionError("Could not resolve planar screw recontact");
  }
  return aFraction >= -Precision::PConfusion() && aFraction <= 1.0 + Precision::PConfusion()
           ? std::optional<double>(std::clamp(aFraction, 0., 1.))
           : std::nullopt;
}

//! An isolated intersection of the moved contact chord with a stationary face.
//! LineTransition describes crossing along the chord; the temporal derivative
//! describes the signed-distance change under the screw motion instead.
struct ChordRecontactRoot
{
  double                            Fraction;
  gp_Pnt2d                          UV;
  TopoDS_Face                       Face;
  TopAbs_State                      State;
  IntCurveSurface_TransitionOnCurve LineTransition;
  double                            ChordDerivative;
  double                            TemporalDerivative;
};

//! Enumerate all isolated recontacts of a finite straight chord at a nonzero
//! signed lag. Preserve tied face hits at seams for the continuation stage.
//! Finite-band visibility is decided separately by exact orbit classification.
inline NCollection_LinearVector<ChordRecontactRoot> IntersectChordRecontacts(
  const TopoDS_Solid&          theSource,
  const gp_Pnt&                theFirst,
  const gp_Pnt&                theLast,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theLag,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  if (theSource.IsNull() || !std::isfinite(theRise) || !std::isfinite(theLag) || theLag == 0.0
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion())
  {
    throw Standard_ConstructionError("Invalid finite chord recontact query");
  }
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Pnt aFirst = theFirst.Rotated(theAxis, theLag).Translated((theRise * theLag) * anOmega);
  const gp_Pnt aLast  = theLast.Rotated(theAxis, theLag).Translated((theRise * theLag) * anOmega);
  const gp_Vec aChord(aFirst, aLast);
  const double aLength = aChord.Magnitude();
  if (!(aLength > theTolerance) || !std::isfinite(aLength))
  {
    throw Standard_ConstructionError("Degenerate screw contact chord");
  }
  const gp_Lin                                 aLine(aFirst, gp_Dir(aChord));
  NCollection_LinearVector<ChordRecontactRoot> aRoots;
  for (TopExp_Explorer anIt(theSource, TopAbs_FACE); anIt.More(); anIt.Next())
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const TopoDS_Face         aFace = TopoDS::Face(anIt.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    IntCurvesFace_Intersector anIntersector(aFace, theTolerance);
    anIntersector.Perform(aLine, 0.0, aLength);
    if (!anIntersector.IsDone())
    {
      throw Standard_ConstructionError("Could not intersect moving contact chord with source face");
    }
    if (anIntersector.IsParallel())
    {
      if (aSurface.GetType() != GeomAbs_Plane || aSurface.Plane().Distance(aFirst) <= theTolerance)
      {
        throw Standard_ConstructionError("Coincident screw chord recontact is not isolated");
      }
      continue;
    }
    for (int anIndex = 1; anIndex <= anIntersector.NbPnt(); ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return {};
      }
      const double aW = anIntersector.WParameter(anIndex);
      if (!std::isfinite(aW) || aW < -theTolerance || aW > aLength + theTolerance)
      {
        throw Standard_ConstructionError("Screw chord recontact is outside the finite chord");
      }
      const double   aFraction = std::clamp(aW / aLength, 0.0, 1.0);
      const gp_Pnt   aPoint    = aFirst.Translated(aFraction * aChord);
      const gp_Pnt2d aUV(anIntersector.UParameter(anIndex), anIntersector.VParameter(anIndex));
      gp_Pnt         aSurfacePoint;
      gp_Vec         aDu, aDv;
      aSurface.D1(aUV.X(), aUV.Y(), aSurfacePoint, aDu, aDv);
      const TopAbs_State aState = anIntersector.State(anIndex);
      if (aPoint.Distance(aSurfacePoint) > theTolerance
          || aPoint.Distance(anIntersector.Pnt(anIndex)) > theTolerance
          || (aState != TopAbs_IN && aState != TopAbs_ON))
      {
        throw Standard_ConstructionError("Could not verify screw chord recontact on source face");
      }
      gp_Vec aNormal = aDu.Crossed(aDv);
      if (aNormal.SquareMagnitude() <= gp::Resolution())
      {
        throw Standard_ConstructionError("Singular source normal at screw chord recontact");
      }
      aNormal.Normalize();
      if (aFace.Orientation() == TopAbs_REVERSED)
      {
        aNormal.Reverse();
      }
      const gp_Vec aVelocity =
        anOmega.Crossed(gp_Vec(theAxis.Location(), aPoint)) + theRise * anOmega;
      aRoots.Append(ChordRecontactRoot{aFraction,
                                       aUV,
                                       aFace,
                                       aState,
                                       anIntersector.Transition(anIndex),
                                       aNormal.Dot(aChord),
                                       aNormal.Dot(aVelocity)});
    }
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  return aRoots;
}

//! Spatially bounded temporal-tangency candidate on one stationary face.
struct ChordTemporalTangency
{
  double             Lag;
  ChordRecontactRoot Root;
  OrbitInterval      Bracket;
};

//! Refine an existing bracket of a temporal derivative sign change on one
//! isolated chord-root branch. Do not cross a line tangency, face seam or a
//! missing intersection. The result is an event candidate, not a visibility proof.
inline std::optional<ChordTemporalTangency> RefineChordTemporalTangency(
  const TopoDS_Solid&          theSource,
  const gp_Pnt&                theFirst,
  const gp_Pnt&                theLast,
  const gp_Ax1&                theAxis,
  double                       theRise,
  const ChordRecontactRoot&    theSeed,
  OrbitInterval                theBracket,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  const double aLength              = theFirst.Distance(theLast);
  const double aDerivativeTolerance = std::max(theTolerance, aLength * Precision::Angular());
  if (!(theBracket.First < theBracket.Last) || !(theBracket.First > 0.0 || theBracket.Last < 0.0)
      || !std::isfinite(theBracket.First) || !std::isfinite(theBracket.Last)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || theSeed.Face.IsNull() || theSeed.State != TopAbs_IN
      || std::abs(theSeed.ChordDerivative) <= aDerivativeTolerance)
  {
    throw Standard_ConstructionError("Invalid temporal tangency bracket");
  }
  const bool isPositive = theSeed.ChordDerivative > 0.0;
  const auto aRootAt    = [&](double theLag) -> std::optional<ChordRecontactRoot> {
    const auto aRoots = IntersectChordRecontacts(theSource,
                                                 theFirst,
                                                 theLast,
                                                 theAxis,
                                                 theRise,
                                                 theLag,
                                                 theTolerance,
                                                 theRange);
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    std::optional<ChordRecontactRoot> aResult;
    for (const ChordRecontactRoot& aRoot : aRoots)
    {
      if (!aRoot.Face.IsEqual(theSeed.Face) || aRoot.State != TopAbs_IN
          || std::abs(aRoot.ChordDerivative) <= aDerivativeTolerance
          || (aRoot.ChordDerivative > 0.0) != isPositive)
      {
        continue;
      }
      if (aResult)
      {
        throw Standard_ConstructionError("Ambiguous temporal tangency branch");
      }
      aResult = aRoot;
    }
    if (!aResult)
    {
      throw Standard_ConstructionError("Missing isolated root in temporal tangency bracket");
    }
    return aResult;
  };
  auto aFirstRoot = aRootAt(theBracket.First);
  auto aLastRoot  = aRootAt(theBracket.Last);
  if (!aFirstRoot || !aLastRoot)
  {
    return std::nullopt;
  }
  if (aFirstRoot->TemporalDerivative == 0.0 || aLastRoot->TemporalDerivative == 0.0
      || (aFirstRoot->TemporalDerivative > 0.0) == (aLastRoot->TemporalDerivative > 0.0))
  {
    throw Standard_ConstructionError("Temporal tangency derivative does not change sign");
  }
  const BRepAdaptor_Surface aSurface(theSeed.Face);
  const gp_Vec              anOmega(theAxis.Direction());
  const double aRadius = std::max(anOmega.Crossed(gp_Vec(theAxis.Location(), theFirst)).Magnitude(),
                                  anOmega.Crossed(gp_Vec(theAxis.Location(), theLast)).Magnitude());
  const double aSpeedBound = aRadius + std::abs(theRise);
  for (int anIteration = 0; anIteration < 80; ++anIteration)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    if ((aSurface.IsUPeriodic()
         && std::abs(aFirstRoot->UV.X() - aLastRoot->UV.X()) > 0.5 * aSurface.UPeriod())
        || (aSurface.IsVPeriodic()
            && std::abs(aFirstRoot->UV.Y() - aLastRoot->UV.Y()) > 0.5 * aSurface.VPeriod()))
    {
      throw Standard_ConstructionError("Temporal tangency bracket crosses a surface seam");
    }
    const double aMiddle = theBracket.First + 0.5 * (theBracket.Last - theBracket.First);
    if (!(theBracket.First < aMiddle && aMiddle < theBracket.Last))
    {
      throw Standard_ConstructionError("Temporal tangency exceeds angular precision");
    }
    const auto aMiddleRoot = aRootAt(aMiddle);
    if (!aMiddleRoot)
    {
      return std::nullopt;
    }
    const double aChordExtent  = aLength * std::abs(aFirstRoot->Fraction - aLastRoot->Fraction);
    const double aMotionExtent = aSpeedBound * (theBracket.Last - theBracket.First);
    const gp_Pnt aStartPoint   = aSurface.Value(aFirstRoot->UV.X(), aFirstRoot->UV.Y());
    const gp_Pnt anEndPoint    = aSurface.Value(aLastRoot->UV.X(), aLastRoot->UV.Y());
    const gp_Pnt aMiddlePoint  = aSurface.Value(aMiddleRoot->UV.X(), aMiddleRoot->UV.Y());
    if (aChordExtent + aMotionExtent <= theTolerance
        && aStartPoint.Distance(aMiddlePoint) <= theTolerance
        && anEndPoint.Distance(aMiddlePoint) <= theTolerance)
    {
      return ChordTemporalTangency{aMiddle, *aMiddleRoot, theBracket};
    }
    if (aMiddleRoot->TemporalDerivative == 0.0)
    {
      return ChordTemporalTangency{aMiddle, *aMiddleRoot, {aMiddle, aMiddle}};
    }
    if ((aMiddleRoot->TemporalDerivative > 0.0) == (aFirstRoot->TemporalDerivative > 0.0))
    {
      theBracket.First = aMiddle;
      aFirstRoot       = aMiddleRoot;
    }
    else
    {
      theBracket.Last = aMiddle;
      aLastRoot       = aMiddleRoot;
    }
  }
  throw Standard_ConstructionError("Could not refine temporal tangency bracket");
}

//! Candidate intersection of an analytic revolved contact generator with a
//! stationary plane at fixed signed lag. The two derivatives distinguish a
//! meridian root from a temporal entry or exit.
struct RevolvedPlaneRecontact
{
  gp_Pnt2d GeneratorUV;
  gp_Pnt2d PlaneUV;
  gp_Pnt   SourcePoint;
  gp_Pnt   MovedPoint;
  double   MeridianDerivative;
  double   TemporalDerivative;
};

//! Refine a bracket on one analytic normal-velocity branch of a revolved face.
//! Solve the meridian parameter at fixed lag; never step in time across a
//! temporal tangency. The returned point is a candidate until finite-band
//! visibility and the remaining boundary events are verified.
inline std::optional<RevolvedPlaneRecontact> RefineRevolvedPlaneRecontact(
  const TopoDS_Face&           theGeneratorFace,
  int                          theBranch,
  const TopoDS_Face&           thePlaneFace,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theLag,
  OrbitInterval                theMeridian,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  if (theBranch < 0 || theBranch >= 2 || !(theMeridian.First < theMeridian.Last)
      || !std::isfinite(theLag) || theLag == 0.0 || !std::isfinite(theRise)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion())
  {
    throw Standard_ConstructionError("Invalid revolved plane recontact bracket");
  }
  const BRepAdaptor_Surface aSurface(theGeneratorFace), aPlaneSurface(thePlaneFace);
  if (aPlaneSurface.GetType() != GeomAbs_Plane || theMeridian.First < aSurface.FirstVParameter()
      || theMeridian.Last > aSurface.LastVParameter())
  {
    throw Standard_ConstructionError("Invalid revolved plane recontact supports");
  }
  const gp_Pln aPlane = aPlaneSurface.Plane();
  gp_Vec       aPlaneNormal(aPlane.Position().XDirection().Crossed(aPlane.Position().YDirection()));
  if (thePlaneFace.Orientation() == TopAbs_REVERSED)
  {
    aPlaneNormal.Reverse();
  }
  const gp_Vec anOmega(theAxis.Direction());
  const auto   aVelocity = ContactVelocity::Screw(theAxis, theRise);
  const auto   aEvaluate = [&](double theV) {
    const auto aRoot = RevolvedContactRoots(theGeneratorFace, aVelocity, theV)[theBranch];
    if (!aRoot)
    {
      throw Standard_ConstructionError("Missing analytic revolved recontact branch");
    }
    gp_Pnt aPoint;
    gp_Vec aDu, aDv, aDuu, aDvv, aDuv;
    aSurface.D2(*aRoot, theV, aPoint, aDu, aDv, aDuu, aDvv, aDuv);
    const gp_Vec aNormal = aDu.Crossed(aDv);
    const gp_Vec aV      = aVelocity.At(aPoint);
    const double aFu =
      (aDuu.Crossed(aDv) + aDu.Crossed(aDuv)).Dot(aV) + aNormal.Dot(anOmega.Crossed(aDu));
    const double aFv =
      (aDuv.Crossed(aDv) + aDu.Crossed(aDvv)).Dot(aV) + aNormal.Dot(anOmega.Crossed(aDv));
    if (!std::isfinite(aFu) || std::abs(aFu) <= gp::Resolution())
    {
      throw Standard_ConstructionError("Singular revolved normal-velocity branch");
    }
    const gp_Vec aGeneratorDerivative = aDv - (aFv / aFu) * aDu;
    const gp_Pnt aMoved = aPoint.Rotated(theAxis, theLag).Translated((theRise * theLag) * anOmega);
    double       aU, aVPlane;
    ElSLib::Parameters(aPlane, aMoved, aU, aVPlane);
    return RevolvedPlaneRecontact{gp_Pnt2d(*aRoot, theV),
                                  gp_Pnt2d(aU, aVPlane),
                                  aPoint,
                                  aMoved,
                                  aPlaneNormal.Dot(aGeneratorDerivative.Rotated(theAxis, theLag)),
                                  aPlaneNormal.Dot(aVelocity.At(aMoved))};
  };
  const auto aDistance = [&](const RevolvedPlaneRecontact& thePoint) {
    return aPlaneNormal.Dot(gp_Vec(aPlane.Location(), thePoint.MovedPoint));
  };
  auto aFirst = aEvaluate(theMeridian.First), aLast = aEvaluate(theMeridian.Last);
  if (aDistance(aFirst) == 0.0 || aDistance(aLast) == 0.0)
  {
    throw Standard_ConstructionError("Revolved plane recontact endpoint requires a separate event");
  }
  if ((aDistance(aFirst) > 0.0) == (aDistance(aLast) > 0.0)
      || std::abs(aFirst.MeridianDerivative) <= Precision::Confusion()
      || std::abs(aLast.MeridianDerivative) <= Precision::Confusion()
      || (aFirst.MeridianDerivative > 0.0) != (aLast.MeridianDerivative > 0.0))
  {
    throw Standard_ConstructionError("Revolved plane recontact is not an isolated bracket");
  }
  for (int anIndex = 0; anIndex < 80; ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    const double aV = theMeridian.First + 0.5 * (theMeridian.Last - theMeridian.First);
    if (!(theMeridian.First < aV && aV < theMeridian.Last))
    {
      throw Standard_ConstructionError("Revolved plane recontact exceeds parameter precision");
    }
    const auto aMiddle = aEvaluate(aV);
    if (std::abs(aMiddle.MeridianDerivative) <= Precision::Confusion()
        || (aMiddle.MeridianDerivative > 0.0) != (aFirst.MeridianDerivative > 0.0))
    {
      throw Standard_ConstructionError("Revolved plane recontact crossed a meridian tangency");
    }
    const double aF = aDistance(aMiddle);
    if (std::abs(aF) <= 0.01 * theTolerance
        && aFirst.SourcePoint.Distance(aMiddle.SourcePoint) <= theTolerance
        && aLast.SourcePoint.Distance(aMiddle.SourcePoint) <= theTolerance)
    {
      const TopAbs_State aState =
        BRepClass_FaceClassifier(thePlaneFace, aMiddle.PlaneUV, Precision::PConfusion()).State();
      if (aState != TopAbs_IN && aState != TopAbs_ON)
      {
        throw Standard_ConstructionError("Revolved recontact is outside the planar trim");
      }
      return aMiddle;
    }
    if ((aF > 0.0) == (aDistance(aFirst) > 0.0))
    {
      theMeridian.First = aV;
      aFirst            = aMiddle;
    }
    else
    {
      theMeridian.Last = aV;
      aLast            = aMiddle;
    }
  }
  throw Standard_ConstructionError("Could not refine revolved plane recontact bracket");
}

//! Signed distance and its gradient in a regular neighborhood of a torus.
struct TorusDistanceSample
{
  double Distance;
  gp_Vec Gradient;
  double RadialDistance;
  double RingDistance;
};

inline TorusDistanceSample TorusDistance(const gp_Torus& theTorus, const gp_Pnt& thePoint)
{
  if (!(theTorus.MajorRadius() > theTorus.MinorRadius() && theTorus.MinorRadius() > 0.0))
  {
    throw Standard_ConstructionError("Torus chord certification requires a regular ring torus");
  }
  const gp_Vec anAxis(theTorus.Axis().Direction());
  const gp_Vec anOffset(theTorus.Location(), thePoint);
  const double anAxial       = anOffset.Dot(anAxis);
  const gp_Vec aRadial       = anOffset - anAxial * anAxis;
  const double aRho          = aRadial.Magnitude();
  const double aRingRadial   = aRho - theTorus.MajorRadius();
  const double aRingDistance = std::hypot(aRingRadial, anAxial);
  if (!(aRho > gp::Resolution()) || !(aRingDistance > gp::Resolution()))
  {
    throw Standard_ConstructionError("Singular torus distance neighborhood");
  }
  const gp_Vec aGradient =
    (aRingRadial / (aRingDistance * aRho)) * aRadial + (anAxial / aRingDistance) * anAxis;
  return {aRingDistance - theTorus.MinorRadius(), aGradient, aRho, aRingDistance};
}

//! Polish an already isolated line/chord root on the analytic torus. This
//! removes intersection-rounding error before attempting a span certificate.
inline double PolishTorusChordRoot(const gp_Torus& theTorus,
                                   const gp_Lin&   theChord,
                                   double          theLength,
                                   double          theSeed)
{
  if (!(theLength > 0.0) || !std::isfinite(theLength) || !(theSeed >= 0.0 && theSeed <= theLength))
  {
    throw Standard_ConstructionError("Invalid torus chord root seed");
  }
  const gp_Vec aDirection(theChord.Direction());
  const double aRoundoff =
    64.0 * std::numeric_limits<double>::epsilon()
    * std::max({1.0,
                theTorus.MajorRadius(),
                theLength,
                gp_Vec(theTorus.Location(), theChord.Location()).Magnitude()});
  const double aSeedDerivative =
    TorusDistance(theTorus, theChord.Location().Translated(theSeed * aDirection))
      .Gradient.Dot(aDirection);
  if (std::abs(aSeedDerivative) <= Precision::Angular())
  {
    throw Standard_ConstructionError("Torus chord root is not isolated");
  }
  double aRoot = theSeed;
  for (int anIteration = 0; anIteration < 32; ++anIteration)
  {
    const auto aSample =
      TorusDistance(theTorus, theChord.Location().Translated(aRoot * aDirection));
    const double aDerivative = aSample.Gradient.Dot(aDirection);
    if (std::abs(aDerivative) <= Precision::Angular()
        || (aDerivative > 0.0) != (aSeedDerivative > 0.0))
    {
      throw Standard_ConstructionError("Torus chord root left its isolated branch");
    }
    if (std::abs(aSample.Distance) <= aRoundoff)
    {
      return aRoot;
    }
    const double aNext = aRoot - aSample.Distance / aDerivative;
    if (!(aNext >= 0.0 && aNext <= theLength) || aNext == aRoot)
    {
      throw Standard_ConstructionError("Could not polish finite torus chord root");
    }
    aRoot = aNext;
  }
  throw Standard_ConstructionError("Torus chord root polish did not converge");
}

struct TorusChordSpanCertificate
{
  gp_Pnt Middle;
  double TubeRadius;
  double RadialDistance;
  double RingDistance;
  double SpatialError;
};

//! Certify a unique exact torus root in a tube about a linear interpolation of
//! two isolated chord distances (measured along the unit stationary chord).
//! Return a bound on spatial deviation from the interpolated 3D endpoints.
//! This proves the infinite-torus branch only; face trims and visibility must
//! be certified separately before constructing an endpoint edge.
inline std::optional<TorusChordSpanCertificate> CertifyTorusChordSpan(const gp_Torus&      theTorus,
                                                                      const gp_Pnt&        theFirst,
                                                                      const gp_Pnt&        theLast,
                                                                      const gp_Ax1&        theAxis,
                                                                      double               theRise,
                                                                      const OrbitInterval& theLag,
                                                                      double               theZ0,
                                                                      double               theZ1,
                                                                      double theRootTolerance)
{
  const gp_Vec aChord(theFirst, theLast);
  const double aLength = aChord.Magnitude();
  const double aH      = theLag.Last - theLag.First;
  if (!(aLength > 0.0) || !(aH > 0.0) || !std::isfinite(aH) || !std::isfinite(theRise)
      || !std::isfinite(theRootTolerance) || !(theRootTolerance > 0.0)
      || !(theZ0 >= 0.0 && theZ0 <= aLength && theZ1 >= 0.0 && theZ1 <= aLength))
  {
    throw Standard_ConstructionError("Invalid torus chord span");
  }
  if (std::min(theZ0, theZ1) < theRootTolerance
      || std::max(theZ0, theZ1) + theRootTolerance > aLength)
  {
    return std::nullopt;
  }
  const gp_Vec aDirection = aChord / aLength;
  const gp_Vec anOmega(theAxis.Direction());
  const auto   aStationary = [&](double theZ) { return theFirst.Translated(theZ * aDirection); };
  const auto   aMoved      = [&](double theZ, double theAngle) {
    return aStationary(theZ).Rotated(theAxis, theAngle).Translated((theRise * theAngle) * anOmega);
  };
  const double aRadius =
    std::max(anOmega.Crossed(gp_Vec(theAxis.Location(), aStationary(theZ0))).Magnitude(),
             anOmega.Crossed(gp_Vec(theAxis.Location(), aStationary(theZ1))).Magnitude());
  const double aSlope         = std::abs(theZ1 - theZ0) / aH;
  const double aSpeed         = std::hypot(aRadius, theRise) + aSlope;
  const double anAcceleration = aRadius + 2.0 * aSlope;
  const double aMidLag        = theLag.First + 0.5 * aH;
  const gp_Pnt aMiddle        = aMoved(0.5 * (theZ0 + theZ1), aMidLag);
  const auto   aMid           = TorusDistance(theTorus, aMiddle);
  const double aRoundoff =
    64.0 * std::numeric_limits<double>::epsilon()
    * std::max(
      {1.0, theTorus.MajorRadius(), aLength, gp_Vec(theTorus.Location(), aMiddle).Magnitude()});
  const double aTubeRadius = 0.5 * aSpeed * aH + theRootTolerance + aRoundoff;
  if (aTubeRadius >= std::min(aMid.RadialDistance, aMid.RingDistance))
  {
    return std::nullopt;
  }
  const double aHessian =
    std::max(1.0 / (aMid.RadialDistance - aTubeRadius), 1.0 / (aMid.RingDistance - aTubeRadius));
  const double aDerivative = std::abs(aMid.Gradient.Dot(aDirection.Rotated(theAxis, aMidLag)))
                             - aHessian * aTubeRadius - 0.5 * aH;
  const double aEndpointError =
    std::max(std::abs(TorusDistance(theTorus, aMoved(theZ0, theLag.First)).Distance),
             std::abs(TorusDistance(theTorus, aMoved(theZ1, theLag.Last)).Distance));
  const double aResidual =
    aEndpointError + aRoundoff + aH * aH / 8.0 * (aHessian * aSpeed * aSpeed + anAcceleration);
  if (!(aDerivative > 0.0) || !(aResidual < aDerivative * theRootTolerance))
  {
    return std::nullopt;
  }
  return TorusChordSpanCertificate{aMiddle,
                                   aTubeRadius,
                                   aMid.RadialDistance,
                                   aMid.RingDistance,
                                   theRootTolerance + anAcceleration * aH * aH / 8.0 + aRoundoff};
}

//! Bound the error of a fitted Hermite screw trajectory by its maximum
//! control-net deviation and the analytic motion derivative bound. The exact
//! source point can differ from the fitted generator, and that difference is
//! accounted for by the control net.
inline std::optional<double> ScrewTrajectoryError(const occ::handle<Geom_BSplineCurve>& theCurve,
                                                  const gp_Pnt&                         theSource,
                                                  const gp_Ax1&                         theAxis,
                                                  double                                theRise,
                                                  const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  const int aDegree = theCurve.IsNull() ? 0 : theCurve->Degree();
  if (theCurve.IsNull() || (aDegree != 3 && aDegree != 5) || theCurve->IsPeriodic()
      || theCurve->IsRational() || theCurve->Knot(1) != 0.0
      || theCurve->Multiplicity(1) != aDegree + 1
      || theCurve->Multiplicity(theCurve->NbKnots()) != aDegree + 1
      || theCurve->NbPoles() != aDegree * (theCurve->NbKnots() - 1) + 1 || !std::isfinite(theRise))
  {
    throw Standard_ConstructionError("Expected a clamped Hermite screw trajectory");
  }
  const gp_Vec anOmega(theAxis.Direction());
  const double aRadius = anOmega.Crossed(gp_Vec(theAxis.Location(), theSource)).Magnitude();
  const auto   aPose   = [&](double theAngle) {
    return theSource.Rotated(theAxis, theAngle).Translated((theRise * theAngle) * anOmega);
  };
  double aError = 0.0, aMaxStep = 0.0;
  for (int anIndex = 2; anIndex <= theCurve->NbKnots(); ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return std::nullopt;
    }
    if (anIndex < theCurve->NbKnots() && theCurve->Multiplicity(anIndex) != aDegree)
    {
      throw Standard_ConstructionError("Screw trajectory does not have Hermite spans");
    }
    const double aT0       = theCurve->Knot(anIndex - 1);
    const double aT1       = theCurve->Knot(anIndex);
    const double aH        = aT1 - aT0;
    aMaxStep               = std::max(aMaxStep, aH);
    const gp_Pnt aStart    = aPose(aT0);
    const gp_Pnt anEnd     = aPose(aT1);
    const auto   aExpected = ScrewHermiteControls(aStart, anEnd, theAxis, theRise, aH, aDegree);
    for (int aPole = 0; aPole <= aDegree; ++aPole)
    {
      const double aDeviation =
        aExpected[aPole].Distance(theCurve->Pole(aDegree * (anIndex - 2) + aPole + 1));
      if (!std::isfinite(aDeviation))
      {
        throw Standard_ConstructionError("Invalid screw trajectory control point");
      }
      aError = std::max(aError, aDeviation);
    }
  }
  return aError + ScrewHermiteError(aRadius, aMaxStep, aDegree);
}

//! Share a constant-generator seam over two verified contact time bands.
//! The same signed lag shifts the second generator, its pcurve and its band.
//! Use the first actual ribbon isocurve as the spatial curve and bound both
//! fitted trajectories against the same analytic screw orbit.
inline TopoDS_Edge MakeScrewContactJoinEdge(const TopoDS_Face&           theFirstRibbon,
                                            double                       theFirstU,
                                            const OrbitInterval&         theFirstBand,
                                            const TopoDS_Face&           theSecondRibbon,
                                            double                       theSecondU,
                                            const OrbitInterval&         theSecondBand,
                                            const gp_Pnt&                theSource,
                                            const gp_Ax1&                theAxis,
                                            double                       theRise,
                                            double                       theLag,
                                            double                       theTolerance,
                                            const Message_ProgressRange& theRange = {})
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (theFirstRibbon.IsSame(theSecondRibbon) || !std::isfinite(theRise) || !std::isfinite(theLag)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || !std::isfinite(theFirstU) || !std::isfinite(theSecondU)
      || !(theFirstBand.First < theFirstBand.Last) || !(theSecondBand.First < theSecondBand.Last))
  {
    throw Standard_ConstructionError("Invalid shared screw contact interval");
  }
  TopLoc_Location                  aFirstLocation, aSecondLocation;
  const occ::handle<Geom_Surface>& aFirstSupport =
    BRep_Tool::Surface(theFirstRibbon, aFirstLocation);
  const occ::handle<Geom_Surface>& aSecondSupport =
    BRep_Tool::Surface(theSecondRibbon, aSecondLocation);
  if (aFirstSupport == aSecondSupport && aFirstLocation == aSecondLocation)
  {
    throw Standard_ConstructionError(
      "Shared screw contact requires distinct surface representations");
  }
  const auto aFirstSurface =
    occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theFirstRibbon));
  const auto aSecondSurface =
    occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theSecondRibbon));
  if (aFirstSurface.IsNull() || aSecondSurface.IsNull() || theFirstU < aFirstSurface->UKnot(1)
      || theFirstU > aFirstSurface->UKnot(aFirstSurface->NbUKnots())
      || theSecondU < aSecondSurface->UKnot(1)
      || theSecondU > aSecondSurface->UKnot(aSecondSurface->NbUKnots()))
  {
    throw Standard_ConstructionError("Shared screw contact generator is outside ribbon domain");
  }
  const auto   aFirstCurve  = occ::down_cast<Geom_BSplineCurve>(aFirstSurface->UIso(theFirstU));
  const auto   aSecondCurve = occ::down_cast<Geom_BSplineCurve>(aSecondSurface->UIso(theSecondU));
  const gp_Vec anOmega(theAxis.Direction());
  const gp_Pnt aSecondSource =
    theSource.Rotated(theAxis, theLag).Translated((theRise * theLag) * anOmega);
  const auto aFirstError = ScrewTrajectoryError(aFirstCurve, theSource, theAxis, theRise, theRange);
  const auto aSecondError =
    ScrewTrajectoryError(aSecondCurve, aSecondSource, theAxis, theRise, theRange);
  if (!aFirstError || !aSecondError)
  {
    return {};
  }
  if (*aFirstError + *aSecondError >= theTolerance)
  {
    throw Standard_ConstructionError("Shared screw contact trajectories exceed tolerance budget");
  }
  if (theFirstBand.First < aFirstCurve->FirstParameter()
      || theFirstBand.Last > aFirstCurve->LastParameter()
      || theSecondBand.First < aSecondCurve->FirstParameter()
      || theSecondBand.Last > aSecondCurve->LastParameter())
  {
    throw Standard_ConstructionError("Visible screw contact band is outside ribbon domain");
  }
  const double aFirst  = std::max(theFirstBand.First, theSecondBand.First + theLag);
  const double aLast   = std::min(theFirstBand.Last, theSecondBand.Last + theLag);
  const double aRadius = anOmega.Crossed(gp_Vec(theAxis.Location(), theSource)).Magnitude();
  const double aSpeed  = std::hypot(aRadius, theRise);
  if (!(aFirst < aLast) || (aLast - aFirst) * aSpeed <= theTolerance)
  {
    throw Standard_ConstructionError("No positive-length common screw contact band");
  }
  const occ::handle<Geom2d_Line> aFirstPCurve =
    new Geom2d_Line(gp_Pnt2d(theFirstU, 0.0), gp_Dir2d(0.0, 1.0));
  const occ::handle<Geom2d_Line> aSecondPCurve =
    new Geom2d_Line(gp_Pnt2d(theSecondU, -theLag), gp_Dir2d(0.0, 1.0));
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aFirstCurve, aFirst, aLast);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not build common screw contact edge");
  }
  TopoDS_Edge  anEdge = anEdgeBuilder.Edge();
  BRep_Builder aBuilder;
  aBuilder.UpdateEdge(anEdge, aFirstPCurve, theFirstRibbon, theTolerance);
  aBuilder.UpdateEdge(anEdge, aSecondPCurve, theSecondRibbon, theTolerance);
  aBuilder.Range(anEdge, theFirstRibbon, aFirst, aLast);
  aBuilder.Range(anEdge, theSecondRibbon, aFirst, aLast);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  const double anEdgeTolerance = BRep_Tool::Tolerance(anEdge);
  for (TopExp_Explorer anIt(anEdge, TopAbs_VERTEX); anIt.More(); anIt.Next())
  {
    const TopoDS_Vertex aVertex = TopoDS::Vertex(anIt.Current());
    aBuilder.UpdateVertex(aVertex, anEdgeTolerance);
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  return anEdge;
}

//! A single rectangular revolved face chart without a hole or periodic seam.
struct TorusTrimRectangle
{
  double U0;
  double U1;
  double V0;
  double V1;
  double BoundaryTolerance;
};

inline TorusTrimRectangle RectangularRevolvedTrim(const TopoDS_Face& theFace)
{
  const BRepAdaptor_Surface aSurface(theFace);
  if ((aSurface.GetType() != GeomAbs_Torus && aSurface.GetType() != GeomAbs_Cone
       && aSurface.GetType() != GeomAbs_Cylinder)
      || !BRepCheck_Analyzer(theFace).IsValid())
  {
    throw Standard_ConstructionError("Expected a valid revolved face");
  }
  TorusTrimRectangle aDomain{aSurface.FirstUParameter(),
                             aSurface.LastUParameter(),
                             aSurface.FirstVParameter(),
                             aSurface.LastVParameter(),
                             BRep_Tool::Tolerance(theFace)};
  const double       aTurn = 2.0 * std::acos(-1.0);
  if (!(aDomain.U0 < aDomain.U1 && aDomain.V0 < aDomain.V1) || aDomain.U1 - aDomain.U0 >= aTurn
      || (aSurface.GetType() == GeomAbs_Torus && aDomain.V1 - aDomain.V0 >= aTurn))
  {
    throw Standard_ConstructionError("Revolved trim rectangle spans a periodic seam");
  }
  TopExp_Explorer aWires(theFace, TopAbs_WIRE);
  if (!aWires.More())
  {
    throw Standard_ConstructionError("Revolved trim has no wire");
  }
  const TopoDS_Wire aWire = TopoDS::Wire(aWires.Current());
  aWires.Next();
  if (aWires.More())
  {
    throw Standard_ConstructionError("Revolved trim is not one rectangle");
  }
  std::array<bool, 4> aSides{};
  const auto          aNear = [](double theA, double theB) {
    return std::abs(theA - theB) <= Precision::PConfusion();
  };
  const auto aCovers = [&](double theA, double theB, double theLow, double theHigh) {
    return aNear(std::min(theA, theB), theLow) && aNear(std::max(theA, theB), theHigh);
  };
  for (TopExp_Explorer anIt(aWire, TopAbs_EDGE); anIt.More(); anIt.Next())
  {
    const TopoDS_Edge anEdge = TopoDS::Edge(anIt.Current());
    double            aFirst, aLast;
    const auto        aPCurve = BRep_Tool::CurveOnSurface(anEdge, theFace, aFirst, aLast);
    if (aPCurve.IsNull() || Geom2dAdaptor_Curve(aPCurve, aFirst, aLast).GetType() != GeomAbs_Line)
    {
      throw Standard_ConstructionError("Revolved trim has a nonrectangular boundary");
    }
    const gp_Pnt2d aP0 = aPCurve->Value(aFirst), aP1 = aPCurve->Value(aLast);
    int            aSide = -1;
    if (aCovers(aP0.Y(), aP1.Y(), aDomain.V0, aDomain.V1))
    {
      if (aNear(aP0.X(), aDomain.U0) && aNear(aP1.X(), aDomain.U0))
      {
        aSide = 0;
      }
      else if (aNear(aP0.X(), aDomain.U1) && aNear(aP1.X(), aDomain.U1))
      {
        aSide = 1;
      }
    }
    else if (aCovers(aP0.X(), aP1.X(), aDomain.U0, aDomain.U1))
    {
      if (aNear(aP0.Y(), aDomain.V0) && aNear(aP1.Y(), aDomain.V0))
      {
        aSide = 2;
      }
      else if (aNear(aP0.Y(), aDomain.V1) && aNear(aP1.Y(), aDomain.V1))
      {
        aSide = 3;
      }
    }
    if (aSide < 0 || aSides[aSide])
    {
      throw Standard_ConstructionError("Revolved trim does not have four distinct rectangle sides");
    }
    aSides[aSide]             = true;
    aDomain.BoundaryTolerance = std::max(aDomain.BoundaryTolerance, BRep_Tool::Tolerance(anEdge));
  }
  if (!std::all_of(aSides.begin(), aSides.end(), [](bool thePresent) { return thePresent; })
      || BRepClass_FaceClassifier(
           theFace,
           gp_Pnt2d(0.5 * (aDomain.U0 + aDomain.U1), 0.5 * (aDomain.V0 + aDomain.V1)),
           Precision::PConfusion())
             .State()
           != TopAbs_IN)
  {
    throw Standard_ConstructionError("Revolved trim is not an interior rectangle");
  }
  return aDomain;
}

inline TorusTrimRectangle RectangularTorusTrim(const TopoDS_Face& theFace)
{
  if (BRepAdaptor_Surface(theFace).GetType() != GeomAbs_Torus)
  {
    throw Standard_ConstructionError("Expected a valid torus face");
  }
  return RectangularRevolvedTrim(theFace);
}

inline gp_Pnt2d TorusParametersInRectangle(const gp_Torus&           theTorus,
                                           const TorusTrimRectangle& theDomain,
                                           const gp_Pnt&             thePoint)
{
  double aU, aV;
  ElSLib::Parameters(theTorus, thePoint, aU, aV);
  const double aTurn = 2.0 * std::acos(-1.0);
  aU += aTurn * std::round((0.5 * (theDomain.U0 + theDomain.U1) - aU) / aTurn);
  aV += aTurn * std::round((0.5 * (theDomain.V0 + theDomain.V1) - aV) / aTurn);
  return gp_Pnt2d(aU, aV);
}

//! Bound the signed meridian derivative on a certified recontact tube. At a
//! known rim this proves that the continuous branch moves into its trimmed face.
inline bool TorusRecontactMovesInward(const gp_Torus&                  theTorus,
                                      const TorusChordSpanCertificate& theCertificate,
                                      const gp_Vec&                    theStationaryDirection,
                                      const gp_Ax1&                    theAxis,
                                      double                           theRise,
                                      const OrbitInterval&             theLag,
                                      bool                             theUpperRim)
{
  const double aH       = theLag.Last - theLag.First;
  const double aMid     = theLag.First + 0.5 * aH;
  const double aD       = theCertificate.TubeRadius;
  const double aRhoMin  = theCertificate.RadialDistance - aD;
  const double aRingMin = theCertificate.RingDistance - aD;
  if (!(aRhoMin > 0.0 && aRingMin > 0.0))
  {
    return false;
  }
  const gp_Pnt& aPoint    = theCertificate.Middle;
  const auto    aDistance = TorusDistance(theTorus, aPoint);
  const gp_Vec  anOmega(theAxis.Direction());
  const gp_Vec  aDirection = theStationaryDirection.Rotated(theAxis, aMid);
  const gp_Vec  aVelocity = anOmega.Crossed(gp_Vec(theAxis.Location(), aPoint)) + theRise * anOmega;
  const double  aFz       = aDistance.Gradient.Dot(aDirection);
  const double  aFt       = aDistance.Gradient.Dot(aVelocity);
  const double  aHessian  = std::max(1.0 / aRhoMin, 1.0 / aRingMin);
  const double  aFzVariation = aHessian * aD + 0.5 * aH;
  const double  aFtVariation = aHessian * aD * aVelocity.Magnitude() + aD;
  const double  aFzMin       = std::abs(aFz) - aFzVariation;
  if (!(aFzMin > 0.0))
  {
    return false;
  }
  const double aZPrime     = -aFt / aFz;
  const double aZVariation = aFtVariation / aFzMin + std::abs(aFt / aFz) * aFzVariation / aFzMin;
  const gp_Vec aQPrime     = aVelocity + aZPrime * aDirection;
  const double aQVariation = aD + aZVariation + std::abs(aZPrime) * 0.5 * aH;

  const gp_Vec aTorusAxis(theTorus.Axis().Direction());
  const gp_Vec aOffset(theTorus.Location(), aPoint);
  const double anAxial     = aOffset.Dot(aTorusAxis);
  const gp_Vec aRadial     = aOffset - anAxial * aTorusAxis;
  const double aRho        = aDistance.RadialDistance;
  const double aRing       = aDistance.RingDistance;
  const gp_Vec aGradV      = (-anAxial / (aRho * aRing * aRing)) * aRadial
                             + ((aRho - theTorus.MajorRadius()) / (aRing * aRing)) * aTorusAxis;
  const double aVHessian   = std::max(1.0 / (aRingMin * aRingMin), 1.0 / (aRingMin * aRhoMin));
  const double aVPrime     = aGradV.Dot(aQPrime);
  const double aVVariation = aD * aVHessian * aQPrime.Magnitude() + aQVariation / aRingMin;
  return theUpperRim ? aVPrime + aVVariation < 0.0 : aVPrime - aVVariation > 0.0;
}

//! Construct the endpoint edge for a verified positive-lag torus recontact
//! branch. Certify its root and UV tube within the actual trim rectangle.
//! Supplied shared vertices permit one-sided entry across the verified rim.
inline TopoDS_Edge MakeTorusRecontactEdge(const TopoDS_Solid&       theSource,
                                          const TopoDS_Edge&        theChord,
                                          const TopoDS_Face&        theRibbon,
                                          const ChordRecontactRoot& theSeed,
                                          const gp_Ax1&             theAxis,
                                          double                    theRise,
                                          const OrbitInterval&      theLag,
                                          double                    theTolerance,
                                          const TopoDS_Vertex&      theRimVertex  = TopoDS_Vertex(),
                                          const TopoDS_Vertex&      theJoinVertex = TopoDS_Vertex(),
                                          const Message_ProgressRange& theRange   = {})
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (!(0.0 < theLag.First && theLag.First < theLag.Last) || !std::isfinite(theLag.Last)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || !std::isfinite(theRise) || theSeed.Face.IsNull() || theSeed.State != TopAbs_IN
      || !std::isfinite(theSeed.ChordDerivative) || theSeed.ChordDerivative == 0.0)
  {
    throw Standard_ConstructionError("Invalid interior torus recontact interval");
  }
  const bool hasSharedVertices = !theRimVertex.IsNull();
  if (hasSharedVertices != !theJoinVertex.IsNull())
  {
    throw Standard_ConstructionError("Torus rim recontact requires both shared vertices");
  }
  if (hasSharedVertices
      && (BRep_Tool::Tolerance(theRimVertex) > theTolerance
          || BRep_Tool::Tolerance(theJoinVertex) > theTolerance))
  {
    throw Standard_ConstructionError("Torus recontact vertex exceeds local tolerance budget");
  }
  const BRepAdaptor_Curve   aChord(theChord);
  const BRepAdaptor_Surface anEndpoint(theSeed.Face);
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbon));
  if (aChord.GetType() != GeomAbs_Line || anEndpoint.GetType() != GeomAbs_Torus || aRibbon.IsNull()
      || aRibbon->UDegree() != 1 || aRibbon->NbUPoles() != 2 || aRibbon->NbUKnots() != 2
      || aRibbon->IsURational() || aRibbon->IsUPeriodic()
      || aRibbon->UKnot(1) != aChord.FirstParameter() || aRibbon->UKnot(2) != aChord.LastParameter()
      || theLag.Last > aRibbon->VKnot(aRibbon->NbVKnots()))
  {
    throw Standard_ConstructionError("Interior torus recontact requires an affine screw ribbon");
  }
  const gp_Torus aTorus  = anEndpoint.Torus();
  const auto     aDomain = RectangularTorusTrim(theSeed.Face);
  const double   aFirst = aChord.FirstParameter(), aLast = aChord.LastParameter();
  const gp_Pnt   aP0 = aChord.Value(aFirst), aP1 = aChord.Value(aLast);
  const gp_Vec   aChordVector(aP0, aP1);
  const double   aLength = aChordVector.Magnitude();
  if (!(aLength > theTolerance) || !std::isfinite(aLength))
  {
    throw Standard_ConstructionError("Degenerate torus contact chord");
  }
  const gp_Vec aDirection = aChordVector / aLength;
  const gp_Vec anOmega(theAxis.Direction());
  const auto   aError0 =
    ScrewTrajectoryError(occ::down_cast<Geom_BSplineCurve>(aRibbon->UIso(aFirst)),
                         aP0,
                         theAxis,
                         theRise,
                         theRange);
  const auto aError1 = ScrewTrajectoryError(occ::down_cast<Geom_BSplineCurve>(aRibbon->UIso(aLast)),
                                            aP1,
                                            theAxis,
                                            theRise,
                                            theRange);
  if (!aError0 || !aError1)
  {
    return {};
  }
  const double aRibbonError   = std::max(*aError0, *aError1);
  const double aRootTolerance = 0.1 * theTolerance;
  const bool   isPositive     = theSeed.ChordDerivative > 0.0;
  for (int aCount = 2; aCount <= 4096; aCount *= 2)
  {
    NCollection_Array1<gp_Pnt>   aPoints(1, aCount + 1);
    NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount + 1), anEndpointPoints(1, aCount + 1);
    NCollection_Array1<double>   aKnots(1, aCount + 1);
    NCollection_Array1<int>      aMults(1, aCount + 1);
    double                       aPreviousZ  = 0.0;
    bool                         isCertified = true;
    std::optional<bool>          isUpperRim;
    for (int anIndex = 1; anIndex <= aCount + 1; ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return {};
      }
      const double aLag = anIndex == aCount + 1
                            ? theLag.Last
                            : theLag.First + (theLag.Last - theLag.First) * (anIndex - 1) / aCount;
      const auto   aRoots = IntersectChordRecontacts(theSource,
                                                     aP0,
                                                     aP1,
                                                     theAxis,
                                                     theRise,
                                                     aLag,
                                                     Precision::Confusion(),
                                                     theRange);
      std::optional<double> aRootZ;
      for (const ChordRecontactRoot& aRoot : aRoots)
      {
        if (!aRoot.Face.IsEqual(theSeed.Face)
            || (aRoot.State != TopAbs_IN
                && !(hasSharedVertices && anIndex == 1 && aRoot.State == TopAbs_ON))
            || std::abs(aRoot.ChordDerivative) <= Precision::Confusion()
            || (aRoot.ChordDerivative > 0.0) != isPositive)
        {
          continue;
        }
        if (aRootZ)
        {
          throw Standard_ConstructionError("Ambiguous interior torus recontact");
        }
        const gp_Pnt aMovedFirst =
          aP0.Rotated(theAxis, aLag).Translated((theRise * aLag) * anOmega);
        const gp_Lin aLine(aMovedFirst, gp_Dir(aDirection.Rotated(theAxis, aLag)));
        aRootZ = PolishTorusChordRoot(aTorus, aLine, aLength, aRoot.Fraction * aLength);
      }
      if (!aRootZ)
      {
        if (theRange.UserBreak())
        {
          return {};
        }
        throw Standard_ConstructionError("Missing interior torus recontact root");
      }
      const gp_Pnt       aPoint     = aP0.Translated(*aRootZ * aDirection)
                                        .Rotated(theAxis, aLag)
                                        .Translated((theRise * aLag) * anOmega);
      gp_Pnt2d           aUV        = TorusParametersInRectangle(aTorus, aDomain, aPoint);
      const gp_Pnt       aOnSurface = anEndpoint.Value(aUV.X(), aUV.Y());
      const TopAbs_State aState =
        BRepClass_FaceClassifier(theSeed.Face, aUV, Precision::PConfusion()).State();
      if (aPoint.Distance(aOnSurface) > Precision::Confusion()
          || (aState != TopAbs_IN && !(hasSharedVertices && anIndex == 1 && aState == TopAbs_ON)))
      {
        throw Standard_ConstructionError("Polished torus root is outside the face interior");
      }
      if (hasSharedVertices && anIndex == 1)
      {
        if (aState != TopAbs_ON || aPoint.Distance(BRep_Tool::Pnt(theRimVertex)) > theTolerance)
        {
          throw Standard_ConstructionError("Torus recontact does not start on shared rim");
        }
        const double aRimTolerance = Precision::Confusion() / aTorus.MinorRadius();
        if (std::abs(aUV.Y() - aDomain.V1) <= aRimTolerance)
        {
          isUpperRim = true;
          aUV.SetY(aDomain.V1);
        }
        else if (std::abs(aUV.Y() - aDomain.V0) <= aRimTolerance)
        {
          isUpperRim = false;
          aUV.SetY(aDomain.V0);
        }
        else
        {
          throw Standard_ConstructionError("Torus recontact start is not a meridian rim");
        }
      }
      if (aPoint.Distance(anEndpoint.Value(aUV.X(), aUV.Y())) > Precision::Confusion())
      {
        throw Standard_ConstructionError("Canonical rim UV does not lie on the torus root");
      }
      if (hasSharedVertices && (anIndex == 1 || anIndex == aCount + 1))
      {
        const gp_Pnt   aVertexPoint = BRep_Tool::Pnt(anIndex == 1 ? theRimVertex : theJoinVertex);
        const gp_Pnt2d aRibbonUV(aFirst + (*aRootZ / aLength) * (aLast - aFirst), aLag);
        if (aVertexPoint.Distance(aRibbon->Value(aRibbonUV.X(), aRibbonUV.Y())) > theTolerance
            || aVertexPoint.Distance(anEndpoint.Value(aUV.X(), aUV.Y())) > theTolerance)
        {
          throw Standard_ConstructionError("Shared torus vertex is outside support tolerance");
        }
      }
      if (hasSharedVertices && anIndex == aCount + 1
          && aPoint.Distance(BRep_Tool::Pnt(theJoinVertex)) > theTolerance)
      {
        throw Standard_ConstructionError("Torus recontact does not meet the shared helix");
      }
      if (anIndex > 1)
      {
        const auto aCertificate = CertifyTorusChordSpan(aTorus,
                                                        aP0,
                                                        aP1,
                                                        theAxis,
                                                        theRise,
                                                        {aKnots(anIndex - 1), aLag},
                                                        aPreviousZ,
                                                        *aRootZ,
                                                        aRootTolerance);
        if (!aCertificate || aCertificate->SpatialError + aRibbonError >= theTolerance)
        {
          isCertified = false;
          break;
        }
        const double aTube = aCertificate->TubeRadius + aDomain.BoundaryTolerance + theTolerance;
        if (aTube >= std::min(aCertificate->RadialDistance, aCertificate->RingDistance))
        {
          isCertified = false;
          break;
        }
        const gp_Pnt2d aMidUV = TorusParametersInRectangle(aTorus, aDomain, aCertificate->Middle);
        const double   aUMargin =
          std::asin(aTube / aCertificate->RadialDistance) + Precision::PConfusion();
        const double aVMargin =
          std::asin(aTube / aCertificate->RingDistance) + Precision::PConfusion();
        const gp_Pnt2d aPreviousUV = anEndpointPoints(anIndex - 1);
        const double   aDu         = std::abs(aUV.X() - aPreviousUV.X());
        const double   aDv         = std::abs(aUV.Y() - aPreviousUV.Y());
        const double   aR = aTorus.MajorRadius(), aMinor = aTorus.MinorRadius();
        const double   aUVError =
          ((aR + aMinor) * aDu * aDu + 2.0 * aMinor * aDu * aDv + aMinor * aDv * aDv) / 8.0;
        bool isLowerVInside = aMidUV.Y() - aVMargin > aDomain.V0;
        bool isUpperVInside = aMidUV.Y() + aVMargin < aDomain.V1;
        if (isUpperRim && *isUpperRim && !isUpperVInside)
        {
          isUpperVInside = TorusRecontactMovesInward(aTorus,
                                                     *aCertificate,
                                                     aDirection,
                                                     theAxis,
                                                     theRise,
                                                     {aKnots(anIndex - 1), aLag},
                                                     true);
        }
        if (isUpperRim && !*isUpperRim && !isLowerVInside)
        {
          isLowerVInside = TorusRecontactMovesInward(aTorus,
                                                     *aCertificate,
                                                     aDirection,
                                                     theAxis,
                                                     theRise,
                                                     {aKnots(anIndex - 1), aLag},
                                                     false);
        }
        if (aMidUV.X() - aUMargin <= aDomain.U0 || aMidUV.X() + aUMargin >= aDomain.U1
            || !isLowerVInside || !isUpperVInside
            || aUVError + Precision::Confusion() >= theTolerance)
        {
          isCertified = false;
          break;
        }
      }
      aPoints(anIndex)          = aPoint;
      anEndpointPoints(anIndex) = aUV;
      aRibbonPoints(anIndex)    = gp_Pnt2d(aFirst + (*aRootZ / aLength) * (aLast - aFirst), aLag);
      aKnots(anIndex)           = aLag;
      aMults(anIndex)           = anIndex == 1 || anIndex == aCount + 1 ? 2 : 1;
      aPreviousZ                = *aRootZ;
    }
    if (!isCertified)
    {
      continue;
    }
    const occ::handle<Geom_BSplineCurve> aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
    const occ::handle<Geom2d_BSplineCurve> aRibbonCurve =
      new Geom2d_BSplineCurve(aRibbonPoints, aKnots, aMults, 1);
    const occ::handle<Geom2d_BSplineCurve> anEndpointCurve =
      new Geom2d_BSplineCurve(anEndpointPoints, aKnots, aMults, 1);
    BRepBuilderAPI_MakeEdge anEdgeBuilder;
    if (hasSharedVertices)
    {
      anEdgeBuilder.Init(aCurve, theRimVertex, theJoinVertex, theLag.First, theLag.Last);
    }
    else
    {
      anEdgeBuilder.Init(aCurve);
    }
    if (!anEdgeBuilder.IsDone())
    {
      throw Standard_ConstructionError("Could not build interior torus recontact edge");
    }
    TopoDS_Edge  anEdge = anEdgeBuilder.Edge();
    BRep_Builder aBuilder;
    aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbon, theTolerance);
    aBuilder.UpdateEdge(anEdge, anEndpointCurve, theSeed.Face, theTolerance);
    aBuilder.Range(anEdge, theRibbon, theLag.First, theLag.Last);
    aBuilder.Range(anEdge, theSeed.Face, theLag.First, theLag.Last);
    aBuilder.SameRange(anEdge, true);
    aBuilder.SameParameter(anEdge, true);
    for (TopExp_Explorer anIt(anEdge, TopAbs_VERTEX); anIt.More(); anIt.Next())
    {
      aBuilder.UpdateVertex(TopoDS::Vertex(anIt.Current()), BRep_Tool::Tolerance(anEdge));
    }
    return theRange.UserBreak() ? TopoDS_Edge() : anEdge;
  }
  throw Standard_ConstructionError(
    "Could not certify interior torus recontact within fitting capacity");
}

//! Build a shared edge on a verified short planar recontact branch. The ribbon
//! must be the affine-generator surface from FitScrewContactRibbon; its fitted
//! motion-angle knots supply the existing Hermite error bound. The endpoint is
//! the placed planar face at theFixedAngle. Visibility and support switches
//! belong to the caller; this function constructs only the specified branch.
inline TopoDS_Edge MakePlanarRecontactEdge(const TopoDS_Edge&           theChord,
                                           const TopoDS_Face&           theRibbon,
                                           const TopoDS_Face&           theEndpoint,
                                           const gp_Ax1&                theAxis,
                                           double                       theRise,
                                           double                       theFixedAngle,
                                           const OrbitInterval&         theLag,
                                           double                       theTolerance,
                                           const Message_ProgressRange& theRange       = {},
                                           const TopoDS_Vertex&         theFirstVertex = {},
                                           const TopoDS_Vertex&         theLastVertex  = {})
{
  if (theRange.UserBreak())
  {
    return {};
  }
  const double aMaxLag = std::max(std::abs(theLag.First), std::abs(theLag.Last));
  if (!(theLag.First < theLag.Last) || !std::isfinite(aMaxLag) || aMaxLag >= 0.5 * std::acos(-1.0)
      || !std::isfinite(theTolerance) || theTolerance < Precision::Confusion()
      || !std::isfinite(theFixedAngle) || !std::isfinite(theRise))
  {
    throw Standard_ConstructionError("Invalid short planar recontact branch");
  }
  const BRepAdaptor_Curve   aChord(theChord);
  const BRepAdaptor_Surface anEndpoint(theEndpoint);
  const auto aRibbon = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(theRibbon));
  if (aChord.GetType() != GeomAbs_Line || anEndpoint.GetType() != GeomAbs_Plane || aRibbon.IsNull()
      || aRibbon->UDegree() != 1 || aRibbon->NbUPoles() != 2
      || (aRibbon->VDegree() != 3 && aRibbon->VDegree() != 5) || aRibbon->NbUKnots() != 2
      || aRibbon->IsURational() || aRibbon->IsVRational() || aRibbon->IsUPeriodic()
      || aRibbon->IsVPeriodic()
      || aRibbon->NbVPoles() != aRibbon->VDegree() * (aRibbon->NbVKnots() - 1) + 1)
  {
    throw Standard_ConstructionError("Planar recontact requires an affine contact ribbon");
  }
  const double aFirst = aChord.FirstParameter();
  const double aLast  = aChord.LastParameter();
  const gp_Pnt aP0    = aChord.Value(aFirst);
  const gp_Pnt aP1    = aChord.Value(aLast);
  const double aV0    = aRibbon->VKnot(1);
  const double aV1    = aRibbon->VKnot(aRibbon->NbVKnots());
  if (aRibbon->UKnot(1) != aFirst || aRibbon->UKnot(aRibbon->NbUKnots()) != aLast || aV0 != 0.0
      || (theFixedAngle != aV0 && theFixedAngle != aV1) || aRibbon->UMultiplicity(1) != 2
      || aRibbon->UMultiplicity(2) != 2
      || aRibbon->Value(aFirst, aV0).Distance(aP0) > Precision::Confusion()
      || aRibbon->Value(aLast, aV0).Distance(aP1) > Precision::Confusion()
      || theFixedAngle + theLag.First < aV0 || theFixedAngle + theLag.Last > aV1)
  {
    throw Standard_ConstructionError("Planar recontact parameters do not match the ribbon");
  }
  const gp_Pln aPlane  = anEndpoint.Plane();
  const gp_Dir aNormal = aPlane.Axis().Direction().Rotated(theAxis, -theFixedAngle);
  const gp_Vec anOmega(theAxis.Direction());
  const auto   aRadial = [&](const gp_Pnt& thePoint) {
    const gp_Vec aOffset(theAxis.Location(), thePoint);
    return aOffset - aOffset.Dot(anOmega) * anOmega;
  };
  const double aRadius   = std::max(aRadial(aP0).Magnitude(), aRadial(aP1).Magnitude());
  const double aDelta    = gp_Vec(aNormal).Dot(aRadial(aP1) - aRadial(aP0));
  const double anAdvance = theRise * gp_Vec(aNormal).Dot(anOmega);
  if (aDelta == 0.0 || anAdvance == 0.0)
  {
    throw Standard_ConstructionError("Planar screw recontact is not isolated");
  }
  const auto aFirstError =
    ScrewTrajectoryError(occ::down_cast<Geom_BSplineCurve>(aRibbon->UIso(aFirst)),
                         aP0,
                         theAxis,
                         theRise,
                         theRange);
  const auto aLastError =
    ScrewTrajectoryError(occ::down_cast<Geom_BSplineCurve>(aRibbon->UIso(aLast)),
                         aP1,
                         theAxis,
                         theRise,
                         theRange);
  if (!aFirstError || !aLastError)
  {
    return {};
  }
  const double aRibbonError = std::max(*aFirstError, *aLastError);
  // Reserve the checked projection allowance as well as the ribbon fit error.
  const double aRemainingError = theTolerance - aRibbonError - Precision::Confusion();
  if (!(aRemainingError > 0.0))
  {
    throw Standard_ConstructionError("Screw ribbon exceeds the planar trim tolerance budget");
  }

  // The recontact ratio is N/D, where N and D are integrals of
  // (1-r)*sin(r*lag) and (1-r)*cos(r*lag), respectively, over [0,1].
  // Their derivative bounds through order two are 1/2, 1/6, 1/12.
  // On this short interval D is bounded below by cos(maxLag)/2.
  const double aDMin    = 0.5 * std::cos(aMaxLag);
  const double aF0      = 0.5 / aDMin;
  const double aF1      = (1.0 + aF0) / (6.0 * aDMin);
  const double aF2      = ((1.0 + aF0) / 12.0 + aF1 / 3.0) / aDMin;
  const double aScale   = aP0.Distance(aP1) * std::abs(anAdvance / aDelta);
  const double aP1Bound = aScale * aF1;
  const double aP2Bound = aScale * aF2;
  // Linear interpolation of the exact spatial path and the affine contact
  // parameter contributes h^2/8*(2*|p''|+2*|p'|+radius) to surface mismatch.
  const double aErrorFactor = 2.0 * aP2Bound + 2.0 * aP1Bound + aRadius;
  const double aStep        = std::sqrt(8.0 * aRemainingError / aErrorFactor);
  const double aRequired    = std::ceil((theLag.Last - theLag.First) / aStep);
  if (!std::isfinite(aRequired) || aRequired > 4096.0)
  {
    throw Standard_ConstructionError("Planar recontact exceeded fitting capacity");
  }
  const int                    aCount = std::max(1, int(aRequired)) + 1;
  NCollection_Array1<gp_Pnt>   aPoints(1, aCount);
  NCollection_Array1<gp_Pnt2d> aRibbonPoints(1, aCount), anEndpointPoints(1, aCount);
  NCollection_Array1<double>   aKnots(1, aCount);
  NCollection_Array1<int>      aMults(1, aCount);
  Message_ProgressScope        aProgress(theRange, "Fit planar screw recontact", aCount);
  for (int anIndex = 1; anIndex <= aCount; ++anIndex)
  {
    if (!aProgress.More())
    {
      return {};
    }
    const double aLag =
      anIndex == aCount
        ? theLag.Last
        : theLag.First + (theLag.Last - theLag.First) * (anIndex - 1) / (aCount - 1);
    const auto aFraction = PlanarRecontactFraction(aP0, aP1, aNormal, theAxis, theRise, aLag);
    if (!aFraction)
    {
      throw Standard_ConstructionError("Planar recontact left the contact chord");
    }
    const double aTime  = theFixedAngle + aLag;
    const gp_Pnt aPoint = aP0.Translated(*aFraction * gp_Vec(aP0, aP1))
                            .Rotated(theAxis, aTime)
                            .Translated((theRise * aTime) * anOmega);
    double       aU, aV;
    ElSLib::Parameters(aPlane, aPoint, aU, aV);
    const gp_Pnt2d     anEndpointUV(aU, aV);
    const TopAbs_State aState =
      BRepClass_FaceClassifier(theEndpoint, anEndpointUV, Precision::Confusion()).State();
    if (anEndpoint.Value(aU, aV).Distance(aPoint) > Precision::Confusion()
        || (aState != TopAbs_IN && aState != TopAbs_ON))
    {
      throw Standard_ConstructionError("Planar recontact left the endpoint face");
    }
    aPoints(anIndex)          = anEndpoint.Value(aU, aV);
    anEndpointPoints(anIndex) = anEndpointUV;
    aRibbonPoints(anIndex)    = gp_Pnt2d(aFirst + *aFraction * (aLast - aFirst), aTime);
    aKnots(anIndex)           = aLag;
    aMults(anIndex)           = anIndex == 1 || anIndex == aCount ? 2 : 1;
    aProgress.Next();
  }
  if (!aProgress.More())
  {
    return {};
  }
  const occ::handle<Geom_BSplineCurve>   aCurve = new Geom_BSplineCurve(aPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> aRibbonCurve =
    new Geom2d_BSplineCurve(aRibbonPoints, aKnots, aMults, 1);
  const occ::handle<Geom2d_BSplineCurve> anEndpointCurve =
    new Geom2d_BSplineCurve(anEndpointPoints, aKnots, aMults, 1);
  if (theFirstVertex.IsNull() != theLastVertex.IsNull()
      || (!theFirstVertex.IsNull()
          && (BRep_Tool::Pnt(theFirstVertex).Distance(aPoints(1)) > theTolerance
              || BRep_Tool::Pnt(theLastVertex).Distance(aPoints(aCount)) > theTolerance)))
  {
    throw Standard_ConstructionError("Planar recontact misses shared endpoints");
  }
  BRepBuilderAPI_MakeEdge anEdgeBuilder(aCurve,
                                        theFirstVertex,
                                        theLastVertex,
                                        theLag.First,
                                        theLag.Last);
  if (!anEdgeBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not build planar screw recontact edge");
  }
  TopoDS_Edge  anEdge = anEdgeBuilder.Edge();
  BRep_Builder aBuilder;
  aBuilder.UpdateEdge(anEdge, aRibbonCurve, theRibbon, theTolerance);
  aBuilder.UpdateEdge(anEdge, anEndpointCurve, theEndpoint, theTolerance);
  aBuilder.Range(anEdge, theRibbon, theLag.First, theLag.Last);
  aBuilder.Range(anEdge, theEndpoint, theLag.First, theLag.Last);
  aBuilder.SameRange(anEdge, true);
  aBuilder.SameParameter(anEdge, true);
  const double anEdgeTolerance = BRep_Tool::Tolerance(anEdge);
  for (TopExp_Explorer anIt(anEdge, TopAbs_VERTEX); anIt.More(); anIt.Next())
  {
    const TopoDS_Vertex aVertex = TopoDS::Vertex(anIt.Current());
    aBuilder.UpdateVertex(aVertex, anEdgeTolerance);
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  return anEdge;
}

//! Boundary of the swept occupancy and the stationary interval that supplied it.
struct SweptOrbitInterval
{
  double      First;
  double      Last;
  std::size_t FirstSource;
  std::size_t LastSource;
};

//! Dilate stationary occupancy by [0, theAngle] and unite overlapping intervals.
//! Input intervals are finite and ordered internally (First <= Last).
//! A positive angle advances the upper bound. A negative angle advances the lower bound.
//! Angular coordinates must be unwrapped, including on orbits spanning several turns.
inline std::vector<SweptOrbitInterval> SweepOrbitIntervals(
  const std::vector<OrbitInterval>& theOccupancy,
  double                            theAngle)
{
  const double aFirstShift = std::min(0.0, theAngle);
  const double aLastShift  = std::max(0.0, theAngle);

  std::vector<SweptOrbitInterval> aResult;
  aResult.reserve(theOccupancy.size());
  for (std::size_t anIndex = 0; anIndex < theOccupancy.size(); ++anIndex)
  {
    const OrbitInterval& anInterval = theOccupancy[anIndex];
    aResult.push_back(
      {anInterval.First + aFirstShift, anInterval.Last + aLastShift, anIndex, anIndex});
  }
  std::stable_sort(aResult.begin(),
                   aResult.end(),
                   [](const SweptOrbitInterval& theLeft, const SweptOrbitInterval& theRight) {
                     return theLeft.First < theRight.First;
                   });

  std::size_t aCount = 0;
  for (const SweptOrbitInterval& anInterval : aResult)
  {
    if (aCount == 0 || anInterval.First > aResult[aCount - 1].Last)
    {
      aResult[aCount++] = anInterval;
      continue;
    }

    SweptOrbitInterval& aMerged = aResult[aCount - 1];
    if (anInterval.Last > aMerged.Last)
    {
      aMerged.Last       = anInterval.Last;
      aMerged.LastSource = anInterval.LastSource;
    }
  }
  aResult.resize(aCount);
  return aResult;
}

//! Return the positive-length time band of a contact generator that has no strict
//! interior visit during the finite motion. Lag intervals must contain interior
//! points; isolated boundary contacts do not occlude the ribbon.
inline std::optional<OrbitInterval> FiniteContactBand(const std::vector<OrbitInterval>& theInterior,
                                                      double                            theAngle)
{
  if (!std::isfinite(theAngle) || theAngle == 0.0)
  {
    throw Standard_ConstructionError("Invalid finite screw angle");
  }
  const double  aStart = std::min(0.0, theAngle);
  const double  anEnd  = std::max(0.0, theAngle);
  OrbitInterval aBand{aStart, anEnd};
  for (const OrbitInterval& anInterval : theInterior)
  {
    if (!std::isfinite(anInterval.First) || !std::isfinite(anInterval.Last)
        || anInterval.First > anInterval.Last)
    {
      throw Standard_ConstructionError("Invalid screw orbit interval");
    }
    if (anInterval.First == anInterval.Last)
    {
      continue;
    }
    const double aHiddenStart = anInterval.First + aStart;
    const double aHiddenEnd   = anInterval.Last + anEnd;
    if (aHiddenEnd <= aStart || aHiddenStart >= anEnd)
    {
      continue;
    }
    if (aHiddenStart <= aStart)
    {
      aBand.First = std::max(aBand.First, aHiddenEnd);
    }
    else
    {
      // A dilated open interval is longer than the complete motion interval.
      // If it starts in the motion, it hides the rest of that motion.
      aBand.Last = std::min(aBand.Last, aHiddenStart);
    }
  }
  return aBand.First < aBand.Last ? std::optional<OrbitInterval>(aBand) : std::nullopt;
}

//! Coordinates for nonzero-rise screw motion. The planar key stays constant
//! along each orbit. The axial coordinate lifts a point on that orbit back
//! into three-dimensional space without wrapping turns.
class ScrewOrbitCoordinates
{
public:
  ScrewOrbitCoordinates(const gp_Ax1& theAxis, double theRise)
      : myFrame(theAxis.Location(), theAxis.Direction()),
        myRise(theRise)
  {
    if (!std::isfinite(myRise) || myRise == 0.0)
    {
      throw Standard_ConstructionError("Screw orbit coordinates require nonzero rise");
    }
  }

  double Axial(const gp_Pnt& thePoint) const
  {
    return gp_Vec(myFrame.Location(), thePoint).Dot(gp_Vec(myFrame.Direction()));
  }

  gp_Pnt2d Key(const gp_Pnt& thePoint) const
  {
    const double anAxial = Axial(thePoint);
    const gp_Vec aDisplacement(myFrame.Location(), thePoint);
    const double aPhase = Phase(anAxial);
    const double aCos = std::cos(aPhase), aSin = std::sin(aPhase);
    const double anX = aDisplacement.Dot(gp_Vec(myFrame.XDirection()));
    const double anY = aDisplacement.Dot(gp_Vec(myFrame.YDirection()));
    return gp_Pnt2d(aCos * anX + aSin * anY, -aSin * anX + aCos * anY);
  }

  gp_Pnt Lift(const gp_Pnt2d& theKey, double theAxial) const
  {
    const double aPhase = Phase(theAxial);
    const double aCos = std::cos(aPhase), aSin = std::sin(aPhase);
    return myFrame.Location().Translated(
      (aCos * theKey.X() - aSin * theKey.Y()) * gp_Vec(myFrame.XDirection())
      + (aSin * theKey.X() + aCos * theKey.Y()) * gp_Vec(myFrame.YDirection())
      + theAxial * gp_Vec(myFrame.Direction()));
  }

  //! Angular separation of points known to have the same planar key.
  double Lag(const gp_Pnt& theFrom, const gp_Pnt& theTo) const
  {
    return gp_Vec(theFrom, theTo).Dot(gp_Vec(myFrame.Direction())) / myRise;
  }

private:
  double Phase(double theAxial) const
  {
    return std::remainder(theAxial / myRise, 2.0 * std::acos(-1.0));
  }

  gp_Ax2 myFrame;
  double myRise;
};

//! Unmerged intersection event in the source face parameterization.
struct OrbitHit
{
  double                            Lag;
  gp_Pnt2d                          UV;
  TopoDS_Face                       Face;
  TopAbs_State                      State;
  IntCurveSurface_TransitionOnCurve Transition;
  std::optional<OrbitInterval>      IsolationBounds;
};

//! Open interval between consecutive intersection events and its solid classification.
struct OrbitSpan
{
  OrbitInterval         Limits;
  TopAbs_State          State;
  std::optional<double> WitnessLag;
};

//! A transverse surface intersection isolated on a monotone angular interval.
struct OrbitSupportCrossing
{
  double        Lag;
  OrbitInterval MonotoneSpan;
  OrbitInterval RootBounds;
  bool          Increasing;
};

struct OrbitSupportEvents
{
  std::vector<OrbitSupportCrossing> Crossings;
  std::vector<OrbitInterval>        Unresolved;
};

//! Isolate the crossings of a screw trajectory with an infinite plane. The
//! derivative of the signed plane distance is a constant plus one harmonic,
//! so all monotonic intervals can be enumerated without sampling the orbit.
//! Tangencies and signs within the arithmetic uncertainty remain unresolved;
//! they must not be interpreted as proof of exterior occupancy.
inline OrbitSupportEvents IntersectPlanarScrewOrbit(const gp_Pnt& thePoint,
                                                    const gp_Ax1& theAxis,
                                                    double        theRise,
                                                    const gp_Pln& thePlane,
                                                    double        theFirst,
                                                    double        theLast)
{
  if (!(theFirst < theLast) || !std::isfinite(theFirst) || !std::isfinite(theLast)
      || !std::isfinite(theRise))
  {
    throw Standard_ConstructionError("Invalid planar screw orbit range");
  }

  const gp_Vec anAxis(theAxis.Direction());
  const gp_Vec aNormal(thePlane.Axis().Direction());
  const gp_Vec anOffset(theAxis.Location(), thePoint);
  const gp_Vec aRadial     = anOffset - anOffset.Dot(anAxis) * anAxis;
  const gp_Vec aTangent    = anAxis.Crossed(aRadial);
  const double aConstant   = gp_Vec(thePlane.Location(), thePoint).Dot(aNormal);
  const double aCos        = aRadial.Dot(aNormal);
  const double aSin        = aTangent.Dot(aNormal);
  const double aLinear     = theRise * anAxis.Dot(aNormal);
  const double anAmplitude = std::hypot(aCos, aSin);
  const double aPeriod     = 2.0 * std::acos(-1.0);
  // Expanded arithmetic estimate for cancellation and argument evaluation;
  // this is not the spatial modeling tolerance.
  const double anError =
    64.0 * std::numeric_limits<double>::epsilon()
    * (1.0 + thePoint.XYZ().Modulus() + theAxis.Location().XYZ().Modulus()
       + thePlane.Location().XYZ().Modulus() + 2.0 * aRadial.Magnitude() + aTangent.Magnitude()
       + std::abs(theRise) * std::max(std::abs(theFirst), std::abs(theLast)));
  if (!std::isfinite(anError))
  {
    throw Standard_ConstructionError("Planar screw orbit exceeds arithmetic range");
  }
  const auto aValue = [&](double theLag) {
    const double aHalfSin = std::sin(0.5 * theLag);
    return std::fma(aCos,
                    -2.0 * aHalfSin * aHalfSin,
                    std::fma(aSin, std::sin(theLag), std::fma(aLinear, theLag, aConstant)));
  };
  const auto aSign = [&](double theValue) {
    return theValue > anError ? 1 : theValue < -anError ? -1 : 0;
  };

  OrbitSupportEvents  aResult;
  std::vector<double> aCuts{theFirst, theLast};
  if (anAmplitude == 0.0 && aLinear == 0.0)
  {
    if (aSign(aConstant) == 0)
    {
      aResult.Unresolved.push_back({theFirst, theLast});
    }
    return aResult;
  }
  if (anAmplitude > 0.0 && std::abs(std::abs(aLinear) - anAmplitude) <= anError)
  {
    // The number of derivative zeros is not resolved at this precision.
    aResult.Unresolved.push_back({theFirst, theLast});
    return aResult;
  }
  if (anAmplitude > 0.0 && std::abs(aLinear) <= anAmplitude)
  {
    const double aPhase = std::atan2(-aCos, aSin);
    const double aHalf  = std::acos(std::clamp(-aLinear / anAmplitude, -1.0, 1.0));
    for (const double aCritical : {aPhase - aHalf, aPhase + aHalf})
    {
      double aTurn = std::ceil((theFirst - aCritical) / aPeriod) - 1.0;
      double aLag  = std::fma(aPeriod, aTurn, aCritical);
      while (aLag <= theLast)
      {
        if (aLag > theFirst && aLag < theLast)
        {
          aCuts.push_back(aLag);
        }
        const double aNextTurn = aTurn + 1.0;
        const double aNext     = std::fma(aPeriod, aNextTurn, aCritical);
        if (!(aNextTurn > aTurn && aNext > aLag))
        {
          throw Standard_ConstructionError("Planar screw orbit exceeds angular precision");
        }
        aTurn = aNextTurn;
        aLag  = aNext;
      }
    }
  }
  std::sort(aCuts.begin(), aCuts.end());
  aCuts.erase(std::unique(aCuts.begin(), aCuts.end()), aCuts.end());

  for (std::size_t anIndex = 1; anIndex < aCuts.size(); ++anIndex)
  {
    const double aFirst = aCuts[anIndex - 1], aLast = aCuts[anIndex];
    const int    aFirstSign = aSign(aValue(aFirst)), aLastSign = aSign(aValue(aLast));
    if (aFirstSign == 0 || aLastSign == 0)
    {
      // On a monotone interval an uncertain endpoint can hide a root close
      // to that endpoint. Retain the unresolved interval, not a guessed hit.
      double aLow = aFirst, aHigh = aLast;
      if (aFirstSign != aLastSign)
      {
        while (true)
        {
          const double aMiddle = aLow + (aHigh - aLow) / 2.0;
          if (!(aLow < aMiddle && aMiddle < aHigh))
          {
            break;
          }
          if (aSign(aValue(aMiddle)) == aFirstSign)
          {
            aLow = aMiddle;
          }
          else
          {
            aHigh = aMiddle;
          }
        }
      }
      aResult.Unresolved.push_back(
        {aFirstSign == 0 ? aFirst : aLow, aLastSign == 0 ? aLast : aHigh});
      continue;
    }
    if (aFirstSign == aLastSign)
    {
      continue;
    }

    double     aLow = aFirst, aHigh = aLast;
    const auto narrow = [&](double theLow, double theHigh, int theSign, bool theFromLow) {
      while (true)
      {
        const double aMiddle = theLow + (theHigh - theLow) / 2.0;
        if (!(theLow < aMiddle && aMiddle < theHigh))
        {
          break;
        }
        if ((aSign(aValue(aMiddle)) == theSign) == theFromLow)
        {
          theLow = aMiddle;
        }
        else
        {
          theHigh = aMiddle;
        }
      }
      return theFromLow ? theLow : theHigh;
    };
    aLow  = narrow(aFirst, aLast, aFirstSign, true);
    aHigh = narrow(aLow, aLast, aLastSign, false);
    const OrbitInterval aRootBounds{aLow, aHigh};
    while (true)
    {
      const double aMiddle = aLow + (aHigh - aLow) / 2.0;
      if (!(aLow < aMiddle && aMiddle < aHigh))
      {
        break;
      }
      const double aDistance = aValue(aMiddle);
      if (aDistance == 0.0)
      {
        aLow = aHigh = aMiddle;
        break;
      }
      if ((aDistance > 0.0) == (aFirstSign > 0))
      {
        aLow = aMiddle;
      }
      else
      {
        aHigh = aMiddle;
      }
    }
    aResult.Crossings.push_back(
      {aLow + (aHigh - aLow) / 2.0, {aFirst, aLast}, aRootBounds, aFirstSign < aLastSign});
  }
  return aResult;
}

namespace OrbitSupportIsolation
{
using namespace TorusContactFit;
using Vector = std::array<Interval, 3>;

template <std::size_t N>
using SeriesVector = std::array<Series<N>, 3>;

inline Vector Coordinates(const gp_XYZ& theXYZ)
{
  return {Interval(theXYZ.X()), Interval(theXYZ.Y()), Interval(theXYZ.Z())};
}

inline Vector Subtract(const Vector& theA, const Vector& theB)
{
  return {theA[0] - theB[0], theA[1] - theB[1], theA[2] - theB[2]};
}

inline Vector Scale(const Vector& theA, Interval theScale)
{
  return {theA[0] * theScale, theA[1] * theScale, theA[2] * theScale};
}

inline Interval Dot(const Vector& theA, const Vector& theB)
{
  return theA[0] * theB[0] + theA[1] * theB[1] + theA[2] * theB[2];
}

template <std::size_t N>
inline Series<N> Dot(const SeriesVector<N>& theA, const Vector& theB)
{
  return theB[0] * theA[0] + theB[1] * theA[1] + theB[2] * theA[2];
}

template <std::size_t N>
inline Series<N> Dot(const SeriesVector<N>& theA, const SeriesVector<N>& theB)
{
  return theA[0] * theB[0] + theA[1] * theB[1] + theA[2] * theB[2];
}

inline Vector Cross(const Vector& theA, const Vector& theB)
{
  return {theA[1] * theB[2] - theA[2] * theB[1],
          theA[2] * theB[0] - theA[0] * theB[2],
          theA[0] * theB[1] - theA[1] * theB[0]};
}

inline int Sign(const Interval& theValue)
{
  if (!std::isfinite(theValue.Low) || !std::isfinite(theValue.High))
  {
    return 0;
  }
  return theValue.Low > 0.0 ? 1 : theValue.High < 0.0 ? -1 : 0;
}

//! Prove a unique zero by a strict interval contraction on the parameter box.
inline bool CertifyRootContraction(Interval                                      theU,
                                   Interval                                      theV,
                                   double                                        theMidU,
                                   double                                        theMidV,
                                   const std::array<Interval, 2>&                theError,
                                   const std::array<std::array<Interval, 2>, 2>& theJacobian)
{
  const auto aMid = [](Interval theValue) {
    return theValue.Low + (theValue.High - theValue.Low) / 2.0;
  };
  const double aA = aMid(theJacobian[0][0]), aB = aMid(theJacobian[0][1]);
  const double aC = aMid(theJacobian[1][0]), aD = aMid(theJacobian[1][1]);
  const double aDet = aA * aD - aB * aC;
  if (!std::isfinite(aDet) || aDet == 0.0)
  {
    return false;
  }
  const std::array<std::array<Interval, 2>, 2> anInverse{
    {{Interval(aD / aDet), Interval(-aB / aDet)}, {Interval(-aC / aDet), Interval(aA / aDet)}}};
  const std::array<Interval, 2> aBox{theU, theV};
  const std::array<Interval, 2> aCenter{Interval(theMidU), Interval(theMidV)};
  const std::array<Interval, 2> aDisplacement{theU - aCenter[0], theV - aCenter[1]};
  for (std::size_t anIndex = 0; anIndex < 2; ++anIndex)
  {
    Interval anImage =
      aCenter[anIndex] - anInverse[anIndex][0] * theError[0] - anInverse[anIndex][1] * theError[1];
    Interval aNorm;
    for (std::size_t aColumn = 0; aColumn < 2; ++aColumn)
    {
      const Interval aResidual = Interval(anIndex == aColumn ? 1.0 : 0.0)
                                 - anInverse[anIndex][0] * theJacobian[0][aColumn]
                                 - anInverse[anIndex][1] * theJacobian[1][aColumn];
      aNorm                    = aNorm + Interval(aResidual.AbsMax());
      anImage                  = anImage + aResidual * aDisplacement[aColumn];
    }
    if (!(aNorm.High < 1.0 && anImage.Low > aBox[anIndex].Low && anImage.High < aBox[anIndex].High))
    {
      return false;
    }
  }
  return true;
}

//! Implicit support equation and its derivative over a screw-angle interval.
//! All projections are enclosed before evaluating the support polynomial.
class Equation
{
public:
  Equation(const gp_Pnt&       thePoint,
           const gp_Ax1&       theAxis,
           double              theRise,
           const gp_Ax3&       theFrame,
           GeomAbs_SurfaceType theType,
           double              theRadius,
           double              theMinorRadius,
           Interval            theSlope)
      : myType(theType),
        myRadius(theRadius),
        myMinorRadius(theMinorRadius),
        mySlope(theSlope)
  {
    const Vector                anAxis   = Coordinates(theAxis.Direction().XYZ());
    const Vector                aPoint   = Coordinates(thePoint.XYZ());
    const Vector                anOffset = Subtract(aPoint, Coordinates(theAxis.Location().XYZ()));
    const Vector                aRadial  = Subtract(anOffset, Scale(anAxis, Dot(anAxis, anOffset)));
    const Vector                aTangent = Cross(anAxis, aRadial);
    const Vector                aBase    = Subtract(aPoint, Coordinates(theFrame.Location().XYZ()));
    const std::array<Vector, 3> aDirections{Coordinates(theFrame.XDirection().XYZ()),
                                            Coordinates(theFrame.YDirection().XYZ()),
                                            Coordinates(theFrame.Direction().XYZ())};
    for (std::size_t anIndex = 0; anIndex < aDirections.size(); ++anIndex)
    {
      myBase[anIndex]   = Dot(aBase, aDirections[anIndex]);
      myCos[anIndex]    = Dot(aRadial, aDirections[anIndex]);
      mySin[anIndex]    = Dot(aTangent, aDirections[anIndex]);
      myLinear[anIndex] = Interval(theRise) * Dot(anAxis, aDirections[anIndex]);
    }
  }

  Series<2> Evaluate(Interval theLag) const
  {
    const Series<2> aLag{theLag, Interval(1.0)};
    const auto [aSin, aCos] = SinCos(aLag);
    const Series<2>          aOne{Interval(1.0), Interval()};
    std::array<Series<2>, 3> aQ;
    for (std::size_t anIndex = 0; anIndex < aQ.size(); ++anIndex)
    {
      aQ[anIndex] = myBase[anIndex] * aOne + myCos[anIndex] * (aCos - aOne) + mySin[anIndex] * aSin
                    + myLinear[anIndex] * aLag;
    }
    const Series<2> aRadialSquare = aQ[0] * aQ[0] + aQ[1] * aQ[1];
    const Series<2> aRadius       = myRadius * aOne;
    if (myType == GeomAbs_Cylinder)
    {
      return aRadialSquare - aRadius * aRadius;
    }
    if (myType == GeomAbs_Cone)
    {
      const Series<2> aConeRadius = aRadius + mySlope * aQ[2];
      return aRadialSquare - aConeRadius * aConeRadius;
    }
    const Series<2> aSum =
      aRadialSquare + aQ[2] * aQ[2] + (myRadius * myRadius - myMinorRadius * myMinorRadius) * aOne;
    return aSum * aSum - (Interval(4.0) * myRadius * myRadius) * aRadialSquare;
  }

private:
  GeomAbs_SurfaceType myType;
  Interval            myRadius, myMinorRadius, mySlope;
  Vector              myBase, myCos, mySin, myLinear;
};

//! Subdivide only where exclusion or monotonicity cannot be established.
//! Uncertain tangencies, endpoint roots and coincident spans remain explicit.
inline OrbitSupportEvents Isolate(const Equation& theEquation, double theFirst, double theLast)
{
  OrbitSupportEvents         aResult;
  std::vector<OrbitInterval> aPending{{theFirst, theLast}};
  constexpr std::size_t      aNodeLimit = 8192;
  std::size_t                aNode      = 0;
  while (aNode < aPending.size())
  {
    if (aNode == aNodeLimit)
    {
      aResult.Unresolved.insert(aResult.Unresolved.end(), aPending.begin() + aNode, aPending.end());
      break;
    }
    const OrbitInterval aSpan   = aPending[aNode++];
    const double        aMiddle = aSpan.First + (aSpan.Last - aSpan.First) / 2.0;
    const auto          aRange  = theEquation.Evaluate({aSpan.First, aSpan.Last});
    if (Sign(aRange[0]) != 0)
    {
      continue;
    }
    const auto     aMidValue = theEquation.Evaluate(Interval(aMiddle))[0];
    const Interval aDistance = Interval(aSpan.First, aSpan.Last) - Interval(aMiddle);
    if (Sign(aMidValue + aRange[1] * aDistance) != 0)
    {
      continue;
    }
    const int aDerivativeSign = Sign(aRange[1]);
    if (aDerivativeSign != 0)
    {
      const int aFirstSign = Sign(theEquation.Evaluate(Interval(aSpan.First))[0]);
      const int aLastSign  = Sign(theEquation.Evaluate(Interval(aSpan.Last))[0]);
      if (aFirstSign != 0 && aLastSign != 0)
      {
        if (aFirstSign != aLastSign)
        {
          double aLow = aSpan.First, aHigh = aSpan.Last;
          // Independently narrow from each certified sign. An ambiguous
          // evaluation can never replace a certified bracket endpoint.
          for (int aSide = 0; aSide < 2; ++aSide)
          {
            double aLeft = aLow, aRight = aHigh;
            while (true)
            {
              const double aProbe = aLeft + (aRight - aLeft) / 2.0;
              if (!(aLeft < aProbe && aProbe < aRight))
              {
                break;
              }
              const int aSign = Sign(theEquation.Evaluate(Interval(aProbe))[0]);
              if (aSide == 0 ? aSign == aFirstSign : aSign != aLastSign)
              {
                aLeft = aProbe;
              }
              else
              {
                aRight = aProbe;
              }
            }
            if (aSide == 0)
            {
              aLow = aLeft;
            }
            else
            {
              aHigh = aRight;
            }
          }
          aResult.Crossings.push_back(
            {aLow + (aHigh - aLow) / 2.0, aSpan, {aLow, aHigh}, aDerivativeSign > 0});
        }
        continue;
      }
      double aLow = aSpan.First, aHigh = aSpan.Last;
      if (aFirstSign != aLastSign)
      {
        // Monotonicity and a certified sign can exclude one end of
        // the span even though the other sign is indeterminate.
        while (true)
        {
          const double aProbe = aLow + (aHigh - aLow) / 2.0;
          if (!(aLow < aProbe && aProbe < aHigh))
          {
            break;
          }
          const int aProbeSign = Sign(theEquation.Evaluate(Interval(aProbe))[0]);
          if (aFirstSign != 0 ? aProbeSign == aFirstSign : aProbeSign != aLastSign)
          {
            aLow = aProbe;
          }
          else
          {
            aHigh = aProbe;
          }
        }
      }
      aResult.Unresolved.push_back(
        {aFirstSign == 0 ? aSpan.First : aLow, aLastSign == 0 ? aSpan.Last : aHigh});
      continue;
    }
    // This floor limits purely numerical subdivision, not geometric
    // acceptance. Every remaining interval is reported as unresolved.
    const double aFloor =
      256.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(aMiddle));
    if (!(aSpan.First < aMiddle && aMiddle < aSpan.Last) || aSpan.Last - aSpan.First <= aFloor)
    {
      aResult.Unresolved.push_back(aSpan);
      continue;
    }
    aPending.push_back({aSpan.First, aMiddle});
    aPending.push_back({aMiddle, aSpan.Last});
  }
  std::sort(aResult.Crossings.begin(),
            aResult.Crossings.end(),
            [](const OrbitSupportCrossing& theA, const OrbitSupportCrossing& theB) {
              return theA.Lag < theB.Lag;
            });
  std::sort(
    aResult.Unresolved.begin(),
    aResult.Unresolved.end(),
    [](const OrbitInterval& theA, const OrbitInterval& theB) { return theA.First < theB.First; });
  std::vector<OrbitInterval> aMerged;
  for (const auto& aSpan : aResult.Unresolved)
  {
    if (!aMerged.empty() && aSpan.First <= aMerged.back().Last)
    {
      aMerged.back().Last = std::max(aMerged.back().Last, aSpan.Last);
    }
    else
    {
      aMerged.push_back(aSpan);
    }
  }
  aResult.Unresolved = std::move(aMerged);
  return aResult;
}
} // namespace OrbitSupportIsolation

inline OrbitSupportEvents IntersectCurvedScrewOrbit(const gp_Pnt&              thePoint,
                                                    const gp_Ax1&              theAxis,
                                                    double                     theRise,
                                                    const BRepAdaptor_Surface& theSurface,
                                                    double                     theFirst,
                                                    double                     theLast)
{
  using namespace OrbitSupportIsolation;
  if (!(theFirst < theLast) || !std::isfinite(theFirst) || !std::isfinite(theLast)
      || !std::isfinite(theRise))
  {
    throw Standard_ConstructionError("Invalid curved screw orbit range");
  }
  gp_Ax3     aFrame;
  double     aRadius = 0.0, aMinorRadius = 0.0;
  Interval   aSlope;
  const auto aType = theSurface.GetType();
  if (aType == GeomAbs_Cylinder)
  {
    const gp_Cylinder aCylinder = theSurface.Cylinder();
    aFrame                      = aCylinder.Position();
    aRadius                     = aCylinder.Radius();
  }
  else if (aType == GeomAbs_Cone)
  {
    const gp_Cone aCone     = theSurface.Cone();
    aFrame                  = aCone.Position();
    aRadius                 = aCone.RefRadius();
    const auto [aSin, aCos] = SinCos(Series<1>{Interval(aCone.SemiAngle())});
    if (!(aCos[0].Low > 0.0))
    {
      return {{}, {{theFirst, theLast}}};
    }
    aSlope = aSin[0] / aCos[0];
  }
  else if (aType == GeomAbs_Torus)
  {
    const gp_Torus aTorus = theSurface.Torus();
    aFrame                = aTorus.Position();
    aRadius               = aTorus.MajorRadius();
    aMinorRadius          = aTorus.MinorRadius();
    if (!(aRadius > aMinorRadius && aMinorRadius > 0.0))
    {
      return {{}, {{theFirst, theLast}}};
    }
  }
  else
  {
    return {{}, {{theFirst, theLast}}};
  }
  // Bound magnitudes before the degree-four interval evaluation. The
  // generous arithmetic headroom includes projected coordinates and
  // interval products. Unrepresentable input remains unresolved.
  const double aLimit         = std::sqrt(std::sqrt(std::numeric_limits<double>::max())) / 1024.0;
  const double anAngularLimit = 1.0 / (64.0 * std::numeric_limits<double>::epsilon());
  const auto   isBounded      = [&](const gp_XYZ& theXYZ) {
    return std::abs(theXYZ.X()) < aLimit && std::abs(theXYZ.Y()) < aLimit
           && std::abs(theXYZ.Z()) < aLimit;
  };
  if (!isBounded(thePoint.XYZ()) || !isBounded(theAxis.Location().XYZ())
      || !isBounded(aFrame.Location().XYZ()) || !(aRadius < aLimit) || !(aMinorRadius < aLimit)
      || !(aSlope.AbsMax() < 1.0 / Precision::Angular()) || !(std::abs(theRise) < aLimit)
      || !(std::max(std::abs(theFirst), std::abs(theLast)) < anAngularLimit)
      || !(std::abs(theRise) * std::max(std::abs(theFirst), std::abs(theLast)) < aLimit))
  {
    return {{}, {{theFirst, theLast}}};
  }
  const Equation
    anEquation(thePoint, theAxis, theRise, aFrame, aType, aRadius, aMinorRadius, aSlope);
  return Isolate(anEquation, theFirst, theLast);
}

//! Enumerate equivalent parameters in the finite face chart, including seams.
inline std::vector<double> OrbitFaceParameters(double theValue,
                                               double theFirst,
                                               double theLast,
                                               double theMargin,
                                               double thePeriod)
{
  std::vector<double> aValues;
  if (thePeriod == 0.0)
  {
    if (theValue >= theFirst - theMargin && theValue <= theLast + theMargin)
    {
      aValues.push_back(theValue);
    }
    return aValues;
  }
  const double aFirst = std::ceil((theFirst - theMargin - theValue) / thePeriod);
  const double aLast  = std::floor((theLast + theMargin - theValue) / thePeriod);
  if (!std::isfinite(aFirst) || !std::isfinite(aLast) || aLast - aFirst > 32.0
      || std::abs(aFirst) > 1.e12 || std::abs(aLast) > 1.e12)
  {
    throw Standard_ConstructionError("Could not resolve periodic screw orbit face charts");
  }
  for (double aTurn = aFirst; aTurn <= aLast; ++aTurn)
  {
    aValues.push_back(std::fma(aTurn, thePeriod, theValue));
  }
  return aValues;
}

//! Classify the resolved support point without projecting onto another
//! portion of the same surface (for example, the opposite torus meridian).
inline TopAbs_State ClassifyOrbitFace(const TopoDS_Face&         theFace,
                                      const BRepAdaptor_Surface& theSurface,
                                      double                     theTolerance,
                                      gp_Pnt2d&                  theUV)
{
  double aU0, aU1, aV0, aV1;
  BRepTools::UVBounds(theFace, aU0, aU1, aV0, aV1);
  const double aUTol = theSurface.UResolution(theTolerance);
  const double aVTol = theSurface.VResolution(theTolerance);
  if (!(aUTol >= 0.0) || !(aVTol >= 0.0) || !std::isfinite(aUTol) || !std::isfinite(aVTol)
      || !std::isfinite(theUV.X()) || !std::isfinite(theUV.Y()))
  {
    return TopAbs_UNKNOWN;
  }
  const auto aRoundoff = [](double theFirst, double theLast, double theValue) {
    return 64.0 * std::numeric_limits<double>::epsilon()
           * (1.0 + std::max({std::abs(theFirst), std::abs(theLast), std::abs(theValue)}));
  };
  const double aUError = aRoundoff(aU0, aU1, theUV.X());
  const double aVError = aRoundoff(aV0, aV1, theUV.Y());
  if (!(aUError <= aUTol) || !(aVError <= aVTol))
  {
    return TopAbs_UNKNOWN;
  }
  const auto aUValues  = OrbitFaceParameters(theUV.X(),
                                             aU0,
                                             aU1,
                                             aUTol + aUError,
                                             theSurface.IsUPeriodic() ? theSurface.UPeriod() : 0.0);
  const auto aVValues  = OrbitFaceParameters(theUV.Y(),
                                             aV0,
                                             aV1,
                                             aVTol + aVError,
                                             theSurface.IsVPeriodic() ? theSurface.VPeriod() : 0.0);
  TopAbs_State aResult = TopAbs_OUT;
  for (double aU : aUValues)
  {
    for (double aV : aVValues)
    {
      const gp_Pnt2d aUV(aU, aV);
      const auto aState = BRepClass_FaceClassifier(theFace, aUV, std::max(aUTol, aVTol)).State();
      if (aState == TopAbs_IN)
      {
        theUV = aUV;
        return TopAbs_IN;
      }
      if (aState != TopAbs_OUT)
      {
        theUV   = aUV;
        aResult = aState;
      }
    }
  }
  return aResult;
}

//! Retain face provenance, singleton contacts and tied events before interval merging.
struct OrbitTrace
{
  NCollection_LinearVector<OrbitHit>  Hits;
  NCollection_LinearVector<OrbitSpan> Spans;
  //! Planar intervals where complete root isolation was not established.
  NCollection_LinearVector<std::pair<TopoDS_Face, OrbitInterval>> UnresolvedPlanarEvents;
  //! Curved or unsupported support intervals where isolation is incomplete.
  NCollection_LinearVector<std::pair<TopoDS_Face, OrbitInterval>> UnresolvedNonplanarEvents;
  //! Strict classifications that cannot use a witness between disjoint root bounds,
  //! or whose witness lies within the source boundary tolerance.
  NCollection_LinearVector<OrbitInterval> UnresolvedClassification;
  bool                                    UsedNearAxisApproximation = false;
};

//! A strict source-interior witness establishes swept interior. Exterior
//! requires complete support discovery and a resolved classification of
//! every interval. A finite boundary witness alone does not prove exterior.
enum class OrbitOccupancyState
{
  Interior,
  Exterior,
  SourceBoundaryContact,
  Indeterminate
};

//! Intersect the stationary solid with an exact screw orbit in an angular window.
class OrbitIntersector
{
public:
  OrbitIntersector(const TopoDS_Solid& theSolid, double theTolerance)
      : myClassifier(theSolid),
        myTolerance(theTolerance)
  {
    myIntersector.Load(theSolid, theTolerance);
    for (TopExp_Explorer anExplorer(theSolid, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
    {
      const auto aFace = TopoDS::Face(anExplorer.Current());
      myFaces.push_back(aFace);
    }
  }

  //! Legacy interval result. A trace retains unresolved support events and
  //! classification uncertainty; an empty result is not a certificate of
  //! exclusion when this evidence is unresolved.
  std::vector<OrbitInterval> Occupied(const gp_Pnt& thePoint,
                                      const gp_Ax1& theAxis,
                                      double        theRise,
                                      double        theFirst,
                                      double        theLast,
                                      bool          theStrictInterior = false,
                                      OrbitTrace*   theTrace          = nullptr)
  {
    if (!(theFirst < theLast) || !std::isfinite(theFirst) || !std::isfinite(theLast)
        || !std::isfinite(theRise))
    {
      throw Standard_ConstructionError("Invalid screw orbit range");
    }

    if (theTrace != nullptr)
    {
      theTrace->Hits.Clear();
      theTrace->Spans.Clear();
      theTrace->UnresolvedPlanarEvents.Clear();
      theTrace->UnresolvedNonplanarEvents.Clear();
      theTrace->UnresolvedClassification.Clear();
      theTrace->UsedNearAxisApproximation = false;
    }

    const gp_Vec aDirection(theAxis.Direction());
    const gp_Vec anOffset(theAxis.Location(), thePoint);
    const gp_Vec aRadial = anOffset - anOffset.Dot(aDirection) * aDirection;
    const double aRadius = aRadial.Magnitude();
    if (theTrace != nullptr && aRadius <= Precision::Confusion())
    {
      theTrace->UsedNearAxisApproximation =
        aRadius != 0.0 || (theRise != 0.0 && std::abs(theRise) <= Precision::Confusion());
    }
    if (aRadius <= Precision::Confusion() && std::abs(theRise) <= Precision::Confusion())
    {
      myClassifier.Perform(thePoint, myTolerance);
      const TopAbs_State aState = myClassifier.Rejected() ? TopAbs_UNKNOWN : myClassifier.State();
      if (aState == TopAbs_UNKNOWN)
      {
        throw Standard_ConstructionError("Could not classify stationary screw orbit");
      }
      if (theTrace != nullptr)
      {
        theTrace->Spans.Append(OrbitSpan{
          {theFirst, theLast},
          aState,
          theTrace->UsedNearAxisApproximation ? std::nullopt : std::optional<double>(theFirst)});
        if (theStrictInterior && aState == TopAbs_ON)
        {
          theTrace->UnresolvedClassification.Append({theFirst, theLast});
        }
      }
      return (aState == TopAbs_OUT || (theStrictInterior && aState != TopAbs_IN))
               ? std::vector<OrbitInterval>{}
               : std::vector<OrbitInterval>{{theFirst, theLast}};
    }

    // On a coaxial cylinder the screw orbit is a straight line in (angle, height).
    occ::handle<Adaptor3d_Curve> aCurve;
    double                       aScale;
    if (aRadius <= Precision::Confusion())
    {
      aScale = std::abs(theRise);
      const auto aLine =
        occ::handle<Geom_Line>(new Geom_Line(thePoint, gp_Dir(theRise * aDirection)));
      aCurve = new GeomAdaptor_Curve(aLine, theFirst * aScale, theLast * aScale);
    }
    else
    {
      aScale                 = std::hypot(1.0, theRise);
      const gp_Pnt anOrigin  = thePoint.Translated(-aRadial);
      const auto   aCylinder = occ::handle<Geom_CylindricalSurface>(
        new Geom_CylindricalSurface(gp_Ax3(anOrigin, theAxis.Direction(), gp_Dir(aRadial)),
                                    aRadius));
      const auto aLine =
        occ::handle<Geom2d_Line>(new Geom2d_Line(gp_Pnt2d(), gp_Dir2d(1.0, theRise)));
      aCurve = new Adaptor3d_CurveOnSurface(
        new Geom2dAdaptor_Curve(aLine, theFirst * aScale, theLast * aScale),
        new GeomAdaptor_Surface(aCylinder));
    }

    std::vector<double>        aBreaks{theFirst, theLast};
    std::vector<OrbitInterval> anOccupied;
    std::vector<OrbitHit>      aHits;
    const double               aParamTolerance = myTolerance / std::hypot(aRadius, theRise);
    const double               aQuarterTurn    = std::acos(-1.0) / 2.0;
    const auto                 aPointAt        = [&](double theLag) {
      return thePoint.Rotated(theAxis, theLag).Translated((theRise * theLag) * aDirection);
    };
    for (double aStart = theFirst; aStart < theLast;)
    {
      const double anEnd = std::min(aStart + aQuarterTurn, theLast);
      if (!(anEnd > aStart))
      {
        throw Standard_ConstructionError("Screw orbit range exceeds parameter precision");
      }
      const auto aSegment = aCurve->Trim(aStart * aScale, anEnd * aScale, Precision::PConfusion());
      myIntersector.Perform(aSegment, aStart * aScale, anEnd * aScale);
      if (!myIntersector.IsDone())
      {
        throw Standard_ConstructionError("Could not intersect screw orbit with stationary solid");
      }
      for (int anIndex = 1; anIndex <= myIntersector.NbPnt(); ++anIndex)
      {
        const double aHit = std::clamp(myIntersector.WParameter(anIndex) / aScale, aStart, anEnd);
        aHits.push_back(
          {aHit,
           gp_Pnt2d(myIntersector.UParameter(anIndex), myIntersector.VParameter(anIndex)),
           myIntersector.Face(anIndex),
           myIntersector.State(anIndex),
           myIntersector.Transition(anIndex),
           std::nullopt});
      }
      aStart = anEnd;
    }

    // Generic curve/surface intersections may miss narrow visits. Isolate
    // analytic support events directly in the finite, unwrapped parameter.
    for (const auto& aFace : myFaces)
    {
      const BRepAdaptor_Surface aSurface(aFace);
      const auto                aType = aSurface.GetType();
      auto                      aSupportEvents =
        aType == GeomAbs_Plane
          ? IntersectPlanarScrewOrbit(thePoint,
                                      theAxis,
                                      theRise,
                                      aSurface.Plane(),
                                      theFirst,
                                      theLast)
          : IntersectCurvedScrewOrbit(thePoint, theAxis, theRise, aSurface, theFirst, theLast);
      std::vector<OrbitHit> aSupportHits;
      for (const auto& aCrossing : aSupportEvents.Crossings)
      {
        const double aLagUncertainty = std::max(aCrossing.Lag - aCrossing.RootBounds.First,
                                                aCrossing.RootBounds.Last - aCrossing.Lag);
        const double anArithmeticError =
          64.0 * std::numeric_limits<double>::epsilon()
          * (1.0 + thePoint.XYZ().Modulus() + theAxis.Location().XYZ().Modulus() + aRadius
             + std::abs(theRise * aCrossing.Lag));
        if (std::hypot(aRadius, theRise) * aLagUncertainty + anArithmeticError > 0.5 * myTolerance)
        {
          aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
          continue;
        }
        const gp_Pnt aPoint = aPointAt(aCrossing.Lag);
        double       aU, aV;
        switch (aType)
        {
          case GeomAbs_Plane:
            ElSLib::Parameters(aSurface.Plane(), aPoint, aU, aV);
            break;
          case GeomAbs_Cylinder:
            ElSLib::Parameters(aSurface.Cylinder(), aPoint, aU, aV);
            break;
          case GeomAbs_Cone:
            ElSLib::Parameters(aSurface.Cone(), aPoint, aU, aV);
            break;
          case GeomAbs_Torus:
            ElSLib::Parameters(aSurface.Torus(), aPoint, aU, aV);
            break;
          default:
            aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
            continue;
        }
        gp_Pnt aLiftedPoint;
        gp_Vec aDU, aDV;
        aSurface.D1(aU, aV, aLiftedPoint, aDU, aDV);
        if (!(aPoint.Distance(aLiftedPoint) <= 0.5 * myTolerance))
        {
          aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
          continue;
        }
        gp_Pnt2d   aUV(aU, aV);
        const auto aState = ClassifyOrbitFace(aFace, aSurface, myTolerance, aUV);
        if (aState == TopAbs_UNKNOWN || aState == TopAbs_ON)
        {
          aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
        }
        if (aState != TopAbs_IN && aState != TopAbs_ON)
        {
          continue;
        }
        aSurface.D1(aUV.X(), aUV.Y(), aLiftedPoint, aDU, aDV);
        if (!(aPoint.Distance(aLiftedPoint) <= 0.5 * myTolerance))
        {
          aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
          continue;
        }
        const gp_Vec aNormal = aDU.Crossed(aDV);
        const gp_Vec anOrbitOffset(theAxis.Location(), aPoint);
        const gp_Vec aVelocity    = aDirection.Crossed(anOrbitOffset) + theRise * aDirection;
        const double aNormalSpeed = aNormal.Dot(aVelocity);
        const double aSpeedError  = 64.0 * std::numeric_limits<double>::epsilon() * aDU.Magnitude()
                                    * aDV.Magnitude()
                                    * (1.0 + anOrbitOffset.Magnitude() + std::abs(theRise));
        if (!std::isfinite(aNormalSpeed) || std::abs(aNormalSpeed) <= aSpeedError)
        {
          aSupportEvents.Unresolved.push_back(aCrossing.RootBounds);
          continue;
        }
        const bool isOut = (aNormalSpeed > 0.0) != (aFace.Orientation() == TopAbs_REVERSED);
        aSupportHits.push_back({aCrossing.Lag,
                                aUV,
                                aFace,
                                aState,
                                isOut ? IntCurveSurface_Out : IntCurveSurface_In,
                                aCrossing.RootBounds});
      }

      // Replace legacy support events only when their isolation is resolved.
      // In an unresolved span preserve the existing intersection results and
      // retain the uncertainty for the exposure-boundary classifier.
      aHits.erase(std::remove_if(aHits.begin(),
                                 aHits.end(),
                                 [&](const OrbitHit& theHit) {
                                   if (!theHit.Face.IsSame(aFace))
                                   {
                                     return false;
                                   }
                                   return std::none_of(aSupportEvents.Unresolved.begin(),
                                                       aSupportEvents.Unresolved.end(),
                                                       [&](const OrbitInterval& theSpan) {
                                                         return theHit.Lag >= theSpan.First
                                                                && theHit.Lag <= theSpan.Last;
                                                       });
                                 }),
                  aHits.end());
      aHits.insert(aHits.end(), aSupportHits.begin(), aSupportHits.end());
      if (theTrace != nullptr)
      {
        for (const auto& aSpan : aSupportEvents.Unresolved)
        {
          if (aType == GeomAbs_Plane)
          {
            theTrace->UnresolvedPlanarEvents.Append({aFace, aSpan});
          }
          else
          {
            theTrace->UnresolvedNonplanarEvents.Append({aFace, aSpan});
          }
        }
      }
    }
    std::stable_sort(aHits.begin(), aHits.end(), [](const OrbitHit& theA, const OrbitHit& theB) {
      return theA.Lag < theB.Lag;
    });
    for (const auto& aHit : aHits)
    {
      aBreaks.push_back(aHit.Lag);
      if (theTrace != nullptr)
      {
        theTrace->Hits.Append(aHit);
      }
      if (!theStrictInterior)
      {
        anOccupied.push_back({aHit.Lag, aHit.Lag});
      }
    }

    std::sort(aBreaks.begin(), aBreaks.end());
    for (std::size_t anIndex = 1; anIndex < aBreaks.size(); ++anIndex)
    {
      const double anA = aBreaks[anIndex - 1], aB = aBreaks[anIndex];
      if (anA == aB || (!theStrictInterior && aB - anA <= aParamTolerance))
      {
        continue;
      }
      double     aWitnessFirst = anA, aWitnessLast = aB;
      const auto aLimitWitness = [&](double theLag, bool isFirst) {
        auto anIt = std::lower_bound(
          aHits.begin(),
          aHits.end(),
          theLag,
          [](const OrbitHit& theHit, double theValue) { return theHit.Lag < theValue; });
        for (; anIt != aHits.end() && anIt->Lag == theLag; ++anIt)
        {
          if (!anIt->IsolationBounds)
          {
            continue;
          }
          if (isFirst)
          {
            aWitnessFirst = std::max(aWitnessFirst, anIt->IsolationBounds->Last);
          }
          else
          {
            aWitnessLast = std::min(aWitnessLast, anIt->IsolationBounds->First);
          }
        }
      };
      aLimitWitness(anA, true);
      aLimitWitness(aB, false);
      const double aBoundedMiddle = aWitnessFirst + (aWitnessLast - aWitnessFirst) / 2.0;
      const bool   hasDisjointBounds =
        aWitnessFirst < aBoundedMiddle && aBoundedMiddle < aWitnessLast;
      const double aMiddle = hasDisjointBounds ? aBoundedMiddle : anA + (aB - anA) / 2.0;
      if (theStrictInterior && !(anA < aMiddle && aMiddle < aB))
      {
        throw Standard_ConstructionError("Screw orbit interval exceeds parameter precision");
      }
      myClassifier.Perform(aPointAt(aMiddle), myTolerance);
      const TopAbs_State aState = myClassifier.Rejected() ? TopAbs_UNKNOWN : myClassifier.State();
      if (aState == TopAbs_UNKNOWN)
      {
        throw Standard_ConstructionError("Could not classify screw orbit interval");
      }
      if (theTrace != nullptr)
      {
        theTrace->Spans.Append(OrbitSpan{{anA, aB}, aState, aMiddle});
        if (theStrictInterior && (!hasDisjointBounds || aState == TopAbs_ON))
        {
          theTrace->UnresolvedClassification.Append({anA, aB});
        }
      }
      if (aState == TopAbs_IN || (!theStrictInterior && aState == TopAbs_ON))
      {
        anOccupied.push_back({anA, aB});
      }
    }

    const auto aMerged = SweepOrbitIntervals(anOccupied, 0.0);
    anOccupied.clear();
    for (const auto& anInterval : aMerged)
    {
      anOccupied.push_back({anInterval.First, anInterval.Last});
    }
    return anOccupied;
  }

  //! Classify the swept membership of a point while retaining the evidence
  //! needed to trace exposure transitions. An empty legacy interval result
  //! alone is insufficient to establish exterior membership. Intersection
  //! or solid classification failures report an explicit exception.
  OrbitOccupancyState Classify(const gp_Pnt& thePoint,
                               const gp_Ax1& theAxis,
                               double        theRise,
                               double        theFirst,
                               double        theLast,
                               OrbitTrace&   theTrace)
  {
    Occupied(thePoint, theAxis, theRise, theFirst, theLast, true, &theTrace);
    const gp_Vec anAxis(theAxis.Direction());
    const auto   aStateAt = [&](double theLag) {
      myClassifier.Perform(
        thePoint.Rotated(theAxis, theLag).Translated((theRise * theLag) * anAxis),
        myTolerance);
      return myClassifier.Rejected() ? TopAbs_UNKNOWN : myClassifier.State();
    };
    const auto aFirstState = aStateAt(theFirst);
    const auto aLastState  = aStateAt(theLast);
    if (aFirstState == TopAbs_IN || aLastState == TopAbs_IN)
    {
      return OrbitOccupancyState::Interior;
    }
    bool hasUnverifiedWitness = false;
    for (const auto& aSpan : theTrace.Spans)
    {
      if (aSpan.State != TopAbs_IN)
      {
        continue;
      }
      if (aSpan.WitnessLag && aStateAt(*aSpan.WitnessLag) == TopAbs_IN)
      {
        return OrbitOccupancyState::Interior;
      }
      hasUnverifiedWitness = true;
    }
    if (hasUnverifiedWitness || aFirstState == TopAbs_UNKNOWN || aLastState == TopAbs_UNKNOWN
        || theTrace.UsedNearAxisApproximation || !theTrace.UnresolvedPlanarEvents.IsEmpty()
        || !theTrace.UnresolvedNonplanarEvents.IsEmpty()
        || !theTrace.UnresolvedClassification.IsEmpty())
    {
      return OrbitOccupancyState::Indeterminate;
    }
    if (!theTrace.Hits.IsEmpty())
    {
      // A transverse regular-face crossing requires an interior interval
      // on one side. Missing that witness is contradictory evidence.
      return OrbitOccupancyState::Indeterminate;
    }
    if (aFirstState == TopAbs_ON || aLastState == TopAbs_ON)
    {
      return OrbitOccupancyState::SourceBoundaryContact;
    }
    return OrbitOccupancyState::Exterior;
  }

private:
  IntCurvesFace_ShapeIntersector myIntersector;
  BRepClass3d_SolidClassifier    myClassifier;
  double                         myTolerance;
  std::vector<TopoDS_Face>       myFaces;
};
} // namespace BRepSolidSweep

#endif
