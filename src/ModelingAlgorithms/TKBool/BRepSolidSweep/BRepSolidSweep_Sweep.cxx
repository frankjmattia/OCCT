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

#include <BRepSolidSweep_Sweep.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeSegment2d.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Message_ProgressScope.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_Failure.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

void BRepSolidSweep_CheckSolid(const TopoDS_Solid& theSolid)
{
  if (theSolid.IsNull() || !TopExp_Explorer(theSolid, TopAbs_FACE).More()
      || !BRepCheck_Analyzer(theSolid).IsValid())
  {
    throw Standard_ConstructionError("Expected a valid closed solid");
  }
  for (TopoDS_Iterator aChild(theSolid); aChild.More(); aChild.Next())
  {
    if (aChild.Value().ShapeType() == TopAbs_SHELL && !BRep_Tool::IsClosed(aChild.Value()))
    {
      throw Standard_ConstructionError("Expected a solid bounded by closed shells");
    }
  }
}

namespace
{
bool IsFinite(const gp_XYZ& theCoordinates)
{
  return std::isfinite(theCoordinates.X()) && std::isfinite(theCoordinates.Y())
         && std::isfinite(theCoordinates.Z());
}

TopoDS_Solid FuseSweep(const TopoDS_Solid&                   theStart,
                       const NCollection_List<TopoDS_Shape>& theTools,
                       const Message_ProgressRange&          theRange,
                       bool                                  theSimplify = false)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (theTools.IsEmpty())
  {
    return theStart;
  }

  NCollection_List<TopoDS_Shape> anArguments;
  anArguments.Append(theStart);
  BRepAlgoAPI_Fuse aFuse;
  aFuse.SetArguments(anArguments);
  aFuse.SetTools(theTools);
  aFuse.SetNonDestructive(true);
  aFuse.Build(theRange);
  if (theRange.UserBreak())
  {
    return {};
  }
  if (!aFuse.IsDone() || aFuse.HasErrors())
  {
    throw Standard_ConstructionError("Unable to fuse the swept volumes");
  }
  if (theSimplify)
  {
    aFuse.SimplifyResult();
  }

  TopoDS_Shape aResult = aFuse.Shape();
  while (!aResult.IsNull() && aResult.ShapeType() == TopAbs_COMPOUND)
  {
    TopoDS_Iterator aChild(aResult);
    if (!aChild.More())
    {
      break;
    }
    aResult = aChild.Value();
    aChild.Next();
    if (aChild.More())
    {
      throw Standard_ConstructionError("The sweep produced more than one top-level shape");
    }
  }
  if (aResult.IsNull() || aResult.ShapeType() != TopAbs_SOLID)
  {
    throw Standard_ConstructionError("The sweep did not produce a single solid");
  }
  BRepSolidSweep_CheckSolid(TopoDS::Solid(aResult));
  return theRange.More() ? TopoDS::Solid(aResult) : TopoDS_Solid();
}

TopoDS_Solid SolidAtOffset(const TopoDS_Solid& theSolid, const gp_Vec& theOffset)
{
  if (theOffset.X() == 0.0 && theOffset.Y() == 0.0 && theOffset.Z() == 0.0)
  {
    return theSolid;
  }
  gp_Trsf aPlacement;
  aPlacement.SetTranslation(theOffset);
  return TopoDS::Solid(theSolid.Moved(TopLoc_Location(aPlacement)));
}

struct CylinderGeometry
{
  gp_Pnt      Base;
  gp_Dir      Axis;
  double      Radius;
  double      Height;
  TopoDS_Face LowerCap;
  TopoDS_Face UpperCap;
};

CylinderGeometry ReadCylinder(const TopoDS_Solid& theCylinder);
TopoDS_Solid     SweepCylinderTransversely(const TopoDS_Solid&          theCylinder,
                                           const gp_Vec&                theTranslation,
                                           const Message_ProgressRange& theRange);

TopoDS_Solid SweepTranslation(const TopoDS_Solid&          theSolid,
                              const gp_Vec&                theTranslation,
                              const Message_ProgressRange& theRange)
{
  if (!std::isfinite(theTranslation.SquareMagnitude()))
  {
    throw Standard_ConstructionError("Expected a solid and a finite translation");
  }

  NCollection_List<TopoDS_Shape> aTools;
  for (TopExp_Explorer anExplorer(theSolid, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const TopoDS_Face&        aFace = TopoDS::Face(anExplorer.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    if (aSurface.GetType() == GeomAbs_Cylinder)
    {
      const gp_Vec anAxis(aSurface.Cylinder().Axis().Direction());
      const double anAxialDistance = theTranslation.Dot(anAxis);
      if (std::abs(anAxialDistance) <= Precision::Confusion())
      {
        return SweepCylinderTransversely(theSolid, theTranslation, theRange);
      }
      const gp_Vec           anAxialMotion     = anAxialDistance * anAxis;
      const gp_Vec           aTransverseMotion = theTranslation - anAxialMotion;
      const CylinderGeometry aCylinder         = ReadCylinder(theSolid);
      if (aTransverseMotion.Magnitude() > Precision::Confusion())
      {
        // In this frame, the outward normals on the leading half of the
        // cylinder have positive dot product with the transverse motion.
        const gp_Ax3            aFrame(aCylinder.Base, aCylinder.Axis, gp_Dir(aTransverseMotion));
        const double            aHalfPi = 0.5 * std::acos(-1.0);
        BRepBuilderAPI_MakeFace aLateralFace(gp_Cylinder(aFrame, aCylinder.Radius),
                                             -aHalfPi,
                                             aHalfPi,
                                             0.0,
                                             aCylinder.Height);
        const TopoDS_Face& aCap = anAxialDistance > 0.0 ? aCylinder.UpperCap : aCylinder.LowerCap;
        aTools.Clear();
        aTools.Append(BRepPrimAPI_MakePrism(aLateralFace.Face(), theTranslation, true).Shape());
        aTools.Append(BRepPrimAPI_MakePrism(aCap, theTranslation, true).Shape());
        return FuseSweep(theSolid, aTools, theRange);
      }

      const gp_Pnt aBase   = aCylinder.Base.Translated(std::min(0.0, anAxialDistance) * anAxis);
      const double aHeight = aCylinder.Height + std::abs(anAxialDistance);
      if (!IsFinite(aBase.XYZ()) || !std::isfinite(aHeight))
      {
        throw Standard_ConstructionError("Expected a finite swept cylinder");
      }
      const TopoDS_Solid aResult =
        BRepPrimAPI_MakeCylinder(gp_Ax2(aBase, aCylinder.Axis), aCylinder.Radius, aHeight).Solid();
      BRepSolidSweep_CheckSolid(aResult);
      return theRange.More() ? aResult : TopoDS_Solid();
    }
    if (aSurface.GetType() != GeomAbs_Plane)
    {
      throw Standard_ConstructionError("Unsupported face type for solid translation");
    }

    gp_Dir aNormal = aSurface.Plane().Axis().Direction();
    if (aFace.Orientation() == TopAbs_REVERSED)
    {
      aNormal.Reverse();
    }

    if (gp_Vec(aNormal).Dot(theTranslation) > Precision::Confusion())
    {
      BRepPrimAPI_MakePrism aPrism(aFace, theTranslation, true);
      aTools.Append(aPrism.Shape());
    }
  }

  return FuseSweep(theSolid, aTools, theRange);
}
} // namespace

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid& theSolid, const gp_Vec& theTranslation)
{
  return Sweep(theSolid, theTranslation, Message_ProgressRange());
}

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&          theSolid,
                                         const gp_Vec&                theTranslation,
                                         const Message_ProgressRange& theRange)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  BRepSolidSweep_CheckSolid(theSolid);
  return SweepTranslation(theSolid, theTranslation, theRange);
}

namespace
{
constexpr double THE_HELIX_INITIAL_STEP  = 0.08;
constexpr int    THE_HELIX_MAX_INTERVALS = 1024;
constexpr int    THE_HELIX_MAX_SPANS     = 256;

struct HelixFrame
{
  gp_Pnt                base;
  gp_Vec                velocity;
  std::array<gp_Vec, 5> normal;
  std::array<gp_Vec, 5> derivative;
};

struct HelixControl
{
  gp_Pnt point;
  gp_Vec derivative;
};

// The two silhouette lines and the two contributing cap semicircles use
// the same Hermite interpolation along the helix, so adjacent patches share
// the same fitted edge. Each semicircle is represented by two rational quarters.
struct HelixSpan
{
  const CylinderGeometry& Cylinder;
  gp_Vec                  Radial;
  gp_Vec                  Tangent;
  gp_Vec                  Advance;
  double                  Begin;
  double                  End;
  bool                    PositiveAxial;
  int                     Intervals = 0;
  double                  Step      = 0.0;

  HelixFrame   frameAt(double theT) const;
  HelixControl controlAt(const HelixFrame& theFrame, int thePatch, int theIndex) const;
  occ::handle<Geom_BSplineSurface> makePatch(int thePatch) const;
  gp_Pnt       analyticPoint(const HelixFrame& theFrame, int thePatch, double theU) const;
  void         addEndpoint(BRepBuilderAPI_Sewing& theSewing,
                           const HelixFrame&      theFrame,
                           bool                   theLast) const;
  TopoDS_Face  uprightWall(double theRadius) const;
  TopoDS_Solid build(double                       theTolerance,
                     bool                         theExactWalls,
                     const Message_ProgressRange& theRange);
};

HelixFrame HelixSpan::frameAt(double theT) const
{
  const double anAngle        = Begin + theT;
  const gp_Vec aRadial        = std::cos(anAngle) * Radial + std::sin(anAngle) * Tangent;
  const gp_Pnt aBase          = Cylinder.Base.Translated(aRadial - Radial + anAngle * Advance);
  const gp_Vec aVelocity      = -std::sin(anAngle) * Radial + std::cos(anAngle) * Tangent + Advance;
  const gp_Vec anAcceleration = -aRadial;
  const gp_Vec anAxis(Cylinder.Axis);
  const gp_Vec aTransverse      = aVelocity - aVelocity.Dot(anAxis) * anAxis;
  const double aTransverseSpeed = aTransverse.Magnitude();
  if (!IsFinite(aBase.XYZ()) || !std::isfinite(aTransverseSpeed)
      || aTransverseSpeed <= Precision::Confusion())
  {
    throw Standard_ConstructionError("Helical sweep has an undefined lateral silhouette");
  }
  const gp_Vec aTransverseDerivative = anAcceleration - anAcceleration.Dot(anAxis) * anAxis;
  const gp_Vec aU                    = aTransverse.Normalized();
  const gp_Vec aDu =
    (aTransverseDerivative - aU.Dot(aTransverseDerivative) * aU) / aTransverseSpeed;
  const gp_Vec aW  = anAxis.Crossed(aU);
  const gp_Vec aDw = anAxis.Crossed(aDu);
  return {aBase, aVelocity, {aU, aW, -aU, -aW, aU}, {aDu, aDw, -aDu, -aDw, aDu}};
}

HelixControl HelixSpan::controlAt(const HelixFrame& theFrame, int thePatch, int theIndex) const
{
  gp_Vec aDirection;
  gp_Vec aDerivative;
  double anElevation;
  if (thePatch < 4)
  {
    aDirection  = theFrame.normal[thePatch + (theIndex == 3 ? 1 : 0)];
    aDerivative = theFrame.derivative[thePatch + (theIndex == 3 ? 1 : 0)];
    if (theIndex == 2)
    {
      aDirection += theFrame.normal[thePatch + 1];
      aDerivative += theFrame.derivative[thePatch + 1];
    }
    anElevation = ((thePatch == 0 || thePatch == 3) == PositiveAxial) ? 0.0 : Cylinder.Height;
  }
  else
  {
    const int aSeam = thePatch == 4 ? 1 : 3;
    aDirection      = theFrame.normal[aSeam];
    aDerivative     = theFrame.derivative[aSeam];
    anElevation     = theIndex == 1 ? 0.0 : Cylinder.Height;
  }
  return {
    theFrame.base.Translated(Cylinder.Radius * aDirection + anElevation * gp_Vec(Cylinder.Axis)),
    theFrame.velocity + Cylinder.Radius * aDerivative};
}

occ::handle<Geom_BSplineSurface> HelixSpan::makePatch(int thePatch) const
{
  const int                  aDegree = thePatch < 4 ? 2 : 1;
  NCollection_Array2<gp_Pnt> aPoles(1, aDegree + 1, 1, 3 * Intervals + 1);
  NCollection_Array2<double> aWeights(1, aDegree + 1, 1, 3 * Intervals + 1);
  NCollection_Array1<double> aUKnots(1, 2), aVKnots(1, Intervals + 1);
  NCollection_Array1<int>    aUMults(1, 2), aVMults(1, Intervals + 1);
  aUKnots(1) = 0.0;
  aUKnots(2) = 1.0;
  aUMults.Init(aDegree + 1);
  for (int aStationIndex = 0; aStationIndex <= Intervals; ++aStationIndex)
  {
    aVKnots(aStationIndex + 1) = aStationIndex * Step;
    aVMults(aStationIndex + 1) = (aStationIndex == 0 || aStationIndex == Intervals) ? 4 : 3;
  }
  for (int aLeg = 0; aLeg < Intervals; ++aLeg)
  {
    const HelixFrame aStart = frameAt(aLeg * Step);
    const HelixFrame anEnd  = frameAt((aLeg + 1) * Step);
    for (int aPoleIndex = 1; aPoleIndex <= aDegree + 1; ++aPoleIndex)
    {
      const HelixControl aFirst       = controlAt(aStart, thePatch, aPoleIndex);
      const HelixControl aLast        = controlAt(anEnd, thePatch, aPoleIndex);
      const int          aColumn      = 3 * aLeg + 1;
      aPoles(aPoleIndex, aColumn)     = aFirst.point;
      aPoles(aPoleIndex, aColumn + 1) = aFirst.point.Translated((Step / 3.0) * aFirst.derivative);
      aPoles(aPoleIndex, aColumn + 2) = aLast.point.Translated((-Step / 3.0) * aLast.derivative);
      aPoles(aPoleIndex, aColumn + 3) = aLast.point;
      const double aWeight            = aDegree == 2 && aPoleIndex == 2 ? std::sqrt(0.5) : 1.0;
      for (int aSample = 0; aSample < 4; ++aSample)
      {
        if (!IsFinite(aPoles(aPoleIndex, aColumn + aSample).XYZ()))
        {
          throw Standard_ConstructionError("Helical envelope control points are not finite");
        }
        aWeights(aPoleIndex, aColumn + aSample) = aWeight;
      }
    }
  }
  return new Geom_BSplineSurface(aPoles, aWeights, aUKnots, aVKnots, aUMults, aVMults, aDegree, 3);
}

gp_Pnt HelixSpan::analyticPoint(const HelixFrame& theFrame, int thePatch, double theU) const
{
  if (thePatch >= 4)
  {
    const HelixControl aFirst = controlAt(theFrame, thePatch, 1);
    return aFirst.point.Translated((theU * Cylinder.Height) * gp_Vec(Cylinder.Axis));
  }
  const double aB0 = (1.0 - theU) * (1.0 - theU);
  const double aB1 = std::sqrt(2.0) * theU * (1.0 - theU);
  const double aB2 = theU * theU;
  return gp_Pnt((aB0 * controlAt(theFrame, thePatch, 1).point.XYZ()
                 + aB1 * controlAt(theFrame, thePatch, 2).point.XYZ()
                 + aB2 * controlAt(theFrame, thePatch, 3).point.XYZ())
                / (aB0 + aB1 + aB2));
}

void HelixSpan::addEndpoint(BRepBuilderAPI_Sewing& theSewing,
                            const HelixFrame&      theFrame,
                            bool                   theLast) const
{
  const double            aPi        = std::acos(-1.0);
  const gp_Dir&           aDirection = Cylinder.Axis;
  const gp_Dir            anX(theFrame.normal[0]);
  const gp_Cylinder       aCylinder(gp_Ax3(theFrame.base, aDirection, anX), Cylinder.Radius);
  BRepBuilderAPI_MakeFace aSide(aCylinder,
                                theLast ? -aPi / 2.0 : aPi / 2.0,
                                theLast ? aPi / 2.0 : 3.0 * aPi / 2.0,
                                0.0,
                                Cylinder.Height);
  theSewing.Add(aSide.Face());
  const gp_Pnt aCapCenter = theFrame.base.Translated(
    theLast == PositiveAxial ? Cylinder.Height * gp_Vec(aDirection) : gp_Vec());
  BRepBuilderAPI_MakeEdge aRim(gp_Circ(gp_Ax2(aCapCenter, aDirection, anX), Cylinder.Radius));
  BRepBuilderAPI_MakeWire anOutline(aRim.Edge());
  BRepBuilderAPI_MakeFace aCap(anOutline.Wire());
  theSewing.Add(aCap.Face());
}

TopoDS_Face HelixSpan::uprightWall(double theRadius) const
{
  const gp_Dir                               aSpinAxis(Radial.Crossed(Tangent));
  const gp_Pnt                               anOrigin = Cylinder.Base.Translated(-Radial);
  const occ::handle<Geom_CylindricalSurface> aSurface =
    new Geom_CylindricalSurface(gp_Ax3(anOrigin, aSpinAxis, gp_Dir(Radial)), theRadius);

  // The helical edges are straight in the unwrapped cylinder parameters.
  const gp_Vec                  anAxis(aSpinAxis);
  const double                  aRise   = Advance.Dot(anAxis);
  const double                  aHeight = Cylinder.Height * gp_Vec(Cylinder.Axis).Dot(anAxis);
  const double                  aLow    = std::min(0.0, aHeight);
  const double                  aHigh   = std::max(0.0, aHeight);
  const std::array<gp_Pnt2d, 4> aCorners{gp_Pnt2d(Begin, Begin * aRise + aLow),
                                         gp_Pnt2d(End, End * aRise + aLow),
                                         gp_Pnt2d(End, End * aRise + aHigh),
                                         gp_Pnt2d(Begin, Begin * aRise + aHigh)};
  BRepBuilderAPI_MakeWire       aWire;
  for (std::size_t aCornerIndex = 0; aCornerIndex < aCorners.size(); ++aCornerIndex)
  {
    GC_MakeSegment2d        aSegment(aCorners[aCornerIndex],
                              aCorners[(aCornerIndex + 1) % aCorners.size()]);
    BRepBuilderAPI_MakeEdge anEdge(aSegment.Value(), aSurface);
    aWire.Add(anEdge.Edge());
  }
  BRepBuilderAPI_MakeFace aFace(aSurface, aWire.Wire());
  if (!aFace.IsDone() || !BRepLib::BuildCurves3d(aFace.Face(), Precision::Confusion()))
  {
    throw Standard_ConstructionError("Unable to build a trimmed cylindrical envelope wall");
  }
  return aFace.Face();
}

TopoDS_Solid HelixSpan::build(double                       theTolerance,
                              bool                         theExactWalls,
                              const Message_ProgressRange& theRange)
{
  Message_ProgressScope aProgress(theRange, "Fit helical envelope", 2);
  const double          aLength   = End - Begin;
  const double          anInitial = std::ceil(aLength / THE_HELIX_INITIAL_STEP);
  if (!std::isfinite(anInitial) || anInitial < 1.0 || anInitial > THE_HELIX_MAX_INTERVALS)
  {
    throw Standard_ConstructionError("Helical envelope exceeds the fitting interval limit");
  }
  Intervals = std::max(2, static_cast<int>(anInitial));
  std::array<occ::handle<Geom_BSplineSurface>, 6> aSurfaces;
  const int                                       aPatchCount = theExactWalls ? 4 : 6;
  if (theExactWalls)
  {
    theTolerance = std::min(theTolerance, Precision::Confusion());
  }
  {
    // Adaptive fitting may finish at any refinement level.
    // Starting at two intervals, ten passes suffice to reach the subdivision limit.
    Message_ProgressScope aFitProgress(aProgress.Next(), "Refine helical patches", 10);
    for (;;)
    {
      if (aFitProgress.UserBreak())
      {
        return {};
      }
      Message_ProgressScope aPatchProgress(aFitProgress.Next(), "Fit patches", aPatchCount);
      Step              = aLength / Intervals;
      double aDeviation = 0.0;
      for (int aPatch = 0; aPatch < aPatchCount; ++aPatch)
      {
        if (aPatchProgress.UserBreak())
        {
          return {};
        }
        const Message_ProgressRange aPatchRange = aPatchProgress.Next();
        aSurfaces[aPatch]                       = makePatch(aPatch);
        for (int anInterval = 0; anInterval < Intervals; ++anInterval)
        {
          if (aPatchRange.UserBreak())
          {
            return {};
          }
          for (const double aFraction : {0.25, 0.5, 0.75})
          {
            const double     aT     = (anInterval + aFraction) * Step;
            const HelixFrame aFrame = frameAt(aT);
            for (int aSampleIndex = 0; aSampleIndex <= 8; ++aSampleIndex)
            {
              const double aU = aSampleIndex / 8.0;
              const double anError =
                analyticPoint(aFrame, aPatch, aU).Distance(aSurfaces[aPatch]->Value(aU, aT));
              if (!std::isfinite(anError))
              {
                throw Standard_ConstructionError("Helical envelope deviation is not finite");
              }
              aDeviation = std::max(aDeviation, anError);
            }
          }
        }
      }
      if (aDeviation <= theTolerance)
      {
        break;
      }
      if (Intervals == THE_HELIX_MAX_INTERVALS)
      {
        throw Standard_ConstructionError("Helical envelope did not reach the fitting tolerance");
      }
      Intervals = std::min(Intervals * 2, THE_HELIX_MAX_INTERVALS);
    }
  }
  if (aProgress.UserBreak())
  {
    return {};
  }

  BRepBuilderAPI_Sewing aSewing(10.0 * Precision::Confusion());
  for (int aPatch = 0; aPatch < aPatchCount; ++aPatch)
  {
    BRepBuilderAPI_MakeFace aFace(aSurfaces[aPatch], Precision::Confusion());
    if (!aFace.IsDone())
    {
      throw Standard_ConstructionError("Unable to build a helical envelope face");
    }
    aSewing.Add(aFace.Face());
  }
  if (theExactWalls)
  {
    const double aPathRadius = Radial.Magnitude();
    aSewing.Add(uprightWall(aPathRadius - Cylinder.Radius));
    aSewing.Add(uprightWall(aPathRadius + Cylinder.Radius));
  }
  addEndpoint(aSewing, frameAt(0.0), false);
  addEndpoint(aSewing, frameAt(aLength), true);
  aSewing.Perform(aProgress.Next());
  if (aProgress.UserBreak())
  {
    return {};
  }
  const TopoDS_Shape& aShell = aSewing.SewedShape();
  if (aShell.IsNull() || aShell.ShapeType() != TopAbs_SHELL || aSewing.NbFreeEdges() != 0)
  {
    throw Standard_ConstructionError("Helical envelope did not close");
  }
  TopoDS_Solid aResult = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aShell)).Solid();
  if (!BRepLib::OrientClosedSolid(aResult) || !BRepCheck_Analyzer(aResult).IsValid())
  {
    throw Standard_ConstructionError("Helical envelope did not produce a valid solid");
  }
  return aResult;
}
} // namespace

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&       theSolid,
                                         const HelicalTranslation& theMotion)
{
  return Sweep(theSolid, theMotion, Message_ProgressRange());
}

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&          theSolid,
                                         const HelicalTranslation&    theMotion,
                                         const Message_ProgressRange& theRange)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (!std::isfinite(theMotion.Angle) || !std::isfinite(theMotion.AdvancePerTurn)
      || !std::isfinite(theMotion.SurfaceTolerance) || theMotion.SurfaceTolerance <= 0.0
      || !IsFinite(theMotion.Axis.Location().XYZ()) || !IsFinite(theMotion.Axis.Direction().XYZ()))
  {
    throw Standard_ConstructionError("Expected finite helix parameters and positive fit tolerance");
  }

  BRepSolidSweep_CheckSolid(theSolid);
  const CylinderGeometry aCylinder = ReadCylinder(theSolid);
  const double           anAngle   = std::abs(theMotion.Angle);
  if (anAngle <= Precision::Angular())
  {
    return theRange.More() ? theSolid : TopoDS_Solid();
  }

  const double aPi       = std::acos(-1.0);
  const double aFullTurn = 2.0 * aPi;
  const gp_Vec aPathAxis(theMotion.Axis.Direction());
  const gp_Vec aFromAxis(theMotion.Axis.Location(), aCylinder.Base);
  const gp_Vec aRadial       = aFromAxis - aFromAxis.Dot(aPathAxis) * aPathAxis;
  const gp_Vec anAdvance     = (theMotion.AdvancePerTurn / aFullTurn) * aPathAxis;
  const double aPathRadius   = aRadial.Magnitude();
  const gp_Vec anAxialTravel = anAngle * anAdvance;
  if (!std::isfinite(aPathRadius) || !std::isfinite(anAxialTravel.SquareMagnitude()))
  {
    throw Standard_ConstructionError("Helical path radius or axial travel is not finite");
  }
  if (aPathRadius <= Precision::Confusion())
  {
    return SweepTranslation(theSolid, anAxialTravel, theRange);
  }
  // Bound the overall angular extent before generating turn or velocity cuts.
  if (anAngle > THE_HELIX_MAX_SPANS * aPi)
  {
    throw Standard_ConstructionError("Helical path exceeds the angular limit");
  }
  const gp_Vec aTangent = (theMotion.Angle < 0.0 ? -1.0 : 1.0) * aPathAxis.Crossed(aRadial);
  const gp_Vec anAxis(aCylinder.Axis);

  // The axial velocity is a sinusoid plus a constant. Its sign determines
  // which half of each cap rim contributes to the envelope.
  const double aCosine     = aTangent.Dot(anAxis);
  const double aSine       = -aRadial.Dot(anAxis);
  const double aConstant   = anAdvance.Dot(anAxis);
  const double anAmplitude = std::hypot(aCosine, aSine);
  if (!std::isfinite(anAmplitude) || !std::isfinite(aConstant))
  {
    throw Standard_ConstructionError("Helical velocity is not finite");
  }
  if (anAmplitude <= Precision::Confusion() && std::abs(aConstant) <= Precision::Confusion())
  {
    throw Standard_ConstructionError("Helical envelope requires axial motion on each span");
  }

  std::vector<double> aBoundaries{0.0, anAngle};
  const double        anExtraAngle = anAngle - aFullTurn;
  // For parallel axes and a partial second turn, put the two temporary
  // section cuts in the repeated azimuth range if the middle cell can still
  // leave enough angular clearance between its endpoint cylinders.
  const bool useOverlapCuts =
    aCylinder.Axis.IsParallel(theMotion.Axis.Direction(), Precision::Angular())
    && std::abs(theMotion.AdvancePerTurn) < aCylinder.Height && aCylinder.Radius < aPathRadius
    && anExtraAngle > 0.0 && anExtraAngle < aPi
    && 0.6 * anExtraAngle > 2.0 * std::asin(aCylinder.Radius / aPathRadius);
  if (anAmplitude > std::abs(aConstant))
  {
    const double aPhase     = std::atan2(aSine, aCosine);
    const double aRoot      = std::acos(-aConstant / anAmplitude);
    const int    aTurnCount = static_cast<int>(std::ceil(anAngle / aFullTurn));
    for (const double anOffset : {aPhase - aRoot, aPhase + aRoot})
    {
      const double aFirstRoot = anOffset + aFullTurn * std::ceil(-anOffset / aFullTurn);
      for (int aTurnIndex = 0; aTurnIndex < aTurnCount; ++aTurnIndex)
      {
        const double aT = aFirstRoot + aTurnIndex * aFullTurn;
        if (aT > Precision::Angular() && anAngle - aT > Precision::Angular())
        {
          aBoundaries.push_back(aT);
        }
      }
    }
  }
  const auto aBuildSweep = [&](std::vector<double>          theBoundaries,
                               const Message_ProgressRange& theSubRange,
                               bool                         theSimplify,
                               bool                         theExactWalls = false) -> TopoDS_Solid {
    std::sort(theBoundaries.begin(), theBoundaries.end());
    theBoundaries.erase(std::unique(theBoundaries.begin(), theBoundaries.end()),
                        theBoundaries.end());
    if (theBoundaries.size() > THE_HELIX_MAX_SPANS + 1)
    {
      throw Standard_ConstructionError("Helical path exceeds the span limit");
    }
    Message_ProgressScope          aProgress(theSubRange,
                                    "Build helical spans",
                                    static_cast<double>(theBoundaries.size()));
    TopoDS_Solid                   aFirstSpan;
    NCollection_List<TopoDS_Shape> anOtherSpans;
    for (std::size_t aBoundaryIndex = 1; aBoundaryIndex < theBoundaries.size(); ++aBoundaryIndex)
    {
      if (aProgress.UserBreak())
      {
        return {};
      }
      const Message_ProgressRange aSpanRange = aProgress.Next();
      const double                aBegin     = theBoundaries[aBoundaryIndex - 1];
      const double                anEnd      = theBoundaries[aBoundaryIndex];
      if (anEnd - aBegin <= Precision::Angular())
      {
        continue;
      }
      const double aMiddle = 0.5 * (aBegin + anEnd);
      const bool   aPositive =
        aCosine * std::cos(aMiddle) + aSine * std::sin(aMiddle) + aConstant > 0.0;
      HelixSpan          aSpan{aCylinder, aRadial, aTangent, anAdvance, aBegin, anEnd, aPositive};
      const TopoDS_Solid aSweptSpan =
        aSpan.build(theMotion.SurfaceTolerance, theExactWalls, aSpanRange);
      if (aProgress.UserBreak())
      {
        return {};
      }
      if (aFirstSpan.IsNull())
      {
        aFirstSpan = aSweptSpan;
      }
      else
      {
        anOtherSpans.Append(aSweptSpan);
      }
    }
    return FuseSweep(aFirstSpan, anOtherSpans, aProgress.Next(), theSimplify);
  };

  const bool useContinuousSpan =
    aCylinder.Axis.IsParallel(theMotion.Axis.Direction(), Precision::Angular())
    && std::abs(theMotion.AdvancePerTurn) / 2.0 > aCylinder.Height
    && aPathRadius - aCylinder.Radius > Precision::Confusion();
  Message_ProgressScope aProgress(theRange,
                                  "Helical sweep",
                                  useContinuousSpan ? 2 : (useOverlapCuts ? 3 : 1));
  // For parallel axes, each horizontal slice sees an arc shorter than half
  // a turn when the advance exceeds twice the height. With positive inner
  // radius, those slice envelopes do not require overlap trimming.
  if (useContinuousSpan)
  {
    try
    {
      return aBuildSweep({0.0, anAngle}, aProgress.Next(), false);
    }
    catch (const Standard_Failure&)
    {
      // Retain the existing split construction if the continuous shell fails.
    }
  }

  if (useOverlapCuts)
  {
    if (aProgress.UserBreak())
    {
      return {};
    }
    TopoDS_Solid aResult;
    try
    {
      aResult = aBuildSweep({0.0, 0.8 * anExtraAngle, aFullTurn + 0.2 * anExtraAngle, anAngle},
                            aProgress.Next(),
                            false,
                            true);
    }
    catch (const Standard_Failure&)
    {
      if (aProgress.More())
      {
        try
        {
          aResult = aBuildSweep({0.0, 0.8 * anExtraAngle, aFullTurn + 0.2 * anExtraAngle, anAngle},
                                aProgress.Next(),
                                false);
        }
        catch (const Standard_Failure&)
        {
          // Retry with regular half-turn cuts if the longer middle cell fails.
        }
      }
    }
    if (aProgress.UserBreak())
    {
      return {};
    }
    if (!aResult.IsNull())
    {
      try
      {
        ShapeUpgrade_UnifySameDomain aCleanup(aResult);
        aCleanup.SetSafeInputMode(true);
        aCleanup.Build();
        const TopoDS_Shape& aCleaned = aCleanup.Shape();
        if (!aCleaned.IsNull() && aCleaned.ShapeType() == TopAbs_SOLID
            && BRepCheck_Analyzer(aCleaned).IsValid())
        {
          return aProgress.More() ? TopoDS::Solid(aCleaned) : TopoDS_Solid();
        }
      }
      catch (const Standard_Failure&)
      {
        // Preserve the valid Boolean result if cleanup encounters a bad trim.
      }
      return aProgress.More() ? aResult : TopoDS_Solid();
    }
  }
  for (int anIndex = 1; anIndex < THE_HELIX_MAX_SPANS; ++anIndex)
  {
    const double aT = anIndex * aPi;
    if (aT >= anAngle)
    {
      break;
    }
    aBoundaries.push_back(aT);
  }
  return aProgress.More() ? aBuildSweep(aBoundaries, aProgress.Next(), true) : TopoDS_Solid();
}

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&                 theSolid,
                                         const NCollection_Sequence<gp_Vec>& theOffsets)
{
  return Sweep(theSolid, theOffsets, Message_ProgressRange());
}

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&                 theSolid,
                                         const NCollection_Sequence<gp_Vec>& theOffsets,
                                         const Message_ProgressRange&        theRange)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  if (theOffsets.IsEmpty())
  {
    throw Standard_ConstructionError("Expected at least one offset");
  }
  BRepSolidSweep_CheckSolid(theSolid);
  for (const gp_Vec& anOffset : theOffsets)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    if (!IsFinite(anOffset.XYZ()))
    {
      throw Standard_ConstructionError("Expected finite polyline offsets");
    }
  }

  Message_ProgressScope          aProgress(theRange, "Polyline sweep", theOffsets.Length());
  const TopoDS_Solid             aStart = SolidAtOffset(theSolid, theOffsets.First());
  NCollection_List<TopoDS_Shape> aLegs;
  auto                           aPrevious = theOffsets.cbegin();
  auto                           aCurrent  = aPrevious;
  for (++aCurrent; aCurrent != theOffsets.cend(); ++aCurrent, ++aPrevious)
  {
    if (aProgress.UserBreak())
    {
      return {};
    }
    const Message_ProgressRange aLegRange = aProgress.Next();
    const gp_Vec&               aFrom     = *aPrevious;
    const gp_Vec                aMotion   = *aCurrent - aFrom;
    if (aMotion.SquareMagnitude() == 0.0)
    {
      continue;
    }
    const TopoDS_Solid aLeg = SweepTranslation(SolidAtOffset(theSolid, aFrom), aMotion, aLegRange);
    if (aProgress.UserBreak())
    {
      return {};
    }
    aLegs.Append(aLeg);
  }
  // Merge same-domain faces only after all of the legs have been fused.
  return FuseSweep(aStart, aLegs, aProgress.Next(), true);
}

namespace
{
CylinderGeometry ReadCylinder(const TopoDS_Solid& theCylinder)
{
  if (theCylinder.IsNull())
  {
    throw Standard_ConstructionError("Expected a cylinder");
  }

  TopoDS_Face                   aLateralFace;
  NCollection_List<TopoDS_Face> aCaps;
  for (TopExp_Explorer anExplorer(theCylinder, TopAbs_FACE); anExplorer.More(); anExplorer.Next())
  {
    const TopoDS_Face&        aFace = TopoDS::Face(anExplorer.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    if (aSurface.GetType() == GeomAbs_Cylinder && aLateralFace.IsNull())
    {
      aLateralFace = aFace;
    }
    else if (aSurface.GetType() == GeomAbs_Plane)
    {
      aCaps.Append(aFace);
    }
    else
    {
      throw Standard_ConstructionError("Expected one cylindrical face and two planar caps");
    }
  }
  if (aLateralFace.IsNull() || aCaps.Size() != 2)
  {
    throw Standard_ConstructionError("Expected one cylindrical face and two planar caps");
  }

  const BRepAdaptor_Surface aSurface(aLateralFace);
  const gp_Cylinder         aCylinder = aSurface.Cylinder();
  const double              aHeight   = aSurface.LastVParameter() - aSurface.FirstVParameter();
  const double              anAngle   = aSurface.LastUParameter() - aSurface.FirstUParameter();
  if (!std::isfinite(anAngle) || std::abs(anAngle - 2.0 * std::acos(-1.0)) > Precision::Angular()
      || !std::isfinite(aHeight) || aHeight <= Precision::Confusion()
      || !std::isfinite(aCylinder.Radius()) || aCylinder.Radius() <= Precision::Confusion())
  {
    throw Standard_ConstructionError("Expected a full, finite cylinder");
  }

  const gp_Dir anAxis = aCylinder.Axis().Direction();
  for (const TopoDS_Face& aCap : aCaps)
  {
    const gp_Dir aNormal = BRepAdaptor_Surface(aCap).Plane().Axis().Direction();
    if (!aNormal.IsParallel(anAxis, Precision::Angular()))
    {
      throw Standard_ConstructionError("Expected caps perpendicular to the cylinder axis");
    }
  }
  const gp_Pnt aBase = aCylinder.Location().Translated(aSurface.FirstVParameter() * gp_Vec(anAxis));
  const gp_Pnt aFirstCapOrigin = BRepAdaptor_Surface(aCaps.First()).Plane().Location();
  const gp_Pnt aLastCapOrigin  = BRepAdaptor_Surface(aCaps.Last()).Plane().Location();
  const double aFirstCapHeight = gp_Vec(aBase, aFirstCapOrigin).Dot(gp_Vec(anAxis));
  const double aLastCapHeight  = gp_Vec(aBase, aLastCapOrigin).Dot(gp_Vec(anAxis));
  const bool   isFirstCapLower = aFirstCapHeight < aLastCapHeight;
  if (!IsFinite(aBase.XYZ()) || !std::isfinite(aFirstCapHeight) || !std::isfinite(aLastCapHeight))
  {
    throw Standard_ConstructionError("Expected finite cylinder cap locations");
  }
  return {aBase,
          anAxis,
          aCylinder.Radius(),
          aHeight,
          isFirstCapLower ? aCaps.First() : aCaps.Last(),
          isFirstCapLower ? aCaps.Last() : aCaps.First()};
}

TopoDS_Solid SweepCylinderTransversely(const TopoDS_Solid&          theCylinder,
                                       const gp_Vec&                theTranslation,
                                       const Message_ProgressRange& theRange)
{
  const CylinderGeometry aCylinder = ReadCylinder(theCylinder);
  const gp_Dir&          anAxis    = aCylinder.Axis;
  const gp_Vec           anAxisVector(anAxis);
  const double           anAxialMotion = theTranslation.Dot(anAxisVector);
  if (std::abs(anAxialMotion) > Precision::Confusion())
  {
    throw Standard_ConstructionError("Expected translation perpendicular to the cylinder axis");
  }
  const gp_Vec aMotion = theTranslation - anAxialMotion * anAxisVector;
  const double aTravel = aMotion.Magnitude();
  if (aTravel <= Precision::Confusion())
  {
    return theCylinder;
  }

  // The diameter perpendicular to the motion sweeps the stadium's rectangular middle.
  const gp_Pnt& aBase = aCylinder.Base;
  gp_Ax2        aFrame(aBase, anAxis, gp_Dir(aMotion));
  const double  aRadius = aCylinder.Radius;
  aFrame.SetLocation(aBase.Translated(-aRadius * gp_Vec(aFrame.YDirection())));

  NCollection_List<TopoDS_Shape> aTools;
  aTools.Append(BRepPrimAPI_MakeBox(aFrame, aTravel, 2.0 * aRadius, aCylinder.Height).Solid());
  aTools.Append(SolidAtOffset(theCylinder, aMotion));
  return FuseSweep(theCylinder, aTools, theRange);
}
} // namespace

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&        theSolid,
                                         const CircularTranslation& theMotion)
{
  return Sweep(theSolid, theMotion, Message_ProgressRange());
}

TopoDS_Solid BRepSolidSweep_Sweep::Sweep(const TopoDS_Solid&          theSolid,
                                         const CircularTranslation&   theMotion,
                                         const Message_ProgressRange& theRange)
{
  if (theRange.UserBreak())
  {
    return {};
  }
  const gp_Ax1& aPathAxis = theMotion.Axis;
  const double  anAngle   = theMotion.Angle;
  if (!std::isfinite(anAngle) || std::abs(anAngle) > std::acos(-1.0)
      || !IsFinite(aPathAxis.Location().XYZ()) || !IsFinite(aPathAxis.Direction().XYZ()))
  {
    throw Standard_ConstructionError("Expected an arc angle within [-pi, pi]");
  }
  BRepSolidSweep_CheckSolid(theSolid);
  const CylinderGeometry aCylinder      = ReadCylinder(theSolid);
  const gp_Dir&          aPathDirection = aPathAxis.Direction();
  if (!aCylinder.Axis.IsParallel(aPathDirection, Precision::Angular()))
  {
    throw Standard_ConstructionError("Expected parallel path and cylinder axes");
  }

  const gp_Vec aPathDirectionVector(aPathDirection);
  const gp_Vec aFromAxis(aPathAxis.Location(), aCylinder.Base);
  const gp_Vec aRadial     = aFromAxis - aFromAxis.Dot(aPathDirectionVector) * aPathDirectionVector;
  const double aPathRadius = aRadial.Magnitude();
  if (!std::isfinite(aPathRadius))
  {
    throw Standard_ConstructionError("Expected a finite path radius");
  }
  if (std::abs(anAngle) * aPathRadius <= Precision::Confusion())
  {
    return theRange.More() ? theSolid : TopoDS_Solid();
  }

  // Only the part of the radial diameter on the same ray contributes to the
  // sector. The endpoint cylinders cover the footprint outside the arc angles.
  const gp_Vec aHalfWidth = (aCylinder.Radius / aPathRadius) * aRadial;
  const gp_Vec aRise      = aCylinder.Height * gp_Vec(aCylinder.Axis);
  const gp_Pnt anInner    = aCylinder.Base.Translated(
    aPathRadius - aCylinder.Radius <= Precision::Confusion() ? -aRadial : -aHalfWidth);
  const gp_Pnt               anOuter = aCylinder.Base.Translated(aHalfWidth);
  BRepBuilderAPI_MakePolygon aContour;
  aContour.Add(anInner);
  aContour.Add(anOuter);
  aContour.Add(anOuter.Translated(aRise));
  aContour.Add(anInner.Translated(aRise));
  aContour.Close();
  const TopoDS_Face aSection = BRepBuilderAPI_MakeFace(aContour.Wire()).Face();

  gp_Ax1 aRevolutionAxis = aPathAxis;
  if (anAngle < 0.0)
  {
    aRevolutionAxis.Reverse();
  }
  BRepPrimAPI_MakeRevol aSector(aSection, aRevolutionAxis, std::abs(anAngle), true);
  const gp_Pnt          anEnd = aCylinder.Base.Rotated(aPathAxis, anAngle);

  NCollection_List<TopoDS_Shape> aTools;
  aTools.Append(aSector.Shape());
  aTools.Append(SolidAtOffset(theSolid, gp_Vec(aCylinder.Base, anEnd)));
  return FuseSweep(theSolid, aTools, theRange);
}
