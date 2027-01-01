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
#ifndef _BRepSolidSweep_RoundedCylinderEnvelope_HeaderFile
#define _BRepSolidSweep_RoundedCylinderEnvelope_HeaderFile

#include "BRepSolidSweep_FiniteTopology.hxx"
#include "BRepSolidSweep_RoundedCylinderSector.hxx"

#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <Geom_TrimmedCurve.hxx>

namespace BRepSolidSweep
{
struct RoundedCylinderFrontPatch
{
  TopoDS_Face   LowRibbon, HighRibbon, InitialCap, TerminalCap;
  TopoDS_Face   InitialTorus, TerminalLowTorus, TerminalHighTorus;
  TopoDS_Edge   SideJoin, CylinderJoin, InitialCylinderArc, TerminalCylinderArc;
  TopoDS_Edge   InitialSideArc, TerminalLowSideArc, TerminalHighSideArc;
  TopoDS_Edge   TerminalLowRadial, TerminalHighRadial;
  TopoDS_Vertex SideStart, SideEnd, CylinderStart, CylinderEnd;
  TopoDS_Vertex InitialLowCylinder, TerminalHighCylinder, TerminalLowRim, TerminalHighRim,
    TerminalCenter;
};

//! Build the front rounded-cylinder contact graph where both fillet ribbons
//! are exposed and the cap contact chord is wholly buried.
inline std::optional<RoundedCylinderFrontPatch> BuildRoundedCylinderFrontPatch(
  const RoundedCylinderSector& theSector,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  using SharpPlaneTrim::BackTorusGenerator;
  using SharpPlaneTrim::MakeGeneratorTorusEdge;
  using SharpPlaneTrim::MakeMappedPlaneEdge;
  using SharpPlaneTrim::ScaledRimPlaneBranch;
  using SharpPlaneTrim::TorusGeneratorRecontact;
  using TorusPlaneTrim::Jet;
  using TorusPlaneTrim::Point;
  Message_ProgressScope aProgress(theRange, "Trim rounded cylinder front", 10);
  const auto            anEvents = FindRoundedCylinderFrontEvents(theSector,
                                                                  theAxis,
                                                                  theRise,
                                                                  theAngle,
                                                                  theTolerance,
                                                                  aProgress.Next());
  if (!anEvents || !aProgress.More())
  {
    return std::nullopt;
  }
  const auto&    aJoin           = anEvents->Join;
  const auto&    aPositive       = anEvents->PositiveRim;
  const auto&    aNegative       = anEvents->NegativeRim;
  const gp_Torus aSource         = BRepAdaptor_Surface(theSector.FrontTorus).Torus();
  gp_Torus       aGeneratorTorus = aSource;
  aGeneratorTorus.SetAxis(gp_Ax1(aSource.Location(), theSector.Spindle.Direction().Reversed()));
  const BackTorusGenerator aLowGenerator(aGeneratorTorus, theAxis, theRise, false);
  const BackTorusGenerator aHighGenerator(aGeneratorTorus, theAxis, theRise, true);
  const auto               aLow    = [&](const Jet& theD) { return aLowGenerator.Evaluate(theD); };
  const auto               aHigh   = [&](const Jet& theD) { return aHighGenerator.Evaluate(theD); };
  const auto               aLowMap = [&](double theD, double theT) {
    return gp_Pnt2d(1. - 2. * std::asin(std::sqrt(theD / anEvents->LowLimit)) / std::acos(-1.),
                    theT);
  };
  const auto aHighMap = [&](double theD, double theT) {
    return gp_Pnt2d(1. - 2. * std::asin(std::sqrt(theD / anEvents->HighLimit)) / std::acos(-1.),
                    theT);
  };
  const double aLowJoinU  = aLowMap(aJoin.First, 0.).X();
  const double aHighJoinU = aHighMap(aJoin.Second, 0.).X();
  const auto   aCurves    = FitRevolvedGenerators(theSector.FrontTorus,
                                                  ContactVelocity::Screw(theAxis, theRise),
                                                  0.05 * theTolerance,
                                                  513,
                                                  aProgress.Next());
  if (!aProgress.More())
  {
    return std::nullopt;
  }
  occ::handle<Geom_BSplineCurve> aLowCurve, aHighCurve;
  for (const auto& aCurve : aCurves)
  {
    if (aCurve->Value(aLowJoinU).Distance(aJoin.FirstPoint) < 0.2 * theTolerance)
    {
      aLowCurve = aCurve;
    }
    if (aCurve->Value(aHighJoinU).Distance(aJoin.SecondPoint) < 0.2 * theTolerance)
    {
      aHighCurve = aCurve;
    }
  }
  if (aLowCurve.IsNull() || aHighCurve.IsNull() || aLowCurve == aHighCurve || aCurves.size() != 2)
  {
    throw Standard_ConstructionError("Missing distinct front rounded cylinder generators");
  }
  const auto aLowRibbon  = FitScrewContactRibbon(aLowCurve,
                                                 theAxis,
                                                 theRise,
                                                 theAngle,
                                                 0.05 * theTolerance,
                                                 aProgress.Next());
  const auto aHighRibbon = FitScrewContactRibbon(aHighCurve,
                                                 theAxis,
                                                 theRise,
                                                 theAngle,
                                                 0.05 * theTolerance,
                                                 aProgress.Next());
  if (!aProgress.More())
  {
    return std::nullopt;
  }
  if (aLowRibbon.IsNull() || aHighRibbon.IsNull())
  {
    throw Standard_ConstructionError("Could not fit rounded cylinder front ribbons");
  }
  const TopoDS_Face aLowFace  = BRepBuilderAPI_MakeFace(aLowRibbon, Precision::Confusion()).Face();
  const TopoDS_Face aHighFace = BRepBuilderAPI_MakeFace(aHighRibbon, Precision::Confusion()).Face();
  const TopoDS_Edge aShared   = MakeScrewContactJoinEdge(aLowFace,
                                                         aLowJoinU,
                                                         {0., theAngle},
                                                         aHighFace,
                                                         aHighJoinU,
                                                         {0., theAngle},
                                                         aJoin.FirstPoint,
                                                         theAxis,
                                                         theRise,
                                                         aJoin.Lag,
                                                         theTolerance,
                                                         aProgress.Next());
  if (aShared.IsNull() || !aProgress.More())
  {
    return std::nullopt;
  }
  TopoDS_Vertex aJoinStart, aJoinEnd;
  TopExp::Vertices(aShared, aJoinStart, aJoinEnd, true);
  gp_Trsf aPlacement;
  aPlacement.SetRotation(theAxis, theAngle);
  aPlacement.SetTranslationPart(gp_Vec(aPlacement.TranslationPart())
                                + (theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const TopoDS_Face aTerminalTorus =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.FrontTorus, aPlacement, false).Shape());
  const TopoDS_Face aTerminalCap =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.FrontCap, aPlacement, false).Shape());
  const gp_Torus aMoved    = BRepAdaptor_Surface(aTerminalTorus).Torus();
  const gp_Pln   aCapPlane = BRepAdaptor_Surface(theSector.FrontCap).Plane();
  const auto     aVertex   = [](const gp_Pnt& thePoint) {
    return BRepBuilderAPI_MakeVertex(thePoint).Vertex();
  };
  const TopoDS_Vertex aPositiveRim      = aVertex(aPositive.SecondPoint);
  const TopoDS_Vertex aNegativeRim      = aVertex(aNegative.SecondPoint.Transformed(aPlacement));
  const TopoDS_Vertex aLowRim           = aVertex(Point(aLow(Jet(0.))));
  const TopoDS_Vertex aHighRim          = aVertex(Point(aHigh(Jet(0.))).Transformed(aPlacement));
  const auto          aParameterBracket = [](double theJoin, double theRim) {
    const double aMargin = std::abs(theJoin - theRim);
    return OrbitInterval{std::min(theJoin, theRim) - aMargin, std::max(theJoin, theRim) + aMargin};
  };
  const TorusGeneratorRecontact aPositiveBranch(aLow, aGeneratorTorus, theAxis, theRise);
  const TorusGeneratorRecontact aNegativeBranch(aHigh, aGeneratorTorus, theAxis, theRise);
  const TopoDS_Edge             aPositiveEdge =
    MakeGeneratorTorusEdge(aPositiveBranch,
                           {aPositive.Lag, aJoin.Lag},
                           aParameterBracket(aJoin.First, aPositive.First),
                           theSector.FrontTorus,
                           theSector.FrontTorus,
                           aLowFace,
                           theAxis,
                           theRise,
                           0.,
                           aPositiveRim,
                           aJoinStart,
                           theTolerance,
                           aLowMap,
                           aProgress.Next());
  const TopoDS_Edge aNegativeEdge =
    MakeGeneratorTorusEdge(aNegativeBranch,
                           {-aJoin.Lag, aNegative.Lag},
                           aParameterBracket(aJoin.Second, aNegative.First),
                           theSector.FrontTorus,
                           aTerminalTorus,
                           aHighFace,
                           theAxis,
                           theRise,
                           theAngle,
                           aJoinEnd,
                           aNegativeRim,
                           theTolerance,
                           aHighMap,
                           aProgress.Next());
  const ScaledRimPlaneBranch aPositivePlane(aSource,
                                            aCapPlane,
                                            theAxis,
                                            theRise,
                                            aPositive.FirstPoint,
                                            aPositive.Lag);
  const ScaledRimPlaneBranch aNegativePlane(aSource,
                                            aCapPlane,
                                            theAxis,
                                            theRise,
                                            aNegative.FirstPoint,
                                            aNegative.Lag);
  const auto aPositiveMap = [&](double theS, double theK) { return aLowMap(theS * theK, theS); };
  const auto aNegativeMap = [&](double theS, double theK) {
    return aHighMap(theS * theK, theAngle - theS);
  };
  const TopoDS_Edge aInitialPlaneEdge  = MakeMappedPlaneEdge(aPositivePlane,
                                                             theSector.FrontCap,
                                                             theSector.FrontCap,
                                                             aLowFace,
                                                             0.,
                                                             aPositive.Lag,
                                                             0.,
                                                             aLowRim,
                                                             aPositiveRim,
                                                             theTolerance,
                                                             aPositiveMap,
                                                             aProgress.Next());
  const TopoDS_Edge aTerminalPlaneEdge = MakeMappedPlaneEdge(aNegativePlane,
                                                             theSector.FrontCap,
                                                             aTerminalCap,
                                                             aHighFace,
                                                             0.,
                                                             -aNegative.Lag,
                                                             theAngle,
                                                             aHighRim,
                                                             aNegativeRim,
                                                             theTolerance,
                                                             aNegativeMap,
                                                             aProgress.Next());
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  RoundedCylinderFrontPatch aResult;
  aResult.SideStart     = aVertex(Point(aLow(Jet(anEvents->LowLimit))));
  aResult.SideEnd       = aVertex(BRep_Tool::Pnt(aResult.SideStart).Transformed(aPlacement));
  aResult.CylinderStart = aVertex(Point(aHigh(Jet(anEvents->HighLimit))));
  aResult.CylinderEnd   = aVertex(BRep_Tool::Pnt(aResult.CylinderStart).Transformed(aPlacement));
  const auto aIso       = [&](const occ::handle<Geom_BSplineSurface>& theRibbon,
                              const TopoDS_Face&                      theFace,
                              bool                                    isU,
                              double                                  theFixed,
                              double                                  theFrom,
                              double                                  theTo,
                              const TopoDS_Vertex&                    theFromVertex,
                              const TopoDS_Vertex&                    theToVertex) {
    return FiniteTopology::MakeIsoEdge(theRibbon,
                                       theFace,
                                       isU,
                                       theFixed,
                                       theFrom,
                                       theTo,
                                       theFromVertex,
                                       theToVertex,
                                       theTolerance);
  };
  const TopoDS_Edge aLowInitial =
    aIso(aLowRibbon, aLowFace, false, 0., 0., 1., aResult.SideStart, aLowRim);
  const TopoDS_Edge aLowTerminal =
    aIso(aLowRibbon, aLowFace, false, theAngle, 0., aLowJoinU, aResult.SideEnd, aJoinEnd);
  const TopoDS_Edge aHighInitial =
    aIso(aHighRibbon, aHighFace, false, 0., 0., aHighJoinU, aResult.CylinderStart, aJoinStart);
  const TopoDS_Edge aHighTerminal =
    aIso(aHighRibbon, aHighFace, false, theAngle, 0., 1., aResult.CylinderEnd, aHighRim);
  aResult.SideJoin =
    aIso(aLowRibbon, aLowFace, true, 0., 0., theAngle, aResult.SideStart, aResult.SideEnd);
  aResult.CylinderJoin = aIso(aHighRibbon,
                              aHighFace,
                              true,
                              0.,
                              0.,
                              theAngle,
                              aResult.CylinderStart,
                              aResult.CylinderEnd);
  const auto aReverse = [](const TopoDS_Edge& theEdge) { return TopoDS::Edge(theEdge.Reversed()); };
  const TopoDS_Wire aLowWire  = FiniteTopology::MakeClosedWire({aLowInitial,
                                                                aInitialPlaneEdge,
                                                                aPositiveEdge,
                                                                aShared,
                                                                aReverse(aLowTerminal),
                                                                aReverse(aResult.SideJoin)});
  const TopoDS_Wire aHighWire = FiniteTopology::MakeClosedWire({aHighInitial,
                                                                aShared,
                                                                aNegativeEdge,
                                                                aReverse(aTerminalPlaneEdge),
                                                                aReverse(aHighTerminal),
                                                                aReverse(aResult.CylinderJoin)});
  aResult.LowRibbon           = BRepBuilderAPI_MakeFace(aLowRibbon, aLowWire, true).Face();
  aResult.HighRibbon          = BRepBuilderAPI_MakeFace(aHighRibbon, aHighWire, true).Face();
  if (!BRepCheck_Analyzer(aResult.LowRibbon).IsValid()
      || !BRepCheck_Analyzer(aResult.HighRibbon).IsValid())
  {
    throw Standard_ConstructionError("Invalid rounded cylinder front ribbon wires");
  }
  const auto& aDomain = theSector.FrontDomain;
  const auto  aUV     = [&](const TopoDS_Vertex& theVertex, bool isTerminal) {
    return TorusParametersInRectangle(isTerminal ? aMoved : aSource,
                                      aDomain,
                                      BRep_Tool::Pnt(theVertex));
  };
  const auto aTorusIso = [&](bool                 isTerminal,
                             bool                 isU,
                             double               theFixed,
                             const TopoDS_Vertex& theFirst,
                             const TopoDS_Vertex& theLast) {
    const gp_Pnt2d aFirst = aUV(theFirst, isTerminal), aLast = aUV(theLast, isTerminal);
    return FiniteTopology::MakeTorusIso(isTerminal ? aMoved : aSource,
                                        isU,
                                        theFixed,
                                        isU ? aFirst.Y() : aFirst.X(),
                                        isU ? aLast.Y() : aLast.X(),
                                        theFirst,
                                        theLast);
  };
  const BRepAdaptor_Surface aSourceSupport(theSector.FrontTorus), aMovedSupport(aTerminalTorus);
  aResult.InitialLowCylinder   = aVertex(aSourceSupport.Value(aDomain.U0, aDomain.V0));
  aResult.TerminalHighCylinder = aVertex(aMovedSupport.Value(aDomain.U1, aDomain.V0));
  aResult.TerminalLowRim       = aVertex(aMovedSupport.Value(aDomain.U0, aDomain.V1));
  aResult.TerminalHighRim      = aVertex(aMovedSupport.Value(aDomain.U1, aDomain.V1));
  aResult.TerminalCenter       = aVertex(theSector.Front.Center.Transformed(aPlacement));
  aResult.InitialCylinderArc =
    aTorusIso(false, false, aDomain.V0, aResult.CylinderStart, aResult.InitialLowCylinder);
  aResult.InitialSideArc =
    aTorusIso(false, true, aDomain.U0, aResult.InitialLowCylinder, aResult.SideStart);
  aResult.TerminalCylinderArc =
    aTorusIso(true, false, aDomain.V0, aResult.TerminalHighCylinder, aResult.CylinderEnd);
  aResult.TerminalLowSideArc =
    aTorusIso(true, true, aDomain.U0, aResult.TerminalLowRim, aResult.SideEnd);
  aResult.TerminalHighSideArc =
    aTorusIso(true, true, aDomain.U1, aResult.TerminalHighRim, aResult.TerminalHighCylinder);
  const TopoDS_Edge aInitialRimArc = aTorusIso(false, false, aDomain.V1, aPositiveRim, aLowRim);
  const TopoDS_Edge aTerminalLowRimArc =
    aTorusIso(true, false, aDomain.V1, aNegativeRim, aResult.TerminalLowRim);
  const TopoDS_Edge aTerminalHighRimArc =
    aTorusIso(true, false, aDomain.V1, aHighRim, aResult.TerminalHighRim);
  aResult.TerminalLowRadial =
    BRepBuilderAPI_MakeEdge(aResult.TerminalLowRim, aResult.TerminalCenter).Edge();
  aResult.TerminalHighRadial =
    BRepBuilderAPI_MakeEdge(aResult.TerminalCenter, aResult.TerminalHighRim).Edge();
  aResult.InitialCap =
    BRepBuilderAPI_MakeFace(aCapPlane,
                            FiniteTopology::MakeClosedWire({aInitialPlaneEdge, aInitialRimArc}),
                            true)
      .Face();
  aResult.TerminalCap =
    BRepBuilderAPI_MakeFace(BRepAdaptor_Surface(aTerminalCap).Plane(),
                            FiniteTopology::MakeClosedWire({aTerminalPlaneEdge,
                                                            aTerminalLowRimArc,
                                                            aResult.TerminalLowRadial,
                                                            aResult.TerminalHighRadial,
                                                            aReverse(aTerminalHighRimArc)}),
                            true)
      .Face();
  Message_ProgressScope aSkinProgress(aProgress.Next(), "Attach front skin boundaries", 12);
  for (const TopoDS_Edge& anEdge : {aLowInitial,
                                    aHighInitial,
                                    aResult.InitialCylinderArc,
                                    aResult.InitialSideArc,
                                    aInitialRimArc})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge,
                                              theSector.FrontTorus,
                                              theTolerance,
                                              aSkinProgress.Next()))
    {
      return std::nullopt;
    }
  }
  for (const TopoDS_Edge& anEdge : {aLowTerminal,
                                    aHighTerminal,
                                    aResult.TerminalCylinderArc,
                                    aResult.TerminalLowSideArc,
                                    aResult.TerminalHighSideArc,
                                    aTerminalLowRimArc,
                                    aTerminalHighRimArc})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge,
                                              aTerminalTorus,
                                              theTolerance,
                                              aSkinProgress.Next()))
    {
      return std::nullopt;
    }
  }
  aResult.InitialTorus =
    FiniteTopology::MakeSkin(theSector.FrontTorus,
                             FiniteTopology::MakeClosedWire({aReverse(aResult.InitialSideArc),
                                                             aReverse(aResult.InitialCylinderArc),
                                                             aHighInitial,
                                                             aReverse(aPositiveEdge),
                                                             aInitialRimArc,
                                                             aReverse(aLowInitial)}),
                             theTolerance);
  aResult.TerminalLowTorus = FiniteTopology::MakeSkin(
    aTerminalTorus,
    FiniteTopology::MakeClosedWire(
      {aLowTerminal, aNegativeEdge, aTerminalLowRimArc, aResult.TerminalLowSideArc}),
    theTolerance);
  aResult.TerminalHighTorus =
    FiniteTopology::MakeSkin(aTerminalTorus,
                             FiniteTopology::MakeClosedWire({aReverse(aResult.TerminalCylinderArc),
                                                             aReverse(aResult.TerminalHighSideArc),
                                                             aReverse(aTerminalHighRimArc),
                                                             aReverse(aHighTerminal)}),
                             theTolerance);
  aResult.InitialTorus.Orientation(theSector.FrontTorus.Orientation());
  aResult.TerminalLowTorus.Orientation(aTerminalTorus.Orientation());
  aResult.TerminalHighTorus.Orientation(aTerminalTorus.Orientation());
  aResult.InitialCap.Orientation(theSector.FrontCap.Orientation());
  aResult.TerminalCap.Orientation(aTerminalCap.Orientation());
  if (FiniteTopology::EdgeUse(aResult.LowRibbon, aLowInitial)
      == FiniteTopology::EdgeUse(aResult.InitialTorus, aLowInitial))
  {
    aResult.LowRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(aResult.HighRibbon, aHighInitial)
      == FiniteTopology::EdgeUse(aResult.InitialTorus, aHighInitial))
  {
    aResult.HighRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(aResult.LowRibbon, aShared)
      == FiniteTopology::EdgeUse(aResult.HighRibbon, aShared))
  {
    throw Standard_ConstructionError("Front fillet ribbons have inconsistent orientation");
  }
  int anIndex = 0;
  for (const TopoDS_Face& aFace : {aResult.InitialCap,
                                   aResult.TerminalCap,
                                   aResult.InitialTorus,
                                   aResult.TerminalLowTorus,
                                   aResult.TerminalHighTorus})
  {
    if (!BRepCheck_Analyzer(aFace).IsValid())
    {
      char aMessage[128];
      std::snprintf(aMessage,
                    sizeof(aMessage),
                    "Invalid rounded cylinder front endpoint skin %d",
                    anIndex);
      throw Standard_ConstructionError(aMessage);
    }
    ++anIndex;
  }
  return theRange.UserBreak() ? std::nullopt : std::optional<RoundedCylinderFrontPatch>(aResult);
}

struct RoundedCylinderBackPatch
{
  TopoDS_Face   LongRibbon, ShortRibbon, ChordRibbon, InitialCap, TerminalCap;
  TopoDS_Face   InitialLowTorus, InitialHighTorus, TerminalTorus;
  TopoDS_Edge   SideJoin, CylinderJoin, InitialCylinderArc, TerminalCylinderArc;
  TopoDS_Edge   InitialLowSideArc, InitialHighSideArc, TerminalHighSideArc;
  TopoDS_Edge   InitialLowRadial, InitialHighRadial;
  TopoDS_Vertex SideStart, SideEnd, CylinderStart, CylinderEnd;
  TopoDS_Vertex InitialLowCylinder, TerminalHighCylinder, InitialHighRim, InitialLowRim,
    InitialCenter;
};

//! Assemble the outer back fillet, short side fillet and folded back chord.
inline std::optional<RoundedCylinderBackPatch> BuildRoundedCylinderBackPatch(
  const RoundedCylinderSector& theSector,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  using SharpPlaneTrim::BackTorusGenerator;
  using SharpPlaneTrim::MakeGeneratorTorusEdge;
  using SharpPlaneTrim::MakeMappedPlaneEdge;
  using SharpPlaneTrim::ScaledRimPlaneBranch;
  using SharpPlaneTrim::TorusGeneratorRecontact;
  using TorusPlaneTrim::Jet;
  using TorusPlaneTrim::Point;
  using TorusPlaneTrim::ToVector;
  using TorusPlaneTrim::Vector;
  Message_ProgressScope aProgress(theRange, "Trim rounded cylinder back", 10);
  const auto            anEvents = FindRoundedCylinderBackEvents(theSector,
                                                                 theAxis,
                                                                 theRise,
                                                                 theAngle,
                                                                 theTolerance,
                                                                 aProgress.Next());
  if (!anEvents || !aProgress.More())
  {
    return std::nullopt;
  }
  const auto&    aJoin           = anEvents->Join;
  const auto&    aRim            = anEvents->Rim;
  const gp_Torus aSource         = BRepAdaptor_Surface(theSector.BackTorus).Torus();
  gp_Torus       aGeneratorTorus = aSource;
  aGeneratorTorus.SetAxis(gp_Ax1(aSource.Location(), theSector.Spindle.Direction()));
  const BackTorusGenerator aLongGenerator(aGeneratorTorus, theAxis, theRise, anEvents->LongHigh);
  const BackTorusGenerator aShortGenerator(aGeneratorTorus, theAxis, theRise, !anEvents->LongHigh);
  const auto               aLong  = [&](const Jet& theD) { return aLongGenerator.Evaluate(theD); };
  const auto               aShort = [&](const Jet& theD) { return aShortGenerator.Evaluate(theD); };
  const auto               aLongMap = [&](double theD, double theT) {
    return gp_Pnt2d(2. * std::asin(std::sqrt(theD / anEvents->LongLimit)) / std::acos(-1.), theT);
  };
  const double      aLongU = aLongMap(aJoin.First, 0.).X();
  const TopoDS_Edge aChord =
    BRepBuilderAPI_MakeEdge(anEvents->ChordStart, anEvents->ChordEnd).Edge();
  double     aChordFirst, aChordLast;
  const auto aLineCurve = BRep_Tool::Curve(aChord, aChordFirst, aChordLast);
  const occ::handle<Geom_TrimmedCurve> aChordCurve =
    new Geom_TrimmedCurve(aLineCurve, aChordFirst, aChordLast);
  const auto aChordMap = [&](double theFraction, double theT) {
    return gp_Pnt2d(aChordFirst + (aChordLast - aChordFirst) * theFraction, theT);
  };
  const double aChordJoinU = aChordMap(aJoin.Second, 0.).X();
  const double aFoldU      = aChordMap(anEvents->Fold, 0.).X();
  const auto   aCurves     = FitRevolvedGenerators(theSector.BackTorus,
                                                   ContactVelocity::Screw(theAxis, theRise),
                                                   0.05 * theTolerance,
                                                   513,
                                                   aProgress.Next());
  if (!aProgress.More())
  {
    return std::nullopt;
  }
  occ::handle<Geom_BSplineCurve> aLongCurve, aShortCurve;
  for (const auto& aCurve : aCurves)
  {
    if (aCurve->Value(0.).Distance(anEvents->ChordEnd) < 0.2 * theTolerance)
    {
      aLongCurve = aCurve;
    }
    if (aCurve->Value(0.).Distance(anEvents->ChordStart) < 0.2 * theTolerance)
    {
      aShortCurve = aCurve;
    }
  }
  if (aLongCurve.IsNull() || aShortCurve.IsNull() || aLongCurve == aShortCurve
      || aCurves.size() != 2)
  {
    throw Standard_ConstructionError("Missing distinct rounded cylinder back generators");
  }
  const auto aLongRibbon  = FitScrewContactRibbon(aLongCurve,
                                                  theAxis,
                                                  theRise,
                                                  theAngle,
                                                  0.05 * theTolerance,
                                                  aProgress.Next());
  const auto aShortRibbon = FitScrewContactRibbon(aShortCurve,
                                                  theAxis,
                                                  theRise,
                                                  theAngle,
                                                  0.05 * theTolerance,
                                                  aProgress.Next());
  const auto aChordRibbon = FitScrewContactRibbon(aChordCurve,
                                                  theAxis,
                                                  theRise,
                                                  theAngle,
                                                  0.05 * theTolerance,
                                                  aProgress.Next());
  if (!aProgress.More())
  {
    return std::nullopt;
  }
  if (aLongRibbon.IsNull() || aShortRibbon.IsNull() || aChordRibbon.IsNull())
  {
    throw Standard_ConstructionError("Could not fit rounded cylinder back ribbons");
  }
  const TopoDS_Face aLongFace = BRepBuilderAPI_MakeFace(aLongRibbon, Precision::Confusion()).Face();
  const TopoDS_Face aShortFace =
    BRepBuilderAPI_MakeFace(aShortRibbon, Precision::Confusion()).Face();
  const TopoDS_Face aChordFace =
    BRepBuilderAPI_MakeFace(aChordRibbon, Precision::Confusion()).Face();
  const TopoDS_Edge aShared = MakeScrewContactJoinEdge(aLongFace,
                                                       aLongU,
                                                       {0., theAngle},
                                                       aChordFace,
                                                       aChordJoinU,
                                                       {0., theAngle},
                                                       aJoin.FirstPoint,
                                                       theAxis,
                                                       theRise,
                                                       aJoin.Lag,
                                                       theTolerance,
                                                       aProgress.Next());
  if (aShared.IsNull() || !aProgress.More())
  {
    return std::nullopt;
  }
  TopoDS_Vertex aJoinStart, aJoinEnd;
  TopExp::Vertices(aShared, aJoinStart, aJoinEnd, true);
  gp_Trsf aPlacement;
  aPlacement.SetRotation(theAxis, theAngle);
  aPlacement.SetTranslationPart(gp_Vec(aPlacement.TranslationPart())
                                + (theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const TopoDS_Face aTerminalTorus =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.BackTorus, aPlacement, false).Shape());
  const TopoDS_Face aTerminalCap =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.BackCap, aPlacement, false).Shape());
  const gp_Torus aMoved    = BRepAdaptor_Surface(aTerminalTorus).Torus();
  const gp_Pln   aCapPlane = BRepAdaptor_Surface(theSector.BackCap).Plane();
  const auto     aVertex   = [](const gp_Pnt& thePoint) {
    return BRepBuilderAPI_MakeVertex(thePoint).Vertex();
  };
  const TopoDS_Vertex aBuriedRim     = aVertex(anEvents->ChordEnd);
  const TopoDS_Vertex anExposedRim   = aVertex(anEvents->ChordStart);
  const TopoDS_Vertex anExposedEnd   = aVertex(anEvents->ChordStart.Transformed(aPlacement));
  const TopoDS_Vertex aRimEnd        = aVertex(aRim.SecondPoint.Transformed(aPlacement));
  const TopoDS_Vertex aFoldEnd       = aVertex(aChordCurve->Value(aFoldU).Transformed(aPlacement));
  const Vector        aLineOrigin    = ToVector(gp_Vec(gp::Origin(), anEvents->ChordStart));
  const Vector        aLineDirection = ToVector(gp_Vec(anEvents->ChordStart, anEvents->ChordEnd));
  const auto          aLine          = [&](const Jet& theFraction) {
    return aLineOrigin + theFraction * aLineDirection;
  };
  const TorusGeneratorRecontact aChordBranch(aLine, aSource, theAxis, theRise);
  const double                  aMargin = aRim.First - aJoin.Second;
  const TopoDS_Edge             aTorusEdge =
    MakeGeneratorTorusEdge(aChordBranch,
                           {-aJoin.Lag, aRim.Lag},
                           {aJoin.Second - aMargin, aRim.First + aMargin},
                           theSector.BackTorus,
                           aTerminalTorus,
                           aChordFace,
                           theAxis,
                           theRise,
                           theAngle,
                           aJoinEnd,
                           aRimEnd,
                           theTolerance,
                           aChordMap,
                           aProgress.Next());
  const ScaledRimPlaneBranch aPlaneBranch(aSource,
                                          aCapPlane,
                                          theAxis,
                                          theRise,
                                          aJoin.FirstPoint,
                                          aJoin.Lag);
  const auto aPlaneMap = [&](double theS, double theK) { return aLongMap(theS * theK, theS); };
  const TopoDS_Edge anInitialPlaneEdge = MakeMappedPlaneEdge(aPlaneBranch,
                                                             theSector.BackCap,
                                                             theSector.BackCap,
                                                             aLongFace,
                                                             0.,
                                                             aJoin.Lag,
                                                             0.,
                                                             aBuriedRim,
                                                             aJoinStart,
                                                             theTolerance,
                                                             aPlaneMap,
                                                             aProgress.Next());
  const TopoDS_Edge aTerminalPlaneEdge = MakePlanarRecontactEdge(aChord,
                                                                 aChordFace,
                                                                 aTerminalCap,
                                                                 theAxis,
                                                                 theRise,
                                                                 theAngle,
                                                                 {aRim.Lag, 0.},
                                                                 theTolerance,
                                                                 aProgress.Next(),
                                                                 aRimEnd,
                                                                 aFoldEnd);
  if (!aProgress.More())
  {
    return std::nullopt;
  }
  RoundedCylinderBackPatch aResult;
  aResult.CylinderStart = aVertex(Point(aLong(Jet(anEvents->LongLimit))));
  aResult.CylinderEnd   = aVertex(BRep_Tool::Pnt(aResult.CylinderStart).Transformed(aPlacement));
  aResult.SideStart     = aVertex(Point(aShort(Jet(anEvents->ShortLimit))));
  aResult.SideEnd       = aVertex(BRep_Tool::Pnt(aResult.SideStart).Transformed(aPlacement));
  const auto aIso       = [&](const occ::handle<Geom_BSplineSurface>& theRibbon,
                              const TopoDS_Face&                      theFace,
                              bool                                    isU,
                              double                                  theFixed,
                              double                                  theFrom,
                              double                                  theTo,
                              const TopoDS_Vertex&                    theFromVertex,
                              const TopoDS_Vertex&                    theToVertex) {
    return FiniteTopology::MakeIsoEdge(theRibbon,
                                       theFace,
                                       isU,
                                       theFixed,
                                       theFrom,
                                       theTo,
                                       theFromVertex,
                                       theToVertex,
                                       theTolerance);
  };
  const TopoDS_Edge aLongInitial =
    aIso(aLongRibbon, aLongFace, false, 0., 1., 0., aResult.CylinderStart, aBuriedRim);
  const TopoDS_Edge aLongTerminal =
    aIso(aLongRibbon, aLongFace, false, theAngle, 1., aLongU, aResult.CylinderEnd, aJoinEnd);
  const TopoDS_Edge aShortInitial =
    aIso(aShortRibbon, aShortFace, false, 0., 1., 0., aResult.SideStart, anExposedRim);
  const TopoDS_Edge aShortTerminal =
    aIso(aShortRibbon, aShortFace, false, theAngle, 1., 0., aResult.SideEnd, anExposedEnd);
  const TopoDS_Edge aChordInitial =
    aIso(aChordRibbon, aChordFace, false, 0., aChordFirst, aChordJoinU, anExposedRim, aJoinStart);
  const TopoDS_Edge aChordTerminal =
    aIso(aChordRibbon, aChordFace, false, theAngle, aChordFirst, aFoldU, anExposedEnd, aFoldEnd);
  const TopoDS_Edge aChordRimJoin =
    aIso(aShortRibbon, aShortFace, true, 0., 0., theAngle, anExposedRim, anExposedEnd);
  FiniteTopology::AttachIso(aChordRimJoin,
                            aChordFace,
                            gp_Pnt2d(aChordFirst, 0.),
                            gp_Pnt2d(aChordFirst, theAngle),
                            theTolerance);
  aResult.SideJoin =
    aIso(aShortRibbon, aShortFace, true, 1., 0., theAngle, aResult.SideStart, aResult.SideEnd);
  aResult.CylinderJoin = aIso(aLongRibbon,
                              aLongFace,
                              true,
                              1.,
                              0.,
                              theAngle,
                              aResult.CylinderStart,
                              aResult.CylinderEnd);
  const auto aReverse = [](const TopoDS_Edge& theEdge) { return TopoDS::Edge(theEdge.Reversed()); };
  aResult.LongRibbon =
    BRepBuilderAPI_MakeFace(aLongRibbon,
                            FiniteTopology::MakeClosedWire({aLongInitial,
                                                            anInitialPlaneEdge,
                                                            aShared,
                                                            aReverse(aLongTerminal),
                                                            aReverse(aResult.CylinderJoin)}),
                            true)
      .Face();
  aResult.ShortRibbon =
    BRepBuilderAPI_MakeFace(
      aShortRibbon,
      FiniteTopology::MakeClosedWire(
        {aShortInitial, aChordRimJoin, aReverse(aShortTerminal), aReverse(aResult.SideJoin)}),
      true)
      .Face();
  aResult.ChordRibbon =
    BRepBuilderAPI_MakeFace(aChordRibbon,
                            FiniteTopology::MakeClosedWire({aChordInitial,
                                                            aShared,
                                                            aTorusEdge,
                                                            aTerminalPlaneEdge,
                                                            aReverse(aChordTerminal),
                                                            aReverse(aChordRimJoin)}),
                            true)
      .Face();
  const auto& aDomain = theSector.BackDomain;
  const auto  aUV     = [&](const TopoDS_Vertex& theVertex, bool isTerminal) {
    return TorusParametersInRectangle(isTerminal ? aMoved : aSource,
                                      aDomain,
                                      BRep_Tool::Pnt(theVertex));
  };
  const auto aTorusIso = [&](bool                 isTerminal,
                             bool                 isU,
                             double               theFixed,
                             const TopoDS_Vertex& theFirst,
                             const TopoDS_Vertex& theLast) {
    const gp_Pnt2d aFirst = aUV(theFirst, isTerminal), aLast = aUV(theLast, isTerminal);
    return FiniteTopology::MakeTorusIso(isTerminal ? aMoved : aSource,
                                        isU,
                                        theFixed,
                                        isU ? aFirst.Y() : aFirst.X(),
                                        isU ? aLast.Y() : aLast.X(),
                                        theFirst,
                                        theLast);
  };
  const BRepAdaptor_Surface aSourceSupport(theSector.BackTorus), aMovedSupport(aTerminalTorus);
  aResult.InitialLowCylinder   = aVertex(aSourceSupport.Value(aDomain.U0, aDomain.V1));
  aResult.TerminalHighCylinder = aVertex(aMovedSupport.Value(aDomain.U1, aDomain.V1));
  aResult.InitialLowRim        = aVertex(aSourceSupport.Value(aDomain.U0, aDomain.V0));
  aResult.InitialHighRim       = aVertex(aSourceSupport.Value(aDomain.U1, aDomain.V0));
  aResult.InitialCenter        = aVertex(theSector.Back.Center);
  aResult.InitialCylinderArc =
    aTorusIso(false, false, aDomain.V1, aResult.InitialLowCylinder, aResult.CylinderStart);
  aResult.TerminalCylinderArc =
    aTorusIso(true, false, aDomain.V1, aResult.CylinderEnd, aResult.TerminalHighCylinder);
  aResult.InitialLowSideArc =
    aTorusIso(false, true, aDomain.U0, aResult.InitialLowRim, aResult.InitialLowCylinder);
  aResult.InitialHighSideArc =
    aTorusIso(false, true, aDomain.U1, aResult.InitialHighRim, aResult.SideStart);
  aResult.TerminalHighSideArc =
    aTorusIso(true, true, aDomain.U1, aResult.TerminalHighCylinder, aResult.SideEnd);
  const TopoDS_Edge anInitialLowRimArc =
    aTorusIso(false, false, aDomain.V0, aResult.InitialLowRim, aBuriedRim);
  const TopoDS_Edge anInitialHighRimArc =
    aTorusIso(false, false, aDomain.V0, anExposedRim, aResult.InitialHighRim);
  const TopoDS_Edge aTerminalRimArc = aTorusIso(true, false, aDomain.V0, aRimEnd, anExposedEnd);
  aResult.InitialLowRadial =
    BRepBuilderAPI_MakeEdge(aResult.InitialCenter, aResult.InitialLowRim).Edge();
  aResult.InitialHighRadial =
    BRepBuilderAPI_MakeEdge(aResult.InitialHighRim, aResult.InitialCenter).Edge();
  aResult.InitialCap =
    BRepBuilderAPI_MakeFace(aCapPlane,
                            FiniteTopology::MakeClosedWire({aResult.InitialLowRadial,
                                                            anInitialLowRimArc,
                                                            anInitialPlaneEdge,
                                                            aReverse(aChordInitial),
                                                            anInitialHighRimArc,
                                                            aResult.InitialHighRadial}),
                            true)
      .Face();
  aResult.TerminalCap =
    BRepBuilderAPI_MakeFace(
      BRepAdaptor_Surface(aTerminalCap).Plane(),
      FiniteTopology::MakeClosedWire(
        {aTerminalPlaneEdge, aReverse(aChordTerminal), aReverse(aTerminalRimArc)}),
      true)
      .Face();
  Message_ProgressScope aSkinProgress(aProgress.Next(), "Attach back skin boundaries", 12);
  for (const TopoDS_Edge& anEdge : {aLongInitial,
                                    aShortInitial,
                                    aResult.InitialCylinderArc,
                                    aResult.InitialLowSideArc,
                                    aResult.InitialHighSideArc,
                                    anInitialLowRimArc,
                                    anInitialHighRimArc})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge,
                                              theSector.BackTorus,
                                              theTolerance,
                                              aSkinProgress.Next()))
    {
      return std::nullopt;
    }
  }
  for (const TopoDS_Edge& anEdge : {aLongTerminal,
                                    aShortTerminal,
                                    aResult.TerminalCylinderArc,
                                    aResult.TerminalHighSideArc,
                                    aTerminalRimArc})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge,
                                              aTerminalTorus,
                                              theTolerance,
                                              aSkinProgress.Next()))
    {
      return std::nullopt;
    }
  }
  aResult.InitialLowTorus =
    FiniteTopology::MakeSkin(theSector.BackTorus,
                             FiniteTopology::MakeClosedWire({aReverse(aLongInitial),
                                                             aReverse(aResult.InitialCylinderArc),
                                                             aReverse(aResult.InitialLowSideArc),
                                                             anInitialLowRimArc}),
                             theTolerance);
  aResult.InitialHighTorus =
    FiniteTopology::MakeSkin(theSector.BackTorus,
                             FiniteTopology::MakeClosedWire(
                               {aShortInitial, anInitialHighRimArc, aResult.InitialHighSideArc}),
                             theTolerance);
  aResult.TerminalTorus = FiniteTopology::MakeSkin(
    aTerminalTorus,
    FiniteTopology::MakeClosedWire({aLongTerminal,
                                    aTorusEdge,
                                    aTerminalRimArc,
                                    aReverse(aShortTerminal),
                                    aReverse(aResult.TerminalHighSideArc),
                                    aReverse(aResult.TerminalCylinderArc)}),
    theTolerance);
  aResult.InitialLowTorus.Orientation(theSector.BackTorus.Orientation());
  aResult.InitialHighTorus.Orientation(theSector.BackTorus.Orientation());
  aResult.TerminalTorus.Orientation(aTerminalTorus.Orientation());
  aResult.InitialCap.Orientation(theSector.BackCap.Orientation());
  aResult.TerminalCap.Orientation(aTerminalCap.Orientation());
  if (FiniteTopology::EdgeUse(aResult.LongRibbon, aLongInitial)
      == FiniteTopology::EdgeUse(aResult.InitialLowTorus, aLongInitial))
  {
    aResult.LongRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(aResult.ShortRibbon, aShortInitial)
      == FiniteTopology::EdgeUse(aResult.InitialHighTorus, aShortInitial))
  {
    aResult.ShortRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(aResult.ChordRibbon, aChordInitial)
      == FiniteTopology::EdgeUse(aResult.InitialCap, aChordInitial))
  {
    aResult.ChordRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(aResult.LongRibbon, aShared)
        == FiniteTopology::EdgeUse(aResult.ChordRibbon, aShared)
      || FiniteTopology::EdgeUse(aResult.ShortRibbon, aChordRimJoin)
           == FiniteTopology::EdgeUse(aResult.ChordRibbon, aChordRimJoin))
  {
    throw Standard_ConstructionError("Back fillet and chord ribbons have inconsistent orientation");
  }
  int anIndex = 0;
  for (const TopoDS_Face& aFace : {aResult.LongRibbon,
                                   aResult.ShortRibbon,
                                   aResult.ChordRibbon,
                                   aResult.InitialCap,
                                   aResult.TerminalCap,
                                   aResult.InitialLowTorus,
                                   aResult.InitialHighTorus,
                                   aResult.TerminalTorus})
  {
    if (!BRepCheck_Analyzer(aFace).IsValid())
    {
      char aMessage[128];
      std::snprintf(aMessage,
                    sizeof(aMessage),
                    "Invalid rounded cylinder back patch face %d",
                    anIndex);
      throw Standard_ConstructionError(aMessage);
    }
    ++anIndex;
  }
  return theRange.UserBreak() ? std::nullopt : std::optional<RoundedCylinderBackPatch>(aResult);
}

//! An entire sharp contact generator is visible over the finite motion. Use
//! both endpoint edges and existing seam trajectories without refitting them.
inline TopoDS_Face BuildCylinderSharpStrip(const TopoDS_Edge&           theInitial,
                                           const TopoDS_Edge&           theTerminal,
                                           TopoDS_Edge&                 theFirstJoin,
                                           TopoDS_Edge&                 theLastJoin,
                                           const gp_Ax1&                theAxis,
                                           double                       theRise,
                                           double                       theAngle,
                                           double                       theTolerance,
                                           const Message_ProgressRange& theRange = {})
{
  const TopoDS_Edge       anInitial = TopoDS::Edge(theInitial.Oriented(TopAbs_FORWARD));
  const TopoDS_Edge       aTerminal = TopoDS::Edge(theTerminal.Oriented(TopAbs_FORWARD));
  const BRepAdaptor_Curve aSource(anInitial), anEnd(aTerminal);
  const double            aFirst = aSource.FirstParameter(), aLast = aSource.LastParameter();
  const gp_Pnt aMovedFirst = aSource.Value(aFirst)
                               .Rotated(theAxis, theAngle)
                               .Translated((theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const bool   isTerminalForward =
    aMovedFirst.Distance(anEnd.Value(anEnd.FirstParameter())) < theTolerance;
  if (aMovedFirst.Distance(
        anEnd.Value(isTerminalForward ? anEnd.FirstParameter() : anEnd.LastParameter()))
      > theTolerance)
  {
    throw Standard_ConstructionError(
      "Sharp ribbon endpoint edge does not coincide with transported generator");
  }
  occ::handle<Geom_Curve> aGenerator;
  if (aSource.GetType() == GeomAbs_Circle)
  {
    aGenerator =
      SharpPlaneTrim::CircleGenerator(aSource.Circle(), aFirst, aLast).Fit(0.05 * theTolerance);
  }
  else if (aSource.GetType() == GeomAbs_Line)
  {
    double aLow, aHigh;
    aGenerator = new Geom_TrimmedCurve(BRep_Tool::Curve(anInitial, aLow, aHigh), aFirst, aLast);
  }
  else
  {
    throw Standard_ConstructionError("Unsupported rounded cylinder sharp contact generator");
  }
  const auto aRibbon =
    FitScrewContactRibbon(aGenerator, theAxis, theRise, theAngle, 0.05 * theTolerance, theRange);
  if (theRange.UserBreak())
  {
    return {};
  }
  if (aRibbon.IsNull())
  {
    throw Standard_ConstructionError("Could not fit rounded cylinder sharp contact ribbon");
  }
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aRibbon, Precision::Confusion()).Face();
  TopoDS_Vertex     aFirstStart, aLastStart, aFirstEnd, aLastEnd;
  TopExp::Vertices(anInitial, aFirstStart, aLastStart, true);
  TopExp::Vertices(aTerminal, aFirstEnd, aLastEnd, true);
  if (!isTerminalForward)
  {
    std::swap(aFirstEnd, aLastEnd);
  }
  FiniteTopology::AttachIso(anInitial,
                            aFace,
                            gp_Pnt2d(aFirst, 0.),
                            gp_Pnt2d(aLast, 0.),
                            theTolerance);
  FiniteTopology::AttachIso(aTerminal,
                            aFace,
                            gp_Pnt2d(isTerminalForward ? aFirst : aLast, theAngle),
                            gp_Pnt2d(isTerminalForward ? aLast : aFirst, theAngle),
                            theTolerance);
  const auto aJoin = [&](TopoDS_Edge&         theJoin,
                         double               theU,
                         const TopoDS_Vertex& theStart,
                         const TopoDS_Vertex& theEnd) {
    if (theJoin.IsNull())
    {
      theJoin = FiniteTopology::MakeIsoEdge(aRibbon,
                                            aFace,
                                            true,
                                            theU,
                                            0.,
                                            theAngle,
                                            theStart,
                                            theEnd,
                                            theTolerance);
    }
    else
    {
      TopoDS_Vertex aStart, anEndVertex;
      TopExp::Vertices(TopoDS::Edge(theJoin.Oriented(TopAbs_FORWARD)), aStart, anEndVertex, true);
      if (!aStart.IsSame(theStart) || !anEndVertex.IsSame(theEnd))
      {
        throw Standard_ConstructionError("Sharp ribbon seam has different endpoint vertices");
      }
      FiniteTopology::AttachIso(theJoin,
                                aFace,
                                gp_Pnt2d(theU, 0.),
                                gp_Pnt2d(theU, theAngle),
                                theTolerance);
    }
  };
  aJoin(theFirstJoin, aFirst, aFirstStart, aFirstEnd);
  aJoin(theLastJoin, aLast, aLastStart, aLastEnd);
  const TopoDS_Wire aWire = FiniteTopology::MakeClosedWire(
    {anInitial,
     theLastJoin,
     isTerminalForward ? TopoDS::Edge(aTerminal.Reversed()) : aTerminal,
     TopoDS::Edge(theFirstJoin.Reversed())});
  const TopoDS_Face aResult = BRepBuilderAPI_MakeFace(aRibbon, aWire, true).Face();
  if (!BRepCheck_Analyzer(aResult).IsValid())
  {
    throw Standard_ConstructionError("Invalid rounded cylinder sharp ribbon");
  }
  return aResult;
}

//! Complete the finite rounded cylindrical sector with its shared cylindrical,
//! radial, spindle and sharp fillet ribbons and two stationary radial skins.
inline TopoDS_Solid BuildRoundedCylinderEnvelope(const RoundedCylinderSector& theSector,
                                                 const gp_Ax1&                theAxis,
                                                 double                       theRise,
                                                 double                       theAngle,
                                                 double                       theTolerance,
                                                 const Message_ProgressRange& theRange = {})
{
  Message_ProgressScope aProgress(theRange, "Close rounded cylinder envelope", 10);
  const auto            aFront = BuildRoundedCylinderFrontPatch(theSector,
                                                                theAxis,
                                                                theRise,
                                                                theAngle,
                                                                theTolerance,
                                                                aProgress.Next());
  const auto            aBack  = BuildRoundedCylinderBackPatch(theSector,
                                                               theAxis,
                                                               theRise,
                                                               theAngle,
                                                               theTolerance,
                                                               aProgress.Next());
  if (!aFront || !aBack || !aProgress.More())
  {
    return {};
  }
  const auto aReverse = [](const TopoDS_Edge& theEdge) { return TopoDS::Edge(theEdge.Reversed()); };
  const auto anOrientAgainst =
    [](TopoDS_Face& theFace, const TopoDS_Face& theOther, const TopoDS_Edge& theEdge) {
      if (FiniteTopology::EdgeUse(theFace, theEdge) == FiniteTopology::EdgeUse(theOther, theEdge))
      {
        theFace.Reverse();
      }
    };
  gp_Trsf aPlacement;
  aPlacement.SetRotation(theAxis, theAngle);
  aPlacement.SetTranslationPart(gp_Vec(aPlacement.TranslationPart())
                                + (theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const auto aVertex = [](const gp_Pnt& thePoint) {
    return BRepBuilderAPI_MakeVertex(thePoint).Vertex();
  };
  const auto aLine = [](const TopoDS_Vertex& theFirst, const TopoDS_Vertex& theLast) {
    return BRepBuilderAPI_MakeEdge(theFirst, theLast).Edge();
  };
  const TopoDS_Face aMovedCylinder =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.Cylinder, aPlacement, false).Shape());
  const auto aCylCurves = FitRevolvedGenerators(theSector.Cylinder,
                                                ContactVelocity::Screw(theAxis, theRise),
                                                0.05 * theTolerance,
                                                513,
                                                aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  if (aCylCurves.size() != 1
      || aCylCurves.front()->Value(0.).Distance(BRep_Tool::Pnt(aBack->CylinderStart))
           > 0.2 * theTolerance
      || aCylCurves.front()->Value(1.).Distance(BRep_Tool::Pnt(aFront->CylinderStart))
           > 0.2 * theTolerance)
  {
    throw Standard_ConstructionError("Cylinder contact generator does not connect both fillets");
  }
  const auto aRibbon = FitScrewContactRibbon(aCylCurves.front(),
                                             theAxis,
                                             theRise,
                                             theAngle,
                                             0.05 * theTolerance,
                                             aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  if (aRibbon.IsNull())
  {
    throw Standard_ConstructionError("Could not fit rounded cylinder contact ribbon");
  }
  const TopoDS_Face aCylinderSupport =
    BRepBuilderAPI_MakeFace(aRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(aBack->CylinderJoin,
                            aCylinderSupport,
                            gp_Pnt2d(0., 0.),
                            gp_Pnt2d(0., theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aFront->CylinderJoin,
                            aCylinderSupport,
                            gp_Pnt2d(1., 0.),
                            gp_Pnt2d(1., theAngle),
                            theTolerance);
  const TopoDS_Edge aCylinderInitial  = FiniteTopology::MakeIsoEdge(aRibbon,
                                                                    aCylinderSupport,
                                                                    false,
                                                                    0.,
                                                                    0.,
                                                                    1.,
                                                                    aBack->CylinderStart,
                                                                    aFront->CylinderStart,
                                                                    theTolerance);
  const TopoDS_Edge aCylinderTerminal = FiniteTopology::MakeIsoEdge(aRibbon,
                                                                    aCylinderSupport,
                                                                    false,
                                                                    theAngle,
                                                                    0.,
                                                                    1.,
                                                                    aBack->CylinderEnd,
                                                                    aFront->CylinderEnd,
                                                                    theTolerance);
  TopoDS_Face       aCylinderRibbon =
    BRepBuilderAPI_MakeFace(aRibbon,
                            FiniteTopology::MakeClosedWire({aCylinderInitial,
                                                            aFront->CylinderJoin,
                                                            aReverse(aCylinderTerminal),
                                                            aReverse(aBack->CylinderJoin)}),
                            true)
      .Face();
  anOrientAgainst(aCylinderRibbon, aFront->HighRibbon, aFront->CylinderJoin);
  const TopoDS_Edge aLowCylinderSide = aLine(aFront->InitialLowCylinder, aBack->InitialLowCylinder);
  const TopoDS_Edge aHighCylinderSide =
    aLine(aBack->TerminalHighCylinder, aFront->TerminalHighCylinder);
  for (const TopoDS_Edge& anEdge :
       {aBack->InitialCylinderArc, aCylinderInitial, aFront->InitialCylinderArc, aLowCylinderSide})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge, theSector.Cylinder, theTolerance, theRange))
    {
      return {};
    }
  }
  for (const TopoDS_Edge& anEdge : {aBack->TerminalCylinderArc,
                                    aHighCylinderSide,
                                    aFront->TerminalCylinderArc,
                                    aCylinderTerminal})
  {
    if (!TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aMovedCylinder, theTolerance, theRange))
    {
      return {};
    }
  }
  TopoDS_Face anInitialCylinder = FiniteTopology::MakeSkin(
    theSector.Cylinder,
    FiniteTopology::MakeClosedWire(
      {aBack->InitialCylinderArc, aCylinderInitial, aFront->InitialCylinderArc, aLowCylinderSide}),
    theTolerance);
  TopoDS_Face aTerminalCylinder =
    FiniteTopology::MakeSkin(aMovedCylinder,
                             FiniteTopology::MakeClosedWire({aBack->TerminalCylinderArc,
                                                             aHighCylinderSide,
                                                             aFront->TerminalCylinderArc,
                                                             aReverse(aCylinderTerminal)}),
                             theTolerance);
  anInitialCylinder.Orientation(theSector.Cylinder.Orientation());
  aTerminalCylinder.Orientation(aMovedCylinder.Orientation());
  const gp_Torus aFrontTorus  = BRepAdaptor_Surface(theSector.FrontTorus).Torus();
  const gp_Torus aBackTorus   = BRepAdaptor_Surface(theSector.BackTorus).Torus();
  const gp_Torus aBackMoved   = aBackTorus.Rotated(theAxis, theAngle)
                                  .Translated((theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const auto&    aFrontDomain = theSector.FrontDomain;
  const auto&    aBackDomain  = theSector.BackDomain;
  const TopoDS_Vertex aFrontRimStart =
    aVertex(BRep_Tool::Pnt(aFront->TerminalLowRim).Transformed(aPlacement.Inverted()));
  const TopoDS_Vertex aFrontCenterStart = aVertex(theSector.Front.Center);
  const TopoDS_Vertex aBackRimEnd =
    aVertex(BRep_Tool::Pnt(aBack->InitialHighRim).Transformed(aPlacement));
  const TopoDS_Vertex aBackCenterEnd = aVertex(theSector.Back.Center.Transformed(aPlacement));
  const double        aFrontSideV =
    TorusParametersInRectangle(aFrontTorus, aFrontDomain, BRep_Tool::Pnt(aFront->SideStart)).Y();
  const double aBackSideV =
    TorusParametersInRectangle(aBackMoved, aBackDomain, BRep_Tool::Pnt(aBack->SideEnd)).Y();
  const TopoDS_Edge aFrontSharpInitial = FiniteTopology::MakeTorusIso(aFrontTorus,
                                                                      true,
                                                                      aFrontDomain.U0,
                                                                      aFrontDomain.V1,
                                                                      aFrontSideV,
                                                                      aFrontRimStart,
                                                                      aFront->SideStart);
  const TopoDS_Edge aBackSharpTerminal = FiniteTopology::MakeTorusIso(aBackMoved,
                                                                      true,
                                                                      aBackDomain.U1,
                                                                      aBackDomain.V0,
                                                                      aBackSideV,
                                                                      aBackRimEnd,
                                                                      aBack->SideEnd);
  TopoDS_Edge       aFrontSideJoin = aFront->SideJoin, aBackSideJoin = aBack->SideJoin;
  TopoDS_Edge       aFrontRimJoin, aBackRimJoin, aFrontCenterJoin, aBackCenterJoin;
  TopoDS_Face       aFrontFilletRibbon = BuildCylinderSharpStrip(aFrontSharpInitial,
                                                                 aFront->TerminalLowSideArc,
                                                                 aFrontSideJoin,
                                                                 aFrontRimJoin,
                                                                 theAxis,
                                                                 theRise,
                                                                 theAngle,
                                                                 theTolerance,
                                                                 aProgress.Next());
  TopoDS_Face       aBackFilletRibbon  = BuildCylinderSharpStrip(aBack->InitialHighSideArc,
                                                                 aBackSharpTerminal,
                                                                 aBackRimJoin,
                                                                 aBackSideJoin,
                                                                 theAxis,
                                                                 theRise,
                                                                 theAngle,
                                                                 theTolerance,
                                                                 aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  anOrientAgainst(aFrontFilletRibbon, aFront->LowRibbon, aFrontSideJoin);
  anOrientAgainst(aBackFilletRibbon, aBack->ShortRibbon, aBackSideJoin);
  const TopoDS_Edge aFrontInitialRadial = aLine(aFrontCenterStart, aFrontRimStart);
  const TopoDS_Edge aBackTerminalRadial = aLine(aBackRimEnd, aBackCenterEnd);
  TopoDS_Face       aFrontRadialRibbon  = BuildCylinderSharpStrip(aFrontInitialRadial,
                                                                  aFront->TerminalLowRadial,
                                                                  aFrontCenterJoin,
                                                                  aFrontRimJoin,
                                                                  theAxis,
                                                                  theRise,
                                                                  theAngle,
                                                                  theTolerance,
                                                                  aProgress.Next());
  TopoDS_Face       aBackRadialRibbon   = BuildCylinderSharpStrip(aBack->InitialHighRadial,
                                                                  aBackTerminalRadial,
                                                                  aBackRimJoin,
                                                                  aBackCenterJoin,
                                                                  theAxis,
                                                                  theRise,
                                                                  theAngle,
                                                                  theTolerance,
                                                                  aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  anOrientAgainst(aFrontRadialRibbon, aFrontFilletRibbon, aFrontRimJoin);
  anOrientAgainst(aBackRadialRibbon, aBackFilletRibbon, aBackRimJoin);
  const TopoDS_Edge aInitialSpindle  = aLine(aBack->InitialCenter, aFrontCenterStart);
  const TopoDS_Edge aTerminalSpindle = aLine(aBackCenterEnd, aFront->TerminalCenter);
  TopoDS_Face       aSpindleRibbon   = BuildCylinderSharpStrip(aInitialSpindle,
                                                               aTerminalSpindle,
                                                               aBackCenterJoin,
                                                               aFrontCenterJoin,
                                                               theAxis,
                                                               theRise,
                                                               theAngle,
                                                               theTolerance,
                                                               aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  anOrientAgainst(aSpindleRibbon, aFrontRadialRibbon, aFrontCenterJoin);
  const TopoDS_Face aHighMoved =
    TopoDS::Face(BRepBuilderAPI_Transform(theSector.HighSide, aPlacement, false).Shape());
  TopoDS_Face aLowSkin =
    BRepBuilderAPI_MakeFace(BRepAdaptor_Surface(theSector.LowSide).Plane(),
                            FiniteTopology::MakeClosedWire({aBack->InitialLowRadial,
                                                            aBack->InitialLowSideArc,
                                                            aReverse(aLowCylinderSide),
                                                            aFront->InitialSideArc,
                                                            aReverse(aFrontSharpInitial),
                                                            aReverse(aFrontInitialRadial),
                                                            aReverse(aInitialSpindle)}),
                            true)
      .Face();
  TopoDS_Face aHighSkin =
    BRepBuilderAPI_MakeFace(BRepAdaptor_Surface(aHighMoved).Plane(),
                            FiniteTopology::MakeClosedWire({aTerminalSpindle,
                                                            aFront->TerminalHighRadial,
                                                            aFront->TerminalHighSideArc,
                                                            aReverse(aHighCylinderSide),
                                                            aBack->TerminalHighSideArc,
                                                            aReverse(aBackSharpTerminal),
                                                            aBackTerminalRadial}),
                            true)
      .Face();
  anOrientAgainst(aLowSkin, anInitialCylinder, aLowCylinderSide);
  anOrientAgainst(aHighSkin, aTerminalCylinder, aHighCylinderSide);
  if (theRange.UserBreak())
  {
    return {};
  }
  TopoDS_Shell aShell;
  BRep_Builder aBuilder;
  aBuilder.MakeShell(aShell);
  for (const TopoDS_Face& aFace : {aFront->LowRibbon,
                                   aFront->HighRibbon,
                                   aFront->InitialCap,
                                   aFront->TerminalCap,
                                   aFront->InitialTorus,
                                   aFront->TerminalLowTorus,
                                   aFront->TerminalHighTorus,
                                   aBack->LongRibbon,
                                   aBack->ShortRibbon,
                                   aBack->ChordRibbon,
                                   aBack->InitialCap,
                                   aBack->TerminalCap,
                                   aBack->InitialLowTorus,
                                   aBack->InitialHighTorus,
                                   aBack->TerminalTorus,
                                   aCylinderRibbon,
                                   anInitialCylinder,
                                   aTerminalCylinder,
                                   aFrontFilletRibbon,
                                   aBackFilletRibbon,
                                   aFrontRadialRibbon,
                                   aBackRadialRibbon,
                                   aSpindleRibbon,
                                   aLowSkin,
                                   aHighSkin})
  {
    if (!BRepCheck_Analyzer(aFace).IsValid())
    {
      throw Standard_ConstructionError("Rounded cylinder envelope has an invalid face");
    }
    aBuilder.Add(aShell, aFace);
  }
  return FiniteTopology::MakeClosedSolid(aShell);
}

} // namespace BRepSolidSweep

#endif
