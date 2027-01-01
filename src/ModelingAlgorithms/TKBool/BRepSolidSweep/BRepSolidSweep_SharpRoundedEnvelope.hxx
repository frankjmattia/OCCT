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

#ifndef _BRepSolidSweep_SharpRoundedEnvelope_HeaderFile
#define _BRepSolidSweep_SharpRoundedEnvelope_HeaderFile

#include "BRepSolidSweep_SharpRoundedSector.hxx"
#include "BRepSolidSweep_RoundedSectorEnvelope.hxx"

namespace BRepSolidSweep
{
//! Construct the finite envelope when the folded rounded cap is opposite a
//! sharp cap. The latter has a buried planar contact chord and two sharp
//! contacts with a common positive-lag vertex at the low radial side.
inline TopoDS_Solid BuildSharpRoundedEnvelope(const CanonicalSharpRoundedSector& theCanonical,
                                              const RoundedFrontEvents&          theEvents,
                                              const gp_Ax1&                      theAxis,
                                              double                             theRise,
                                              double                             theAngle,
                                              double                             theTolerance,
                                              const Message_ProgressRange&       theRange = {})
{
  const auto aRequire = [](bool theCondition, const char* theMessage) {
    if (!theCondition)
    {
      throw Standard_ConstructionError(theMessage);
    }
  };
  Message_ProgressScope aProgress(theRange, "Build sharp rounded sector envelope", 12);
  const auto&           aSource   = theCanonical.Source;
  const auto&           aSector   = theCanonical.Sector.Faces;
  const auto            aVelocity = ContactVelocity::Screw(theAxis, theRise);
  aRequire(HasRoundedSectorSideSigns(aSector, aVelocity),
           "Sharp rounded sector side normal velocity changes sign");
  const auto aFront = BuildRoundedCapPatch(aSource,
                                           aSector,
                                           theEvents,
                                           theAxis,
                                           theRise,
                                           theAngle,
                                           theTolerance,
                                           aProgress.Next(),
                                           5,
                                           true);
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(aFront.has_value(), "Could not build the rounded cap of the sharp sector");
  const auto aSpindle = BuildRoundedSpindlePatch(aSource,
                                                 aSector,
                                                 *aFront,
                                                 theAxis,
                                                 theRise,
                                                 theAngle,
                                                 theTolerance,
                                                 aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(aSpindle.has_value(), "Could not build the shaft ribbons of the sharp sector");

  const gp_Trsf& aTerminal = aFront->TerminalPlacement;
  const gp_Pnt&  aBase     = aSector.Back.Center;
  const gp_Pnt   aLowRim =
    aBase.Translated(aSector.Back.Radius * gp_Vec(theCanonical.Sector.LowRadial));
  const gp_Pnt aHighRim =
    aBase.Translated(aSector.Back.Radius * gp_Vec(theCanonical.Sector.HighRadial));
  const gp_Pln      aBackPlane = BRepAdaptor_Surface(aSector.BackCap).Plane();
  const gp_Vec      aBackNormal(aSector.Spindle.Direction().Reversed());
  const gp_Cone     aCone           = BRepAdaptor_Surface(aSector.Cone).Cone();
  const auto&       aConeDomain     = aSector.ConeDomain;
  const TopoDS_Face aConeMoved      = TopoDS::Face(aSector.Cone.Moved(TopLoc_Location(aTerminal)));
  const gp_Cone     aMovedCone      = BRepAdaptor_Surface(aConeMoved).Cone();
  const auto        aConeGenerators = FitRevolvedGenerators(aSector.Cone,
                                                            aVelocity,
                                                            0.05 * theTolerance,
                                                            513,
                                                            aProgress.Next(),
                                                            5,
                                                            true);
  aRequire(aConeGenerators.size() == 1u,
           "Sharp rounded sector does not have one cone contact generator");
  const auto& aConeGenerator = aConeGenerators.front();
  const auto  aConePatch     = BuildRoundedConePatch(*aFront,
                                                     aConeGenerator,
                                                     theAxis,
                                                     theRise,
                                                     theAngle,
                                                     theTolerance,
                                                     aProgress.Next(),
                                                     true);
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(aConePatch.has_value(), "Could not build the cone contact of the sharp sector");
  const gp_Pnt aConeEnd = BRep_Tool::Pnt(aConePatch->FarStart);
  double       aEndU, aEndV;
  ElSLib::Parameters(aCone, aConeEnd, aEndU, aEndV);
  const double aTurn = 2.0 * std::acos(-1.);
  aEndU += aTurn * std::round((aConeDomain.U1 - aEndU) / aTurn);
  const bool isRimEnd = std::abs(aEndV - aConeDomain.V0) < Precision::Confusion()
                        && aEndU > aConeDomain.U0 && aEndU < aConeDomain.U1;
  aRequire(isRimEnd
             || (std::abs(aEndU - aConeDomain.U1) * aSector.Back.Radius < theTolerance
                 && aEndV > aConeDomain.V0 && aEndV < aConeDomain.V1),
           "Cone contact does not terminate on the radial side or sharp rim");
  if (isRimEnd)
  {
    aEndV = aConeDomain.V0;
  }
  else
  {
    aEndU = aConeDomain.U1;
  }
  aRequire(aConeEnd.Distance(ElSLib::Value(aEndU, aEndV, aCone)) < theTolerance,
           "Cone contact endpoint misses its exact boundary");
  aRequire(aLowRim.Distance(ElSLib::Value(aConeDomain.U0, aConeDomain.V0, aCone)) < theTolerance
             && aHighRim.Distance(ElSLib::Value(aConeDomain.U1, aConeDomain.V0, aCone))
                  < theTolerance,
           "Cone does not meet the sharp cap at its boundary");
  const gp_Pnt        aConeEndExact = ElSLib::Value(aEndU, aEndV, aCone);
  const TopoDS_Vertex aK0 = aConePatch->FarStart, aKT = aConePatch->FarEnd;
  const TopoDS_Vertex aL0 = BRepBuilderAPI_MakeVertex(aLowRim).Vertex();
  const TopoDS_Vertex aH0 = BRepBuilderAPI_MakeVertex(aHighRim).Vertex();
  const TopoDS_Vertex aHT = BRepBuilderAPI_MakeVertex(aHighRim.Transformed(aTerminal)).Vertex();
  const TopoDS_Vertex aO0 = aSpindle->BackCenterInitial, aOT = aSpindle->BackCenterTerminal;
  OrbitIntersector    anOracle(aSource, Precision::Confusion());
  const auto          aCheckFullPoint = [&](const gp_Pnt& thePoint) {
    const auto aBand =
      FiniteContactBand(anOracle.Occupied(thePoint, theAxis, theRise, -theAngle, theAngle, true),
                        theAngle);
    aRequire(aBand && std::abs(aBand->First) <= Precision::Confusion()
               && std::abs(aBand->Last - theAngle) <= Precision::Confusion(),
             "Sharp rounded sector full contact has an additional finite trim");
  };
  for (int anIndex = 1; anIndex < 20; ++anIndex)
  {
    if (!aProgress.More())
    {
      return {};
    }
    const double aFraction = anIndex / 20.;
    const double aV        = aEndV + aFraction * (aConeDomain.V1 - aEndV);
    int          aCount    = 0;
    for (const auto& aRoot : RevolvedScrewContactRoots(aSector.Cone, theAxis, theRise, aV))
    {
      if (aRoot)
      {
        ++aCount;
        aCheckFullPoint(ElSLib::Value(*aRoot, aV, aCone));
      }
    }
    aRequire(aCount == 1, "Sharp rounded cone contact changes branch count");
    aCheckFullPoint(aBase.Translated(aFraction * gp_Vec(aBase, aHighRim)));
    aCheckFullPoint(
      isRimEnd ? ElSLib::Value(aEndU + aFraction * (aConeDomain.U1 - aEndU), aConeDomain.V0, aCone)
               : aHighRim.Translated(aFraction * gp_Vec(aHighRim, aConeEndExact)));
  }

  // The sharp cap chord goes from the low radial root to the circular rim.
  // Its interior is hidden by the finite motion; the adjacent sharp edges
  // form the two entry triangles on the stationary endpoint.
  const double aCenterSpeed = aBackNormal.Dot(aVelocity.At(aBase));
  const double aLowSpeed    = aBackNormal.Dot(aVelocity.At(aLowRim));
  aRequire(aCenterSpeed * aLowSpeed < 0., "Sharp cap low radial contact is not isolated");
  const double        aRadialFraction = aCenterSpeed / (aCenterSpeed - aLowSpeed);
  const gp_Pnt        aP              = aBase.Translated(aRadialFraction * gp_Vec(aBase, aLowRim));
  const TopoDS_Vertex aP0             = BRepBuilderAPI_MakeVertex(aP).Vertex();
  const auto          aChords         = PlanarContact(aSector.BackCap, aVelocity);
  aRequire(aChords.size() == 1u, "Sharp cap must have one buried planar chord");
  const BRepAdaptor_Curve aChord(aChords.front());
  const gp_Pnt            aFirst        = aChord.Value(aChord.FirstParameter());
  const gp_Pnt            aLast         = aChord.Value(aChord.LastParameter());
  const bool              isFirstRadial = aFirst.Distance(aP) < aLast.Distance(aP);
  aRequire((isFirstRadial ? aFirst : aLast).Distance(aP) < theTolerance,
           "Sharp cap chord does not meet the radial contact");
  const gp_Pnt aD = isFirstRadial ? aLast : aFirst;
  double       aDU, aDV;
  ElSLib::Parameters(aCone, aD, aDU, aDV);
  aDU += aTurn * std::round((0.5 * (aConeDomain.U0 + aConeDomain.U1) - aDU) / aTurn);
  aRequire(aDU > aConeDomain.U0 && aDU < aConeDomain.U1
             && std::abs(aDV - aConeDomain.V0) < theTolerance,
           "Sharp cap chord does not terminate on the rim");
  for (int anIndex = 1; anIndex < 20; ++anIndex)
  {
    const gp_Pnt aPoint = aP.Translated((anIndex / 20.) * gp_Vec(aP, aD));
    aRequire(
      !FiniteContactBand(anOracle.Occupied(aPoint, theAxis, theRise, -theAngle, theAngle, true),
                         theAngle),
      "Sharp cap contains a visible planar generator");
  }
  const gp_Pnt        aDExact                         = ElSLib::Value(aDU, aConeDomain.V0, aCone);
  const TopoDS_Vertex aD0                             = BRepBuilderAPI_MakeVertex(aDExact).Vertex();
  const TopoDS_Edge   aBackRadialInitial              = BRepBuilderAPI_MakeEdge(aO0, aP0).Edge();
  const TopoDS_Edge   aRadialSharp                    = BRepBuilderAPI_MakeEdge(aL0, aP0).Edge();
  const occ::handle<Geom_ConicalSurface> aConeSupport = new Geom_ConicalSurface(aCone);
  const auto                             aRimCurve    = aConeSupport->VIso(aConeDomain.V0);
  const TopoDS_Edge                      aSharpArc =
    BRepBuilderAPI_MakeEdge(aRimCurve, aL0, aD0, aConeDomain.U0, aDU).Edge();
  aRequire(!isRimEnd || aDU < aEndU, "Sharp rim contact order is inconsistent");
  const TopoDS_Edge aRemainingArc =
    BRepBuilderAPI_MakeEdge(aRimCurve, aD0, isRimEnd ? aK0 : aH0, aDU, aEndU).Edge();
  const TopoDS_Edge aConeLowInitial = BRepBuilderAPI_MakeEdge(aFront->LowCone, aL0).Edge();
  const occ::handle<Geom_ConicalSurface> aTerminalConeSupport = new Geom_ConicalSurface(aMovedCone);
  const TopoDS_Edge                      aConeHighInitial =
    isRimEnd ? BRepBuilderAPI_MakeEdge(aRimCurve, aK0, aH0, aEndU, aConeDomain.U1).Edge()
             : BRepBuilderAPI_MakeEdge(aH0, aK0).Edge();
  const TopoDS_Edge aConeHighTerminal =
    BRepBuilderAPI_MakeEdge(isRimEnd ? aHT : aKT, aFront->HighCone).Edge();
  const TopoDS_Edge aConeHighShortTerminal =
    isRimEnd ? BRepBuilderAPI_MakeEdge(aTerminalConeSupport->VIso(aConeDomain.V0),
                                       aKT,
                                       aHT,
                                       aEndU,
                                       aConeDomain.U1)
                 .Edge()
             : BRepBuilderAPI_MakeEdge(aHT, aKT).Edge();
  for (const TopoDS_Edge& anEdge : {aConeLowInitial,
                                    aSharpArc,
                                    aRemainingArc,
                                    aConeHighInitial,
                                    aConePatch->Initial,
                                    aFront->InitialConeArc})
  {
    aRequire(TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aSector.Cone, theTolerance),
             "Could not attach the stationary cone skin boundary");
  }
  for (const TopoDS_Edge& anEdge :
       {aConeHighTerminal, aFront->TerminalConeArc, aConePatch->Terminal})
  {
    aRequire(TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aConeMoved, theTolerance),
             "Could not attach the terminal cone skin boundary");
  }
  if (isRimEnd)
  {
    aRequire(TorusPlaneTrim::AttachRevolvedPCurve(aConeHighShortTerminal, aConeMoved, theTolerance),
             "Could not attach the terminal sharp rim boundary");
  }
  const TopoDS_Wire aInitialConeWire =
    isRimEnd ? FiniteTopology::MakeClosedWire({aConeLowInitial,
                                               aSharpArc,
                                               aRemainingArc,
                                               TopoDS::Edge(aConePatch->Initial.Reversed()),
                                               TopoDS::Edge(aFront->InitialConeArc.Reversed())})
             : FiniteTopology::MakeClosedWire({aConeLowInitial,
                                               aSharpArc,
                                               aRemainingArc,
                                               aConeHighInitial,
                                               TopoDS::Edge(aConePatch->Initial.Reversed()),
                                               TopoDS::Edge(aFront->InitialConeArc.Reversed())});
  const TopoDS_Wire aTerminalConeWire =
    isRimEnd ? FiniteTopology::MakeClosedWire({aConeHighShortTerminal,
                                               aConeHighTerminal,
                                               TopoDS::Edge(aFront->TerminalConeArc.Reversed()),
                                               TopoDS::Edge(aConePatch->Terminal.Reversed())})
             : FiniteTopology::MakeClosedWire({aConeHighTerminal,
                                               TopoDS::Edge(aFront->TerminalConeArc.Reversed()),
                                               TopoDS::Edge(aConePatch->Terminal.Reversed())});
  TopoDS_Face anInitialCone =
    FiniteTopology::MakeSkin(aSector.Cone, aInitialConeWire, theTolerance);
  TopoDS_Face aTerminalCone = FiniteTopology::MakeSkin(aConeMoved, aTerminalConeWire, theTolerance);
  anInitialCone.Orientation(aSector.Cone.Orientation());
  aTerminalCone.Orientation(aConeMoved.Orientation());

  // Positive-lag visit of the low sharp rim vertex; both sharp triangles
  // share the exact same helix and intersection vertex.
  const SharpPlaneTrim::LineBranch aLineBranch(aP, aLowRim, aBackPlane, theAxis, theRise);
  const OrbitInterval              aRimVisit = RoundedSectorPlaneVisit(anOracle,
                                                                       aSector.BackCap,
                                                                       aLowRim,
                                                                       theAxis,
                                                                       theRise,
                                                                       theAngle,
                                                                       Precision::Confusion(),
                                                                       true);
  using TorusPlaneTrim::Jet;
  const double aEntryLag = SharpPlaneTrim::SolveBracketedRoot(
    [&](const Jet& theLag) { return aLineBranch.Evaluate(theLag).Fraction - 1.; },
    aRimVisit.First,
    aRimVisit.Last);
  const occ::handle<Geom_TrimmedCurve> aLine = GC_MakeSegment(aP, aLowRim).Value();
  const auto                           aLineRibbon =
    FitScrewContactRibbon(aLine, theAxis, theRise, theAngle, 0.05 * theTolerance, aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(!aLineRibbon.IsNull(), "Could not fit the low radial entry ribbon");
  const TopoDS_Face aLineSupport =
    BRepBuilderAPI_MakeFace(aLineRibbon, Precision::Confusion()).Face();
  const double aLineFirst = aLine->FirstParameter(), aLineLast = aLine->LastParameter();
  FiniteTopology::AttachIso(aRadialSharp,
                            aLineSupport,
                            gp_Pnt2d(aLineLast, 0.),
                            gp_Pnt2d(aLineFirst, 0.),
                            theTolerance);
  const TopoDS_Vertex aLPrime =
    BRepBuilderAPI_MakeVertex(aLineRibbon->Value(aLineLast, aEntryLag)).Vertex();
  const TopoDS_Edge aRimHelix  = FiniteTopology::MakeIsoEdge(aLineRibbon,
                                                             aLineSupport,
                                                             true,
                                                             aLineLast,
                                                             0.,
                                                             aEntryLag,
                                                             aL0,
                                                             aLPrime,
                                                             theTolerance);
  const TopoDS_Edge aLineEntry = SharpPlaneTrim::MakeLineEntryEdge(aLineBranch,
                                                                   aLineSupport,
                                                                   aSector.BackCap,
                                                                   aLineFirst,
                                                                   aLineLast,
                                                                   aEntryLag,
                                                                   aP0,
                                                                   aLPrime,
                                                                   theTolerance,
                                                                   aProgress.Next());
  aRequire(!aLineEntry.IsNull(), "Could not fit the low radial entry trim");
  const TopoDS_Wire aLineWire =
    FiniteTopology::MakeClosedWire({aRadialSharp, aLineEntry, TopoDS::Edge(aRimHelix.Reversed())});
  BRepBuilderAPI_MakeFace aLineFace(aLineRibbon, aLineWire, true);
  aRequire(aLineFace.IsDone(), "Could not construct the low radial entry face");
  TopoDS_Face aLowEntry = aLineFace.Face();

  const gp_Circ                         aRimCircle = BRepAdaptor_Curve(aSharpArc).Circle();
  const SharpPlaneTrim::CircleGenerator aArc(aRimCircle, aConeDomain.U0, aDU);
  const SharpPlaneTrim::RimPlaneBranch  aArcBranch(aArc,
                                                   aBackPlane,
                                                   theAxis,
                                                   theRise,
                                                   aDU,
                                                   aEntryLag * 1.125);
  aRequire(std::abs(aArcBranch.Root(aConeDomain.U0) - aEntryLag) <= Precision::Confusion(),
           "Sharp circular and radial entry trims do not share the common rim visit");
  const auto aArcRibbon = FitScrewContactRibbon(aArc.Fit(0.05 * theTolerance),
                                                theAxis,
                                                theRise,
                                                theAngle,
                                                0.05 * theTolerance,
                                                aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(!aArcRibbon.IsNull(), "Could not fit the sharp circular entry ribbon");
  const TopoDS_Face aArcSupport =
    BRepBuilderAPI_MakeFace(aArcRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(aSharpArc,
                            aArcSupport,
                            gp_Pnt2d(aConeDomain.U0, 0.),
                            gp_Pnt2d(aDU, 0.),
                            theTolerance);
  FiniteTopology::AttachIso(aRimHelix,
                            aArcSupport,
                            gp_Pnt2d(aConeDomain.U0, 0.),
                            gp_Pnt2d(aConeDomain.U0, aEntryLag),
                            theTolerance);
  const TopoDS_Edge anArcEntry = SharpPlaneTrim::MakeMappedPlaneEdge(
    aArcBranch,
    aSector.BackCap,
    aSector.BackCap,
    aArcSupport,
    aConeDomain.U0,
    aDU,
    0.,
    aLPrime,
    aD0,
    theTolerance,
    [](double theParameter, double theLag) { return gp_Pnt2d(theParameter, theLag); },
    aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(!anArcEntry.IsNull(), "Could not fit the sharp circular entry trim");
  const TopoDS_Wire anArcWire =
    FiniteTopology::MakeClosedWire({TopoDS::Edge(aSharpArc.Reversed()), aRimHelix, anArcEntry});
  BRepBuilderAPI_MakeFace anArcFace(aArcRibbon, anArcWire, true);
  aRequire(anArcFace.IsDone(), "Could not construct sharp circular entry face");
  TopoDS_Face anArcEntryFace = anArcFace.Face();

  // Full high radial and short cone side ribbons. Their shared corner helix
  // closes against both endpoint skins and the cone contact.
  const occ::handle<Geom_TrimmedCurve> aHighRadial = GC_MakeSegment(aBase, aHighRim).Value();
  const auto aHighRadialRibbon                     = FitScrewContactRibbon(aHighRadial,
                                                                           theAxis,
                                                                           theRise,
                                                                           theAngle,
                                                                           0.05 * theTolerance,
                                                                           aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(!aHighRadialRibbon.IsNull(), "Could not fit the high radial ribbon");
  const TopoDS_Face aHighRadialSupport =
    BRepBuilderAPI_MakeFace(aHighRadialRibbon, Precision::Confusion()).Face();
  const double aHighFirst = aHighRadial->FirstParameter(), aHighLast = aHighRadial->LastParameter();
  FiniteTopology::AttachIso(aSpindle->SpindleBackJoin,
                            aHighRadialSupport,
                            gp_Pnt2d(aHighFirst, 0.),
                            gp_Pnt2d(aHighFirst, theAngle),
                            theTolerance);
  const TopoDS_Edge aHighInitial     = FiniteTopology::MakeIsoEdge(aHighRadialRibbon,
                                                                   aHighRadialSupport,
                                                                   false,
                                                                   0.,
                                                                   aHighFirst,
                                                                   aHighLast,
                                                                   aO0,
                                                                   aH0,
                                                                   theTolerance);
  const TopoDS_Edge aHighTerminal    = FiniteTopology::MakeIsoEdge(aHighRadialRibbon,
                                                                   aHighRadialSupport,
                                                                   false,
                                                                   theAngle,
                                                                   aHighFirst,
                                                                   aHighLast,
                                                                   aOT,
                                                                   aHT,
                                                                   theTolerance);
  const TopoDS_Edge aHighCornerHelix = FiniteTopology::MakeIsoEdge(aHighRadialRibbon,
                                                                   aHighRadialSupport,
                                                                   true,
                                                                   aHighLast,
                                                                   0.,
                                                                   theAngle,
                                                                   aH0,
                                                                   aHT,
                                                                   theTolerance);
  const TopoDS_Wire aHighRadialWire =
    FiniteTopology::MakeClosedWire({aSpindle->SpindleBackJoin,
                                    aHighTerminal,
                                    TopoDS::Edge(aHighCornerHelix.Reversed()),
                                    TopoDS::Edge(aHighInitial.Reversed())});
  BRepBuilderAPI_MakeFace aHighRadialFace(aHighRadialRibbon, aHighRadialWire, true);
  aRequire(aHighRadialFace.IsDone(), "Could not construct high radial face");
  TopoDS_Face anOrientedHighRadial = aHighRadialFace.Face();

  occ::handle<Geom_Curve> aShortSide;
  if (isRimEnd)
  {
    const gp_Circ aCircle = BRepAdaptor_Curve(aConeHighInitial).Circle();
    aShortSide =
      SharpPlaneTrim::CircleGenerator(aCircle, aEndU, aConeDomain.U1).Fit(0.05 * theTolerance);
  }
  else
  {
    aShortSide = GC_MakeSegment(aHighRim, aConeEndExact).Value();
  }
  const auto aShortRibbon = FitScrewContactRibbon(aShortSide,
                                                  theAxis,
                                                  theRise,
                                                  theAngle,
                                                  0.05 * theTolerance,
                                                  aProgress.Next());
  if (!aProgress.More())
  {
    return {};
  }
  aRequire(!aShortRibbon.IsNull(), "Could not fit short cone side ribbon");
  const TopoDS_Face aShortSupport =
    BRepBuilderAPI_MakeFace(aShortRibbon, Precision::Confusion()).Face();
  const double aShortFirst = aShortSide->FirstParameter(), aShortLast = aShortSide->LastParameter();
  const double aShortHigh = isRimEnd ? aShortLast : aShortFirst;
  const double aShortCone = isRimEnd ? aShortFirst : aShortLast;
  FiniteTopology::AttachIso(aHighCornerHelix,
                            aShortSupport,
                            gp_Pnt2d(aShortHigh, 0.),
                            gp_Pnt2d(aShortHigh, theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aConePatch->FarJoin,
                            aShortSupport,
                            gp_Pnt2d(aShortCone, 0.),
                            gp_Pnt2d(aShortCone, theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aConeHighInitial,
                            aShortSupport,
                            gp_Pnt2d(aShortFirst, 0.),
                            gp_Pnt2d(aShortLast, 0.),
                            theTolerance);
  FiniteTopology::AttachIso(aConeHighShortTerminal,
                            aShortSupport,
                            gp_Pnt2d(aShortFirst, theAngle),
                            gp_Pnt2d(aShortLast, theAngle),
                            theTolerance);
  const TopoDS_Wire aShortWire =
    isRimEnd ? FiniteTopology::MakeClosedWire({aHighCornerHelix,
                                               TopoDS::Edge(aConeHighShortTerminal.Reversed()),
                                               TopoDS::Edge(aConePatch->FarJoin.Reversed()),
                                               aConeHighInitial})
             : FiniteTopology::MakeClosedWire({aHighCornerHelix,
                                               aConeHighShortTerminal,
                                               TopoDS::Edge(aConePatch->FarJoin.Reversed()),
                                               TopoDS::Edge(aConeHighInitial.Reversed())});
  BRepBuilderAPI_MakeFace aShortFace(aShortRibbon, aShortWire, true);
  aRequire(aShortFace.IsDone(), "Could not construct short cone side face");
  TopoDS_Face anOrientedShort = aShortFace.Face();

  // Complete the sharp cap and the two planar sides with the already shared
  // exact edges. Anchor orientation on the source's outward faces.
  const TopoDS_Wire aBackWire =
    isRimEnd ? FiniteTopology::MakeClosedWire({aHighInitial,
                                               TopoDS::Edge(aConeHighInitial.Reversed()),
                                               TopoDS::Edge(aRemainingArc.Reversed()),
                                               TopoDS::Edge(anArcEntry.Reversed()),
                                               TopoDS::Edge(aLineEntry.Reversed()),
                                               TopoDS::Edge(aBackRadialInitial.Reversed())})
             : FiniteTopology::MakeClosedWire({aHighInitial,
                                               TopoDS::Edge(aRemainingArc.Reversed()),
                                               TopoDS::Edge(anArcEntry.Reversed()),
                                               TopoDS::Edge(aLineEntry.Reversed()),
                                               TopoDS::Edge(aBackRadialInitial.Reversed())});
  BRepBuilderAPI_MakeFace aBackSkin(aBackPlane, aBackWire, true);
  aRequire(aBackSkin.IsDone(), "Could not construct the stationary sharp cap");
  TopoDS_Face anOrientedBack = aBackSkin.Face();
  anOrientedBack.Orientation(aSector.BackCap.Orientation());
  const TopoDS_Wire aLowWire =
    FiniteTopology::MakeClosedWire({aSpindle->SpindleInitial,
                                    aBackRadialInitial,
                                    TopoDS::Edge(aRadialSharp.Reversed()),
                                    TopoDS::Edge(aConeLowInitial.Reversed()),
                                    TopoDS::Edge(aFront->InitialSideArc.Reversed()),
                                    TopoDS::Edge(aFront->InitialRadial.Reversed()),
                                    TopoDS::Edge(aSpindle->RadialInitial.Reversed())});
  const TopoDS_Wire aHighWire =
    isRimEnd ? FiniteTopology::MakeClosedWire({TopoDS::Edge(aHighTerminal.Reversed()),
                                               aSpindle->SpindleTerminal,
                                               TopoDS::Edge(aFront->TerminalHighRadial.Reversed()),
                                               TopoDS::Edge(aFront->TerminalSideArc.Reversed()),
                                               TopoDS::Edge(aConeHighTerminal.Reversed())})
             : FiniteTopology::MakeClosedWire({TopoDS::Edge(aHighTerminal.Reversed()),
                                               aSpindle->SpindleTerminal,
                                               TopoDS::Edge(aFront->TerminalHighRadial.Reversed()),
                                               TopoDS::Edge(aFront->TerminalSideArc.Reversed()),
                                               TopoDS::Edge(aConeHighTerminal.Reversed()),
                                               TopoDS::Edge(aConeHighShortTerminal.Reversed())});
  const TopoDS_Face aHighSideMoved =
    TopoDS::Face(aSector.HighSide.Moved(TopLoc_Location(aTerminal)));
  BRepBuilderAPI_MakeFace aLowSide(BRepAdaptor_Surface(aSector.LowSide).Plane(), aLowWire, true),
    aHighSide(BRepAdaptor_Surface(aHighSideMoved).Plane(), aHighWire, true);
  aRequire(aLowSide.IsDone() && aHighSide.IsDone(),
           "Could not construct sharp rounded sector side skins");
  TopoDS_Face anOrientedLowSide = aLowSide.Face(), anOrientedHighSide = aHighSide.Face();
  anOrientedLowSide.Orientation(aSector.LowSide.Orientation());
  anOrientedHighSide.Orientation(aHighSideMoved.Orientation());
  const auto anOrientOpposite =
    [](TopoDS_Face& theFace, const TopoDS_Face& theAnchor, const TopoDS_Edge& theEdge) {
      if (FiniteTopology::EdgeUse(theFace, theEdge) == FiniteTopology::EdgeUse(theAnchor, theEdge))
      {
        theFace.Reverse();
      }
    };
  anOrientOpposite(aLowEntry, anOrientedLowSide, aRadialSharp);
  anOrientOpposite(anArcEntryFace, anInitialCone, aSharpArc);
  anOrientOpposite(anOrientedHighRadial, aSpindle->SpindleRibbon, aSpindle->SpindleBackJoin);
  anOrientOpposite(anOrientedShort, aConePatch->Ribbon, aConePatch->FarJoin);

  TopoDS_Shell aShell = aFront->Shell;
  BRep_Builder aBuilder;
  for (const TopoDS_Face& aFace : {aSpindle->RadialRibbon,
                                   aSpindle->SpindleRibbon,
                                   aConePatch->Ribbon,
                                   anInitialCone,
                                   aTerminalCone,
                                   aLowEntry,
                                   anArcEntryFace,
                                   anOrientedHighRadial,
                                   anOrientedShort,
                                   anOrientedBack,
                                   anOrientedLowSide,
                                   anOrientedHighSide})
  {
    aBuilder.Add(aShell, aFace);
  }
  if (!aProgress.More())
  {
    return {};
  }
  const TopoDS_Solid aResult = FiniteTopology::MakeClosedSolid(aShell);
  aProgress.Next();
  return theRange.More() ? aResult : TopoDS_Solid();
}
} // namespace BRepSolidSweep

#endif
