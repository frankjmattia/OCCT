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

#ifndef _BRepSolidSweep_RoundedSectorEnvelope_HeaderFile
#define _BRepSolidSweep_RoundedSectorEnvelope_HeaderFile

#include "BRepSolidSweep_FiniteTopology.hxx"
#include "BRepSolidSweep_RoundedSector.hxx"
#include "BRepSolidSweep_MovingRibbons.hxx"

#include <Geom_Circle.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <GC_MakeSegment.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_ConicalSurface.hxx>

namespace BRepSolidSweep
{
//! Build the explicitly trimmed envelope of a recognized rounded sector.
struct RoundedCapPatch
{
  TopoDS_Shell  Shell;
  gp_Trsf       TerminalPlacement;
  gp_Pnt        Center, RadialContact;
  TopoDS_Vertex CenterTerminal, ConeStart, ConeEnd, LowCone, HighCone, StartCorner;
  TopoDS_Edge   ConeJoin, InitialConeArc, TerminalConeArc, InitialSideArc, TerminalSideArc;
  TopoDS_Edge   InitialRadial, TerminalRadial, TerminalHighRadial, OuterEdge;
  TopoDS_Face   PlanarRibbon, TorusRibbon;
};

//! Assemble the folded planar cap, its neighboring fillet and both endpoint skins.
inline std::optional<RoundedCapPatch> BuildRoundedCapPatch(
  const TopoDS_Solid&          theSource,
  const RoundedSector&         theSector,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  Message_ProgressScope aProgress(theRange, "Trim folded cap and fillet", 9);
  const auto            aRequire = [](bool theCondition, const char* theMessage) {
    if (!theCondition)
    {
      throw Standard_ConstructionError(theMessage);
    }
  };
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  const gp_Dir                     aSpindle = theSector.Spindle.Direction();
  BRepSolidSweep::OrbitIntersector anOracle(theSource, Precision::Confusion());
  const auto                aVelocity = BRepSolidSweep::ContactVelocity::Screw(theAxis, theRise);
  const TopoDS_Face&        aFace     = theSector.FrontCap;
  const BRepAdaptor_Surface aSurface(aFace);
  const auto                aChords = BRepSolidSweep::PlanarContact(aFace, aVelocity);
  aRequire(aChords.size() == 1u, "Expected one folded front cap contact");
  const TopoDS_Edge&      aFrontChord = aChords.front();
  const BRepAdaptor_Curve aFrontChordCurve(aFrontChord);
  const gp_Pnt            aFirst = aFrontChordCurve.Value(aFrontChordCurve.FirstParameter());
  const gp_Pnt            aLast  = aFrontChordCurve.Value(aFrontChordCurve.LastParameter());
  const auto aLocalBand = BRepSolidSweep::ExposedPlanarChord(aFirst, aLast, aSpindle, theAxis);
  aRequire(aLocalBand.has_value(), "Front planar chord has no locally exposed interval");
  const double aFold = aLocalBand->First > 0.0 ? aLocalBand->First : aLocalBand->Last;
  aRequire((aFold) > (0.0), "Expected an interior fold of the front planar chord");
  aRequire((aFold) < (1.0), "Expected an interior fold of the front planar chord");
  const auto aFoldFraction =
    BRepSolidSweep::PlanarRecontactFraction(aFirst, aLast, aSpindle, theAxis, theRise, 0.0);
  aRequire(aFoldFraction.has_value() && std::abs(*aFoldFraction - aFold) <= Precision::PConfusion(),
           "Fold and zero-lag chord root do not match");
  double     aCurveFirst, aCurveLast;
  const auto aGeometry = BRep_Tool::Curve(aFrontChord, aCurveFirst, aCurveLast);
  const occ::handle<Geom_TrimmedCurve> aFrontChordGenerator =
    new Geom_TrimmedCurve(aGeometry, aCurveFirst, aCurveLast);
  const double aDetectedRimLag = BRepSolidSweep::FindRoundedSectorFrontRim(theSector,
                                                                           aFirst,
                                                                           aLast,
                                                                           theAxis,
                                                                           theRise,
                                                                           theAngle,
                                                                           Precision::Confusion(),
                                                                           aProgress.Next());
  const auto   aTangency = BRepSolidSweep::FindRoundedSectorFrontTangency(theSource,
                                                                          theSector,
                                                                          aFirst,
                                                                          aLast,
                                                                          theAxis,
                                                                          theRise,
                                                                          aDetectedRimLag,
                                                                          theAngle,
                                                                          Precision::Confusion(),
                                                                          aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(aTangency.has_value(), "Could not resolve front torus tangency");
  aRequire(aTangency->Root.Face.IsSame(theSector.FrontTorus),
           "Front torus tangency belongs to a different source face");
  const gp_Pnt aTangencyPoint = aFirst.Translated(aTangency->Root.Fraction * gp_Vec(aFirst, aLast));
  const double aJoinLag       = aTangency->Lag;
  const gp_Pnt aMovedTangency = aTangencyPoint.Rotated(theAxis, aJoinLag)
                                  .Translated((theRise * aJoinLag) * gp_Vec(theAxis.Direction()));
  const BRepAdaptor_Surface aTorusSupport(aTangency->Root.Face);
  std::optional<gp_Pnt>     aTorusContact;
  for (const auto& aRoot : BRepSolidSweep::RevolvedScrewContactRoots(aTangency->Root.Face,
                                                                     theAxis,
                                                                     theRise,
                                                                     aTangency->Root.UV.Y()))
  {
    if (!aRoot)
    {
      continue;
    }
    const gp_Pnt aCandidate = aTorusSupport.Value(*aRoot, aTangency->Root.UV.Y());
    if (aCandidate.Distance(aMovedTangency) < theTolerance)
    {
      aRequire(!(aTorusContact.has_value()), "Ambiguous front torus contact");
      aTorusContact = aCandidate;
    }
  }
  aRequire(aTorusContact.has_value(), "Front torus contact was not recovered");
  const BRepSolidSweep::TorusPlaneTrim::Branch aScaled(aTorusSupport.Torus(),
                                                       aSurface.Plane(),
                                                       theAxis,
                                                       theRise,
                                                       *aTorusContact,
                                                       aJoinLag);
  const double                                 aCapMeridian   = aTorusSupport.LastVParameter();
  const auto                                   aPlanarVisible = BRepSolidSweep::FiniteContactBand(
    anOracle.Occupied(aTangencyPoint, theAxis, theRise, -theAngle, theAngle, true),
    theAngle);
  const auto aTorusVisible = BRepSolidSweep::FiniteContactBand(
    anOracle.Occupied(*aTorusContact, theAxis, theRise, -theAngle, theAngle, true),
    theAngle);
  aRequire(aPlanarVisible.has_value(), "Could not resolve planar visible");
  aRequire(aTorusVisible.has_value(), "Could not resolve torus visible");
  aRequire((aPlanarVisible->First) == (0.0),
           "Unexpected finite visibility band at rounded sector contact");
  aRequire((aPlanarVisible->Last) == (theAngle),
           "Unexpected finite visibility band at rounded sector contact");
  aRequire((aTorusVisible->First) == (0.0),
           "Unexpected finite visibility band at rounded sector contact");
  aRequire((aTorusVisible->Last) == (theAngle),
           "Unexpected finite visibility band at rounded sector contact");
  const auto aTightPlanarRibbon = BRepSolidSweep::FitScrewContactRibbon(aFrontChordGenerator,
                                                                        theAxis,
                                                                        theRise,
                                                                        theAngle,
                                                                        0.05 * theTolerance,
                                                                        aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aTightPlanarRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aTightPlanarFace =
    BRepBuilderAPI_MakeFace(aTightPlanarRibbon, Precision::Confusion()).Face();
  const auto aTorusGenerators = BRepSolidSweep::FitRevolvedGenerators(aTangency->Root.Face,
                                                                      aVelocity,
                                                                      0.05 * theTolerance,
                                                                      513,
                                                                      aProgress.Next());
  occ::handle<Geom_BSplineCurve> aTorusGenerator;
  double                         aTorusU = 0.0;
  for (const auto& aCandidate : aTorusGenerators)
  {
    const GeomAPI_ProjectPointOnCurve aProject(*aTorusContact, aCandidate);
    if (aProject.NbPoints() > 0 && aProject.LowerDistance() < 0.2 * theTolerance)
    {
      aRequire(aTorusGenerator.IsNull(), "Ambiguous fitted front torus contact generator");
      aTorusGenerator = aCandidate;
      aTorusU         = aProject.LowerDistanceParameter();
    }
  }
  aRequire(!(aTorusGenerator.IsNull()), "Missing fitted front torus contact generator");
  aRequire(aTorusGenerators.size() == 1u
             && std::abs(aTorusGenerator->FirstParameter()) <= Precision::PConfusion()
             && std::abs(aTorusGenerator->LastParameter() - 1.) <= Precision::PConfusion(),
           "Front torus generator must span the cone and rim");
  const auto aTorusRibbon = BRepSolidSweep::FitScrewContactRibbon(aTorusGenerator,
                                                                  theAxis,
                                                                  theRise,
                                                                  theAngle,
                                                                  0.05 * theTolerance,
                                                                  aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aTorusRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aTorusRibbonFace =
    BRepBuilderAPI_MakeFace(aTorusRibbon, Precision::Confusion()).Face();
  const double      aPlanarU = aCurveFirst + aTangency->Root.Fraction * (aCurveLast - aCurveFirst);
  const TopoDS_Edge aJoin    = BRepSolidSweep::MakeScrewContactJoinEdge(aTightPlanarFace,
                                                                        aPlanarU,
                                                                        *aPlanarVisible,
                                                                        aTorusRibbonFace,
                                                                        aTorusU,
                                                                        *aTorusVisible,
                                                                        aTangencyPoint,
                                                                        theAxis,
                                                                        theRise,
                                                                        aJoinLag,
                                                                        theTolerance,
                                                                        aProgress.Next());
  aRequire(!(aJoin.IsNull()), "Could not construct join");
  const double      aRimLagAtJoin    = aDetectedRimLag;
  const TopoDS_Edge aPlanarRecontact = BRepSolidSweep::MakePlanarRecontactEdge(aFrontChord,
                                                                               aTightPlanarFace,
                                                                               aFace,
                                                                               theAxis,
                                                                               theRise,
                                                                               0.0,
                                                                               {0.0, aRimLagAtJoin},
                                                                               theTolerance,
                                                                               aProgress.Next());
  aRequire(!(aPlanarRecontact.IsNull()), "Could not construct planar recontact");
  TopoDS_Vertex aFoldVertex, aRimVertex, aJoinVertex, aTerminalVertex;
  TopExp::Vertices(aPlanarRecontact, aFoldVertex, aRimVertex, true);
  TopExp::Vertices(aJoin, aJoinVertex, aTerminalVertex, true);
  aRequire(!(aRimVertex.IsNull()), "Could not construct rim vertex");
  aRequire(!(aJoinVertex.IsNull()), "Could not construct join vertex");
  const TopoDS_Edge aFullFilletEdge =
    BRepSolidSweep::MakeTorusRecontactEdge(theSource,
                                           aFrontChord,
                                           aTightPlanarFace,
                                           aTangency->Root,
                                           theAxis,
                                           theRise,
                                           {aRimLagAtJoin, aJoinLag},
                                           theTolerance,
                                           aRimVertex,
                                           aJoinVertex,
                                           aProgress.Next());
  aRequire(!(aFullFilletEdge.IsNull()), "Could not construct full fillet edge");
  aRequire(BRepCheck_Analyzer(aFullFilletEdge).IsValid(), "Invalid full fillet edge");
  TopoDS_Vertex aFilletStart, aFilletEnd;
  TopExp::Vertices(aFullFilletEdge, aFilletStart, aFilletEnd, true);
  aRequire(aFilletStart.IsSame(aRimVertex), "Rounded sector shared topology does not match");
  aRequire(aFilletEnd.IsSame(aJoinVertex), "Rounded sector shared topology does not match");
  // Construct the complete planar ribbon face using the shared recontact
  // chain and helix, plus the exact constant-parameter boundaries.
  const double aFoldU        = aCurveFirst + *aFoldFraction * (aCurveLast - aCurveFirst);
  const double anEndU        = aLocalBand->Last == 1.0 ? aCurveLast : aCurveFirst;
  const double anEndFraction = aLocalBand->Last == 1.0 ? 1.0 : 0.0;
  const auto   aVisibleAt    = [&](double theFraction) {
    const gp_Pnt aStationary = aFirst.Translated(theFraction * gp_Vec(aFirst, aLast));
    return BRepSolidSweep::FiniteContactBand(
      anOracle.Occupied(aStationary, theAxis, theRise, -theAngle, theAngle, true),
      theAngle);
  };
  const auto aBandAtEnd = aVisibleAt(anEndFraction);
  aRequire(aBandAtEnd.has_value(), "Could not resolve band at end");
  aRequire(std::abs((aBandAtEnd->First) - (0.0)) <= (Precision::Confusion()),
           "Unexpected finite visibility band at rounded sector contact");
  aRequire(std::abs((aBandAtEnd->Last) - (theAngle)) <= (Precision::Confusion()),
           "Unexpected finite visibility band at rounded sector contact");
  const TopoDS_Vertex aStartCorner =
    BRepBuilderAPI_MakeVertex(aTightPlanarRibbon->Value(anEndU, 0.0)).Vertex();
  const TopoDS_Vertex aTerminalCorner =
    BRepBuilderAPI_MakeVertex(aTightPlanarRibbon->Value(anEndU, theAngle)).Vertex();
  const TopoDS_Edge       aTerminalEdge = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                      aTightPlanarFace,
                                                                      false,
                                                                      theAngle,
                                                                      aPlanarU,
                                                                      anEndU,
                                                                      aTerminalVertex,
                                                                      aTerminalCorner,
                                                                      theTolerance);
  const TopoDS_Edge       anOuterEdge   = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                      aTightPlanarFace,
                                                                      true,
                                                                      anEndU,
                                                                      theAngle,
                                                                      0.0,
                                                                      aTerminalCorner,
                                                                      aStartCorner,
                                                                      theTolerance);
  const TopoDS_Edge       anInitialEdge = FiniteTopology::MakeIsoEdge(aTightPlanarRibbon,
                                                                      aTightPlanarFace,
                                                                      false,
                                                                      0.0,
                                                                      anEndU,
                                                                      aFoldU,
                                                                      aStartCorner,
                                                                      aFoldVertex,
                                                                      theTolerance);
  BRepBuilderAPI_MakeWire aTrimWire;
  for (const TopoDS_Edge& aBoundary :
       {aPlanarRecontact, aFullFilletEdge, aJoin, aTerminalEdge, anOuterEdge, anInitialEdge})
  {
    aTrimWire.Add(aBoundary);
    aRequire(aTrimWire.IsDone(), "Could not construct trim wire");
  }
  aRequire(aTrimWire.Wire().Closed(), "Boundary wire did not close: trim wire");
  BRepBuilderAPI_MakeFace aTrimmedFace(aTightPlanarRibbon, aTrimWire.Wire(), true);
  aRequire(aTrimmedFace.IsDone(), "Could not construct trimmed face");
  aRequire(BRepCheck_Analyzer(aTrimmedFace.Face()).IsValid(), "Invalid trimmed face");
  gp_Trsf aTerminalPlacement;
  aTerminalPlacement.SetRotation(theAxis, theAngle);
  aTerminalPlacement.SetTranslationPart(gp_Vec(aTerminalPlacement.TranslationPart())
                                        + (theRise * theAngle) * gp_Vec(theAxis.Direction()));
  const TopoDS_Face aTerminalCapSupport =
    TopoDS::Face(aFace.Moved(TopLoc_Location(aTerminalPlacement)));
  const TopoDS_Vertex aTorusRimTerminal =
    BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(1.0, theAngle)).Vertex();
  const TopoDS_Edge aComplementEdge = BRepSolidSweep::TorusPlaneTrim::MakeComplementEdge(
    aScaled,
    aFace,
    aTangency->Root.Face,
    aTorusRibbonFace,
    aTerminalCapSupport,
    theAxis,
    theRise,
    theAngle,
    aCapMeridian - aTorusSupport.FirstVParameter(),
    aTorusU,
    aTorusRimTerminal,
    aTerminalVertex,
    theTolerance,
    aProgress.Next());
  aRequire(!(aComplementEdge.IsNull()), "Could not construct complement edge");
  aRequire(BRepCheck_Analyzer(aComplementEdge).IsValid(), "Invalid complement edge");
  const TopoDS_Vertex aConeStart =
    BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(0.0, 0.0)).Vertex();
  const TopoDS_Vertex aConeEnd =
    BRepBuilderAPI_MakeVertex(aTorusRibbon->Value(0.0, theAngle)).Vertex();
  const TopoDS_Edge       aTorusInitial  = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                       aTorusRibbonFace,
                                                                       false,
                                                                       0.0,
                                                                       aTorusU,
                                                                       0.0,
                                                                       aJoinVertex,
                                                                       aConeStart,
                                                                       theTolerance);
  const TopoDS_Edge       aConeJoin      = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                       aTorusRibbonFace,
                                                                       true,
                                                                       0.0,
                                                                       0.0,
                                                                       theAngle,
                                                                       aConeStart,
                                                                       aConeEnd,
                                                                       theTolerance);
  const TopoDS_Edge       aTorusTerminal = FiniteTopology::MakeIsoEdge(aTorusRibbon,
                                                                       aTorusRibbonFace,
                                                                       false,
                                                                       theAngle,
                                                                       0.0,
                                                                       1.0,
                                                                       aConeEnd,
                                                                       aTorusRimTerminal,
                                                                       theTolerance);
  BRepBuilderAPI_MakeWire aTorusWire;
  for (const TopoDS_Edge& aBoundary :
       {TopoDS::Edge(aJoin.Reversed()), aTorusInitial, aConeJoin, aTorusTerminal, aComplementEdge})
  {
    aTorusWire.Add(aBoundary);
    aRequire(aTorusWire.IsDone(), "Could not construct torus wire");
  }
  aRequire(aTorusWire.Wire().Closed(), "Boundary wire did not close: torus wire");
  BRepBuilderAPI_MakeFace aTrimmedTorus(aTorusRibbon, aTorusWire.Wire(), true);
  aRequire(aTrimmedTorus.IsDone(), "Could not construct trimmed torus");
  aRequire(BRepCheck_Analyzer(aTrimmedTorus.Face()).IsValid(), "Invalid trimmed torus");
  // Split the original cap circle at the exact recontact vertices. The
  // endpoint skins consume the very same edges as the moving ribbons.
  gp_Circ aCapCircle;
  double  aCircleFirst = 0.0, aCircleLast = 0.0;
  bool    hasCircle = false;
  for (TopExp_Explorer anExplorer(aFace, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
  {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anExplorer.Current()));
    if (aCurve.GetType() == GeomAbs_Circle)
    {
      aRequire(!(hasCircle), "Front cap has multiple circular edges");
      hasCircle    = true;
      aCapCircle   = aCurve.Circle();
      aCircleFirst = aCurve.FirstParameter();
      aCircleLast  = aCurve.LastParameter();
    }
  }
  aRequire(hasCircle, "Front cap has no circular edge");
  const gp_Pnt        aCircleStart   = ElCLib::Value(aCircleFirst, aCapCircle);
  const gp_Pnt        aCircleEnd     = ElCLib::Value(aCircleLast, aCapCircle);
  const gp_Pnt        aP             = BRep_Tool::Pnt(aStartCorner);
  const gp_Pnt        aCenter        = aCapCircle.Location();
  const bool          isLowFirst     = aP.Distance(aCircleStart) < aP.Distance(aCircleEnd);
  const double        aLowParameter  = isLowFirst ? aCircleFirst : aCircleLast;
  const double        aHighParameter = isLowFirst ? aCircleLast : aCircleFirst;
  const TopoDS_Vertex aLowInitial =
    BRepBuilderAPI_MakeVertex(ElCLib::Value(aLowParameter, aCapCircle)).Vertex();
  const TopoDS_Vertex aHighTerminal =
    BRepBuilderAPI_MakeVertex(
      ElCLib::Value(aHighParameter, aCapCircle).Transformed(aTerminalPlacement))
      .Vertex();
  const TopoDS_Vertex aCenterTerminal =
    BRepBuilderAPI_MakeVertex(aCenter.Transformed(aTerminalPlacement)).Vertex();
  const auto aSplitArc =
    [&](const gp_Circ& theCircle, const TopoDS_Vertex& theFirst, const TopoDS_Vertex& theLast) {
      const auto aParameter = [&](const TopoDS_Vertex& theVertex) {
        double       aValue  = ElCLib::Parameter(theCircle, BRep_Tool::Pnt(theVertex));
        const double aPeriod = 2.0 * std::acos(-1.0);
        aValue += aPeriod * std::round((0.5 * (aCircleFirst + aCircleLast) - aValue) / aPeriod);
        return aValue;
      };
      const double aFirstParameter = aParameter(theFirst), aLastParameter = aParameter(theLast);
      const bool   isForward = aFirstParameter < aLastParameter;
      BRepBuilderAPI_MakeEdge aMaker(new Geom_Circle(theCircle),
                                     isForward ? theFirst : theLast,
                                     isForward ? theLast : theFirst,
                                     std::min(aFirstParameter, aLastParameter),
                                     std::max(aFirstParameter, aLastParameter));
      if (!aMaker.IsDone())
      {
        throw Standard_ConstructionError("Could not split source rim arc");
      }
      return isForward ? aMaker.Edge() : TopoDS::Edge(aMaker.Edge().Reversed());
    };
  const TopoDS_Edge anInitialRadial = BRepBuilderAPI_MakeEdge(aStartCorner, aLowInitial).Edge();
  const TopoDS_Edge anInitialRim    = aSplitArc(aCapCircle, aLowInitial, aRimVertex);
  const TopoDS_Edge aTerminalRadial =
    BRepBuilderAPI_MakeEdge(aCenterTerminal, aTerminalCorner).Edge();
  const TopoDS_Edge aTerminalRim =
    aSplitArc(aCapCircle.Transformed(aTerminalPlacement), aTorusRimTerminal, aHighTerminal);
  const TopoDS_Edge aTerminalHighRadial =
    BRepBuilderAPI_MakeEdge(aHighTerminal, aCenterTerminal).Edge();
  BRepBuilderAPI_MakeWire anInitialCapWire;
  for (const TopoDS_Edge& aBoundary : {anInitialRadial,
                                       anInitialRim,
                                       TopoDS::Edge(aPlanarRecontact.Reversed()),
                                       TopoDS::Edge(anInitialEdge.Reversed())})
  {
    anInitialCapWire.Add(aBoundary);
    aRequire(anInitialCapWire.IsDone(), "Could not construct initial cap wire");
  }
  aRequire(anInitialCapWire.Wire().Closed(), "Boundary wire did not close: initial cap wire");
  BRepBuilderAPI_MakeFace anInitialCap(aSurface.Plane(), anInitialCapWire.Wire(), true);
  aRequire(anInitialCap.IsDone(), "Could not construct initial cap");
  aRequire(BRepCheck_Analyzer(anInitialCap.Face()).IsValid(), "Invalid initial cap");
  BRepBuilderAPI_MakeWire aTerminalCapWire;
  for (const TopoDS_Edge& aBoundary : {aTerminalRadial,
                                       TopoDS::Edge(aTerminalEdge.Reversed()),
                                       TopoDS::Edge(aComplementEdge.Reversed()),
                                       aTerminalRim,
                                       aTerminalHighRadial})
  {
    aTerminalCapWire.Add(aBoundary);
    aRequire(aTerminalCapWire.IsDone(), "Could not construct terminal cap wire");
  }
  aRequire(aTerminalCapWire.Wire().Closed(), "Boundary wire did not close: terminal cap wire");
  BRepBuilderAPI_MakeFace aTerminalCap(BRepAdaptor_Surface(aTerminalCapSupport).Plane(),
                                       aTerminalCapWire.Wire(),
                                       true);
  aRequire(aTerminalCap.IsDone(), "Could not construct terminal cap");
  aRequire(BRepCheck_Analyzer(aTerminalCap.Face()).IsValid(), "Invalid terminal cap");
  const TopoDS_Face aSourceTorusFace = theSector.FrontTorus;
  aRequire(aSourceTorusFace.IsSame(aTangency->Root.Face),
           "Rounded sector shared topology does not match");
  const TopoDS_Face aTerminalTorusFace =
    TopoDS::Face(aSourceTorusFace.Moved(TopLoc_Location(aTerminalPlacement)));
  const auto     aDomain     = BRepSolidSweep::RectangularTorusTrim(aSourceTorusFace);
  const gp_Torus aSkinTorus  = BRepAdaptor_Surface(aSourceTorusFace).Torus();
  const gp_Torus aMovedTorus = BRepAdaptor_Surface(aTerminalTorusFace).Torus();
  // The sector's low and high angular bounds come from its original
  // trim, with the choice checked against the cap's canonical corners.
  const double aLowU = aDomain.U0, aHighU = aDomain.U1;
  aRequire((ElSLib::Value(aLowU, aDomain.V1, aSkinTorus).Distance(BRep_Tool::Pnt(aLowInitial)))
             < (theTolerance),
           "Rounded sector endpoint does not match the shared source boundary");
  aRequire((ElSLib::Value(aHighU, aDomain.V1, aMovedTorus).Distance(BRep_Tool::Pnt(aHighTerminal)))
             < (theTolerance),
           "Rounded sector endpoint does not match the shared source boundary");
  double aGeneratorU, aGeneratorV;
  ElSLib::Parameters(aSkinTorus, BRep_Tool::Pnt(aConeStart), aGeneratorU, aGeneratorV);
  aGeneratorU +=
    2.0 * std::acos(-1.0)
    * std::round((0.5 * (aDomain.U0 + aDomain.U1) - aGeneratorU) / (2.0 * std::acos(-1.0)));
  aRequire((aGeneratorU) > (aDomain.U0), "Revolved contact root lies outside the sector sides");
  aRequire((aGeneratorU) < (aDomain.U1), "Revolved contact root lies outside the sector sides");
  const TopoDS_Vertex aLowCone =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aLowU, aDomain.V0, aSkinTorus)).Vertex();
  const TopoDS_Vertex aHighCone =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aHighU, aDomain.V0, aMovedTorus)).Vertex();
  const TopoDS_Edge anInitialConeArc = FiniteTopology::MakeTorusIso(aSkinTorus,
                                                                    false,
                                                                    aDomain.V0,
                                                                    aLowU,
                                                                    aGeneratorU,
                                                                    aLowCone,
                                                                    aConeStart);
  const TopoDS_Edge anInitialSideArc = FiniteTopology::MakeTorusIso(aSkinTorus,
                                                                    true,
                                                                    aLowU,
                                                                    aDomain.V1,
                                                                    aDomain.V0,
                                                                    aLowInitial,
                                                                    aLowCone);
  const TopoDS_Edge aTerminalConeArc = FiniteTopology::MakeTorusIso(aMovedTorus,
                                                                    false,
                                                                    aDomain.V0,
                                                                    aGeneratorU,
                                                                    aHighU,
                                                                    aConeEnd,
                                                                    aHighCone);
  const TopoDS_Edge aTerminalSideArc = FiniteTopology::MakeTorusIso(aMovedTorus,
                                                                    true,
                                                                    aHighU,
                                                                    aDomain.V0,
                                                                    aDomain.V1,
                                                                    aHighCone,
                                                                    aHighTerminal);
  for (const TopoDS_Edge& anEdge :
       {anInitialConeArc, aTorusInitial, anInitialRim, anInitialSideArc})
  {
    aRequire(
      BRepSolidSweep::TorusPlaneTrim::AttachTorusPCurve(anEdge, aSourceTorusFace, theTolerance),
      "Could not attach exact revolved endpoint boundary pcurve");
  }
  for (const TopoDS_Edge& anEdge :
       {aTerminalConeArc, aTerminalSideArc, aTerminalRim, aTorusTerminal})
  {
    aRequire(
      BRepSolidSweep::TorusPlaneTrim::AttachTorusPCurve(anEdge, aTerminalTorusFace, theTolerance),
      "Could not attach exact revolved endpoint boundary pcurve");
  }
  BRepBuilderAPI_MakeWire anInitialTorusWire;
  for (const TopoDS_Edge& aBoundary : {anInitialConeArc,
                                       TopoDS::Edge(aTorusInitial.Reversed()),
                                       TopoDS::Edge(aFullFilletEdge.Reversed()),
                                       TopoDS::Edge(anInitialRim.Reversed()),
                                       anInitialSideArc})
  {
    anInitialTorusWire.Add(aBoundary);
    aRequire(anInitialTorusWire.IsDone(), "Could not construct initial torus wire");
  }
  BRepBuilderAPI_MakeWire aTerminalTorusWire;
  for (const TopoDS_Edge& aBoundary : {aTerminalConeArc,
                                       aTerminalSideArc,
                                       TopoDS::Edge(aTerminalRim.Reversed()),
                                       TopoDS::Edge(aTorusTerminal.Reversed())})
  {
    aTerminalTorusWire.Add(aBoundary);
    aRequire(aTerminalTorusWire.IsDone(), "Could not construct terminal torus wire");
  }
  aRequire(anInitialTorusWire.Wire().Closed(), "Boundary wire did not close: initial torus wire");
  aRequire(aTerminalTorusWire.Wire().Closed(), "Boundary wire did not close: terminal torus wire");
  const TopoDS_Face anInitialSkin =
    FiniteTopology::MakeSkin(aSourceTorusFace, anInitialTorusWire.Wire(), theTolerance);
  const TopoDS_Face aTerminalSkin =
    FiniteTopology::MakeSkin(aTerminalTorusFace, aTerminalTorusWire.Wire(), theTolerance);
  aRequire(BRepCheck_Analyzer(anInitialSkin).IsValid(), "Invalid initial skin");
  aRequire(BRepCheck_Analyzer(aTerminalSkin).IsValid(), "Invalid terminal skin");
  // Anchor endpoint orientation to the original outward source faces, and
  // orient each moving ribbon by the shared boundary use.
  TopoDS_Face anOrientedInitialCap  = anInitialCap.Face(),
              anOrientedTerminalCap = aTerminalCap.Face();
  anOrientedInitialCap.Orientation(aFace.Orientation());
  anOrientedTerminalCap.Orientation(aFace.Orientation());
  TopoDS_Face anOrientedInitialSkin = anInitialSkin, anOrientedTerminalSkin = aTerminalSkin;
  anOrientedInitialSkin.Orientation(aSourceTorusFace.Orientation());
  anOrientedTerminalSkin.Orientation(aSourceTorusFace.Orientation());
  TopoDS_Face anOrientedPlanarRibbon = aTrimmedFace.Face(),
              anOrientedTorusRibbon  = aTrimmedTorus.Face();
  if (FiniteTopology::EdgeUse(anOrientedPlanarRibbon, aPlanarRecontact)
      == FiniteTopology::EdgeUse(anOrientedInitialCap, aPlanarRecontact))
  {
    anOrientedPlanarRibbon.Reverse();
  }
  if (FiniteTopology::EdgeUse(anOrientedTorusRibbon, aJoin)
      == FiniteTopology::EdgeUse(anOrientedPlanarRibbon, aJoin))
  {
    anOrientedTorusRibbon.Reverse();
  }
  const std::array<TopoDS_Face, 6> aPatchFaces = {anOrientedPlanarRibbon,
                                                  anOrientedTorusRibbon,
                                                  anOrientedInitialCap,
                                                  anOrientedTerminalCap,
                                                  anOrientedInitialSkin,
                                                  anOrientedTerminalSkin};
  BRep_Builder                     aPatchBuilder;
  TopoDS_Shell                     aPatch;
  aPatchBuilder.MakeShell(aPatch);
  for (const TopoDS_Face& aPatchFace : aPatchFaces)
  {
    aRequire(BRepCheck_Analyzer(aPatchFace).IsValid(), "Invalid patch face");
    aPatchBuilder.Add(aPatch, aPatchFace);
  }
  if (theRange.UserBreak())
  {
    return std::nullopt;
  }
  return RoundedCapPatch{aPatch,
                         aTerminalPlacement,
                         aCenter,
                         aP,
                         aCenterTerminal,
                         aConeStart,
                         aConeEnd,
                         aLowCone,
                         aHighCone,
                         aStartCorner,
                         aConeJoin,
                         anInitialConeArc,
                         aTerminalConeArc,
                         anInitialSideArc,
                         aTerminalSideArc,
                         anInitialRadial,
                         aTerminalRadial,
                         aTerminalHighRadial,
                         anOuterEdge,
                         anOrientedPlanarRibbon,
                         anOrientedTorusRibbon};
}

struct RoundedSpindlePatch
{
  TopoDS_Face   RadialRibbon, SpindleRibbon;
  TopoDS_Vertex CenterInitial, BackCenterInitial, BackCenterTerminal;
  TopoDS_Edge   RadialInitial, SpindleInitial, SpindleBackJoin, SpindleTerminal;
};

//! Extend the rounded cap patch along the full exposed radial and spindle edges.
inline std::optional<RoundedSpindlePatch> BuildRoundedSpindlePatch(
  const TopoDS_Solid&          theSource,
  const RoundedSector&         theSector,
  const RoundedCapPatch&       theFront,
  const gp_Ax1&                theAxis,
  double                       theRise,
  double                       theAngle,
  double                       theTolerance,
  const Message_ProgressRange& theRange = {})
{
  Message_ProgressScope aProgress(theRange, "Build rounded sector radial and spindle ribbons", 2);
  const auto            aRequire = [](bool theCondition, const char* theMessage) {
    if (!theCondition)
    {
      throw Standard_ConstructionError(theMessage);
    }
  };
  BRepSolidSweep::OrbitIntersector anOracle(theSource, Precision::Confusion());
  const gp_Pnt&                    aCenter                = theFront.Center;
  const gp_Pnt&                    aP                     = theFront.RadialContact;
  const gp_Pnt&                    aBase                  = theSector.Back.Center;
  const gp_Trsf&                   aTerminalPlacement     = theFront.TerminalPlacement;
  const TopoDS_Vertex&             aCenterTerminal        = theFront.CenterTerminal;
  const TopoDS_Vertex&             aStartCorner           = theFront.StartCorner;
  const TopoDS_Edge&               anOuterEdge            = theFront.OuterEdge;
  const TopoDS_Edge&               aTerminalRadial        = theFront.TerminalRadial;
  const TopoDS_Face&               anOrientedPlanarRibbon = theFront.PlanarRibbon;
  const auto aCheckFullBand = [&](const occ::handle<Geom_Curve>& theGenerator) {
    for (int anIndex = 1; anIndex < 20; ++anIndex)
    {
      if (theRange.UserBreak())
      {
        return;
      }
      const double aU =
        theGenerator->FirstParameter()
        + (theGenerator->LastParameter() - theGenerator->FirstParameter()) * anIndex / 20.;
      const auto aBand = FiniteContactBand(
        anOracle.Occupied(theGenerator->Value(aU), theAxis, theRise, -theAngle, theAngle, true),
        theAngle);
      aRequire(aBand && std::abs(aBand->First) <= Precision::Confusion()
                 && std::abs(aBand->Last - theAngle) <= Precision::Confusion(),
               "Rounded sector generator has an additional finite trim");
    }
  };
  // The low front radial edge and the spindle edge are sharp contacts
  // with no finite-motion interruption. Carry the shared helix at P and
  // the exact endpoint radial edge into the adjacent two ribbons.
  const TopoDS_Vertex                  aCenterInitial = BRepBuilderAPI_MakeVertex(aCenter).Vertex();
  const occ::handle<Geom_TrimmedCurve> aRadialGenerator = GC_MakeSegment(aCenter, aP).Value();
  aCheckFullBand(aRadialGenerator);
  const double aRadialFirst  = aRadialGenerator->FirstParameter(),
               aRadialLast   = aRadialGenerator->LastParameter();
  const auto   aRadialRibbon = BRepSolidSweep::FitScrewContactRibbon(aRadialGenerator,
                                                                     theAxis,
                                                                     theRise,
                                                                     theAngle,
                                                                     0.05 * theTolerance,
                                                                     aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aRadialRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aRadialSupport =
    BRepBuilderAPI_MakeFace(aRadialRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(anOuterEdge,
                            aRadialSupport,
                            gp_Pnt2d(aRadialLast, 0.),
                            gp_Pnt2d(aRadialLast, theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aTerminalRadial,
                            aRadialSupport,
                            gp_Pnt2d(aRadialFirst, theAngle),
                            gp_Pnt2d(aRadialLast, theAngle),
                            theTolerance);
  const TopoDS_Edge aRadialInitial = FiniteTopology::MakeIsoEdge(aRadialRibbon,
                                                                 aRadialSupport,
                                                                 false,
                                                                 0.,
                                                                 aRadialFirst,
                                                                 aRadialLast,
                                                                 aCenterInitial,
                                                                 aStartCorner,
                                                                 theTolerance);
  const TopoDS_Edge aCenterJoin    = FiniteTopology::MakeIsoEdge(aRadialRibbon,
                                                                 aRadialSupport,
                                                                 true,
                                                                 aRadialFirst,
                                                                 0.,
                                                                 theAngle,
                                                                 aCenterInitial,
                                                                 aCenterTerminal,
                                                                 theTolerance);
  const TopoDS_Wire aRadialWire =
    FiniteTopology::MakeClosedWire({aRadialInitial,
                                    TopoDS::Edge(anOuterEdge.Reversed()),
                                    TopoDS::Edge(aTerminalRadial.Reversed()),
                                    TopoDS::Edge(aCenterJoin.Reversed())});
  BRepBuilderAPI_MakeFace aRadialFace(aRadialRibbon, aRadialWire, true);
  aRequire(aRadialFace.IsDone(), "Could not construct radial face");
  TopoDS_Face anOrientedRadial = aRadialFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedRadial, anOuterEdge)
      == FiniteTopology::EdgeUse(anOrientedPlanarRibbon, anOuterEdge))
  {
    anOrientedRadial.Reverse();
  }
  const TopoDS_Vertex aBackCenterInitial = BRepBuilderAPI_MakeVertex(aBase).Vertex();
  const TopoDS_Vertex aBackCenterTerminal =
    BRepBuilderAPI_MakeVertex(aBase.Transformed(aTerminalPlacement)).Vertex();
  const occ::handle<Geom_TrimmedCurve> aSpindleGenerator = GC_MakeSegment(aCenter, aBase).Value();
  aCheckFullBand(aSpindleGenerator);
  const double aSpindleFirst  = aSpindleGenerator->FirstParameter(),
               aSpindleLast   = aSpindleGenerator->LastParameter();
  const auto   aSpindleRibbon = BRepSolidSweep::FitScrewContactRibbon(aSpindleGenerator,
                                                                      theAxis,
                                                                      theRise,
                                                                      theAngle,
                                                                      0.05 * theTolerance,
                                                                      aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aSpindleRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aSpindleRibbonSupport =
    BRepBuilderAPI_MakeFace(aSpindleRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(aCenterJoin,
                            aSpindleRibbonSupport,
                            gp_Pnt2d(aSpindleFirst, 0.),
                            gp_Pnt2d(aSpindleFirst, theAngle),
                            theTolerance);
  const TopoDS_Edge aSpindleInitial  = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                   aSpindleRibbonSupport,
                                                                   false,
                                                                   0.,
                                                                   aSpindleFirst,
                                                                   aSpindleLast,
                                                                   aCenterInitial,
                                                                   aBackCenterInitial,
                                                                   theTolerance);
  const TopoDS_Edge aSpindleBackJoin = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                   aSpindleRibbonSupport,
                                                                   true,
                                                                   aSpindleLast,
                                                                   0.,
                                                                   theAngle,
                                                                   aBackCenterInitial,
                                                                   aBackCenterTerminal,
                                                                   theTolerance);
  const TopoDS_Edge aSpindleTerminal = FiniteTopology::MakeIsoEdge(aSpindleRibbon,
                                                                   aSpindleRibbonSupport,
                                                                   false,
                                                                   theAngle,
                                                                   aSpindleLast,
                                                                   aSpindleFirst,
                                                                   aBackCenterTerminal,
                                                                   aCenterTerminal,
                                                                   theTolerance);
  const TopoDS_Wire aSpindleWire     = FiniteTopology::MakeClosedWire(
    {aSpindleInitial, aSpindleBackJoin, aSpindleTerminal, TopoDS::Edge(aCenterJoin.Reversed())});
  BRepBuilderAPI_MakeFace aSpindleFace(aSpindleRibbon, aSpindleWire, true);
  aRequire(aSpindleFace.IsDone(), "Could not construct spindle face");
  TopoDS_Face anOrientedSpindle = aSpindleFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedSpindle, aCenterJoin)
      == FiniteTopology::EdgeUse(anOrientedRadial, aCenterJoin))
  {
    anOrientedSpindle.Reverse();
  }
  return RoundedSpindlePatch{anOrientedRadial,
                             anOrientedSpindle,
                             aCenterInitial,
                             aBackCenterInitial,
                             aBackCenterTerminal,
                             aRadialInitial,
                             aSpindleInitial,
                             aSpindleBackJoin,
                             aSpindleTerminal};
}

struct RoundedConePatch
{
  TopoDS_Face   Ribbon;
  TopoDS_Edge   Initial, FarJoin, Terminal;
  TopoDS_Vertex FarStart, FarEnd;
};

//! Build the full finite cone ribbon from the rounded cap's shared generator
//! boundary to the opposite end of the supplied, finite contact generator.
inline std::optional<RoundedConePatch> BuildRoundedConePatch(
  const RoundedCapPatch&                theFront,
  const occ::handle<Geom_BSplineCurve>& theGenerator,
  const gp_Ax1&                         theAxis,
  double                                theRise,
  double                                theAngle,
  double                                theTolerance,
  const Message_ProgressRange&          theRange = {})
{
  Message_ProgressScope aProgress(theRange, "Build rounded sector cone ribbon", 1);
  const auto            aRequire = [](bool theCondition, const char* theMessage) {
    if (!theCondition)
    {
      throw Standard_ConstructionError(theMessage);
    }
  };
  const TopoDS_Vertex& aConeStart            = theFront.ConeStart;
  const TopoDS_Vertex& aConeEnd              = theFront.ConeEnd;
  const TopoDS_Edge&   aConeJoin             = theFront.ConeJoin;
  const TopoDS_Face&   anOrientedTorusRibbon = theFront.TorusRibbon;
  const double         aConeBackU            = theGenerator->FirstParameter(),
                       aConeFrontU           = theGenerator->LastParameter();
  aRequire((theGenerator->Value(aConeFrontU).Distance(BRep_Tool::Pnt(aConeStart)))
             < (0.1 * theTolerance),
           "Rounded sector analytical boundary does not match the shared point");
  const auto aConeRibbon = BRepSolidSweep::FitScrewContactRibbon(theGenerator,
                                                                 theAxis,
                                                                 theRise,
                                                                 theAngle,
                                                                 0.05 * theTolerance,
                                                                 aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aConeRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aConeRibbonSupport =
    BRepBuilderAPI_MakeFace(aConeRibbon, Precision::Confusion()).Face();
  // Synchronize an existing boundary with a second ribbon iso. The two
  // Hermite fits use the same exact screw trajectory and bounded error.
  FiniteTopology::AttachIso(aConeJoin,
                            aConeRibbonSupport,
                            gp_Pnt2d(aConeFrontU, 0.),
                            gp_Pnt2d(aConeFrontU, theAngle),
                            theTolerance);
  const TopoDS_Vertex aBackGeneratorStart =
    BRepBuilderAPI_MakeVertex(aConeRibbon->Value(aConeBackU, 0.)).Vertex();
  const TopoDS_Vertex aBackGeneratorEnd =
    BRepBuilderAPI_MakeVertex(aConeRibbon->Value(aConeBackU, theAngle)).Vertex();
  const TopoDS_Edge       aConeInitial  = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                      aConeRibbonSupport,
                                                                      false,
                                                                      0.,
                                                                      aConeFrontU,
                                                                      aConeBackU,
                                                                      aConeStart,
                                                                      aBackGeneratorStart,
                                                                      theTolerance);
  const TopoDS_Edge       aConeBackJoin = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                      aConeRibbonSupport,
                                                                      true,
                                                                      aConeBackU,
                                                                      0.,
                                                                      theAngle,
                                                                      aBackGeneratorStart,
                                                                      aBackGeneratorEnd,
                                                                      theTolerance);
  const TopoDS_Edge       aConeTerminal = FiniteTopology::MakeIsoEdge(aConeRibbon,
                                                                      aConeRibbonSupport,
                                                                      false,
                                                                      theAngle,
                                                                      aConeBackU,
                                                                      aConeFrontU,
                                                                      aBackGeneratorEnd,
                                                                      aConeEnd,
                                                                      theTolerance);
  BRepBuilderAPI_MakeWire aConeRibbonWire;
  for (const TopoDS_Edge& aBoundary :
       {aConeInitial, aConeBackJoin, aConeTerminal, TopoDS::Edge(aConeJoin.Reversed())})
  {
    aConeRibbonWire.Add(aBoundary);
    aRequire(aConeRibbonWire.IsDone(), "Could not construct cone ribbon wire");
  }
  aRequire(aConeRibbonWire.Wire().Closed(), "Boundary wire did not close: cone ribbon wire");
  BRepBuilderAPI_MakeFace aConeFace(aConeRibbon, aConeRibbonWire.Wire(), true);
  aRequire(aConeFace.IsDone(), "Could not construct cone face");
  TopoDS_Face anOrientedCone = aConeFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedCone, aConeJoin)
      == FiniteTopology::EdgeUse(anOrientedTorusRibbon, aConeJoin))
  {
    anOrientedCone.Reverse();
  }
  aRequire(BRepCheck_Analyzer(anOrientedCone).IsValid(), "Invalid oriented cone");
  return RoundedConePatch{anOrientedCone,
                          aConeInitial,
                          aConeBackJoin,
                          aConeTerminal,
                          aBackGeneratorStart,
                          aBackGeneratorEnd};
}

inline TopoDS_Solid BuildRoundedSectorEnvelope(const TopoDS_Solid&          theSource,
                                               const RoundedSector&         theSector,
                                               const gp_Ax1&                theAxis,
                                               double                       theRise,
                                               double                       theAngle,
                                               double                       theTolerance,
                                               const Message_ProgressRange& theRange = {})
{
  Message_ProgressScope aProgress(theRange, "Build finite rounded sector envelope", 21);
  const auto            aRequire = [&](bool theCondition, const char* theMessage) {
    if (!theCondition)
    {
      throw Standard_ConstructionError(theMessage);
    }
  };
  if (theRange.UserBreak())
  {
    return {};
  }
  const double                     aPi      = std::acos(-1.);
  const gp_Pnt                     aBase    = theSector.Back.Center;
  const double                     aBack    = theSector.Back.Radius;
  const gp_Dir                     aSpindle = theSector.Spindle.Direction();
  BRepSolidSweep::OrbitIntersector anOracle(theSource, Precision::Confusion());
  const auto aVelocity = BRepSolidSweep::ContactVelocity::Screw(theAxis, theRise);
  aRequire(HasRoundedSectorSideSigns(theSector, aVelocity),
           "Rounded sector side normal velocity changes sign");
  const auto aFront = BuildRoundedCapPatch(theSource,
                                           theSector,
                                           theAxis,
                                           theRise,
                                           theAngle,
                                           theTolerance,
                                           aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(aFront.has_value(), "Could not build folded cap patch");
  TopoDS_Shell         aPatch = aFront->Shell;
  BRep_Builder         aPatchBuilder;
  const gp_Trsf&       aTerminalPlacement  = aFront->TerminalPlacement;
  const TopoDS_Vertex& aLowCone            = aFront->LowCone;
  const TopoDS_Vertex& aHighCone           = aFront->HighCone;
  const TopoDS_Edge&   anInitialConeArc    = aFront->InitialConeArc;
  const TopoDS_Edge&   aTerminalConeArc    = aFront->TerminalConeArc;
  const TopoDS_Edge&   anInitialSideArc    = aFront->InitialSideArc;
  const TopoDS_Edge&   aTerminalSideArc    = aFront->TerminalSideArc;
  const TopoDS_Edge&   anInitialRadial     = aFront->InitialRadial;
  const TopoDS_Edge&   aTerminalHighRadial = aFront->TerminalHighRadial;
  // Extend the patch across the smooth cone and its exact endpoint skins.
  const TopoDS_Face aConeSource = theSector.Cone;
  const TopoDS_Face aConeMoved =
    TopoDS::Face(aConeSource.Moved(TopLoc_Location(aTerminalPlacement)));
  const auto    aConeDomain       = BRepSolidSweep::RectangularRevolvedTrim(aConeSource);
  const gp_Cone aConeSupport      = BRepAdaptor_Surface(aConeSource).Cone();
  const gp_Cone aConeMovedSupport = BRepAdaptor_Surface(aConeMoved).Cone();
  const auto    aConeGenerators   = BRepSolidSweep::FitRevolvedGenerators(aConeSource,
                                                                          aVelocity,
                                                                          0.05 * theTolerance,
                                                                          513,
                                                                          aProgress.Next());
  aRequire((aConeGenerators.size()) == (1u), "Unexpected number of cone generators");
  const auto aConeGenerator = aConeGenerators.front();
  for (int anIndex = 1; anIndex < 20; ++anIndex)
  {
    if (theRange.UserBreak())
    {
      return {};
    }
    const double aV         = aConeDomain.V0 + (aConeDomain.V1 - aConeDomain.V0) * anIndex / 20.;
    int          aRootCount = 0;
    for (const auto& aRoot : RevolvedScrewContactRoots(aConeSource, theAxis, theRise, aV))
    {
      if (!aRoot)
      {
        continue;
      }
      ++aRootCount;
      const auto aBand =
        FiniteContactBand(anOracle.Occupied(ElSLib::Value(*aRoot, aV, aConeSupport),
                                            theAxis,
                                            theRise,
                                            -theAngle,
                                            theAngle,
                                            true),
                          theAngle);
      aRequire(aBand && std::abs(aBand->First) <= Precision::Confusion()
                 && std::abs(aBand->Last - theAngle) <= Precision::Confusion(),
               "Cone contact has an additional finite trim");
    }
    aRequire(aRootCount == 1, "Cone contact changes branch count");
  }
  const auto aConePatch = BuildRoundedConePatch(*aFront,
                                                aConeGenerator,
                                                theAxis,
                                                theRise,
                                                theAngle,
                                                theTolerance,
                                                aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(aConePatch.has_value(), "Could not build full cone ribbon");
  const TopoDS_Face&   anOrientedCone      = aConePatch->Ribbon;
  const TopoDS_Edge&   aConeInitial        = aConePatch->Initial;
  const TopoDS_Edge&   aConeBackJoin       = aConePatch->FarJoin;
  const TopoDS_Edge&   aConeTerminal       = aConePatch->Terminal;
  const TopoDS_Vertex& aBackGeneratorStart = aConePatch->FarStart;
  const TopoDS_Vertex& aBackGeneratorEnd   = aConePatch->FarEnd;
  double               aConeBackAzimuth, aConeBackMeridian;
  ElSLib::Parameters(aConeSupport,
                     BRep_Tool::Pnt(aBackGeneratorStart),
                     aConeBackAzimuth,
                     aConeBackMeridian);
  aConeBackAzimuth +=
    2. * aPi
    * std::round((0.5 * (aConeDomain.U0 + aConeDomain.U1) - aConeBackAzimuth) / (2. * aPi));
  aRequire((aConeBackAzimuth) > (aConeDomain.U0),
           "Revolved contact root lies outside the sector sides");
  aRequire((aConeBackAzimuth) < (aConeDomain.U1),
           "Revolved contact root lies outside the sector sides");
  aRequire(std::abs((aConeBackMeridian) - (aConeDomain.V0)) <= (theTolerance),
           "Revolved contact root does not meet the expected meridian");
  const TopoDS_Vertex aLowBackCone =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aConeDomain.U0, aConeDomain.V0, aConeSupport)).Vertex();
  const TopoDS_Vertex aHighBackCone =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aConeDomain.U1, aConeDomain.V0, aConeMovedSupport))
      .Vertex();
  aRequire(
    (ElSLib::Value(aConeDomain.U0, aConeDomain.V1, aConeSupport).Distance(BRep_Tool::Pnt(aLowCone)))
      < (theTolerance),
    "Rounded sector endpoint does not match the shared source boundary");
  aRequire((ElSLib::Value(aConeDomain.U1, aConeDomain.V1, aConeMovedSupport)
              .Distance(BRep_Tool::Pnt(aHighCone)))
             < (theTolerance),
           "Rounded sector endpoint does not match the shared source boundary");
  const occ::handle<Geom_ConicalSurface> anInitialConeSupport =
    new Geom_ConicalSurface(aConeSupport);
  const occ::handle<Geom_ConicalSurface> aTerminalConeSupport =
    new Geom_ConicalSurface(aConeMovedSupport);
  const TopoDS_Edge anInitialBackArc =
    BRepBuilderAPI_MakeEdge(anInitialConeSupport->VIso(aConeDomain.V0),
                            aLowBackCone,
                            aBackGeneratorStart,
                            aConeDomain.U0,
                            aConeBackAzimuth)
      .Edge();
  const TopoDS_Edge aTerminalBackArc =
    BRepBuilderAPI_MakeEdge(aTerminalConeSupport->VIso(aConeDomain.V0),
                            aBackGeneratorEnd,
                            aHighBackCone,
                            aConeBackAzimuth,
                            aConeDomain.U1)
      .Edge();
  const TopoDS_Edge anInitialConeSide = BRepBuilderAPI_MakeEdge(aLowCone, aLowBackCone).Edge();
  const TopoDS_Edge aTerminalConeSide = BRepBuilderAPI_MakeEdge(aHighBackCone, aHighCone).Edge();
  for (const TopoDS_Edge& anEdge :
       {anInitialBackArc, aConeInitial, anInitialConeArc, anInitialConeSide})
  {
    aRequire(
      BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aConeSource, theTolerance),
      "Could not attach exact revolved endpoint boundary pcurve");
  }
  for (const TopoDS_Edge& anEdge :
       {aTerminalBackArc, aTerminalConeSide, aTerminalConeArc, aConeTerminal})
  {
    aRequire(BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aConeMoved, theTolerance),
             "Could not attach exact revolved endpoint boundary pcurve");
  }
  const TopoDS_Wire anInitialConeWire =
    FiniteTopology::MakeClosedWire({anInitialBackArc,
                                    TopoDS::Edge(aConeInitial.Reversed()),
                                    TopoDS::Edge(anInitialConeArc.Reversed()),
                                    anInitialConeSide});
  const TopoDS_Wire aTerminalConeWire =
    FiniteTopology::MakeClosedWire({aTerminalBackArc,
                                    aTerminalConeSide,
                                    TopoDS::Edge(aTerminalConeArc.Reversed()),
                                    TopoDS::Edge(aConeTerminal.Reversed())});
  TopoDS_Face anInitialConeSkin =
                FiniteTopology::MakeSkin(aConeSource, anInitialConeWire, theTolerance),
              aTerminalConeSkin =
                FiniteTopology::MakeSkin(aConeMoved, aTerminalConeWire, theTolerance);
  anInitialConeSkin.Orientation(aConeSource.Orientation());
  aTerminalConeSkin.Orientation(aConeMoved.Orientation());
  aRequire(BRepCheck_Analyzer(anInitialConeSkin).IsValid(), "Invalid initial cone skin");
  aRequire(BRepCheck_Analyzer(aTerminalConeSkin).IsValid(), "Invalid terminal cone skin");
  const auto aSpindlePatch = BuildRoundedSpindlePatch(theSource,
                                                      theSector,
                                                      *aFront,
                                                      theAxis,
                                                      theRise,
                                                      theAngle,
                                                      theTolerance,
                                                      aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(aSpindlePatch.has_value(), "Could not build full radial and spindle ribbons");
  const TopoDS_Face&   anOrientedRadial    = aSpindlePatch->RadialRibbon;
  const TopoDS_Face&   anOrientedSpindle   = aSpindlePatch->SpindleRibbon;
  const TopoDS_Vertex& aBackCenterInitial  = aSpindlePatch->BackCenterInitial;
  const TopoDS_Vertex& aBackCenterTerminal = aSpindlePatch->BackCenterTerminal;
  const TopoDS_Edge&   aRadialInitial      = aSpindlePatch->RadialInitial;
  const TopoDS_Edge&   aSpindleInitial     = aSpindlePatch->SpindleInitial;
  const TopoDS_Edge&   aSpindleBackJoin    = aSpindlePatch->SpindleBackJoin;
  const TopoDS_Edge&   aSpindleTerminal    = aSpindlePatch->SpindleTerminal;
  // Both radial side planes keep the complete source region at one end.
  // Split their back edges at the actual normal-velocity roots so the
  // next contact patches can reuse these boundaries without sewing.
  const TopoDS_Face& aBackTorusFace = theSector.BackTorus;
  const TopoDS_Face& aBackPlaneFace = theSector.BackCap;
  const TopoDS_Face& aLowSideFace   = theSector.LowSide;
  const TopoDS_Face& aHighSideFace  = theSector.HighSide;
  const TopoDS_Face  aBackTorusMoved =
    TopoDS::Face(aBackTorusFace.Moved(TopLoc_Location(aTerminalPlacement)));
  const TopoDS_Face aHighSideMoved =
    TopoDS::Face(aHighSideFace.Moved(TopLoc_Location(aTerminalPlacement)));
  const auto     aBackDomain     = BRepSolidSweep::RectangularTorusTrim(aBackTorusFace);
  const gp_Torus aBackTorus      = BRepAdaptor_Surface(aBackTorusFace).Torus();
  const gp_Torus aBackMovedTorus = BRepAdaptor_Surface(aBackTorusMoved).Torus();
  aRequire((ElSLib::Value(aBackDomain.U0, aBackDomain.V1, aBackTorus)
              .Distance(BRep_Tool::Pnt(aLowBackCone)))
             < (theTolerance),
           "Rounded sector endpoint does not match the shared source boundary");
  aRequire((ElSLib::Value(aBackDomain.U1, aBackDomain.V1, aBackMovedTorus)
              .Distance(BRep_Tool::Pnt(aHighBackCone)))
             < (theTolerance),
           "Rounded sector endpoint does not match the shared source boundary");
  const double aLowBackFilletV  = BRepSolidSweep::RoundedSectorTorusSideContact(aBackTorusFace,
                                                                                aBackDomain,
                                                                                aVelocity,
                                                                                aBackDomain.U0),
               aHighBackFilletV = BRepSolidSweep::RoundedSectorTorusSideContact(aBackTorusFace,
                                                                                aBackDomain,
                                                                                aVelocity,
                                                                                aBackDomain.U1);
  const TopoDS_Vertex aLowBackFillet =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U0, aLowBackFilletV, aBackTorus)).Vertex();
  const TopoDS_Vertex aHighBackFillet =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U1, aHighBackFilletV, aBackMovedTorus))
      .Vertex();
  const TopoDS_Vertex aLowBackRim =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U0, aBackDomain.V0, aBackTorus)).Vertex();
  const TopoDS_Vertex aHighBackRim =
    BRepBuilderAPI_MakeVertex(ElSLib::Value(aBackDomain.U1, aBackDomain.V0, aBackMovedTorus))
      .Vertex();
  const gp_Vec aBackNormal(aSpindle.Reversed());
  const double aBackCenterSpeed = aBackNormal.Dot(aVelocity.At(aBase));
  const double aLowBackSpeed    = aBackNormal.Dot(aVelocity.At(BRep_Tool::Pnt(aLowBackRim)));
  aRequire((aBackCenterSpeed * aLowBackSpeed) < (0.), "Back radial contact is not isolated");
  const double        aBackRadialFraction = aBackCenterSpeed / (aBackCenterSpeed - aLowBackSpeed);
  const TopoDS_Vertex aLowBackRadial =
    BRepBuilderAPI_MakeVertex(
      aBase.Translated(aBackRadialFraction * gp_Vec(aBase, BRep_Tool::Pnt(aLowBackRim))))
      .Vertex();
  const TopoDS_Edge anInitialBackFilletSide  = FiniteTopology::MakeTorusIso(aBackTorus,
                                                                            true,
                                                                            aBackDomain.U0,
                                                                            aBackDomain.V1,
                                                                            aLowBackFilletV,
                                                                            aLowBackCone,
                                                                            aLowBackFillet);
  const TopoDS_Edge anInitialBackFilletSharp = FiniteTopology::MakeTorusIso(aBackTorus,
                                                                            true,
                                                                            aBackDomain.U0,
                                                                            aLowBackFilletV,
                                                                            aBackDomain.V0,
                                                                            aLowBackFillet,
                                                                            aLowBackRim);
  const TopoDS_Edge anInitialBackRadialSharp =
    BRepBuilderAPI_MakeEdge(aLowBackRim, aLowBackRadial).Edge();
  const TopoDS_Edge anInitialBackRadial =
    BRepBuilderAPI_MakeEdge(aLowBackRadial, aBackCenterInitial).Edge();
  const TopoDS_Edge aTerminalBackFilletSide  = FiniteTopology::MakeTorusIso(aBackMovedTorus,
                                                                            true,
                                                                            aBackDomain.U1,
                                                                            aHighBackFilletV,
                                                                            aBackDomain.V1,
                                                                            aHighBackFillet,
                                                                            aHighBackCone);
  const TopoDS_Edge aTerminalBackFilletSharp = FiniteTopology::MakeTorusIso(aBackMovedTorus,
                                                                            true,
                                                                            aBackDomain.U1,
                                                                            aBackDomain.V0,
                                                                            aHighBackFilletV,
                                                                            aHighBackRim,
                                                                            aHighBackFillet);
  const TopoDS_Edge aTerminalBackRadial =
    BRepBuilderAPI_MakeEdge(aBackCenterTerminal, aHighBackRim).Edge();
  const TopoDS_Wire aLowSideWire =
    FiniteTopology::MakeClosedWire({aRadialInitial,
                                    anInitialRadial,
                                    anInitialSideArc,
                                    anInitialConeSide,
                                    anInitialBackFilletSide,
                                    anInitialBackFilletSharp,
                                    anInitialBackRadialSharp,
                                    anInitialBackRadial,
                                    TopoDS::Edge(aSpindleInitial.Reversed())});
  const TopoDS_Wire aHighSideWire =
    FiniteTopology::MakeClosedWire({aTerminalBackRadial,
                                    aTerminalBackFilletSharp,
                                    aTerminalBackFilletSide,
                                    aTerminalConeSide,
                                    aTerminalSideArc,
                                    aTerminalHighRadial,
                                    TopoDS::Edge(aSpindleTerminal.Reversed())});
  BRepBuilderAPI_MakeFace aLowSide(BRepAdaptor_Surface(aLowSideFace).Plane(), aLowSideWire, true);
  BRepBuilderAPI_MakeFace aHighSide(BRepAdaptor_Surface(aHighSideMoved).Plane(),
                                    aHighSideWire,
                                    true);
  aRequire(aLowSide.IsDone(), "Could not construct low side");
  aRequire(aHighSide.IsDone(), "Could not construct high side");
  TopoDS_Face anOrientedLowSide = aLowSide.Face(), anOrientedHighSide = aHighSide.Face();
  anOrientedLowSide.Orientation(aLowSideFace.Orientation());
  anOrientedHighSide.Orientation(aHighSideMoved.Orientation());
  aRequire(BRepCheck_Analyzer(anOrientedLowSide).IsValid(), "Invalid oriented low side");
  aRequire(BRepCheck_Analyzer(anOrientedHighSide).IsValid(), "Invalid oriented high side");
  for (const TopoDS_Face& aFacePatch : {anOrientedCone,
                                        anInitialConeSkin,
                                        aTerminalConeSkin,
                                        anOrientedRadial,
                                        anOrientedSpindle,
                                        anOrientedLowSide,
                                        anOrientedHighSide})
  {
    aPatchBuilder.Add(aPatch, aFacePatch);
  }
  // The first back sharp contact is bounded by its start radial edge,
  // the exact helix of the back rim corner, and the planar recontact.
  const gp_Pnt aBackRoot = BRep_Tool::Pnt(aLowBackRadial), aBackRim = BRep_Tool::Pnt(aLowBackRim);
  const BRepAdaptor_Surface                        aBackPlaneSupport(aBackPlaneFace);
  const BRepSolidSweep::SharpPlaneTrim::LineBranch aBackLine(aBackRoot,
                                                             aBackRim,
                                                             aBackPlaneSupport.Plane(),
                                                             theAxis,
                                                             theRise);
  const auto                                       aBackRimBand = BRepSolidSweep::FiniteContactBand(
    anOracle.Occupied(aBackRim, theAxis, theRise, -theAngle, theAngle, true),
    theAngle);
  aRequire(aBackRimBand.has_value(), "Could not resolve back rim band");
  aRequire(std::abs((aBackRimBand->First) - (0.)) <= (Precision::Confusion()),
           "Unexpected finite visibility band at rounded sector contact");
  const auto aBackRimVisit = BRepSolidSweep::RoundedSectorPlaneVisit(anOracle,
                                                                     aBackPlaneFace,
                                                                     aBackRim,
                                                                     theAxis,
                                                                     theRise,
                                                                     theAngle,
                                                                     Precision::Confusion(),
                                                                     true);
  double     aLo = aBackRimVisit.First, aHi = aBackRimVisit.Last;
  using BRepSolidSweep::TorusPlaneTrim::Jet;
  aRequire((aBackLine.Evaluate(Jet(aLo)).Fraction.Value.High) < (1.),
           "Rounded sector analytical boundary does not match the shared point");
  aRequire((aBackLine.Evaluate(Jet(aHi)).Fraction.Value.Low) > (1.),
           "Rounded sector analytical boundary does not match the shared point");
  for (int anIndex = 0; anIndex < 60; ++anIndex)
  {
    const double aMid = 0.5 * (aLo + aHi);
    if (aBackLine.Evaluate(Jet(aMid)).Fraction.Value.Mid() < 1.)
    {
      aLo = aMid;
    }
    else
    {
      aHi = aMid;
    }
  }
  const double                         aBackEntry = 0.5 * (aLo + aHi);
  const occ::handle<Geom_TrimmedCurve> aBackLineGenerator =
    GC_MakeSegment(aBackRoot, aBackRim).Value();
  const double aBackU0         = aBackLineGenerator->FirstParameter(),
               aBackU1         = aBackLineGenerator->LastParameter();
  const auto   aBackLineRibbon = BRepSolidSweep::FitScrewContactRibbon(aBackLineGenerator,
                                                                       theAxis,
                                                                       theRise,
                                                                       theAngle,
                                                                       0.05 * theTolerance,
                                                                       aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aBackLineRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aBackLineRibbonSupport =
    BRepBuilderAPI_MakeFace(aBackLineRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(anInitialBackRadialSharp,
                            aBackLineRibbonSupport,
                            gp_Pnt2d(aBackU1, 0.),
                            gp_Pnt2d(aBackU0, 0.),
                            theTolerance);
  const TopoDS_Vertex aBackRimEntry =
    BRepBuilderAPI_MakeVertex(aBackRim.Rotated(theAxis, aBackEntry)
                                .Translated((aBackEntry * theRise) * gp_Vec(theAxis.Direction())))
      .Vertex();
  const TopoDS_Edge aBackRimHelix = FiniteTopology::MakeIsoEdge(aBackLineRibbon,
                                                                aBackLineRibbonSupport,
                                                                true,
                                                                aBackU1,
                                                                0.,
                                                                aBackEntry,
                                                                aLowBackRim,
                                                                aBackRimEntry,
                                                                theTolerance);
  const TopoDS_Edge aBackLineRecontact =
    BRepSolidSweep::SharpPlaneTrim::MakeLineEntryEdge(aBackLine,
                                                      aBackLineRibbonSupport,
                                                      aBackPlaneFace,
                                                      aBackU0,
                                                      aBackU1,
                                                      aBackEntry,
                                                      aLowBackRadial,
                                                      aBackRimEntry,
                                                      theTolerance,
                                                      aProgress.Next());
  aRequire(!(aBackLineRecontact.IsNull()), "Could not construct back line recontact");
  aRequire(BRepCheck_Analyzer(aBackLineRecontact).IsValid(), "Invalid back line recontact");
  const TopoDS_Wire aBackLineWire = FiniteTopology::MakeClosedWire(
    {anInitialBackRadialSharp, aBackLineRecontact, TopoDS::Edge(aBackRimHelix.Reversed())});
  BRepBuilderAPI_MakeFace aBackLineFace(aBackLineRibbon, aBackLineWire, true);
  aRequire(aBackLineFace.IsDone(), "Could not construct back line face");
  TopoDS_Face anOrientedBackLine = aBackLineFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedBackLine, anInitialBackRadialSharp)
      == FiniteTopology::EdgeUse(anOrientedLowSide, anInitialBackRadialSharp))
  {
    anOrientedBackLine.Reverse();
  }
  aRequire(BRepCheck_Analyzer(anOrientedBackLine).IsValid(), "Invalid oriented back line");
  aPatchBuilder.Add(aPatch, anOrientedBackLine);
  // Both short back fillet contacts have isolated nonzero plane visits.
  // Preserve their original angle as the ribbon's first parameter.
  const TopoDS_Face aBackPlaneMoved =
    TopoDS::Face(aBackPlaneFace.Moved(TopLoc_Location(aTerminalPlacement)));
  const double  aBackV0    = aBackDomain.V0;
  const gp_Circ aLowCircle = BRepAdaptor_Curve(anInitialBackFilletSharp).Circle();
  const gp_Circ aHighCircle =
    BRepAdaptor_Curve(aTerminalBackFilletSharp).Circle().Transformed(aTerminalPlacement.Inverted());
  const BRepSolidSweep::SharpPlaneTrim::CircleGenerator aLowArc(aLowCircle,
                                                                aBackV0,
                                                                aLowBackFilletV),
    aHighArc(aHighCircle, aBackV0, aHighBackFilletV);
  const auto aLowArcVisit  = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                   aBackPlaneFace,
                                                                   aLowArc,
                                                                   aBackV0,
                                                                   aLowBackFilletV,
                                                                   theAxis,
                                                                   theRise,
                                                                   theAngle,
                                                                   Precision::Confusion(),
                                                                   true);
  const auto aHighArcVisit = BRepSolidSweep::RoundedSectorArcVisit(anOracle,
                                                                   aBackPlaneFace,
                                                                   aHighArc,
                                                                   aBackV0,
                                                                   aHighBackFilletV,
                                                                   theAxis,
                                                                   theRise,
                                                                   theAngle,
                                                                   Precision::Confusion(),
                                                                   false);
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aLowArcBranch(aLowArc,
                                                                          aBackPlaneSupport.Plane(),
                                                                          theAxis,
                                                                          theRise,
                                                                          aLowArcVisit.First,
                                                                          aLowArcVisit.Last);
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aHighArcBranch(
    aHighArc,
    aBackPlaneSupport.Plane(),
    theAxis,
    theRise,
    aHighArcVisit.First,
    aHighArcVisit.Last);
  const double aLowArcEnd    = aLowArcBranch.Root(aLowBackFilletV),
               aHighArcStart = aHighArcBranch.Root(aBackV0),
               aHighArcEnd   = aHighArcBranch.Root(aHighBackFilletV);
  const auto aLowArcRibbon = BRepSolidSweep::FitScrewContactRibbon(aLowArc.Fit(0.05 * theTolerance),
                                                                   theAxis,
                                                                   theRise,
                                                                   theAngle,
                                                                   0.05 * theTolerance,
                                                                   aProgress.Next());
  const auto aHighArcRibbon =
    BRepSolidSweep::FitScrewContactRibbon(aHighArc.Fit(0.05 * theTolerance),
                                          theAxis,
                                          theRise,
                                          theAngle,
                                          0.05 * theTolerance,
                                          aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aLowArcRibbon.IsNull() && !aHighArcRibbon.IsNull(),
           "Could not fit sharp fillet ribbons");
  const TopoDS_Face aLowArcSupport =
                      BRepBuilderAPI_MakeFace(aLowArcRibbon, Precision::Confusion()).Face(),
                    aHighArcSupport =
                      BRepBuilderAPI_MakeFace(aHighArcRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(anInitialBackFilletSharp,
                            aLowArcSupport,
                            gp_Pnt2d(aBackV0, 0.),
                            gp_Pnt2d(aLowBackFilletV, 0.),
                            theTolerance);
  FiniteTopology::AttachIso(aBackRimHelix,
                            aLowArcSupport,
                            gp_Pnt2d(aBackV0, 0.),
                            gp_Pnt2d(aBackV0, aBackEntry),
                            theTolerance);
  FiniteTopology::AttachIso(aTerminalBackFilletSharp,
                            aHighArcSupport,
                            gp_Pnt2d(aBackV0, theAngle),
                            gp_Pnt2d(aHighBackFilletV, theAngle),
                            theTolerance);
  const auto aMakeMovedVertex = [&](const gp_Pnt& thePoint, double theTime) {
    return BRepBuilderAPI_MakeVertex(
             thePoint.Rotated(theAxis, theTime)
               .Translated((theTime * theRise) * gp_Vec(theAxis.Direction())))
      .Vertex();
  };
  const TopoDS_Vertex aLowFilletEntry =
    aMakeMovedVertex(BRep_Tool::Pnt(aLowBackFillet), aLowArcEnd);
  const TopoDS_Vertex aHighRimExit =
    aMakeMovedVertex(BRep_Tool::Pnt(aHighBackRim).Transformed(aTerminalPlacement.Inverted()),
                     theAngle + aHighArcStart);
  const TopoDS_Vertex aHighFilletExit =
    aMakeMovedVertex(BRep_Tool::Pnt(aHighBackFillet).Transformed(aTerminalPlacement.Inverted()),
                     theAngle + aHighArcEnd);
  const TopoDS_Edge aLowFilletHelix  = FiniteTopology::MakeIsoEdge(aLowArcRibbon,
                                                                   aLowArcSupport,
                                                                   true,
                                                                   aLowBackFilletV,
                                                                   0.,
                                                                   aLowArcEnd,
                                                                   aLowBackFillet,
                                                                   aLowFilletEntry,
                                                                   theTolerance);
  const TopoDS_Edge aHighRimHelix    = FiniteTopology::MakeIsoEdge(aHighArcRibbon,
                                                                   aHighArcSupport,
                                                                   true,
                                                                   aBackV0,
                                                                   theAngle + aHighArcStart,
                                                                   theAngle,
                                                                   aHighRimExit,
                                                                   aHighBackRim,
                                                                   theTolerance);
  const TopoDS_Edge aHighFilletHelix = FiniteTopology::MakeIsoEdge(aHighArcRibbon,
                                                                   aHighArcSupport,
                                                                   true,
                                                                   aHighBackFilletV,
                                                                   theAngle + aHighArcEnd,
                                                                   theAngle,
                                                                   aHighFilletExit,
                                                                   aHighBackFillet,
                                                                   theTolerance);
  const TopoDS_Edge aLowFilletRecontact =
    BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aLowArcBranch,
                                                          aBackPlaneFace,
                                                          aBackPlaneFace,
                                                          aLowArcSupport,
                                                          aBackV0,
                                                          aLowBackFilletV,
                                                          0.,
                                                          aBackRimEntry,
                                                          aLowFilletEntry,
                                                          theTolerance,
                                                          aProgress.Next());
  const TopoDS_Edge aHighFilletRecontact =
    BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aHighArcBranch,
                                                          aBackPlaneFace,
                                                          aBackPlaneMoved,
                                                          aHighArcSupport,
                                                          aBackV0,
                                                          aHighBackFilletV,
                                                          theAngle,
                                                          aHighRimExit,
                                                          aHighFilletExit,
                                                          theTolerance,
                                                          aProgress.Next());
  aRequire(!(aLowFilletRecontact.IsNull()), "Could not construct low fillet recontact");
  aRequire(!(aHighFilletRecontact.IsNull()), "Could not construct high fillet recontact");
  const TopoDS_Wire aLowArcWire =
    FiniteTopology::MakeClosedWire({aBackRimHelix,
                                    aLowFilletRecontact,
                                    TopoDS::Edge(aLowFilletHelix.Reversed()),
                                    anInitialBackFilletSharp});
  const TopoDS_Wire aHighArcWire =
    FiniteTopology::MakeClosedWire({aHighRimHelix,
                                    aTerminalBackFilletSharp,
                                    TopoDS::Edge(aHighFilletHelix.Reversed()),
                                    TopoDS::Edge(aHighFilletRecontact.Reversed())});
  BRepBuilderAPI_MakeFace aLowArcFace(aLowArcRibbon, aLowArcWire, true),
    aHighArcFace(aHighArcRibbon, aHighArcWire, true);
  aRequire(aLowArcFace.IsDone(), "Could not construct low arc face");
  aRequire(aHighArcFace.IsDone(), "Could not construct high arc face");
  TopoDS_Face anOrientedLowArc = aLowArcFace.Face(), anOrientedHighArc = aHighArcFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedLowArc, anInitialBackFilletSharp)
      == FiniteTopology::EdgeUse(anOrientedLowSide, anInitialBackFilletSharp))
  {
    anOrientedLowArc.Reverse();
  }
  if (FiniteTopology::EdgeUse(anOrientedHighArc, aTerminalBackFilletSharp)
      == FiniteTopology::EdgeUse(anOrientedHighSide, aTerminalBackFilletSharp))
  {
    anOrientedHighArc.Reverse();
  }
  aPatchBuilder.Add(aPatch, anOrientedLowArc);
  aPatchBuilder.Add(aPatch, anOrientedHighArc);
  // The low torus recontacts the initial cap up to the high radial
  // junction, while the high torus leaves from the terminal cap.
  const double aLowD = aLowBackFilletV - aBackV0, aHighD = aHighBackFilletV - aBackV0,
               aConeD = aBackDomain.V1 - aBackV0;
  const BRepSolidSweep::SharpPlaneTrim::BackTorusGenerator aLowTorusGenerator(aBackTorus,
                                                                              theAxis,
                                                                              theRise,
                                                                              false),
    aHighTorusGenerator(aBackTorus, theAxis, theRise, true);
  using BRepSolidSweep::TorusPlaneTrim::Point;
  aRequire((Point(aLowTorusGenerator.Evaluate(Jet(aLowD))).Distance(BRep_Tool::Pnt(aLowBackFillet)))
             < (theTolerance),
           "Rounded sector analytical boundary does not match the shared point");
  aRequire(
    (Point(aLowTorusGenerator.Evaluate(Jet(aConeD))).Distance(BRep_Tool::Pnt(aBackGeneratorStart)))
      < (theTolerance),
    "Rounded sector analytical boundary does not match the shared point");
  aRequire((Point(aHighTorusGenerator.Evaluate(Jet(aHighD)))
              .Transformed(aTerminalPlacement)
              .Distance(BRep_Tool::Pnt(aHighBackFillet)))
             < (theTolerance),
           "Rounded sector analytical boundary does not match the shared point");
  const auto aBackGenerators = BRepSolidSweep::FitRevolvedGenerators(aBackTorusFace,
                                                                     aVelocity,
                                                                     0.05 * theTolerance,
                                                                     513,
                                                                     aProgress.Next());
  aRequire((aBackGenerators.size()) == (2u), "Unexpected number of back generators");
  occ::handle<Geom_BSplineCurve> aLowTorusCurve, aHighTorusCurve;
  for (const auto& aGenerator : aBackGenerators)
  {
    if (aGenerator->Value(aGenerator->FirstParameter()).Distance(BRep_Tool::Pnt(aLowBackFillet))
        < theTolerance)
    {
      aLowTorusCurve = aGenerator;
    }
    else if (aGenerator->Value(aGenerator->LastParameter())
               .Transformed(aTerminalPlacement)
               .Distance(BRep_Tool::Pnt(aHighBackFillet))
             < theTolerance)
    {
      aHighTorusCurve = aGenerator;
    }
  }
  aRequire(!(aLowTorusCurve.IsNull()), "Could not construct low torus curve");
  aRequire(!(aHighTorusCurve.IsNull()), "Could not construct high torus curve");
  const auto aLowTorusRibbon  = BRepSolidSweep::FitScrewContactRibbon(aLowTorusCurve,
                                                                      theAxis,
                                                                      theRise,
                                                                      theAngle,
                                                                      0.05 * theTolerance,
                                                                      aProgress.Next()),
             aHighTorusRibbon = BRepSolidSweep::FitScrewContactRibbon(aHighTorusCurve,
                                                                      theAxis,
                                                                      theRise,
                                                                      theAngle,
                                                                      0.05 * theTolerance,
                                                                      aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aLowTorusRibbon.IsNull() && !aHighTorusRibbon.IsNull(),
           "Could not fit rear torus ribbons");
  const TopoDS_Face aLowTorusSupport =
                      BRepBuilderAPI_MakeFace(aLowTorusRibbon, Precision::Confusion()).Face(),
                    aHighTorusSupport =
                      BRepBuilderAPI_MakeFace(aHighTorusRibbon, Precision::Confusion()).Face();
  const auto        aLowMap = [&](double theD) {
    return 2. * std::asin(std::sqrt(std::clamp((theD - aLowD) / (aConeD - aLowD), 0., 1.))) / aPi;
  };
  const auto aHighMap = [&](double theD) {
    return 2. * std::asin(std::sqrt(std::clamp(theD / aHighD, 0., 1.))) / aPi;
  };
  aRequire(std::abs((aLowTorusCurve->FirstParameter()) - (0.)) <= (Precision::PConfusion()),
           "Unexpected contact generator parameter range");
  aRequire(std::abs((aLowTorusCurve->LastParameter()) - (1.)) <= (Precision::PConfusion()),
           "Unexpected contact generator parameter range");
  aRequire(std::abs((aHighTorusCurve->FirstParameter()) - (0.)) <= (Precision::PConfusion()),
           "Unexpected contact generator parameter range");
  aRequire(std::abs((aHighTorusCurve->LastParameter()) - (1.)) <= (Precision::PConfusion()),
           "Unexpected contact generator parameter range");
  const double aMeridianPad = 4.0 * Precision::Confusion() / aBackTorus.MinorRadius();
  const BRepSolidSweep::SharpPlaneTrim::LagPlaneBranch aLowTorusBranch(aLowTorusGenerator,
                                                                       aBackPlaneSupport.Plane(),
                                                                       theAxis,
                                                                       theRise,
                                                                       aLowD - aMeridianPad,
                                                                       aConeD,
                                                                       false);
  const BRepSolidSweep::SharpPlaneTrim::LagPlaneBranch aHighTorusBranch(aHighTorusGenerator,
                                                                        aBackPlaneSupport.Plane(),
                                                                        theAxis,
                                                                        theRise,
                                                                        -aMeridianPad,
                                                                        aHighD + aMeridianPad,
                                                                        true);
  const auto                                           aRimExitVisit =
    BRepSolidSweep::RoundedSectorPlaneVisit(anOracle,
                                            aBackPlaneFace,
                                            Point(aHighTorusGenerator.Evaluate(Jet(0.))),
                                            theAxis,
                                            theRise,
                                            theAngle,
                                            Precision::Confusion(),
                                            false);
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aRimExitBranch(
    aHighTorusGenerator,
    aBackPlaneSupport.Plane(),
    theAxis,
    theRise,
    aRimExitVisit.First,
    aRimExitVisit.Last);
  const double aHighRimLag      = aRimExitBranch.Root(0.);
  const gp_Pln aHighSourcePlane = BRepAdaptor_Surface(aHighSideFace).Plane();
  const auto   aJunctionSide    = [&](double theLag) {
    const double aD = aLowTorusBranch.Root(theLag);
    return gp_Vec(aHighSourcePlane.Location(),
                  Point(aLowTorusBranch.Evaluate(Jet(theLag), Jet(aD)).Recontact))
      .Dot(gp_Vec(aHighSourcePlane.Axis().Direction()));
  };
  double       aJLo = aLowArcEnd, aJHi = std::min(1.99, theAngle);
  const double aJStart = aJunctionSide(aJLo);
  aRequire((aJStart * aJunctionSide(aJHi)) < (0.),
           "Rear torus does not cross the opposite radial side in the motion");
  for (int anIndex = 0; anIndex < 60; ++anIndex)
  {
    const double aMid = 0.5 * (aJLo + aJHi);
    if (aJunctionSide(aMid) * aJStart > 0.)
    {
      aJLo = aMid;
    }
    else
    {
      aJHi = aMid;
    }
  }
  const double aJLag = 0.5 * (aJLo + aJHi), aJD = aLowTorusBranch.Root(aJLag), aJU = aLowMap(aJD);
  const gp_Pnt aJSource     = Point(aLowTorusGenerator.Evaluate(Jet(aJD)));
  const gp_Pnt aJStationary = Point(aLowTorusBranch.Evaluate(Jet(aJLag), Jet(aJD)).Recontact);
  const gp_Pnt aHighRimSource =
    BRep_Tool::Pnt(aHighBackRim).Transformed(aTerminalPlacement.Inverted());
  const gp_Vec aHighRadialDirection = gp_Vec(aBase, aHighRimSource).Normalized();
  const double aJRadius             = gp_Vec(aBase, aJStationary).Dot(aHighRadialDirection);
  const gp_Pnt aJOnRadial           = aBase.Translated(aJRadius * aHighRadialDirection);
  aRequire((aJOnRadial.Distance(aJStationary)) < (theTolerance),
           "Rounded sector analytical boundary does not match the shared point");
  const TopoDS_Vertex aJunctionInitial      = BRepBuilderAPI_MakeVertex(aJOnRadial).Vertex(),
                      aJunctionTerminal     = aMakeMovedVertex(aJSource, theAngle);
  const gp_Pnt        aHighRimGenerator     = Point(aHighTorusGenerator.Evaluate(Jet(0.)));
  const TopoDS_Vertex aHighTorusRimTerminal = aMakeMovedVertex(aHighRimGenerator, theAngle),
                      aHighTorusRimExit =
                        aMakeMovedVertex(aHighRimGenerator, theAngle + aHighRimLag);
  FiniteTopology::AttachIso(aConeBackJoin,
                            aLowTorusSupport,
                            gp_Pnt2d(1., 0.),
                            gp_Pnt2d(1., theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aLowFilletHelix,
                            aLowTorusSupport,
                            gp_Pnt2d(0., 0.),
                            gp_Pnt2d(0., aLowArcEnd),
                            theTolerance);
  FiniteTopology::AttachIso(aHighFilletHelix,
                            aHighTorusSupport,
                            gp_Pnt2d(1., theAngle + aHighArcEnd),
                            gp_Pnt2d(1., theAngle),
                            theTolerance);
  const TopoDS_Edge aLowTorusInitial   = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                     aLowTorusSupport,
                                                                     false,
                                                                     0.,
                                                                     1.,
                                                                     0.,
                                                                     aBackGeneratorStart,
                                                                     aLowBackFillet,
                                                                     theTolerance);
  const TopoDS_Edge aLowTorusTerminal  = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                     aLowTorusSupport,
                                                                     false,
                                                                     theAngle,
                                                                     aJU,
                                                                     1.,
                                                                     aJunctionTerminal,
                                                                     aBackGeneratorEnd,
                                                                     theTolerance);
  const TopoDS_Edge aLowTorusJoin      = FiniteTopology::MakeIsoEdge(aLowTorusRibbon,
                                                                     aLowTorusSupport,
                                                                     true,
                                                                     aJU,
                                                                     aJLag,
                                                                     theAngle,
                                                                     aJunctionInitial,
                                                                     aJunctionTerminal,
                                                                     theTolerance);
  const TopoDS_Edge aHighTorusTerminal = FiniteTopology::MakeIsoEdge(aHighTorusRibbon,
                                                                     aHighTorusSupport,
                                                                     false,
                                                                     theAngle,
                                                                     1.,
                                                                     0.,
                                                                     aHighBackFillet,
                                                                     aHighTorusRimTerminal,
                                                                     theTolerance);
  const TopoDS_Edge aHighTorusRimHelix = FiniteTopology::MakeIsoEdge(aHighTorusRibbon,
                                                                     aHighTorusSupport,
                                                                     true,
                                                                     0.,
                                                                     theAngle + aHighRimLag,
                                                                     theAngle,
                                                                     aHighTorusRimExit,
                                                                     aHighTorusRimTerminal,
                                                                     theTolerance);
  const TopoDS_Edge aLowTorusRecontact = BRepSolidSweep::SharpPlaneTrim::MakeMappedPlaneEdge(
    aLowTorusBranch,
    aBackPlaneFace,
    aBackPlaneFace,
    aLowTorusSupport,
    aLowArcEnd,
    aJLag,
    0.,
    aLowFilletEntry,
    aJunctionInitial,
    theTolerance,
    [&](double theLag, double theD) {
      return gp_Pnt2d(theLag == aLowArcEnd ? 0. : aLowMap(theD), theLag);
    },
    aProgress.Next());
  const TopoDS_Edge aHighTorusRecontact = BRepSolidSweep::SharpPlaneTrim::MakeMappedPlaneEdge(
    aHighTorusBranch,
    aBackPlaneFace,
    aBackPlaneMoved,
    aHighTorusSupport,
    -aHighRimLag,
    -aHighArcEnd,
    theAngle,
    aHighTorusRimExit,
    aHighFilletExit,
    theTolerance,
    [&](double theLag, double theD) {
      return gp_Pnt2d(theLag == -aHighRimLag ? 0. : (theLag == -aHighArcEnd ? 1. : aHighMap(theD)),
                      theAngle - theLag);
    },
    aProgress.Next());
  aRequire(!(aLowTorusRecontact.IsNull()), "Could not construct low torus recontact");
  aRequire(!(aHighTorusRecontact.IsNull()), "Could not construct high torus recontact");
  const TopoDS_Wire aLowTorusWire =
    FiniteTopology::MakeClosedWire({aLowTorusInitial,
                                    aLowFilletHelix,
                                    aLowTorusRecontact,
                                    aLowTorusJoin,
                                    aLowTorusTerminal,
                                    TopoDS::Edge(aConeBackJoin.Reversed())});
  const TopoDS_Wire aHighTorusWire =
    FiniteTopology::MakeClosedWire({aHighFilletHelix,
                                    aHighTorusTerminal,
                                    TopoDS::Edge(aHighTorusRimHelix.Reversed()),
                                    aHighTorusRecontact});
  BRepBuilderAPI_MakeFace aLowTorusFace(aLowTorusRibbon, aLowTorusWire, true),
    aHighTorusFace(aHighTorusRibbon, aHighTorusWire, true);
  aRequire(aLowTorusFace.IsDone(), "Could not construct low torus face");
  aRequire(aHighTorusFace.IsDone(), "Could not construct high torus face");
  TopoDS_Face anOrientedLowTorus  = aLowTorusFace.Face(),
              anOrientedHighTorus = aHighTorusFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedLowTorus, aLowFilletHelix)
      == FiniteTopology::EdgeUse(anOrientedLowArc, aLowFilletHelix))
  {
    anOrientedLowTorus.Reverse();
  }
  if (FiniteTopology::EdgeUse(anOrientedHighTorus, aHighFilletHelix)
      == FiniteTopology::EdgeUse(anOrientedHighArc, aHighFilletHelix))
  {
    anOrientedHighTorus.Reverse();
  }
  aRequire(BRepCheck_Analyzer(anOrientedLowTorus).IsValid(), "Invalid oriented low torus");
  aRequire(BRepCheck_Analyzer(anOrientedHighTorus).IsValid(), "Invalid oriented high torus");
  aPatchBuilder.Add(aPatch, anOrientedLowTorus);
  aPatchBuilder.Add(aPatch, anOrientedHighTorus);
  // High radial ribbon: full until D, then the negative-lag exit crosses
  // the terminal torus before continuing on the terminal plane at Q.
  aRequire(aJLag > aLowArcEnd && aJLag < theAngle && -aJLag < aHighArcStart && aHighArcStart < 0.,
           "Rear events are out of motion order");
  aRequire(aJLag > aLowArcEnd && aJLag < theAngle && -aJLag < aHighArcStart && aHighArcStart < 0.,
           "Rear events are out of motion order");
  const double aRearLagPad = 0.1 * (aHighArcStart + aJLag);
  const BRepSolidSweep::SharpPlaneTrim::RadialTorusBranch aRadialTorusBranch(
    aBase,
    gp_Dir(aHighRadialDirection),
    aBackTorus,
    theAxis,
    theRise,
    std::max(-2.0, -aJLag - aRearLagPad),
    aHighArcStart + aRearLagPad);
  const double aQLag    = aRadialTorusBranch.Root(0.);
  const double aQRadius = aRadialTorusBranch.Evaluate(Jet(0.), Jet(aQLag)).Radius.Value.Mid();
  aRequire(aJRadius > 0. && aJRadius < aQRadius && aQRadius < aBack && -aJLag < aQLag
             && aQLag < aHighArcStart,
           "Rear radial contact events are out of order");
  aRequire(std::abs(aRadialTorusBranch.Root(aJD) + aJLag) <= Precision::Confusion(),
           "Rear radial and torus branches do not share the contact");
  const gp_Pnt        aQSource = Point(aRadialTorusBranch.Evaluate(Jet(0.), Jet(aQLag)).Recontact);
  const TopoDS_Vertex aQTerminal =
    BRepBuilderAPI_MakeVertex(aQSource.Transformed(aTerminalPlacement)).Vertex();
  const BRepSolidSweep::SharpPlaneTrim::RadialGenerator aHighRadialGenerator(
    aBase,
    gp_Dir(aHighRadialDirection));
  const BRepSolidSweep::SharpPlaneTrim::ImplicitPlaneBranch aHighRadialPlane(
    aHighRadialGenerator,
    aBackPlaneSupport.Plane(),
    theAxis,
    theRise,
    std::max(-2.0, aQLag - aRearLagPad),
    aHighArcStart + aRearLagPad);
  const occ::handle<Geom_TrimmedCurve> aHighRadialCurve =
    GC_MakeSegment(aBase, aHighRimSource).Value();
  aRequire(std::abs((aHighRadialCurve->LastParameter()) - (aBack)) <= (1.e-8),
           "Unexpected contact generator parameter range");
  const auto aHighRadialRibbon = BRepSolidSweep::FitScrewContactRibbon(aHighRadialCurve,
                                                                       theAxis,
                                                                       theRise,
                                                                       theAngle,
                                                                       0.05 * theTolerance,
                                                                       aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aHighRadialRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aHighRadialSupport =
    BRepBuilderAPI_MakeFace(aHighRadialRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(aSpindleBackJoin,
                            aHighRadialSupport,
                            gp_Pnt2d(0., 0.),
                            gp_Pnt2d(0., theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aTerminalBackRadial,
                            aHighRadialSupport,
                            gp_Pnt2d(0., theAngle),
                            gp_Pnt2d(aBack, theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aHighRimHelix,
                            aHighRadialSupport,
                            gp_Pnt2d(aBack, theAngle + aHighArcStart),
                            gp_Pnt2d(aBack, theAngle),
                            theTolerance);
  FiniteTopology::AttachIso(aLowTorusJoin,
                            aHighRadialSupport,
                            gp_Pnt2d(aJRadius, 0.),
                            gp_Pnt2d(aJRadius, theAngle - aJLag),
                            theTolerance);
  const TopoDS_Edge aHighRadialInitial = FiniteTopology::MakeIsoEdge(aHighRadialRibbon,
                                                                     aHighRadialSupport,
                                                                     false,
                                                                     0.,
                                                                     0.,
                                                                     aJRadius,
                                                                     aBackCenterInitial,
                                                                     aJunctionInitial,
                                                                     theTolerance);
  const TopoDS_Edge aHighRadialTorusRecontact =
    BRepSolidSweep::SharpPlaneTrim::MakeRadialTorusEdge(aRadialTorusBranch,
                                                        aBackTorusFace,
                                                        aBackTorusMoved,
                                                        aHighRadialSupport,
                                                        aJD,
                                                        theAngle,
                                                        aQTerminal,
                                                        aJunctionTerminal,
                                                        theTolerance,
                                                        aProgress.Next());
  const TopoDS_Edge aHighRadialPlaneRecontact =
    BRepSolidSweep::SharpPlaneTrim::MakeImplicitPlaneEdge(aHighRadialPlane,
                                                          aBackPlaneFace,
                                                          aBackPlaneMoved,
                                                          aHighRadialSupport,
                                                          aQRadius,
                                                          aBack,
                                                          theAngle,
                                                          aQTerminal,
                                                          aHighRimExit,
                                                          theTolerance,
                                                          aProgress.Next());
  aRequire(!(aHighRadialTorusRecontact.IsNull()),
           "Could not construct high radial torus recontact");
  aRequire(!(aHighRadialPlaneRecontact.IsNull()),
           "Could not construct high radial plane recontact");
  const TopoDS_Wire aHighRadialWire =
    FiniteTopology::MakeClosedWire({aSpindleBackJoin,
                                    aTerminalBackRadial,
                                    TopoDS::Edge(aHighRimHelix.Reversed()),
                                    TopoDS::Edge(aHighRadialPlaneRecontact.Reversed()),
                                    aHighRadialTorusRecontact,
                                    TopoDS::Edge(aLowTorusJoin.Reversed()),
                                    TopoDS::Edge(aHighRadialInitial.Reversed())});
  BRepBuilderAPI_MakeFace aHighRadialFace(aHighRadialRibbon, aHighRadialWire, true);
  aRequire(aHighRadialFace.IsDone(), "Could not construct high radial face");
  TopoDS_Face anOrientedHighRadial = aHighRadialFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedHighRadial, aTerminalBackRadial)
      == FiniteTopology::EdgeUse(anOrientedHighSide, aTerminalBackRadial))
  {
    anOrientedHighRadial.Reverse();
  }
  aRequire(BRepCheck_Analyzer(anOrientedHighRadial).IsValid(), "Invalid oriented high radial");
  aPatchBuilder.Add(aPatch, anOrientedHighRadial);
  // The folded back-plane contact ends at the same rim helix as the
  // high back torus. Its late visible strip closes at the limiting fold.
  const auto aBackChords = BRepSolidSweep::PlanarContact(aBackPlaneFace, aVelocity);
  aRequire((aBackChords.size()) == (1u), "Unexpected number of back chords");
  const TopoDS_Edge       aBackChord = aBackChords.front();
  const BRepAdaptor_Curve aBackChordAdaptor(aBackChord);
  const double            aBackChordFirst = aBackChordAdaptor.FirstParameter(),
                          aBackChordLast  = aBackChordAdaptor.LastParameter();
  const gp_Pnt            aBackChordP0    = aBackChordAdaptor.Value(aBackChordFirst),
                          aBackChordP1    = aBackChordAdaptor.Value(aBackChordLast);
  const auto aBackFoldFraction = BRepSolidSweep::PlanarRecontactFraction(aBackChordP0,
                                                                         aBackChordP1,
                                                                         gp_Dir(aBackNormal),
                                                                         theAxis,
                                                                         theRise,
                                                                         0.);
  aRequire(aBackFoldFraction.has_value() && *aBackFoldFraction > 0. && *aBackFoldFraction < 1.,
           "Expected an interior back cap fold");
  const double aBackFoldU =
    aBackChordFirst + *aBackFoldFraction * (aBackChordLast - aBackChordFirst);
  const bool isBackRimFirst =
    aBackChordP0.Distance(aHighRimGenerator) < aBackChordP1.Distance(aHighRimGenerator);
  const double aBackRimU = isBackRimFirst ? aBackChordFirst : aBackChordLast;
  aRequire(aBackChordAdaptor.Value(isBackRimFirst ? aBackChordLast : aBackChordFirst)
               .Distance(BRep_Tool::Pnt(aLowBackRadial))
             < theTolerance,
           "Back cap chord does not end on the shared radial contact");
  aRequire((aBackChordAdaptor.Value(aBackRimU).Distance(aHighRimGenerator)) < (theTolerance),
           "Rounded sector analytical boundary does not match the shared point");
  const auto aBackRimFraction = BRepSolidSweep::PlanarRecontactFraction(aBackChordP0,
                                                                        aBackChordP1,
                                                                        gp_Dir(aBackNormal),
                                                                        theAxis,
                                                                        theRise,
                                                                        aHighRimLag);
  aRequire(aBackRimFraction.has_value(), "Could not resolve back rim fraction");
  aRequire(std::abs((*aBackRimFraction) - (isBackRimFirst ? 0. : 1.)) <= (Precision::Confusion()),
           "Back planar recontact does not meet the torus rim");
  double                               aUnusedFirst, aUnusedLast;
  const occ::handle<Geom_TrimmedCurve> aBackPlanarGenerator =
    new Geom_TrimmedCurve(BRep_Tool::Curve(aBackChord, aUnusedFirst, aUnusedLast),
                          aBackChordFirst,
                          aBackChordLast);
  const auto aBackPlanarRibbon = BRepSolidSweep::FitScrewContactRibbon(aBackPlanarGenerator,
                                                                       theAxis,
                                                                       theRise,
                                                                       theAngle,
                                                                       0.05 * theTolerance,
                                                                       aProgress.Next());
  if (theRange.UserBreak())
  {
    return {};
  }
  aRequire(!aBackPlanarRibbon.IsNull(), "Could not fit finite contact ribbon");
  const TopoDS_Face aBackPlanarSupport =
    BRepBuilderAPI_MakeFace(aBackPlanarRibbon, Precision::Confusion()).Face();
  FiniteTopology::AttachIso(aHighTorusRimHelix,
                            aBackPlanarSupport,
                            gp_Pnt2d(aBackRimU, theAngle + aHighRimLag),
                            gp_Pnt2d(aBackRimU, theAngle),
                            theTolerance);
  const TopoDS_Vertex aBackFoldTerminal =
    aMakeMovedVertex(aBackChordAdaptor.Value(aBackFoldU), theAngle);
  const TopoDS_Edge aBackChordTerminal = FiniteTopology::MakeIsoEdge(aBackPlanarRibbon,
                                                                     aBackPlanarSupport,
                                                                     false,
                                                                     theAngle,
                                                                     aBackFoldU,
                                                                     aBackRimU,
                                                                     aBackFoldTerminal,
                                                                     aHighTorusRimTerminal,
                                                                     theTolerance);
  const TopoDS_Edge aBackPlaneRecontact =
    BRepSolidSweep::MakePlanarRecontactEdge(aBackChord,
                                            aBackPlanarSupport,
                                            aBackPlaneMoved,
                                            theAxis,
                                            theRise,
                                            theAngle,
                                            {aHighRimLag, 0.},
                                            theTolerance,
                                            aProgress.Next(),
                                            aHighTorusRimExit,
                                            aBackFoldTerminal);
  aRequire(!(aBackPlaneRecontact.IsNull()), "Could not construct back plane recontact");
  const TopoDS_Wire aBackPlanarWire = FiniteTopology::MakeClosedWire(
    {aBackPlaneRecontact, aBackChordTerminal, TopoDS::Edge(aHighTorusRimHelix.Reversed())});
  BRepBuilderAPI_MakeFace aBackPlanarFace(aBackPlanarRibbon, aBackPlanarWire, true);
  aRequire(aBackPlanarFace.IsDone(), "Could not construct back planar face");
  TopoDS_Face anOrientedBackPlanar = aBackPlanarFace.Face();
  if (FiniteTopology::EdgeUse(anOrientedBackPlanar, aHighTorusRimHelix)
      == FiniteTopology::EdgeUse(anOrientedHighTorus, aHighTorusRimHelix))
  {
    anOrientedBackPlanar.Reverse();
  }
  aRequire(BRepCheck_Analyzer(anOrientedBackPlanar).IsValid(), "Invalid oriented back planar");
  aPatchBuilder.Add(aPatch, anOrientedBackPlanar);
  // Reuse the original back plane and torus on the complete endpoint
  // regions; every edge is explicitly shared with an incident ribbon.
  const gp_Pnt2d aQBackUV =
    BRepSolidSweep::TorusParametersInRectangle(aBackTorus, aBackDomain, aQSource);
  const gp_Pnt2d aRBackUV =
    BRepSolidSweep::TorusParametersInRectangle(aBackTorus, aBackDomain, aHighRimGenerator);
  const TopoDS_Edge aBackTerminalRim = FiniteTopology::MakeTorusIso(aBackMovedTorus,
                                                                    false,
                                                                    aBackV0,
                                                                    aRBackUV.X(),
                                                                    aQBackUV.X(),
                                                                    aHighTorusRimTerminal,
                                                                    aQTerminal);
  const TopoDS_Wire aBackInitialPlaneWire =
    FiniteTopology::MakeClosedWire({aHighRadialInitial,
                                    TopoDS::Edge(aLowTorusRecontact.Reversed()),
                                    TopoDS::Edge(aLowFilletRecontact.Reversed()),
                                    TopoDS::Edge(aBackLineRecontact.Reversed()),
                                    anInitialBackRadial});
  const TopoDS_Wire aBackTerminalPlaneWire =
    FiniteTopology::MakeClosedWire({aBackChordTerminal,
                                    aBackTerminalRim,
                                    aHighRadialPlaneRecontact,
                                    aHighFilletRecontact,
                                    TopoDS::Edge(aHighTorusRecontact.Reversed()),
                                    aBackPlaneRecontact});
  BRepBuilderAPI_MakeFace aBackInitialPlaneSkin(aBackPlaneSupport.Plane(),
                                                aBackInitialPlaneWire,
                                                true),
    aBackTerminalPlaneSkin(BRepAdaptor_Surface(aBackPlaneMoved).Plane(),
                           aBackTerminalPlaneWire,
                           true);
  aRequire(aBackInitialPlaneSkin.IsDone(), "Could not construct back initial plane skin");
  aRequire(aBackTerminalPlaneSkin.IsDone(), "Could not construct back terminal plane skin");
  TopoDS_Face anOrientedBackInitialPlane  = aBackInitialPlaneSkin.Face(),
              anOrientedBackTerminalPlane = aBackTerminalPlaneSkin.Face();
  anOrientedBackInitialPlane.Orientation(aBackPlaneFace.Orientation());
  anOrientedBackTerminalPlane.Orientation(aBackPlaneMoved.Orientation());
  for (const TopoDS_Edge& anEdge : {aLowTorusInitial, anInitialBackArc, anInitialBackFilletSide})
  {
    aRequire(
      BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aBackTorusFace, theTolerance),
      "Could not attach exact revolved endpoint boundary pcurve");
  }
  for (const TopoDS_Edge& anEdge : {aBackTerminalRim,
                                    aHighTorusTerminal,
                                    aTerminalBackFilletSide,
                                    aTerminalBackArc,
                                    aLowTorusTerminal})
  {
    aRequire(
      BRepSolidSweep::TorusPlaneTrim::AttachRevolvedPCurve(anEdge, aBackTorusMoved, theTolerance),
      "Could not attach exact revolved endpoint boundary pcurve");
  }
  const TopoDS_Wire aBackInitialTorusWire =
    FiniteTopology::MakeClosedWire({TopoDS::Edge(aLowTorusInitial.Reversed()),
                                    TopoDS::Edge(anInitialBackArc.Reversed()),
                                    anInitialBackFilletSide});
  const TopoDS_Wire aBackTerminalTorusWire =
    FiniteTopology::MakeClosedWire({TopoDS::Edge(aBackTerminalRim.Reversed()),
                                    TopoDS::Edge(aHighTorusTerminal.Reversed()),
                                    aTerminalBackFilletSide,
                                    TopoDS::Edge(aTerminalBackArc.Reversed()),
                                    TopoDS::Edge(aLowTorusTerminal.Reversed()),
                                    TopoDS::Edge(aHighRadialTorusRecontact.Reversed())});
  TopoDS_Face anOrientedBackInitialTorus =
                FiniteTopology::MakeSkin(aBackTorusFace, aBackInitialTorusWire, theTolerance),
              anOrientedBackTerminalTorus =
                FiniteTopology::MakeSkin(aBackTorusMoved, aBackTerminalTorusWire, theTolerance);
  anOrientedBackInitialTorus.Orientation(aBackTorusFace.Orientation());
  anOrientedBackTerminalTorus.Orientation(aBackTorusMoved.Orientation());
  for (const TopoDS_Face& aPatchFace : {anOrientedBackInitialPlane,
                                        anOrientedBackTerminalPlane,
                                        anOrientedBackInitialTorus,
                                        anOrientedBackTerminalTorus})
  {
    aRequire(BRepCheck_Analyzer(aPatchFace).IsValid(), "Invalid patch face");
    aPatchBuilder.Add(aPatch, aPatchFace);
  }
  if (theRange.UserBreak())
  {
    return {};
  }
  const TopoDS_Solid aResult = FiniteTopology::MakeClosedSolid(aPatch);
  aProgress.Next();
  return theRange.More() ? aResult : TopoDS_Solid();
}
} // namespace BRepSolidSweep

#endif
