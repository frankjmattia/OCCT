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

#ifndef _BRepSolidSweep_FiniteTopology_HeaderFile
#define _BRepSolidSweep_FiniteTopology_HeaderFile

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <Standard_ConstructionError.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Wire.hxx>
#include <algorithm>
#include <initializer_list>

namespace BRepSolidSweep
{
namespace FiniteTopology
{
//! Create a fitted ribbon boundary with shared endpoint vertices.
inline TopoDS_Edge MakeIsoEdge(const occ::handle<Geom_BSplineSurface>& theSurface,
                               const TopoDS_Face&                      theFace,
                               bool                                    isConstantU,
                               double                                  theFixed,
                               double                                  theFrom,
                               double                                  theTo,
                               const TopoDS_Vertex&                    theFromVertex,
                               const TopoDS_Vertex&                    theToVertex,
                               double                                  theTolerance)
{
  const bool isForward = theFrom < theTo;
  const auto aCurve    = isConstantU ? theSurface->UIso(theFixed) : theSurface->VIso(theFixed);
  const occ::handle<Geom2d_Line> aPCurve =
    isConstantU ? new Geom2d_Line(gp_Pnt2d(theFixed, 0.0), gp_Dir2d(0.0, 1.0))
                : new Geom2d_Line(gp_Pnt2d(0.0, theFixed), gp_Dir2d(1.0, 0.0));
  const double            aLow = std::min(theFrom, theTo), aHigh = std::max(theFrom, theTo);
  BRepBuilderAPI_MakeEdge aBuilder(aCurve,
                                   isForward ? theFromVertex : theToVertex,
                                   isForward ? theToVertex : theFromVertex,
                                   aLow,
                                   aHigh);
  if (!aBuilder.IsDone())
  {
    throw Standard_ConstructionError("Could not construct planar ribbon iso edge");
  }
  TopoDS_Edge  aResult = aBuilder.Edge();
  BRep_Builder aBRep;
  aBRep.UpdateEdge(aResult, aPCurve, theFace, theTolerance);
  aBRep.Range(aResult, theFace, aLow, aHigh);
  aBRep.SameParameter(aResult, true);
  aBRep.SameRange(aResult, true);
  aBRep.UpdateVertex(theFromVertex, theTolerance);
  aBRep.UpdateVertex(theToVertex, theTolerance);
  return isForward ? aResult : TopoDS::Edge(aResult.Reversed());
}

inline TopoDS_Face MakeSkin(const TopoDS_Face& theSupport,
                            const TopoDS_Wire& theWire,
                            double             theTolerance)
{
  TopLoc_Location aLocation;
  const auto      aSurface = BRep_Tool::Surface(theSupport, aLocation);
  BRep_Builder    aBuilder;
  TopoDS_Face     aSkin;
  aBuilder.MakeFace(aSkin, aSurface, aLocation, theTolerance);
  aBuilder.Add(aSkin, theWire);
  return aSkin;
}

inline TopAbs_Orientation EdgeUse(const TopoDS_Face& theFace, const TopoDS_Edge& theEdge)
{
  for (TopExp_Explorer anExplorer(theFace, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
  {
    if (anExplorer.Current().IsSame(theEdge))
    {
      return anExplorer.Current().Orientation();
    }
  }
  throw Standard_ConstructionError("Shared endpoint edge disappeared during face construction");
}

//! Attach the second pcurve of an independently certified common trajectory.
//! The sampled discrepancy check rejects inconsistent fits before updating the edge.
inline void AttachIso(const TopoDS_Edge& theEdge,
                      const TopoDS_Face& theSupport,
                      const gp_Pnt2d&    theFirst,
                      const gp_Pnt2d&    theLast,
                      double             theTolerance)
{
  const BRepAdaptor_Curve      aCurve(theEdge);
  const BRepAdaptor_Surface    aSupport(theSupport);
  const double                 aFirst = aCurve.FirstParameter(), aLast = aCurve.LastParameter();
  NCollection_Array1<gp_Pnt2d> aPoles(1, 2);
  NCollection_Array1<double>   aKnots(1, 2);
  NCollection_Array1<int>      aMults(1, 2);
  aPoles(1) = theFirst;
  aPoles(2) = theLast;
  aKnots(1) = aFirst;
  aKnots(2) = aLast;
  aMults(1) = 2;
  aMults(2) = 2;
  const occ::handle<Geom2d_BSplineCurve> aPCurve =
    new Geom2d_BSplineCurve(aPoles, aKnots, aMults, 1);
  for (int anIndex = 0; anIndex <= 29; ++anIndex)
  {
    const double   aParameter = aFirst + (aLast - aFirst) * anIndex / 29.;
    const gp_Pnt2d aUV        = aPCurve->Value(aParameter);
    if (!(aCurve.Value(aParameter).Distance(aSupport.Value(aUV.X(), aUV.Y())) < theTolerance))
    {
      throw Standard_ConstructionError("Shared iso boundary exceeds join tolerance");
    }
  }
  BRep_Builder aBuilder;
  aBuilder.UpdateEdge(theEdge, aPCurve, theSupport, theTolerance);
  aBuilder.Range(theEdge, theSupport, aFirst, aLast);
  aBuilder.SameParameter(theEdge, true);
  aBuilder.SameRange(theEdge, true);
  for (TopExp_Explorer aVertices(theEdge, TopAbs_VERTEX); aVertices.More(); aVertices.Next())
  {
    aBuilder.UpdateVertex(TopoDS::Vertex(aVertices.Current()), theTolerance);
  }
}

inline TopoDS_Wire MakeClosedWire(const std::initializer_list<TopoDS_Edge>& theEdges)
{
  BRepBuilderAPI_MakeWire aWireBuilder;
  for (const TopoDS_Edge& anEdge : theEdges)
  {
    aWireBuilder.Add(anEdge);
    if (!aWireBuilder.IsDone())
    {
      throw Standard_ConstructionError("Could not join endpoint skin boundaries");
    }
  }
  if (!aWireBuilder.Wire().Closed())
  {
    throw Standard_ConstructionError("Endpoint skin boundaries did not close");
  }
  return aWireBuilder.Wire();
}

//! Form a solid from already shared boundary edges. Check each oriented edge
//! use before closing the shell; sewing or tolerance growth is unnecessary.
inline TopoDS_Solid MakeClosedSolid(TopoDS_Shell& theShell)
{
  struct EdgeIncidence
  {
    int Forward  = 0;
    int Reversed = 0;
  };

  NCollection_IndexedDataMap<TopoDS_Shape, EdgeIncidence, TopTools_ShapeMapHasher> anEdges;
  for (TopExp_Explorer anIt(theShell, TopAbs_EDGE); anIt.More(); anIt.Next())
  {
    const auto&    anEdge      = anIt.Current();
    const int      anIndex     = anEdges.Add(anEdge, EdgeIncidence{});
    EdgeIncidence& anIncidence = anEdges.ChangeFromIndex(anIndex);
    if (anEdge.Orientation() == TopAbs_FORWARD)
    {
      ++anIncidence.Forward;
    }
    else if (anEdge.Orientation() == TopAbs_REVERSED)
    {
      ++anIncidence.Reversed;
    }
    else
    {
      throw Standard_ConstructionError("Sweep shell has an unoriented boundary edge");
    }
  }
  for (int anIndex = 1; anIndex <= anEdges.Extent(); ++anIndex)
  {
    const EdgeIncidence& anIncidence = anEdges.FindFromIndex(anIndex);
    if (anIncidence.Forward != 1 || anIncidence.Reversed != 1)
    {
      throw Standard_ConstructionError("Sweep shell edge must have two opposite uses");
    }
  }
  if (anEdges.IsEmpty() || !BRep_Tool::IsClosed(theShell))
  {
    throw Standard_ConstructionError("Sweep shell is not closed");
  }
  theShell.Closed(true);
  if (!BRepCheck_Analyzer(theShell).IsValid())
  {
    throw Standard_ConstructionError("Sweep shell is not valid");
  }
  TopoDS_Solid aSolid;
  BRep_Builder aBuilder;
  aBuilder.MakeSolid(aSolid);
  aBuilder.Add(aSolid, theShell);
  if (!BRepLib::OrientClosedSolid(aSolid) || !BRepCheck_Analyzer(aSolid).IsValid())
  {
    throw Standard_ConstructionError("Sweep solid is not valid");
  }
  return aSolid;
}

//! Construct an exact oriented torus iso with canonical vertices.
inline TopoDS_Edge MakeTorusIso(const gp_Torus&      theTorus,
                                bool                 isConstantU,
                                double               theConstant,
                                double               theFirst,
                                double               theLast,
                                const TopoDS_Vertex& theFrom,
                                const TopoDS_Vertex& theTo)
{
  const occ::handle<Geom_ToroidalSurface> aSupport = new Geom_ToroidalSurface(theTorus);
  const auto aCurve    = isConstantU ? aSupport->UIso(theConstant) : aSupport->VIso(theConstant);
  const bool isForward = theFirst < theLast;
  BRepBuilderAPI_MakeEdge aMaker(aCurve,
                                 isForward ? theFrom : theTo,
                                 isForward ? theTo : theFrom,
                                 std::min(theFirst, theLast),
                                 std::max(theFirst, theLast));
  if (!aMaker.IsDone())
  {
    throw Standard_ConstructionError("Could not split source torus iso");
  }
  return isForward ? aMaker.Edge() : TopoDS::Edge(aMaker.Edge().Reversed());
}
} // namespace FiniteTopology
} // namespace BRepSolidSweep

#endif
