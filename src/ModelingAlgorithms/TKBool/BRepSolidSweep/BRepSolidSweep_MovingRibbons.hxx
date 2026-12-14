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

#ifndef _BRepSolidSweep_MovingRibbons_HeaderFile
#define _BRepSolidSweep_MovingRibbons_HeaderFile

#include <GeomAPI_Interpolate.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <NCollection_HArray1.hxx>
#include <Standard_ConstructionError.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <vector>

namespace BRepSolidSweep
{
//! Include off-grid probes so periodic motion sampled on a dyadic grid can
//! still be distinguished from a stationary or slowly moving trajectory.
constexpr std::array<double, 5> THE_MOVING_PROBE_FRACTIONS{0.21132486540518713,
                                                           0.25,
                                                           0.5,
                                                           0.75,
                                                           0.78867513459481287};

//! A contact curve at one station, with consistently ordered ends.
//! Equal junction indices mark ends that must follow the same trajectory.
struct MovingGenerator
{
  occ::handle<Geom_BoundedCurve> Curve;
  int                            FirstJunction;
  int                            LastJunction;
};

inline occ::handle<NCollection_HArray1<double>> RibbonParameters(int theIntervals)
{
  occ::handle<NCollection_HArray1<double>> aParams =
    new NCollection_HArray1<double>(1, theIntervals + 1);
  for (int anIndex = 0; anIndex <= theIntervals; ++anIndex)
  {
    aParams->SetValue(anIndex + 1, double(anIndex) / theIntervals);
  }
  return aParams;
}

inline occ::handle<Geom_BSplineCurve> InterpolateRibbonCurve(
  const occ::handle<NCollection_HArray1<gp_Pnt>>& thePoints,
  const occ::handle<NCollection_HArray1<double>>& theParameters)
{
  GeomAPI_Interpolate anInterpolation(thePoints, theParameters, false, gp::Resolution());
  anInterpolation.Perform();
  if (!anInterpolation.IsDone())
  {
    throw Standard_ConstructionError("Could not interpolate moving contact");
  }
  return anInterpolation.Curve();
}

//! A null curve represents a trajectory stationary to the fit tolerance.
template <class PointEvaluator>
occ::handle<Geom_BSplineCurve> FitInverseTrajectory(PointEvaluator thePointAt, double theTolerance)
{
  constexpr int aMaxIntervals = 128;
  for (int aCount = 8; aCount <= aMaxIntervals; aCount *= 2)
  {
    const auto                               aParameters = RibbonParameters(aCount);
    occ::handle<NCollection_HArray1<gp_Pnt>> aPoints =
      new NCollection_HArray1<gp_Pnt>(1, aCount + 1);
    for (int anIndex = 1; anIndex <= aCount + 1; ++anIndex)
    {
      aPoints->SetValue(anIndex, thePointAt(aParameters->Value(anIndex)));
    }
    const gp_Pnt& aFirst = aPoints->First();
    const bool    isStationary =
      std::all_of(aPoints->begin(), aPoints->end(), [&](const gp_Pnt& thePoint) {
        return aFirst.Distance(thePoint) <= theTolerance;
      });
    occ::handle<Geom_BSplineCurve> aCurve;
    if (!isStationary)
    {
      // A periodic trajectory can coincide at some consecutive fit points.
      // In that case refine before trying the interpolation again.
      if (std::adjacent_find(aPoints->begin(),
                             aPoints->end(),
                             [](const gp_Pnt& theA, const gp_Pnt& theB) {
                               return theA.Distance(theB) <= gp::Resolution();
                             })
          != aPoints->end())
      {
        continue;
      }
      aCurve = InterpolateRibbonCurve(aPoints, aParameters);
    }

    bool isAccurate = true;
    for (int anIndex = 0; anIndex < aCount && isAccurate; ++anIndex)
    {
      for (const double aFraction : THE_MOVING_PROBE_FRACTIONS)
      {
        const double aTime = (anIndex + aFraction) / aCount;
        const gp_Pnt aFit  = isStationary ? aFirst : aCurve->Value(aTime);
        if (!(aFit.Distance(thePointAt(aTime)) <= theTolerance))
        {
          isAccurate = false;
          break;
        }
      }
    }
    if (isAccurate)
    {
      return aCurve;
    }
  }
  throw Standard_ConstructionError("Inverse sweep trajectory exceeds tolerance");
}

//! Fit continuous tensor-product patches from consistently identified contact
//! curves in world coordinates. Station is normalized to [0, 1]. Refine the
//! generator and station directions independently, checking between fit points.
template <class StationEvaluator>
std::vector<occ::handle<Geom_BSplineSurface>> FitMovingRibbons(StationEvaluator theEvaluate,
                                                               double           theTolerance)
{
  if (!(theTolerance > 0.0) || !std::isfinite(theTolerance))
  {
    throw Standard_ConstructionError("Invalid moving contact tolerance");
  }

  struct Station
  {
    std::vector<MovingGenerator> Generators;
    std::map<int, gp_Pnt>        Junctions;
  };

  std::map<double, Station> aStations;
  const auto                aStationAt = [&](double theTime) -> const Station& {
    auto [anEntry, isNew] = aStations.try_emplace(theTime);
    auto& aStation        = anEntry->second;
    if (isNew)
    {
      aStation.Generators    = theEvaluate(theTime);
      const auto& aReference = aStations.at(0.0).Generators;
      if (aStation.Generators.empty() || aStation.Generators.size() != aReference.size())
      {
        throw Standard_ConstructionError("Moving contact topology changed");
      }

      const auto anAddJunction = [&](int theIndex, const gp_Pnt& thePoint) {
        auto [aJunction, isFirst] = aStation.Junctions.try_emplace(theIndex, thePoint);
        if (!isFirst && !(aJunction->second.Distance(thePoint) <= 0.25 * theTolerance))
        {
          throw Standard_ConstructionError("Moving contact junction separated");
        }
        if (isFirst)
        {
          for (const auto& [anAnotherIndex, anAnotherPoint] : aStation.Junctions)
          {
            if (anAnotherIndex != theIndex
                && anAnotherPoint.Distance(thePoint) <= 0.25 * theTolerance)
            {
              throw Standard_ConstructionError("Moving contact junctions merged");
            }
          }
        }
      };
      for (size_t anIndex = 0; anIndex < aStation.Generators.size(); ++anIndex)
      {
        const auto& aGenerator = aStation.Generators[anIndex];
        if (aGenerator.Curve.IsNull()
            || aGenerator.FirstJunction != aReference[anIndex].FirstJunction
            || aGenerator.LastJunction != aReference[anIndex].LastJunction)
        {
          throw Standard_ConstructionError("Moving contact correspondence changed");
        }
        anAddJunction(aGenerator.FirstJunction, aGenerator.Curve->StartPoint());
        anAddJunction(aGenerator.LastJunction, aGenerator.Curve->EndPoint());
      }
    }
    return aStation;
  };

  const auto aPointAt = [](const Station& theStation, size_t theIndex, double theU) {
    const auto& aGenerator = theStation.Generators[theIndex];
    if (theU == 0.0)
    {
      return theStation.Junctions.at(aGenerator.FirstJunction);
    }
    if (theU == 1.0)
    {
      return theStation.Junctions.at(aGenerator.LastJunction);
    }
    const auto& aCurve = aGenerator.Curve;
    return aCurve->Value(aCurve->FirstParameter()
                         + theU * (aCurve->LastParameter() - aCurve->FirstParameter()));
  };

  const auto aFit = [&](size_t theAGen, int theANu, int theANv) {
    const auto                                  aUParams = RibbonParameters(theANu);
    const auto                                  aVParams = RibbonParameters(theANv);
    std::vector<occ::handle<Geom_BSplineCurve>> aRows;
    occ::handle<NCollection_HArray1<gp_Pnt>> aRow = new NCollection_HArray1<gp_Pnt>(1, theANu + 1);
    for (int aSecondIndex = 1; aSecondIndex <= theANv + 1; ++aSecondIndex)
    {
      const auto& aStation = aStationAt(aVParams->Value(aSecondIndex));
      for (int anIndex = 1; anIndex <= theANu + 1; ++anIndex)
      {
        aRow->SetValue(anIndex, aPointAt(aStation, theAGen, aUParams->Value(anIndex)));
      }
      aRows.push_back(InterpolateRibbonCurve(aRow, aUParams));
    }

    for (int aSecondIndex = 0; aSecondIndex <= theANv; ++aSecondIndex)
    {
      const auto& aStation = aStationAt(aVParams->Value(aSecondIndex + 1));
      for (int anIndex = 1; anIndex < 4 * theANu; ++anIndex)
      {
        const double aU = double(anIndex) / (4 * theANu);
        if (!(aRows[aSecondIndex]->Value(aU).Distance(aPointAt(aStation, theAGen, aU))
              <= 0.25 * theTolerance))
        {
          return occ::handle<Geom_BSplineSurface>();
        }
      }
    }

    std::vector<occ::handle<Geom_BSplineCurve>> aColumns;
    occ::handle<NCollection_HArray1<gp_Pnt>>    aColumn =
      new NCollection_HArray1<gp_Pnt>(1, theANv + 1);
    for (int anIndex = 1; anIndex <= aRows.front()->NbPoles(); ++anIndex)
    {
      for (int aSecondIndex = 1; aSecondIndex <= theANv + 1; ++aSecondIndex)
      {
        aColumn->SetValue(aSecondIndex, aRows[aSecondIndex - 1]->Pole(anIndex));
      }
      aColumns.push_back(InterpolateRibbonCurve(aColumn, aVParams));
    }

    const auto&                aU = aRows.front();
    const auto&                aV = aColumns.front();
    NCollection_Array2<gp_Pnt> aPoles(1, aU->NbPoles(), 1, aV->NbPoles());
    for (int anIndex = 1; anIndex <= aU->NbPoles(); ++anIndex)
    {
      for (int aSecondIndex = 1; aSecondIndex <= aV->NbPoles(); ++aSecondIndex)
      {
        aPoles.SetValue(anIndex, aSecondIndex, aColumns[anIndex - 1]->Pole(aSecondIndex));
      }
    }

    return occ::handle<Geom_BSplineSurface>(new Geom_BSplineSurface(aPoles,
                                                                    aU->Knots(),
                                                                    aV->Knots(),
                                                                    aU->Multiplicities(),
                                                                    aV->Multiplicities(),
                                                                    aU->Degree(),
                                                                    aV->Degree()));
  };

  const size_t  aCount        = aStationAt(0.0).Generators.size();
  constexpr int aMaxIntervals = 128;
  // Sharing the station knots preserves identical junction trajectories.
  // Each patch can use its own generator knots.
  for (int aNv = 8; aNv <= aMaxIntervals; aNv *= 2)
  {
    std::vector<occ::handle<Geom_BSplineSurface>> aSurfaces;
    bool                                          needsMoreStations = false;
    for (size_t aGen = 0; aGen < aCount && !needsMoreStations; ++aGen)
    {
      occ::handle<Geom_BSplineSurface> aSurface;
      int                              aNu = 4;
      for (; aNu <= aMaxIntervals; aNu *= 2)
      {
        aSurface = aFit(aGen, aNu, aNv);
        if (!aSurface.IsNull())
        {
          break;
        }
      }
      if (aSurface.IsNull())
      {
        throw Standard_ConstructionError("Moving generator interpolation exceeds tolerance");
      }

      for (int aSecondIndex = 0; aSecondIndex < aNv && !needsMoreStations; ++aSecondIndex)
      {
        for (const double aFraction : THE_MOVING_PROBE_FRACTIONS)
        {
          const double aV       = (aSecondIndex + aFraction) / aNv;
          const auto&  aStation = aStationAt(aV);
          for (int anIndex = 0; anIndex <= 4 * aNu; ++anIndex)
          {
            const double aU = double(anIndex) / (4 * aNu);
            if (!(aSurface->Value(aU, aV).Distance(aPointAt(aStation, aGen, aU))
                  <= 0.5 * theTolerance))
            {
              needsMoreStations = true;
              break;
            }
          }
          if (needsMoreStations)
          {
            break;
          }
        }
      }
      aSurfaces.push_back(aSurface);
    }
    if (!needsMoreStations)
    {
      return aSurfaces;
    }
  }
  throw Standard_ConstructionError("Moving contact interpolation exceeds tolerance");
}
} // namespace BRepSolidSweep

#endif
