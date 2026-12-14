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

#ifndef _BRepSolidSweep_ChordFit_HeaderFile
#define _BRepSolidSweep_ChordFit_HeaderFile

#include <cmath>
#include <limits>

namespace BRepSolidSweep
{
//! Intervals of a circular arc whose chord stays within theTolerance.
//! A non-positive or infinite radius is a straight span: the two endpoints.
inline int ChordIntervals(double theArcLength, double theRadius, double theTolerance)
{
  if (!(theArcLength > 0.0) || !std::isfinite(theArcLength) || !(theRadius > 0.0)
      || !std::isfinite(theRadius) || !(theTolerance > 0.0) || !std::isfinite(theTolerance))
  {
    return 1;
  }

  const double aRatio = theTolerance / theRadius;
  if (aRatio >= 2.0)
  {
    return 1;
  }

  // Factor the dimensional product to keep its square root representable.
  const double aChord =
    (std::sqrt(theRadius) * std::sqrt(theTolerance)) * (2.0 * std::sqrt(2.0 - aRatio));
  constexpr int aLimit = 1024;
  const double  aCount = std::ceil(theArcLength / aChord);
  if (aCount <= 1.0)
  {
    return 1;
  }
  return aCount >= aLimit ? aLimit : static_cast<int>(aCount);
}

//! Estimate intervals for cubic Hermite interpolation of a screw trajectory in angular parameter.
//! Its fourth derivative is bounded by theMaxRadius; axial translation is reproduced exactly.
//! The exact-arithmetic positional error bound is theMaxRadius * step^4 / 384.
//! Floating-point estimates still require an independent residual check.
//! Invalid inputs or an unrepresentable count return the largest int.
inline int HermiteScrewIntervals(double theAngle, double theMaxRadius, double theTolerance)
{
  const int aLimit = std::numeric_limits<int>::max();
  if (!std::isfinite(theAngle) || !std::isfinite(theMaxRadius) || theMaxRadius < 0.0
      || !std::isfinite(theTolerance) || !(theTolerance > 0.0))
  {
    return aLimit;
  }
  if (theAngle == 0.0 || theMaxRadius == 0.0)
  {
    return 1;
  }

  // Evaluate the fourth-root step estimate without overflowing intermediate ratios.
  const double aLogCount =
    std::log(std::abs(theAngle))
    + 0.25 * (std::log(theMaxRadius) - std::log(theTolerance) - std::log(384.0));
  if (aLogCount <= 0.0)
  {
    return 1;
  }
  if (aLogCount >= std::log(static_cast<double>(aLimit)))
  {
    return aLimit;
  }
  const double aCount = std::ceil(std::exp(aLogCount));
  return aCount >= static_cast<double>(aLimit) ? aLimit : static_cast<int>(aCount);
}

} // namespace BRepSolidSweep

#endif
