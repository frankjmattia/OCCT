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

#include <Intf_Interference.hxx>
#include <Intf_SectionPoint.hxx>
#include <Intf_TangentZone.hxx>
#include <gp_Pnt.hxx>
#include <gtest/gtest.h>

#include <initializer_list>

namespace
{
class TestInterference : public Intf_Interference
{
public:
  TestInterference()
      : Intf_Interference(false)
  {
  }

  void Append(const Intf_TangentZone& theZone) { myTZones.Append(theZone); }
};

// Different ordinates distinguish duplicate logical identities with different payloads.
Intf_TangentZone makeZone(std::initializer_list<int> theKeys, double theBase)
{
  Intf_TangentZone aZone;
  int              anIndex = 0;
  for (const int aKey : theKeys)
  {
    ++anIndex;
    aZone.Append(Intf_SectionPoint(gp_Pnt(aKey, theBase + anIndex, 0),
                                   Intf_VERTEX,
                                   aKey,
                                   0,
                                   0.,
                                   Intf_VERTEX,
                                   aKey,
                                   0,
                                   0.,
                                   1.));
  }
  return aZone;
}
} // namespace

//==================================================================================================

TEST(Intf_InterferenceTest, IndexedZoneRetainsFirstSharedEdgeAndPayloadOrder)
{
  TestInterference anInterference;
  anInterference.Append(makeZone({1, 2, 3, 4}, 100));
  const Intf_TangentZone aZone =
    makeZone({2, 30, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20}, 200);
  ASSERT_TRUE(anInterference.Insert(aZone));
  ASSERT_EQ(anInterference.NbTangentZones(), 1);
  const Intf_TangentZone& aResult = anInterference.ZoneValue(1);
  ASSERT_EQ(aResult.NumberOfPoints(), 22);
  EXPECT_EQ(aResult.GetPoint(1).Pnt().Y(), 101);
  EXPECT_EQ(aResult.GetPoint(2).Pnt().Y(), 102);
  EXPECT_EQ(aResult.GetPoint(3).Pnt().Y(), 202);
  EXPECT_EQ(aResult.GetPoint(4).Pnt().Y(), 201);
  for (int i = 5; i <= 20; ++i)
  {
    EXPECT_EQ(aResult.GetPoint(i).Pnt().Y(), 225 - i);
  }
  EXPECT_EQ(aResult.GetPoint(21).Pnt().Y(), 103);
  EXPECT_EQ(aResult.GetPoint(22).Pnt().Y(), 104);
}

//==================================================================================================

TEST(Intf_InterferenceTest, IndexedZoneRetainsLastPointOnlyMatch)
{
  TestInterference anInterference;
  anInterference.Append(makeZone({1, 2, 3}, 100));
  const Intf_TangentZone aZone =
    makeZone({2, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 2, 40}, 200);
  ASSERT_TRUE(anInterference.Insert(aZone));
  ASSERT_EQ(anInterference.NbTangentZones(), 1);
  const Intf_TangentZone& aResult = anInterference.ZoneValue(1);
  ASSERT_EQ(aResult.NumberOfPoints(), 23);
  EXPECT_EQ(aResult.GetPoint(1).Pnt().Y(), 101);
  EXPECT_EQ(aResult.GetPoint(2).Pnt().Y(), 218);
  EXPECT_EQ(aResult.GetPoint(3).Pnt().Y(), 219);
  for (int i = 4; i <= 21; ++i)
  {
    EXPECT_EQ(aResult.GetPoint(i).Pnt().Y(), 197 + i);
  }
  EXPECT_EQ(aResult.GetPoint(22).Pnt().Y(), 102);
  EXPECT_EQ(aResult.GetPoint(23).Pnt().Y(), 103);
}
