// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include "NumLib/TimeStepping/TimeStep.h"

TEST(NumLib, TimeStep)
{
    // initial
    NumLib::TimeStep const t1{NumLib::Time{1.}};
    ASSERT_EQ(1., t1.current()());
    ASSERT_EQ(1., t1.previous()());
    ASSERT_EQ(.0, t1.dt());
    ASSERT_EQ(0u, t1.timeStepNumber());

    NumLib::TimeStep const t2{NumLib::Time{0.}, NumLib::Time{1.}, 1};
    ASSERT_EQ(1., t2.current()());
    ASSERT_EQ(0., t2.previous()());
    ASSERT_EQ(1., t2.dt());
    ASSERT_EQ(1u, t2.timeStepNumber());

    // copy
    const NumLib::TimeStep& t3(t2);
    ASSERT_EQ(1., t3.current()());
    ASSERT_EQ(0., t3.previous()());
    ASSERT_EQ(1., t3.dt());
    ASSERT_EQ(1u, t3.timeStepNumber());

    // comparison
    ASSERT_EQ(t2.current(), t3.current());
}
