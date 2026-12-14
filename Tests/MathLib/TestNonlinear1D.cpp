// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <limits>
#include <type_traits>

#include "BaseLib/Logging.h"
#include "MathLib/Nonlinear/Root1D.h"

double f(double x)
{
    return x * x - 1;
}

template <typename T>
class MathLibRegulaFalsi : public ::testing::Test
{
};

namespace NL = MathLib::Nonlinear;
using RegulaFalsiTypes = ::testing::Types<NL::Unmodified, NL::Illinois,
                                          NL::Pegasus, NL::AndersonBjorck>;

TYPED_TEST_SUITE(MathLibRegulaFalsi, RegulaFalsiTypes);

TYPED_TEST(MathLibRegulaFalsi, QuadraticFunction)
{
    auto rf = NL::makeRegulaFalsi<TypeParam>(f, -0.1, 1.1);
    double old_range = rf.getRange();

    auto const format_double =
        [p = std::numeric_limits<double>::max_digits10](double const value)
    { return fmt::format("{:23.{}g}", value, p); };
    DBUG(" 0 -- x ~ {}, range = {}", format_double(rf.getResult()),
         format_double(old_range));

    for (unsigned n = 0; n < 10; ++n)
    {
        rf.step(1);
        double const range = rf.getRange();
        // expect that the interval of the root search shrinks
        EXPECT_GT(old_range, range);
        old_range = range;
        DBUG("{:2d} -- x ~ {}, range = {}", n + 1,
             format_double(rf.getResult()), format_double(range));

        if (range < std::numeric_limits<double>::epsilon())
        {
            break;
        }
    }

    auto const error = std::abs(f(rf.getResult()));

    if (!std::is_same_v<NL::Unmodified, TypeParam>)
    {
        EXPECT_GT(std::numeric_limits<double>::epsilon(), old_range);
        EXPECT_GT(std::numeric_limits<double>::epsilon(), error);
    }
    else
    {
        // The unmodified regula falsi method converges very slowly.
        EXPECT_GT(100.0 * std::numeric_limits<double>::epsilon(), error);
    }
}
