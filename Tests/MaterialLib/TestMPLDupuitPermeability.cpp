// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <limits>
#include <vector>

#include "MaterialLib/MPL/Properties/DupuitPermeability.h"
#include "ParameterLib/ConstantParameter.h"
#include "TestMPL.h"

TEST(MaterialPropertyLib, DupuitPermeabilityScalar)
{
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    double const k = 2.5e-12;
    double const p = 3.0e5;
    ParameterLib::ConstantParameter<double> const parameter("k", k);
    MPL::DupuitPermeability const dupuit{"dupuit", parameter};
    MPL::Property const& property = dupuit;

    ParameterLib::SpatialPosition const pos;
    MPL::VariableArray vars;
    vars.liquid_phase_pressure = p;

    EXPECT_DOUBLE_EQ(p * k, property.value<double>(vars, pos, nan, nan));
    EXPECT_DOUBLE_EQ(
        k, property.dValue<double>(vars, MPL::Variable::liquid_phase_pressure,
                                   pos, nan, nan));
    EXPECT_EQ(0.0,
              property.dValue<double>(vars, MPL::Variable::temperature, pos,
                                      nan, nan));
    // Overload with the previous-step variable array.
    EXPECT_DOUBLE_EQ(k, property.dValue<double>(
                            vars, vars, MPL::Variable::liquid_phase_pressure,
                            pos, nan, nan));
}

TEST(MaterialPropertyLib, DupuitPermeabilityMatrix)
{
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> const k = {1e-12, 2e-12, 3e-12, 4e-12};
    double const p = 1.5e5;
    ParameterLib::ConstantParameter<double> const parameter("k", k);
    MPL::DupuitPermeability const dupuit{"dupuit", parameter};
    MPL::Property const& property = dupuit;

    ParameterLib::SpatialPosition const pos;
    MPL::VariableArray vars;
    vars.liquid_phase_pressure = p;

    Eigen::Matrix2d const k_matrix =
        Eigen::Map<Eigen::Matrix<double, 2, 2, Eigen::RowMajor> const>(
            k.data());

    auto const value = property.value<Eigen::Matrix2d>(vars, pos, nan, nan);
    EXPECT_EQ(p * k_matrix, value);

    auto const dvalue = property.dValue<Eigen::Matrix2d>(
        vars, MPL::Variable::liquid_phase_pressure, pos, nan, nan);
    EXPECT_EQ(k_matrix, dvalue);

    auto const dvalue_other = property.dValue<Eigen::Matrix2d>(
        vars, MPL::Variable::temperature, pos, nan, nan);
    EXPECT_EQ(Eigen::Matrix2d::Zero(), dvalue_other);

    // Overload with the previous-step variable array.
    auto const dvalue_prev = property.dValue<Eigen::Matrix2d>(
        vars, vars, MPL::Variable::liquid_phase_pressure, pos, nan, nan);
    EXPECT_EQ(k_matrix, dvalue_prev);
}
