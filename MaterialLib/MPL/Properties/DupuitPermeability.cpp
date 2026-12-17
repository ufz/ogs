// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "MaterialLib/MPL/Properties/DupuitPermeability.h"

namespace MaterialPropertyLib
{
DupuitPermeability::DupuitPermeability(
    std::string name, ParameterLib::Parameter<double> const& parameter)
    : parameter_(parameter)
{
    name_ = std::move(name);
}

namespace
{
PropertyDataType scaled(std::vector<double> const& permeability_values,
                        double const factor)
{
    return std::visit(
        [factor](auto const& permeability) -> PropertyDataType
        {
            using T = std::decay_t<decltype(permeability)>;
            if constexpr (std::is_same_v<T, double>)
            {
                return factor * permeability;
            }
            else
            {
                return (factor * permeability).eval();
            }
        },
        fromVector(permeability_values));
}
}  // namespace

PropertyDataType DupuitPermeability::value(
    MaterialPropertyLib::VariableArray const& variable_array,
    ParameterLib::SpatialPosition const& pos, double const t,
    double const /*dt*/) const
{
    return scaled(parameter_(t, pos), variable_array.liquid_phase_pressure);
}

PropertyDataType DupuitPermeability::dValue(
    MaterialPropertyLib::VariableArray const& /*variable_array*/,
    MaterialPropertyLib::VariableArray const& /*variable_array_prev*/,
    Variable const variable, ParameterLib::SpatialPosition const& pos,
    double const t, double const /*dt*/) const
{
    // value = pressure * permeability, so d(value)/d(pressure) = permeability
    // and the derivative w.r.t. any other variable vanishes.
    if (variable != Variable::liquid_phase_pressure)
    {
        // Zero of the same type as the value, without evaluating parameter_.
        return fromVector(
            std::vector<double>(parameter_.getNumberOfGlobalComponents(), 0.));
    }
    return scaled(parameter_(t, pos), 1.);
}

}  // namespace MaterialPropertyLib
