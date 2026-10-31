// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <memory>

namespace BaseLib
{
class ConfigTree;
}

namespace NumLib
{
class TimeStepAlgorithm;

struct EvolutionaryPIDcontrollerParameters final
{
    double t0;
    double t_end;
    double h0;
    double h_min;
    double h_max;
    double rel_h_min;
    double rel_h_max;
    double tol;
};

/// Parse an EvolutionaryPIDcontroller time stepper from the given
/// configuration
EvolutionaryPIDcontrollerParameters parseEvolutionaryPIDcontroller(
    BaseLib::ConfigTree const& config);

/// Create an EvolutionaryPIDcontroller time stepper from the given
/// configuration
std::unique_ptr<TimeStepAlgorithm> createEvolutionaryPIDcontroller(
    EvolutionaryPIDcontrollerParameters const& config);
}  // end of namespace NumLib
