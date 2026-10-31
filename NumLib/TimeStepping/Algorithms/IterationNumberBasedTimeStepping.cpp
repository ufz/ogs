// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "IterationNumberBasedTimeStepping.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>

#include "BaseLib/Algorithm.h"
#include "BaseLib/Error.h"
#include "IterationNumberBasedTimeStepping.h"
#include "MathLib/InterpolationAlgorithms/PiecewiseConstantInterpolation.h"
#include "MathLib/InterpolationAlgorithms/PiecewiseLinearInterpolation.h"

namespace NumLib
{
IterationNumberBasedTimeStepping::IterationNumberBasedTimeStepping(
    double const t_initial, double const t_end, double const min_dt,
    double const max_dt, double const initial_dt,
    MultiplyerInterpolationType const multiplier_interpolation_type,
    std::vector<int>&& iter_times_vector,
    std::vector<double>&& multiplier_vector)
    : TimeStepAlgorithm(t_initial, t_end),
      _iter_times_vector(std::move(iter_times_vector)),
      _multiplier_vector(std::move(multiplier_vector)),
      _min_dt(min_dt),
      _max_dt(max_dt),
      _initial_dt(initial_dt),
      _multiplier_interpolation_type(multiplier_interpolation_type),
      _max_iter(_iter_times_vector.empty() ? 0 : _iter_times_vector.back())
{
    if (_iter_times_vector.empty())
    {
        OGS_FATAL("Vector of iteration numbers must not be empty.");
    }
    if (_iter_times_vector.size() != _multiplier_vector.size())
    {
        OGS_FATAL(
            "Vector of iteration numbers must be of the same size as the "
            "vector of multipliers.");
    }
    // The interpolations in findMultiplier() reject equal supporting points;
    // checking here reports that at input instead of after the first step.
    if (std::adjacent_find(std::begin(_iter_times_vector),
                           std::end(_iter_times_vector),
                           std::greater_equal<>{}) !=
        std::end(_iter_times_vector))
    {
        OGS_FATAL("Vector of iteration numbers must be strictly increasing.");
    }
}

double IterationNumberBasedTimeStepping::next(double const /*solution_error*/,
                                              int const number_iterations,
                                              NumLib::TimeStep& ts_previous,
                                              NumLib::TimeStep& ts_current)
{
    _iter_times = number_iterations;

    if (ts_previous.isAccepted())
    {
        ts_previous = ts_current;
    }

    // confirm current time and move to the next if accepted
    if (ts_current.isAccepted())
    {
        ts_previous.setAccepted(true);
        return getNextTimeStepSize(ts_previous, ts_current);
    }

    double dt = getNextTimeStepSize(ts_previous, ts_current);
    // In case it is the first time be rejected, re-computed dt again with
    // current dt
    if (std::abs(dt - ts_current.dt()) < std::numeric_limits<double>::epsilon())
    {
        // time step was rejected, keep dt for the next dt computation.
        ts_previous =  // essentially equal to _ts_prev.dt = _ts_current.dt.
            TimeStep{ts_previous.previous(), ts_previous.previous() + dt,
                     ts_previous.timeStepNumber()};
        dt = getNextTimeStepSize(ts_previous, ts_current);
    }

    // time step was rejected, keep dt for the next dt computation.
    ts_previous =  // essentially equal to ts_previous.dt = _ts_current.dt.
        TimeStep{ts_previous.previous(), ts_previous.previous() + dt,
                 ts_previous.timeStepNumber()};
    ts_current = TimeStep{ts_current.previous(), ts_current.previous() + dt,
                          ts_current.timeStepNumber()};

    return dt;
}

double findMultiplier(
    int const number_iterations, bool const current_time_step_is_accepted,
    std::vector<int> const& nonlinear_iteration_numbers,
    std::vector<double> const& multipliers,
    MultiplyerInterpolationType const multiplier_interpolation_type)
{
    double const multiplier = [&]
    {
        switch (multiplier_interpolation_type)
        {
            case MultiplyerInterpolationType::PiecewiseLinear:
            {
                auto const& pwli = MathLib::PiecewiseLinearInterpolation(
                    nonlinear_iteration_numbers, multipliers, false);
                return pwli.getValue(number_iterations);
            }
            case MultiplyerInterpolationType::PiecewiseConstant:
            {
                auto const& piecewise_constant_interpolation =
                    MathLib::PiecewiseConstantInterpolation(
                        nonlinear_iteration_numbers, multipliers);
                return piecewise_constant_interpolation.value(
                    number_iterations);
            }
        }
        OGS_FATAL("Unknown multiplier interpolation type.");
    }();

    if (!current_time_step_is_accepted && (multiplier >= 1.0))
    {
        return *std::min_element(multipliers.begin(), multipliers.end());
    }

    return multiplier;
}

double IterationNumberBasedTimeStepping::getNextTimeStepSize(
    NumLib::TimeStep const& ts_previous,
    NumLib::TimeStep const& ts_current) const
{
    double dt = 0.0;

    // In first time step and first non-linear iteration take the initial dt.
    if (ts_previous.timeStepNumber() == 0 && _iter_times == 0)
    {
        dt = _initial_dt;
    }
    else
    {
        // Attention: for the first time step and second iteration the
        // ts_prev.dt is 0 and 0*multiplier is the next dt, which will be
        // clamped to the minimum dt.
        dt = ts_previous.dt() *
             findMultiplier(_iter_times, ts_current.isAccepted(),
                            _iter_times_vector, _multiplier_vector,
                            _multiplier_interpolation_type);
    }

    return std::clamp(dt, _min_dt, _max_dt);
}

bool IterationNumberBasedTimeStepping::canReduceTimestepSize(
    NumLib::TimeStep const& timestep_previous,
    NumLib::TimeStep const& timestep_current) const
{
    return NumLib::canReduceTimestepSize(timestep_previous, timestep_current,
                                         _min_dt);
}

}  // namespace NumLib
