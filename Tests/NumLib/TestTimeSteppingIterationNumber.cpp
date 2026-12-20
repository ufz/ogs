// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <algorithm>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/transform.hpp>
#include <range/v3/view/zip.hpp>
#include <tuple>
#include <utility>
#include <vector>

#include "NumLib/TimeStepping/Algorithms/IterationNumberBasedTimeStepping.h"
#include "NumLib/TimeStepping/Algorithms/MultiplyerInterpolationType.h"
#include "NumLib/TimeStepping/TimeStep.h"
#include "Tests/TestTools.h"
#include "TimeSteppingTestingTools.h"

TEST(NumLib, TimeSteppingIterationNumberBasedConstructor_emptyInput)
{
    std::vector<int> nonlinear_iteration_numbers = {};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    EXPECT_THROW(
        NumLib::IterationNumberBasedTimeStepping const alg(
            1, 31, 1, 10, 1, multiplier_interpolation_type,
            std::move(nonlinear_iteration_numbers), std::move(multipliers)),
        std::runtime_error);
}

TEST(NumLib,
     TimeSteppingIterationNumberBasedConstructor_unsortedIterationNumbers)
{
    std::vector<int> nonlinear_iteration_numbers = {3, 2, 1};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    EXPECT_THROW(
        NumLib::IterationNumberBasedTimeStepping const alg(
            1, 31, 1, 10, 1, multiplier_interpolation_type,
            std::move(nonlinear_iteration_numbers), std::move(multipliers)),
        std::runtime_error);
}

TEST(NumLib, TimeSteppingIterationNumberBasedConstructor_equalIterationNumbers)
{
    std::vector<int> nonlinear_iteration_numbers = {1, 2, 2, 3};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    EXPECT_THROW(
        NumLib::IterationNumberBasedTimeStepping const alg(
            1, 31, 1, 10, 1, multiplier_interpolation_type,
            std::move(nonlinear_iteration_numbers), std::move(multipliers)),
        std::runtime_error);
}

TEST(NumLib,
     TimeSteppingIterationNumberBasedConstructor_inputVectorSizeMismatch)
{
    std::vector<int> nonlinear_iteration_numbers = {1, 2, 3};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    EXPECT_THROW(
        NumLib::IterationNumberBasedTimeStepping const alg(
            1, 31, 1, 10, 1, multiplier_interpolation_type,
            std::move(nonlinear_iteration_numbers), std::move(multipliers)),
        std::runtime_error);
}

TEST(NumLib, findMultiplierTimestepAcceptedPiecewiseConstant)
{
    std::vector<int> nonlinear_iteration_numbers = {1, 2, 3, 4};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = true;
    for (auto const [n, m] :
         ranges::views::zip(nonlinear_iteration_numbers, multipliers))
    {
        auto const multiplier = NumLib::findMultiplier(
            n, current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers,
            NumLib::MultiplyerInterpolationType::PiecewiseConstant);

        EXPECT_EQ(m, multiplier);
    }
}

TEST(
    NumLib,
    findMultiplierTimestepAcceptedPiecewiseLinearInterpolationAtIntervalBoundaries)
{
    std::vector<int> nonlinear_iteration_numbers = {2, 4, 6, 8};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = true;
    for (auto const [n, m] :
         ranges::views::zip(nonlinear_iteration_numbers, multipliers))
    {
        auto const multiplier = NumLib::findMultiplier(
            n, current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers, NumLib::MultiplyerInterpolationType::PiecewiseLinear);

        EXPECT_EQ(m, multiplier);
    }
}

TEST(
    NumLib,
    findMultiplierTimestepAcceptedPiecewiseLinearInterpolationOutsideBoundaries)
{
    std::vector<int> nonlinear_iteration_numbers = {2, 4, 6, 8};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = true;

    {
        // only one nonlinear iteration
        auto const multiplier = NumLib::findMultiplier(
            1, current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers, NumLib::MultiplyerInterpolationType::PiecewiseLinear);
        EXPECT_EQ(multipliers.front(), multiplier);
    }

    {
        // more nonlinear iterations as in the vector
        // nonlinear_iteration_numbers
        auto const multiplier = NumLib::findMultiplier(
            nonlinear_iteration_numbers.back() + 1,
            current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers, NumLib::MultiplyerInterpolationType::PiecewiseLinear);
        EXPECT_EQ(multipliers.back(), multiplier);
    }
}

TEST(
    NumLib,
    findMultiplierTimestepAcceptedPiecewiseConstantInterpolationOutsideBoundaries)
{
    std::vector<int> nonlinear_iteration_numbers = {2, 4, 6, 8};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = true;

    {
        // only one nonlinear iteration
        auto const multiplier = NumLib::findMultiplier(
            1, current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers,
            NumLib::MultiplyerInterpolationType::PiecewiseConstant);
        EXPECT_EQ(multipliers.front(), multiplier);
    }

    {
        // more nonlinear iterations as in the vector
        // nonlinear_iteration_numbers
        auto const multiplier = NumLib::findMultiplier(
            nonlinear_iteration_numbers.back() + 1,
            current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers, NumLib::MultiplyerInterpolationType::PiecewiseLinear);
        EXPECT_EQ(multipliers.back(), multiplier);
    }
}

TEST(NumLib,
     findMultiplierTimestepAcceptedPiecewiseLinearInterpolationInIntervalCenter)
{
    std::vector<int> nonlinear_iteration_numbers = {2, 4, 6, 8};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = true;
    // check with iteration numbers not contained in vector
    // nonlinear_iteration_numbers
    for (std::size_t i = 1; i < nonlinear_iteration_numbers.size(); ++i)
    {
        auto const multiplier = NumLib::findMultiplier(
            (nonlinear_iteration_numbers[i] +
             nonlinear_iteration_numbers[i - 1]) /
                2,
            current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers, NumLib::MultiplyerInterpolationType::PiecewiseLinear);

        EXPECT_EQ((multipliers[i] + multipliers[i - 1]) / 2, multiplier);
    }
}

TEST(NumLib, findMultiplierTimestepRejected)
{
    std::vector<int> nonlinear_iteration_numbers = {1, 2, 3, 4};
    std::vector<double> multipliers = {2.0, 1.0, 0.5, 0.25};

    bool const current_time_step_is_accepted = false;
    for (auto const [n, m] :
         ranges::views::zip(nonlinear_iteration_numbers, multipliers))
    {
        auto const multiplier = NumLib::findMultiplier(
            n, current_time_step_is_accepted, nonlinear_iteration_numbers,
            multipliers,
            NumLib::MultiplyerInterpolationType::PiecewiseConstant);

        if (m < 1)
        {
            EXPECT_EQ(m, multiplier);
        }
        else
        {
            // in case of a rejected timestep and multiplier >= 1: the smallest
            // of the multipliers
            auto const min_multiplier =
                *std::min_element(multipliers.begin(), multipliers.end());

            EXPECT_EQ(min_multiplier, multiplier);
        }
    }
}

TEST(NumLib, TimeSteppingIterationNumberBased1)
{
    std::vector<int> iter_times_vector = {0, 3, 5, 7};
    std::vector<double> multiplier_vector = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    NumLib::IterationNumberBasedTimeStepping alg(
        1, 31, 1, 10, 1, multiplier_interpolation_type,
        std::move(iter_times_vector), std::move(multiplier_vector));

    const double solution_error = 0.;
    auto const end_time = alg.end();
    NumLib::TimeStep previous_timestep(alg.begin());
    NumLib::TimeStep current_timestep(alg.begin());
    auto timestepper_dt =
        alg.next(solution_error, 1, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt = (current_timestep.current() + timestepper_dt > end_time)
                         ? end_time() - current_timestep.current()()
                         : timestepper_dt;
    NumLib::updateTimeSteps(timestepper_dt, previous_timestep,
                            current_timestep);
    ASSERT_EQ(1u, current_timestep.timeStepNumber());
    ASSERT_EQ(1., current_timestep.previous()());
    ASSERT_EQ(2., current_timestep.current()());
    ASSERT_EQ(1., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());

    auto timestepper_dt1 =
        alg.next(solution_error, 1, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt1 = (current_timestep.current() + timestepper_dt1 > end_time)
                          ? end_time() - current_timestep.current()()
                          : timestepper_dt1;
    NumLib::updateTimeSteps(timestepper_dt1, previous_timestep,
                            current_timestep);

    auto timestepper_dt2 =
        alg.next(solution_error, 3, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt2 = (current_timestep.current() + timestepper_dt2 > end_time)
                          ? end_time() - current_timestep.current()()
                          : timestepper_dt2;
    NumLib::updateTimeSteps(timestepper_dt2, previous_timestep,
                            current_timestep);
    ASSERT_EQ(3u, current_timestep.timeStepNumber());
    ASSERT_EQ(4., current_timestep.previous()());
    ASSERT_EQ(6., current_timestep.current()());
    ASSERT_EQ(2., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());

    auto timestepper_dt3 =
        alg.next(solution_error, 5, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt3 = (current_timestep.current() + timestepper_dt3 > end_time)
                          ? end_time() - current_timestep.current()()
                          : timestepper_dt3;
    NumLib::updateTimeSteps(timestepper_dt3, previous_timestep,
                            current_timestep);
    ASSERT_EQ(4u, current_timestep.timeStepNumber());
    ASSERT_EQ(6., current_timestep.previous()());
    ASSERT_EQ(7., current_timestep.current()());
    ASSERT_EQ(1., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());

    auto timestepper_dt4 =
        alg.next(solution_error, 7, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt4 = (current_timestep.current() + timestepper_dt4 > end_time)
                          ? end_time() - current_timestep.current()()
                          : timestepper_dt4;
    NumLib::updateTimeSteps(timestepper_dt4, previous_timestep,
                            current_timestep);
    ASSERT_EQ(5u, current_timestep.timeStepNumber());
    ASSERT_EQ(7., current_timestep.previous()());
    ASSERT_EQ(8., current_timestep.current()());
    ASSERT_EQ(1., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());

    auto timestepper_dt5 =
        alg.next(solution_error, 8, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    timestepper_dt5 = (current_timestep.current() + timestepper_dt5 > end_time)
                          ? end_time() - current_timestep.current()()
                          : timestepper_dt5;
    NumLib::updateTimeSteps(timestepper_dt5, previous_timestep,
                            current_timestep);
    ASSERT_EQ(6u, current_timestep.timeStepNumber());
    ASSERT_EQ(8., current_timestep.previous()());
    ASSERT_EQ(9, current_timestep.current()());
    ASSERT_EQ(1., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());

    auto const timestepper_dt6 =
        alg.next(solution_error, 4, previous_timestep, current_timestep);
    ASSERT_TRUE(current_timestep.isAccepted());
    NumLib::updateTimeSteps(timestepper_dt6, previous_timestep,
                            current_timestep);
    ASSERT_EQ(7u, current_timestep.timeStepNumber());
    ASSERT_EQ(9., current_timestep.previous()());
    ASSERT_EQ(10, current_timestep.current()());
    ASSERT_EQ(1., current_timestep.dt());
    ASSERT_TRUE(current_timestep.isAccepted());
}

TEST(NumLib, TimeSteppingIterationNumberBased2)
{
    std::vector<int> iter_times_vector = {0, 3, 5, 7};
    std::vector<double> multiplier_vector = {2.0, 1.0, 0.5, 0.25};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    NumLib::IterationNumberBasedTimeStepping alg(
        1, 31, 1, 10, 1, multiplier_interpolation_type,
        std::move(iter_times_vector), std::move(multiplier_vector));

    std::vector<int> const nr_iterations = {0, 2, 2, 2, 4, 6, 8, 4, 1};
    std::vector<double> const expected_vec_t = {1,  2,  4,  8,  16,
                                                24, 28, 29, 30, 31};

    std::vector<double> vec_t = timeStepping(alg, nr_iterations, {}, {});

    ASSERT_EQ(expected_vec_t.size(), vec_t.size());
    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      std::numeric_limits<double>::epsilon());
}

TEST(NumLib, TimeSteppingIterationNumberBased2FixedOutputTimes)
{
    std::vector<int> iter_times_vector = {0, 3, 5, 7};
    std::vector<double> multiplier_vector = {2.0, 1.0, 0.5, 0.25};
    std::vector<double> const fixed_output_times = {5, 20};
    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    NumLib::IterationNumberBasedTimeStepping alg(
        1, 31, 1, 10, 1, multiplier_interpolation_type,
        std::move(iter_times_vector), std::move(multiplier_vector));

    std::vector<int> const nr_iterations = {0, 2, 2, 2, 4, 6, 8,
                                            4, 1, 1, 1, 1, 1};
    std::vector<double> const expected_vec_t = {1,  2,  4,  5,  7,  9,  10,
                                                11, 12, 14, 18, 20, 24, 31};

    std::vector<double> vec_t =
        timeStepping(alg, nr_iterations, fixed_output_times, {});

    EXPECT_EQ(expected_vec_t.size(), vec_t.size());
    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      std::numeric_limits<double>::epsilon());
}

TEST(NumLib, TimeSteppingIterationNumberBased_simple)
{
    // *** initialization of IterationNumberBaseTimeStepping object
    constexpr int number_of_multipliers = 20;
    std::vector multiplier_vector(number_of_multipliers, 1.0);

    auto iter_times_vector =
        ranges::views::iota(1, static_cast<int>(multiplier_vector.size() + 1)) |
        ranges::to<std::vector>;

    std::vector<double> const fixed_output_times = {};

    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;

    double const t_initial = 0.0;
    double const t_end = 8000.0;
    double const min_dt = 0.001;
    double const max_dt = 2100;
    double const initial_dt = 100;

    NumLib::IterationNumberBasedTimeStepping alg(
        t_initial, t_end, min_dt, max_dt, initial_dt,
        multiplier_interpolation_type, std::move(iter_times_vector),
        std::move(multiplier_vector));
    // *** end initialization of IterationNumberBaseTimeStepping object

    std::vector<int> const rejected_steps = {};
    std::vector<int> const nr_iterations = {
        0, 4, 3,  9, 3,  5, 4, 3, 3, 7, 10, 4, 3, 3, 3, 5, 3, 4, 7, 15,
        3, 7, 15, 3, 11, 8, 4, 5, 5, 4, 3,  3, 3, 3, 3, 3, 3, 5, 3, 3,
        3, 3, 3,  3, 7,  5, 4, 4, 3, 3, 3,  3, 3, 3, 3, 3, 3, 3, 3, 4,
        4, 3, 3,  3, 3,  3, 3, 3, 3, 3, 3,  3, 3, 3, 3, 3, 4, 3, 3, 3};

    auto const expected_vec_t =
        ranges::views::iota(0, static_cast<int>(nr_iterations.size()) + 1) |
        ranges::views::transform([](int i) { return (i * 100.0); }) |
        ranges::to<std::vector>;

    std::vector<double> const vec_t =
        timeStepping(alg, nr_iterations, fixed_output_times, rejected_steps);

    EXPECT_EQ(expected_vec_t.size(), vec_t.size());
    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      std::numeric_limits<double>::epsilon());
}

TEST(NumLib, TimeSteppingIterationNumberBased_simple2)
{
    // *** initialization of IterationNumberBaseTimeStepping object
    constexpr int number_of_multipliers = 20;
    std::vector multiplier_vector(number_of_multipliers - 1, 1.0);
    multiplier_vector.emplace_back(0.1);  // multiplier for rejected step

    auto iter_times_vector =
        ranges::views::iota(1, static_cast<int>(multiplier_vector.size() + 1)) |
        ranges::to<std::vector>;

    std::vector<double> const fixed_output_times = {};

    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    double const t_initial = 0.0;
    double const t_end = 200.0;
    double const min_dt = 10;
    double const max_dt = 200;
    double const initial_dt = 100;
    NumLib::IterationNumberBasedTimeStepping alg(
        t_initial, t_end, min_dt, max_dt, initial_dt,
        multiplier_interpolation_type, std::move(iter_times_vector),
        std::move(multiplier_vector));
    // *** end initialization of IterationNumberBaseTimeStepping object

    std::vector<int> const rejected_steps = {2};
    std::vector<int> const nr_iterations = {0, 4, 3, 3,  3,  3,
                                            3, 3, 9, 10, 19, 1};
    // current time step size:
    std::vector<double> const expected_vec_t = {
        0, 100, 200, 110, 120, 130, 140, 150, 160, 170, 180, 190, 200};

    std::vector<double> const vec_t =
        timeStepping(alg, nr_iterations, fixed_output_times, rejected_steps);

    EXPECT_EQ(expected_vec_t.size(), vec_t.size());
    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      std::numeric_limits<double>::epsilon());
}

// extracted from Sandwich-0c-Aqeel-R5DeCoT68
TEST(NumLib, TimeSteppingIterationNumberBasedSandwich_0c)
{
    // *** initialization of IterationNumberBaseTimeStepping object
    std::vector<double> multiplier_vector = {
        5,      4.25,   3.5,    2.75,   2,      1.6333, 1.2667,
        0.9,    0.8333, 0.7667, 0.7,    0.6333, 0.5667, 0.5,
        0.4333, 0.3667, 0.3,    0.2333, 0.1667, 0.1};

    auto iter_times_vector =
        ranges::views::iota(1, static_cast<int>(multiplier_vector.size() + 1)) |
        ranges::to<std::vector>;

    std::vector<double> const fixed_output_times = {
        0,       432000,  440640,  950400,  959040,  3024000, 3032640,
        5961600, 6480000, 7689600, 7776000, 7819200, 12528000};

    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    // *** original data
    double const t_initial = 0.0;
    double const t_end = 12528000.0;
    double const min_dt = 0.001;
    double const max_dt = 432000;
    double const initial_dt = 120;
    NumLib::IterationNumberBasedTimeStepping alg(
        t_initial, t_end, min_dt, max_dt, initial_dt,
        multiplier_interpolation_type, std::move(iter_times_vector),
        std::move(multiplier_vector));
    // *** end initialization of IterationNumberBaseTimeStepping object

    std::vector<int> const rejected_steps = {6, 8, 10, 12, 14, 14, 24};

    std::vector<int> const nr_iterations = {
        0,  4, 3, 9, 3, 5, 5,  // <- time step 6 rejected
        3,                     // <- time step 6 repeated
        3,  8,                 // <- time step 8 rejected
        10,                    // <- time step 8 repeated
        4,  4,                 // <- time step 10 rejected
        3,                     // <- time step 10 repeated
        3,  6,                 // <- time step 12 rejected
        3,                     // <- time step 12 repeated
        4,  8,                 // <- time step 14 rejected
        17,                    // <- time step 14 rejected again
        3,                     // <- time step 14 repeated (and accepted)
        9,  4, 5, 5, 4, 3, 3, 3, 3, 11,  // <- time step 24 rejected
        3                                // <- time step 24 repeated
    };

    // current timestep sizes:
    //
    // The stepper itself does not clamp to the fixed output times. A rejected
    // step's entry is the raw retry time next() writes back (previous() plus
    // the retry dt); the clamp to the next fixed output time
    // (NumLib::possiblyClampDtToNextFixedTime, applied by timeStepping()) acts
    // on the step taken from there.
    std::vector<double> const expected_vec_t = {
        0,
        120,
        450,
        1605,
        2567.4614999999999,
        5936.0767500000002,
        12673.30725,         // ts 6 rejected
        6609.7998000000007,  // ts 6 repeated
        8967.8304749999988,
        17220.937837499994,  // ts 8 rejected
        16395.627101249993,  // ts 8 repeated
        22090.518774595865,
        37751.470876297011,  // ts 10 rejected
        23656.61398476598,   // ts 10 repeated
        29137.947220361384,
        48322.613544945292,  // ts 12 rejected
        31056.413852819776,  // ts 12 repeated
        37771.047066424137,
        56236.288403836123,  // ts 14 rejected
        54389.764270094922,  // ts 14 rejected
        42756.662227525369,  // ts 14 repeated
        60206.315291379709,
        74747.111189489529,
        114734.29990929153,
        194708.67734889555,
        354657.43222810357,
        432000,
        440640,
        470880,
        576720,
        947160,  // ts 24 rejected
        836028,  // ts 24 repeated
        950400};

    std::vector<double> const vec_t =
        timeStepping(alg, nr_iterations, fixed_output_times, rejected_steps);

    EXPECT_EQ(expected_vec_t.size(), vec_t.size());
    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      5e4 * std::numeric_limits<double>::epsilon());
}

// extracted from Sandwich-0c-Aqeel-R5DeCoT68-Try47
//
// The stepper itself does not clamp to the fixed output times. As in the test
// above, a rejected step's entry is the raw retry time next() writes back; the
// clamp to the next fixed output time
// (NumLib::possiblyClampDtToNextFixedTime, applied by timeStepping()) acts on
// the step taken from there.
TEST(NumLib, TimeSteppingIterationNumberBasedSandwich_0c_ChangedMultiplier)
{
    // *** initialization of IterationNumberBaseTimeStepping object
    std::vector<double> multiplier_vector = {
        2,      1.775,  1.55,   1.325,  1.1,    1.0333, 0.9667,
        0.9,    0.8667, 0.8333, 0.8,    0.7667, 0.7333, 0.7,
        0.6667, 0.6333, 0.6,    0.5667, 0.5333, 0.5};

    auto iter_times_vector =
        ranges::views::iota(1, static_cast<int>(multiplier_vector.size() + 1)) |
        ranges::to<std::vector>;

    std::vector<double> const fixed_output_times = {
        0,       23759.9136,   23760,   28080,   32399.9136,
        32400,   86399.9136,   86400,   98280,   110159.9136,
        110160,  436319.9136,  436320,  440640,  444959.9136,
        444960,  522719.9136,  522720,  527040,  531359.9136,
        531360,  950399.9136,  950400,  963360,  976319.9136,
        976320,  1032479.9136, 1032480, 1036800, 1041119.9136,
        1041120, 2851199.9136, 2851200, 2864160, 2877119.9136,
        2877120, 2937599.9136, 2937600, 2948400, 2959199.9136,
        2959200, 3011039.9136, 3011040, 3026160, 3041279.9136,
        3041280, 5961599.9136, 5961600, 5963760, 5965919.9136,
        5965920, 6035039.9136, 6035040, 6041520, 6047999.9136,
        6048000, 6130079.9136, 6130080, 6132240, 6134399.9136,
        6134400, 6389279.9136, 6389280, 6391440, 6393599.9136,
        6393600, 6475679.9136, 6475680, 6477840, 6479999.9136,
        6480000, 7689599.9136, 7689600, 7691760, 7693919.9136,
        7693920, 7771679.9136, 7771680, 7788960, 7806239.9136,
        7806240, 12528000};

    NumLib::MultiplyerInterpolationType const multiplier_interpolation_type =
        NumLib::MultiplyerInterpolationType::PiecewiseConstant;
    double const t_initial = 0.0;
    double const t_end = 12528000.0;
    double const min_dt = 0.001;
    double const max_dt = 86400;
    double const initial_dt = 900;
    NumLib::IterationNumberBasedTimeStepping alg(
        t_initial, t_end, min_dt, max_dt, initial_dt,
        multiplier_interpolation_type, std::move(iter_times_vector),
        std::move(multiplier_vector));
    // *** end initialization of IterationNumberBaseTimeStepping object

    std::vector<int> const rejected_steps = {8,  8,  8,  8,  8,  14, 46, 48, 48,
                                             48, 48, 48, 48, 48, 48, 49, 49, 49,
                                             49, 49, 49, 49, 49, 49, 49, 50};

    std::vector<int> const nr_iterations = {
        0,  3,  3,  3,  3,  3,  5, 3, 8,  4, 9,  15, 4,  17, 4,  3,  3,  4,  7,
        32, 4,  3,  13, 4,  5,  4, 9, 4,  5, 4,  5,  5,  4,  4,  4,  5,  4,  3,
        3,  3,  3,  3,  3,  1,  3, 3, 3,  3, 3,  3,  3,  3,  8,  11, 4,  10, 6,
        13, 10, 10, 13, 15, 10, 1, 7, 12, 7, 19, 14, 24, 24, 15, 15, 32, 2,  36,
        1,  2,  1,  1,  1,  1,  1, 1, 1,  1, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  3,  1,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  7, 3, 1,  1, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  3,  3,  3,  3,  3,  3, 3, 3,  1, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  1,  1,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  4,  3,  1,
        1,  1,  1,  1,  1,  1,  1, 1, 1,  1, 3,  1,  3,  3,  1,  1,  3,  3,  3,
        1,  2,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  1,  1,  2,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  1, 1, 1,  1, 1,  1,  1,  1,  1,  1,  2,  1,  1,
        3,  3,  1,  3,  3,  1,  1, 1, 1,  1, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        2,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  4,  3,  1,  1,  1,
        1,  1,  1,  1,  1,  1,  1, 1, 3,  1, 3,  3,  3,  3,  3,  3,  3,  3,  1,
        1,  1,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  2,  2,  3,  5,  3,  3,  3,
        3,  3,  3,  1,  1,  1,  1, 1, 2,  1, 3,  2,  1,  1,  1,  1,  3,  1,  3,
        3,  1,  2,  1,  1,  1,  1, 1, 1,  1, 1,  1,  1,  1,  1,  2,  2,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 5, 3,  3, 14, 1,  1,  1,  1,  1,  1,  1,  1,
        1,  2,  1,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  1,  1,  1,  1,  1,
        1,  1,  1,  1,  1,  1,  1, 1, 2,  2, 2,  3,  3,  3,  3,  3,  3,  1,  1,
        1,  1,  1,  2,  1,  3,  2, 1, 1,  1, 1,  3,  3,  3,  3,  3,  1,  1,  1,
        3,  3,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  1,  1,  1,  2,  2,  2,  3,
        3,  3,  3,  3,  3,  1,  1, 1, 1,  1, 2,  2,  2,  1,  1,  1,  1,  1,  3,
        1,  3,  3,  3,  1,  1,  3, 3, 3,  1, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  1,  1,  1,  2,  2,  2, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 1,  4, 3,  3,  1,  1,  1,  1,  1,  1,  1,
        3,  2,  3,  3,  3,  3,  3, 3, 3,  3, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  2,  2,  2,  2,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  1,  1,  1,  1,
        2,  1,  3,  2,  1,  1,  1, 2, 3,  3, 3,  3,  3,  3,  3,  3,  1,  1,  1,
        1,  1,  1,  1,  1,  1,  1, 1, 1,  2, 2,  2,  2,  3,  3,  3,  3,  3,  3,
        3,  1,  1,  1,  2,  1,  2, 2, 2,  1, 1,  1,  2,  2,  3,  3,  1,  1,  1,
        3,  1,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  1,  1,  2,  2,  2,  2,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  1, 1,  1,  1,  1,  2,  1,  3,  2,  1,
        1,  2,  3,  3,  3,  1,  3, 3, 1,  1, 1,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  2,  2,  2,  2,  2,  3, 3, 3,  3, 3,  3,  3,  3,  1,  1,  1,  3,  1,
        3,  2,  2,  1,  1,  1,  2, 2, 3,  3, 3,  3,  3,  1,  1,  1,  1,  1,  1,
        1,  1,  1,  1,  1,  2,  2, 2, 2,  2, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  4,  2,  1,  1,  1,  1,  1,  1,
        2,  1,  3,  2,  2,  3,  3, 3, 3,  3, 3,  1,  1,  1,  1,  1,  1,  1,  1,
        1,  1,  2,  2,  2,  2,  2, 3, 3,  3, 3,  7,  3,  3,  3,  3,  3,  1,  1,
        2,  3,  3,  2,  2,  1,  1, 1, 2,  2, 2,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  1,  1,  1,  1,  1, 1, 1,  1, 1,  1,  1,  1,  2,  2,  2,  2,  3,
        3,  3,  7,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  3,  3,  3,  3, 3, 3,  3, 3,  3,  3,  3,  3,  3,  3,  3,  3,
        3,  3,  3,  1};

    // current timestep sizes:
    std::vector<double> const expected_vec_t = {0,
                                                900,
                                                2295,
                                                4457.25,
                                                7808.7375000000002,
                                                13003.543125,
                                                21055.491843750002,
                                                23759.9136,
                                                23760,
                                                23759.99136,
                                                23759.95248,
                                                23759.947297295999,
                                                23759.936065987244,
                                                23759.924832993624,
                                                23759.931572789796,
                                                23759.940503019727,
                                                23759.954344876121,
                                                23759.975799753531,
                                                23760,
                                                23760.023394378262,
                                                23760.011697189129,
                                                23760.027195964725,
                                                23760.0512190669,
                                                23760.068835207723,
                                                23760.092176594317,
                                                23760.117852119569,
                                                23760.151872190527,
                                                23760.181357386027,
                                                23760.220425270065,
                                                23760.263399942505,
                                                23760.320341383489,
                                                23760.382976968573,
                                                23760.451876112162,
                                                23760.543167477419,
                                                23760.664128536388,
                                                23760.824401939517,
                                                23761.000702682959,
                                                23761.234301168024,
                                                23761.596378819871,
                                                23762.157599180235,
                                                23763.027490738797,
                                                23764.375822654569,
                                                23766.465737124017,
                                                23769.70510455166,
                                                23776.183839406949,
                                                23786.225878432648,
                                                23801.791038922478,
                                                23825.917037681713,
                                                23863.312335758528,
                                                23921.275047777595,
                                                24011.117251407148,
                                                24150.372667032952,
                                                24366.21856125295,
                                                24344.63397183095,
                                                24500.043015669351,
                                                24705.959998755228,
                                                24671.633637674811,
                                                24585.838326672081,
                                                24562.956717227651,
                                                24552.469003177881,
                                                24543.729591060208,
                                                24532.078381403466,
                                                24521.400994004285,
                                                24517.840619015849,
                                                24553.435825708846,
                                                24552.25050532597,
                                                24544.222678849819,
                                                24543.34415625735,
                                                24531.441655426741,
                                                24527.361344503475,
                                                24522.600981759664,
                                                24520.220800387757,
                                                24519.4274859365,
                                                24518.898583191847,
                                                24518.369601103848,
                                                24519.308544310046,
                                                24518.839072706949,
                                                24519.778015913151,
                                                24521.444640104157,
                                                24524.777888486173,
                                                24531.444385250205,
                                                24544.777378778268,
                                                24571.443365834395,
                                                24624.775339946649,
                                                24731.439288171157,
                                                24944.767184620174,
                                                25371.422977518207,
                                                26032.739456510157,
                                                27057.779998947684,
                                                28080,
                                                29664.441001631087,
                                                32120.324554159277,
                                                32399.9136,
                                                32400,
                                                32400.13392,
                                                32400.341496000001,
                                                32400.6632388,
                                                32401.161940140002,
                                                32402.159342820003,
                                                32404.154148180005,
                                                32408.143758900012,
                                                32416.122980340024,
                                                32432.08142322005,
                                                32463.998308980103,
                                                32527.832080500204,
                                                32655.499623540411,
                                                32910.834709620824,
                                                33421.50488178165,
                                                34213.043648630934,
                                                35796.121182329487,
                                                38249.891359562258,
                                                42053.235134273047,
                                                47948.417985074775,
                                                57085.951403817446,
                                                71249.128202868596,
                                                86399.9136,
                                                86400,
                                                86400.133919999993,
                                                86400.341495999994,
                                                86400.6632388,
                                                86401.161940139995,
                                                86401.644034725381,
                                                86402.391281332719,
                                                86403.885774547394,
                                                86406.874760976731,
                                                86412.852733835432,
                                                86424.808679552822,
                                                86448.720570987614,
                                                86496.544353857185,
                                                86592.191919596342,
                                                86783.48705107464,
                                                87166.077314031238,
                                                87931.257839944432,
                                                89461.618891770835,
                                                92522.340995423627,
                                                97266.460256085469,
                                                98280,
                                                99850.986603067518,
                                                102286.01583782218,
                                                106060.3111516919,
                                                110159.9136,
                                                110160,
                                                110160.13391999999,
                                                110160.40176000001,
                                                110160.93744000001,
                                                110162.00880000001,
                                                110164.15152000001,
                                                110168.43696000002,
                                                110177.00784000003,
                                                110194.14960000006,
                                                110228.43312000012,
                                                110297.00016000023,
                                                110434.13424000045,
                                                110708.40240000089,
                                                111256.93872000178,
                                                112354.01136000355,
                                                114054.4739520063,
                                                116690.19096961056,
                                                120775.55234689717,
                                                127107.86248169141,
                                                136922.94319062246,
                                                152136.31828946562,
                                                175717.04969267253,
                                                212267.18336764321,
                                                268919.89056384779,
                                                355319.89056384785,
                                                436319.91359999997,
                                                436320,
                                                436320.13392000005,
                                                436320.31136400014,
                                                436320.58640220022,
                                                436321.13647860044,
                                                436322.23663140077,
                                                436324.43693700153,
                                                436328.83754820301,
                                                436337.63877060602,
                                                436355.24121541198,
                                                436390.44610502385,
                                                436460.85588424769,
                                                436601.67544269538,
                                                436883.31455959071,
                                                437446.59279338137,
                                                438319.67405575683,
                                                440065.83658050786,
                                                440640,
                                                441529.9533002128,
                                                443309.85990063846,
                                                444959.91360000003,
                                                444960,
                                                444960.13391999993,
                                                444960.34149599983,
                                                444960.75664799975,
                                                444961.49354279949,
                                                444962.96733239898,
                                                444965.91491159797,
                                                444971.81006999599,
                                                444983.60038679204,
                                                445007.18102038413,
                                                445054.34228756838,
                                                445148.66482193675,
                                                445337.3098906735,
                                                445714.60002814699,
                                                446469.18030309404,
                                                447978.34085298813,
                                                450996.66195277631,
                                                456354.18190490024,
                                                464658.33783069241,
                                                477529.77951567032,
                                                497480.51412738598,
                                                522719.91360000003,
                                                522720,
                                                522720.13391999999,
                                                522720.34149599989,
                                                522720.66323879978,
                                                522721.16194013966,
                                                522721.93492721638,
                                                522723.48090136988,
                                                522726.57284967683,
                                                522732.75674629078,
                                                522745.12453951861,
                                                522769.86012597429,
                                                522819.33129888575,
                                                522918.27364470856,
                                                523116.15833635424,
                                                523511.92771964555,
                                                524303.46648622816,
                                                525708.4477969124,
                                                527040,
                                                529703.1044061752,
                                                531359.91359999997,
                                                531360,
                                                531360.17280000006,
                                                531360.44064000016,
                                                531360.85579200031,
                                                531361.6860960006,
                                                531363.34670400119,
                                                531366.66792000225,
                                                531373.31035200448,
                                                531386.59521600895,
                                                531413.164944018,
                                                531466.304400036,
                                                531572.58331207198,
                                                531785.14113614394,
                                                532210.25678428775,
                                                533060.4880805756,
                                                534760.95067315106,
                                                538161.87585830223,
                                                544963.72622860444,
                                                557037.01063589077,
                                                575750.60146718472,
                                                604756.66725569032,
                                                649716.06922787405,
                                                719403.14228475874,
                                                805803.14228475874,
                                                892203.14228475874,
                                                950399.91359999997,
                                                950400,
                                                950400.13392000005,
                                                950400.34149600007,
                                                950400.66323880025,
                                                950401.16194014042,
                                                950401.93492721766,
                                                950402.95913509501,
                                                950404.54665730498,
                                                950407.7217017248,
                                                950414.07179056446,
                                                950426.77196824388,
                                                950452.17232360272,
                                                950502.97303432028,
                                                950604.57445575565,
                                                950807.77729862614,
                                                951214.18298436725,
                                                952026.99435584934,
                                                953652.61709881364,
                                                956903.86258474225,
                                                961943.29308793158,
                                                963360,
                                                965555.89571370604,
                                                968959.53406995046,
                                                974235.17352212919,
                                                976319.91359999997,
                                                976320,
                                                976320.13392000005,
                                                976320.34149600018,
                                                976320.66323880025,
                                                976321.30672440049,
                                                976322.59369560087,
                                                976325.16763800173,
                                                976330.31552280346,
                                                976340.61129240703,
                                                976361.20283161395,
                                                976402.38591002789,
                                                976484.75206685578,
                                                976649.48438051157,
                                                976978.94900782302,
                                                977637.87826244603,
                                                978955.73677169217,
                                                981591.45379018423,
                                                986269.85149800777,
                                                994574.00742939441,
                                                1007445.4491230438,
                                                1021604.034986058,
                                                1032479.9136,
                                                1032480,
                                                1032480.1339200001,
                                                1032480.3414960002,
                                                1032480.6632388002,
                                                1032481.1619401404,
                                                1032482.1593428208,
                                                1032484.1541481814,
                                                1032488.1437589028,
                                                1032496.1229803455,
                                                1032512.0814232309,
                                                1032540.4076593525,
                                                1032597.0601315957,
                                                1032684.8714635726,
                                                1032840.7365778316,
                                                1033152.4668063497,
                                                1033775.9272633858,
                                                1035022.848177458,
                                                1036800,
                                                1039554.58532494,
                                                1041119.9136,
                                                1041120,
                                                1041120.1339200001,
                                                1041120.4017600002,
                                                1041120.8771760004,
                                                1041121.8280080006,
                                                1041123.7296720013,
                                                1041127.5330000026,
                                                1041135.1396560052,
                                                1041150.3529680104,
                                                1041180.7795920207,
                                                1041241.6328400412,
                                                1041363.3393360825,
                                                1041606.7523281648,
                                                1042093.5783123296,
                                                1043067.2302806592,
                                                1045014.5342173182,
                                                1048470.9987048882,
                                                1054606.2231703247,
                                                1064115.8210917513,
                                                1078855.6978699628,
                                                1101702.5068761904,
                                                1137115.0608358432,
                                                1192004.519473305,
                                                1277083.1803613708,
                                                1363483.1803613708,
                                                1449883.1803613708,
                                                1536283.1803613708,
                                                1622683.1803613708,
                                                1709083.1803613708,
                                                1795483.1803613708,
                                                1881883.1803613708,
                                                1968283.1803613708,
                                                2054683.1803613708,
                                                2141083.1803613706,
                                                2227483.1803613706,
                                                2313883.1803613706,
                                                2400283.1803613706,
                                                2486683.1803613706,
                                                2573083.1803613706,
                                                2659483.1803613706,
                                                2745883.1803613706,
                                                2832283.1803613706,
                                                2851199.9136000001,
                                                2851200,
                                                2851200.1339199999,
                                                2851200.3414959996,
                                                2851200.5698295995,
                                                2851200.9237466794,
                                                2851201.4723181529,
                                                2851201.8563181842,
                                                2851202.6243182467,
                                                2851204.1603183728,
                                                2851207.2323186239,
                                                2851213.3763191267,
                                                2851225.6643201318,
                                                2851250.2403221419,
                                                2851299.3923261627,
                                                2851397.6963342046,
                                                2851594.3043502877,
                                                2851943.2835788354,
                                                2852641.242035931,
                                                2853723.0776444292,
                                                2855399.922837601,
                                                2857999.0328870174,
                                                2862027.6534636128,
                                                2864160,
                                                2867465.1371314004,
                                                2872588.0996850706,
                                                2877119.9136000001,
                                                2877120,
                                                2877120.1339199999,
                                                2877120.3414959996,
                                                2877120.7566479994,
                                                2877121.5869519985,
                                                2877123.2475599968,
                                                2877126.5687759933,
                                                2877133.2112079868,
                                                2877146.4960719733,
                                                2877173.0657999464,
                                                2877226.2052558931,
                                                2877332.4841677858,
                                                2877545.041991571,
                                                2877970.1576391421,
                                                2878820.3889342844,
                                                2880520.8515245686,
                                                2883539.1726223235,
                                                2888896.6925708381,
                                                2898406.2904794514,
                                                2913146.1672378024,
                                                2935992.9762132461,
                                                2937599.9136000001,
                                                2937600,
                                                2937600.1339199999,
                                                2937600.3414959996,
                                                2937600.7566479994,
                                                2937601.5869519985,
                                                2937603.2475599968,
                                                2937606.5687759933,
                                                2937613.2112079868,
                                                2937625.0015247748,
                                                2937648.5821583513,
                                                2937685.1321403943,
                                                2937750.0083585209,
                                                2937879.7607947737,
                                                2938139.2656672802,
                                                2938658.2754122922,
                                                2939696.2949023172,
                                                2941305.2251118552,
                                                2943799.0669366396,
                                                2947664.5217650556,
                                                2948400,
                                                2949539.9912641635,
                                                2951819.9737924915,
                                                2956379.9388491465,
                                                2959199.9136000001,
                                                2959200,
                                                2959200.1339199999,
                                                2959200.4017599998,
                                                2959200.9374399991,
                                                2959202.0087999981,
                                                2959204.1515199961,
                                                2959208.4369599917,
                                                2959217.0078399829,
                                                2959234.1495999657,
                                                2959268.4331199313,
                                                2959337.000159862,
                                                2959474.1342397234,
                                                2959748.4023994468,
                                                2960296.9387188936,
                                                2961394.0113577866,
                                                2963341.315291822,
                                                2966797.7797747348,
                                                2972933.0042319046,
                                                2982442.6021405179,
                                                2997182.4788988689,
                                                3011039.9136000001,
                                                3011040,
                                                3011040.1339199999,
                                                3011040.3414959996,
                                                3011040.7566479989,
                                                3011041.5869519985,
                                                3011043.2475599968,
                                                3011046.5687759933,
                                                3011053.2112079868,
                                                3011065.0015247748,
                                                3011085.9293370736,
                                                3011123.0762039041,
                                                3011197.3699375652,
                                                3011345.9574048873,
                                                3011643.1323395316,
                                                3012237.4822088196,
                                                3013426.1819473966,
                                                3015268.6665421901,
                                                3018953.6357317781,
                                                3024665.3379756389,
                                                3026160,
                                                3028476.7261377596,
                                                3033110.1784132789,
                                                3041279.9136000001,
                                                3041280,
                                                3041280.1339199999,
                                                3041280.3414959996,
                                                3041280.7566479994,
                                                3041281.5869519985,
                                                3041283.2475599968,
                                                3041286.5687759938,
                                                3041293.2112079868,
                                                3041306.4960719733,
                                                3041333.0657999464,
                                                3041386.2052558931,
                                                3041492.4841677858,
                                                3041705.0419915714,
                                                3042130.1576391426,
                                                3042980.3889342844,
                                                3044680.8515245691,
                                                3048081.7767051375,
                                                3054118.4189006472,
                                                3064833.4587976765,
                                                3083852.654614903,
                                                3113332.408131605,
                                                3159026.0260824924,
                                                3229851.1339063686,
                                                3316251.1339063686,
                                                3402651.1339063686,
                                                3489051.1339063686,
                                                3575451.1339063686,
                                                3661851.1339063686,
                                                3748251.1339063686,
                                                3834651.1339063686,
                                                3921051.1339063686,
                                                4007451.1339063686,
                                                4093851.1339063686,
                                                4180251.1339063686,
                                                4266651.1339063682,
                                                4353051.1339063682,
                                                4439451.1339063682,
                                                4525851.1339063682,
                                                4612251.1339063682,
                                                4698651.1339063682,
                                                4785051.1339063682,
                                                4871451.1339063682,
                                                4957851.1339063682,
                                                5044251.1339063682,
                                                5130651.1339063682,
                                                5217051.1339063682,
                                                5303451.1339063682,
                                                5389851.1339063682,
                                                5476251.1339063682,
                                                5562651.1339063682,
                                                5649051.1339063682,
                                                5735451.1339063682,
                                                5821851.1339063682,
                                                5908251.1339063682,
                                                5961599.9135999996,
                                                5961600,
                                                5961600.1339200009,
                                                5961600.3414960019,
                                                5961600.6632388029,
                                                5961601.3067244058,
                                                5961602.1593428301,
                                                5961603.4809013866,
                                                5961605.5293171499,
                                                5961609.6261486756,
                                                5961617.8198117279,
                                                5961634.2071378315,
                                                5961666.9817900406,
                                                5961732.531094457,
                                                5961863.6297032908,
                                                5962125.8269209573,
                                                5962532.2326083416,
                                                5963253.6027034475,
                                                5963760,
                                                5964544.9158096565,
                                                5965761.5353146242,
                                                5965919.9135999996,
                                                5965920,
                                                5965920.1339200009,
                                                5965920.341496001,
                                                5965920.6632388029,
                                                5965921.3067244058,
                                                5965922.5936956117,
                                                5965925.1676380225,
                                                5965930.3155228449,
                                                5965940.6112924898,
                                                5965961.2028317805,
                                                5966002.3859103611,
                                                5966084.7520675221,
                                                5966249.4843818434,
                                                5966578.9490104867,
                                                5967163.7487263288,
                                                5968201.7682219474,
                                                5970044.252826672,
                                                5973314.6630000575,
                                                5978383.7987688044,
                                                5986240.9592103623,
                                                5998419.5578947775,
                                                6017296.3858556207,
                                                6035039.9135999996,
                                                6035040,
                                                6035040.1339200009,
                                                6035040.3414960019,
                                                6035040.6632388029,
                                                6035041.1619401453,
                                                6035042.1593428301,
                                                6035044.1541481987,
                                                6035048.1437589359,
                                                6035056.1229804112,
                                                6035070.2860985287,
                                                6035098.6123347655,
                                                6035142.5180009315,
                                                6035220.4505583756,
                                                6035376.3156732647,
                                                6035688.0459030429,
                                                6036311.5063625993,
                                                6037418.1486783111,
                                                6039133.444267666,
                                                6041520,
                                                6045219.1613851171,
                                                6047999.9135999996,
                                                6048000,
                                                6048000.1339200009,
                                                6048000.3414960019,
                                                6048000.6632388029,
                                                6048001.3067244058,
                                                6048002.5936956117,
                                                6048005.1676380234,
                                                6048010.3155228458,
                                                6048020.6112924907,
                                                6048041.2028317805,
                                                6048082.3859103611,
                                                6048164.7520675221,
                                                6048329.4843818434,
                                                6048658.9490104867,
                                                6049317.8782677734,
                                                6050635.7367823469,
                                                6052974.9356457144,
                                                6057127.0136281904,
                                                6064496.9520470873,
                                                6077578.5927406289,
                                                6097855.1358156176,
                                                6129283.7775818501,
                                                6130079.9135999996,
                                                6130080,
                                                6130080.1339200009,
                                                6130080.341496001,
                                                6130080.6632388029,
                                                6130081.3067244058,
                                                6130082.5936956108,
                                                6130085.1676380225,
                                                6130089.7363858027,
                                                6130098.8738813624,
                                                6130115.0929359812,
                                                6130143.8817579299,
                                                6130194.9819168895,
                                                6130297.1822348079,
                                                6130501.5828706445,
                                                6130910.3841423178,
                                                6131636.0063995374,
                                                6132240,
                                                6133176.1900807172,
                                                6134399.9135999996,
                                                6134400,
                                                6134400.1728000008,
                                                6134400.5184000023,
                                                6134401.0540800048,
                                                6134402.1254400089,
                                                6134404.2681600181,
                                                6134408.5536000375,
                                                6134417.1244800752,
                                                6134434.2662401497,
                                                6134468.5497602997,
                                                6134537.1168006007,
                                                6134674.2508812016,
                                                6134948.5190424025,
                                                6135497.0553648053,
                                                6136594.1280096117,
                                                6138788.2732992237,
                                                6143176.5638784468,
                                                6150965.7796565685,
                                                6164791.6376627358,
                                                6189332.5356236808,
                                                6232892.6295043593,
                                                6300410.7750194101,
                                                6386810.7750194101,
                                                6389279.9135999996,
                                                6389280,
                                                6389280.1339200009,
                                                6389280.3414960019,
                                                6389280.6632388029,
                                                6389281.1619401453,
                                                6389281.934927226,
                                                6389283.1330572003,
                                                6389285.529317149,
                                                6389290.321837048,
                                                6389299.9068768444,
                                                6389319.0769564379,
                                                6389357.417115625,
                                                6389425.4708981821,
                                                6389561.5784632973,
                                                6389772.5451892242,
                                                6390147.0111277448,
                                                6390895.943004787,
                                                6391440,
                                                6392405.7011665031,
                                                6393599.9135999996,
                                                6393600,
                                                6393600.1339200009,
                                                6393600.4017600017,
                                                6393600.8169120038,
                                                6393601.4603976067,
                                                6393602.7473688126,
                                                6393605.3213112233,
                                                6393610.4691960458,
                                                6393620.7649656916,
                                                6393641.3565049814,
                                                6393682.5395835619,
                                                6393764.905740723,
                                                6393929.6380550442,
                                                6394259.1026836876,
                                                6394918.0319409743,
                                                6396235.8904555468,
                                                6398871.6074846936,
                                                6403550.0052114278,
                                                6411854.1611763816,
                                                6426594.0380141744,
                                                6452757.3194012567,
                                                6475679.9135999996,
                                                6475680,
                                                6475680.1339200009,
                                                6475680.3414960019,
                                                6475680.6632388029,
                                                6475681.1619401453,
                                                6475681.934927226,
                                                6475683.1330572003,
                                                6475684.9901586613,
                                                6475688.7043615822,
                                                6475696.1327674249,
                                                6475710.9895791095,
                                                6475734.0176372211,
                                                6475780.0737534454,
                                                6475851.4607335916,
                                                6475978.1726233512,
                                                6476203.0862276759,
                                                6476652.9134363243,
                                                6477552.5678536212,
                                                6477840,
                                                6478350.1920598224,
                                                6479255.7829660065,
                                                6479999.9135999996,
                                                6480000,
                                                6480000.1339200009,
                                                6480000.3414960019,
                                                6480000.6632388029,
                                                6480001.3067244058,
                                                6480002.5936956117,
                                                6480005.1676380225,
                                                6480010.3155228449,
                                                6480020.6112924907,
                                                6480041.2028317805,
                                                6480082.3859103611,
                                                6480164.7520675221,
                                                6480329.4843818434,
                                                6480658.9490104867,
                                                6481317.8782677734,
                                                6482487.4776994567,
                                                6484563.5166906957,
                                                6488248.4859001432,
                                                6494789.306246914,
                                                6506399.2623624317,
                                                6524394.6943414845,
                                                6552287.6139090164,
                                                6595521.63923869,
                                                6662534.3784996839,
                                                6748934.3784996839,
                                                6835334.3784996839,
                                                6921734.3784996839,
                                                7008134.3784996839,
                                                7094534.3784996839,
                                                7180934.3784996839,
                                                7267334.3784996839,
                                                7353734.3784996839,
                                                7440134.3784996839,
                                                7526534.3784996839,
                                                7612934.3784996839,
                                                7689599.9135999996,
                                                7689600,
                                                7689600.1339200009,
                                                7689600.3414960019,
                                                7689600.6632388029,
                                                7689601.089548015,
                                                7689601.8462468665,
                                                7689603.3596445685,
                                                7689606.3864399726,
                                                7689612.4400307806,
                                                7689624.5472123977,
                                                7689648.7615756318,
                                                7689697.1903021,
                                                7689783.1512915809,
                                                7689955.0732705435,
                                                7690221.5523379343,
                                                7690694.5526825534,
                                                7691534.1282942519,
                                                7691760,
                                                7692110.1011439096,
                                                7692652.7579169692,
                                                7693493.8759152126,
                                                7693919.9135999996,
                                                7693920,
                                                7693920.1728000008,
                                                7693920.5184000023,
                                                7693921.2096000053,
                                                7693922.5920000114,
                                                7693925.3568000235,
                                                7693930.8864000477,
                                                7693941.9456000961,
                                                7693964.064000193,
                                                7694008.3008003868,
                                                7694096.7744007744,
                                                7694253.815041462,
                                                7694532.5621786835,
                                                7695027.3383472506,
                                                7695905.5660464577,
                                                7697464.420212551,
                                                7699880.6441699946,
                                                7703625.7913040323,
                                                7709430.7693617912,
                                                7718428.4853513176,
                                                7727126.5773983933,
                                                7740608.620071359,
                                                7761505.7862144569,
                                                7771679.9135999996,
                                                7771680,
                                                7771680.1339200009,
                                                7771680.4017600017,
                                                7771680.9374400042,
                                                7771681.8882720089,
                                                7771683.3620616151,
                                                7771685.6464355048,
                                                7771689.70119916,
                                                7771696.8984046467,
                                                7771711.292815621,
                                                7771740.0816375706,
                                                7771797.659281468,
                                                7771899.8595993863,
                                                7772081.2651636908,
                                                7772403.2600403326,
                                                7772902.3520991262,
                                                7773675.9447902571,
                                                7774875.0134615097,
                                                7776733.5699019516,
                                                7779614.3323846357,
                                                7784079.5142327966,
                                                7788960,
                                                7796524.7529391656,
                                                7806239.9135999996,
                                                7806240,
                                                7806240.1728000008,
                                                7806240.5184000023,
                                                7806241.2096000053,
                                                7806242.5920000114,
                                                7806245.3568000235,
                                                7806250.8864000477,
                                                7806261.9456000961,
                                                7806284.064000193,
                                                7806328.3008003868,
                                                7806416.7744007744,
                                                7806593.7216015495,
                                                7806947.6160030998,
                                                7807575.778565852,
                                                7808690.7671147361,
                                                7810669.8717890056,
                                                7814182.7825858351,
                                                7819627.7943209196,
                                                7828067.5625103014,
                                                7841149.203203842,
                                                7853795.225262288,
                                                7873396.5594528802,
                                                7903778.6274482971,
                                                7950870.8328411933,
                                                8023863.7512001833,
                                                8110263.7512001833,
                                                8196663.7512001833,
                                                8283063.7512001833,
                                                8369463.7512001833,
                                                8455863.7512001842,
                                                8542263.7512001842,
                                                8628663.7512001842,
                                                8715063.7512001842,
                                                8801463.7512001842,
                                                8887863.7512001842,
                                                8974263.7512001842,
                                                9060663.7512001842,
                                                9147063.7512001842,
                                                9233463.7512001842,
                                                9319863.7512001842,
                                                9406263.7512001842,
                                                9492663.7512001842,
                                                9579063.7512001842,
                                                9665463.7512001842,
                                                9751863.7512001842,
                                                9838263.7512001842,
                                                9924663.7512001842,
                                                10011063.751200184,
                                                10097463.751200184,
                                                10183863.751200184,
                                                10270263.751200184,
                                                10356663.751200184,
                                                10443063.751200184,
                                                10529463.751200184,
                                                10615863.751200184,
                                                10702263.751200184,
                                                10788663.751200184,
                                                10875063.751200184,
                                                10961463.751200184,
                                                11047863.751200184,
                                                11134263.751200184,
                                                11220663.751200184,
                                                11307063.751200184,
                                                11393463.751200184,
                                                11479863.751200184,
                                                11566263.751200184,
                                                11652663.751200184,
                                                11739063.751200184,
                                                11825463.751200184,
                                                11911863.751200184,
                                                11998263.751200184,
                                                12084663.751200184,
                                                12171063.751200184,
                                                12257463.751200184,
                                                12343863.751200184,
                                                12430263.751200184,
                                                12516663.751200184,
                                                12528000};

    std::vector<double> const vec_t =
        timeStepping(alg, nr_iterations, fixed_output_times, rejected_steps);

    ASSERT_ARRAY_NEAR(expected_vec_t, vec_t, expected_vec_t.size(),
                      5e4 * std::numeric_limits<double>::epsilon());
    EXPECT_EQ(expected_vec_t.size(), vec_t.size());
}
