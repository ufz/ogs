// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <functional>
#include <memory>

#include "NumLib/ODESolver/CreateNonlinearSolver.h"
#include "NumLib/TimeStepping/Algorithms/TimeStepAlgorithm.h"
#include "NumLib/TimeStepping/TimeIncrement.h"
#include "Process.h"
#include "ProcessLib/Output/Output.h"

namespace NumLib
{
class ConvergenceCriterion;
class StaggeredCoupling;
struct Time;
}

namespace ChemistryLib
{
class ChemicalSolverInterface;
}

namespace ProcessLib
{
struct ProcessData;

/// Time loop capable of time-integrating several processes at once.
class TimeLoop
{
public:
    TimeLoop(std::vector<Output>&& outputs,
             std::vector<std::unique_ptr<ProcessData>>&& per_process_data,
             std::unique_ptr<NumLib::StaggeredCoupling>&& staggered_coupling,
             const NumLib::Time& start_time, const NumLib::Time& end_time);

    /// Initialise the outputs, the initial conditions and the first step size.
    void initialize();
    /// Writes the last time step's output and logs the step statistics.
    void outputLastTimeStep() const;

    ~TimeLoop();

    /// Executes one time step and decides the size of the next one.
    ///
    /// \attention The timestepper might reject the step just taken and have
    /// it repeated (with a reduced step size).
    ///
    /// Sets isFinished() accordingly; callers determine whether to continue
    /// the time loop by checking isFinished() afterwards. A step that throws
    /// also finishes the time loop.
    ///
    /// \pre !isFinished(); a call on a finished time loop would take a step
    ///      beyond the end time or repeat the step at which it stalled.
    ///
    /// \return Whether the solvers of the step taken converged, see
    /// lastStepConverged().
    bool executeTimeStep();

    /// Whether no further time step is to be executed: either the end time
    /// is reached, the time integration stopped making progress or a time step
    /// threw. Every driver of the time loop stops on this condition.
    bool isFinished() const { return finished_; }

    NumLib::Time endTime() const { return _end_time; }
    NumLib::Time currentTime() const { return _current_time; }
    /// Whether the solvers of the step taken last met their error norms.
    bool lastStepConverged() const { return last_step_converged_; }

private:
    bool preTsNonlinearSolvePostTs(NumLib::Time const& t, double const dt,
                                   std::size_t const timesteps);

    /**
     * \brief Member to solver non coupled systems of equations, which can be
     *        a single system of equations, or several systems of equations
     *        without any dependency among the different systems.
     *
     * @param t           Current time
     * @param dt          Time step size
     * @param timestep_id Index of the time step
     * @return            true:  if all nonlinear solvers convergence.
     *                    false: if any of nonlinear solvers divergences.
     */
    NumLib::NonlinearSolverStatus solveUncoupledEquationSystems(
        const NumLib::Time& t, const double dt, const std::size_t timestep_id);

    /**
     * \brief Member to solver coupled systems of equations by the staggered
     *        scheme.
     *
     * @param t           Current time
     * @param dt          Time step size
     * @param timestep_id Index of the time step
     * @return            true:   if all nonlinear solvers convergence.
     *                    false:  if any of nonlinear solvers divergences.
     */
    NumLib::NonlinearSolverStatus solveCoupledEquationSystemsByStaggeredScheme(
        const NumLib::Time& t, const double dt, const std::size_t timestep_id);

    using TimeStepConstraintCallback =
        std::function<double(NumLib::Time const&, double)>;
    /**
     *  Find the minimum time step size among the predicted step sizes of
     *  processes and step it as common time step size.
     *
     *  @param prev_dt        Previous time step size.
     *  @param t              Current time.
     *  @param accepted_steps Accepted time steps that are counted in this
     *                        function.
     *  @param rejected_steps Rejected time steps that are counted in this
     *                        function.
     *  @param time_step_constraints Functions that are evaluate to
     *  influence the time step size (for instance a fixed output time)
     *  @return the time step size and the information if the previous time step
     *  was rejected
     */
    std::pair<NumLib::TimeIncrement, bool> computeTimeStepping(
        const double prev_dt, NumLib::Time& t, std::size_t& accepted_steps,
        std::size_t& rejected_steps,
        std::vector<TimeStepConstraintCallback> const& time_step_constraints);

    template <typename OutputClassMember>
    void outputSolutions(unsigned timestep,
                         const double t,
                         OutputClassMember output_class_member) const;

private:
    /// The body of executeTimeStep(), without its handling of a throwing step.
    bool executeTimeStepUnguarded();
    void updateFinished();
    std::vector<TimeStepConstraintCallback> generateOutputTimeStepConstraints(
        std::vector<double>&& fixed_times) const;
    void preOutputInitialConditions(NumLib::Time const& t,
                                    const double dt) const;
    std::vector<GlobalVector*> _process_solutions;
    std::vector<GlobalVector*> _process_solutions_prev;
    std::vector<Output> _outputs;
    std::vector<std::unique_ptr<ProcessData>> _per_process_data;

    const NumLib::Time _start_time;
    const NumLib::Time _end_time;
    NumLib::Time _current_time = _start_time;
    std::size_t _accepted_steps = 0;
    std::size_t _rejected_steps = 0;
    NumLib::TimeIncrement _dt{0.};
    int _repeating_times_of_rejected_step = 0;
    bool _previous_step_rejected = false;
    bool last_step_converged_ = true;
    /// Set by initialize() and executeTimeStep(), see isFinished().
    bool finished_ = false;

    /// Number of global coupling iterations of the previous time step in the
    /// staggered scheme. It drives the time step size control of all processes.
    int _global_coupling_number_iterations = 0;

    std::unique_ptr<NumLib::StaggeredCoupling> _staggered_coupling;
};
}  // namespace ProcessLib
