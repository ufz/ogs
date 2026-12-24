// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "NonlinearSolver.h"

#include <range/v3/algorithm/find.hpp>

#include "AndersonAcceleration.h"
#include "BaseLib/Error.h"
#include "BaseLib/Logging.h"
#include "BaseLib/MPI.h"
#include "BaseLib/RunTime.h"
#include "ConvergenceCriterion.h"
#include "MathLib/LinAlg/LinAlg.h"
#include "NumLib/DOF/GlobalMatrixProviders.h"
#include "NumLib/Exceptions.h"

#ifdef USE_PETSC
#include "PETScNonlinearSolver.h"
#endif  // USE_PETSC

namespace NumLib
{
namespace detail
{
#if !defined(USE_PETSC) && !defined(USE_LIS)
bool solvePicard(GlobalLinearSolver& linear_solver, GlobalMatrix& A,
                 GlobalVector& rhs, GlobalVector& x,
                 MathLib::LinearSolverBehaviour const linear_solver_behaviour)
{
    BaseLib::RunTime time_linear_solver;
    time_linear_solver.start();

    if (!linear_solver.compute(A, linear_solver_behaviour))
    {
        ERR("Picard: The linear solver failed in the compute() step.");
        return false;
    }

    bool const iteration_succeeded = linear_solver.solve(rhs, x);

    INFO("[time] Linear solver took {:g} s.", time_linear_solver.elapsed());

    if (iteration_succeeded)
    {
        return true;
    }

    ERR("Picard: The linear solver failed in the solve() step.");
    return false;
}
#else
bool solvePicard(GlobalLinearSolver& linear_solver, GlobalMatrix& A,
                 GlobalVector& rhs, GlobalVector& x,
                 MathLib::LinearSolverBehaviour const linear_solver_behaviour)
{
    if (linear_solver_behaviour ==
            MathLib::LinearSolverBehaviour::RECOMPUTE_AND_STORE ||
        linear_solver_behaviour == MathLib::LinearSolverBehaviour::REUSE)
    {
        WARN(
            "The performance optimization to skip the linear solver compute() "
            "step is not implemented for PETSc or LIS linear solvers.");
    }

    BaseLib::RunTime time_linear_solver;
    time_linear_solver.start();

    bool const iteration_succeeded = linear_solver.solve(A, rhs, x);

    INFO("[time] Linear solver took {:g} s.", time_linear_solver.elapsed());

    if (iteration_succeeded)
    {
        return true;
    }

    ERR("Picard: The linear solver failed in the solve() step.");
    return false;
}
#endif
}  // namespace detail

namespace
{
//! Shared by Picard and Newton once \c r_neq is computed.
template <typename System>
void finalizeNonEquilibriumInitialResiduum(System& equation_system,
                                           GlobalVector& r_neq,
                                           int const process_id)
{
    // Set the values of the selected entries of r_neq, which are associated
    // with the equations that do not need initial residual compensation, to
    // zero. Only this process id's equation is asked: the indices number its
    // own residuum vector.
    auto selected_global_indices =
        equation_system.getIndicesOfResiduumWithoutInitialCompensation(
            process_id);

#ifdef USE_PETSC
    // Ghost entry with global index 0 is encoded as -global_size
    // After abs(), it appears as global_size and must be converted back to 0
    auto const global_size = r_neq.size();
    for (auto& idx : selected_global_indices)
    {
        if (idx == global_size)
        {
            idx = 0;
        }
    }
#endif

    std::vector<double> const zero_entries(selected_global_indices.size(), 0.0);
    r_neq.set(selected_global_indices, zero_entries);
    equation_system.setReleaseNodalForces(&r_neq, process_id);

    MathLib::LinAlg::finalizeAssembly(r_neq);
}
}  // namespace

void NonlinearSolver<NonlinearSolverTag::Picard>::
    calculateNonEquilibriumInitialResiduum(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev, int const process_id)
{
    auto* const r_neq_ptr = acquireNonEquilibriumInitialResiduum(process_id);
    if (r_neq_ptr == nullptr)
    {
        return;
    }
    auto& r_neq = *r_neq_ptr;

    INFO("Calculate non-equilibrium initial residuum.");

    auto& A = NumLib::GlobalMatrixProvider::provider.getMatrix(_A_id);
    auto& rhs = NumLib::GlobalVectorProvider::provider.getVector(_rhs_id);
    _equation_system->assemble(x, x_prev, process_id);
    _equation_system->getA(A);
    _equation_system->getRhs(*x_prev[process_id], rhs);

    // r_neq = A * x - rhs
    MathLib::LinAlg::matMult(A, *x[process_id], r_neq);
    MathLib::LinAlg::axpy(r_neq, -1.0, rhs);  // res -= rhs

    finalizeNonEquilibriumInitialResiduum(*_equation_system, r_neq, process_id);

    NumLib::GlobalMatrixProvider::provider.releaseMatrix(A);
    NumLib::GlobalVectorProvider::provider.releaseVector(rhs);
}

NonlinearSolverStatus NonlinearSolver<NonlinearSolverTag::Picard>::solve(
    std::vector<GlobalVector*> const& x,
    std::vector<GlobalVector*> const& x_prev,
    std::function<void(int, std::vector<GlobalVector*> const&)> const&
        postIterationCallback,
    int const process_id)
{
    namespace LinAlg = MathLib::LinAlg;
    auto& sys = *_equation_system;

    if ((_damping != 1.0 ||
         _anderson_depth >= AndersonAcceleration::min_mixing_depth) &&
        sys.isLinear())
    {
        OGS_FATAL(
            "Damping (under-relaxation) and Anderson acceleration are not "
            "compatible with a linear equation system: a single Picard step "
            "already yields the exact solution, so the mixed/damped iterate "
            "would be accepted as converged but wrong. Remove the 'damping' "
            "parameter and the 'anderson' subtree for linear problems.");
    }

    auto& A = NumLib::GlobalMatrixProvider::provider.getMatrix(_A_id);
    auto& rhs = NumLib::GlobalVectorProvider::provider.getVector(_rhs_id);

    std::vector<GlobalVector*> x_new{x};
    x_new[process_id] =
        &NumLib::GlobalVectorProvider::provider.getVector(_x_new_id);
    LinAlg::copy(*x[process_id], *x_new[process_id]);  // set initial guess

    bool error_norms_met = false;

    _convergence_criterion->preFirstIteration();

    // Anderson acceleration of the damped Picard step. Inert for
    // _anderson_depth below 2 (plain Picard). With beta = _damping = 1 the
    // stored step reduces to the plain residual g(x) - x; for beta < 1 every
    // stored step is scaled by beta, which leaves the mixing weights unchanged
    // (beta cancels).
    AndersonAcceleration anderson(_anderson_depth);

    int iteration = 1;
    for (; iteration <= _maxiter; ++iteration, _convergence_criterion->reset())
    {
        BaseLib::RunTime timer_dirichlet;
        double time_dirichlet = 0.0;

        BaseLib::RunTime time_iteration;
        time_iteration.start();

        INFO("Iteration #{:d} started.", iteration);
        timer_dirichlet.start();
        auto& x_new_process = *x_new[process_id];
        LinAlg::setLocalAccessibleVector(x_new_process);
        sys.computeKnownSolutions(x_new_process, process_id);
        sys.applyKnownSolutions(x_new_process);
        time_dirichlet += timer_dirichlet.elapsed();

        sys.preIteration(iteration, x_new_process);

        BaseLib::RunTime time_assembly;
        time_assembly.start();
        if (!assembledOnAllRanks(
                [&] { sys.assemble(x_new, x_prev, process_id); },
                "Abort nonlinear iteration. Repeating timestep."))
        {
            error_norms_met = false;
            break;
        }
        sys.getA(A);
        sys.getRhs(*x_prev[process_id], rhs);

        // Normalize the linear equation system, if required
        if (sys.requiresNormalization() &&
            !_linear_solver.canSolveRectangular())
        {
            sys.getAandRhsNormalized(A, rhs);
            WARN(
                "The equation system is rectangular, but the current linear "
                "solver only supports square systems. "
                "The system will be normalized, which lead to a squared "
                "condition number and potential numerical issues. "
                "It is recommended to use a solver that supports rectangular "
                "equation systems for better numerical stability.");
        }

        INFO("[time] Assembly took {:g} s.", time_assembly.elapsed());

        // Subtract non-equilibrium initial residuum if set
        if (auto const* const r_neq = nonEquilibriumInitialResiduum(process_id);
            r_neq != nullptr)
        {
            LinAlg::axpy(rhs, -1, *r_neq);
        }

        auto const solver_needs_to_compute = sys.linearSolverNeedsToCompute();
        bool const solver_will_compute =
            _linear_solver.willCompute(solver_needs_to_compute);

        timer_dirichlet.start();
        sys.applyKnownSolutionsPicard(
            A, rhs, x_new_process,
            solver_will_compute
                ? MathLib::DirichletBCApplicationMode::COMPLETE_MATRIX_UPDATE
                : MathLib::DirichletBCApplicationMode::
                      FAST_INCOMPLETE_MATRIX_UPDATE);
        time_dirichlet += timer_dirichlet.elapsed();
        INFO("[time] Applying Dirichlet BCs took {:g} s.", time_dirichlet);

        if (!sys.isLinear() && _convergence_criterion->hasResidualCheck())
        {
            if (!solver_will_compute)
            {
                // !solver_will_compute means that the Dirichlet BC application
                // is incomplete (i.e., A not properly modified) and the
                // computed residual is wrong.
                OGS_FATAL(
                    "Logic error. The solver skips the compute step for a "
                    "non-linear equation system.");
            }
            GlobalVector res;
            LinAlg::matMult(A, x_new_process, res);  // res = A * x_new
            LinAlg::axpy(res, -1.0, rhs);            // res -= rhs
            _convergence_criterion->checkResidual(res);
        }

        bool iteration_succeeded = detail::solvePicard(
            _linear_solver, A, rhs, x_new_process, solver_needs_to_compute);

        if (iteration_succeeded)
        {
            //   x_old         = x[process_id]   (iterate entering this step)
            //   x_new_process                   (raw Picard output g(x_old))
            // beta relaxation (always active when damping != 1):
            //   x_new = x_old + beta*(g(x_old) - x_old)
            //         = (1-beta)*x_old + beta*g(x_old)
            if (_damping != 1.0)
            {
                LinAlg::scale(x_new_process, _damping);
                LinAlg::axpy(x_new_process, 1.0 - _damping, *x[process_id]);
            }
            // Check convergence before mixing: the mixture can reproduce
            // x_old although x_old is not a fixed point.
            if (!sys.isLinear() && _convergence_criterion->hasDeltaXCheck())
            {
                GlobalVector minus_delta_x(*x[process_id]);
                LinAlg::axpy(minus_delta_x, -1.0,
                             x_new_process);  // minus_delta_x = x - x_new
                _convergence_criterion->checkDeltaX(minus_delta_x,
                                                    x_new_process);
            }

            // Anderson acceleration additionally mixes the last damped steps
            //   f_i = beta*(g(x_i) - x_i) (the difference x_new - x_old after
            //   the beta relaxation above); inert when anderson_depth < 2, in
            //   which case only the beta relaxation applies.
            bool const mix = anderson.isActive();
            if (mix && !_convergence_criterion->isSatisfied())
            {
                anderson.accelerate(*x[process_id], x_new_process);
            }
            else if (mix)
            {
                // Converged on the damped step. Accept the mixture only if it
                // is within tolerance of that step, so that a mixture
                // reproducing an older iterate is never taken as the solution.
                GlobalVector x_mixed(x_new_process);
                anderson.accelerate(*x[process_id], x_mixed);
                GlobalVector minus_delta_x(x_new_process);
                LinAlg::axpy(minus_delta_x, -1.0,
                             x_mixed);  // minus_delta_x = x_new - x_mixed
                INFO(
                    "Picard: converged; checking the Anderson mixture against "
                    "the converged step.");
                _convergence_criterion->checkDeltaX(minus_delta_x, x_mixed);
                if (_convergence_criterion->isSatisfied())
                {
                    LinAlg::copy(x_mixed, x_new_process);
                }
                else
                {
                    INFO(
                        "Picard: the Anderson mixture is not within the "
                        "tolerance of the converged step; the converged step "
                        "is accepted.");
                    // Only the check on the mixture failed.
                    _convergence_criterion->reset();
                }
            }

            if (postIterationCallback)
            {
                postIterationCallback(iteration, x_new);
            }

            switch (sys.postIteration(x_new_process))
            {
                case IterationResult::SUCCESS:
                    // Don't copy here. The old x might still be used further
                    // below. Although currently it is not.
                    break;
                case IterationResult::FAILURE:
                    ERR("Picard: The postIteration() hook reported a "
                        "non-recoverable error.");
                    iteration_succeeded = false;
                    // Copy new solution to x.
                    // Thereby the failed solution can be used by the caller for
                    // debugging purposes.
                    LinAlg::copy(x_new_process, *x[process_id]);
                    break;
                case IterationResult::REPEAT_ITERATION:
                    INFO(
                        "Picard: The postIteration() hook decided that this "
                        "iteration has to be repeated.");
                    LinAlg::copy(
                        *x[process_id],
                        x_new_process);  // throw the iteration result away
                    if (mix)
                    {
                        anderson.dropLastStep();
                    }
                    continue;
            }
        }

        if (!iteration_succeeded)
        {
            // Don't compute error norms, break here.
            error_norms_met = false;
            break;
        }

        error_norms_met =
            sys.isLinear() || _convergence_criterion->isSatisfied();

        // Update x s.t. in the next iteration we will compute the right delta x
        LinAlg::copy(x_new_process, *x[process_id]);

        INFO("[time] Iteration #{:d} took {:g} s.", iteration,
             time_iteration.elapsed());

        if (error_norms_met)
        {
            break;
        }

        // Avoid increment of the 'iteration' if the error norms are not met,
        // but maximum number of iterations is reached.
        if (iteration >= _maxiter)
        {
            break;
        }
    }

    if (iteration > _maxiter)
    {
        ERR("Picard: Could not solve the given nonlinear system within {:d} "
            "iterations",
            _maxiter);
    }

    NumLib::GlobalMatrixProvider::provider.releaseMatrix(A);
    NumLib::GlobalVectorProvider::provider.releaseVector(rhs);
    NumLib::GlobalVectorProvider::provider.releaseVector(*x_new[process_id]);

    return {error_norms_met, iteration};
}

void NonlinearSolver<NonlinearSolverTag::Newton>::
    calculateNonEquilibriumInitialResiduum(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev, int const process_id)
{
    auto* const r_neq_ptr = acquireNonEquilibriumInitialResiduum(process_id);
    if (r_neq_ptr == nullptr)
    {
        return;
    }
    auto& r_neq = *r_neq_ptr;

    INFO("Calculate non-equilibrium initial residuum.");

    _equation_system->assemble(x, x_prev, process_id);
    _equation_system->getResidual(*x[process_id], *x_prev[process_id], r_neq);

    finalizeNonEquilibriumInitialResiduum(*_equation_system, r_neq, process_id);
}

NonlinearSolverStatus NonlinearSolver<NonlinearSolverTag::Newton>::solve(
    std::vector<GlobalVector*> const& x,
    std::vector<GlobalVector*> const& x_prev,
    std::function<void(int, std::vector<GlobalVector*> const&)> const&
        postIterationCallback,
    int const process_id)
{
    namespace LinAlg = MathLib::LinAlg;
    auto& sys = *_equation_system;

    auto& res = NumLib::GlobalVectorProvider::provider.getVector(_res_id);
    auto& minus_delta_x =
        NumLib::GlobalVectorProvider::provider.getVector(_minus_delta_x_id);
    auto& J = NumLib::GlobalMatrixProvider::provider.getMatrix(_J_id);

    bool error_norms_met = false;

    // TODO be more efficient
    // init minus_delta_x to the right size
    LinAlg::copy(*x[process_id], minus_delta_x);

    _convergence_criterion->preFirstIteration();

    NewtonStepContext step_ctx{
        .sys = sys,
        .x = x,
        .x_prev = x_prev,
        .res = res,
        .process_id = process_id,
        .r_neq = nonEquilibriumInitialResiduum(process_id)};

    int iteration = 1;
#if !defined(USE_PETSC) && !defined(USE_LIS)
    int next_iteration_inv_jacobian_recompute = 1;
#endif
    for (; iteration <= _maxiter; ++iteration, _convergence_criterion->reset())
    {
        BaseLib::RunTime timer_dirichlet;
        double time_dirichlet = 0.0;

        BaseLib::RunTime time_iteration;
        INFO("Iteration #{:d} started.", iteration);
        time_iteration.start();

        timer_dirichlet.start();
        LinAlg::setLocalAccessibleVector(*x[process_id]);
        sys.computeKnownSolutions(*x[process_id], process_id);
        time_dirichlet += timer_dirichlet.elapsed();

        sys.preIteration(iteration, *x[process_id]);
        step_ctx.iteration = iteration;

        BaseLib::RunTime time_assembly;
        time_assembly.start();
        if (!assembledOnAllRanks(
                [&] { sys.assemble(x, x_prev, process_id); },
                "Abort nonlinear iteration. Repeating timestep."))
        {
            error_norms_met = false;
            break;
        }
        sys.getResidual(*x[process_id], *x_prev[process_id], res);
        sys.getJacobian(J);
        if (_tikhonov_lambda > 0.0 && iteration >= _tikhonov_starting_iteration)
        {
            J.addToDiagonal(_tikhonov_lambda);
        }
        INFO("[time] Assembly took {:g} s.", time_assembly.elapsed());

        // Subtract non-equilibrium initial residuum if set
        if (auto const* const r_neq = nonEquilibriumInitialResiduum(process_id);
            r_neq != nullptr)
        {
            LinAlg::axpy(res, -1, *r_neq);
        }

        minus_delta_x.setZero();

        timer_dirichlet.start();
        // Needs res before the Dirichlet BCs are applied to it.
        auto& dirichlet_free_res =
            NumLib::GlobalVectorProvider::provider.getVector(
                res, _dirichlet_free_residual_id);
        step_ctx.dirichlet_deviation = sys.getDirichletFreeResidual(
            *x[process_id], res, dirichlet_free_res);
        step_ctx.merit =
            LinAlg::norm(dirichlet_free_res, MathLib::VecNormType::NORM2);

        bool const check_residual =
            !sys.isLinear() && _convergence_criterion->hasResidualCheck();
        // P (res - J V) is the residual at the state fulfilling the Dirichlet
        // BCs up to O(|V|^2) only. If x violates the BCs, the free part P res
        // of the residual at x itself must satisfy the criterion, too. Both
        // together bound P J V, hence the BC violation.
        GlobalVector* free_res = nullptr;
        if (check_residual && _dirichlet_free_residual_check &&
            step_ctx.dirichlet_deviation > 0)
        {
            free_res = &NumLib::GlobalVectorProvider::provider.getVector(
                res, _free_residual_id);
            sys.projectToFreeDofs(*free_res);
        }

        sys.applyKnownSolutionsNewton(J, res, *x[process_id], minus_delta_x);
        time_dirichlet += timer_dirichlet.elapsed();
        INFO("[time] Applying Dirichlet BCs took {:g} s.", time_dirichlet);

        if (check_residual)
        {
            if (free_res != nullptr)
            {
                // Checked first, s.t. |r0| of relative criteria refers to
                // P (res - J V) checked below.
                _convergence_criterion->checkResidual(*free_res);
                NumLib::GlobalVectorProvider::provider.releaseVector(*free_res);
            }
            _convergence_criterion->checkResidual(
                _dirichlet_free_residual_check ? dirichlet_free_res : res);
        }
        NumLib::GlobalVectorProvider::provider.releaseVector(
            dirichlet_free_res);

        BaseLib::RunTime time_linear_solver;
        time_linear_solver.start();
#if !defined(USE_PETSC) && !defined(USE_LIS)
        auto linear_solver_behaviour = MathLib::LinearSolverBehaviour::REUSE;
        if (iteration == next_iteration_inv_jacobian_recompute)
        {
            linear_solver_behaviour =
                MathLib::LinearSolverBehaviour::RECOMPUTE_AND_STORE;
            next_iteration_inv_jacobian_recompute =
                next_iteration_inv_jacobian_recompute + _recompute_jacobian;
        }
        else if (_tikhonov_lambda > 0.0 &&
                 iteration == _tikhonov_starting_iteration)
        {
            // Force a refactorization so the newly added regularization term
            // is actually used by the linear solve instead of being
            // discarded by a reused, unregularized factorization.
            linear_solver_behaviour =
                MathLib::LinearSolverBehaviour::RECOMPUTE_AND_STORE;
        }

        bool iteration_succeeded = false;
        if (!_linear_solver.compute(J, linear_solver_behaviour))
        {
            ERR("Newton: The linear solver failed in the compute() step.");
        }
        else
        {
            iteration_succeeded = _linear_solver.solve(res, minus_delta_x);
        }
#else
        bool iteration_succeeded = _linear_solver.solve(J, res, minus_delta_x);
#endif
        INFO("[time] Linear solver took {:g} s.", time_linear_solver.elapsed());

        if (!iteration_succeeded)
        {
            ERR("Newton: The linear solver failed.");
        }
        else
        {
            // TODO could be solved in a better way
            // cf.
            // https://petsc.org/release/manualpages/Vec/VecWAXPY

            // Copy pointers, replace the one for the given process id.
            std::vector<GlobalVector*> x_new{x};
            x_new[process_id] =
                &NumLib::GlobalVectorProvider::provider.getVector(
                    *x[process_id], _x_new_id);
            auto const step_result = _step_strategy->applyStep(
                minus_delta_x, J, *x_new[process_id], step_ctx);

            if (step_result.step_length != 1.0)
            {
                INFO("Step length: {:g}", step_result.step_length);
            }

            if (!step_result.success)
            {
                ERR("Newton: step strategy failed.");
                iteration_succeeded = false;
            }
            else if (!step_result.x_new_is_set)
            {
                LinAlg::axpy(*x_new[process_id], -1.0, minus_delta_x);
            }

            if (postIterationCallback)
            {
                postIterationCallback(iteration, x_new);
            }

            switch (sys.postIteration(*x_new[process_id]))
            {
                case IterationResult::SUCCESS:
                    break;
                case IterationResult::FAILURE:
                    ERR("Newton: The postIteration() hook reported a "
                        "non-recoverable error.");
                    iteration_succeeded = false;
                    break;
                case IterationResult::REPEAT_ITERATION:
                    INFO(
                        "Newton: The postIteration() hook decided that this "
                        "iteration has to be repeated.");
                    // TODO introduce some onDestroy hook.
                    NumLib::GlobalVectorProvider::provider.releaseVector(
                        *x_new[process_id]);
                    continue;  // That throws the iteration result away.
            }

            LinAlg::copy(*x_new[process_id],
                         *x[process_id]);  // copy new solution to x
            NumLib::GlobalVectorProvider::provider.releaseVector(
                *x_new[process_id]);
        }

        if (!iteration_succeeded)
        {
            // Don't compute further error norms, but break here.
            error_norms_met = false;
            break;
        }

        if (sys.isLinear())
        {
            error_norms_met = true;
        }
        else
        {
            if (_convergence_criterion->hasDeltaXCheck())
            {
                // Note: x contains the new solution!
                _convergence_criterion->checkDeltaX(minus_delta_x,
                                                    *x[process_id]);
            }

            error_norms_met = _convergence_criterion->isSatisfied();
        }

        INFO("[time] Iteration #{:d} took {:g} s.", iteration,
             time_iteration.elapsed());

        if (error_norms_met)
        {
            break;
        }

        // Avoid increment of the 'iteration' if the error norms are not met,
        // but maximum number of iterations is reached.
        if (iteration >= _maxiter)
        {
            break;
        }
    }

    if (iteration > _maxiter)
    {
        ERR("Newton: Could not solve the given nonlinear system within {:d} "
            "iterations",
            _maxiter);
    }

    NumLib::GlobalMatrixProvider::provider.releaseMatrix(J);
    NumLib::GlobalVectorProvider::provider.releaseVector(res);
    NumLib::GlobalVectorProvider::provider.releaseVector(minus_delta_x);

    return {error_norms_met, iteration};
}

namespace
{
//! The entry of \c process_id, or nullptr where that equation compensates
//! none.
template <typename Entries>
auto* findEntry(Entries& entries, int const process_id)
{
    auto const entry =
        ranges::find(entries, process_id, &Entries::value_type::process_id);
    return entry == ranges::end(entries) ? nullptr : &*entry;
}
}  // namespace

void NonlinearSolverBase::compensateNonEquilibriumInitialResiduum(
    int const process_id)
{
    if (findEntry(_r_neq, process_id) == nullptr)
    {
        _r_neq.push_back({.process_id = process_id});
    }
}

GlobalVector* NonlinearSolverBase::acquireNonEquilibriumInitialResiduum(
    int const process_id)
{
    auto* const entry = findEntry(_r_neq, process_id);
    if (entry == nullptr)
    {
        return nullptr;
    }
    std::size_t vector_id = 0u;
    entry->r_neq = &NumLib::GlobalVectorProvider::provider.getVector(vector_id);
    return entry->r_neq;
}

GlobalVector const* NonlinearSolverBase::nonEquilibriumInitialResiduum(
    int const process_id) const
{
    auto const* const entry = findEntry(_r_neq, process_id);
    return entry == nullptr ? nullptr : entry->r_neq;
}

NonlinearSolverBase::~NonlinearSolverBase()
{
    for (auto const& residuum : _r_neq)
    {
        if (residuum.r_neq != nullptr)
        {
            NumLib::GlobalVectorProvider::provider.releaseVector(
                *residuum.r_neq);
        }
    }
}

}  // namespace NumLib
