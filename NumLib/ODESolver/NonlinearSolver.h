// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <memory>
#include <utility>
#include <vector>

#include "ConvergenceCriterion.h"
#include "MathLib/LinAlg/GlobalLinearSolverType.h"
#include "NewtonStepStrategy.h"
#include "NonlinearSolverStatus.h"
#include "NonlinearSystem.h"
#include "Types.h"

namespace BaseLib
{
class ConfigTree;
}

// TODO Document in the ODE solver lib, which matrices and vectors that are
// passed around as method arguments are guaranteed to be of the right size
// (and zeroed out) and which are not.

namespace NumLib
{
/*! Common interface for nonlinear solvers.
 *
 */
class NonlinearSolverBase
{
public:
    virtual void calculateNonEquilibriumInitialResiduum(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev, int const process_id) = 0;

    /*! Assemble and solve the equation system.
     *
     * \param x   in: the initial guess, out: the solution. The vector of
     *            pointers is not modified, the pointed-to vectors are.
     * \param x_prev previous time step solution.
     * \param postIterationCallback called after each iteration if set.
     * \param process_id usually used in staggered schemes.
     *
     * \retval true if the equation system could be solved
     * \retval false otherwise
     */
    virtual NonlinearSolverStatus solve(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev,
        std::function<void(int, std::vector<GlobalVector*> const&)> const&
            postIterationCallback,
        int const process_id) = 0;

    //! Ask for the non-equilibrium initial residuum of \c process_id to be
    //! computed and compensated.
    void compensateNonEquilibriumInitialResiduum(int const process_id);

    virtual ~NonlinearSolverBase();

    NonlinearSolverBase() = default;
    NonlinearSolverBase(NonlinearSolverBase const&) = delete;
    NonlinearSolverBase& operator=(NonlinearSolverBase const&) = delete;

protected:
    //! A new vector for the initial residuum of \c process_id, released by
    //! this class, or nullptr where that equation compensates none.
    GlobalVector* acquireNonEquilibriumInitialResiduum(int const process_id);

    //! The initial residuum of \c process_id, or nullptr where that equation
    //! compensates none.
    GlobalVector const* nonEquilibriumInitialResiduum(
        int const process_id) const;

private:
    /// The non-equilibrium initial residuum \f$ r_{\rm neq} \f$ of one
    /// equation, computed before the first time step. The forces are zero if
    /// the external forces are in equilibrium with the initial state/initial
    /// conditions. During the simulation the new residuum reads \f$ \tilde r =
    /// r - r_{\rm neq} \f$.
    struct NonEquilibriumInitialResiduum
    {
        //! Set by acquireNonEquilibriumInitialResiduum().
        GlobalVector* r_neq = nullptr;
        int process_id = 0;
    };

    /// One entry per process id that asked for the compensation, and none for
    /// the others. A vector rather than a map: there are only a few process
    /// ids, and each entry is small.
    std::vector<NonEquilibriumInitialResiduum> _r_neq;
};

//! \addtogroup ODESolver
//! @{

/*! Find a solution to a nonlinear equation.
 *
 * \tparam NLTag  a tag indicating the method used for solving the equation.
 */
template <NonlinearSolverTag NLTag>
class NonlinearSolver;

/*! Find a solution to a nonlinear equation using the Newton-Raphson method.
 */
template <>
class NonlinearSolver<NonlinearSolverTag::Newton> final
    : public NonlinearSolverBase
{
public:
    //! Type of the nonlinear equation system to be solved.
    using System = NonlinearSystem<NonlinearSolverTag::Newton>;

    /*! Constructs a new instance.
     *
     * \param linear_solver    the linear solver used by this nonlinear solver.
     * \param maxiter          the maximum number of iterations used to solve
     *                         the equation.
     * \param newton_strategy  globalization / step-acceptance strategy
     *                         (e.g. fixed damping, line search).  Ownership
     *                         is transferred to the solver.
     * \param recompute_jacobian recompute the Jacobian every this many steps.
     */
    explicit NonlinearSolver(GlobalLinearSolver& linear_solver,
                             int const maxiter,
                             std::unique_ptr<NewtonStepStrategy>
                                 newton_strategy,
                             int const recompute_jacobian = 1)
        : _linear_solver(linear_solver),
          _maxiter(maxiter),
          _step_strategy(std::move(newton_strategy)),
          _recompute_jacobian(recompute_jacobian)
    {
    }

    //! Set the nonlinear equation system that will be solved and the
    //! convergence criterion used to terminate the iteration.  Also forwards
    //! the criterion to the step strategy so that strategies that depend on
    //! residual or delta-x information (e.g. non-negative damping) can use it.
    void setEquationSystem(System& eq, ConvergenceCriterion& conv_crit)
    {
        _equation_system = &eq;
        _convergence_criterion = &conv_crit;
        _step_strategy->setDampingPolicy(
            _convergence_criterion->dampingPolicy());
    }

    void calculateNonEquilibriumInitialResiduum(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev,
        int const process_id) override;

    NonlinearSolverStatus solve(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev,
        std::function<void(int, std::vector<GlobalVector*> const&)> const&
            postIterationCallback,
        int const process_id) override;

    void setTikhonovLambda(double const lambda, int const starting_iteration)
    {
        _tikhonov_lambda = lambda;
        _tikhonov_starting_iteration = starting_iteration;
    }

    //! \copydoc _dirichlet_free_residual_check
    void setDirichletFreeResidualCheck(bool const value)
    {
        _dirichlet_free_residual_check = value;
    }

private:
    GlobalLinearSolver& _linear_solver;
    System* _equation_system = nullptr;

    int const _maxiter;  //!< maximum number of iterations

    //! Globalization / step-acceptance strategy (e.g. fixed damping).
    std::unique_ptr<NewtonStepStrategy> _step_strategy;

    //! Convergence criterion used to terminate the Newton iteration.
    ConvergenceCriterion* _convergence_criterion = nullptr;

    int const _recompute_jacobian =
        1;  //!< Recompute Jacobian every this many steps.

    std::size_t _res_id = 0u;            //!< ID of the residual vector.
    std::size_t _J_id = 0u;              //!< ID of the Jacobian matrix.
    std::size_t _minus_delta_x_id = 0u;  //!< ID of the \f$ -\Delta x\f$ vector.
    std::size_t _x_new_id =
        0u;  //!< ID of the vector storing \f$ x - (-\Delta x) \f$.

    double _tikhonov_lambda = 0.0;  //!< Tikhonov regularization parameter.
    int _tikhonov_starting_iteration =
        0;  //!< Starting iteration for Tikhonov regularization.

    /// If set, the residual check uses \f$ P\,(\mathit{res} - J V) \f$
    /// instead of the residual after applying the Dirichlet BCs. Here
    /// \f$ V_k = x_k - g_k \f$ at the Dirichlet DOFs and zero elsewhere, and
    /// \f$ P \f$ zeroes the Dirichlet entries. That is the linearized residual
    /// at the state fulfilling the Dirichlet BCs, restricted to the free DOFs:
    /// it contains neither the reaction forces nor the arbitrarily scaled
    /// Dirichlet rows, and it is the same for all linear algebra backends. In
    /// an iteration where the Dirichlet values changed it still contains the
    /// out-of-balance forces caused by the change.
    ///
    /// The linearization is exact up to \f$ O(\|V\|^2) \f$ only. Hence, if
    /// \f$ V \neq 0 \f$, the criterion must also be satisfied by
    /// \f$ P\,\mathit{res} \f$, the free part of the residual at the current
    /// iterate. Both together bound \f$ P J V \f$, s.t. the check cannot be
    /// satisfied before the BCs are imposed, also for nonlinear problems.
    bool _dirichlet_free_residual_check = false;
    std::size_t _dirichlet_free_residual_id =
        0u;  //!< ID of the Dirichlet-free residual vector.
    std::size_t _free_residual_id =
        0u;  //!< ID of the vector \f$ P\,\mathit{res} \f$.
};

/*! Find a solution to a nonlinear equation using the Picard fixpoint iteration
 * method.
 *
 * Notation used throughout this class and its documentation:
 * \f$ x_k \f$ is the current iterate and \f$ g \f$ is the Picard fixpoint map,
 * i.e. \f$ g(x_k) \f$ is the solution of the linearized system
 * \f$ A(x_k)\,x = b(x_k) \f$ (the result of one linear solve). A converged
 * iteration is a fixpoint \f$ x = g(x) \f$, and one iteration reads
 * \f$ x_{k+1} = g(x_k) \f$.
 *
 * With an under-relaxation (damping) coefficient \f$ \beta \in (0, 1] \f$ the
 * iteration becomes \f$ x_{k+1} = (1-\beta)\,x_k + \beta\,g(x_k) \f$; the value
 * \f$ \beta = 1 \f$ recovers the plain Picard update above. Damping is applied
 * to every step, independently of whether Anderson acceleration is enabled.
 *
 * For an Anderson depth \f$ m \ge 2 \f$ the damped steps of the last \f$ m \f$
 * iterations are additionally mixed, see \c AndersonAcceleration.h.
 */
template <>
class NonlinearSolver<NonlinearSolverTag::Picard> final
    : public NonlinearSolverBase
{
public:
    //! Type of the nonlinear equation system to be solved.
    using System = NonlinearSystem<NonlinearSolverTag::Picard>;

    /*! Constructs a new instance.
     *
     * \param linear_solver the linear solver used by this nonlinear solver.
     * \param maxiter the maximum number of iterations used to solve the
     *                equation.
     * \param anderson_depth the number of previous iterates to use in
     *                       Anderson acceleration; 0 and 1 both give a plain
     *                       Picard iteration, mixing starts at 2.
     * \param damping  under-relaxation coefficient \f$ \beta \in (0, 1] \f$
     *                 applied to the Picard update (see class description);
     *                 \f$ \beta = 1 \f$ disables damping.
     */
    explicit NonlinearSolver(GlobalLinearSolver& linear_solver,
                             int const maxiter, int const anderson_depth,
                             double const damping)
        : _linear_solver(linear_solver),
          _damping(damping),
          _anderson_depth(anderson_depth),
          _maxiter(maxiter)
    {
    }

    //! Set the nonlinear equation system that will be solved.
    //! TODO doc
    void setEquationSystem(System& eq, ConvergenceCriterion& conv_crit)
    {
        _equation_system = &eq;
        _convergence_criterion = &conv_crit;
    }

    void calculateNonEquilibriumInitialResiduum(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev,
        int const process_id) override;

    NonlinearSolverStatus solve(
        std::vector<GlobalVector*> const& x,
        std::vector<GlobalVector*> const& x_prev,
        std::function<void(int, std::vector<GlobalVector*> const&)> const&
            postIterationCallback,
        int const process_id) override;

private:
    GlobalLinearSolver& _linear_solver;
    System* _equation_system = nullptr;

    // TODO doc
    ConvergenceCriterion* _convergence_criterion = nullptr;

    //! Under-relaxation (damping) coefficient beta in (0, 1] applied to the
    //! Picard update x_{k+1} = (1-beta)*x_k + beta*g(x_k); 1.0 disables
    //! damping.
    double const _damping;

    //! Number of previous iterates retained for Anderson acceleration.
    //! 0 and 1 both disable the mixing (plain Picard).
    int const _anderson_depth;

    int const _maxiter;  //!< maximum number of iterations

    std::size_t _A_id = 0u;      //!< ID of the \f$ A \f$ matrix.
    std::size_t _rhs_id = 0u;    //!< ID of the right-hand side vector.
    std::size_t _x_new_id = 0u;  //!< ID of the vector storing the solution of
                                 //! the linearized equation.
};
//! @}

}  // namespace NumLib
