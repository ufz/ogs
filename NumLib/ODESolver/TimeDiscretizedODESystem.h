// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <memory>

#include "MatrixTranslator.h"
#include "NonlinearSystem.h"
#include "ODESystem.h"
#include "TimeDiscretization.h"

namespace NumLib
{
//! \addtogroup ODESolver
//! @{

/*! A NonlinearSystem together with some TimeDiscretization scheme.
 *
 * This is the interface of an ODE towards the TimeLoop.
 * This interface is abstract, it represents any type of first-order ODE.
 *
 * \tparam NLTag  a tag indicating the method used for resolving nonlinearities.
 */
template <NonlinearSolverTag NLTag>
class TimeDiscretizedODESystemBase : public NonlinearSystem<NLTag>
{
public:
    //! Exposes the used time discretization scheme.
    virtual TimeDiscretization& getTimeDiscretization() = 0;
};

/*! A NonlinearSystem together with some TimeDiscretization scheme.
 *
 * This class represents a specific type of first-order ODE, as indicated by
 * \c ODETag.
 *
 * \tparam ODETag a tag indicating the type of ODE.
 * \tparam NLTag  a tag indicating the method used for resolving nonlinearities.
 */
template <ODESystemTag ODETag, NonlinearSolverTag NLTag>
class TimeDiscretizedODESystem;

/*! Time discretized first order implicit quasi-linear ODE;
 *  to be solved using the Newton-Raphson method for resolving nonlinearities.
 *
 * \see ODESystemTag::FirstOrderImplicitQuasilinear
 */
template <>
class TimeDiscretizedODESystem<ODESystemTag::FirstOrderImplicitQuasilinear,
                               NonlinearSolverTag::Newton>
    final : public TimeDiscretizedODESystemBase<NonlinearSolverTag::Newton>
{
public:
    //! A tag indicating the type of ODE.
    static const ODESystemTag ODETag =
        ODESystemTag::FirstOrderImplicitQuasilinear;

    //! The type of ODE.
    using ODE = ODESystem<ODETag, NonlinearSolverTag::Newton>;
    //! The auxiliary class that computes the matrix/vector used by the
    //! nonlinear solver.
    using MatTrans = MatrixTranslator<ODETag>;
    //! A shortcut for a general time discretization scheme
    using TimeDisc = TimeDiscretization;

    /*! Constructs a new instance.
     *
     * \param process_id ID of the ODE to be solved.
     * \param ode the ODE to be wrapped.
     * \param time_discretization the time discretization to be used.
     */
    explicit TimeDiscretizedODESystem(const int process_id, ODE& ode,
                                      TimeDisc& time_discretization);

    //! Constructs a new instance that assembles into the global matrix and
    //! vector of \c storage_owner instead of allocating its own ones.
    //! The matrix specifications of \c storage_owner must equal those of
    //! \c process_id.
    TimeDiscretizedODESystem(const int process_id, ODE& ode,
                             TimeDisc& time_discretization,
                             TimeDiscretizedODESystem const& storage_owner);

    void assemble(std::vector<GlobalVector*> const& x_new_timestep,
                  std::vector<GlobalVector*> const& x_prev,
                  int const process_id) override;

    /// \return The global indices for the entries of \c process_id's residuum
    /// vector that do not need initial non-equilibrium compensation.
    std::vector<GlobalIndexType> getIndicesOfResiduumWithoutInitialCompensation(
        int const process_id) const override
    {
        return _ode.getIndicesOfResiduumWithoutInitialCompensation(process_id);
    }

    void setReleaseNodalForces(GlobalVector const* r_neq,
                               int const process_id) override
    {
        _ode.setReleaseNodalForces(r_neq, process_id);
    }

    void getResidual(GlobalVector const& x_new_timestep,
                     GlobalVector const& x_prev,
                     GlobalVector& res) const override;

    void getJacobian(GlobalMatrix& Jac) const override;

    void computeKnownSolutions(GlobalVector const& x,
                               int const process_id) override;

    void applyKnownSolutions(GlobalVector& x) const override;

    void applyKnownSolutionsNewton(GlobalMatrix& Jac, GlobalVector& res,
                                   GlobalVector const& x,
                                   GlobalVector& minus_delta_x) const override;

    void applyKnownSolutionsPETScSNES(GlobalMatrix& Jac, GlobalVector& res,
                                      GlobalVector const& x,
                                      GlobalVector& scratch) const override;

    double getDirichletFreeResidual(GlobalVector const& x,
                                    GlobalVector const& res,
                                    GlobalVector& w) override;

    void projectToFreeDofs(GlobalVector& v) const override;

    void updateConstraints(GlobalVector& lower, GlobalVector& upper,
                           int const process_id) override
    {
        _ode.updateConstraints(lower, upper, process_id);
    }

    bool isLinear() const override { return _ode.isLinear(); }

    bool requiresNormalization() const override
    {
        return _ode.requiresNormalization();
    }

    void preIteration(const unsigned iter, GlobalVector const& x) override
    {
        _ode.preIteration(iter, x);
    }

    IterationResult postIteration(GlobalVector const& x) override
    {
        return _ode.postIteration(x);
    }

    TimeDisc& getTimeDiscretization() override { return _time_disc; }
    MathLib::MatrixSpecifications getMatrixSpecifications(
        const int process_id) const override
    {
        return _ode.getMatrixSpecifications(process_id);
    }

private:
    int const _process_id;  //!< process id of the wrapped equation
    ODE& _ode;              //!< ode the ODE being wrapped
    TimeDisc& _time_disc;   //!< the time discretization to being used

    //! the object used to compute the matrix/vector for the nonlinear solver
    std::unique_ptr<MatTrans> _mat_trans;

    using Index = MathLib::MatrixVectorTraits<GlobalMatrix>::Index;
    std::vector<NumLib::IndexValueVector<Index>> const* _known_solutions =
        nullptr;  //!< stores precomputed values for known solutions

    //! Ids of all known solutions concatenated in the order of
    //! \c _known_solutions.
    std::vector<Index> _known_solutions_ids;
    //! Values of all known solutions in the order of \c _known_solutions_ids.
    std::vector<double> _known_solutions_values;
    //! ID of the vector \f$ V \f$ used by getDirichletFreeResidual().
    std::size_t _known_solutions_differences_id = 0u;

    // The storage is shared with other instances of the same matrix
    // specifications, see the storage_owner constructor. That is valid,
    // because each instance overwrites it in assemble() and consumes it before
    // the next instance assembles.
    std::shared_ptr<GlobalMatrix> _Jac;  //!< the Jacobian of the residual
    std::shared_ptr<GlobalVector> _b;    //!< Vector \f$ b \f$.
};

/*! Time discretized first order implicit quasi-linear ODE;
 *  to be solved using the Picard fixpoint iteration method for resolving
 * nonlinearities.
 *
 * \see ODESystemTag::FirstOrderImplicitQuasilinear
 */
template <>
class TimeDiscretizedODESystem<ODESystemTag::FirstOrderImplicitQuasilinear,
                               NonlinearSolverTag::Picard>
    final : public TimeDiscretizedODESystemBase<NonlinearSolverTag::Picard>
{
public:
    //! A tag indicating the type of ODE.
    static const ODESystemTag ODETag =
        ODESystemTag::FirstOrderImplicitQuasilinear;

    //! The type of ODE.
    using ODE = ODESystem<ODETag, NonlinearSolverTag::Picard>;
    //! The auxiliary class that computes the matrix/vector used by the
    //! nonlinear solver.
    using MatTrans = MatrixTranslator<ODETag>;
    //! A shortcut for a general time discretization scheme
    using TimeDisc = TimeDiscretization;

    //! Constructs a new instance.
    explicit TimeDiscretizedODESystem(const int process_id, ODE& ode,
                                      TimeDisc& time_discretization);

    //! Constructs a new instance that assembles into the global matrices and
    //! vector of \c storage_owner instead of allocating its own ones.
    //! The matrix specifications of \c storage_owner must equal those of
    //! \c process_id.
    TimeDiscretizedODESystem(const int process_id, ODE& ode,
                             TimeDisc& time_discretization,
                             TimeDiscretizedODESystem const& storage_owner);

    void assemble(std::vector<GlobalVector*> const& x_new_timestep,
                  std::vector<GlobalVector*> const& x_prev,
                  int const process_id) override;

    /// \return The global indices for the entries of \c process_id's residuum
    /// vector that do not need initial non-equilibrium compensation.
    std::vector<GlobalIndexType> getIndicesOfResiduumWithoutInitialCompensation(
        int const process_id) const override
    {
        return _ode.getIndicesOfResiduumWithoutInitialCompensation(process_id);
    }

    void setReleaseNodalForces(GlobalVector const* r_neq,
                               int const process_id) override
    {
        _ode.setReleaseNodalForces(r_neq, process_id);
    }

    void getA(GlobalMatrix& A) const override
    {
        _mat_trans->computeA(*_M, *_K, A);
    }

    void getRhs(GlobalVector const& x_prev, GlobalVector& rhs) const override
    {
        _mat_trans->computeRhs(*_M, *_K, *_b, x_prev, rhs);
    }

    void getAandRhsNormalized(GlobalMatrix& A, GlobalVector& rhs) const override
    {
        _mat_trans->normalizeAandRhs(A, rhs);
    }

    void computeKnownSolutions(GlobalVector const& x,
                               int const process_id) override;

    void applyKnownSolutions(GlobalVector& x) const override;

    void applyKnownSolutionsPicard(
        GlobalMatrix& A, GlobalVector& rhs, GlobalVector& x,
        MathLib::DirichletBCApplicationMode const mode) const override;

    bool isLinear() const override { return _ode.isLinear(); }

    bool requiresNormalization() const override
    {
        return _ode.requiresNormalization();
    }

    void preIteration(const unsigned iter, GlobalVector const& x) override
    {
        _ode.preIteration(iter, x);
    }

    IterationResult postIteration(GlobalVector const& x) override
    {
        return _ode.postIteration(x);
    }

    TimeDisc& getTimeDiscretization() override { return _time_disc; }
    MathLib::MatrixSpecifications getMatrixSpecifications(
        const int process_id) const override
    {
        return _ode.getMatrixSpecifications(process_id);
    }

    MathLib::LinearSolverBehaviour linearSolverNeedsToCompute() const override
    {
        if (_ode.shouldLinearSolverComputeOnlyUponTimestepChange() &&
            _time_disc.getCurrentTimeIncrement() !=
                _time_disc.getPreviousTimeIncrement())
        {
            return MathLib::LinearSolverBehaviour::RECOMPUTE_AND_STORE;
        }
        if (_ode.shouldLinearSolverComputeOnlyUponTimestepChange() &&
            _time_disc.getCurrentTimeIncrement() ==
                _time_disc.getPreviousTimeIncrement())
        {
            return MathLib::LinearSolverBehaviour::REUSE;
        }
        return MathLib::LinearSolverBehaviour::RECOMPUTE;
    }

private:
    int const _process_id;  //!< process id of the wrapped equation
    ODE& _ode;              //!< ode the ODE being wrapped
    TimeDisc& _time_disc;   //!< the time discretization to being used

    //! the object used to compute the matrix/vector for the nonlinear solver
    std::unique_ptr<MatTrans> _mat_trans;

    using Index = MathLib::MatrixVectorTraits<GlobalMatrix>::Index;
    std::vector<NumLib::IndexValueVector<Index>> const* _known_solutions =
        nullptr;  //!< stores precomputed values for known solutions

    // The storage is shared with other instances of the same matrix
    // specifications, see the storage_owner constructor. That is valid,
    // because each instance overwrites it in assemble() and consumes it before
    // the next instance assembles.
    std::shared_ptr<GlobalMatrix> _M;  //!< Matrix \f$ M \f$.
    std::shared_ptr<GlobalMatrix> _K;  //!< Matrix \f$ K \f$.
    std::shared_ptr<GlobalVector> _b;  //!< Vector \f$ b \f$.
};

//! @}
}  // namespace NumLib
