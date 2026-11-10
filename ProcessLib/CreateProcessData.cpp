// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/find_if.hpp>

#include "BaseLib/Algorithm.h"
#include "BaseLib/ConfigTree.h"
#include "NumLib/ODESolver/ConvergenceCriterionPerComponent.h"
#include "NumLib/ODESolver/TimeDiscretizationBuilder.h"
#ifdef USE_PETSC
#include "NumLib/ODESolver/PETScNonlinearSolver.h"
#endif  // USE_PETSC
#include "CreateProcessData.h"
#include "NumLib/TimeStepping/CreateTimeStepper.h"

namespace ProcessLib
{
/// Finds an equation, among those that already have a time-discretized ODE
/// system, whose global matrices and vectors \c process_data can assemble
/// into, and returns nullptr if there is none.
///
/// In the staggered scheme the equations are assembled and solved one after
/// the other, and each one overwrites the matrices and vectors in assemble()
/// and has consumed them before the next one assembles. Equations of the same
/// process with the same matrix specifications and the same type of nonlinear
/// solver therefore need only one set of them.
static ProcessData const* findAssemblyStorageOwner(
    ProcessData const& process_data,
    std::vector<std::unique_ptr<ProcessData>> const& per_process_data)
{
    auto const specifications =
        process_data.process.getMatrixSpecifications(process_data.process_id);

    auto const can_share_storage =
        [&](std::unique_ptr<ProcessData> const& other)
    {
        if (other->tdisc_ode_sys == nullptr ||
            &other->process != &process_data.process ||
            other->nonlinear_solver_tag != process_data.nonlinear_solver_tag)
        {
            return false;
        }
        return other->process.getMatrixSpecifications(other->process_id) ==
               specifications;
    };

    auto const it = ranges::find_if(per_process_data, can_share_storage);
    return it == per_process_data.end() ? nullptr : it->get();
}

static std::unique_ptr<ProcessData> makeProcessData(
    std::unique_ptr<NumLib::TimeStepAlgorithm>&& timestepper,
    NumLib::NonlinearSolverBase& nonlinear_solver, int const process_id,
    std::string process_name, Process& process,
    std::unique_ptr<NumLib::TimeDiscretization>&& time_disc,
    std::unique_ptr<NumLib::ConvergenceCriterion>&& conv_crit)
{
    using Tag = NumLib::NonlinearSolverTag;

    // Whether this equation gets a compensation is decided by its own
    // variables, because all process ids of a staggered coupling share one
    // solver object.
    if (ranges::any_of(
            process.getProcessVariables(process_id),
            [](auto const& pv)
            { return pv.get().compensateNonEquilibriumInitialResiduum(); }))
    {
        nonlinear_solver.compensateNonEquilibriumInitialResiduum(process_id);
    }

    if (auto* nonlinear_solver_picard =
            dynamic_cast<NumLib::NonlinearSolver<Tag::Picard>*>(
                &nonlinear_solver))
    {
        return std::make_unique<ProcessData>(
            std::move(timestepper), Tag::Picard, *nonlinear_solver_picard,
            std::move(conv_crit), std::move(time_disc), process_id,
            std::move(process_name), process);
    }
    if (auto* nonlinear_solver_newton =
            dynamic_cast<NumLib::NonlinearSolver<Tag::Newton>*>(
                &nonlinear_solver))
    {
        return std::make_unique<ProcessData>(
            std::move(timestepper), Tag::Newton, *nonlinear_solver_newton,
            std::move(conv_crit), std::move(time_disc), process_id,
            std::move(process_name), process);
    }
#ifdef USE_PETSC
    if (auto* nonlinear_solver_petsc =
            dynamic_cast<NumLib::PETScNonlinearSolver*>(&nonlinear_solver))
    {
        for (auto const& pv : process.getProcessVariables(process_id))
        {
            if (pv.get().compensateNonEquilibriumInitialResiduum())
            {
                OGS_FATAL(
                    "The PETSc SNES nonlinear solver does not support "
                    "'compensate_non_equilibrium_initial_residuum', but it "
                    "is set for process variable '{}'. Please use the "
                    "Picard or Newton-Raphson solver instead.",
                    pv.get().getName());
            }
        }
        return std::make_unique<ProcessData>(
            std::move(timestepper), Tag::Newton, *nonlinear_solver_petsc,
            std::move(conv_crit), std::move(time_disc), process_id,
            std::move(process_name), process);
    }
#endif  // USE_PETSC

    OGS_FATAL("Encountered unknown nonlinear solver type. Aborting");
}

std::vector<std::unique_ptr<ProcessData>> createPerProcessData(
    BaseLib::ConfigTree const& config,
    std::vector<std::unique_ptr<Process>> const& processes,
    std::map<std::string, std::unique_ptr<NumLib::NonlinearSolverBase>> const&
        nonlinear_solvers,
    std::vector<double> const& fixed_times_for_output)
{
    std::vector<std::unique_ptr<ProcessData>> per_process_data;
    std::vector<std::string> process_names;
    int process_id = 0;

    //! \ogs_file_param{prj__time_loop__processes__process}
    for (auto const pcs_config : config.getConfigSubtreeList("process"))
    {
        //! \ogs_file_attr{prj__time_loop__processes__process__ref}
        auto const pcs_name = pcs_config.getConfigAttribute<std::string>("ref");
        auto& pcs = *BaseLib::getIfOrError(
            processes,
            [&pcs_name](std::unique_ptr<Process> const& p)
            { return p->name == pcs_name; },
            "A process with the given name has not been defined.");

        if (static_cast<std::size_t>(process_id) >=
            pcs.getProcessVariables().size())
        {
            OGS_FATAL(
                "Process '{:s}' is referenced by more process tags inside tag "
                "\"time_loop\" than it has process ids ({:d}). A process takes "
                "one process tag for each of its process ids: a single one in "
                "the monolithic scheme, one per equation in the staggered "
                "scheme.",
                pcs.name, pcs.getProcessVariables().size());
        }

        auto const process_name =
            //! \ogs_file_param{prj__time_loop__processes__process__process_name}
            pcs_config.getConfigParameter<std::string>("process_name", "");
        if (process_name != "")
        {
            if (ranges::contains(process_names, process_name))
            {
                OGS_FATAL(
                    "The given process name is not unique! Please check the "
                    "element "
                    "'time_loop/process/name' in the project file. Found "
                    "duplicate "
                    "process name '{:s}'.",
                    process_name);
            }
            process_names.emplace_back(process_name);
        }

        auto const nl_slv_name =
            //! \ogs_file_param{prj__time_loop__processes__process__nonlinear_solver}
            pcs_config.getConfigParameter<std::string>("nonlinear_solver");
        auto& nl_slv = *BaseLib::getOrError(
            nonlinear_solvers, nl_slv_name,
            "A nonlinear solver with the given name has not been defined.");

        auto time_disc = NumLib::createTimeDiscretization(
            //! \ogs_file_param{prj__time_loop__processes__process__time_discretization}
            pcs_config.getConfigSubtree("time_discretization"));

        auto timestepper = NumLib::createTimeStepper(
            //! \ogs_file_param{prj__time_loop__processes__process__time_stepping}
            pcs_config.getConfigSubtree("time_stepping"),
            fixed_times_for_output);

        auto conv_crit = NumLib::createConvergenceCriterion(
            //! \ogs_file_param{prj__time_loop__processes__process__convergence_criterion}
            pcs_config.getConfigSubtree("convergence_criterion"));

        //! \ogs_file_param{prj__time_loop__processes__process__output}
        auto const output = pcs_config.getConfigSubtreeOptional("output");
        if (output)
        {
            OGS_FATAL(
                "In order to make the specification of output in the project "
                "file consistent, the variables output tags were moved from "
                "xpath "
                "'//OpenGeoSysProject/time_loop/processes/process/output' to "
                "the global output section, i.e., to the xpath "
                "'//OpenGeoSysProject/time_loop/output'. This has to be done "
                "in the current project file!");
        }

        auto& process_data = *per_process_data.emplace_back(makeProcessData(
            std::move(timestepper), nl_slv, process_id, std::move(process_name),
            pcs, std::move(time_disc), std::move(conv_crit)));

        // The processes are initialised before the time loop is created, so
        // their DOF tables, which the equation system and a per-component
        // convergence criterion need, exist already.
        setTimeDiscretizedODESystem(
            process_data,
            findAssemblyStorageOwner(process_data, per_process_data));
        if (auto* conv_crit_per_component =
                dynamic_cast<NumLib::ConvergenceCriterionPerComponent*>(
                    process_data.conv_crit.get()))
        {
            conv_crit_per_component->setDOFTable(pcs.getDOFTable(process_id),
                                                 pcs.getMesh());
        }
        ++process_id;
    }

    if (per_process_data.size() != processes.size())
    {
        if (processes.size() > 1)
        {
            OGS_FATAL(
                "Some processes have not been configured to be solved by this  "
                "time loop.");
        }
        else
        {
            INFO(
                "The equations of the coupled processes will be solved by the "
                "staggered scheme.");
        }
    }

    return per_process_data;
}
}  // namespace ProcessLib
