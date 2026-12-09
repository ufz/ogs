// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <optional>
#ifdef USE_PETSC
#include <vtkMPIController.h>
#include <vtkSmartPointer.h>
#endif

#include "Applications/ApplicationsLib/LinearSolverLibrarySetup.h"
#include "Applications/ApplicationsLib/TestDefinition.h"
#include "BaseLib/ExportSymbol.h"
#include "BaseLib/PrjProcessing.h"

class ProjectData;
namespace MeshLib
{
class Mesh;
}

class Simulation final
{
public:
    OGS_EXPORT_SYMBOL Simulation(int argc, char* argv[]);

    OGS_EXPORT_SYMBOL void initializeDataStructures(
        std::string const& project,
        std::vector<std::string> const& xml_patch_file_names,
        bool reference_path_is_set, std::string const& reference_path,
        bool nonfatal, std::string const& outdir, std::string const& mesh_dir,
        std::string const& script_dir, BaseLib::WritePrj write_prj);

    OGS_EXPORT_SYMBOL double currentTime() const;
    OGS_EXPORT_SYMBOL double endTime() const;
    /// Executes one time step unless isFinished().
    /// \returns false both when the time loop is already finished (no step
    /// was taken) and when a step was taken but failed to converge; true
    /// only for a step that was taken and converged. Use isFinished() to
    /// tell the two false cases apart, rather than comparing currentTime()
    /// to endTime().
    OGS_EXPORT_SYMBOL bool executeTimeStep();
    /// Whether no further time step is to be executed, see
    /// ProcessLib::TimeLoop::isFinished().
    OGS_EXPORT_SYMBOL bool isFinished() const;
    OGS_EXPORT_SYMBOL bool executeSimulation();
    /// Writes the last time step's output and logs the step statistics.
    OGS_EXPORT_SYMBOL void outputLastTimeStep() const;
    OGS_EXPORT_SYMBOL MeshLib::Mesh& getMesh(std::string const& name);
    OGS_EXPORT_SYMBOL std::vector<std::string> getMeshNames() const;

    OGS_EXPORT_SYMBOL std::optional<ApplicationsLib::TestDefinition>
    getTestDefinition() const;

    OGS_EXPORT_SYMBOL ~Simulation();

    OGS_EXPORT_SYMBOL static int runTestDefinitions(
        std::optional<ApplicationsLib::TestDefinition>& test_definition);

private:
    std::shared_ptr<ApplicationsLib::LinearSolverLibrarySetup>
        linear_solver_library_setup;
#if defined(USE_PETSC)
    vtkSmartPointer<vtkMPIController> controller;
#endif
    std::unique_ptr<ProjectData> project_data;
    std::optional<ApplicationsLib::TestDefinition> test_definition;
#if defined(OGS_USE_INSITU)
    bool isInsituConfigured = false;
#endif
};
