// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "CommandLineArgumentParser.h"

#include <tclap/CmdLine.h>

#include <cstdio>
#include <filesystem>

#include "BaseLib/FileTools.h"
#include "BaseLib/TCLAPArguments.h"
#include "BaseLib/TCLAPOutput.h"
#include "InfoLib/CMakeInfo.h"
#include "InfoLib/GitInfo.h"

namespace
{
// Accepts "--write-prj VALUE" and a bare "--write-prj", which means "final" for
// backward compatibility. TCLAP's ValueArg does not support optional values.
class WritePrjArg final : public TCLAP::ValueArg<std::string>
{
public:
    WritePrjArg(std::string const& name, std::string const& desc,
                TCLAP::ValuesConstraint<std::string>& constraint)
        : TCLAP::ValueArg<std::string>("", name, desc, false, "none",
                                       &constraint)
    {
    }

    bool processArg(int* i, std::vector<std::string>& args) override
    {
        std::string const flag = "--" + getName();
        std::string const& arg = args[*i];
        if (arg != flag)
        {
            return false;
        }
        if (_alreadySet)
        {
            throw TCLAP::CmdLineParseException("Argument already set!",
                                               toString());
        }
        std::string const next =
            *i + 1 < static_cast<int>(args.size()) ? args[*i + 1] : "";
        if (_constraint->check(next))
        {
            _extractValue(args[++*i]);
        }
        // An existing file is the positional project file, not a bad value.
        else if (!next.empty() && !next.starts_with('-') &&
                 !std::filesystem::exists(next))
        {
            throw TCLAP::ArgParseException(
                "Value '" + next + "' is neither one of " +
                    _constraint->description() + " nor an existing file.",
                toString());
        }
        else
        {
            _extractValue("final");
        }
        _alreadySet = true;
        _setBy = flag;
        return true;
    }
};

BaseLib::WritePrj toWritePrj(std::string const& value)
{
    if (value == "all")
    {
        return BaseLib::WritePrj::all;
    }
    if (value == "final")
    {
        return BaseLib::WritePrj::final;
    }
    return BaseLib::WritePrj::none;
}
}  // namespace

CommandLineArguments parseCommandLineArguments(int argc, char* argv[],
                                               bool const exit_on_exception)
{
    // Parse CLI arguments.
    TCLAP::CmdLine cmd(
        "OpenGeoSys-6 software."
        "\n"
        "Copyright (c) 2012-2026, OpenGeoSys Community "
        "(https://www.opengeosys.org) "
        "\n"
        "Distributed under a Modified BSD License. "
        "See accompanying file LICENSE.txt or "
        "https://www.opengeosys.org/project/license"
        "\n"
        "version: " +
            GitInfoLib::GitInfo::ogs_version +
            "\n"
            "CMake arguments: " +
            CMakeInfoLib::CMakeInfo::cmake_args,
        ' ',
        GitInfoLib::GitInfo::ogs_version + "\n\n" +
            "CMake arguments: " + CMakeInfoLib::CMakeInfo::cmake_args);

    BaseLib::TCLAPOutput tclapOutput;
    cmd.setOutput(&tclapOutput);
    cmd.setExceptionHandling(exit_on_exception);

    TCLAP::SwitchArg log_parallel("", "log-parallel",
                                  "enables all MPI ranks to log");

#ifndef _WIN32  // TODO: On windows floating point exceptions are not handled
                // currently
    TCLAP::SwitchArg enable_fpe_arg("", "enable-fpe",
                                    "enables floating point exceptions");
#endif  // _WIN32
    TCLAP::SwitchArg unbuffered_cout_arg(
        "", "unbuffered-std-out",
        "use unbuffered standard output, e.g. to follow the log written into a "
        "pipe or a file");

    TCLAP::ValueArg<std::string> reference_path_arg(
        "r", "reference",
        "Input. Run output result comparison after successful simulation "
        "comparing to all files in the given path. This requires test "
        "definitions to be present in the project file.",
        false, "", "REF_PATH");

    TCLAP::UnlabeledValueArg<std::string> project_arg(
        "project-file",
        "Input (.prj|.xml). Path to the ogs6 project file",
        true,
        "",
        "PROJECT_FILE");

    TCLAP::MultiArg<std::string> xml_patch_files_arg(
        "p", "xml-patch",
        "Input (.xml). The xml patch file(s) which is (are) applied (in the "
        "given order) "
        "to the PROJECT_FILE",
        false, "XML_PATCH_FILE");

    TCLAP::ValueArg<std::string> outdir_arg(
        "o", "output-directory", "Output. The output directory to write to",
        false, "", "OUTPUT_PATH");

    TCLAP::ValueArg<std::string> mesh_dir_arg(
        "m", "mesh-input-directory",
        "Input. The directory where the meshes are read from", false, "",
        "MESH_DIR_PATH");

    TCLAP::ValueArg<std::string> script_dir_arg(
        "s", "script-input-directory",
        "Input. The directory where script files (e.g. Python BCs) are read "
        "from",
        false, "", "SCRIPT_DIR_PATH");

    std::vector<std::string> const write_prj_values{"none", "final", "all"};
    TCLAP::ValuesConstraint<std::string> write_prj_constraint(write_prj_values);
    WritePrjArg write_prj_arg(
        "write-prj",
        "Writes the processed project file to output path / "
        "[prj_base_name]_processed.prj ('final', also if given without a "
        "value). 'all' additionally writes each intermediate stage (base prj, "
        "after each patch, after resolving includes) to output path / "
        "[prj_base_name]_stageNN_[step].prj.",
        write_prj_constraint);

    TCLAP::SwitchArg nonfatal_arg("",
                                  "config-warnings-nonfatal",
                                  "warnings from parsing the configuration "
                                  "file will not trigger program abortion");
    cmd.add(reference_path_arg);
    cmd.add(project_arg);
    cmd.add(xml_patch_files_arg);
    cmd.add(outdir_arg);
    cmd.add(mesh_dir_arg);
    cmd.add(script_dir_arg);
    cmd.add(write_prj_arg);
    cmd.add(log_parallel);
    auto log_level_arg = BaseLib::makeLogLevelArg();
    cmd.add(log_level_arg);
    cmd.add(nonfatal_arg);
    cmd.add(unbuffered_cout_arg);
#ifndef _WIN32  // TODO: On windows floating point exceptions are not handled
                // currently
    cmd.add(enable_fpe_arg);
#endif  // _WIN32

    cmd.parse(argc, argv);

    CommandLineArguments cli_args;
    cli_args.reference_path = reference_path_arg.getValue();
    cli_args.reference_path_is_set = reference_path_arg.isSet();
    cli_args.project = project_arg.getValue();

    cli_args.xml_patch_file_names = xml_patch_files_arg.getValue();
    auto const project_dir = BaseLib::extractPath(cli_args.project);
    cli_args.outdir = outdir_arg.getValue();
    cli_args.mesh_dir =
        mesh_dir_arg.getValue().empty() ? project_dir : mesh_dir_arg.getValue();
    cli_args.script_dir = script_dir_arg.getValue().empty()
                              ? project_dir
                              : script_dir_arg.getValue();
    cli_args.nonfatal = nonfatal_arg.getValue();
    cli_args.log_parallel = log_parallel.getValue();
    cli_args.log_level = log_level_arg.getValue();
    cli_args.write_prj = toWritePrj(write_prj_arg.getValue());

    // deactivate buffer for standard output if specified
    if (unbuffered_cout_arg.isSet())
    {
        std::cout.setf(std::ios::unitbuf);
        // The log is written to the C stdout, which is buffered if not
        // connected to a terminal.
        std::setvbuf(stdout, nullptr, _IONBF, 0);
    }
#ifndef _WIN32
    cli_args.enable_fpe_is_set = enable_fpe_arg.isSet();
#endif  // _WIN32

    return cli_args;
}
