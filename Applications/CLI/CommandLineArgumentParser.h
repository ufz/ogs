// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <string>
#include <vector>

#include "BaseLib/PrjProcessing.h"

#pragma once

struct CommandLineArguments final
{
    std::string reference_path;
    std::string project;
    std::vector<std::string> xml_patch_file_names;
    std::string outdir;
    std::string mesh_dir;
    std::string script_dir;
    std::string log_level;
    bool log_parallel = false;
    BaseLib::WritePrj write_prj = BaseLib::WritePrj::none;
    bool nonfatal = false;
    bool reference_path_is_set = false;
#ifndef _WIN32
    bool enable_fpe_is_set = false;
#endif  // _WIN32
};

CommandLineArguments parseCommandLineArguments(
    int argc, char* argv[], bool const exit_on_exception = true);
