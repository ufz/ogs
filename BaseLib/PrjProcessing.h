// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

namespace BaseLib
{
/// Which stages of the processed project file are written to disk.
enum class WritePrj
{
    none,   ///< Nothing.
    final,  ///< The final processed project file.
    all     ///< Additionally each intermediate patching/include stage.
};

/**
 * \brief Applies includes and patch files to project file.
 *
 * \param prj_stream    The processed prj as a stringstream.
 * \param filepath      The prj file.
 * \param patch_files   Optional patch files.
 * \param write_prj     Which stages of the processed project file to write.
 * \param out_directory The directory to write the processed file to.
 */
void prepareProjectFile(std::stringstream& prj_stream,
                        const std::string& filepath,
                        const std::vector<std::string>& patch_files,
                        WritePrj write_prj, const std::string& out_directory);
}  // namespace BaseLib
