// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "Applications/FileIO/GocadIO/GocadSGridReader.h"

#include <spdlog/spdlog.h>
#include <tclap/CmdLine.h>

#include <fstream>
#include <sstream>
#include <string>

#include "Applications/FileIO/GocadIO/GenerateFaceSetMeshes.h"
#include "BaseLib/FileTools.h"
#include "BaseLib/Logging.h"
#include "BaseLib/MPI.h"
#include "BaseLib/TCLAPArguments.h"
#include "InfoLib/GitInfo.h"
#include "MeshLib/Elements/Element.h"
#include "MeshLib/IO/writeMeshToFile.h"
#include "MeshLib/Mesh.h"
#include "MeshLib/Node.h"
#include "MeshToolsLib/MeshInformation.h"

int main(int argc, char* argv[])
{
    TCLAP::CmdLine cmd(
        "Reads a Gocad stratigraphic grid file (file ending sg) and writes the "
        "data in the vtk unstructured grid file format. The documentation is "
        "available at "
        "https://www.opengeosys.org/docs/tools/meshing/gocadsgridreader/."
        "\n"
        "OpenGeoSys-6 "
        "software, version " +
            GitInfoLib::GitInfo::ogs_version +
            ".\n"
            "Copyright (c) 2012-2026, OpenGeoSys Community "
            "(http://www.opengeosys.org)",
        ' ', GitInfoLib::GitInfo::ogs_version);

    TCLAP::SwitchArg face_set_arg("f", "generate-face-sets",
                                  "Generate face sets.");
    cmd.add(face_set_arg);

    TCLAP::ValueArg<std::string> mesh_output_arg(
        "o", "output-mesh", "Output (.vtu). Unstructured grid filename", true,
        "", "OUTPUT_FILE");
    cmd.add(mesh_output_arg);

    TCLAP::ValueArg<std::string> sg_file_arg(
        "s", "sg", "Input (.sg). Gocad stratigraphic grid filename", true, "",
        "INPUT_FILE");
    cmd.add(sg_file_arg);
    auto log_level_arg = BaseLib::makeLogLevelArg();
    cmd.add(log_level_arg);

    cmd.parse(argc, argv);

    BaseLib::MPI::Setup const mpi_setup(argc, argv);
    BaseLib::initOGSLogger(log_level_arg.getValue());

    // read the Gocad SGrid
    INFO("Start reading Gocad SGrid.");
    FileIO::Gocad::GocadSGridReader const reader(sg_file_arg.getValue());
    INFO("End reading Gocad SGrid.");

    if (face_set_arg.getValue())
    {
        INFO("Generating a mesh for every face set.");
        FileIO::Gocad::generateFaceSets(
            reader, BaseLib::extractPath(sg_file_arg.getValue()));
    }

    std::unique_ptr<MeshLib::Mesh> const mesh(reader.getMesh());
    MeshToolsLib::MeshInformation::writePropertyVectorInformation(*mesh);

    INFO("Writing mesh to '{:s}'.", mesh_output_arg.getValue());
    if (MeshLib::IO::writeMeshToFile(*mesh, mesh_output_arg.getValue()) != 0)
    {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
