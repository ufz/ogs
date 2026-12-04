// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "CheckChemistryMesh.h"

#include "BaseLib/Error.h"
#include "MeshLib/Mesh.h"

namespace ChemistryLib
{
void checkChemistryMesh(MeshLib::Mesh const& chemistry_mesh)
{
    if (MeshLib::bulkElementIDs(chemistry_mesh) == nullptr)
    {
        OGS_FATAL(
            "The chemistry mesh '{:s}' does not have the cell property "
            "'bulk_element_ids' of type std::size_t with one component.",
            chemistry_mesh.getName());
    }
}
}  // namespace ChemistryLib
