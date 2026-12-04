// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

namespace MeshLib
{
class Mesh;
}

namespace ChemistryLib
{
/// Checks that \c chemistry_mesh can be used as the mesh on which chemical
/// reactions are computed, i.e., that it has a \c bulk_element_ids cell
/// property. Calls OGS_FATAL if the property is missing.
void checkChemistryMesh(MeshLib::Mesh const& chemistry_mesh);
}  // namespace ChemistryLib
