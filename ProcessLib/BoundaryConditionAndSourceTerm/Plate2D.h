// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <Eigen/Core>
#include <vector>

#include "SourceTerm.h"

namespace MeshLib
{
class Mesh;
}

namespace ProcessLib
{
/// Bonded Euler--Bernoulli line reinforcement per unit out-of-plane width.
/// Network rotations are shared and eliminated together, with zero applied
/// nodal moments. This source adds no independent global rotation unknowns.
class Plate2D final : public SourceTerm
{
public:
    /// \param dofs the two displacement components on the nodes of \c mesh
    /// \param mesh two-node line elements in the xy plane
    /// \param axial_stiffness EA per unit out-of-plane width [N/m]
    /// \param bending_stiffness EI per unit out-of-plane width [N m]
    Plate2D(std::unique_ptr<NumLib::LocalToGlobalIndexMap> dofs,
            MeshLib::Mesh const& mesh, double const axial_stiffness,
            double const bending_stiffness);

    void integrate(double /*t*/, GlobalVector const& x, GlobalVector& b,
                   GlobalMatrix* jac) const override;

private:
    std::vector<GlobalIndexType> indices_;
    Eigen::MatrixXd stiffness_;
};
}  // namespace ProcessLib
