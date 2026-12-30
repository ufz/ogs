// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include "Plate2D.h"

#include <Eigen/Cholesky>
#include <algorithm>
#include <array>
#include <cmath>

#include "BaseLib/Error.h"
#include "MeshLib/Elements/Element.h"
#include "MeshLib/Mesh.h"
#include "MeshLib/Node.h"
#include "NumLib/DOF/DOFTableUtil.h"

namespace ProcessLib
{
Plate2D::Plate2D(std::unique_ptr<NumLib::LocalToGlobalIndexMap> dofs,
                 MeshLib::Mesh const& mesh, double const axial_stiffness,
                 double const bending_stiffness)
    : SourceTerm(std::move(dofs))
{
#ifdef USE_PETSC
    OGS_FATAL("Plate2D currently requires serial assembly.");
#endif
    auto const n = mesh.getNumberOfNodes();
    if (n < 2)
    {
        OGS_FATAL("Plate2D requires at least two nodes; mesh '{}' has {}.",
                  mesh.getName(), n);
    }
    if (!std::isfinite(axial_stiffness) || axial_stiffness <= 0 ||
        !std::isfinite(bending_stiffness) || bending_stiffness <= 0)
    {
        OGS_FATAL(
            "Plate2D requires positive finite EA/EI; got axial_stiffness {} "
            "and bending_stiffness {}.",
            axial_stiffness, bending_stiffness);
    }
    if (mesh.isAxiallySymmetric())
    {
        OGS_FATAL(
            "Plate2D requires a planar mesh; mesh '{}' is axially "
            "symmetric.",
            mesh.getName());
    }
    Eigen::MatrixXd full = Eigen::MatrixXd::Zero(3 * n, 3 * n);
    indices_.resize(2 * n);
    std::vector<bool> used(n, false);
    for (auto const* element : mesh.getElements())
    {
        if (element->getNumberOfNodes() != 2 || element->getDimension() != 1)
        {
            OGS_FATAL(
                "Plate2D requires two-node line elements; element {} of mesh "
                "'{}' has {} nodes and dimension {}.",
                element->getID(), mesh.getName(), element->getNumberOfNodes(),
                element->getDimension());
        }
        auto const delta = (element->getNode(1)->asEigenVector3d() -
                            element->getNode(0)->asEigenVector3d())
                               .eval();
        double const length = delta.head<2>().norm();
        if (!delta.allFinite() || length <= 0 || delta[2] != 0)
        {
            OGS_FATAL(
                "Plate2D requires nonzero members in the xy plane; element {} "
                "of mesh '{}' spans ({}, {}, {}).",
                element->getID(), mesh.getName(), delta[0], delta[1], delta[2]);
        }
        // Local order: [u0, v0, theta0, u1, v1, theta1].
        Eigen::Matrix<double, 6, 6> local = Eigen::Matrix<double, 6, 6>::Zero();
        local(0, 0) = local(3, 3) = axial_stiffness / length;
        local(0, 3) = local(3, 0) = -axial_stiffness / length;
        Eigen::Matrix4d bending;
        bending << 12, 6 * length, -12, 6 * length, 6 * length,
            4 * length * length, -6 * length, 2 * length * length, -12,
            -6 * length, 12, -6 * length, 6 * length, 2 * length * length,
            -6 * length, 4 * length * length;
        std::array<int, 4> const bending_ids{1, 2, 4, 5};
        local(bending_ids, bending_ids) =
            bending_stiffness / (length * length * length) * bending;
        Eigen::Matrix3d rotation;
        double const c = delta[0] / length;
        double const s = delta[1] / length;
        rotation << c, s, 0, -s, c, 0, 0, 0, 1;
        Eigen::Matrix<double, 6, 6> transform =
            Eigen::Matrix<double, 6, 6>::Zero();
        transform.topLeftCorner<3, 3>() = rotation;
        transform.bottomRightCorner<3, 3>() = rotation;
        Eigen::Matrix<double, 6, 6> const stiffness =
            transform.transpose() * local * transform;
        auto const ids =
            NumLib::getIndices(element->getID(), *_source_term_dof_table);
        if (ids.size() != 4)
        {
            OGS_FATAL(
                "Plate2D element {} of mesh '{}' has {} dof indices, expected "
                "4; check that its bulk_node_ids exist in the bulk mesh.",
                element->getID(), mesh.getName(), ids.size());
        }
        for (int a = 0; a < 2; ++a)
        {
            auto const i = element->getNode(a)->getID();
            used.at(i) = true;
            indices_[2 * i] = ids[a];
            indices_[2 * i + 1] = ids[2 + a];
            for (int b = 0; b < 2; ++b)
            {
                auto const j = element->getNode(b)->getID();
                full.block<3, 3>(3 * i, 3 * j) +=
                    stiffness.block<3, 3>(3 * a, 3 * b);
            }
        }
    }
    if (auto const unused = std::find(used.begin(), used.end(), false);
        unused != used.end())
    {
        OGS_FATAL("Plate2D mesh '{}' contains unused node {}.", mesh.getName(),
                  std::distance(used.begin(), unused));
    }
    // Split [u, v, theta] per node into translations and rotations.
    std::vector<Eigen::Index> translation_ids, rotation_ids;
    for (std::size_t i = 0; i < n; ++i)
    {
        translation_ids.push_back(3 * i);
        translation_ids.push_back(3 * i + 1);
        rotation_ids.push_back(3 * i + 2);
    }
    Eigen::MatrixXd const tt = full(translation_ids, translation_ids);
    Eigen::MatrixXd const tr = full(translation_ids, rotation_ids);
    Eigen::MatrixXd const rr = full(rotation_ids, rotation_ids);
    Eigen::LDLT<Eigen::MatrixXd> const factor(rr);
    if (factor.info() != Eigen::Success || !factor.isPositive())
    {
        OGS_FATAL(
            "Plate2D rotation block is not positive definite for mesh '{}' "
            "with {} nodes.",
            mesh.getName(), n);
    }
    stiffness_ = tt - tr * factor.solve(tr.transpose());
}

void Plate2D::integrate(double /*t*/, GlobalVector const& x, GlobalVector& b,
                        GlobalMatrix* jac) const
{
    // Picard passes no Jacobian: the stiffness would enter only the right-hand
    // side, evaluated at the previous iterate.
    if (!jac)
    {
        OGS_FATAL("Plate2D requires the Newton nonlinear solver.");
    }
    auto const values = x.get(indices_);
    Eigen::Map<Eigen::VectorXd const> const u(values.data(), values.size());
    Eigen::VectorXd const rhs = -stiffness_ * u;
    b.add(indices_, rhs);
    jac->add({indices_, indices_}, stiffness_);
}
}  // namespace ProcessLib
