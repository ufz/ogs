// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <memory>

#include "MatrixSpecifications.h"

#ifdef USE_PETSC
#include "MathLib/LinAlg/PETSc/PETScMatrix.h"
#include "MathLib/LinAlg/PETSc/PETScVector.h"
#else
#include "MathLib/LinAlg/Eigen/EigenMatrix.h"
#include "MathLib/LinAlg/Eigen/EigenVector.h"
#endif

namespace MathLib
{
/// Creates global matrices and vectors of type \c MatVec independently of the
/// linear algebra backend.
///
/// Only the matrix and vector types of the backend in use are supported; they
/// have explicit specializations below, whose members are defined in
/// MatrixVectorTraits.cpp. Using any other type is a compilation error because
/// the primary template is not defined.
///
/// The specializations provide
/// - \c newInstance(): an empty matrix or vector,
/// - \c newInstance(A): a copy of \c A,
/// - \c newInstance(spec): a matrix or vector of the size given by \c spec;
///   for matrices, memory is preallocated from the sparsity pattern of
///   \c spec,
/// - \c newInstance(length): a vector of the given length (vectors only).
template <typename MatVec>
struct MatrixVectorTraits;

#ifdef USE_PETSC
template <>
struct MatrixVectorTraits<PETScMatrix>
{
    using Index = PETScMatrix::IndexType;
    static std::unique_ptr<PETScMatrix> newInstance();
    static std::unique_ptr<PETScMatrix> newInstance(PETScMatrix const& A);
    static std::unique_ptr<PETScMatrix> newInstance(
        MatrixSpecifications const& spec);
};

template <>
struct MatrixVectorTraits<PETScVector>
{
    using Index = PETScVector::IndexType;
    static std::unique_ptr<PETScVector> newInstance();
    static std::unique_ptr<PETScVector> newInstance(PETScVector const& x);
    static std::unique_ptr<PETScVector> newInstance(
        MatrixSpecifications const& spec);
    static std::unique_ptr<PETScVector> newInstance(Index const length);
};
#else
template <>
struct MatrixVectorTraits<EigenMatrix>
{
    using Index = EigenMatrix::IndexType;
    static std::unique_ptr<EigenMatrix> newInstance();
    static std::unique_ptr<EigenMatrix> newInstance(EigenMatrix const& A);
    static std::unique_ptr<EigenMatrix> newInstance(
        MatrixSpecifications const& spec);
};

template <>
struct MatrixVectorTraits<EigenVector>
{
    using Index = EigenVector::IndexType;
    static std::unique_ptr<EigenVector> newInstance();
    static std::unique_ptr<EigenVector> newInstance(EigenVector const& x);
    static std::unique_ptr<EigenVector> newInstance(
        MatrixSpecifications const& spec);
    static std::unique_ptr<EigenVector> newInstance(Index const length);
};
#endif
}  // namespace MathLib
