#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Polynomial.hpp"
#include "packages/maths/inc/AnsatzSpace.hpp"
#include "packages/maths/inc/ScaleTranslateTransform.hpp"
#include "packages/integrands/inc/AugmentedSpatialTransform.hpp"
#include "packages/refinement/inc/HpCell.hpp"

// --- Linalg Includes --
#include "packages/utilities/inc/CSRView.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

namespace cie::fem {

inline std::size_t polynomialOrder = 0;
inline AllocatorStats integrandAllocatorStats;

/// @brief Number of spatial dimensions the problem is defined on.
constexpr unsigned Dimension = 2u;

/// @brief Floating point scalar type to use.
using Scalar = double;

/// @brief Spatial transform type mapping cells' local space to global space.
/// @details The flexibility of this transform directly defines what kind
///          of geometries the cells can represent in a boundary conforming manner.
using SpatialTransform = AugmentedSpatialTransform<
    maths::ScaleTranslateTransform<Scalar, Dimension>>;

/// @brief Cells' basis functions' type.
using Basis = maths::Polynomial<Scalar, -1, TrackedStandardAllocator<Scalar>>;

/// @brief Cells' ansatz space type.
/// @details Spans the full outer product space of the basis functions.
using Ansatz =
    maths::AnsatzSpace<Basis, Dimension, TrackedStandardAllocator<Basis>>;

/// @brief Application-specific payload stored on each finite-element cell.
using CellData = Scalar;

/// @brief The Poisson example's hp finite-element cell type.
using Cell = HpCell<Dimension, Scalar, SpatialTransform, CellData>;

} // namespace cie::fem
