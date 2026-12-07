#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- STL Includes ---
#include <concepts>
#include <memory>

namespace cie::linalg {

/// @brief Fine-grained parallel ILU(0) preconditioner for the default (host)
///        linalg space.
/// @details Computes an incomplete LU factorization with the sparsity pattern
///          of the input matrix using the fixed-point formulation of Chow and
///          Patel, "Fine-Grained Parallel Incomplete LU Factorization", SIAM
///          J. Sci. Comput. 37(2), 2015.
///
///          Every entry @f$(i,j)@f$ in the sparsity pattern is updated in
///          parallel from
///          @f[
///             l_{ij} = \left(a_{ij} - \sum_{k<j} l_{ik} u_{kj}\right) / u_{jj},
///             \qquad i>j,
///          @f]
///          @f[
///             u_{ij} = a_{ij} - \sum_{k<i} l_{ik} u_{kj},
///             \qquad i \leq j.
///          @f]
///          A configurable number of sweeps is performed. The factorization is
///          deterministic (Jacobi-style sweeps with double buffering) rather
///          than asynchronous, so results do not depend on thread scheduling.
///
///          By default the matrix is symmetrically diagonally scaled to a unit
///          diagonal (@f$DAD@f$) before factorizing, as recommended in the
///          paper, and the preconditioner applies
///          @f$D (LU)^{-1} D@f$.
///
///          The inverse factors are applied through a truncated, relaxed
///          Neumann series (a sparse approximate inverse), so applying the
///          preconditioner needs only a fixed number of sparse products and no
///          triangular solves. The number of terms and the relaxation are
///          controlled by @p inverseTerms and @p inverseRelaxation.
template <class TSpace, class TIndex>
class ILU0Operator : public LinearOperator<TSpace> {
private:
    static_assert(std::same_as<TSpace, DefaultSpace<typename TSpace::Value>>,
                  "ILU0Operator supports the default linalg space only; use "
                  "SYCLILU0Operator for SYCL spaces");

    using Space = TSpace;

public:
    using Value = typename Space::Value;

    using Index = TIndex;

    ILU0Operator() noexcept = default;

    ILU0Operator(CSRView<const Value, const TIndex> lhs,
                 std::shared_ptr<Space> pSpace,
                 std::size_t sweeps = 3ul,
                 bool diagonalScaling = true,
                 std::size_t inverseTerms = 4ul,
                 Value inverseRelaxation = static_cast<Value>(0.5));

    ILU0Operator(ILU0Operator&&) noexcept;

    ILU0Operator(const ILU0Operator&) = delete;

    ILU0Operator& operator=(ILU0Operator&&) noexcept;

    ILU0Operator& operator=(const ILU0Operator&) = delete;

    ~ILU0Operator() override;

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

private:
    struct Impl;

    std::unique_ptr<Impl> _pImpl;
}; // class ILU0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
ILU0Operator<DefaultSpace<TValue>, TIndex>
makeILU0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                 std::shared_ptr<DefaultSpace<TValue>> pSpace,
                 std::size_t sweeps = 3ul,
                 bool diagonalScaling = true,
                 std::size_t inverseTerms = 4ul,
                 TValue inverseRelaxation = static_cast<TValue>(0.5));

} // namespace cie::linalg
