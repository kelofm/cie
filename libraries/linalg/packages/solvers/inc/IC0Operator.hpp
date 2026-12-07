#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- STL Includes ---
#include <concepts>
#include <memory>
#include <optional>

namespace cie::linalg {

/// @brief Incomplete Cholesky IC(0) preconditioner for the default (host)
///        linalg space.
/// @details Computes an incomplete Cholesky factorization with the upper
///          triangular sparsity pattern of the input matrix using the update
///          formulas of Chow and Patel, "Fine-Grained Parallel Incomplete LU
///          Factorization", SIAM J. Sci. Comput. 37(2), 2015 (Algorithm 3):
///          @f[
///             s = a_{ij} - \sum_{k<i} u_{ki} u_{kj},
///          @f]
///          @f[
///             u_{ij} = s / u_{ii}, \qquad i < j,
///          @f]
///          @f[
///             u_{ii} = \sqrt{s}.
///          @f]
///
///          The factorization uses deterministic Gauss-Seidel sweeps in
///          Gaussian elimination order. This is the stable, conventional IC(0)
///          factorization and converges in a single sweep; the sweep count
///          remains configurable. If the unshifted factorization does not
///          exist, a positive diagonal shift is selected automatically. An
///          explicit shift can be supplied through @p diagonalShift.
///
///          The input matrix must be symmetric positive definite. By default
///          it is symmetrically diagonally scaled to a unit diagonal
///          (@f$DAD@f$), as recommended in the paper, and the preconditioner
///          applies @f$D (U^T U)^{-1} D@f$.
///
///          The inverse factors are applied through a truncated, relaxed
///          Neumann series (a sparse approximate inverse), so applying the
///          preconditioner needs only a fixed number of sparse products and no
///          triangular solves. The number of terms and the relaxation are
///          controlled by @p inverseTerms and @p inverseRelaxation.
template <class TSpace, class TIndex>
class IC0Operator : public LinearOperator<TSpace> {
private:
    static_assert(std::same_as<TSpace, DefaultSpace<typename TSpace::Value>>,
                  "IC0Operator supports the default linalg space only; use "
                  "SYCLIC0Operator for SYCL spaces");

    using Space = TSpace;

public:
    using Value = typename Space::Value;

    using Index = TIndex;

    IC0Operator() noexcept = default;

    IC0Operator(CSRView<const Value, const TIndex> lhs,
                std::shared_ptr<Space> pSpace,
                std::size_t sweeps = 1ul,
                bool diagonalScaling = true,
                std::optional<Value> diagonalShift = std::nullopt,
                std::size_t inverseTerms = 4ul,
                Value inverseRelaxation = static_cast<Value>(0.5));

    IC0Operator(IC0Operator&&) noexcept;

    IC0Operator(const IC0Operator&) = delete;

    IC0Operator& operator=(IC0Operator&&) noexcept;

    IC0Operator& operator=(const IC0Operator&) = delete;

    ~IC0Operator() override;

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

private:
    struct Impl;

    std::unique_ptr<Impl> _pImpl;
}; // class IC0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
IC0Operator<DefaultSpace<TValue>, TIndex>
makeIC0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                std::shared_ptr<DefaultSpace<TValue>> pSpace,
                std::size_t sweeps = 1ul,
                bool diagonalScaling = true,
                std::optional<TValue> diagonalShift = std::nullopt,
                std::size_t inverseTerms = 4ul,
                TValue inverseRelaxation = static_cast<TValue>(0.5));

} // namespace cie::linalg
