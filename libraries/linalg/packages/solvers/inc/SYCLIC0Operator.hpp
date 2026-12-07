#ifdef CIE_ENABLE_SYCL

    #pragma once

    // --- Linalg Includes ---
    #include "packages/solvers/inc/LinearOperator.hpp"
    #include "packages/solvers/inc/SYCLSpace.hpp"
    #include "packages/utilities/inc/CSRView.hpp"

    // --- STL Includes ---
    #include <concepts>
    #include <memory>
    #include <optional>

namespace cie::linalg {

/// @brief Incomplete Cholesky IC(0) preconditioner for SYCL spaces.
/// @details Computes an incomplete Cholesky factorization with the upper
///          triangular sparsity pattern of the input matrix, then applies it
///          through a truncated, relaxed Neumann series (a sparse approximate
///          inverse, as suggested by Chow and Patel, "Fine-Grained Parallel
///          Incomplete LU Factorization", SIAM J. Sci. Comput. 37(2), 2015).
///
///          Applying the preconditioner therefore needs a fixed number of
///          sparse matrix-vector products and no triangular solves. The number
///          of terms and the relaxation are controlled by @p inverseTerms and
///          @p inverseRelaxation.
///
///          The input matrix must be symmetric positive definite. By default
///          it is symmetrically diagonally scaled to a unit diagonal
///          (@f$DAD@f$), and the preconditioner applies
///          @f$D (U^T U)^{-1} D@f$.
template <class TSpace, class TIndex>
class SYCLIC0Operator : public LinearOperator<TSpace> {
private:
    static_assert(std::same_as<TSpace, SYCLSpace<typename TSpace::Value>>,
                  "SYCLIC0Operator supports SYCL spaces only; use "
                  "IC0Operator for the default linalg space");

    using Space = TSpace;

public:
    using Value = typename Space::Value;

    using Index = TIndex;

    SYCLIC0Operator() noexcept = default;

    SYCLIC0Operator(CSRView<const Value, const TIndex> lhs,
                    std::shared_ptr<Space> pSpace,
                    std::size_t sweeps = 1ul,
                    bool diagonalScaling = true,
                    std::optional<Value> diagonalShift = std::nullopt,
                    std::size_t inverseTerms = 4ul,
                    Value inverseRelaxation = static_cast<Value>(0.5));

    SYCLIC0Operator(SYCLIC0Operator&&) noexcept;

    SYCLIC0Operator(const SYCLIC0Operator&) = delete;

    SYCLIC0Operator& operator=(SYCLIC0Operator&&) noexcept;

    SYCLIC0Operator& operator=(const SYCLIC0Operator&) = delete;

    ~SYCLIC0Operator() override;

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

private:
    struct Impl;

    std::unique_ptr<Impl> _pImpl;
}; // class SYCLIC0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
SYCLIC0Operator<SYCLSpace<TValue>, TIndex>
makeIC0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                std::shared_ptr<SYCLSpace<TValue>> pSpace,
                std::size_t sweeps = 1ul,
                bool diagonalScaling = true,
                std::optional<TValue> diagonalShift = std::nullopt,
                std::size_t inverseTerms = 4ul,
                TValue inverseRelaxation = static_cast<TValue>(0.5));

} // namespace cie::linalg

#endif
