#ifdef CIE_ENABLE_SYCL

    #pragma once

    // --- Linalg Includes ---
    #include "packages/solvers/inc/LinearOperator.hpp"
    #include "packages/solvers/inc/SYCLSpace.hpp"
    #include "packages/utilities/inc/CSRView.hpp"

    // --- STL Includes ---
    #include <concepts>
    #include <memory>

namespace cie::linalg {

/// @brief Iterative (fine-grained parallel) ILU(0) preconditioner for SYCL
///        spaces.
/// @details Computes the fixed-point ILU(0) factorization of Chow and Patel,
///          "Fine-Grained Parallel Incomplete LU Factorization", SIAM J. Sci.
///          Comput. 37(2), 2015, using Jacobi-style sweeps with double
///          buffering. The triangular solves applied by @ref product are
///          performed on the device.
///
///          By default the matrix is symmetrically diagonally scaled to a unit
///          diagonal (@f$DAD@f$) before factorizing, and the preconditioner
///          applies @f$D (LU)^{-1} D@f$.
template <class TSpace, class TIndex>
class SYCLILU0Operator : public LinearOperator<TSpace> {
private:
    static_assert(std::same_as<TSpace, SYCLSpace<typename TSpace::Value>>,
                  "SYCLILU0Operator supports SYCL spaces only; use "
                  "ILU0Operator for the default linalg space");

    using Space = TSpace;

public:
    using Value = typename Space::Value;

    using Index = TIndex;

    SYCLILU0Operator() noexcept = default;

    SYCLILU0Operator(CSRView<const Value, const TIndex> lhs,
                     std::shared_ptr<Space> pSpace,
                     std::size_t sweeps = 3ul,
                     bool diagonalScaling = true);

    SYCLILU0Operator(SYCLILU0Operator&&) noexcept;

    SYCLILU0Operator(const SYCLILU0Operator&) = delete;

    SYCLILU0Operator& operator=(SYCLILU0Operator&&) noexcept;

    SYCLILU0Operator& operator=(const SYCLILU0Operator&) = delete;

    ~SYCLILU0Operator() override;

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

private:
    struct Impl;

    std::unique_ptr<Impl> _pImpl;
}; // class SYCLILU0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
SYCLILU0Operator<SYCLSpace<TValue>, TIndex>
makeILU0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                 std::shared_ptr<SYCLSpace<TValue>> pSpace,
                 std::size_t sweeps = 3ul,
                 bool diagonalScaling = true);

} // namespace cie::linalg

#endif
