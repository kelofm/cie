#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/solvers/inc/SYCLSpace.hpp"
#include "packages/solvers/impl/IterativeFactorization_impl.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- STL Includes ---
#include <memory>
#include <type_traits>

namespace cie::linalg {

/// @brief Iterative (fine-grained parallel) ILU(0) preconditioner.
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
template <LinalgSpaceLike TSpace,
          class TIndex,
          class TMatrixValue = typename TSpace::Value>
class IterativeILU0Operator : public LinearOperator<TSpace> {
    private:
    using Space = TSpace;

    using AuxiliarySpace = typename detail::RebindSpace<TSpace, TIndex>::Type;

    public:
    using Value = typename Space::Value;

    using Index = TIndex;

    constexpr IterativeILU0Operator() noexcept = default;

    IterativeILU0Operator(CSRView<const TMatrixValue, const TIndex> lhs,
                          std::shared_ptr<Space> pSpace,
                          std::size_t sweeps = 3ul,
                          bool diagonalScaling = true);

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

    private:
    void sweepCPU();

    void sweepSYCL();

    void productCPU(Value inScale,
                    typename Space::ConstVectorView in,
                    Value outScale,
                    typename Space::VectorView out);

    void productSYCL(Value inScale,
                     typename Space::ConstVectorView in,
                     Value outScale,
                     typename Space::VectorView out);

    CSRView<const TMatrixValue, const TIndex> _lhs;

    std::shared_ptr<Space> _pSpace;

    std::size_t _sweeps;

    AuxiliarySpace _auxiliarySpace;

    /// @brief Factorization entries on the sparsity pattern of the input matrix.
    typename Space::Vector _entries;

    /// @brief Buffer for the next Jacobi sweep.
    typename Space::Vector _buffer;

    /// @brief Diagonally scaled matrix entries.
    typename Space::Vector _scaledEntries;

    /// @brief Diagonal scaling (all ones if scaling is disabled).
    typename Space::Vector _scaling;

    /// @brief Intermediate vectors for the forward and backward substitution.
    typename Space::Vector _work, _work2;

    /// @brief Entry index of the diagonal in each row.
    typename AuxiliarySpace::Vector _rowDiagonalIndices;

    /// @brief Entry index of the diagonal in the column of each entry.
    typename AuxiliarySpace::Vector _entryDiagonalIndices;

    /// @brief Row of each entry.
    typename AuxiliarySpace::Vector _entryRows;

    /// @brief CSR-like offsets into the interaction index arrays.
    typename AuxiliarySpace::Vector _interactionOffsets;

    /// @brief Entry indices of the left factors in the bilinear terms.
    typename AuxiliarySpace::Vector _interactionLowerIndices;

    /// @brief Entry indices of the right factors in the bilinear terms.
    typename AuxiliarySpace::Vector _interactionUpperIndices;
}; // class IterativeILU0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
IterativeILU0Operator<DefaultSpace<TValue>, TIndex, TMatrixValue>
makeIterativeILU0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                          std::shared_ptr<DefaultSpace<TValue>> pSpace,
                          std::size_t sweeps = 3ul,
                          bool diagonalScaling = true);

#ifdef CIE_ENABLE_SYCL

template <class TValue, class TIndex, class TMatrixValue = TValue>
IterativeILU0Operator<SYCLSpace<TValue>, TIndex, TMatrixValue>
makeIterativeILU0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                          std::shared_ptr<SYCLSpace<TValue>> pSpace,
                          std::size_t sweeps = 3ul,
                          bool diagonalScaling = true);

#endif

} // namespace cie::linalg
