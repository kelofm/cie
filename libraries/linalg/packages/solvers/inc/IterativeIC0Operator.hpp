#pragma once

// --- Linalg Includes ---
#include "packages/solvers/impl/IterativeFactorization_impl.hpp"
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/solvers/inc/SYCLSpace.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- STL Includes ---
#include <memory>
#include <optional>
#include <type_traits>

namespace cie::linalg {

/// @brief Incomplete Cholesky IC(0) preconditioner.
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
///          On the SYCL backend the inverse IC factors are approximated by a
///          truncated, relaxed Neumann series (a sparse approximate inverse, as
///          suggested in the paper). Applying the preconditioner then only needs
///          a fixed number of sparse matrix-vector products and no triangular
///          solves. The number of terms and the relaxation are controlled by
///          @p inverseTerms and @p inverseRelaxation.
template <LinalgSpaceLike TSpace,
          class TIndex,
          class TMatrixValue = typename TSpace::Value>
class IterativeIC0Operator : public LinearOperator<TSpace> {
    private:
    using Space = TSpace;

    using AuxiliarySpace = typename detail::RebindSpace<TSpace, TIndex>::Type;

    public:
    using Value = typename Space::Value;

    using Index = TIndex;

    constexpr IterativeIC0Operator() noexcept = default;

    IterativeIC0Operator(CSRView<const TMatrixValue, const TIndex> lhs,
                         std::shared_ptr<Space> pSpace,
                         std::size_t sweeps = 1ul,
                         bool diagonalScaling = true,
                         std::optional<Value> diagonalShift = std::nullopt,
                         std::size_t inverseTerms = 4ul,
                         Value inverseRelaxation = static_cast<Value>(0.5));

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

    std::size_t _inverseTerms;

    Value _inverseRelaxation;

    AuxiliarySpace _auxiliarySpace;

    /// @brief IC factor entries on the sparsity pattern of the input matrix.
    typename Space::Vector _entries;

    /// @brief Buffer for the next Jacobi sweep.
    typename Space::Vector _buffer;

    /// @brief Diagonally scaled matrix entries.
    typename Space::Vector _scaledEntries;

    /// @brief Diagonal scaling (all ones if scaling is disabled).
    typename Space::Vector _scaling;

    /// @brief Intermediate vectors for the triangular solves.
    typename Space::Vector _work, _work2, _work3;

    /// @brief Entry index of the diagonal in each row.
    typename AuxiliarySpace::Vector _rowDiagonalIndices;

    /// @brief Row of each entry.
    typename AuxiliarySpace::Vector _entryRows;

    /// @brief Entry indices of the upper triangular factor.
    typename AuxiliarySpace::Vector _upperEntryIndices;

    /// @brief CSR-like offsets into the interaction index arrays.
    typename AuxiliarySpace::Vector _interactionOffsets;

    /// @brief Entry indices of the first factors in the bilinear terms.
    typename AuxiliarySpace::Vector _interactionFirstIndices;

    /// @brief Entry indices of the second factors in the bilinear terms.
    typename AuxiliarySpace::Vector _interactionSecondIndices;

    /// @brief CSC-like offsets of the strictly upper triangular entries.
    typename AuxiliarySpace::Vector _columnOffsets;

    /// @brief Entry indices of the strictly upper triangular entries by column.
    typename AuxiliarySpace::Vector _columnEntryIndices;
}; // class IterativeIC0Operator

template <class TValue, class TIndex, class TMatrixValue = TValue>
IterativeIC0Operator<DefaultSpace<TValue>, TIndex, TMatrixValue>
makeIterativeIC0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                         std::shared_ptr<DefaultSpace<TValue>> pSpace,
                         std::size_t sweeps = 1ul,
                         bool diagonalScaling = true,
                         std::optional<TValue> diagonalShift = std::nullopt,
                         std::size_t inverseTerms = 4ul,
                         TValue inverseRelaxation = static_cast<TValue>(0.5));

#ifdef CIE_ENABLE_SYCL

template <class TValue, class TIndex, class TMatrixValue = TValue>
IterativeIC0Operator<SYCLSpace<TValue>, TIndex, TMatrixValue>
makeIterativeIC0Operator(CSRView<const TMatrixValue, const TIndex> matrix,
                         std::shared_ptr<SYCLSpace<TValue>> pSpace,
                         std::size_t sweeps = 1ul,
                         bool diagonalScaling = true,
                         std::optional<TValue> diagonalShift = std::nullopt,
                         std::size_t inverseTerms = 4ul,
                         TValue inverseRelaxation = static_cast<TValue>(0.5));

#endif

} // namespace cie::linalg
