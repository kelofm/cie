#pragma once

// --- FEM Includes ---
#include "packages/integrands/inc/LinearIsotropicStiffnessIntegrand.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Serializer.hpp"

// --- STL Includes ---
#include <cmath>

namespace cie::fem {

template <maths::Expression TAD, maths::SpatialTransform TT>
LinearIsotropicStiffnessIntegrand<TAD, TT>::LinearIsotropicStiffnessIntegrand()
    : _ansatzDerivatives()
    , _jacobian()
    , _modulus(0) {}

template <maths::Expression TAD, maths::SpatialTransform TT>
LinearIsotropicStiffnessIntegrand<TAD, TT>::LinearIsotropicStiffnessIntegrand(
    const Value modulus,
    RightRef<TAD> rAnsatzDerivatives,
    RightRef<Jacobian> rJacobian) noexcept
    : _ansatzDerivatives(std::move(rAnsatzDerivatives))
    , _jacobian(std::move(rJacobian))
    , _modulus(modulus) {}

template <maths::Expression TAD, maths::SpatialTransform TT>
LinearIsotropicStiffnessIntegrand<TAD, TT>::LinearIsotropicStiffnessIntegrand(
    const Value modulus,
    Ref<const TAD> rAnsatzDerivatives,
    Ref<const Jacobian> rJacobian)
    : LinearIsotropicStiffnessIntegrand(
          modulus, TAD(rAnsatzDerivatives), Jacobian(rJacobian)) {}

template <maths::Expression TAD, maths::SpatialTransform TT>
std::array<typename LinearIsotropicStiffnessIntegrand<TAD, TT>::Value,
           LinearIsotropicStiffnessIntegrand<TAD, TT>::ParametricDimension *
               LinearIsotropicStiffnessIntegrand<TAD, TT>::ParametricDimension>
LinearIsotropicStiffnessIntegrand<TAD, TT>::invertJacobian(
    const std::array<Value, ParametricDimension * ParametricDimension>&
        rJacobian) noexcept {
    constexpr unsigned Dimension = ParametricDimension;
    constexpr unsigned AugmentedWidth = 2u * Dimension;
    std::array<Value, Dimension * AugmentedWidth> augmented{};

    for (unsigned iRow = 0u; iRow < Dimension; ++iRow) {
        for (unsigned iColumn = 0u; iColumn < Dimension; ++iColumn) {
            augmented[iRow * AugmentedWidth + iColumn] =
                rJacobian[iRow * Dimension + iColumn];
        }
        augmented[iRow * AugmentedWidth + Dimension + iRow] = Value(1);
    }

    // Gauss-Jordan elimination with partial pivoting. The fixed-size local
    // storage keeps this usable from the device-side integrand path.
    for (unsigned iPivot = 0u; iPivot < Dimension; ++iPivot) {
        unsigned iPivotRow = iPivot;
        Value pivotMagnitude =
            std::abs(augmented[iPivotRow * AugmentedWidth + iPivot]);
        for (unsigned iRow = iPivot + 1u; iRow < Dimension; ++iRow) {
            const Value magnitude =
                std::abs(augmented[iRow * AugmentedWidth + iPivot]);
            if (magnitude > pivotMagnitude) {
                iPivotRow = iRow;
                pivotMagnitude = magnitude;
            }
        }

        if (iPivotRow != iPivot) {
            for (unsigned iColumn = 0u; iColumn < AugmentedWidth; ++iColumn) {
                const Value temporary =
                    augmented[iPivot * AugmentedWidth + iColumn];
                augmented[iPivot * AugmentedWidth + iColumn] =
                    augmented[iPivotRow * AugmentedWidth + iColumn];
                augmented[iPivotRow * AugmentedWidth + iColumn] = temporary;
            }
        }

        const Value pivot = augmented[iPivot * AugmentedWidth + iPivot];
        for (unsigned iColumn = 0u; iColumn < AugmentedWidth; ++iColumn) {
            augmented[iPivot * AugmentedWidth + iColumn] /= pivot;
        }

        for (unsigned iRow = 0u; iRow < Dimension; ++iRow) {
            if (iRow == iPivot) {
                continue;
            }

            const Value factor = augmented[iRow * AugmentedWidth + iPivot];
            for (unsigned iColumn = 0u; iColumn < AugmentedWidth; ++iColumn) {
                augmented[iRow * AugmentedWidth + iColumn] -=
                    factor * augmented[iPivot * AugmentedWidth + iColumn];
            }
        }
    }

    std::array<Value, Dimension * Dimension> inverse{};
    for (unsigned iRow = 0u; iRow < Dimension; ++iRow) {
        for (unsigned iColumn = 0u; iColumn < Dimension; ++iColumn) {
            inverse[iRow * Dimension + iColumn] =
                augmented[iRow * AugmentedWidth + Dimension + iColumn];
        }
    }
    return inverse;
}

/// @name Common Expression Interface
/// @{

template <maths::Expression TAD, maths::SpatialTransform TT>
void LinearIsotropicStiffnessIntegrand<TAD, TT>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    maths::BasisMaskStorage<ParametricDimension> fullMask(
        this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view(), fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <maths::Expression TAD, maths::SpatialTransform TT>
void LinearIsotropicStiffnessIntegrand<TAD, TT>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const Context> rContext) const {
    const InContext inContext{rContext, rContext};
    return this->evaluate(in, out, buffer, inContext);
}

template <maths::Expression TAD, maths::SpatialTransform TT>
void LinearIsotropicStiffnessIntegrand<TAD, TT>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    using DerivativeInContext = typename TAD::InContext;
    const DerivativeInContext rowContext{rInContext[0]};
    const DerivativeInContext columnContext{rInContext[1]};
    const std::size_t rowDerivativeCount = _ansatzDerivatives.size(rowContext);
    const std::size_t columnDerivativeCount =
        _ansatzDerivatives.size(columnContext);
    assert(out.size() == this->size(rInContext));
    assert(this->bufferSize(rInContext) <= buffer.size());
    Span rowDerivativeBuffer(buffer.data(), rowDerivativeCount);
    Span columnDerivativeBuffer(buffer.data() + rowDerivativeCount,
                                columnDerivativeCount);
    Span nestedBuffer(buffer.data() + rowDerivativeCount +
                          columnDerivativeCount,
                      buffer.data() + buffer.size());

    // Evaluate and invert the forward Jacobian at the reference point.
    // J_{ij} = dx_i / d\xi_j, so J^{-1}_{ji} = d\xi_j / dx_i.
    static_assert(Jacobian::size() ==
                  ParametricDimension * ParametricDimension);
    std::array<Value, Jacobian::size()> jacobian{};
    std::array<Value, Jacobian::bufferSize()> jacobianBuffer{};
    _jacobian.evaluate(in, jacobian, jacobianBuffer);
    const auto jacobianInverse = invertJacobian(jacobian);

    // Pull the Euclidean metric back to reference coordinates:
    // (J^{-1} J^{-T})_{ab} = sum_i J^{-1}_{ai} J^{-1}_{bi}.
    std::array<Value, ParametricDimension * ParametricDimension>
        inverseProduct{};
    for (unsigned iRow = 0u; iRow < ParametricDimension; ++iRow) {
        for (unsigned iColumn = 0u; iColumn < ParametricDimension; ++iColumn) {
            Value& rEntry =
                inverseProduct[iRow * ParametricDimension + iColumn];
            for (unsigned iInner = 0u; iInner < ParametricDimension; ++iInner) {
                rEntry +=
                    jacobianInverse[iRow * ParametricDimension + iInner] *
                    jacobianInverse[iColumn * ParametricDimension + iInner];
            }
        }
    }

    // Compute the jacobian's determinant.
    // det(\frac{dx_i}{d\xi_j})
    const Value jacobianDeterminant =
        std::abs(_jacobian.evaluateDeterminant(in, {}));

    const auto rowAnsatzCount = rowDerivativeCount / ParametricDimension;
    const auto columnAnsatzCount = columnDerivativeCount / ParametricDimension;

    // Evaluate the ansatz functions' derivatives.
    // \frac{dN_i}{d\xi_j}
    _ansatzDerivatives.evaluate(
        in, rowDerivativeBuffer, nestedBuffer, rowContext);
    _ansatzDerivatives.evaluate(
        in, columnDerivativeBuffer, nestedBuffer, columnContext);

    // Compute the integrand.
    // det(\frac{dx_i}{d\xi_j}) m \frac{dN_j}{dx_i} \frac{dx_j}{d\xi_k} \frac{dN_k}{d\xi_l}
    //
    // Keep this as scalar arithmetic rather than using Eigen::Map.  This
    // function is called from SYCL device kernels; Eigen's dynamic matrix
    // expression machinery introduces exception-throwing allocation paths
    // into the device call graph, which cannot be linked into CUDA PTX.
    for (unsigned iRow = 0u; iRow < rowAnsatzCount; ++iRow) {
        for (unsigned iColumn = 0u; iColumn < columnAnsatzCount; ++iColumn) {
            Value entry = 0;
            for (unsigned iParametricRow = 0u;
                 iParametricRow < ParametricDimension;
                 ++iParametricRow) {
                for (unsigned iParametricColumn = 0u;
                     iParametricColumn < ParametricDimension;
                     ++iParametricColumn) {
                    entry +=
                        rowDerivativeBuffer[iParametricRow * rowAnsatzCount +
                                            iRow] *
                        inverseProduct[iParametricRow * ParametricDimension +
                                       iParametricColumn] *
                        columnDerivativeBuffer[iParametricColumn *
                                                   columnAnsatzCount +
                                               iColumn];
                }
            }
            out[iRow * columnAnsatzCount + iColumn] =
                jacobianDeterminant * _modulus * entry;
        }
    }
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned LinearIsotropicStiffnessIntegrand<TAD, TT>::size() const noexcept {
    const auto derivativeComponentCount = _ansatzDerivatives.size();
    const auto ansatzCount = derivativeComponentCount / ParametricDimension;
    return ansatzCount * ansatzCount;
}

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned
LinearIsotropicStiffnessIntegrand<TAD, TT>::bufferSize() const noexcept {
    return 2 * _ansatzDerivatives.size() + _ansatzDerivatives.bufferSize();
}

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned LinearIsotropicStiffnessIntegrand<TAD, TT>::size(
    Ref<const Context> rContext) const noexcept {
    const InContext inContext{rContext, rContext};
    return this->size(inContext);
}

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned LinearIsotropicStiffnessIntegrand<TAD, TT>::size(
    Ref<const InContext> rInContext) const noexcept {
    using DerivativeInContext = typename TAD::InContext;
    const unsigned rowCount =
        _ansatzDerivatives.size(DerivativeInContext{rInContext[0]}) /
        ParametricDimension;
    const unsigned columnCount =
        _ansatzDerivatives.size(DerivativeInContext{rInContext[1]}) /
        ParametricDimension;
    return rowCount * columnCount;
}

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned LinearIsotropicStiffnessIntegrand<TAD, TT>::bufferSize(
    Ref<const Context> rContext) const noexcept {
    const InContext inContext{rContext, rContext};
    return this->bufferSize(inContext);
}

template <maths::Expression TAD, maths::SpatialTransform TT>
unsigned LinearIsotropicStiffnessIntegrand<TAD, TT>::bufferSize(
    Ref<const InContext> rInContext) const noexcept {
    using DerivativeInContext = typename TAD::InContext;
    const DerivativeInContext rowContext{rInContext[0]};
    const DerivativeInContext columnContext{rInContext[1]};
    const unsigned rowSize = _ansatzDerivatives.size(rowContext);
    const unsigned columnSize = _ansatzDerivatives.size(columnContext);
    return rowSize + columnSize +
           std::max(_ansatzDerivatives.bufferSize(rowContext),
                    _ansatzDerivatives.bufferSize(columnContext));
}

template <maths::Expression TAD, maths::SpatialTransform TT>
std::array<typename LinearIsotropicStiffnessIntegrand<TAD, TT>::Context::Value,
           LinearIsotropicStiffnessIntegrand<TAD, TT>::ParametricDimension>
LinearIsotropicStiffnessIntegrand<TAD, TT>::contextBounds() const noexcept {
    return _ansatzDerivatives.contextBounds();
}

template <maths::Expression TAD, maths::SpatialTransform TT>
typename LinearIsotropicStiffnessIntegrand<TAD, TT>::OutContext
LinearIsotropicStiffnessIntegrand<TAD, TT>::outContext(
    Ref<const InContext> rInContext, Ref<maths::BasisMaskArena> rArena) const {
    return maths::tensorProduct<ParametricDimension>(
        rInContext[0], rInContext[1], rArena);
}

/// @}
/// @name Serialization
/// @{

template <maths::Expression TAD, maths::SpatialTransform TT>
void LinearIsotropicStiffnessIntegrand<TAD, TT>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    using BS = cie::io::BinarySerializer;
    BS::serialize(rStream, _ansatzDerivatives);
    BS::serialize(rStream, _jacobian);
    BS::serialize(rStream, _modulus);
}

template <maths::Expression TAD, maths::SpatialTransform TT>
template <class TStream, class TAllocator>
void LinearIsotropicStiffnessIntegrand<TAD, TT>::deserialize(
    Ref<TStream> rStream,
    Ref<LinearIsotropicStiffnessIntegrand> rInstance,
    Ref<const TAllocator> rAllocator,
    tags::Binary) {
    using BS = cie::io::BinarySerializer;
    BS::deserialize(rStream, rInstance._ansatzDerivatives, rAllocator);
    BS::deserialize(rStream, rInstance._jacobian, rAllocator);
    BS::deserialize(rStream, rInstance._modulus, rAllocator);
}

/// @}

} // namespace cie::fem
