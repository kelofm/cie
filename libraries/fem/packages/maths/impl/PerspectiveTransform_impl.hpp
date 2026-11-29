#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/PerspectiveTransform.hpp"

// --- Linalg Includes ---
#include "packages/overloads/inc/matrix_operators.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Serializer.hpp"

// --- STL Includes ---
#include <numeric> // std::inner_product


namespace cie::fem::maths {


template <concepts::Numeric TValue, unsigned Dimension>
void PerspectiveTransformDerivative<TValue,Dimension>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan) const {
        // Transform the input point to homogenized space.
        StaticArray<TValue,Dimension+1> homogenizedInput;
        std::copy(in.begin(), in.end(), homogenizedInput.begin());
        homogenizedInput.back() = static_cast<TValue>(1);

        // Compute the denominator shared by all entries in the output matrix.
        const auto lastRow = _transformationMatrix.wrapped()(Dimension, Eigen::placeholders::all);
        const TValue lastRowProduct = std::inner_product(
            homogenizedInput.begin(),
            homogenizedInput.end(),
            lastRow.begin(),
            static_cast<TValue>(0));
        const TValue denominator = std::pow(lastRowProduct, static_cast<TValue>(2));

        CIE_DIVISION_BY_ZERO_CHECK(denominator)
        const TValue scale = static_cast<TValue>(1) / denominator;

        auto itOut = out.data();
        for (unsigned iRow=0u; iRow<Dimension; ++iRow) {
            const auto row = _transformationMatrix.wrapped()(iRow, Eigen::placeholders::all);
            const TValue rowProduct = std::inner_product(
                homogenizedInput.begin(),
                homogenizedInput.end(),
                row.begin(),
                static_cast<TValue>(0));

            for (unsigned iColumn=0u; iColumn<Dimension; ++iColumn) {
                *itOut++ = scale * (_transformationMatrix.wrapped()(iRow, iColumn) * lastRowProduct - _transformationMatrix(Dimension, iColumn) * rowProduct);
            } // for iColumn in range(Dimension)
        } // for iRow in range(Dimension)
}


template <concepts::Numeric TValue, unsigned Dimension>
TValue PerspectiveTransformDerivative<TValue,Dimension>::evaluateDeterminant(ConstSpan in, BufferSpan buffer) const {
    StaticArray<TValue,Dimension*Dimension> derivative;
    this->evaluate(in, derivative, buffer);
    return Eigen::Map<Eigen::Matrix<TValue,Dimension,Dimension>>(derivative.data()).determinant();
}


template <concepts::Numeric TValue, unsigned Dimension>
constexpr unsigned PerspectiveTransformDerivative<TValue,Dimension>::size() noexcept {
    return Dimension * Dimension;
}


template <concepts::Numeric TValue, unsigned Dimension>
constexpr unsigned PerspectiveTransformDerivative<TValue,Dimension>::bufferSize() noexcept {
    return 0u;
}


template <concepts::Numeric TValue, unsigned Dimension>
constexpr unsigned PerspectiveTransform<TValue,Dimension>::size() noexcept {
    return Dimension;
}


template <concepts::Numeric TValue, unsigned Dimension>
constexpr unsigned PerspectiveTransform<TValue,Dimension>::bufferSize() noexcept {
    return 0u;
}


template <concepts::Numeric TValue, unsigned Dimension>
void PerspectiveTransform<TValue,Dimension>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan) const {
        assert(Dimension == in.size());
        assert(Dimension == out.size());

        // Copy augmented point
        typename Kernel<Dimension,TValue>::template static_array<Dimension+1> augmentedPoint;
        for (Size iDim=0; iDim<Dimension; ++iDim) {
            augmentedPoint[iDim] = in[iDim];
        }

        // <== GCC thinks this doesn't initialize augmentedPoint ...
        //std::copy(itArgumentBegin,
        //          itArgumentEnd,
        //          augmentedPoint.begin());

        augmentedPoint[Dimension] = static_cast<TValue>(1);

        // Transform
        const auto transformed = this->getTransformationMatrix() * augmentedPoint;

        // Dehomogenize
        const TValue homogeneousComponent = transformed[Dimension];
        assert(homogeneousComponent != 0);
        const TValue scale = static_cast<TValue>(1) / homogeneousComponent;

        std::transform(
            transformed.begin(),
            transformed.begin() + Dimension,
            out.data(),
            [scale](TValue component) {return component * scale;}
        );
}


template <concepts::Numeric TValue, unsigned Dimension>
template <class TStream, class TA>
void PerspectiveTransform<TValue,Dimension>::deserialize(
    Ref<TStream> rStream,
    Ref<PerspectiveTransform> rInstance,
    Ref<const TA> rAllocator,
    tags::Binary) {
        cie::io::BinarySerializer::deserialize(
            rStream,
            rInstance._transformationMatrix.data(),
            rInstance._transformationMatrix.size(),
            rAllocator);
}


template <concepts::Numeric TValue, unsigned Dimension>
template <class TStream, class TA>
void PerspectiveTransformDerivative<TValue,Dimension>::deserialize(
    Ref<TStream> rStream,
    Ref<PerspectiveTransformDerivative> rInstance,
    Ref<const TA> rAllocator,
    tags::Binary) {
        cie::io::BinarySerializer::deserialize(
            rStream,
            rInstance._transformationMatrix.data(),
            rInstance._transformationMatrix.size(),
            rAllocator);
}


} // namespace cie::fem::maths
