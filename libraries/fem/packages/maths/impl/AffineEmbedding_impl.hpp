#pragma once

// --- Utility Includes ---
#include "packages/stl_extension/inc/StaticArray.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/AffineEmbedding.hpp"

// --- STL Includes ---
#include <cmath>
#include <limits>

namespace cie::fem::maths {

template <concepts::Numeric TValue>
template <class T>
    requires ct::Match<T>::template
Any<TValue, PhysicalCoordinate<TValue>>
AffineEmbedding<TValue, 1u, 2u>::AffineEmbedding(
    std::span<const std::array<T, PhysicalDimension>, 2> transformed) {
    CIE_OUT_OF_RANGE_CHECK(transformed.size() == 2u)
    if (transformed.size() != 2u) {
        CIE_THROW(Exception,
                  "Expecting 2 transformed points, but got "
                      << transformed.size() << ".")
    }

    OutPoint segment;
    std::transform(transformed[0].begin(),
                   transformed[0].end(),
                   transformed[1].begin(),
                   segment.begin(),
                   std::minus<TValue>());
    const auto segmentNorm =
        std::sqrt(std::inner_product(segment.begin(),
                                     segment.end(),
                                     segment.begin(),
                                     static_cast<TValue>(0)));
    CIE_DIVISION_BY_ZERO_CHECK(segmentNorm)
    const auto scale = static_cast<TValue>(2) / segmentNorm;

    std::array<typename AffineTransform<TValue, 2u>::Point, 3> augmented;
    for (std::size_t iPoint = 0ul; iPoint < transformed.size(); ++iPoint) {
        std::copy_n(transformed[iPoint].data(),
                    transformed[iPoint].size(),
                    augmented[iPoint].data());
    }

    augmented.back()[0] =
        transformed[0][0] - scale * (transformed[1][1] - transformed[0][1]);
    augmented.back()[1] =
        transformed[0][1] + scale * (transformed[1][0] - transformed[0][0]);

    CIE_BEGIN_EXCEPTION_TRACING
    _transform = AffineTransform<TValue, 2u>(augmented);
    CIE_END_EXCEPTION_TRACING
}

template <concepts::Numeric TValue>
template <class T>
    requires ct::Match<T>::template
Any<TValue, PhysicalCoordinate<TValue>>
AffineEmbedding<TValue, 1u, 2u>::AffineEmbedding(
    Ref<const std::array<std::array<T, PhysicalDimension>, 2>> rTransformed)
    : AffineEmbedding(
          std::span<const std::array<T, PhysicalDimension>, 2>(rTransformed)) {}

template <concepts::Numeric TValue>
void AffineEmbedding<TValue, 1u, 2u>::evaluate(ConstSpan in,
                                               Span out,
                                               BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(in.size() == AffineEmbedding::ParametricDimension)
    CIE_OUT_OF_RANGE_CHECK(out.size() == AffineEmbedding::PhysicalDimension)

    std::array<TValue, PhysicalDimension> augmentedIn;
    augmentedIn[0] = in[0];
    augmentedIn[1] = static_cast<TValue>(-1);
    _transform.evaluate(augmentedIn, out, buffer);
}

template <concepts::Numeric TValue>
constexpr unsigned AffineEmbedding<TValue, 1u, 2u>::size() noexcept {
    return AffineEmbedding::PhysicalDimension;
}

template <concepts::Numeric TValue>
constexpr unsigned AffineEmbedding<TValue, 1u, 2u>::bufferSize() noexcept {
    return AffineTransform<TValue, PhysicalDimension>::bufferSize();
}

template <concepts::Numeric TValue>
void AffineEmbeddingDerivative<TValue, 1u, 2u>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    std::array<TValue, PhysicalDimension> augmented;
    std::array<TValue, PhysicalDimension * PhysicalDimension> outBuffer;

    std::copy_n(in.data(), ParametricDimension, augmented.data());
    std::fill_n(augmented.data() + ParametricDimension,
                PhysicalDimension - ParametricDimension,
                static_cast<TValue>(-1));
    _transformDerivative.evaluate(in, outBuffer, buffer);
    std::copy_n(
        outBuffer.data(), PhysicalDimension * ParametricDimension, out.data());
}

template <concepts::Numeric TValue>
constexpr unsigned AffineEmbeddingDerivative<TValue, 1u, 2u>::size() noexcept {
    return PhysicalDimension * ParametricDimension;
}

template <concepts::Numeric TValue>
constexpr unsigned
AffineEmbeddingDerivative<TValue, 1u, 2u>::bufferSize() noexcept {
    return AffineTransform<TValue, PhysicalDimension>::Derivative::bufferSize();
}

template <concepts::Numeric TValue>
TValue AffineEmbeddingDerivative<TValue, 1u, 2u>::evaluateDeterminant(
    ConstSpan in, BufferSpan buffer) const {
    std::array<TValue, PhysicalDimension> augmented;
    std::copy_n(in.data(), ParametricDimension, augmented.data());
    std::fill_n(augmented.data() + ParametricDimension,
                PhysicalDimension - ParametricDimension,
                static_cast<TValue>(-1));
    return _transformDerivative.evaluateDeterminant(in, buffer);
}

template <concepts::Numeric TValue>
void AffineEmbeddingInverse<TValue, 2u, 1u>::evaluate(ConstSpan in,
                                                      Span out,
                                                      BufferSpan buffer) const {
    assert(in.size() == AffineEmbeddingInverse::ParametricDimension);
    assert(out.size() == AffineEmbeddingInverse::PhysicalDimension);
    StaticArray<TValue, AffineEmbeddingInverse::ParametricDimension> augmented;
    _transform.evaluate(in, augmented, buffer);
    out.front() = augmented.front();
}

template <concepts::Numeric TValue>
constexpr unsigned AffineEmbeddingInverse<TValue, 2u, 1u>::size() noexcept {
    return AffineEmbeddingInverse::PhysicalDimension;
}

template <concepts::Numeric TValue>
constexpr unsigned
AffineEmbeddingInverse<TValue, 2u, 1u>::bufferSize() noexcept {
    return AffineTransform<TValue, ParametricDimension>::Inverse::bufferSize();
}

template <concepts::Numeric TValue>
void AffineEmbeddingInverseDerivative<TValue, 2u, 1u>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(in.size() == ParametricDimension)
    CIE_OUT_OF_RANGE_CHECK(out.size() ==
                           ParametricDimension * PhysicalDimension)

    StaticArray<TValue, ParametricDimension * ParametricDimension> outBuffer;
    _transformDerivative.evaluate(in, outBuffer, buffer);

    // Copy the top left (ParametricDimension x PhysicalDimension) submatrix of the wrapped derivative.
    for (unsigned iRow = 0u; iRow < ParametricDimension; ++iRow) {
        std::copy_n(outBuffer.begin() + iRow * ParametricDimension,
                    PhysicalDimension,
                    out.begin() + iRow * PhysicalDimension);
    }
}

template <concepts::Numeric TValue>
constexpr unsigned
AffineEmbeddingInverseDerivative<TValue, 2u, 1u>::size() noexcept {
    return ParametricDimension * PhysicalDimension;
}

template <concepts::Numeric TValue>
constexpr unsigned
AffineEmbeddingInverseDerivative<TValue, 2u, 1u>::bufferSize() noexcept {
    return AffineTransform<TValue, PhysicalDimension>::Inverse::Derivative::
        bufferSize();
}

template <concepts::Numeric TValue>
TValue AffineEmbeddingInverseDerivative<TValue, 2u, 1u>::evaluateDeterminant(
    ConstSpan in, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(in.size() == ParametricDimension)
    return _transformDerivative.evaluateDeterminant(in, buffer);
}

template <concepts::Numeric TValue>
template <class TStream, class TAllocator>
void AffineEmbedding<TValue, 1u, 2u>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbedding> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transform, allocator);
}

template <concepts::Numeric TValue>
template <class TStream, class TAllocator>
void AffineEmbeddingDerivative<TValue, 1u, 2u>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbeddingDerivative> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transformDerivative, allocator);
}

template <concepts::Numeric TValue>
template <class TStream, class TAllocator>
void AffineEmbeddingInverse<TValue, 2u, 1u>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbeddingInverse> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transform, allocator);
}

template <concepts::Numeric TValue>
template <class TStream, class TAllocator>
void AffineEmbeddingInverseDerivative<TValue, 2u, 1u>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbeddingInverseDerivative> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transformDerivative, allocator);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
template <class T>
    requires ct::Match<T>::template
Any<TValue, PhysicalCoordinate<TValue>>
AffineEmbedding<TValue, ParametricDim, PhysicalDim>::AffineEmbedding(
    std::span<const std::array<T, PhysicalDim>, ParametricDim + 1>
        transformed) {
    static_assert(0 < ParametricDim && ParametricDim <= PhysicalDim);
    CIE_OUT_OF_RANGE_CHECK(transformed.size() == ParametricDim + 1);

    using Point = typename AffineTransform<TValue, PhysicalDim>::Point;
    std::array<Point, PhysicalDim + 1> completed{};
    for (unsigned iPoint = 0; iPoint <= ParametricDim; ++iPoint)
        for (unsigned iAxis = 0; iAxis < PhysicalDim; ++iAxis)
            completed[iPoint][iAxis] =
                static_cast<TValue>(transformed[iPoint][iAxis]);

    std::array<std::array<TValue, PhysicalDim>, PhysicalDim> orthonormal{};
    unsigned basisCount = 0;
    for (unsigned iAxis = 0; iAxis < ParametricDim; ++iAxis) {
        std::array<TValue, PhysicalDim> direction{};
        TValue normSquared = 0;
        for (unsigned iPhysical = 0; iPhysical < PhysicalDim; ++iPhysical) {
            direction[iPhysical] =
                (completed[iAxis + 1][iPhysical] - completed[0][iPhysical]) /
                TValue(2);
            normSquared += direction[iPhysical] * direction[iPhysical];
        }
        const TValue norm = std::sqrt(normSquared);
        CIE_DIVISION_BY_ZERO_CHECK(std::numeric_limits<TValue>::epsilon() <
                                   norm)
        for (unsigned iPhysical = 0; iPhysical < PhysicalDim; ++iPhysical)
            direction[iPhysical] /= norm;

        for (unsigned iExisting = 0; iExisting < basisCount; ++iExisting) {
            TValue projection = 0;
            for (unsigned iPhysical = 0; iPhysical < PhysicalDim; ++iPhysical)
                projection +=
                    direction[iPhysical] * orthonormal[iExisting][iPhysical];
            for (unsigned iPhysical = 0; iPhysical < PhysicalDim; ++iPhysical)
                direction[iPhysical] -=
                    projection * orthonormal[iExisting][iPhysical];
        }
        normSquared = 0;
        for (const TValue component : direction)
            normSquared += component * component;
        const TValue residualNorm = std::sqrt(normSquared);
        CIE_DIVISION_BY_ZERO_CHECK(std::numeric_limits<TValue>::epsilon() <
                                   residualNorm)
        for (unsigned iPhysical = 0; iPhysical < PhysicalDim; ++iPhysical)
            orthonormal[basisCount][iPhysical] =
                direction[iPhysical] / residualNorm;
        ++basisCount;
    }

    for (unsigned iAuxiliary = ParametricDim; iAuxiliary < PhysicalDim;
         ++iAuxiliary) {
        bool found = false;
        for (unsigned iCandidate = 0; iCandidate < PhysicalDim && !found;
             ++iCandidate) {
            std::array<TValue, PhysicalDim> direction{};
            direction[iCandidate] = TValue(1);
            for (unsigned iExisting = 0; iExisting < basisCount; ++iExisting) {
                TValue projection = 0;
                for (unsigned iPhysical = 0; iPhysical < PhysicalDim;
                     ++iPhysical)
                    projection += direction[iPhysical] *
                                  orthonormal[iExisting][iPhysical];
                for (unsigned iPhysical = 0; iPhysical < PhysicalDim;
                     ++iPhysical)
                    direction[iPhysical] -=
                        projection * orthonormal[iExisting][iPhysical];
            }
            TValue normSquared = 0;
            for (const TValue component : direction)
                normSquared += component * component;
            const TValue norm = std::sqrt(normSquared);
            if (std::sqrt(std::numeric_limits<TValue>::epsilon()) < norm) {
                for (unsigned iPhysical = 0; iPhysical < PhysicalDim;
                     ++iPhysical) {
                    orthonormal[basisCount][iPhysical] =
                        direction[iPhysical] / norm;
                    completed[iAuxiliary + 1][iPhysical] =
                        completed[0][iPhysical] +
                        TValue(2) * orthonormal[basisCount][iPhysical];
                }
                ++basisCount;
                found = true;
            }
        }
        CIE_CHECK(found, "Could not construct an orthonormal embedding frame")
    }

    _transform = AffineTransform<TValue, PhysicalDim>(completed);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
AffineEmbedding<TValue, ParametricDim, PhysicalDim>::AffineEmbedding(
    RightRef<AffineTransform<TValue, PhysicalDim>> rTransform) noexcept
    : _transform(std::move(rTransform)) {}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbedding<TValue, ParametricDim, PhysicalDim>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(in.size() == ParametricDim)
    CIE_OUT_OF_RANGE_CHECK(out.size() == PhysicalDim)
    std::array<TValue, PhysicalDim> augmented{};
    std::copy_n(in.begin(), ParametricDim, augmented.begin());
    std::fill(augmented.begin() + ParametricDim, augmented.end(), TValue(-1));
    _transform.evaluate(augmented, out, buffer);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
typename AffineEmbedding<TValue, ParametricDim, PhysicalDim>::Inverse
AffineEmbedding<TValue, ParametricDim, PhysicalDim>::makeInverse() const {
    return Inverse(_transform.makeInverse());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
typename AffineEmbedding<TValue, ParametricDim, PhysicalDim>::Derivative
AffineEmbedding<TValue, ParametricDim, PhysicalDim>::makeDerivative() const {
    return Derivative(_transform.makeDerivative());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>::
    AffineEmbeddingDerivative(
        RightRef<typename AffineTransform<TValue, PhysicalDim>::Derivative>
            rDerivative) noexcept
    : _transformDerivative(std::move(rDerivative)) {}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(out.size() == ParametricDim * PhysicalDim)
    std::array<TValue, PhysicalDim * PhysicalDim> fullDerivative{};
    _transformDerivative.evaluate(in, fullDerivative, buffer);
    std::copy_n(
        fullDerivative.begin(), ParametricDim * PhysicalDim, out.begin());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
TValue AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>::
    evaluateDeterminant(ConstSpan in, BufferSpan buffer) const {
    return std::abs(_transformDerivative.evaluateDeterminant(in, buffer));
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::
    AffineEmbeddingInverse(
        RightRef<typename AffineTransform<TValue, ParametricDim>::Inverse>
            rTransform) noexcept
    : _transform(std::move(rTransform)) {}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(in.size() == ParametricDim)
    CIE_OUT_OF_RANGE_CHECK(out.size() == PhysicalDim)
    std::array<TValue, ParametricDim> augmented{};
    _transform.evaluate(in, augmented, buffer);
    std::copy_n(augmented.begin(), PhysicalDim, out.begin());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
typename AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::Inverse
AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::makeInverse()
    const {
    return Inverse(_transform.makeInverse());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
typename AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::Derivative
AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::makeDerivative()
    const {
    return Derivative(_transform.makeDerivative());
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>::
    AffineEmbeddingInverseDerivative(
        RightRef<typename AffineTransform<TValue,
                                          ParametricDim>::Inverse::Derivative>
            rDerivative) noexcept
    : _transformDerivative(std::move(rDerivative)) {}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>::
    evaluate(ConstSpan in, Span out, BufferSpan buffer) const {
    CIE_OUT_OF_RANGE_CHECK(out.size() == ParametricDim * PhysicalDim)
    std::array<TValue, ParametricDim * ParametricDim> fullDerivative{};
    _transformDerivative.evaluate(in, fullDerivative, buffer);
    for (unsigned iColumn = 0; iColumn < ParametricDim; ++iColumn)
        std::copy_n(fullDerivative.begin() + iColumn * ParametricDim,
                    PhysicalDim,
                    out.begin() + iColumn * PhysicalDim);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
TValue AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>::
    evaluateDeterminant(ConstSpan in, BufferSpan buffer) const {
    return std::abs(_transformDerivative.evaluateDeterminant(in, buffer));
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbedding<TValue, ParametricDim, PhysicalDim>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    cie::io::BinarySerializer::serialize(rStream, _transform);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
template <class TStream, class TAllocator>
void AffineEmbedding<TValue, ParametricDim, PhysicalDim>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbedding> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transform, allocator);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    cie::io::BinarySerializer::serialize(rStream, _transform);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
template <class TStream, class TAllocator>
void AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbeddingInverse> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transform, allocator);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    cie::io::BinarySerializer::serialize(rStream, _transformDerivative);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
template <class TStream, class TAllocator>
void AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>::deserialize(
    Ref<TStream> rStream,
    Ref<AffineEmbeddingDerivative> rInstance,
    TAllocator allocator,
    tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transformDerivative, allocator);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
void AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>::
    serialize(Ref<cie::io::Traits::SerializerStream> rStream,
              tags::Binary) const {
    cie::io::BinarySerializer::serialize(rStream, _transformDerivative);
}

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
template <class TStream, class TAllocator>
void AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>::
    deserialize(Ref<TStream> rStream,
                Ref<AffineEmbeddingInverseDerivative> rInstance,
                TAllocator allocator,
                tags::Binary) {
    cie::io::BinarySerializer::deserialize(
        rStream, rInstance._transformDerivative, allocator);
}

} // namespace cie::fem::maths
