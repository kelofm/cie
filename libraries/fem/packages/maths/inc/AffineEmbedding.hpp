#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/typedefs.hpp"
#include "packages/compile_time/packages/parameter_pack/inc/Match.hpp"

// --- FEM Includes ---
#include "packages/utilities/inc/kernel.hpp"
#include "packages/maths/inc/Expression.hpp"
#include "packages/maths/inc/AffineTransform.hpp"

namespace cie::fem::maths {

/// @addtogroup fem
/// @{

template <concepts::Numeric TValue,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class AffineEmbedding;

template <concepts::Numeric TValue,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class AffineEmbeddingInverse;

template <concepts::Numeric TValue,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class AffineEmbeddingDerivative;

template <concepts::Numeric TValue,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class AffineEmbeddingInverseDerivative;

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
class AffineEmbedding : public ExpressionTraits<TValue> {
    static_assert(ParametricDim <= PhysicalDim);

    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbedding)

    template <template <class...> class, class> using Rebind = AffineEmbedding;

    using typename ExpressionTraits<TValue>::Span;
    using typename ExpressionTraits<TValue>::ConstSpan;
    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = ParametricDim;
    static constexpr unsigned PhysicalDimension = PhysicalDim;
    using InPoint = std::array<TValue, ParametricDim>;
    using OutPoint = std::array<TValue, PhysicalDim>;
    using Derivative =
        AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>;
    using Inverse = AffineEmbeddingInverse<TValue, PhysicalDim, ParametricDim>;

    AffineEmbedding() noexcept = default;

    template <class T>
        requires ct::Match<T>::template
    Any<TValue, PhysicalCoordinate<TValue>> explicit AffineEmbedding(
        std::span<const std::array<T, PhysicalDim>, ParametricDim + 1>
            transformed);

    template <class T>
        requires ct::Match<T>::template
    Any<TValue, PhysicalCoordinate<TValue>> explicit AffineEmbedding(
        const std::array<std::array<T, PhysicalDim>, ParametricDim + 1>&
            transformed)
        : AffineEmbedding(
              std::span<const std::array<T, PhysicalDim>, ParametricDim + 1>(
                  transformed)) {}

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;
    static constexpr unsigned size() noexcept { return PhysicalDim; }
    static constexpr unsigned bufferSize() noexcept {
        return AffineTransform<TValue, PhysicalDim>::bufferSize();
    }
    Inverse makeInverse() const;
    Derivative makeDerivative() const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbedding> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbeddingInverse<TValue, PhysicalDim, ParametricDim>;
    friend class AffineEmbeddingDerivative<TValue, ParametricDim, PhysicalDim>;
    explicit AffineEmbedding(
        RightRef<AffineTransform<TValue, PhysicalDim>> rTransform) noexcept;
    AffineTransform<TValue, PhysicalDim> _transform;
};

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
class AffineEmbeddingInverse : public ExpressionTraits<TValue> {
    static_assert(PhysicalDim <= ParametricDim);

    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingInverse)

    template <template <class...> class, class>
    using Rebind = AffineEmbeddingInverse;

    using typename ExpressionTraits<TValue>::Span;
    using typename ExpressionTraits<TValue>::ConstSpan;
    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = ParametricDim;
    static constexpr unsigned PhysicalDimension = PhysicalDim;
    using Inverse = AffineEmbedding<TValue, PhysicalDim, ParametricDim>;
    using Derivative =
        AffineEmbeddingInverseDerivative<TValue, ParametricDim, PhysicalDim>;

    AffineEmbeddingInverse() noexcept = default;
    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;
    static constexpr unsigned size() noexcept { return PhysicalDim; }
    static constexpr unsigned bufferSize() noexcept {
        return AffineTransform<TValue, ParametricDim>::Inverse::bufferSize();
    }
    Inverse makeInverse() const;
    Derivative makeDerivative() const;
    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingInverse> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbedding<TValue, PhysicalDim, ParametricDim>;
    friend class AffineEmbeddingInverseDerivative<TValue,
                                                  ParametricDim,
                                                  PhysicalDim>;
    explicit AffineEmbeddingInverse(
        RightRef<typename AffineTransform<TValue, ParametricDim>::Inverse>
            rTransform) noexcept;
    typename AffineTransform<TValue, ParametricDim>::Inverse _transform;
};

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
class AffineEmbeddingDerivative : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingDerivative)
    template <template <class...> class, class>
    using Rebind = AffineEmbeddingDerivative;
    using typename ExpressionTraits<TValue>::Span;
    using typename ExpressionTraits<TValue>::ConstSpan;
    using typename ExpressionTraits<TValue>::BufferSpan;
    static constexpr unsigned ParametricDimension = ParametricDim;
    static constexpr unsigned PhysicalDimension = PhysicalDim;
    AffineEmbeddingDerivative() noexcept = default;
    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;
    static constexpr unsigned size() noexcept {
        return ParametricDim * PhysicalDim;
    }
    static constexpr unsigned bufferSize() noexcept {
        return AffineTransform<TValue, PhysicalDim>::Derivative::bufferSize();
    }
    TValue evaluateDeterminant(ConstSpan in, BufferSpan buffer) const;
    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;
    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbedding<TValue, ParametricDim, PhysicalDim>;
    explicit AffineEmbeddingDerivative(
        RightRef<typename AffineTransform<TValue, PhysicalDim>::Derivative>
            rDerivative) noexcept;
    typename AffineTransform<TValue, PhysicalDim>::Derivative
        _transformDerivative;
};

template <concepts::Numeric TValue,
          unsigned ParametricDim,
          unsigned PhysicalDim>
class AffineEmbeddingInverseDerivative : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingInverseDerivative)
    template <template <class...> class, class>
    using Rebind = AffineEmbeddingInverseDerivative;
    using typename ExpressionTraits<TValue>::Span;
    using typename ExpressionTraits<TValue>::ConstSpan;
    using typename ExpressionTraits<TValue>::BufferSpan;
    static constexpr unsigned ParametricDimension = ParametricDim;
    static constexpr unsigned PhysicalDimension = PhysicalDim;
    AffineEmbeddingInverseDerivative() noexcept = default;
    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;
    static constexpr unsigned size() noexcept {
        return ParametricDim * PhysicalDim;
    }
    static constexpr unsigned bufferSize() noexcept {
        return AffineTransform<TValue, ParametricDim>::Inverse::Derivative::
            bufferSize();
    }
    TValue evaluateDeterminant(ConstSpan in, BufferSpan buffer) const;
    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;
    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingInverseDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbeddingInverse<TValue, ParametricDim, PhysicalDim>;
    explicit AffineEmbeddingInverseDerivative(
        RightRef<typename AffineTransform<TValue,
                                          ParametricDim>::Inverse::Derivative>
            rDerivative) noexcept;
    typename AffineTransform<TValue, ParametricDim>::Inverse::Derivative
        _transformDerivative;
};

/// @ingroup fem
template <concepts::Numeric TValue>
class AffineEmbedding<TValue, 1u, 2u> : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbedding)

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AffineEmbedding;

    using typename ExpressionTraits<TValue>::Value;

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = 1u;

    static constexpr unsigned PhysicalDimension = 2u;

    using InPoint = std::array<Value, ParametricDimension>;

    using OutPoint = std::array<TValue, PhysicalDimension>;

    using Derivative = AffineEmbeddingDerivative<TValue,
                                                 ParametricDimension,
                                                 PhysicalDimension>;

    using Inverse =
        AffineEmbeddingInverse<TValue, PhysicalDimension, ParametricDimension>;

    AffineEmbedding() noexcept = default;

    template <class T>
        requires ct::Match<T>::template
    Any<TValue, PhysicalCoordinate<TValue>> AffineEmbedding(
        std::span<const std::array<T, PhysicalDimension>, 2> transformed);

    template <class T>
        requires ct::Match<T>::template
    Any<TValue, PhysicalCoordinate<TValue>>
    AffineEmbedding(Ref<const std::array<std::array<T, PhysicalDimension>, 2>>
                        rTransformed);

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    Inverse makeInverse() const;

    Derivative makeDerivative() const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TAllocator>
    static void deserialize(Ref<cie::io::Traits::DeserializerStream> rStream,
                            Ref<AffineEmbedding> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbedding> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbeddingInverse<TValue, 2u, 1u>;

    AffineEmbedding(RightRef<AffineTransform<TValue, PhysicalDimension>>
                        rTransform) noexcept;

    AffineTransform<TValue, PhysicalDimension> _transform;
}; // class AffineEmbedding

/// @ingroup fem
template <concepts::Numeric TValue>
class AffineEmbeddingDerivative<TValue, 1u, 2u>
    : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingDerivative)

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AffineEmbeddingDerivative;

    using typename ExpressionTraits<TValue>::Value;

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = 1u;

    static constexpr unsigned PhysicalDimension = 2u;

    AffineEmbeddingDerivative() noexcept = default;

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    TValue evaluateDeterminant(ConstSpan in, BufferSpan buffer) const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TAllocator>
    static void deserialize(Ref<cie::io::Traits::DeserializerStream> rStream,
                            Ref<AffineEmbeddingDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbedding<TValue,
                                 ParametricDimension,
                                 PhysicalDimension>;

    AffineEmbeddingDerivative(
        RightRef<
            typename AffineTransform<TValue, PhysicalDimension>::Derivative>
            rTransformDerivative) noexcept;

    typename AffineTransform<TValue, PhysicalDimension>::Derivative
        _transformDerivative;
}; // class AffineEmbeddingDerivative

/// @ingroup fem
template <concepts::Numeric TValue>
class AffineEmbeddingInverse<TValue, 2u, 1u> : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingInverse)

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AffineEmbeddingInverse;

    using typename ExpressionTraits<TValue>::Value;

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = 2u;

    static constexpr unsigned PhysicalDimension = 1u;

    using Inverse =
        AffineEmbedding<TValue, PhysicalDimension, ParametricDimension>;

    using Derivative = AffineEmbeddingInverseDerivative<TValue,
                                                        ParametricDimension,
                                                        PhysicalDimension>;

    AffineEmbeddingInverse() noexcept = default;

    void evaluate(ConstSpan in, Span out, BufferSpan) const;

    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    Inverse makeInverse() const;

    Derivative makeDerivative() const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TAllocator>
    static void deserialize(Ref<cie::io::Traits::DeserializerStream> rStream,
                            Ref<AffineEmbeddingInverse> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingInverse> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbedding<TValue, 1u, 2u>;

    AffineEmbeddingInverse(
        RightRef<typename AffineTransform<TValue, ParametricDimension>::Inverse>
            rTransform) noexcept;

    typename AffineTransform<TValue, ParametricDimension>::Inverse _transform;
}; // class AffineEmbeddingInverse

/// @ingroup fem
template <concepts::Numeric TValue>
class AffineEmbeddingInverseDerivative<TValue, 2u, 1u>
    : public ExpressionTraits<TValue> {
    public:
    CIE_DEFINE_CLASS_POINTERS(AffineEmbeddingInverseDerivative)

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AffineEmbeddingInverseDerivative;

    using typename ExpressionTraits<TValue>::Value;

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    static constexpr unsigned ParametricDimension = 2u;

    static constexpr unsigned PhysicalDimension = 1u;

    AffineEmbeddingInverseDerivative() noexcept = default;

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    TValue evaluateDeterminant(ConstSpan in, BufferSpan buffer) const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TAllocator>
    static void deserialize(Ref<cie::io::Traits::DeserializerStream> rStream,
                            Ref<AffineEmbeddingInverseDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AffineEmbeddingInverseDerivative> rInstance,
                            TAllocator allocator,
                            tags::Binary tag = {});

    private:
    friend class AffineEmbeddingInverse<TValue,
                                        ParametricDimension,
                                        PhysicalDimension>;

    AffineEmbeddingInverseDerivative(
        RightRef<typename AffineTransform<TValue, ParametricDimension>::
                     Inverse::Derivative> rTransformDerivative) noexcept;

    typename AffineTransform<TValue, ParametricDimension>::Inverse::Derivative
        _transformDerivative;
}; // class AffineEmbeddingInverseDerivative

/// @}

} // namespace cie::fem::maths

#include "packages/maths/impl/AffineEmbedding_impl.hpp"
