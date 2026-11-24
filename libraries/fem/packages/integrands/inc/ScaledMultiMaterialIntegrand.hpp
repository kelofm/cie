#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Expression.hpp"

// --- STL Includes ---
#include <array>
#include <utility>

namespace cie::fem {

/// @ingroup fem
template <maths::SliceableExpression TIntegrand,
          class TMaterialID,
          int MaterialCount>
class ScaledMultiMaterialIntegrand
    : public maths::ExpressionTraits<typename TIntegrand::Value> {
    public:
    static constexpr unsigned ParametricDimension =
        TIntegrand::ParametricDimension;

    using typename maths::ExpressionTraits<typename TIntegrand::Value>::Value;

    using typename maths::ExpressionTraits<Value>::ConstSpan;

    using typename maths::ExpressionTraits<Value>::Span;

    using typename maths::ExpressionTraits<Value>::BufferSpan;

    using Context = typename TIntegrand::Context;

    using InContext = typename TIntegrand::InContext;

    using OutContext = typename TIntegrand::OutContext;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = ScaledMultiMaterialIntegrand<
        typename TIntegrand::template Rebind<TOtherAllocator, TOther>,
        TMaterialID,
        MaterialCount>;

    ScaledMultiMaterialIntegrand() noexcept = default;

    ScaledMultiMaterialIntegrand(RightRef<TIntegrand> rIntegrand,
                                 std::span<const std::pair<TMaterialID, Value>,
                                           MaterialCount> materialMap);

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const Context> rContext) const;

    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    unsigned bufferSize() const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    /// @see @ref SliceableExpression
    unsigned size(Ref<const Context> rContext) const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    unsigned size(Ref<const InContext> rInContext) const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const Context> rContext) const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, ParametricDimension>
    contextBounds() const noexcept
        requires(!maths::StaticExpression<TIntegrand>);

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<maths::BasisMaskArena> rArena) const
        requires(!maths::StaticExpression<TIntegrand>);

    /// @}
    /// @name Static Expression Interface
    /// @{

    static constexpr unsigned size() noexcept
        requires maths::StaticExpression<TIntegrand>;

    static constexpr unsigned bufferSize() noexcept
        requires maths::StaticExpression<TIntegrand>;

    /// @see @ref SliceableExpression
    static unsigned size(Ref<const Context> rContext) noexcept
        requires maths::StaticExpression<TIntegrand>;

    static unsigned size(Ref<const InContext> rInContext) noexcept
        requires maths::StaticExpression<TIntegrand>;

    /// @see @ref SliceableExpression
    static unsigned bufferSize(Ref<const Context> rContext) noexcept
        requires maths::StaticExpression<TIntegrand>;

    static unsigned bufferSize(Ref<const InContext> rInContext) noexcept
        requires maths::StaticExpression<TIntegrand>;

    /// @see @ref SliceableExpression
    static constexpr std::array<typename Context::Value, ParametricDimension>
    contextBounds() noexcept
        requires(maths::StaticExpression<TIntegrand>);

    static OutContext outContext(Ref<const InContext> rInContext,
                                 Ref<maths::BasisMaskArena> rArena)
        requires maths::StaticExpression<TIntegrand>;

    /// @}
    /// @name Serialization
    /// @{

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    /// @tparam TStream Any stream type satisfying
    ///         @ref cie::io::BinaryDeserializerStreamLike "BinaryDeserializerStreamLike"
    ///         (std::istream and cie::io::ByteDeserializer satisfy it, the latter
    ///         being usable in SYCL kernels).
    /// @tparam TAllocator Allocator used for the dynamically sized components of
    ///         the deserialized integrand (e.g. cie::LinearAllocator for
    ///         device-side deserialization).
    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<ScaledMultiMaterialIntegrand> rInstance,
                            Ref<const TAllocator> rAllocator,
                            tags::Binary tag = {});

    /// @}

    private:
    TIntegrand _integrand;

    std::array<std::pair<TMaterialID, Value>, MaterialCount> _materialMap;
}; // class ScaledMultiMaterialIntegrand

} // namespace cie::fem

#include "packages/integrands/impl/ScaledMultiMaterialIntegrand_impl.hpp"
