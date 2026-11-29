#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Expression.hpp"
#include "packages/io/inc/GraphML.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Serializer.hpp"
#include "packages/maths/inc/BasisMask.hpp"

// --- STL Includes ---
#include <array>

namespace cie::fem::maths {

template <class, unsigned, class> class AnsatzSpace;

template <class, unsigned, class> class AnsatzSpaceDerivative;

/// @ingroup fem
template <class TScalarExpression, unsigned Dim>
class AnsatzSpaceDerivativeView
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    static constexpr unsigned ParametricDimension = Dim;

    using typename ExpressionTraits<typename TScalarExpression::Value>::Value;

    using typename ExpressionTraits<Value>::ConstSpan;

    using typename ExpressionTraits<Value>::Span;

    using typename ExpressionTraits<Value>::BufferSpan;

    using Context = BasisMask<Dim>;

    using InContext = std::array<Context, 1>;

    using OutContext = BasisMask<Dim + 1>;

    using SetSpan = std::span<const TScalarExpression>;

    using DerivativeSetSpan =
        std::span<const typename TScalarExpression::Derivative>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpaceDerivativeView<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim>;

    public:
    constexpr AnsatzSpaceDerivativeView() noexcept;

    AnsatzSpaceDerivativeView(
        std::span<const TScalarExpression> ansatzSet,
        std::span<const typename TScalarExpression::Derivative> derivativeSet);

    AnsatzSpaceDerivativeView(
        std::array<SetSpan, Dim> ansatzSets,
        std::array<DerivativeSetSpan, Dim> derivativeSets);

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept;

    unsigned bufferSize() const noexcept;

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept;

    /// @see @ref SliceableExpression
    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const;

    /// @}

    constexpr std::span<const TScalarExpression> ansatzSet() const noexcept;

    constexpr std::span<const TScalarExpression>
    ansatzSet(unsigned axis) const noexcept;

    constexpr std::span<const typename TScalarExpression::Derivative>
    derivativeSet() const noexcept;

    constexpr std::span<const typename TScalarExpression::Derivative>
    derivativeSet(unsigned axis) const noexcept;

    private:
    template <class, unsigned, class>
    friend class AnsatzSpaceDerivative;

    std::array<SetSpan, Dim> _ansatzSets;

    std::array<DerivativeSetSpan, Dim> _derivativeSets;
}; // class AnsatzSpaceDerivativeView

/// @ingroup fem
template <class TScalarExpression,
          unsigned Dim,
          class TAllocator = std::allocator<TScalarExpression>>
class AnsatzSpaceDerivative
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using View = AnsatzSpaceDerivativeView<TScalarExpression, Dim>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpaceDerivative<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim,
        TOtherAllocator<typename TScalarExpression::
                            template Rebind<TOtherAllocator, TOther>>>;

    static constexpr unsigned ParametricDimension = Dim;

    using typename ExpressionTraits<typename TScalarExpression::Value>::Value;

    using typename ExpressionTraits<Value>::ConstSpan;

    using typename ExpressionTraits<Value>::Span;

    using typename ExpressionTraits<Value>::BufferSpan;

    using Context = typename View::Context;

    using InContext = typename View::InContext;

    using OutContext = typename View::OutContext;

    using AnsatzSet = std::vector<TScalarExpression, TAllocator>;

    using DerivativeSet = std::vector<
        typename TScalarExpression::Derivative,
        typename std::allocator_traits<TAllocator>::template rebind_alloc<
            typename TScalarExpression::Derivative>>;

    AnsatzSpaceDerivative(
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept;

    AnsatzSpaceDerivative(std::span<const TScalarExpression> ansatzSet,
                          Ref<const TAllocator> rAllocator = TAllocator());

    AnsatzSpaceDerivative(std::array<AnsatzSet, Dim>&& rSets,
                          Ref<const TAllocator> rAllocator = TAllocator());

    AnsatzSpaceDerivative(AnsatzSpaceDerivative&&) noexcept;

    AnsatzSpaceDerivative(const AnsatzSpaceDerivative&);

    AnsatzSpaceDerivative& operator=(AnsatzSpaceDerivative&&) noexcept;

    AnsatzSpaceDerivative& operator=(const AnsatzSpaceDerivative&);

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept;

    unsigned bufferSize() const noexcept;

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept;

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const;

    /// @}

    View makeView() const noexcept;

    std::span<const TScalarExpression> ansatzSet() const noexcept;

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept;

    std::span<const typename TScalarExpression::Derivative>
    derivativeSet() const noexcept;

    std::span<const typename TScalarExpression::Derivative>
    derivativeSet(unsigned axis) const noexcept;

    /// @name Serialization
    /// @{

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    /// @tparam TStream Any stream type satisfying
    ///         @ref cie::io::BinaryDeserializerStreamLike "BinaryDeserializerStreamLike"
    ///         (std::istream and cie::io::ByteDeserializer satisfy it, the latter
    ///         being usable in SYCL kernels).
    template <class TStream>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AnsatzSpaceDerivative> rInstance,
                            TAllocator allocator = TAllocator(),
                            tags::Binary tag = {});

    /// @}

    private:
    template <class, unsigned, class> friend class AnsatzSpace;

    std::array<AnsatzSet, Dim> _ansatzSets;

    std::array<DerivativeSet, Dim> _derivativeSets;
}; // class AnsatzSpaceDerivative

/// @brief A set of multidimensional functions constructed from the cartesian product of a set of scalar basis functions.
/// @details Given @f$p+1@f$ univariate scalar functions @f$f_i(x)@f$ and @f$d@f$-dimensional input vector @f$\xi=[\xi_k]@f$,
///          this class is responsible for computing a @f$d@f$-dimensional tensor @f$\left[a_{ij..k}\right]@f$.
///          @f[
///             a_{ij..k} = f_i(\xi_1) f_j (\xi_2) .. f_k(\xi_d) \quad \{i, j, .. k\} \in \{1..p+1\}
///          @f]
/// @ingroup fem
template <class TScalarExpression, unsigned Dim>
class AnsatzSpaceView
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using Base = ExpressionTraits<typename TScalarExpression::Value>;

    static constexpr unsigned ParametricDimension = Dim;

    using typename Base::Value;

    using typename Base::Span;

    using typename Base::ConstSpan;

    using typename Base::BufferSpan;

    using Context = BasisMask<Dim>;

    using InContext = std::array<Context, 1>;

    using OutContext = Context;

    using SetSpan = std::span<const TScalarExpression>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpaceView<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim>;

    constexpr AnsatzSpaceView() noexcept;

    constexpr AnsatzSpaceView(
        std::span<const TScalarExpression> ansatzSet) noexcept;

    constexpr AnsatzSpaceView(std::array<SetSpan, Dim> ansatzSets) noexcept;

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept;

    unsigned bufferSize() const noexcept;

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept;

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const;

    /// @}

    std::span<const TScalarExpression> ansatzSet() const noexcept;

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept;

    private:
    std::array<SetSpan, Dim> _sets;
}; // class AnsatzSpaceView

/// @brief A set of multidimensional functions constructed from the cartesian product of a set of scalar basis functions.
/// @ingroup fem
template <class TScalarExpression,
          unsigned Dim,
          class TAllocator = std::allocator<TScalarExpression>>
class AnsatzSpace : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using Base = ExpressionTraits<typename TScalarExpression::Value>;

    using View = AnsatzSpaceView<TScalarExpression, Dim>;

    static constexpr unsigned ParametricDimension = Dim;

    using typename Base::Value;

    using typename Base::Span;

    using typename Base::ConstSpan;

    using typename Base::BufferSpan;

    using Context = typename View::Context;

    using InContext = typename View::InContext;

    using OutContext = typename View::OutContext;

    using AnsatzSet = std::vector<TScalarExpression, TAllocator>;

    using Derivative =
        AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpace<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim,
        TOtherAllocator<typename TScalarExpression::
                            template Rebind<TOtherAllocator, TOther>>>;

    public:
    AnsatzSpace(Ref<const TAllocator> rAllocator = TAllocator()) noexcept;

    AnsatzSpace(AnsatzSet&& rSet);

    AnsatzSpace(const AnsatzSet& rSet);

    AnsatzSpace(std::array<AnsatzSet, Dim>&& rSets);

    AnsatzSpace(AnsatzSpace&&) noexcept;

    AnsatzSpace(const AnsatzSpace& rRhs);

    AnsatzSpace& operator=(AnsatzSpace&&) noexcept;

    AnsatzSpace& operator=(const AnsatzSpace& rRhs);

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept;

    unsigned bufferSize() const noexcept;

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept;

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const;

    /// @}

    Derivative makeDerivative() const;

    std::span<const TScalarExpression> ansatzSet() const noexcept;

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept;

    /// @brief Allocator used by the per-axis function sets.
    TAllocator get_allocator() const noexcept;

    View makeView() const noexcept;

    /// @name Serialization
    /// @{

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    /// @tparam TStream Any stream type satisfying
    ///         @ref cie::io::BinaryDeserializerStreamLike "BinaryDeserializerStreamLike"
    ///         (std::istream and cie::io::ByteDeserializer satisfy it, the latter
    ///         being usable in SYCL kernels).
    template <class TStream>
    static void deserialize(Ref<TStream> rStream,
                            Ref<AnsatzSpace> rInstance,
                            TAllocator allocator = TAllocator(),
                            tags::Binary tag = {});

    /// @}

    private:
    friend class AnsatzSpaceDerivative<TScalarExpression, Dim>;

    std::array<AnsatzSet, Dim> _sets;
}; // class AnsatzSpace

} // namespace cie::fem::maths

// --- IO --- //

namespace cie::fem::io {

template <class TScalarExpression, unsigned Dimension, class TAllocator>
struct io::GraphML::Serializer<
    maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>> {
    using Value = maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>;

    void header(Ref<XMLElement> rElement);

    void operator()(
        Ref<XMLElement> rElement,
        Ref<const maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>>
            rInstance);
}; // struct GraphML::Serializer<AnsatzSpace>

template <class TScalarExpression, unsigned Dimension, class TAllocator>
struct io::GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>>
    : public io::GraphML::DeserializerBase<
          maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>> {
    using Value = maths::AnsatzSpace<TScalarExpression, Dimension, TAllocator>;

    using io::GraphML::DeserializerBase<Value>::DeserializerBase;

    static void onElementBegin(Ptr<void> pThis,
                               std::string_view elementName,
                               std::span<GraphML::AttributePair> attributes);

    static void onText(Ptr<void> pThis, std::string_view data);

    static void onElementEnd(Ptr<void> pThis, std::string_view elementName);

    private:
    typename Value::AnsatzSet _set;
}; // struct GraphML::Deserializer<AnsatzSpace>

} // namespace cie::fem::io

#include "packages/maths/impl/AnsatzSpace_impl.hpp"
