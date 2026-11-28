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

template <class, unsigned, std::size_t, class> class AnsatzSpace;

template <class, unsigned, std::size_t, class> class AnsatzSpaceDerivative;

/// @ingroup fem
template <class TScalarExpression, unsigned Dim, std::size_t SetSize = 0ul>
class AnsatzSpaceDerivativeView
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    constexpr static inline bool hasStaticBasis =
        (SetSize != 0ul) && StaticExpression<TScalarExpression> &&
        StaticExpression<typename TScalarExpression::Derivative>;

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
        Dim,
        SetSize>;

    public:
    constexpr AnsatzSpaceDerivativeView() noexcept;

    constexpr AnsatzSpaceDerivativeView(
        std::span<const TScalarExpression, SetSize> ansatzSet,
        std::span<const typename TScalarExpression::Derivative, SetSize>
            derivativeSet) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivativeView(
        std::span<const TScalarExpression> ansatzSet,
        std::span<const typename TScalarExpression::Derivative> derivativeSet)
        requires(!hasStaticBasis);

    AnsatzSpaceDerivativeView(
        std::array<SetSpan, Dim> ansatzSets,
        std::array<DerivativeSetSpan, Dim> derivativeSets)
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivativeView(
        std::array<SetSpan, Dim> ansatzSets,
        std::array<DerivativeSetSpan, Dim> derivativeSets) noexcept
        requires(hasStaticBasis);

    /// @name Common Expression Interface
    /// @{

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    /// @see @ref SliceableExpression
    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const Context> rContext) const;

    /// @}
    /// @name Runtime Expression Interface
    /// @{

    unsigned size() const noexcept
        requires(!hasStaticBasis);

    unsigned bufferSize() const noexcept
        requires(!hasStaticBasis);

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned size(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned bufferSize(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept
        requires(!hasStaticBasis);

    /// @see @ref SliceableExpression
    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const
        requires(!hasStaticBasis);

    /// @}
    /// @name Static Expression Interface
    /// @{

    static constexpr unsigned size() noexcept
        requires(hasStaticBasis);

    static constexpr unsigned bufferSize() noexcept
        requires(hasStaticBasis);

    /// @see @ref SliceableExpression
    static unsigned size(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned size(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static unsigned bufferSize(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned bufferSize(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static constexpr std::array<typename Context::Value, Dim>
    contextBounds() noexcept
        requires(hasStaticBasis);

    /// @see @ref SliceableExpression
    static OutContext outContext(Ref<const InContext> rInContext,
                                 Ref<BasisMaskArena> rArena)
        requires(hasStaticBasis);

    /// @}

    constexpr std::span<const TScalarExpression> ansatzSet() const noexcept;

    constexpr std::span<const TScalarExpression>
    ansatzSet(unsigned axis) const noexcept;

    constexpr std::span<const typename TScalarExpression::Derivative>
    derivativeSet() const noexcept;

    constexpr std::span<const typename TScalarExpression::Derivative>
    derivativeSet(unsigned axis) const noexcept;

    private:
    template <class, unsigned, std::size_t, class>
    friend class AnsatzSpaceDerivative;

    std::array<SetSpan, Dim> _ansatzSets;

    std::array<DerivativeSetSpan, Dim> _derivativeSets;
}; // class AnsatzSpaceDerivativeView

/// @ingroup fem
template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize = 0ul,
          class TAllocator = std::allocator<TScalarExpression>>
class AnsatzSpaceDerivative
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using View = AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpaceDerivative<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim,
        SetSize,
        TOtherAllocator<typename TScalarExpression::
                            template Rebind<TOtherAllocator, TOther>>>;

    static inline constexpr bool hasStaticBasis = View::hasStaticBasis;

    static constexpr unsigned ParametricDimension = Dim;

    using typename ExpressionTraits<typename TScalarExpression::Value>::Value;

    using typename ExpressionTraits<Value>::ConstSpan;

    using typename ExpressionTraits<Value>::Span;

    using typename ExpressionTraits<Value>::BufferSpan;

    using Context = typename View::Context;

    using InContext = typename View::InContext;

    using OutContext = typename View::OutContext;

    using AnsatzSet = std::conditional_t<
        hasStaticBasis,
        std::array<TScalarExpression, SetSize>,
        std::vector<TScalarExpression, TAllocator>>;

    using DerivativeSet = std::conditional_t<
        hasStaticBasis,
        std::array<typename TScalarExpression::Derivative, SetSize>,
        std::vector<
            typename TScalarExpression::Derivative,
            typename std::allocator_traits<TAllocator>::template rebind_alloc<
                typename TScalarExpression::Derivative>>>;

    constexpr AnsatzSpaceDerivative(
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative(
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(!hasStaticBasis);

    AnsatzSpaceDerivative(std::span<const TScalarExpression> ansatzSet,
                          Ref<const TAllocator> rAllocator = TAllocator())
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative(
        std::span<const TScalarExpression, SetSize> ansatzSet,
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative(std::array<AnsatzSet, Dim>&& rSets,
                          Ref<const TAllocator> rAllocator = TAllocator())
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative(
        std::array<AnsatzSet, Dim>&& rSets,
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative(AnsatzSpaceDerivative&&) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative(AnsatzSpaceDerivative&&) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative(const AnsatzSpaceDerivative&)
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative(const AnsatzSpaceDerivative&) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative& operator=(AnsatzSpaceDerivative&&) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative& operator=(AnsatzSpaceDerivative&&) noexcept
        requires(hasStaticBasis);

    AnsatzSpaceDerivative& operator=(const AnsatzSpaceDerivative&)
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceDerivative&
    operator=(const AnsatzSpaceDerivative&) noexcept
        requires(hasStaticBasis);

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
        requires(!hasStaticBasis);

    unsigned bufferSize() const noexcept
        requires(!hasStaticBasis);

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned size(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned bufferSize(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept
        requires(!hasStaticBasis);

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const
        requires(!hasStaticBasis);

    /// @}
    /// @name Static Expression Interface
    /// @{

    constexpr static unsigned size() noexcept
        requires(hasStaticBasis);

    constexpr static unsigned bufferSize() noexcept
        requires(hasStaticBasis);

    /// @see @ref SliceableExpression
    static unsigned size(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned size(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static unsigned bufferSize(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned bufferSize(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static constexpr std::array<typename Context::Value, Dim>
    contextBounds() noexcept
        requires(hasStaticBasis);

    static OutContext outContext(Ref<const InContext> rInContext,
                                 Ref<BasisMaskArena> rArena)
        requires(hasStaticBasis);

    /// @}

    View makeView() const noexcept
        requires(!hasStaticBasis);

    constexpr View makeView() const noexcept
        requires(hasStaticBasis);

    std::span<const TScalarExpression> ansatzSet() const noexcept
        requires(!hasStaticBasis);

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept
        requires(!hasStaticBasis);

    std::span<const typename TScalarExpression::Derivative>
    derivativeSet() const noexcept
        requires(!hasStaticBasis);

    std::span<const typename TScalarExpression::Derivative>
    derivativeSet(unsigned axis) const noexcept
        requires(!hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet() const noexcept
        requires(hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet(unsigned axis) const noexcept
        requires(hasStaticBasis);

    constexpr std::span<const typename TScalarExpression::Derivative, SetSize>
    derivativeSet() const noexcept
        requires(hasStaticBasis);

    constexpr std::span<const typename TScalarExpression::Derivative, SetSize>
    derivativeSet(unsigned axis) const noexcept
        requires(hasStaticBasis);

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
    template <class, unsigned, std::size_t, class> friend class AnsatzSpace;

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
template <class TScalarExpression, unsigned Dim, std::size_t SetSize = 0ul>
class AnsatzSpaceView
    : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using Base = ExpressionTraits<typename TScalarExpression::Value>;

    constexpr static inline bool hasStaticBasis =
        (SetSize != 0ul) && StaticExpression<TScalarExpression>;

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
        Dim,
        SetSize>;

    constexpr AnsatzSpaceView() noexcept;

    constexpr AnsatzSpaceView(
        std::span<const TScalarExpression> ansatzSet) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceView(
        std::span<const TScalarExpression, SetSize> ansatzSet) noexcept
        requires(hasStaticBasis);

    constexpr AnsatzSpaceView(std::array<SetSpan, Dim> ansatzSets) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpaceView(std::array<SetSpan, Dim> ansatzSets) noexcept
        requires(hasStaticBasis);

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
        requires(!hasStaticBasis);

    unsigned bufferSize() const noexcept
        requires(!hasStaticBasis);

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned size(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned bufferSize(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept
        requires(!hasStaticBasis);

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const
        requires(!hasStaticBasis);

    /// @}
    /// @name Static Expression Interface
    /// @{

    static constexpr unsigned size() noexcept
        requires(hasStaticBasis);

    static constexpr unsigned bufferSize() noexcept
        requires(hasStaticBasis);

    /// @see @ref SliceableExpression
    static unsigned size(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned size(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static unsigned bufferSize(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned bufferSize(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static constexpr std::array<typename Context::Value, Dim>
    contextBounds() noexcept
        requires(hasStaticBasis);

    static OutContext outContext(Ref<const InContext> rInContext,
                                 Ref<BasisMaskArena> rArena)
        requires(hasStaticBasis);

    /// @}

    std::span<const TScalarExpression> ansatzSet() const noexcept
        requires(!hasStaticBasis);

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept
        requires(!hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet() const noexcept
        requires(hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet(unsigned axis) const noexcept
        requires(hasStaticBasis);

    private:
    std::array<SetSpan, Dim> _sets;
}; // class AnsatzSpaceView

/// @brief A set of multidimensional functions constructed from the cartesian product of a set of scalar basis functions.
/// @ingroup fem
template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize = 0ul,
          class TAllocator = std::allocator<TScalarExpression>>
class AnsatzSpace : public ExpressionTraits<typename TScalarExpression::Value> {
    public:
    using Base = ExpressionTraits<typename TScalarExpression::Value>;

    using View = AnsatzSpaceView<TScalarExpression, Dim, SetSize>;

    static inline constexpr bool hasStaticBasis = View::hasStaticBasis;

    static constexpr unsigned ParametricDimension = Dim;

    using typename Base::Value;

    using typename Base::Span;

    using typename Base::ConstSpan;

    using typename Base::BufferSpan;

    using Context = typename View::Context;

    using InContext = typename View::InContext;

    using OutContext = typename View::OutContext;

    using AnsatzSet =
        std::conditional_t<hasStaticBasis,
                           std::array<TScalarExpression, SetSize>,
                           std::vector<TScalarExpression, TAllocator>>;

    using Derivative =
        AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = AnsatzSpace<
        typename TScalarExpression::template Rebind<TOtherAllocator, TOther>,
        Dim,
        SetSize,
        TOtherAllocator<typename TScalarExpression::
                            template Rebind<TOtherAllocator, TOther>>>;

    public:
    constexpr AnsatzSpace(
        Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(hasStaticBasis);

    AnsatzSpace(Ref<const TAllocator> rAllocator = TAllocator()) noexcept
        requires(!hasStaticBasis);

    AnsatzSpace(AnsatzSet&& rSet)
        requires(!hasStaticBasis);

    constexpr AnsatzSpace(AnsatzSet&& rSet) noexcept
        requires(hasStaticBasis);

    AnsatzSpace(const AnsatzSet& rSet)
        requires(!hasStaticBasis);

    constexpr AnsatzSpace(const AnsatzSet& rSet) noexcept
        requires(hasStaticBasis);

    AnsatzSpace(std::array<AnsatzSet, Dim>&& rSets)
        requires(!hasStaticBasis);

    constexpr AnsatzSpace(std::array<AnsatzSet, Dim>&& rSets) noexcept
        requires(hasStaticBasis);

    AnsatzSpace(AnsatzSpace&&) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpace(AnsatzSpace&&) noexcept
        requires(hasStaticBasis);

    AnsatzSpace(const AnsatzSpace& rRhs)
        requires(!hasStaticBasis);

    constexpr AnsatzSpace(const AnsatzSpace& rRhs) noexcept
        requires(hasStaticBasis);

    AnsatzSpace& operator=(AnsatzSpace&&) noexcept
        requires(!hasStaticBasis);

    constexpr AnsatzSpace& operator=(AnsatzSpace&&) noexcept
        requires(hasStaticBasis);

    AnsatzSpace& operator=(const AnsatzSpace& rRhs)
        requires(!hasStaticBasis);

    constexpr AnsatzSpace& operator=(const AnsatzSpace& rRhs) noexcept
        requires(hasStaticBasis);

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
        requires(!hasStaticBasis);

    unsigned bufferSize() const noexcept
        requires(!hasStaticBasis);

    /// @see @ref SliceableExpression
    unsigned size(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned size(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept
        requires(!hasStaticBasis);

    unsigned bufferSize(Ref<const Context> rContext) const noexcept
        requires(!hasStaticBasis)
    {
        return this->bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    std::array<typename Context::Value, Dim> contextBounds() const noexcept
        requires(!hasStaticBasis);

    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<BasisMaskArena> rArena) const
        requires(!hasStaticBasis);

    /// @}
    /// @name Static Expression Interface
    /// @{

    constexpr static unsigned size() noexcept
        requires(hasStaticBasis);

    constexpr static unsigned bufferSize() noexcept
        requires(hasStaticBasis);

    /// @see @ref SliceableExpression
    static unsigned size(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned size(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return size(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static unsigned bufferSize(Ref<const InContext> rInContext) noexcept
        requires(hasStaticBasis);

    static unsigned bufferSize(Ref<const Context> rContext) noexcept
        requires(hasStaticBasis)
    {
        return bufferSize(InContext{rContext});
    }

    /// @see @ref SliceableExpression
    static constexpr std::array<typename Context::Value, Dim>
    contextBounds() noexcept
        requires(hasStaticBasis);

    static OutContext outContext(Ref<const InContext> rInContext,
                                 Ref<BasisMaskArena> rArena)
        requires(hasStaticBasis);

    /// @}

    Derivative makeDerivative() const
        requires(!hasStaticBasis);

    constexpr Derivative makeDerivative() const noexcept
        requires(hasStaticBasis);

    std::span<const TScalarExpression> ansatzSet() const noexcept
        requires(!hasStaticBasis);

    std::span<const TScalarExpression> ansatzSet(unsigned axis) const noexcept
        requires(!hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet() const noexcept
        requires(hasStaticBasis);

    constexpr std::span<const TScalarExpression, SetSize>
    ansatzSet(unsigned axis) const noexcept
        requires(hasStaticBasis);

    /// @brief Allocator used by the per-axis function sets.
    TAllocator get_allocator() const noexcept;

    View makeView() const noexcept
        requires(!hasStaticBasis);

    constexpr View makeView() const noexcept
        requires(hasStaticBasis);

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
    friend class AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize>;

    std::array<AnsatzSet, Dim> _sets;
}; // class AnsatzSpace

} // namespace cie::fem::maths

// --- IO --- //

namespace cie::fem::io {

template <class TScalarExpression,
          unsigned Dimension,
          std::size_t SetSize,
          class TAllocator>
struct io::GraphML::Serializer<
    maths::AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>> {
    using Value =
        maths::AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>;

    void header(Ref<XMLElement> rElement);

    void operator()(
        Ref<XMLElement> rElement,
        Ref<const maths::
                AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>>
            rInstance);
}; // struct GraphML::Serializer<AnsatzSpace>

template <class TScalarExpression,
          unsigned Dimension,
          std::size_t SetSize,
          class TAllocator>
struct io::GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>>
    : public io::GraphML::DeserializerBase<
          maths::
              AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>> {
    using Value =
        maths::AnsatzSpace<TScalarExpression, Dimension, SetSize, TAllocator>;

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
