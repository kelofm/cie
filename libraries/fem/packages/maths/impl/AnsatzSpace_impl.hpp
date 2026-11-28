#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/AnsatzSpace.hpp"
#include "packages/io/inc/GraphML_specializations.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/maths/inc/power.hpp"

// --- STL Includes ---
#include <algorithm>
#include <numeric>

namespace cie::fem::maths {

/// @name Utilities
/// @{

namespace impl {

/// @brief Total number of scalar entries in per-axis function sets.
template <class TSets> std::size_t totalSize(const TSets& rSets) noexcept {
    std::size_t total = 0ul;
    for (const auto& rSet : rSets)
        total += rSet.size();
    return total;
}

/// @brief Largest internal buffer required by any function in the sets.
template <class TSets> std::size_t maxBufferSize(const TSets& rSets) noexcept {
    std::size_t maxSize = 0ul;
    for (const auto& rSet : rSets)
        for (const auto& rFunction : rSet)
            maxSize = std::max(maxSize, static_cast<std::size_t>(rFunction.bufferSize()));
    return maxSize;
}

} // namespace impl

/// @}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceDerivativeView() noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        if constexpr (hasStaticBasis) {
            _ansatzSets[axis] = SetSpan(
                static_cast<const TScalarExpression*>(nullptr),
                SetSize);
            _derivativeSets[axis] = DerivativeSetSpan(
                static_cast<const typename TScalarExpression::Derivative*>(
                    nullptr),
                SetSize);
        } else {
            _ansatzSets[axis] = SetSpan{};
            _derivativeSets[axis] = DerivativeSetSpan{};
        }
    }
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceDerivativeView(
        std::span<const TScalarExpression, SetSize> ansatzSet,
        std::span<const typename TScalarExpression::Derivative, SetSize>
            derivativeSet) noexcept
    requires(hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis] = ansatzSet;
        _derivativeSets[axis] = derivativeSet;
    }
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceDerivativeView(
        std::span<const TScalarExpression> ansatzSet,
        std::span<const typename TScalarExpression::Derivative> derivativeSet)
    requires(!hasStaticBasis) {
    assert(derivativeSet.size() == ansatzSet.size());
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis] = ansatzSet;
        _derivativeSets[axis] = derivativeSet;
    }
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceDerivativeView(
        std::array<SetSpan, Dim> ansatzSets,
        std::array<DerivativeSetSpan, Dim> derivativeSets)
    requires(!hasStaticBasis)
    : _ansatzSets(ansatzSets)
    , _derivativeSets(derivativeSets) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        assert(_derivativeSets[axis].size() == _ansatzSets[axis].size());
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceDerivativeView(
        std::array<SetSpan, Dim> ansatzSets,
        std::array<DerivativeSetSpan, Dim> derivativeSets) noexcept
    requires(hasStaticBasis)
    : _ansatzSets(ansatzSets)
    , _derivativeSets(derivativeSets) {}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    BasisMaskStorage<Dim> fullMask(this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const Context> rContext) const {
    InContext inContext{rContext};
    return this->evaluate(in, out, buffer, inContext);
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    Ref<const Context> rContext = rInContext.front();

    // Santity checks.
    assert(in.size() == Dim);
    assert(out.size() == this->size(rContext));
    assert(this->bufferSize(rContext) <= buffer.size());

    // Declare required buffers that will be filled
    // depending on whether the ansatz set is dynamically sized.
    Span ansatzBuffer, derivativeBuffer;
    BufferSpan nestedBuffer;

    constexpr std::size_t staticValueCount = Dim * SetSize;
    constexpr std::size_t staticNestedBufferSize = std::max<std::size_t>(
        StaticExpressionSize<TScalarExpression>::bufferSize(),
        StaticExpressionSize<
            typename TScalarExpression::Derivative>::bufferSize());
    [[maybe_unused]] std::array<typename TScalarExpression::Value,
                                staticValueCount> ansatzBufferArray,
        derivativeBufferArray;
    [[maybe_unused]] std::array<typename BufferSpan::value_type,
                                staticNestedBufferSize> nestedBufferArray;

    // Set the required buffers.
    std::size_t valueCount = 0ul;
    std::size_t derivativeCount = 0ul;
    if constexpr (hasStaticBasis) {
        ansatzBuffer = ansatzBufferArray;
        derivativeBuffer = derivativeBufferArray;
        nestedBuffer = nestedBufferArray;
        valueCount = staticValueCount;
        derivativeCount = staticValueCount;
    } else {
        valueCount = impl::totalSize(_ansatzSets);
        derivativeCount = impl::totalSize(_derivativeSets);
        ansatzBuffer = Span(buffer.data(), valueCount);
        derivativeBuffer = Span(buffer.data() + valueCount, derivativeCount);
        nestedBuffer = BufferSpan(
            buffer.data() + valueCount + derivativeCount,
            buffer.data() + buffer.size());
    }

    // Precompute the offset of every axis's function block.
    std::array<std::size_t, Dim> valueOffsets, derivativeOffsets;
    {
        std::size_t offset = 0ul;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            valueOffsets[axis] = offset;
            offset += _ansatzSets[axis].size();
        }

        offset = 0ul;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            derivativeOffsets[axis] = offset;
            offset += _derivativeSets[axis].size();
        }
    }

    // Fill the value and derivative buffers.
    {
        Ptr<Value> pValue = ansatzBuffer.data();
        Ptr<Value> pDerivative = derivativeBuffer.data();

        for (unsigned axis = 0u; axis < Dim; ++axis) {
            ConstSpan scalarIn{in.data() + axis, 1};
            for (const auto& rScalarExpression : _ansatzSets[axis]) {
                rScalarExpression.evaluate(
                    scalarIn,
                    {pValue, 1},
                    {nestedBuffer.data(), rScalarExpression.size()});
                ++pValue;
            } // for rScalarExpression in ansatzSet
            for (const auto& rScalarExpression : _derivativeSets[axis]) {
                rScalarExpression.evaluate(
                    scalarIn,
                    {pDerivative, 1},
                    {nestedBuffer.data(), rScalarExpression.size()});
                ++pDerivative;
            } // for rScalarExpression in derivativeSet
        } // for axis
    } // fill the value and derivative buffers

    // Compute the modified outer product.
    auto itOut = out.data();
    for (unsigned iDerivative = 0u; iDerivative < Dim; ++iDerivative) {
        rContext.forEachActive([&](typename Context::Value,
                                   Ref<const typename Context::Shape> rIndex) {
            *itOut = static_cast<Value>(1);
            for (unsigned axis = 0u; axis < Dim; ++axis) {
                if (axis == iDerivative)
                    *itOut *= derivativeBuffer[derivativeOffsets[axis]
                                               + rIndex[axis]];
                else
                    *itOut *= ansatzBuffer[valueOffsets[axis] + rIndex[axis]];
            } // for axis
            ++itOut;
        });
    } // for iDerivative in range(Dim)
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::size()
    const noexcept
    requires(!hasStaticBasis)
{
    unsigned size = Dim;
    for (const auto& rSet : _ansatzSets)
        size *= static_cast<unsigned>(rSet.size());
    return size;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned
AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::bufferSize()
    const noexcept
    requires(!hasStaticBasis)
{
    return static_cast<unsigned>(
        impl::totalSize(_ansatzSets)
        + impl::totalSize(_derivativeSets)
        + std::max(impl::maxBufferSize(_ansatzSets),
                   impl::maxBufferSize(_derivativeSets)));
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::size(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return static_cast<unsigned>(rInContext.front().count()) * Dim;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::bufferSize(
    Ref<const InContext>) const noexcept
    requires(!hasStaticBasis)
{
    return this->bufferSize();
}

template <class TSE, unsigned D, std::size_t SS>
std::array<typename AnsatzSpaceDerivativeView<TSE, D, SS>::Context::Value, D>
AnsatzSpaceDerivativeView<TSE, D, SS>::contextBounds() const noexcept
    requires(!hasStaticBasis)
{
    std::array<typename Context::Value, D> out;
    for (unsigned axis = 0u; axis < D; ++axis)
        out[axis] = static_cast<typename Context::Value>(
            _ansatzSets[axis].size());
    return out;
}

template <class TSE, unsigned D, std::size_t SS>
typename AnsatzSpaceDerivativeView<TSE, D, SS>::OutContext
AnsatzSpaceDerivativeView<TSE, D, SS>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena) const
    requires(!hasStaticBasis)
{
    return appendActiveAxis<D>(rInContext.front(), D, rArena);
}

/// @}
/// @name Static Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr unsigned
AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::size() noexcept
    requires(hasStaticBasis)
{
    return intPow(SetSize, Dim) * Dim;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::
    bufferSize() noexcept
    requires(hasStaticBasis)
{
    return std::max<unsigned>(TScalarExpression::bufferSize(),
                              TScalarExpression::Derivative::bufferSize());
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::size(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return static_cast<unsigned>(rInContext.front().count()) * Dim;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::bufferSize(
    Ref<const InContext>) noexcept
    requires(hasStaticBasis)
{
    return AnsatzSpaceDerivativeView::bufferSize();
}

template <class TSE, unsigned D, std::size_t SS>
constexpr std::
    array<typename AnsatzSpaceDerivativeView<TSE, D, SS>::Context::Value, D>
    AnsatzSpaceDerivativeView<TSE, D, SS>::contextBounds() noexcept
    requires(hasStaticBasis)
{
    std::array<typename Context::Value, D> out;
    std::fill(out.begin(), out.end(), static_cast<typename Context::Value>(SS));
    return out;
}

template <class TSE, unsigned D, std::size_t SS>
typename AnsatzSpaceDerivativeView<TSE, D, SS>::OutContext
AnsatzSpaceDerivativeView<TSE, D, SS>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena)
    requires(hasStaticBasis)
{
    return appendActiveAxis<D>(rInContext.front(), D, rArena);
}

/// @}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const TScalarExpression> constexpr AnsatzSpaceDerivativeView<
    TScalarExpression,
    Dim,
    SetSize>::ansatzSet() const noexcept {
    return _ansatzSets.front();
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const TScalarExpression> constexpr AnsatzSpaceDerivativeView<
    TScalarExpression,
    Dim,
    SetSize>::ansatzSet(unsigned axis) const noexcept {
    return _ansatzSets[axis];
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const typename TScalarExpression::
              Derivative> constexpr AnsatzSpaceDerivativeView<TScalarExpression,
                                                              Dim,
                                                              SetSize>::
    derivativeSet() const noexcept {
    return _derivativeSets.front();
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const typename TScalarExpression::Derivative> constexpr
    AnsatzSpaceDerivativeView<TScalarExpression, Dim, SetSize>::derivativeSet(
        unsigned axis) const noexcept {
    return _derivativeSets[axis];
}

template <class TE, unsigned D, std::size_t S, class TA>
constexpr AnsatzSpaceDerivative<TE, D, S, TA>::AnsatzSpaceDerivative(
    Ref<const TA>) noexcept
    requires(hasStaticBasis)
{}

template <class TE, unsigned D, std::size_t S, class TA>
AnsatzSpaceDerivative<TE, D, S, TA>::AnsatzSpaceDerivative(
    Ref<const TA> rAllocator) noexcept
    requires(!hasStaticBasis) {
    using DerivativeAllocator =
        typename std::allocator_traits<TA>::template rebind_alloc<
            typename TE::Derivative>;
    for (unsigned axis = 0u; axis < D; ++axis) {
        _ansatzSets[axis] = AnsatzSet(rAllocator);
        _derivativeSets[axis] = DerivativeSet(
            DerivativeAllocator(rAllocator));
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(std::span<const TScalarExpression, SetSize> ansatzSet,
                          Ref<const TAllocator> rAllocator) noexcept
    requires(hasStaticBasis)
    : AnsatzSpaceDerivative(rAllocator) {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        std::copy_n(ansatzSet.data(), SetSize, _ansatzSets[axis].data());
        std::transform(_ansatzSets[axis].begin(),
                       _ansatzSets[axis].end(),
                       _derivativeSets[axis].begin(),
                       [](Ref<const TScalarExpression> rAnsatzFunction) {
                           return rAnsatzFunction.makeDerivative();
                       });
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(AnsatzSpaceDerivative&& rRhs) noexcept
    requires(!hasStaticBasis)
    : _ansatzSets(std::move(rRhs._ansatzSets))
    , _derivativeSets(std::move(rRhs._derivativeSets)) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(AnsatzSpaceDerivative&& rRhs) noexcept
    requires(hasStaticBasis)
    : _ansatzSets(rRhs._ansatzSets)
    , _derivativeSets(rRhs._derivativeSets) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(std::span<const TScalarExpression> ansatzSet,
                          Ref<const TAllocator> rAllocator)
    requires(!hasStaticBasis)
    : AnsatzSpaceDerivative(rAllocator) {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis].insert(_ansatzSets[axis].end(),
                                 ansatzSet.begin(),
                                 ansatzSet.end());
        _derivativeSets[axis].resize(ansatzSet.size());
        std::transform(_ansatzSets[axis].begin(),
                       _ansatzSets[axis].end(),
                       _derivativeSets[axis].begin(),
                       [](Ref<const TScalarExpression> rAnsatzFunction) {
                           return rAnsatzFunction.makeDerivative();
                       });
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(std::array<AnsatzSet, Dim>&& rSets,
                          Ref<const TAllocator> rAllocator)
    requires(!hasStaticBasis)
    : _ansatzSets(std::move(rSets))
    , _derivativeSets() {
    using DerivativeAllocator =
        typename std::allocator_traits<TAllocator>::template rebind_alloc<
            typename TScalarExpression::Derivative>;
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _derivativeSets[axis] = DerivativeSet(DerivativeAllocator(rAllocator));
        _derivativeSets[axis].reserve(_ansatzSets[axis].size());
        std::transform(_ansatzSets[axis].begin(),
                       _ansatzSets[axis].end(),
                       std::back_inserter(_derivativeSets[axis]),
                       [](Ref<const TScalarExpression> rAnsatzFunction) {
                           return rAnsatzFunction.makeDerivative();
                       });
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(std::array<AnsatzSet, Dim>&& rSets,
                          Ref<const TAllocator>)
    noexcept
    requires(hasStaticBasis)
    : _ansatzSets(std::move(rSets)) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        std::transform(_ansatzSets[axis].begin(),
                       _ansatzSets[axis].end(),
                       _derivativeSets[axis].begin(),
                       [](Ref<const TScalarExpression> rAnsatzFunction) {
                           return rAnsatzFunction.makeDerivative();
                       });
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(const AnsatzSpaceDerivative& rRhs)
    requires(!hasStaticBasis)
    : _ansatzSets(rRhs._ansatzSets)
    , _derivativeSets(rRhs._derivativeSets) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    AnsatzSpaceDerivative(const AnsatzSpaceDerivative& rRhs) noexcept
    requires(hasStaticBasis)
    : _ansatzSets(rRhs._ansatzSets)
    , _derivativeSets(rRhs._derivativeSets) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    AnsatzSpaceDerivative&& rRhs) noexcept
    requires(!hasStaticBasis)
{
    _ansatzSets = std::move(rRhs._ansatzSets);
    _derivativeSets = std::move(rRhs._derivativeSets);
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    AnsatzSpaceDerivative&& rRhs) noexcept
    requires(hasStaticBasis)
{
    _ansatzSets = rRhs._ansatzSets;
    _derivativeSets = rRhs._derivativeSets;
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    const AnsatzSpaceDerivative& rRhs)
    requires(!hasStaticBasis)
{
    (*this) = AnsatzSpaceDerivative(rRhs);
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    const AnsatzSpaceDerivative& rRhs) noexcept
    requires(hasStaticBasis)
{
    _ansatzSets = rRhs._ansatzSets;
    _derivativeSets = rRhs._derivativeSets;
    return *this;
}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    evaluate(ConstSpan in, Span out, BufferSpan buffer) const {
    return this->makeView().evaluate(in, out, buffer);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    evaluate(ConstSpan in,
             Span out,
             BufferSpan buffer,
             Ref<const Context> rContext) const {
    return this->makeView().evaluate(in, out, buffer, rContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    evaluate(ConstSpan in,
             Span out,
             BufferSpan buffer,
             Ref<const InContext> rInContext) const {
    return this->makeView().evaluate(in, out, buffer, rInContext);
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::size()
    const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().size();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize()
    const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().bufferSize();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::size(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().size(rInContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().bufferSize(rInContext);
}

template <class TSE, unsigned D, std::size_t SS, class TA>
std::array<typename AnsatzSpaceDerivative<TSE, D, SS, TA>::Context::Value, D>
AnsatzSpaceDerivative<TSE, D, SS, TA>::contextBounds() const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().contextBounds();
}

template <class TSE, unsigned D, std::size_t SS, class TA>
typename AnsatzSpaceDerivative<TSE, D, SS, TA>::OutContext
AnsatzSpaceDerivative<TSE, D, SS, TA>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena) const
    requires(!hasStaticBasis)
{
    return this->makeView().outContext(rInContext, rArena);
}

/// @}
/// @name Static Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    size() noexcept
    requires(hasStaticBasis)
{
    return View::size();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    bufferSize() noexcept
    requires(hasStaticBasis)
{
    return View::bufferSize();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::size(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return View::size(rInContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return View::bufferSize(rInContext);
}

template <class TSE, unsigned D, std::size_t SS, class TA>
constexpr std::
    array<typename AnsatzSpaceDerivative<TSE, D, SS, TA>::Context::Value, D>
    AnsatzSpaceDerivative<TSE, D, SS, TA>::contextBounds() noexcept
    requires(hasStaticBasis)
{
    return View::contextBounds();
}

template <class TSE, unsigned D, std::size_t SS, class TA>
typename AnsatzSpaceDerivative<TSE, D, SS, TA>::OutContext
AnsatzSpaceDerivative<TSE, D, SS, TA>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena)
    requires(hasStaticBasis)
{
    return View::outContext(rInContext, rArena);
}

/// @}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet()
    const noexcept
    requires(!hasStaticBasis)
{
    return {_ansatzSets.front().data(), _ansatzSets.front().size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet(
    unsigned axis) const noexcept
    requires(!hasStaticBasis)
{
    return {_ansatzSets[axis].data(), _ansatzSets[axis].size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const typename TScalarExpression::Derivative>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    derivativeSet() const noexcept
    requires(!hasStaticBasis)
{
    return {_derivativeSets.front().data(), _derivativeSets.front().size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const typename TScalarExpression::Derivative>
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    derivativeSet(unsigned axis) const noexcept
    requires(!hasStaticBasis)
{
    return {_derivativeSets[axis].data(), _derivativeSets[axis].size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression, SetSize> constexpr AnsatzSpaceDerivative<
    TScalarExpression,
    Dim,
    SetSize,
    TAllocator>::ansatzSet() const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(
        _ansatzSets.front().data(),
        _ansatzSets.front().size());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression, SetSize> constexpr AnsatzSpaceDerivative<
    TScalarExpression,
    Dim,
    SetSize,
    TAllocator>::ansatzSet(unsigned axis) const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(
        _ansatzSets[axis].data(),
        _ansatzSets[axis].size());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const typename TScalarExpression::Derivative,
          SetSize> constexpr AnsatzSpaceDerivative<TScalarExpression,
                                                   Dim,
                                                   SetSize,
                                                   TAllocator>::derivativeSet()
    const noexcept
    requires(hasStaticBasis)
{
    return std::span<const typename TScalarExpression::Derivative, SetSize>(
        _derivativeSets.front().data(),
        _derivativeSets.front().size());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const typename TScalarExpression::Derivative,
          SetSize> constexpr AnsatzSpaceDerivative<TScalarExpression,
                                                   Dim,
                                                   SetSize,
                                                   TAllocator>::
    derivativeSet(unsigned axis) const noexcept
    requires(hasStaticBasis)
{
    return std::span<const typename TScalarExpression::Derivative, SetSize>(
        _derivativeSets[axis].data(),
        _derivativeSets[axis].size());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
typename AnsatzSpaceDerivative<TScalarExpression,
                               Dim,
                               SetSize,
                               TAllocator>::View
AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::makeView()
    const noexcept
    requires(!hasStaticBasis)
{
    std::array<typename View::SetSpan, Dim> ansatzSets;
    std::array<typename View::DerivativeSetSpan, Dim> derivativeSets;
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        ansatzSets[axis] = _ansatzSets[axis];
        derivativeSets[axis] = _derivativeSets[axis];
    }
    return View(ansatzSets, derivativeSets);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
typename AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    View constexpr AnsatzSpaceDerivative<TScalarExpression,
                                         Dim,
                                         SetSize,
                                         TAllocator>::makeView() const noexcept
    requires(hasStaticBasis)
{
    std::array<typename View::SetSpan, Dim> ansatzSets;
    std::array<typename View::DerivativeSetSpan, Dim> derivativeSets;
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        ansatzSets[axis] = _ansatzSets[axis];
        derivativeSets[axis] = _derivativeSets[axis];
    }
    return View(ansatzSets, derivativeSets);
}

/// @name Serialization
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    serialize(Ref<cie::io::Traits::SerializerStream> rStream,
              tags::Binary) const {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        if constexpr (!hasStaticBasis)
            cie::io::BinarySerializer::serialize<std::size_t>(
                rStream,
                _ansatzSets[axis].size());
        cie::io::BinarySerializer::serialize(rStream,
                                             _ansatzSets[axis].data(),
                                             _ansatzSets[axis].size());
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
template <class TStream>
void AnsatzSpaceDerivative<TScalarExpression, Dim, SetSize, TAllocator>::
    deserialize(Ref<TStream> rStream,
                Ref<AnsatzSpaceDerivative> rInstance,
                TAllocator allocator,
                tags::Binary) {
    rInstance = AnsatzSpaceDerivative(allocator);
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        std::size_t setSize = SetSize;
        if constexpr (!hasStaticBasis) {
            cie::io::BinarySerializer::deserialize(rStream,
                                                   setSize,
                                                   allocator);
            rInstance._ansatzSets[axis].resize(setSize);
            rInstance._derivativeSets[axis].resize(setSize);
        }
        cie::io::BinarySerializer::deserialize(
            rStream,
            rInstance._ansatzSets[axis].data(),
            rInstance._ansatzSets[axis].size(),
            allocator);
        for (std::size_t iBasis = 0ul;
             iBasis < rInstance._ansatzSets[axis].size();
             ++iBasis)
            rInstance._derivativeSets[axis][iBasis] =
                rInstance._ansatzSets[axis][iBasis].makeDerivative();
    }
}

/// @}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceView<TScalarExpression, Dim, SetSize>::
    AnsatzSpaceView() noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        if constexpr (hasStaticBasis)
            _sets[axis] = SetSpan(
                static_cast<const TScalarExpression*>(nullptr),
                SetSize);
        else
            _sets[axis] = SetSpan{};
    }
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceView<TScalarExpression, Dim, SetSize>::AnsatzSpaceView(
    std::span<const TScalarExpression> ansatzSet) noexcept
    requires(!hasStaticBasis)
{
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = ansatzSet;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceView<TScalarExpression, Dim, SetSize>::AnsatzSpaceView(
    std::span<const TScalarExpression, SetSize> ansatzSet) noexcept
    requires(hasStaticBasis)
{
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = ansatzSet;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceView<TScalarExpression, Dim, SetSize>::AnsatzSpaceView(
    std::array<SetSpan, Dim> ansatzSets) noexcept
    requires(!hasStaticBasis)
    : _sets(ansatzSets) {}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr AnsatzSpaceView<TScalarExpression, Dim, SetSize>::AnsatzSpaceView(
    std::array<SetSpan, Dim> ansatzSets) noexcept
    requires(hasStaticBasis)
    : _sets(ansatzSets) {}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    BasisMaskStorage<Dim> fullMask(this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const Context> rContext) const {
    // Sanity checks
    assert(in.size() == Dim);
    assert(out.size() == this->size(rContext));
    assert(this->bufferSize(rContext) <= buffer.size());

    // Declare required buffers that will be filled
    // depending on whether the ansatz set is dynamically sized.
    Span ansatzBuffer;
    BufferSpan nestedBuffer;

    constexpr std::size_t staticValueCount = Dim * SetSize;
    constexpr std::size_t staticNestedBufferSize =
        StaticExpressionSize<TScalarExpression>::bufferSize();
    [[maybe_unused]] std::array<typename TScalarExpression::Value,
                                staticValueCount> ansatzBufferArray;
    [[maybe_unused]] std::array<typename BufferSpan::value_type,
                                staticNestedBufferSize> nestedBufferArray;

    // Set the required buffers.
    if constexpr (hasStaticBasis) {
        ansatzBuffer = ansatzBufferArray;
        nestedBuffer = nestedBufferArray;
    } else {
        const std::size_t valueCount = impl::totalSize(_sets);
        ansatzBuffer = Span(buffer.data(), valueCount);
        nestedBuffer = BufferSpan(
            buffer.data() + valueCount,
            buffer.data() + buffer.size());
    }

    // Precompute the offset of every axis's function block.
    std::array<std::size_t, Dim> offsets;
    {
        std::size_t offset = 0ul;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            offsets[axis] = offset;
            offset += _sets[axis].size();
        }
    }

    // Fill the value buffer.
    auto pValue = ansatzBuffer.data();
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        for (Ref<const TScalarExpression> rScalarExpression : _sets[axis]) {
            rScalarExpression.evaluate(
                {in.data() + axis, 1}, {pValue++, 1}, nestedBuffer);
        } // for rScalarExpression in _sets[axis]
    } // for axis

    auto itOut = out.data();
    rContext.forEachActive([&](typename Context::Value,
                               Ref<const typename Context::Shape> rIndex) {
        // Compute product of bases
        *itOut = static_cast<Value>(1);
        for (unsigned axis = 0u; axis < Dim; ++axis)
            *itOut *= ansatzBuffer[offsets[axis] + rIndex[axis]];
        ++itOut;
    });
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
void AnsatzSpaceView<TScalarExpression, Dim, SetSize>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    return this->evaluate(in, out, buffer, rInContext.front());
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceView<TScalarExpression, Dim, SetSize>::size() const noexcept
    requires(!hasStaticBasis)
{
    unsigned size = 1u;
    for (const auto& rSet : _sets)
        size *= static_cast<unsigned>(rSet.size());
    return size;
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::bufferSize() const noexcept
    requires(!hasStaticBasis)
{
    return static_cast<unsigned>(impl::totalSize(_sets)
                                 + impl::maxBufferSize(_sets));
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceView<TScalarExpression, Dim, SetSize>::size(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return static_cast<unsigned>(rInContext.front().count());
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceView<TScalarExpression, Dim, SetSize>::bufferSize(
    Ref<const InContext>) const noexcept
    requires(!hasStaticBasis)
{
    return this->bufferSize();
}

template <class TSE, unsigned D, std::size_t SS>
std::array<typename AnsatzSpaceView<TSE, D, SS>::Context::Value, D>
AnsatzSpaceView<TSE, D, SS>::contextBounds() const noexcept
    requires(!hasStaticBasis)
{
    std::array<typename Context::Value, D> out;
    for (unsigned axis = 0u; axis < D; ++axis)
        out[axis] = static_cast<typename Context::Value>(
            _sets[axis].size());
    return out;
}

template <class TSE, unsigned D, std::size_t SS>
typename AnsatzSpaceView<TSE, D, SS>::OutContext
AnsatzSpaceView<TSE, D, SS>::outContext(Ref<const InContext> rInContext,
                                        Ref<BasisMaskArena> rArena) const
    requires(!hasStaticBasis)
{
    const auto& rMask = rInContext.front();
    const auto words = rArena.allocate(rMask.words().size());
    if (!rMask.words().empty())
        std::copy(rMask.words().begin(), rMask.words().end(), words.begin());
    return OutContext(words, rMask.shape(), rMask.offset());
}

/// @}
/// @name Static Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr unsigned
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::size() noexcept
    requires(hasStaticBasis)
{
    return intPow(SetSize, Dim);
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr unsigned
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::bufferSize() noexcept
    requires(hasStaticBasis)
{
    return TScalarExpression::bufferSize();
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceView<TScalarExpression, Dim, SetSize>::size(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return static_cast<unsigned>(rInContext.front().count());
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
unsigned AnsatzSpaceView<TScalarExpression, Dim, SetSize>::bufferSize(
    Ref<const InContext>) noexcept
    requires(hasStaticBasis)
{
    return AnsatzSpaceView::bufferSize();
}

template <class TSE, unsigned D, std::size_t SS>
constexpr std::array<typename AnsatzSpaceView<TSE, D, SS>::Context::Value, D>
AnsatzSpaceView<TSE, D, SS>::contextBounds() noexcept
    requires(hasStaticBasis)
{
    std::array<typename Context::Value, D> out;
    std::fill(out.begin(), out.end(), static_cast<typename Context::Value>(SS));
    return out;
}

template <class TSE, unsigned D, std::size_t SS>
typename AnsatzSpaceView<TSE, D, SS>::OutContext
AnsatzSpaceView<TSE, D, SS>::outContext(Ref<const InContext> rInContext,
                                        Ref<BasisMaskArena> rArena)
    requires(hasStaticBasis)
{
    const auto& rMask = rInContext.front();
    const auto words = rArena.allocate(rMask.words().size());
    if (!rMask.words().empty())
        std::copy(rMask.words().begin(), rMask.words().end(), words.begin());
    return OutContext(words, rMask.shape(), rMask.offset());
}

/// @}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const TScalarExpression>
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::ansatzSet() const noexcept
    requires(!hasStaticBasis)
{
    const auto& rSet = _sets.front();
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
std::span<const TScalarExpression>
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::ansatzSet(unsigned axis)
    const noexcept
    requires(!hasStaticBasis)
{
    const auto& rSet = _sets[axis];
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr std::span<const TScalarExpression, SetSize>
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::ansatzSet() const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(_sets.front().data(),
                                                       SetSize);
}

template <class TScalarExpression, unsigned Dim, std::size_t SetSize>
constexpr std::span<const TScalarExpression, SetSize>
AnsatzSpaceView<TScalarExpression, Dim, SetSize>::ansatzSet(unsigned axis)
    const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(_sets[axis].data(),
                                                       SetSize);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    Ref<const TAllocator>) noexcept
    requires(hasStaticBasis) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    Ref<const TAllocator> rAllocator) noexcept
    requires(!hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(rAllocator);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    AnsatzSet&& rSet)
    requires(!hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(
            rSet.begin(),
            rSet.end(),
            rSet.get_allocator());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    AnsatzSet&& rSet) noexcept
    requires(hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = rSet;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    const AnsatzSet& rSet)
    requires(!hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(
            rSet.begin(),
            rSet.end(),
            rSet.get_allocator());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    const AnsatzSet& rSet) noexcept
    requires(hasStaticBasis) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = rSet;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    std::array<AnsatzSet, Dim>&& rSets)
    requires(!hasStaticBasis)
    : _sets(std::move(rSets)) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    std::array<AnsatzSet, Dim>&& rSets) noexcept
    requires(hasStaticBasis)
    : _sets(std::move(rSets)) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    AnsatzSpace&& rRhs) noexcept
    requires(!hasStaticBasis)
    : _sets(std::move(rRhs._sets)) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    AnsatzSpace&& rRhs) noexcept
    requires(hasStaticBasis)
    : _sets(std::move(rRhs._sets)) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    const AnsatzSpace& rRhs)
    requires(!hasStaticBasis)
    : _sets(rRhs._sets) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::AnsatzSpace(
    const AnsatzSpace& rRhs) noexcept
    requires(hasStaticBasis)
    : _sets(rRhs._sets) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    AnsatzSpace&& rRhs) noexcept
    requires(!hasStaticBasis)
{
    _sets = std::move(rRhs._sets);
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    AnsatzSpace&& rRhs) noexcept
    requires(hasStaticBasis)
{
    _sets = rRhs._sets;
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    const AnsatzSpace& rRhs)
    requires(!hasStaticBasis)
{
    (*this) = AnsatzSpace(rRhs);
    return *this;
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::operator=(
    const AnsatzSpace& rRhs) noexcept
    requires(hasStaticBasis)
{
    _sets = rRhs._sets;
    return *this;
}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    return this->makeView().evaluate(in, out, buffer);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const Context> rContext) const {
    return this->makeView().evaluate(in, out, buffer, rContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    return this->makeView().evaluate(in, out, buffer, rInContext);
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::size() const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().size();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize()
    const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().bufferSize();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::size(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().size(rInContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().bufferSize(rInContext);
}

template <class TSE, unsigned D, std::size_t SS, class TA>
std::array<typename AnsatzSpace<TSE, D, SS, TA>::Context::Value, D>
AnsatzSpace<TSE, D, SS, TA>::contextBounds() const noexcept
    requires(!hasStaticBasis)
{
    return this->makeView().contextBounds();
}

template <class TSE, unsigned D, std::size_t SS, class TA>
typename AnsatzSpace<TSE, D, SS, TA>::OutContext
AnsatzSpace<TSE, D, SS, TA>::outContext(Ref<const InContext> rInContext,
                                        Ref<BasisMaskArena> rArena) const
    requires(!hasStaticBasis)
{
    return this->makeView().outContext(rInContext, rArena);
}

/// @}
/// @name Static Expression Interface
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr unsigned
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::size() noexcept
    requires(hasStaticBasis)
{
    return View::size();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr unsigned
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize() noexcept
    requires(hasStaticBasis)
{
    return View::bufferSize();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::size(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return View::size(rInContext);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) noexcept
    requires(hasStaticBasis)
{
    return View::bufferSize(rInContext);
}

template <class TSE, unsigned D, std::size_t SS, class TA>
constexpr std::array<typename AnsatzSpace<TSE, D, SS, TA>::Context::Value, D>
AnsatzSpace<TSE, D, SS, TA>::contextBounds() noexcept
    requires(hasStaticBasis)
{
    return View::contextBounds();
}

template <class TSE, unsigned D, std::size_t SS, class TA>
typename AnsatzSpace<TSE, D, SS, TA>::OutContext
AnsatzSpace<TSE, D, SS, TA>::outContext(Ref<const InContext> rInContext,
                                        Ref<BasisMaskArena> rArena)
    requires(hasStaticBasis)
{
    return View::outContext(rInContext, rArena);
}

/// @}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
typename AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::Derivative
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::makeDerivative() const
    requires(!hasStaticBasis)
{
    std::array<AnsatzSet, Dim> sets(_sets);
    return Derivative(std::move(sets), _sets.front().get_allocator());
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr typename AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::
    Derivative
    AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::makeDerivative()
        const noexcept
    requires(hasStaticBasis)
{
    std::array<AnsatzSet, Dim> sets(_sets);
    return Derivative(std::move(sets));
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet()
    const noexcept
    requires(!hasStaticBasis)
{
    const auto& rSet = _sets.front();
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
std::span<const TScalarExpression>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet(
    unsigned axis) const noexcept
    requires(!hasStaticBasis)
{
    const auto& rSet = _sets[axis];
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr std::span<const TScalarExpression, SetSize>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet()
    const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(_sets.front().data(),
                                                       SetSize);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr std::span<const TScalarExpression, SetSize>
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::ansatzSet(
    unsigned axis) const noexcept
    requires(hasStaticBasis)
{
    return std::span<const TScalarExpression, SetSize>(_sets[axis].data(),
                                                       SetSize);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
TAllocator
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::get_allocator()
    const noexcept {
    if constexpr (hasStaticBasis)
        return TAllocator();
    else
        return _sets.front().get_allocator();
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
typename AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::View
AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::makeView()
    const noexcept
    requires(!hasStaticBasis)
{
    std::array<typename View::SetSpan, Dim> sets;
    for (unsigned axis = 0u; axis < Dim; ++axis)
        sets[axis] = _sets[axis];
    return View(sets);
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
constexpr
    typename AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::View
    AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::makeView()
        const noexcept
    requires(hasStaticBasis)
{
    std::array<typename View::SetSpan, Dim> sets;
    for (unsigned axis = 0u; axis < Dim; ++axis)
        sets[axis] = _sets[axis];
    return View(sets);
}

/// @name Serialization
/// @{

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        if constexpr (!hasStaticBasis)
            cie::io::BinarySerializer::serialize<std::size_t>(
                rStream,
                _sets[axis].size());
        cie::io::BinarySerializer::serialize(rStream,
                                             _sets[axis].data(),
                                             _sets[axis].size());
    }
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
template <class TStream>
void AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>::deserialize(
    Ref<TStream> rStream,
    Ref<AnsatzSpace> rInstance,
    TAllocator allocator,
    tags::Binary) {
    rInstance = AnsatzSpace(allocator);
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        std::size_t setSize = SetSize;
        if constexpr (!hasStaticBasis) {
            cie::io::BinarySerializer::deserialize(rStream,
                                                   setSize,
                                                   allocator);
            rInstance._sets[axis].resize(setSize);
        }
        cie::io::BinarySerializer::deserialize(
            rStream,
            rInstance._sets[axis].data(),
            rInstance._sets[axis].size(),
            allocator);
    }
}

/// @}

} // namespace cie::fem::maths

namespace cie::fem::io {

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void GraphML::Serializer<
    maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>::
    header(Ref<XMLElement> rElement) {
    CIE_BEGIN_EXCEPTION_TRACING
    GraphML::XMLElement defaultData = rElement.addChild("default");
    CIE_END_EXCEPTION_TRACING
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void GraphML::Serializer<
    maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>::
operator()(
    Ref<XMLElement> rElement,
    Ref<const maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>
        rInstance) {
    CIE_BEGIN_EXCEPTION_TRACING
    using SubSerializer =
        GraphML::Serializer<std::span<const TScalarExpression>>;
    SubSerializer subSerializer;
    GraphML::XMLElement subElement = rElement.addChild("ansatz-space");
    subSerializer(subElement, rInstance.ansatzSet());
    CIE_END_EXCEPTION_TRACING
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>::
    onElementBegin(
        Ptr<void> pThis,
        std::string_view elementName,
        [[maybe_unused]] std::span<GraphML::AttributePair> attributes) {
    CIE_BEGIN_EXCEPTION_TRACING
    using SubDeserializer = GraphML::Deserializer<typename Value::AnsatzSet>;
    Ref<Deserializer> rThis = *static_cast<Ptr<Deserializer>>(pThis);
    Ptr<SubDeserializer> pSubDeserializer =
        SubDeserializer::make(rThis._set, rThis.sax(), elementName);

    rThis.sax().push({pSubDeserializer,
                      SubDeserializer::onElementBegin,
                      SubDeserializer::onText,
                      SubDeserializer::onElementEnd});
    CIE_END_EXCEPTION_TRACING
}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>::
    onText(Ptr<void>, std::string_view) {}

template <class TScalarExpression,
          unsigned Dim,
          std::size_t SetSize,
          class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, SetSize, TAllocator>>::
    onElementEnd(Ptr<void> pThis, std::string_view elementName) {
    CIE_BEGIN_EXCEPTION_TRACING
    Ref<Deserializer> rThis = *static_cast<Ptr<Deserializer>>(pThis);
    rThis.instance() = Value(std::move(rThis._set));
    rThis.template release<Deserializer>(&rThis, elementName);
    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem::io
