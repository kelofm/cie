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
            maxSize = std::max(
                maxSize, static_cast<std::size_t>(rFunction.bufferSize()));
    return maxSize;
}

} // namespace impl

/// @}

template <class TScalarExpression, unsigned Dim>
constexpr AnsatzSpaceDerivativeView<TScalarExpression,
                                    Dim>::AnsatzSpaceDerivativeView() noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis] = SetSpan{};
        _derivativeSets[axis] = DerivativeSetSpan{};
    }
}

template <class TScalarExpression, unsigned Dim>
AnsatzSpaceDerivativeView<TScalarExpression, Dim>::AnsatzSpaceDerivativeView(
    std::span<const TScalarExpression> ansatzSet,
    std::span<const typename TScalarExpression::Derivative> derivativeSet) {
    assert(derivativeSet.size() == ansatzSet.size());
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis] = ansatzSet;
        _derivativeSets[axis] = derivativeSet;
    }
}

template <class TScalarExpression, unsigned Dim>
AnsatzSpaceDerivativeView<TScalarExpression, Dim>::AnsatzSpaceDerivativeView(
    std::array<SetSpan, Dim> ansatzSets,
    std::array<DerivativeSetSpan, Dim> derivativeSets)
    : _ansatzSets(ansatzSets)
    , _derivativeSets(derivativeSets) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        assert(_derivativeSets[axis].size() == _ansatzSets[axis].size());
}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim>
void AnsatzSpaceDerivativeView<TScalarExpression, Dim>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    BasisMaskStorage<Dim> fullMask(this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <class TScalarExpression, unsigned Dim>
void AnsatzSpaceDerivativeView<TScalarExpression, Dim>::evaluate(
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

    // Set the required buffers.
    std::size_t valueCount = 0ul;
    std::size_t derivativeCount = 0ul;
    valueCount = impl::totalSize(_ansatzSets);
    derivativeCount = impl::totalSize(_derivativeSets);
    ansatzBuffer = Span(buffer.data(), valueCount);
    derivativeBuffer = Span(buffer.data() + valueCount, derivativeCount);
    nestedBuffer = BufferSpan(buffer.data() + valueCount + derivativeCount,
                              buffer.data() + buffer.size());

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
                    *itOut *= derivativeBuffer[derivativeOffsets[axis] +
                                               rIndex[axis]];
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

template <class TScalarExpression, unsigned Dim>
unsigned
AnsatzSpaceDerivativeView<TScalarExpression, Dim>::size() const noexcept {
    unsigned size = Dim;
    for (const auto& rSet : _ansatzSets)
        size *= static_cast<unsigned>(rSet.size());
    return size;
}

template <class TScalarExpression, unsigned Dim>
unsigned
AnsatzSpaceDerivativeView<TScalarExpression, Dim>::bufferSize() const noexcept {
    return static_cast<unsigned>(
        impl::totalSize(_ansatzSets) + impl::totalSize(_derivativeSets) +
        std::max(impl::maxBufferSize(_ansatzSets),
                 impl::maxBufferSize(_derivativeSets)));
}

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim>::size(
    Ref<const InContext> rInContext) const noexcept {
    return static_cast<unsigned>(rInContext.front().count()) * Dim;
}

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceDerivativeView<TScalarExpression, Dim>::bufferSize(
    Ref<const InContext>) const noexcept {
    return this->bufferSize();
}

template <class TSE, unsigned D>
std::array<typename AnsatzSpaceDerivativeView<TSE, D>::Context::Value, D>
AnsatzSpaceDerivativeView<TSE, D>::contextBounds() const noexcept {
    std::array<typename Context::Value, D> out;
    for (unsigned axis = 0u; axis < D; ++axis)
        out[axis] =
            static_cast<typename Context::Value>(_ansatzSets[axis].size());
    return out;
}

template <class TSE, unsigned D>
typename AnsatzSpaceDerivativeView<TSE, D>::OutContext
AnsatzSpaceDerivativeView<TSE, D>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena) const {
    return appendActiveAxis<D>(rInContext.front(), D, rArena);
}

/// @}

template <class TScalarExpression, unsigned Dim>
std::span<const TScalarExpression> constexpr AnsatzSpaceDerivativeView<
    TScalarExpression,
    Dim>::ansatzSet() const noexcept {
    return _ansatzSets.front();
}

template <class TScalarExpression, unsigned Dim>
std::span<const TScalarExpression> constexpr AnsatzSpaceDerivativeView<
    TScalarExpression,
    Dim>::ansatzSet(unsigned axis) const noexcept {
    return _ansatzSets[axis];
}

template <class TScalarExpression, unsigned Dim>
std::span<const typename TScalarExpression::
              Derivative> constexpr AnsatzSpaceDerivativeView<TScalarExpression,
                                                              Dim>::
    derivativeSet() const noexcept {
    return _derivativeSets.front();
}

template <class TScalarExpression, unsigned Dim>
std::span<const typename TScalarExpression::
              Derivative> constexpr AnsatzSpaceDerivativeView<TScalarExpression,
                                                              Dim>::
    derivativeSet(unsigned axis) const noexcept {
    return _derivativeSets[axis];
}

template <class TE, unsigned D, class TA>
AnsatzSpaceDerivative<TE, D, TA>::AnsatzSpaceDerivative(
    Ref<const TA> rAllocator) noexcept {
    using DerivativeAllocator = typename std::allocator_traits<
        TA>::template rebind_alloc<typename TE::Derivative>;
    for (unsigned axis = 0u; axis < D; ++axis) {
        _ansatzSets[axis] = AnsatzSet(rAllocator);
        _derivativeSets[axis] = DerivativeSet(DerivativeAllocator(rAllocator));
    }
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::
    AnsatzSpaceDerivative(AnsatzSpaceDerivative&& rRhs) noexcept
    : _ansatzSets(std::move(rRhs._ansatzSets))
    , _derivativeSets(std::move(rRhs._derivativeSets)) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::
    AnsatzSpaceDerivative(std::span<const TScalarExpression> ansatzSet,
                          Ref<const TAllocator> rAllocator)
    : AnsatzSpaceDerivative(rAllocator) {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        _ansatzSets[axis].insert(
            _ansatzSets[axis].end(), ansatzSet.begin(), ansatzSet.end());
        _derivativeSets[axis].resize(ansatzSet.size());
        std::transform(_ansatzSets[axis].begin(),
                       _ansatzSets[axis].end(),
                       _derivativeSets[axis].begin(),
                       [](Ref<const TScalarExpression> rAnsatzFunction) {
                           return rAnsatzFunction.makeDerivative();
                       });
    }
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::
    AnsatzSpaceDerivative(std::array<AnsatzSet, Dim>&& rSets,
                          Ref<const TAllocator> rAllocator)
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

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::
    AnsatzSpaceDerivative(const AnsatzSpaceDerivative& rRhs)
    : _ansatzSets(rRhs._ansatzSets)
    , _derivativeSets(rRhs._derivativeSets) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::operator=(
    AnsatzSpaceDerivative&& rRhs) noexcept {
    _ansatzSets = std::move(rRhs._ansatzSets);
    _derivativeSets = std::move(rRhs._derivativeSets);
    return *this;
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>&
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::operator=(
    const AnsatzSpaceDerivative& rRhs) {
    (*this) = AnsatzSpaceDerivative(rRhs);
    return *this;
}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    return this->makeView().evaluate(in, out, buffer);
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    return this->makeView().evaluate(in, out, buffer, rInContext);
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::size()
    const noexcept {
    return this->makeView().size();
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::bufferSize()
    const noexcept {
    return this->makeView().bufferSize();
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::size(
    Ref<const InContext> rInContext) const noexcept {
    return this->makeView().size(rInContext);
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) const noexcept {
    return this->makeView().bufferSize(rInContext);
}

template <class TSE, unsigned D, class TA>
std::array<typename AnsatzSpaceDerivative<TSE, D, TA>::Context::Value, D>
AnsatzSpaceDerivative<TSE, D, TA>::contextBounds() const noexcept {
    return this->makeView().contextBounds();
}

template <class TSE, unsigned D, class TA>
typename AnsatzSpaceDerivative<TSE, D, TA>::OutContext
AnsatzSpaceDerivative<TSE, D, TA>::outContext(
    Ref<const InContext> rInContext, Ref<BasisMaskArena> rArena) const {
    return this->makeView().outContext(rInContext, rArena);
}

/// @}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const TScalarExpression>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::ansatzSet()
    const noexcept {
    return {_ansatzSets.front().data(), _ansatzSets.front().size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const TScalarExpression>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::ansatzSet(
    unsigned axis) const noexcept {
    return {_ansatzSets[axis].data(), _ansatzSets[axis].size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const typename TScalarExpression::Derivative>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::derivativeSet()
    const noexcept {
    return {_derivativeSets.front().data(), _derivativeSets.front().size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const typename TScalarExpression::Derivative>
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::derivativeSet(
    unsigned axis) const noexcept {
    return {_derivativeSets[axis].data(), _derivativeSets[axis].size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
typename AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::View
AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::makeView()
    const noexcept {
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

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        cie::io::BinarySerializer::serialize<std::size_t>(
            rStream, _ansatzSets[axis].size());
        cie::io::BinarySerializer::serialize(
            rStream, _ansatzSets[axis].data(), _ansatzSets[axis].size());
    }
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
template <class TStream>
void AnsatzSpaceDerivative<TScalarExpression, Dim, TAllocator>::deserialize(
    Ref<TStream> rStream,
    Ref<AnsatzSpaceDerivative> rInstance,
    TAllocator allocator,
    tags::Binary) {
    rInstance = AnsatzSpaceDerivative(allocator);
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        std::size_t setSize = 0ul;
        cie::io::BinarySerializer::deserialize(rStream, setSize, allocator);
        rInstance._ansatzSets[axis].resize(setSize);
        rInstance._derivativeSets[axis].resize(setSize);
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

template <class TScalarExpression, unsigned Dim>
constexpr AnsatzSpaceView<TScalarExpression, Dim>::AnsatzSpaceView() noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = SetSpan{};
}

template <class TScalarExpression, unsigned Dim>
constexpr AnsatzSpaceView<TScalarExpression, Dim>::AnsatzSpaceView(
    std::span<const TScalarExpression> ansatzSet) noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = ansatzSet;
}

template <class TScalarExpression, unsigned Dim>
constexpr AnsatzSpaceView<TScalarExpression, Dim>::AnsatzSpaceView(
    std::array<SetSpan, Dim> ansatzSets) noexcept
    : _sets(ansatzSets) {}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim>
void AnsatzSpaceView<TScalarExpression, Dim>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    BasisMaskStorage<Dim> fullMask(this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <class TScalarExpression, unsigned Dim>
void AnsatzSpaceView<TScalarExpression, Dim>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    Ref<const Context> rContext = rInContext.front();

    // Sanity checks
    assert(in.size() == Dim);
    assert(out.size() == this->size(rContext));
    assert(this->bufferSize(rContext) <= buffer.size());

    // Declare required buffers that will be filled
    // depending on whether the ansatz set is dynamically sized.
    Span ansatzBuffer;
    BufferSpan nestedBuffer;

    // Set the required buffers.
    const std::size_t valueCount = impl::totalSize(_sets);
    ansatzBuffer = Span(buffer.data(), valueCount);
    nestedBuffer =
        BufferSpan(buffer.data() + valueCount, buffer.data() + buffer.size());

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

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceView<TScalarExpression, Dim>::size() const noexcept {
    unsigned size = 1u;
    for (const auto& rSet : _sets)
        size *= static_cast<unsigned>(rSet.size());
    return size;
}

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceView<TScalarExpression, Dim>::bufferSize() const noexcept {
    return static_cast<unsigned>(impl::totalSize(_sets) +
                                 impl::maxBufferSize(_sets));
}

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceView<TScalarExpression, Dim>::size(
    Ref<const InContext> rInContext) const noexcept {
    return static_cast<unsigned>(rInContext.front().count());
}

template <class TScalarExpression, unsigned Dim>
unsigned AnsatzSpaceView<TScalarExpression, Dim>::bufferSize(
    Ref<const InContext>) const noexcept {
    return this->bufferSize();
}

template <class TSE, unsigned D>
std::array<typename AnsatzSpaceView<TSE, D>::Context::Value, D>
AnsatzSpaceView<TSE, D>::contextBounds() const noexcept {
    std::array<typename Context::Value, D> out;
    for (unsigned axis = 0u; axis < D; ++axis)
        out[axis] = static_cast<typename Context::Value>(_sets[axis].size());
    return out;
}

template <class TSE, unsigned D>
typename AnsatzSpaceView<TSE, D>::OutContext
AnsatzSpaceView<TSE, D>::outContext(Ref<const InContext> rInContext,
                                    Ref<BasisMaskArena> rArena) const {
    const auto& rMask = rInContext.front();
    const auto words = rArena.allocate(rMask.words().size());
    if (!rMask.words().empty())
        std::copy(rMask.words().begin(), rMask.words().end(), words.begin());
    return OutContext(words, rMask.shape(), rMask.offset());
}

/// @}

template <class TScalarExpression, unsigned Dim>
std::span<const TScalarExpression>
AnsatzSpaceView<TScalarExpression, Dim>::ansatzSet() const noexcept {
    const auto& rSet = _sets.front();
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim>
std::span<const TScalarExpression>
AnsatzSpaceView<TScalarExpression, Dim>::ansatzSet(
    unsigned axis) const noexcept {
    const auto& rSet = _sets[axis];
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(
    Ref<const TAllocator> rAllocator) noexcept {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(rAllocator);
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(AnsatzSet&& rSet) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(rSet.begin(), rSet.end(), rSet.get_allocator());
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(
    const AnsatzSet& rSet) {
    for (unsigned axis = 0u; axis < Dim; ++axis)
        _sets[axis] = AnsatzSet(rSet.begin(), rSet.end(), rSet.get_allocator());
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(
    std::array<AnsatzSet, Dim>&& rSets)
    : _sets(std::move(rSets)) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(
    AnsatzSpace&& rRhs) noexcept
    : _sets(std::move(rRhs._sets)) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::AnsatzSpace(
    const AnsatzSpace& rRhs)
    : _sets(rRhs._sets) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, TAllocator>::operator=(
    AnsatzSpace&& rRhs) noexcept {
    _sets = std::move(rRhs._sets);
    return *this;
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
AnsatzSpace<TScalarExpression, Dim, TAllocator>&
AnsatzSpace<TScalarExpression, Dim, TAllocator>::operator=(
    const AnsatzSpace& rRhs) {
    (*this) = AnsatzSpace(rRhs);
    return *this;
}

/// @name Common Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, TAllocator>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    return this->makeView().evaluate(in, out, buffer);
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, TAllocator>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    return this->makeView().evaluate(in, out, buffer, rInContext);
}

/// @}
/// @name Runtime Expression Interface
/// @{

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned
AnsatzSpace<TScalarExpression, Dim, TAllocator>::size() const noexcept {
    return this->makeView().size();
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned
AnsatzSpace<TScalarExpression, Dim, TAllocator>::bufferSize() const noexcept {
    return this->makeView().bufferSize();
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, TAllocator>::size(
    Ref<const InContext> rInContext) const noexcept {
    return this->makeView().size(rInContext);
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
unsigned AnsatzSpace<TScalarExpression, Dim, TAllocator>::bufferSize(
    Ref<const InContext> rInContext) const noexcept {
    return this->makeView().bufferSize(rInContext);
}

template <class TSE, unsigned D, class TA>
std::array<typename AnsatzSpace<TSE, D, TA>::Context::Value, D>
AnsatzSpace<TSE, D, TA>::contextBounds() const noexcept {
    return this->makeView().contextBounds();
}

template <class TSE, unsigned D, class TA>
typename AnsatzSpace<TSE, D, TA>::OutContext
AnsatzSpace<TSE, D, TA>::outContext(Ref<const InContext> rInContext,
                                    Ref<BasisMaskArena> rArena) const {
    return this->makeView().outContext(rInContext, rArena);
}

/// @}

template <class TScalarExpression, unsigned Dim, class TAllocator>
typename AnsatzSpace<TScalarExpression, Dim, TAllocator>::Derivative
AnsatzSpace<TScalarExpression, Dim, TAllocator>::makeDerivative() const {
    std::array<AnsatzSet, Dim> sets(_sets);
    return Derivative(std::move(sets), _sets.front().get_allocator());
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const TScalarExpression>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::ansatzSet() const noexcept {
    const auto& rSet = _sets.front();
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
std::span<const TScalarExpression>
AnsatzSpace<TScalarExpression, Dim, TAllocator>::ansatzSet(
    unsigned axis) const noexcept {
    const auto& rSet = _sets[axis];
    return {rSet.data(), rSet.size()};
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
TAllocator AnsatzSpace<TScalarExpression, Dim, TAllocator>::get_allocator()
    const noexcept {
    return _sets.front().get_allocator();
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
typename AnsatzSpace<TScalarExpression, Dim, TAllocator>::View
AnsatzSpace<TScalarExpression, Dim, TAllocator>::makeView() const noexcept {
    std::array<typename View::SetSpan, Dim> sets;
    for (unsigned axis = 0u; axis < Dim; ++axis)
        sets[axis] = _sets[axis];
    return View(sets);
}

/// @name Serialization
/// @{

template <class TScalarExpression, unsigned Dim, class TAllocator>
void AnsatzSpace<TScalarExpression, Dim, TAllocator>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        cie::io::BinarySerializer::serialize<std::size_t>(rStream,
                                                          _sets[axis].size());
        cie::io::BinarySerializer::serialize(
            rStream, _sets[axis].data(), _sets[axis].size());
    }
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
template <class TStream>
void AnsatzSpace<TScalarExpression, Dim, TAllocator>::deserialize(
    Ref<TStream> rStream,
    Ref<AnsatzSpace> rInstance,
    TAllocator allocator,
    tags::Binary) {
    rInstance = AnsatzSpace(allocator);
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        std::size_t setSize = 0ul;
        cie::io::BinarySerializer::deserialize(rStream, setSize, allocator);
        rInstance._sets[axis].resize(setSize);
        cie::io::BinarySerializer::deserialize(rStream,
                                               rInstance._sets[axis].data(),
                                               rInstance._sets[axis].size(),
                                               allocator);
    }
}

/// @}

} // namespace cie::fem::maths

namespace cie::fem::io {

template <class TScalarExpression, unsigned Dim, class TAllocator>
void GraphML::
    Serializer<maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>::header(
        Ref<XMLElement> rElement) {
    CIE_BEGIN_EXCEPTION_TRACING
    GraphML::XMLElement defaultData = rElement.addChild("default");
    CIE_END_EXCEPTION_TRACING
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
void GraphML::Serializer<
    maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>::
operator()(Ref<XMLElement> rElement,
           Ref<const maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>
               rInstance) {
    CIE_BEGIN_EXCEPTION_TRACING
    using SubSerializer =
        GraphML::Serializer<std::span<const TScalarExpression>>;
    SubSerializer subSerializer;
    GraphML::XMLElement subElement = rElement.addChild("ansatz-space");
    subSerializer(subElement, rInstance.ansatzSet());
    CIE_END_EXCEPTION_TRACING
}

template <class TScalarExpression, unsigned Dim, class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>::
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

template <class TScalarExpression, unsigned Dim, class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>::
    onText(Ptr<void>, std::string_view) {}

template <class TScalarExpression, unsigned Dim, class TAllocator>
void GraphML::Deserializer<
    maths::AnsatzSpace<TScalarExpression, Dim, TAllocator>>::
    onElementEnd(Ptr<void> pThis, std::string_view elementName) {
    CIE_BEGIN_EXCEPTION_TRACING
    Ref<Deserializer> rThis = *static_cast<Ptr<Deserializer>>(pThis);
    rThis.instance() = Value(std::move(rThis._set));
    rThis.template release<Deserializer>(&rThis, elementName);
    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem::io
