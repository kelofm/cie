#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/BasisMask.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cassert>

namespace cie::fem::maths {

template <unsigned Dim>
constexpr BasisMask<Dim>::BasisMask() noexcept
    : _words()
    , _shape()
    , _offset() {}

template <unsigned Dim>
constexpr BasisMask<Dim>::BasisMask(std::span<const std::uint64_t> words,
                                    Ref<const Shape> rShape) noexcept
    : _words(words)
    , _shape(rShape)
    , _offset() {}

template <unsigned Dim>
constexpr BasisMask<Dim>::BasisMask(std::span<const std::uint64_t> words,
                                    Ref<const Shape> rShape,
                                    Ref<const Shape> rOffset) noexcept
    : _words(words)
    , _shape(rShape)
    , _offset(rOffset) {}

template <unsigned Dim>
constexpr typename BasisMask<Dim>::Value
BasisMask<Dim>::entryCount(Ref<const Shape> rShape) noexcept {
    Value out = 1;
    for (const Value extent : rShape)
        out *= extent;
    return out;
}

template <unsigned Dim>
constexpr typename BasisMask<Dim>::Value
BasisMask<Dim>::wordCount(Ref<const Shape> rShape) noexcept {
    return (entryCount(rShape) + 63ul) / 64ul;
}

template <unsigned Dim>
constexpr std::span<const std::uint64_t>
BasisMask<Dim>::words() const noexcept {
    return _words;
}

template <unsigned Dim>
constexpr typename BasisMask<Dim>::Value
BasisMask<Dim>::stride(unsigned dimension, Ref<const Shape> rShape) noexcept {
    Value out = 1;
    for (unsigned iDimension = 0u; iDimension < dimension; ++iDimension)
        out *= rShape[iDimension];
    return out;
}

template <unsigned Dim>
constexpr typename BasisMask<Dim>::Value
BasisMask<Dim>::flatIndex(Ref<const Shape> rIndex,
                          Ref<const Shape> rShape) noexcept {
    Value out = 0;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension)
        out += rIndex[iDimension] * stride(iDimension, rShape);
    return out;
}

template <unsigned Dim>
constexpr void BasisMask<Dim>::decode(Value flat,
                                      Ref<const Shape> rShape,
                                      Ref<Shape> rOut) noexcept {
    for (unsigned iDimension = Dim; 0u < iDimension; --iDimension) {
        const unsigned dimension = iDimension - 1u;
        const Value currentStride = stride(dimension, rShape);
        rOut[dimension] = flat / currentStride;
        flat %= currentStride;
    }
}

template <unsigned Dim>
void BasisMask<Dim>::set(std::span<std::uint64_t> words,
                         Value flat,
                         bool value) noexcept {
    const Value iWord = flat / 64ul;
    assert(iWord < words.size());
    const std::uint64_t bit = std::uint64_t(1) << (flat % 64ul);
    if (value)
        words[iWord] |= bit;
    else
        words[iWord] &= ~bit;
}

template <unsigned Dim>
constexpr Ref<const typename BasisMask<Dim>::Shape>
BasisMask<Dim>::shape() const noexcept {
    return _shape;
}

template <unsigned Dim>
constexpr Ref<const typename BasisMask<Dim>::Shape>
BasisMask<Dim>::offset() const noexcept {
    return _offset;
}

template <unsigned Dim>
constexpr typename BasisMask<Dim>::Value
BasisMask<Dim>::count() const noexcept {
    const Value total = entryCount(_shape);
    if (total == 0ul)
        return 0ul;

    const Value wordTotal = wordCount(_shape);
    const unsigned remainder = static_cast<unsigned>(total % 64ul);
    const std::uint64_t tailMask = remainder == 0u
                                       ? ~std::uint64_t(0)
                                       : (std::uint64_t(1) << remainder) - 1ul;

    Value out = 0ul;
    for (Value iWord = 0ul; iWord < wordTotal && iWord < _words.size();
         ++iWord) {
        std::uint64_t bits = _words[iWord];
        if (iWord + 1ul == wordTotal)
            bits &= tailMask;
        out += std::popcount(bits);
    }
    return out;
}

template <unsigned Dim> constexpr bool BasisMask<Dim>::empty() const noexcept {
    return count() == 0ul;
}

template <unsigned Dim>
constexpr bool BasisMask<Dim>::test(Value flat) const noexcept {
    if (entryCount(_shape) <= flat)
        return false;
    const Value iWord = flat / 64ul;
    if (_words.size() <= iWord)
        return false;
    return 0ul != ((_words[iWord] >> (flat % 64ul)) & std::uint64_t(1));
}

template <unsigned Dim>
constexpr bool BasisMask<Dim>::test(Ref<const Shape> rIndex) const noexcept {
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension)
        if (_shape[iDimension] <= rIndex[iDimension])
            return false;
    return this->test(flatIndex(rIndex, _shape));
}

template <unsigned Dim>
constexpr bool BasisMask<Dim>::expand(Ref<const Shape> rBounds,
                                      std::span<Value> out) const noexcept {
    const Value activeCount = this->count();
    if (out.size() < activeCount)
        return false;
    if (activeCount == 0ul)
        return true;

    Shape strides;
    Value currentStride = 1;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
        strides[iDimension] = currentStride;
        currentStride *= rBounds[iDimension];
    }

    Value iOut = 0ul;
    this->forEachActive([&](Value, Ref<const Shape> rIndex) {
        Value flat = 0ul;
        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension)
            flat += rIndex[iDimension] * strides[iDimension];
        out[iOut++] = flat;
    });
    return true;
}

template <unsigned Dim>
template <class TCallback>
constexpr void BasisMask<Dim>::forEachActive(TCallback&& callback) const {
    const Value total = entryCount(_shape);
    if (total == 0ul)
        return;

    const Value activeCount = count();
    if (activeCount == 0ul)
        return;

    Shape end;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension)
        end[iDimension] = _offset[iDimension] + _shape[iDimension];

    Shape index = _offset;

    // Skip bit tests entirely when every entry is active.
    if (activeCount == total) {
        for (Value flat = 0ul; flat < total; ++flat) {
            callback(flat, index);
            for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
                if (++index[iDimension] < end[iDimension])
                    break;
                index[iDimension] = _offset[iDimension];
            }
        }
        return;
    }

    const Value wordTotal = wordCount(_shape);
    const unsigned remainder = static_cast<unsigned>(total % 64ul);
    const std::uint64_t tailMask = remainder == 0u
                                       ? ~std::uint64_t(0)
                                       : (std::uint64_t(1) << remainder) - 1ul;

    // Sparse masks are cheaper to traverse by visiting set bits only.
    if (activeCount * 4ul < total) {
        Shape strides;
        Value currentStride = 1ul;
        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
            strides[iDimension] = currentStride;
            currentStride *= _shape[iDimension];
        }

        for (Value iWord = 0ul; iWord < wordTotal && iWord < _words.size();
             ++iWord) {
            std::uint64_t bits = _words[iWord];
            if (iWord + 1ul == wordTotal)
                bits &= tailMask;
            while (bits != 0ul) {
                const unsigned iBit = std::countr_zero(bits);
                const Value flat = iWord * 64ul + iBit;
                Value remaining = flat;
                for (unsigned iDimension = Dim; 0u < iDimension; --iDimension) {
                    const unsigned dimension = iDimension - 1u;
                    index[dimension] =
                        _offset[dimension] + remaining / strides[dimension];
                    remaining %= strides[dimension];
                }
                callback(flat, index);
                bits &= bits - 1ul;
            }
        }
        return;
    }

    // Dense but not fully active masks: walk the index space with cheap
    // mixed-radix increments and skip cleared bits.
    for (Value iWord = 0ul; iWord < wordTotal && iWord < _words.size();
         ++iWord) {
        std::uint64_t bits = _words[iWord];
        if (iWord + 1ul == wordTotal)
            bits &= tailMask;
        const Value wordBase = iWord * 64ul;
        const unsigned bitCount =
            static_cast<unsigned>(std::min<Value>(64ul, total - wordBase));
        for (unsigned iBit = 0u; iBit < bitCount; ++iBit) {
            if ((bits & 1ul) != 0ul)
                callback(wordBase + iBit, index);
            bits >>= 1u;

            for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
                if (++index[iDimension] < end[iDimension])
                    break;
                index[iDimension] = _offset[iDimension];
            }
        }
    }
}

template <unsigned Dim>
constexpr bool
BasisMask<Dim>::operator==(Ref<const BasisMask> rRhs) const noexcept {
    if (_shape != rRhs._shape || _offset != rRhs._offset)
        return false;

    const Value wordTotal = wordCount(_shape);
    const unsigned remainder = static_cast<unsigned>(entryCount(_shape) % 64ul);
    const std::uint64_t tailMask = remainder == 0u
                                       ? ~std::uint64_t(0)
                                       : (std::uint64_t(1) << remainder) - 1ul;

    for (Value iWord = 0ul; iWord < wordTotal; ++iWord) {
        std::uint64_t lhs = iWord < _words.size() ? _words[iWord] : 0ul;
        std::uint64_t rhs =
            iWord < rRhs._words.size() ? rRhs._words[iWord] : 0ul;
        if (iWord + 1ul == wordTotal) {
            lhs &= tailMask;
            rhs &= tailMask;
        }
        if (lhs != rhs)
            return false;
    }
    return true;
}

template <unsigned Dim>
BasisMask<Dim + 1> appendActiveAxis(Ref<const BasisMask<Dim>> rMask,
                                    typename BasisMask<Dim>::Value extent,
                                    Ref<BasisMaskArena> rArena) {
    typename BasisMask<Dim + 1>::Shape shape;
    typename BasisMask<Dim + 1>::Shape offset;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
        shape[iDimension] = rMask.shape()[iDimension];
        offset[iDimension] = rMask.offset()[iDimension];
    }
    shape[Dim] = extent;
    offset[Dim] = 0ul;

    const auto words = rArena.allocate(BasisMask<Dim + 1>::wordCount(shape));
    const typename BasisMask<Dim>::Value inputCount =
        BasisMask<Dim>::entryCount(rMask.shape());
    rMask.forEachActive([&](typename BasisMask<Dim>::Value flat, const auto&) {
        for (typename BasisMask<Dim>::Value iComponent = 0ul;
             iComponent < extent;
             ++iComponent)
            BasisMask<Dim + 1>::set(words, flat + iComponent * inputCount);
    });
    return BasisMask<Dim + 1>(words, shape, offset);
}

template <unsigned Dim>
BasisMask<2 * Dim> tensorProduct(Ref<const BasisMask<Dim>> rRows,
                                 Ref<const BasisMask<Dim>> rColumns,
                                 Ref<BasisMaskArena> rArena) {
    typename BasisMask<2 * Dim>::Shape shape;
    typename BasisMask<2 * Dim>::Shape offset;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
        shape[iDimension] = rColumns.shape()[iDimension];
        offset[iDimension] = rColumns.offset()[iDimension];
        shape[Dim + iDimension] = rRows.shape()[iDimension];
        offset[Dim + iDimension] = rRows.offset()[iDimension];
    }

    const auto words = rArena.allocate(BasisMask<2 * Dim>::wordCount(shape));
    const typename BasisMask<Dim>::Value columnCount =
        BasisMask<Dim>::entryCount(rColumns.shape());
    rColumns.forEachActive(
        [&](typename BasisMask<Dim>::Value iColumn, const auto&) {
            rRows.forEachActive([&](typename BasisMask<Dim>::Value iRow,
                                    const auto&) {
                BasisMask<2 * Dim>::set(words, iColumn + iRow * columnCount);
            });
        });
    return BasisMask<2 * Dim>(words, shape, offset);
}

inline std::span<std::uint64_t>
BasisMaskArena::allocate(std::size_t wordCount) {
    if (wordCount == 0ul)
        return {};

    const std::size_t begin = _offset;
    const std::size_t end = begin + wordCount;
    if (_words.size() < end) {
        const std::size_t grown = _words.size() + _words.size() / 2ul + 16ul;
        _words.resize(std::max(end, grown));
    }
    std::fill_n(_words.begin() + begin, wordCount, std::uint64_t(0));
    _offset = end;
    return std::span<std::uint64_t>(_words.data() + begin, wordCount);
}

inline void BasisMaskArena::reset() noexcept { _offset = 0ul; }

inline void BasisMaskArena::release() noexcept {
    _words.clear();
    _offset = 0ul;
}

inline std::size_t BasisMaskArena::size() const noexcept { return _offset; }

inline std::size_t BasisMaskArena::capacity() const noexcept {
    return _words.size();
}

inline void BasisMaskArena::reserve(std::size_t wordCount) {
    _words.reserve(wordCount);
}

template <unsigned Dim>
BasisMaskStorage<Dim>::BasisMaskStorage() noexcept
    : _words()
    , _shape()
    , _offset() {}

template <unsigned Dim>
BasisMaskStorage<Dim>::BasisMaskStorage(Ref<const Shape> rShape)
    : _words(BasisMask<Dim>::wordCount(rShape), 0ul)
    , _shape(rShape)
    , _offset() {}

template <unsigned Dim>
BasisMaskStorage<Dim>::BasisMaskStorage(Ref<const Shape> rShape,
                                        Ref<const Shape> rOffset)
    : _words(BasisMask<Dim>::wordCount(rShape), 0ul)
    , _shape(rShape)
    , _offset(rOffset) {}

template <unsigned Dim>
BasisMaskStorage<Dim>::BasisMaskStorage(Ref<const BasisMask<Dim>> rMask)
    : _words(rMask.words().begin(), rMask.words().end())
    , _shape(rMask.shape())
    , _offset(rMask.offset()) {}

template <unsigned Dim>
BasisMaskStorage<Dim> BasisMaskStorage<Dim>::full(Ref<const Shape> rShape,
                                                  Ref<const Shape> rOffset) {
    BasisMaskStorage out(rShape, rOffset);
    out.setAll();
    return out;
}

template <unsigned Dim>
BasisMaskStorage<Dim>
BasisMaskStorage<Dim>::fromRanges(Ref<const Shape> rShape,
                                  Ref<const Shape> rOffset,
                                  std::span<const Value, 2 * Dim> rRanges) {
    BasisMaskStorage out(rShape, rOffset);
    const Value total = BasisMask<Dim>::entryCount(rShape);
    Shape index{};
    for (Value flat = 0ul; flat < total; ++flat) {
        bool active = true;
        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
            const Value global = rOffset[iDimension] + index[iDimension];
            if (global < rRanges[2 * iDimension] ||
                rRanges[2 * iDimension + 1] <= global) {
                active = false;
                break;
            }
        }
        if (active)
            out.set(flat);

        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
            if (++index[iDimension] < rShape[iDimension])
                break;
            index[iDimension] = 0ul;
        }
    }
    return out;
}

template <unsigned Dim>
BasisMaskStorage<Dim>
BasisMaskStorage<Dim>::slice(Ref<const BasisMask<Dim>> rMask,
                             Ref<const Shape> rOffset,
                             Ref<const Shape> rShape) {
    BasisMaskStorage out(rShape, rOffset);
    const Value total = BasisMask<Dim>::entryCount(rShape);

    Shape sourceStrides;
    Value currentStride = 1ul;
    for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
        sourceStrides[iDimension] = currentStride;
        currentStride *= rMask.shape()[iDimension];
    }

    Shape index{};
    for (Value flat = 0ul; flat < total; ++flat) {
        bool inside = true;
        Value sourceFlat = 0ul;
        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
            const Value global = rOffset[iDimension] + index[iDimension];
            const Value maskBegin = rMask.offset()[iDimension];
            const Value maskEnd = maskBegin + rMask.shape()[iDimension];
            if (global < maskBegin || maskEnd <= global) {
                inside = false;
                break;
            }
            sourceFlat += (global - maskBegin) * sourceStrides[iDimension];
        }
        if (inside && rMask.test(sourceFlat))
            out.set(flat);

        for (unsigned iDimension = 0u; iDimension < Dim; ++iDimension) {
            if (++index[iDimension] < rShape[iDimension])
                break;
            index[iDimension] = 0ul;
        }
    }
    return out;
}

template <unsigned Dim>
BasisMask<Dim> BasisMaskStorage<Dim>::view() const noexcept {
    return BasisMask<Dim>(
        std::span<const std::uint64_t>(_words.data(), _words.size()),
        _shape,
        _offset);
}

template <unsigned Dim>
Ref<const typename BasisMaskStorage<Dim>::Shape>
BasisMaskStorage<Dim>::shape() const noexcept {
    return _shape;
}

template <unsigned Dim>
Ref<const typename BasisMaskStorage<Dim>::Shape>
BasisMaskStorage<Dim>::offset() const noexcept {
    return _offset;
}

template <unsigned Dim>
typename BasisMaskStorage<Dim>::Value
BasisMaskStorage<Dim>::count() const noexcept {
    return this->view().count();
}

template <unsigned Dim>
bool BasisMaskStorage<Dim>::expand(Ref<const Shape> rBounds,
                                   std::span<Value> out) const noexcept {
    return this->view().expand(rBounds, out);
}

template <unsigned Dim> void BasisMaskStorage<Dim>::setAll() noexcept {
    std::fill(_words.begin(), _words.end(), ~std::uint64_t(0));
    const unsigned remainder =
        static_cast<unsigned>(BasisMask<Dim>::entryCount(_shape) % 64ul);
    if (remainder != 0u && !_words.empty())
        _words.back() &= (std::uint64_t(1) << remainder) - 1ul;
}

template <unsigned Dim> void BasisMaskStorage<Dim>::clear() noexcept {
    std::fill(_words.begin(), _words.end(), std::uint64_t(0));
}

template <unsigned Dim>
void BasisMaskStorage<Dim>::set(Value flat, bool value) noexcept {
    if (BasisMask<Dim>::entryCount(_shape) <= flat)
        return;
    BasisMask<Dim>::set(_words, flat, value);
}

template <unsigned Dim>
std::span<const std::uint64_t> BasisMaskStorage<Dim>::words() const noexcept {
    return std::span<const std::uint64_t>(_words.data(), _words.size());
}

template <unsigned Dim>
std::span<std::uint64_t> BasisMaskStorage<Dim>::words() noexcept {
    return std::span<std::uint64_t>(_words.data(), _words.size());
}

template <unsigned Dim>
bool BasisMaskStorage<Dim>::operator==(
    Ref<const BasisMask<Dim>> rRhs) const noexcept {
    return this->view() == rRhs;
}

} // namespace cie::fem::maths
