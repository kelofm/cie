#pragma once

// --- FEM Includes ---
#include "packages/refinement/inc/HpNode.hpp"

namespace cie::fem {

template <unsigned Dim, concepts::Integer TIndex>
HpNode<Dim, TIndex>::HpNode() noexcept
    : _parent(invalidIndex)
    , _childBegin(0)
    , _level(0)
    , _degree(0)
    , _flags(nullFlag) {}

template <unsigned Dim, concepts::Integer TIndex>
HpNode<Dim, TIndex>::HpNode(Index parent,
                            unsigned level,
                            unsigned degree) noexcept
    : _parent(parent)
    , _childBegin(0)
    , _level(static_cast<std::uint8_t>(level))
    , _degree(degree)
    , _flags(0) {}

template <unsigned Dim, concepts::Integer TIndex>
HpNode<Dim, TIndex> HpNode<Dim, TIndex>::makeRoot() noexcept {
    return HpNode(invalidIndex, 0);
}

template <unsigned Dim, concepts::Integer TIndex>
void HpNode<Dim, TIndex>::setNull() noexcept {
    _parent = invalidIndex;
    _childBegin = 0;
    _level = 0;
    _degree = 0;
    _flags = nullFlag;
}

template <unsigned Dim, concepts::Integer TIndex>
Bool HpNode<Dim, TIndex>::isNull() const noexcept {
    return _flags & nullFlag;
}

template <unsigned Dim, concepts::Integer TIndex>
Bool HpNode<Dim, TIndex>::isLeaf() const noexcept {
    return !_childBegin;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpNode<Dim, TIndex>::Index
HpNode<Dim, TIndex>::getParentIndex() const noexcept {
    return _parent;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpNode<Dim, TIndex>::Index
HpNode<Dim, TIndex>::getChildBegin() const noexcept {
    return _childBegin;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpNode<Dim, TIndex>::setChildBegin(Index childBegin) noexcept {
    _childBegin = childBegin;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpNode<Dim, TIndex>::unsetChildBegin() noexcept {
    _childBegin = 0;
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpNode<Dim, TIndex>::getLevel() const noexcept {
    return _level;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpNode<Dim, TIndex>::setLevel(unsigned level) noexcept {
    _level = static_cast<std::uint8_t>(level);
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpNode<Dim, TIndex>::getDegree() const noexcept {
    return _degree;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpNode<Dim, TIndex>::setDegree(unsigned degree) noexcept {
    _degree = degree;
}

} // namespace cie::fem
