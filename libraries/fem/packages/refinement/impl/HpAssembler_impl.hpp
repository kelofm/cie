#ifndef CIE_FEM_REFINEMENT_HP_ASSEMBLER_IMPL_HPP
#define CIE_FEM_REFINEMENT_HP_ASSEMBLER_IMPL_HPP

// --- FEM Includes ---
#include "packages/refinement/inc/HpAssembler.hpp"

// --- STL Includes ---
#include <algorithm>

namespace cie::fem {

namespace impl {

template <unsigned Dim>
Size tensorSize(Ref<const std::array<Size, Dim>> rExtents) noexcept {
    Size size = 1;
    for (unsigned axis = 0; axis < Dim; ++axis)
        size *= rExtents[axis];
    return size;
}

template <unsigned Dim>
Size tensorFlatIndex(Ref<const std::array<Size, Dim>> rExtents,
                     Ref<const std::array<Size, Dim>> rIndex) noexcept {
    Size index = 0;
    for (unsigned axis = 0; axis < Dim; ++axis)
        index = index * rExtents[axis] + rIndex[axis];
    return index;
}

template <unsigned Dim>
std::array<Size, Dim> tensorDecode(Ref<const std::array<Size, Dim>> rExtents,
                                   Size index) noexcept {
    std::array<Size, Dim> out{};
    for (unsigned axis = Dim; axis-- > 0;) {
        out[axis] = index % rExtents[axis];
        index /= rExtents[axis];
    }
    return out;
}

/// @brief Resize a row-major tensor in place, preserving entries in range.
template <class T, unsigned Dim>
void resizeTensor(Ref<std::array<Size, Dim>> rExtents,
                  std::span<T> data,
                  Ref<const std::array<Size, Dim>> rNewExtents,
                  T fill);

} // namespace impl

template <unsigned Dim> Size HpMask<Dim>::size() const noexcept {
    return impl::tensorSize<Dim>(extents);
}

template <unsigned Dim> bool HpMask<Dim>::empty() const noexcept {
    return this->size() == 0;
}

template <unsigned Dim>
bool HpMask<Dim>::get(Ref<const Extents> rIndex) const noexcept {
    for (unsigned axis = 0; axis < Dim; ++axis)
        if (rIndex[axis] >= extents[axis])
            return false;
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)] != 0;
}

template <unsigned Dim>
Ref<std::uint8_t> HpMask<Dim>::at(Ref<const Extents> rIndex) noexcept {
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)];
}

template <unsigned Dim> void HpMask<Dim>::resize(Ref<const Extents> rExtents) {
    impl::resizeTensor<std::uint8_t, Dim>(extents, data, rExtents, 0);
}

template <unsigned Dim> Size HpLocationMatrix<Dim>::size() const noexcept {
    return impl::tensorSize<Dim>(extents);
}

template <unsigned Dim> bool HpLocationMatrix<Dim>::empty() const noexcept {
    return this->size() == 0;
}

template <unsigned Dim>
Size HpLocationMatrix<Dim>::get(Ref<const Extents> rIndex) const noexcept {
    for (unsigned axis = 0; axis < Dim; ++axis)
        if (rIndex[axis] >= extents[axis])
            return HpAssembler<Dim>::invalidIndex;
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)];
}

template <unsigned Dim>
Ref<Size> HpLocationMatrix<Dim>::at(Ref<const Extents> rIndex) noexcept {
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)];
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpAssembler<Dim, TIndex>::requiredStorageSize(Ref<const Tree> rTree) {
    unsigned maxDegree = 0;
    rTree.forEachCell([&](CellIndex cell) {
        maxDegree = std::max(maxDegree, rTree.getDegree(cell));
    });

    Size size = 1;
    for (unsigned axis = 0; axis < Dim; ++axis)
        size *= static_cast<Size>(maxDegree) + 1ul;
    return size;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpAssembler<Dim, TIndex>::flatIndex(Ref<const Extents> rExtents,
                                         Ref<const Extents> rIndex) noexcept {
    Size flat = 0;
    Size stride = 1;
    for (unsigned axis = 0; axis < Dim; ++axis) {
        flat += rIndex[axis] * stride;
        stride *= rExtents[axis];
    }
    return flat;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpAssembler<Dim, TIndex>::Extents
HpAssembler<Dim, TIndex>::decodeIndex(Ref<const Extents> rExtents,
                                      Size index) noexcept {
    Extents out{};
    for (unsigned axis = 0; axis < Dim; ++axis) {
        out[axis] = index % rExtents[axis];
        index /= rExtents[axis];
    }
    return out;
}

} // namespace cie::fem

#endif
