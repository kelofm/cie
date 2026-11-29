#ifndef CIE_FEM_REFINEMENT_HP_SPACE_IMPL_HPP
#define CIE_FEM_REFINEMENT_HP_SPACE_IMPL_HPP

// --- FEM Includes ---
#include "packages/refinement/inc/HpSpace.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <format>
#include <numeric>
#include <stdexcept>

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
                  T fill) {
    if (rExtents == rNewExtents)
        return;

    const auto oldExtents = rExtents;
    const Size oldSize = tensorSize<Dim>(oldExtents);
    const Size newSize = tensorSize<Dim>(rNewExtents);

    CIE_CHECK(newSize <= data.size(), "Tensor storage is too small")

    std::vector<T> oldData(data.begin(), data.begin() + oldSize);
    rExtents = rNewExtents;
    std::fill_n(data.begin(), newSize, fill);

    std::array<Size, Dim> index{};
    for (Size iEntry = 0; iEntry < oldSize; ++iEntry) {
        bool inRange = true;
        for (unsigned axis = 0; axis < Dim; ++axis)
            inRange = inRange && index[axis] < rNewExtents[axis];

        if (inRange)
            data[tensorFlatIndex<Dim>(rNewExtents, index)] = oldData[iEntry];

        for (unsigned axis = Dim; axis-- > 0;) {
            if (++index[axis] < oldExtents[axis])
                break;
            index[axis] = 0;
        } // for axis
    } // for iEntry
}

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
            return HpSpace<Dim>::invalidIndex;
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)];
}

template <unsigned Dim>
Ref<Size> HpLocationMatrix<Dim>::at(Ref<const Extents> rIndex) noexcept {
    return data[impl::tensorFlatIndex<Dim>(extents, rIndex)];
}

template <unsigned Dim, concepts::Integer TIndex>
HpSpace<Dim, TIndex>::HpSpace(Ref<const Tree> rTree,
                              std::span<unsigned> degrees,
                              std::span<Mask> masks,
                              std::span<LocationMatrix> locations,
                              std::span<std::uint8_t> maskStorage,
                              std::span<Size> locationStorage,
                              std::span<std::uint8_t> dofOrderStorage)
    : _pTree(&rTree)
    , _degrees(degrees)
    , _masks(masks)
    , _locations(locations)
    , _maskStorage(maskStorage)
    , _locationStorage(locationStorage)
    , _dofOrderStorage(dofOrderStorage) {
    this->rebuild();
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpSpace<Dim, TIndex>::Tree& HpSpace<Dim, TIndex>::tree() const {
    CIE_CHECK(_pTree != nullptr, "The DoF assignment has no refinement tree")
    return *_pTree;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpSpace<Dim, TIndex>::cellCount() const {
    return this->tree().cellCount();
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpSpace<Dim, TIndex>::requiredStorageSize(
    std::span<const unsigned> degrees) noexcept {
    unsigned maxDegree = 0;
    for (const unsigned degree : degrees)
        maxDegree = std::max(maxDegree, degree);

    Size size = 1;
    for (unsigned axis = 0; axis < Dim; ++axis)
        size *= static_cast<Size>(maxDegree) + 1ul;
    return size;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpSpace<Dim, TIndex>::leafCount() const {
    Size count = 0;
    this->tree().forEachLeaf([&count](CellIndex) noexcept { ++count; });
    return count;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::setDegrees(std::span<const unsigned> degrees) {
    CIE_CHECK(degrees.size() == _degrees.size(),
              "The degree array must match the number of cells")
    std::copy(degrees.begin(), degrees.end(), _degrees.begin());
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::setDegree(CellIndex cell, unsigned degree) {
    CIE_OUT_OF_RANGE_CHECK(cell < _degrees.size())
    _degrees[cell] = degree;
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpSpace<Dim, TIndex>::degree(CellIndex cell) const {
    CIE_OUT_OF_RANGE_CHECK(cell < _degrees.size())
    return _degrees[cell];
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpSpace<Dim, TIndex>::Mask&
HpSpace<Dim, TIndex>::mask(CellIndex cell) const {
    CIE_OUT_OF_RANGE_CHECK(cell < _masks.size())
    return _masks[cell];
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpSpace<Dim, TIndex>::LocationMatrix&
HpSpace<Dim, TIndex>::locations(CellIndex cell) const {
    CIE_OUT_OF_RANGE_CHECK(cell < _locations.size())
    return _locations[cell];
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpSpace<Dim, TIndex>::dofCount() const noexcept {
    return _dofCount;
}

template <unsigned Dim, concepts::Integer TIndex>
std::span<const std::uint8_t> HpSpace<Dim, TIndex>::dofOrders() const noexcept {
    return _dofOrderStorage.first(_dofCount);
}

template <unsigned Dim, concepts::Integer TIndex>
bool HpSpace<Dim, TIndex>::isActive(CellIndex cell,
                                    Ref<const Extents> rIndex) const noexcept {
    if (cell >= _masks.size())
        return false;
    return _masks[cell].get(rIndex);
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpSpace<Dim, TIndex>::flatIndex(Ref<const Extents> rExtents,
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
typename HpSpace<Dim, TIndex>::Extents
HpSpace<Dim, TIndex>::decodeIndex(Ref<const Extents> rExtents,
                                  Size index) noexcept {
    Extents out{};
    for (unsigned axis = 0; axis < Dim; ++axis) {
        out[axis] = index % rExtents[axis];
        index /= rExtents[axis];
    }
    return out;
}

template <unsigned Dim, concepts::Integer TIndex>
std::vector<typename HpSpace<Dim, TIndex>::CellIndex>
HpSpace<Dim, TIndex>::getChain(CellIndex leaf) const {
    std::vector<CellIndex> chain;
    CellIndex cell = leaf;
    while (cell != Tree::invalidCellIndex) {
        chain.push_back(cell);
        cell = this->tree().getParent(cell);
    }
    return chain;
}

template <unsigned Dim, concepts::Integer TIndex>
std::vector<Size> HpSpace<Dim, TIndex>::getLocationMap(CellIndex leaf) const {
    CIE_CHECK(this->tree().isLeaf(leaf),
              "Location maps are only defined for leaves")

    std::vector<Size> map;
    for (const CellIndex cell : this->getChain(leaf)) {
        const Mask& rMask = _masks[cell];
        const LocationMatrix& rLocations = _locations[cell];
        const Extents extents = rMask.extents;
        const Size entryCount = rMask.size();
        for (Size iFlat = 0; iFlat < entryCount; ++iFlat) {
            const Extents index = this->decodeIndex(extents, iFlat);
            if (rMask.get(index))
                map.push_back(rLocations.get(index));
        } // for iFlat
    } // for cell
    return map;
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::rebuild() {
    CIE_BEGIN_EXCEPTION_TRACING

    CIE_CHECK(_pTree != nullptr, "The DoF assignment has no refinement tree")

    const Size cellCount = this->tree().cellCount();

    // The public cell numbering must be dense.
    Size maxIndex = 0;
    this->tree().forEachCell([&maxIndex](CellIndex cell) {
        maxIndex = std::max(maxIndex, cell + 1);
    });
    CIE_CHECK(maxIndex == cellCount,
              "HpSpace requires a compact cell numbering; call "
              "HpTree::renumber after derefinement")

    CIE_CHECK(_degrees.size() == cellCount,
              std::format("expecting {} degrees, but got {}",
                          cellCount,
                          _degrees.size()))
    CIE_CHECK(
        _masks.size() == cellCount,
        std::format("expecting {} masks, but got {}", cellCount, _masks.size()))
    CIE_CHECK(_locations.size() == cellCount,
              std::format("expecting {} location matrices, but got {}",
                          cellCount,
                          _locations.size()))

    const Size capacity = HpSpace::requiredStorageSize(_degrees);
    CIE_CHECK(_maskStorage.size() >= cellCount * capacity,
              std::format("mask storage needs at least {} entries, but got {}",
                          cellCount * capacity,
                          _maskStorage.size()))
    CIE_CHECK(
        _locationStorage.size() >= cellCount * capacity,
        std::format("location storage needs at least {} entries, but got {}",
                    cellCount * capacity,
                    _locationStorage.size()))
    CIE_CHECK(
        _dofOrderStorage.size() >= cellCount * capacity,
        std::format("DoF order storage needs at least {} entries, but got {}",
                    cellCount * capacity,
                    _dofOrderStorage.size()))

    // Bind each mask/location matrix to its slice of the external arrays.
    for (Size iCell = 0; iCell < cellCount; ++iCell) {
        Mask& rMask = _masks[iCell];
        rMask.extents.fill(0);
        rMask.data = _maskStorage.subspan(iCell * capacity, capacity);

        LocationMatrix& rLocations = _locations[iCell];
        rLocations.extents.fill(0);
        rLocations.data = _locationStorage.subspan(iCell * capacity, capacity);
    } // for iCell

    _dofCount = 0;

    this->buildMasks();

    // Step 2 of the multi-level algorithm: activate interface traces.
    for (unsigned iIteration = 0; iIteration < Dim; ++iIteration)
        this->propagate(1, true);

    // Step 3: impose homogeneous Dirichlet conditions on internal boundaries.
    this->deactivateInternalBoundaries();

    // Step 4: propagate deactivation.
    for (unsigned iIteration = 0; iIteration + 1 < Dim; ++iIteration)
        this->propagate(0, true);

    this->buildLocationMatrices();

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::buildMasks() {
    this->tree().forEachCell([this](CellIndex cell) {
        Mask& rMask = _masks[cell];

        if (!this->tree().isLeaf(cell)) {
            // Non-leaf cells start with an empty mask; interface traces are
            // activated in step 2.
            rMask.extents.fill(0);
            return;
        } // if non-leaf

        const unsigned degree = _degrees[cell];
        const Size extent = static_cast<Size>(degree) + 1;

        std::array<Size, Dim> extents;
        extents.fill(extent);
        rMask.extents = extents;
        const Size entryCount = impl::tensorSize<Dim>(extents);
        CIE_CHECK(entryCount <= rMask.data.size(),
                  "Mask storage is too small for the cell's degree")
        std::fill_n(rMask.data.begin(), entryCount, std::uint8_t(1));
    });
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::propagate(std::uint8_t op, bool sameLevelOnly) {
    const bool isOr = op != 0;

    this->tree().forEachCell([this, isOr, sameLevelOnly](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            const BoundaryID boundary(axis, true);
            const CellIndex neighbor = this->tree().getNeighbor(cell, boundary);

            if (!this->tree().isValid(neighbor))
                continue;

            if (sameLevelOnly &&
                this->tree().getLevel(cell) != this->tree().getLevel(neighbor))
                continue;

            if (neighbor == cell)
                continue;

            Mask& rLeft = _masks[cell];
            Mask& rRight = _masks[neighbor];

            // Tangential extents are shared by both sides. Missing entries are
            // false, but never implicitly true.
            Extents leftExtents = rLeft.extents;
            Extents rightExtents = rRight.extents;
            Extents tangentialExtents = leftExtents;
            for (unsigned otherAxis = 0; otherAxis < Dim; ++otherAxis) {
                if (otherAxis == axis)
                    continue;
                tangentialExtents[otherAxis] =
                    std::max(leftExtents[otherAxis], rightExtents[otherAxis]);
            } // for otherAxis

            const Size tangentialSize = [&]() {
                Size size = 1;
                for (unsigned otherAxis = 0; otherAxis < Dim; ++otherAxis)
                    if (otherAxis != axis)
                        size *= tangentialExtents[otherAxis];
                return size;
            }();
            if (tangentialSize == 0)
                continue;

            if (isOr) {
                // Grow both masks so that the interface slabs exist.
                leftExtents[axis] = std::max<Size>(leftExtents[axis], 2);
                rightExtents[axis] = std::max<Size>(rightExtents[axis], 1);
                for (unsigned otherAxis = 0; otherAxis < Dim; ++otherAxis) {
                    if (otherAxis == axis)
                        continue;
                    leftExtents[otherAxis] = tangentialExtents[otherAxis];
                    rightExtents[otherAxis] = tangentialExtents[otherAxis];
                } // for otherAxis
                rLeft.resize(leftExtents);
                rRight.resize(rightExtents);
            } // if isOr

            Extents index{};
            for (Size iTangential = 0; iTangential < tangentialSize;
                 ++iTangential) {
                // Decode the tangential index into the axes other than @p axis.
                Size buffer = iTangential;
                for (unsigned otherAxis = Dim; otherAxis-- > 0;) {
                    if (otherAxis == axis)
                        continue;
                    index[otherAxis] = buffer % tangentialExtents[otherAxis];
                    buffer /= tangentialExtents[otherAxis];
                } // for otherAxis

                Extents leftIndex = index;
                Extents rightIndex = index;
                leftIndex[axis] = 1;
                rightIndex[axis] = 0;

                const bool leftActive = rLeft.get(leftIndex);
                const bool rightActive = rRight.get(rightIndex);
                const bool result = isOr ? (leftActive || rightActive)
                                         : (leftActive && rightActive);

                if (rLeft.get(leftIndex) != result)
                    rLeft.at(leftIndex) = result ? 1 : 0;
                if (rRight.get(rightIndex) != result)
                    rRight.at(rightIndex) = result ? 1 : 0;
            } // for iTangential
        } // for axis
    });
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::deactivateInternalBoundaries() {
    this->tree().forEachCell([this](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            for (unsigned side = 0; side < 2; ++side) {
                const CellIndex neighbor =
                    this->tree().getNeighbor(cell, BoundaryID(axis, side != 0));

                if (!this->tree().isValid(neighbor))
                    continue;

                // Only internal boundaries, i.e. level jumps.
                if (this->tree().getLevel(cell) ==
                    this->tree().getLevel(neighbor))
                    continue;

                Mask& rMask = _masks[cell];
                if (rMask.extents[axis] <= side)
                    continue;

                Extents index{};
                const Size entryCount = rMask.size();
                for (Size iEntry = 0; iEntry < entryCount; ++iEntry) {
                    index = impl::tensorDecode<Dim>(rMask.extents, iEntry);
                    if (index[axis] == side)
                        rMask.data[iEntry] = 0;
                } // for iEntry
            } // for side
        } // for axis
    });
}

template <unsigned Dim, concepts::Integer TIndex>
void HpSpace<Dim, TIndex>::buildLocationMatrices() {
    const Size cellCount = _masks.size();

    // Assign a unique temporary ID to every tensor entry. Inactive entries
    // also consume IDs, which keeps the construction equivalent to the
    // reference implementation.
    Size temporaryCount = 0;
    for (Size cell = 0; cell < cellCount; ++cell) {
        LocationMatrix& rLocations = _locations[cell];
        const Size entryCount = _masks[cell].size();
        rLocations.extents = _masks[cell].extents;
        CIE_CHECK(entryCount <= rLocations.data.size(),
                  "Location storage is too small for the cell's mask")
        std::iota(rLocations.data.begin(),
                  rLocations.data.begin() + entryCount,
                  temporaryCount);
        temporaryCount += entryCount;
    } // for cell

    // Union-find over temporary IDs.
    std::vector<Size> parents(temporaryCount);
    std::iota(parents.begin(), parents.end(), Size(0));

    const auto find = [&parents](Size id) {
        Size root = id;
        while (parents[root] != root)
            root = parents[root];
        while (parents[id] != id) {
            const Size next = parents[id];
            parents[id] = root;
            id = next;
        }
        return root;
    };

    const auto unite = [&parents, &find](Size left, Size right) {
        left = find(left);
        right = find(right);
        if (left != right)
            parents[right] = left;
    };

    // Connect active entries across same-level interfaces. Never connect a cell
    // to its parent.
    this->tree().forEachCell([this, &unite](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            const CellIndex neighbor =
                this->tree().getNeighbor(cell, BoundaryID(axis, true));

            if (!this->tree().isValid(neighbor))
                continue;
            if (this->tree().getLevel(cell) != this->tree().getLevel(neighbor))
                continue;
            if (neighbor == cell)
                continue;

            const Mask& rLeftMask = _masks[cell];
            const Mask& rRightMask = _masks[neighbor];
            const LocationMatrix& rLeftLocations = _locations[cell];
            const LocationMatrix& rRightLocations = _locations[neighbor];

            Extents tangentialExtents = rLeftMask.extents;
            for (unsigned otherAxis = 0; otherAxis < Dim; ++otherAxis) {
                if (otherAxis == axis)
                    continue;
                tangentialExtents[otherAxis] =
                    std::max(rLeftMask.extents[otherAxis],
                             rRightMask.extents[otherAxis]);
            } // for otherAxis

            Extents index{};
            const Size tangentialSize = [&]() {
                Size size = 1;
                for (unsigned otherAxis = 0; otherAxis < Dim; ++otherAxis)
                    if (otherAxis != axis)
                        size *= tangentialExtents[otherAxis];
                return size;
            }();
            for (Size iTangential = 0; iTangential < tangentialSize;
                 ++iTangential) {
                Size buffer = iTangential;
                for (unsigned otherAxis = Dim; otherAxis-- > 0;) {
                    if (otherAxis == axis)
                        continue;
                    index[otherAxis] = buffer % tangentialExtents[otherAxis];
                    buffer /= tangentialExtents[otherAxis];
                } // for otherAxis

                Extents leftIndex = index;
                Extents rightIndex = index;
                leftIndex[axis] = 1;
                rightIndex[axis] = 0;

                if (!rLeftMask.get(leftIndex) || !rRightMask.get(rightIndex))
                    continue;

                unite(rLeftLocations.get(leftIndex),
                      rRightLocations.get(rightIndex));
            } // for iTangential
        } // for axis
    });

    // Compact the active entries into global DoFs.
    std::vector<Size> rootToDof(temporaryCount, invalidIndex);
    _dofCount = 0;

    for (Size cell = 0; cell < cellCount; ++cell) {
        const Mask& rMask = _masks[cell];
        LocationMatrix& rLocations = _locations[cell];

        for (Size iEntry = 0; iEntry < rMask.size(); ++iEntry) {
            if (!rMask.data[iEntry]) {
                rLocations.data[iEntry] = invalidIndex;
                continue;
            } // if inactive

            const Size root = find(rLocations.data[iEntry]);
            if (rootToDof[root] == invalidIndex) {
                rootToDof[root] = _dofCount++;
                const auto index = impl::tensorDecode<Dim>(
                    rMask.extents,
                    iEntry);
                const Size order = std::max<Size>(
                    *std::max_element(index.begin(), index.end()),
                    1ul);
                _dofOrderStorage[rootToDof[root]] =
                    static_cast<std::uint8_t>(order);
            } // if new dof
            rLocations.data[iEntry] = rootToDof[root];
        } // for iEntry
    } // for cell
}

} // namespace cie::fem

#endif
