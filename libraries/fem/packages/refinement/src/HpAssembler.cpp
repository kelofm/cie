// --- FEM Includes ---
#include "packages/refinement/inc/HpAssembler.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cstdint>
#include <format>
#include <memory>
#include <numeric>
#include <vector>

namespace cie::fem {

namespace impl {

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

template <unsigned Dim, concepts::Integer TIndex>
struct HpAssembler<Dim, TIndex>::Impl {
    using Tree = typename HpAssembler<Dim, TIndex>::Tree;

    using CellIndex = typename HpAssembler<Dim, TIndex>::CellIndex;

    using Mask = typename HpAssembler<Dim, TIndex>::Mask;

    using Extents = typename HpAssembler<Dim, TIndex>::Extents;

    using LocationMatrix = typename HpAssembler<Dim, TIndex>::LocationMatrix;

    static constexpr inline const Size invalidIndex =
        HpAssembler<Dim, TIndex>::invalidIndex;

    Ptr<const Tree> pTree = nullptr;

    std::span<Mask> masks;

    std::span<LocationMatrix> locations;

    std::span<std::uint8_t> maskStorage;

    std::span<Size> locationStorage;

    std::span<std::uint8_t> dofOrderStorage;

    Size dofCount = 0;

    void buildMasks();

    void propagate(std::uint8_t op, bool sameLevelOnly);

    void deactivateInternalBoundaries();

    void buildLocationMatrices();

    void rebuild();
}; // struct HpAssembler::Impl

template <unsigned Dim, concepts::Integer TIndex>
void HpAssembler<Dim, TIndex>::Impl::buildMasks() {
    pTree->forEachCell([this](CellIndex cell) {
        Mask& rMask = masks[cell];

        if (!pTree->isLeaf(cell)) {
            // Non-leaf cells start with an empty mask; interface traces are
            // activated in step 2.
            rMask.extents.fill(0);
            return;
        } // if non-leaf

        const unsigned degree = pTree->getDegree(cell);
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
void HpAssembler<Dim, TIndex>::Impl::propagate(std::uint8_t op,
                                               bool sameLevelOnly) {
    const bool isOr = op != 0;

    pTree->forEachCell([this, isOr, sameLevelOnly](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            const BoundaryID boundary(axis, true);
            const CellIndex neighbor = pTree->getNeighbor(cell, boundary);

            if (!pTree->isValid(neighbor))
                continue;

            if (sameLevelOnly &&
                pTree->getLevel(cell) != pTree->getLevel(neighbor))
                continue;

            if (neighbor == cell)
                continue;

            Mask& rLeft = masks[cell];
            Mask& rRight = masks[neighbor];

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
void HpAssembler<Dim, TIndex>::Impl::deactivateInternalBoundaries() {
    pTree->forEachCell([this](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            for (unsigned side = 0; side < 2; ++side) {
                const CellIndex neighbor =
                    pTree->getNeighbor(cell, BoundaryID(axis, side != 0));

                if (!pTree->isValid(neighbor))
                    continue;

                // Only internal boundaries, i.e. level jumps.
                if (pTree->getLevel(cell) == pTree->getLevel(neighbor))
                    continue;

                Mask& rMask = masks[cell];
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
void HpAssembler<Dim, TIndex>::Impl::buildLocationMatrices() {
    const Size cellCount = masks.size();

    // Assign a unique temporary ID to every tensor entry. Inactive entries
    // also consume IDs, which keeps the construction equivalent to the
    // reference implementation.
    Size temporaryCount = 0;
    for (Size cell = 0; cell < cellCount; ++cell) {
        LocationMatrix& rLocations = locations[cell];
        const Size entryCount = masks[cell].size();
        rLocations.extents = masks[cell].extents;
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
    pTree->forEachCell([this, &unite](CellIndex cell) {
        for (unsigned axis = 0; axis < Dim; ++axis) {
            const CellIndex neighbor =
                pTree->getNeighbor(cell, BoundaryID(axis, true));

            if (!pTree->isValid(neighbor))
                continue;
            if (pTree->getLevel(cell) != pTree->getLevel(neighbor))
                continue;
            if (neighbor == cell)
                continue;

            const Mask& rLeftMask = masks[cell];
            const Mask& rRightMask = masks[neighbor];
            const LocationMatrix& rLeftLocations = locations[cell];
            const LocationMatrix& rRightLocations = locations[neighbor];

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
    dofCount = 0;

    for (Size cell = 0; cell < cellCount; ++cell) {
        const Mask& rMask = masks[cell];
        LocationMatrix& rLocations = locations[cell];

        for (Size iEntry = 0; iEntry < rMask.size(); ++iEntry) {
            if (!rMask.data[iEntry]) {
                rLocations.data[iEntry] = invalidIndex;
                continue;
            } // if inactive

            const Size root = find(rLocations.data[iEntry]);
            if (rootToDof[root] == invalidIndex) {
                rootToDof[root] = dofCount++;
                const auto index =
                    impl::tensorDecode<Dim>(rMask.extents, iEntry);
                const Size order = std::max<Size>(
                    *std::max_element(index.begin(), index.end()),
                    1ul);
                dofOrderStorage[rootToDof[root]] =
                    static_cast<std::uint8_t>(order);
            } // if new dof
            rLocations.data[iEntry] = rootToDof[root];
        } // for iEntry
    } // for cell
}

template <unsigned Dim, concepts::Integer TIndex>
void HpAssembler<Dim, TIndex>::Impl::rebuild() {
    CIE_BEGIN_EXCEPTION_TRACING

    CIE_CHECK(pTree != nullptr, "The DoF assignment has no refinement tree")

    const Size cellCount = pTree->cellCount();

    // The public cell numbering must be dense.
    Size maxIndex = 0;
    pTree->forEachCell([&maxIndex](CellIndex cell) {
        maxIndex = std::max(maxIndex, cell + 1);
    });
    CIE_CHECK(maxIndex == cellCount,
              "HpAssembler requires a compact cell numbering; call "
              "HpForest::renumber after derefinement")

    CIE_CHECK(
        masks.size() == cellCount,
        std::format("expecting {} masks, but got {}", cellCount, masks.size()))
    CIE_CHECK(locations.size() == cellCount,
              std::format("expecting {} location matrices, but got {}",
                          cellCount,
                          locations.size()))

    const Size capacity = HpAssembler<Dim, TIndex>::requiredStorageSize(*pTree);
    CIE_CHECK(maskStorage.size() >= cellCount * capacity,
              std::format("mask storage needs at least {} entries, but got {}",
                          cellCount * capacity,
                          maskStorage.size()))
    CIE_CHECK(
        locationStorage.size() >= cellCount * capacity,
        std::format("location storage needs at least {} entries, but got {}",
                    cellCount * capacity,
                    locationStorage.size()))
    CIE_CHECK(
        dofOrderStorage.size() >= cellCount * capacity,
        std::format("DoF order storage needs at least {} entries, but got {}",
                    cellCount * capacity,
                    dofOrderStorage.size()))

    // Bind each mask/location matrix to its slice of the external arrays.
    for (Size iCell = 0; iCell < cellCount; ++iCell) {
        Mask& rMask = masks[iCell];
        rMask.extents.fill(0);
        rMask.data = maskStorage.subspan(iCell * capacity, capacity);

        LocationMatrix& rLocations = locations[iCell];
        rLocations.extents.fill(0);
        rLocations.data = locationStorage.subspan(iCell * capacity, capacity);
    } // for iCell

    dofCount = 0;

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
HpAssembler<Dim, TIndex>::HpAssembler(Ref<const Tree> rTree,
                                      std::span<Mask> masks,
                                      std::span<LocationMatrix> locations,
                                      std::span<std::uint8_t> maskStorage,
                                      std::span<Size> locationStorage,
                                      std::span<std::uint8_t> dofOrderStorage)
    : _pImpl(new Impl) {
    _pImpl->pTree = &rTree;
    _pImpl->masks = masks;
    _pImpl->locations = locations;
    _pImpl->maskStorage = maskStorage;
    _pImpl->locationStorage = locationStorage;
    _pImpl->dofOrderStorage = dofOrderStorage;
    this->rebuild();
}

template <unsigned Dim, concepts::Integer TIndex>
HpAssembler<Dim, TIndex>::HpAssembler(HpAssembler&&) noexcept = default;

template <unsigned Dim, concepts::Integer TIndex>
HpAssembler<Dim, TIndex>::HpAssembler(const HpAssembler& rRhs) {
    if (rRhs._pImpl)
        _pImpl = std::make_unique<Impl>(*rRhs._pImpl);
}

template <unsigned Dim, concepts::Integer TIndex>
HpAssembler<Dim, TIndex>&
HpAssembler<Dim, TIndex>::operator=(HpAssembler&&) noexcept = default;

template <unsigned Dim, concepts::Integer TIndex>
HpAssembler<Dim, TIndex>&
HpAssembler<Dim, TIndex>::operator=(const HpAssembler& rRhs) {
    if (this != &rRhs) {
        if (rRhs._pImpl) {
            if (_pImpl)
                *_pImpl = *rRhs._pImpl;
            else
                _pImpl = std::make_unique<Impl>(*rRhs._pImpl);
        } else {
            _pImpl.reset();
        }
    }
    return *this;
}

template <unsigned Dim, concepts::Integer TIndex>
HpAssembler<Dim, TIndex>::~HpAssembler() = default;

template <unsigned Dim, concepts::Integer TIndex>
const typename HpAssembler<Dim, TIndex>::Tree&
HpAssembler<Dim, TIndex>::tree() const {
    CIE_CHECK(_pImpl != nullptr && _pImpl->pTree != nullptr,
              "The DoF assignment has no refinement tree")
    return *_pImpl->pTree;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpAssembler<Dim, TIndex>::cellCount() const {
    return this->tree().cellCount();
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpAssembler<Dim, TIndex>::leafCount() const {
    Size count = 0;
    this->tree().forEachLeaf([&count](CellIndex) noexcept { ++count; });
    return count;
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpAssembler<Dim, TIndex>::degree(CellIndex cell) const {
    return this->tree().getDegree(cell);
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpAssembler<Dim, TIndex>::Mask&
HpAssembler<Dim, TIndex>::mask(CellIndex cell) const {
    CIE_CHECK(_pImpl != nullptr, "The DoF assignment has no refinement tree")
    CIE_OUT_OF_RANGE_CHECK(cell < _pImpl->masks.size())
    return _pImpl->masks[cell];
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpAssembler<Dim, TIndex>::LocationMatrix&
HpAssembler<Dim, TIndex>::locations(CellIndex cell) const {
    CIE_CHECK(_pImpl != nullptr, "The DoF assignment has no refinement tree")
    CIE_OUT_OF_RANGE_CHECK(cell < _pImpl->locations.size())
    return _pImpl->locations[cell];
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpAssembler<Dim, TIndex>::dofCount() const noexcept {
    return _pImpl ? _pImpl->dofCount : 0ul;
}

template <unsigned Dim, concepts::Integer TIndex>
std::span<const std::uint8_t>
HpAssembler<Dim, TIndex>::dofOrders() const noexcept {
    if (!_pImpl)
        return {};
    return _pImpl->dofOrderStorage.first(_pImpl->dofCount);
}

template <unsigned Dim, concepts::Integer TIndex>
bool HpAssembler<Dim, TIndex>::isActive(CellIndex cell,
                                        Ref<const Extents> rIndex) const noexcept {
    if (!_pImpl || cell >= _pImpl->masks.size())
        return false;
    return _pImpl->masks[cell].get(rIndex);
}

template <unsigned Dim, concepts::Integer TIndex>
std::vector<typename HpAssembler<Dim, TIndex>::CellIndex>
HpAssembler<Dim, TIndex>::getChain(CellIndex leaf) const {
    std::vector<CellIndex> chain;
    CellIndex cell = leaf;
    while (cell != Tree::invalidCellIndex) {
        chain.push_back(cell);
        cell = this->tree().getParent(cell);
    }
    return chain;
}

template <unsigned Dim, concepts::Integer TIndex>
std::vector<Size>
HpAssembler<Dim, TIndex>::getLocationMap(CellIndex leaf) const {
    CIE_CHECK(this->tree().isLeaf(leaf),
              "Location maps are only defined for leaves")

    std::vector<Size> map;
    for (const CellIndex cell : this->getChain(leaf)) {
        const Mask& rMask = _pImpl->masks[cell];
        const LocationMatrix& rLocations = _pImpl->locations[cell];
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
void HpAssembler<Dim, TIndex>::rebuild() {
    CIE_CHECK(_pImpl != nullptr, "The DoF assignment has no refinement tree")
    _pImpl->rebuild();
}

template void impl::resizeTensor<std::uint8_t, 1>(
    Ref<std::array<Size, 1>>,
    std::span<std::uint8_t>,
    Ref<const std::array<Size, 1>>,
    std::uint8_t);

template void impl::resizeTensor<std::uint8_t, 2>(
    Ref<std::array<Size, 2>>,
    std::span<std::uint8_t>,
    Ref<const std::array<Size, 2>>,
    std::uint8_t);

template void impl::resizeTensor<std::uint8_t, 3>(
    Ref<std::array<Size, 3>>,
    std::span<std::uint8_t>,
    Ref<const std::array<Size, 3>>,
    std::uint8_t);

template class HpAssembler<1, std::uint32_t>;

template class HpAssembler<2, std::uint32_t>;

template class HpAssembler<3, std::uint32_t>;

} // namespace cie::fem
