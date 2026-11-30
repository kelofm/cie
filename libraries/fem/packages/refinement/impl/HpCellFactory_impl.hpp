#ifndef CIE_FEM_REFINEMENT_HP_CELL_FACTORY_IMPL_HPP
#define CIE_FEM_REFINEMENT_HP_CELL_FACTORY_IMPL_HPP

// --- FEM Includes ---
#include "packages/maths/inc/Polynomial.hpp"
#include "packages/refinement/inc/HpCellFactory.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <format>
#include <vector>

namespace cie::fem {

template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex,
          class TData>
HpCellFactory<Dim, TReferenceAnsatz, TSpatialTransform, TIndex, TData>::
    HpCellFactory(Ref<const Space> rSpace,
                  Ref<const Ansatz> rReferenceAnsatz,
                  std::span<const Corners> baseCorners,
                  std::size_t componentCount)
    : _pSpace(&rSpace)
    , _pReferenceAnsatz(&rReferenceAnsatz)
    , _baseCorners(baseCorners)
    , _componentCount(componentCount) {
    CIE_CHECK(0 < _componentCount,
              "A finite-element field must have at least one component")
    CIE_CHECK(
        _pSpace->tree().baseCellCount() <= _baseCorners.size(),
        std::format("expecting at least {} base cell corner pairs, but got {}",
                    _pSpace->tree().baseCellCount(),
                    _baseCorners.size()))
}

template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex,
          class TData>
std::pair<typename HpCellFactory<Dim,
                                 TReferenceAnsatz,
                                 TSpatialTransform,
                                 TIndex,
                                 TData>::Ansatz,
          typename HpCellFactory<Dim,
                                 TReferenceAnsatz,
                                 TSpatialTransform,
                                 TIndex,
                                 TData>::Cell>
HpCellFactory<Dim, TReferenceAnsatz, TSpatialTransform, TIndex, TData>::
    makeCell(CellIndex leaf, AnsatzID ansatzID) const {
    CIE_BEGIN_EXCEPTION_TRACING

    CIE_CHECK(_pSpace != nullptr, "The cell factory has no DoF assignment")
    CIE_CHECK(_pReferenceAnsatz != nullptr,
              "The cell factory has no reference ansatz")

    const auto& rTree = _pSpace->tree();
    CIE_CHECK(rTree.isLeaf(leaf), "Hp cells can only be built for leaves")

    const auto referenceSet = _pReferenceAnsatz->ansatzSet(0ul);
    CIE_CHECK(!referenceSet.empty(),
              "The reference ansatz must contain at least one function")

    const auto chain = _pSpace->getChain(leaf);
    const auto leafBox = rTree.getReferenceBox(leaf);

    // Collect the number of functions contributed by every chain level.
    std::vector<Size> blockOffsets;
    std::vector<Size> blockCounts;
    blockOffsets.reserve(chain.size());
    blockCounts.reserve(chain.size());

    Size axisSize = 0ul;
    for (const auto cell : chain) {
        Size blockCount = static_cast<Size>(_pSpace->degree(cell)) + 1ul;
        const auto& rMask = _pSpace->mask(cell);
        for (unsigned axis = 0u; axis < Dim; ++axis)
            blockCount = std::max(blockCount, rMask.extents[axis]);

        CIE_CHECK(blockCount <= referenceSet.size(),
                  std::format("the reference ansatz has {} functions, but {} "
                              "are required for a chain cell",
                              referenceSet.size(),
                              blockCount))

        blockOffsets.push_back(axisSize);
        blockCounts.push_back(blockCount);
        axisSize += blockCount;
    } // for cell

    // Build the per-axis transformed function sets.
    using AnsatzSet = typename TReferenceAnsatz::AnsatzSet;
    const auto allocator = _pReferenceAnsatz->get_allocator();

    std::array<AnsatzSet, Dim> axisSets;
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        axisSets[axis] = AnsatzSet(allocator);
        axisSets[axis].reserve(axisSize);
    } // for axis

    for (Size iBlock = 0ul; iBlock < chain.size(); ++iBlock) {
        const auto cell = chain[iBlock];
        const auto cellBox = rTree.getReferenceBox(cell);

        std::array<Value, Dim> scale, offset;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            scale[axis] = static_cast<Value>(leafBox.lengths()[axis] /
                                             cellBox.lengths()[axis]);
            offset[axis] = static_cast<Value>(
                2.0 * (leafBox.base()[axis] - cellBox.base()[axis]) /
                    cellBox.lengths()[axis] +
                static_cast<double>(scale[axis]) - 1.0);
        } // for axis

        for (unsigned axis = 0u; axis < Dim; ++axis)
            for (Size iFunction = 0ul; iFunction < blockCounts[iBlock];
                 ++iFunction)
                axisSets[axis].emplace_back(maths::composeAffine(
                    referenceSet[iFunction], scale[axis], offset[axis]));
    } // for iBlock

    Ansatz ansatz(std::move(axisSets));

    // Collect the active tensor entries over the flat function index space.
    typename Space::Extents shape;
    shape.fill(axisSize);
    typename Cell::ActiveMask activeMask(shape);

    for (Size iBlock = 0ul; iBlock < chain.size(); ++iBlock) {
        const auto cell = chain[iBlock];
        const auto& rMask = _pSpace->mask(cell);
        const auto blockOffset = blockOffsets[iBlock];

        for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
            const auto localIndex = Space::decodeIndex(rMask.extents, iFlat);
            if (!rMask.get(localIndex))
                continue;

            typename Space::Extents globalIndex;
            for (unsigned axis = 0u; axis < Dim; ++axis)
                globalIndex[axis] = blockOffset + localIndex[axis];

            activeMask.set(Space::flatIndex(shape, globalIndex), true);
        } // for iFlat
    } // for iBlock

    // Build the dense local-to-global map and per-entry order labels.
    Size entryCount = 1ul;
    for (unsigned axis = 0u; axis < Dim; ++axis)
        entryCount *= shape[axis];
    std::vector<Size> dofs(entryCount, Space::invalidIndex);
    std::vector<std::uint8_t> orders(entryCount, std::uint8_t(0xFFu));

    const auto findBlock = [&](Size coordinate) -> Size {
        for (Size iBlock = 0ul; iBlock < blockOffsets.size(); ++iBlock)
            if (coordinate < blockOffsets[iBlock] + blockCounts[iBlock])
                return iBlock;
        return Space::invalidIndex;
    };

    for (Size iFlat = 0ul; iFlat < dofs.size(); ++iFlat) {
        const auto globalIndex = Space::decodeIndex(shape, iFlat);

        Size iBlock = findBlock(globalIndex.front());
        if (iBlock == Space::invalidIndex)
            continue;

        bool sameBlock = true;
        for (unsigned axis = 1u; axis < Dim; ++axis)
            sameBlock = sameBlock && findBlock(globalIndex[axis]) == iBlock;
        if (!sameBlock)
            continue;

        typename Space::Extents localIndex;
        for (unsigned axis = 0u; axis < Dim; ++axis)
            localIndex[axis] = globalIndex[axis] - blockOffsets[iBlock];

        const auto cell = chain[iBlock];
        const auto& rMask = _pSpace->mask(cell);
        if (!rMask.get(localIndex))
            continue;

        dofs[iFlat] = _pSpace->locations(cell).get(localIndex);
        orders[iFlat] = static_cast<std::uint8_t>(std::max<Size>(
            *std::max_element(localIndex.begin(), localIndex.end()), 1ul));
    } // for iFlat

    dofs =
        ComponentDofLayout(_pSpace->dofCount(), _componentCount)
            .expandDofs(std::span<const std::size_t>(dofs.data(), dofs.size()));

    // Build the spatial transform from the base cell's physical corners.
    const auto baseCell = rTree.getBaseCell(leaf);
    CIE_OUT_OF_RANGE_CHECK(baseCell < _baseCorners.size())

    Corners corners;
    const auto referenceBox = rTree.getReferenceBox(leaf);
    for (unsigned axis = 0u; axis < Dim; ++axis) {
        const Value baseCoordinate = _baseCorners[baseCell][0][axis];
        const Value length = _baseCorners[baseCell][1][axis] - baseCoordinate;
        corners[0][axis] = static_cast<Value>(
            baseCoordinate + referenceBox.base()[axis] * length);
        corners[1][axis] =
            static_cast<Value>(baseCoordinate + (referenceBox.base()[axis] +
                                                 referenceBox.lengths()[axis]) *
                                                    length);
    } // for axis

    TSpatialTransform spatialTransform(corners.begin(), corners.end());
    const VertexID id(static_cast<std::size_t>(leaf));

    Cell cell = [&]() {
        if constexpr (std::is_void_v<TData>) {
            return Cell(id,
                        ansatzID,
                        OrientedAxes<Dim>(),
                        std::move(spatialTransform),
                        std::move(activeMask),
                        std::move(dofs),
                        std::move(orders),
                        leaf);
        } else {
            return Cell(id,
                        ansatzID,
                        OrientedAxes<Dim>(),
                        std::move(spatialTransform),
                        TData{},
                        std::move(activeMask),
                        std::move(dofs),
                        std::move(orders),
                        leaf);
        }
    }();

    return {std::move(ansatz), std::move(cell)};

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex,
          class TData>
typename HpCellFactory<Dim,
                       TReferenceAnsatz,
                       TSpatialTransform,
                       TIndex,
                       TData>::Output
HpCellFactory<Dim, TReferenceAnsatz, TSpatialTransform, TIndex, TData>::
    makeCells() const {
    CIE_BEGIN_EXCEPTION_TRACING

    Output output;
    const Size leafCount = _pSpace->leafCount();
    output.ansatzes.reserve(leafCount);
    output.cells.reserve(leafCount);

    _pSpace->tree().forEachLeaf([this, &output](CellIndex leaf) {
        const AnsatzID ansatzID(static_cast<unsigned>(output.ansatzes.size()));
        auto [ansatz, cell] = this->makeCell(leaf, ansatzID);
        output.ansatzes.emplace_back(std::move(ansatz));
        output.cells.emplace_back(std::move(cell));
    });

    return output;

    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem

#endif
