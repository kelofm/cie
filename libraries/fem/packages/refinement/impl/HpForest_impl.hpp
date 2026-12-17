#ifndef CIE_FEM_REFINEMENT_HP_FOREST_IMPL_HPP
#define CIE_FEM_REFINEMENT_HP_FOREST_IMPL_HPP

// --- FEM Includes ---
#include "packages/refinement/inc/HpForest.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

namespace cie::fem {

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>::Interface::Interface() noexcept
    : neighbor(invalidIndex) {}

template <unsigned Dim, concepts::Integer TIndex>
template <class TFunctor>
void HpForest<Dim, TIndex>::forEachCell(TFunctor&& rFunctor) const {
    const auto cells = this->cellRefs();

    for (CellIndex cell = 0; cell < cells.size(); ++cell) {
        if (cells[cell].isValid())
            rFunctor(cell);
    }
}

template <unsigned Dim, concepts::Integer TIndex>
template <class TFunctor>
void HpForest<Dim, TIndex>::forEachLeaf(TFunctor&& rFunctor) const {
    const auto cells = this->cellRefs();
    const auto trees = this->trees();

    for (CellIndex cell = 0; cell < cells.size(); ++cell) {
        const CellRef& rCell = cells[cell];
        if (!rCell.isValid())
            continue;
        const Node& rNode = *(trees[rCell.base].begin() + rCell.node);
        if (rNode.isLeaf())
            rFunctor(cell);
    }
}

template <unsigned Dim, concepts::Integer TIndex>
template <class TFunctor>
void HpForest<Dim, TIndex>::forEachLeafDescendant(CellIndex cell,
                                                  TFunctor&& rFunctor) const {
    const auto cells = this->cellRefs();
    CIE_OUT_OF_RANGE_CHECK(cell < cells.size())
    const CellRef ref = cells[cell];
    CIE_CHECK(ref.isValid(), "Invalid or derefined cell index")

    const auto trees = this->trees();
    const auto nodeToCell = this->nodeToCell();
    const auto visit = [&rFunctor, ref, trees, nodeToCell](
                           auto&& rVisit,
                           Index nodeIndex) -> void {
        const Node& rNode = *(trees[ref.base].begin() + nodeIndex);
        if (rNode.isLeaf()) {
            const auto& rMapping = nodeToCell[ref.base];
            CIE_OUT_OF_RANGE_CHECK(nodeIndex < rMapping.size())
            const CellIndex cellIndex = rMapping[nodeIndex];
            CIE_CHECK(cellIndex != invalidCellIndex,
                      "The requested node is not part of the current cell "
                      "numbering")
            rFunctor(cellIndex);
            return;
        }

        const Index childBegin = rNode.getChildBegin();
        for (Size iChild = 0; iChild < ChildrenPerNode; ++iChild)
            rVisit(rVisit, static_cast<Index>(childBegin + iChild));
    };
    visit(visit, ref.node);
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::getAxisCoordinate(Size trace,
                                              unsigned level,
                                              unsigned axis) noexcept {
    Size coordinate = 0;

    for (unsigned iLevel = 1; iLevel <= level; ++iLevel)
        coordinate |= ((trace >> ((iLevel - 1) * Dim + axis)) & Size(1))
                      << (level - iLevel);

    return coordinate;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::replaceAxisCoordinate(Size trace,
                                                  unsigned level,
                                                  unsigned axis,
                                                  Size coordinate) noexcept {
    Size axisMask = 0;

    for (unsigned iLevel = 1; iLevel <= level; ++iLevel)
        axisMask |= Size(1) << ((iLevel - 1) * Dim + axis);

    Size result = trace & ~axisMask;

    for (unsigned iLevel = 1; iLevel <= level; ++iLevel) {
        if ((coordinate >> (level - iLevel)) & Size(1))
            result |= Size(1) << ((iLevel - 1) * Dim + axis);
    }

    return result;
}

} // namespace cie::fem

#endif
