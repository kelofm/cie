// --- FEM Includes ---
#include "packages/refinement/inc/HpForest.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <cstdint>
#include <iterator>
#include <memory>
#include <stack>
#include <vector>

namespace cie::fem {

template <unsigned Dim, concepts::Integer TIndex>
struct HpForest<Dim, TIndex>::Impl {
    using Tree = typename HpForest<Dim, TIndex>::Tree;

    using Node = typename HpForest<Dim, TIndex>::Node;

    using Index = typename HpForest<Dim, TIndex>::Index;

    using CellIndex = typename HpForest<Dim, TIndex>::CellIndex;

    using Interface = typename HpForest<Dim, TIndex>::Interface;

    using CellRef = typename HpForest<Dim, TIndex>::CellRef;

    DynamicArray<Tree> trees;

    DynamicArray<Interface> interfaces;

    /// @brief Maps a dense cell index to its base cell and node index.
    DynamicArray<CellRef> cells;

    /// @brief Maps node indices of each base cell to their dense cell index.
    DynamicArray<DynamicArray<CellIndex>> nodeToCell;

    Size liveCells = 0;

    [[nodiscard]] static Size interfaceIndex(Index base,
                                             BoundaryID boundary) noexcept;

    [[nodiscard]] const Tree& getTree(Index base) const;

    [[nodiscard]] Tree& getTree(Index base);

    [[nodiscard]] const Node& getNodeByIndex(Index base, Index node) const;

    [[nodiscard]] Node& getNodeByIndex(Index base, Index node);

    [[nodiscard]] const Node& getNode(CellIndex cell) const;

    [[nodiscard]] Node& getNode(CellIndex cell);

    [[nodiscard]] CellRef getCellRef(CellIndex cell) const;

    /// @brief Dense index of a live node.
    [[nodiscard]] CellIndex getCellIndex(Index base, Index node) const;

    /// @brief Walk down from @p node along @p trace as far as possible.
    /// @details Stops early and returns the leaf at the end of the traversable
    ///          path if the subtree is not refined down to @p targetLevel.
    [[nodiscard]] Index descend(Index base,
                                Index node,
                                unsigned nodeLevel,
                                unsigned targetLevel,
                                Size trace) const;

    [[nodiscard]] CellIndex crossBaseNeighbor(CellIndex cell,
                                              BoundaryID boundary,
                                              Size trace,
                                              unsigned level) const;

    /// @brief Map a trace at @p level across a base cell face.
    [[nodiscard]] static Size
    mapTrace(Size trace, unsigned level, BoundaryID boundary);
}; // struct HpForest::Impl

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::Impl::interfaceIndex(Index base,
                                                 BoundaryID boundary) noexcept {
    return (static_cast<Size>(base) * Dim + boundary.getDimension()) * 2 +
           static_cast<Size>(boundary.getDirection());
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpForest<Dim, TIndex>::Tree&
HpForest<Dim, TIndex>::Impl::getTree(Index base) const {
    CIE_OUT_OF_RANGE_CHECK(base < trees.size())
    return trees[base];
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Tree&
HpForest<Dim, TIndex>::Impl::getTree(Index base) {
    CIE_OUT_OF_RANGE_CHECK(base < trees.size())
    return trees[base];
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpForest<Dim, TIndex>::Node&
HpForest<Dim, TIndex>::Impl::getNodeByIndex(Index base, Index node) const {
    CIE_OUT_OF_RANGE_CHECK(base < trees.size())

    const Tree& rTree = trees[base];
    CIE_OUT_OF_RANGE_CHECK(
        node < static_cast<Index>(std::distance(rTree.begin(), rTree.end())))
    return *(rTree.begin() + node);
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Node&
HpForest<Dim, TIndex>::Impl::getNodeByIndex(Index base, Index node) {
    CIE_OUT_OF_RANGE_CHECK(base < trees.size())

    Tree& rTree = trees[base];
    CIE_OUT_OF_RANGE_CHECK(
        node < static_cast<Index>(std::distance(rTree.begin(), rTree.end())))
    return *(rTree.begin() + node);
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpForest<Dim, TIndex>::Node&
HpForest<Dim, TIndex>::Impl::getNode(CellIndex cell) const {
    const CellRef ref = this->getCellRef(cell);
    return this->getNodeByIndex(ref.base, ref.node);
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Node&
HpForest<Dim, TIndex>::Impl::getNode(CellIndex cell) {
    const CellRef ref = this->getCellRef(cell);
    return this->getNodeByIndex(ref.base, ref.node);
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellRef
HpForest<Dim, TIndex>::Impl::getCellRef(CellIndex cell) const {
    CIE_OUT_OF_RANGE_CHECK(cell < cells.size())

    const CellRef ref = cells[cell];
    CIE_CHECK(ref.isValid(), "Invalid or derefined cell index")
    return ref;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::Impl::getCellIndex(Index base, Index node) const {
    CIE_OUT_OF_RANGE_CHECK(base < nodeToCell.size())

    const auto& rMapping = nodeToCell[base];
    CIE_OUT_OF_RANGE_CHECK(node < rMapping.size())

    const CellIndex cell = rMapping[node];
    CIE_CHECK(cell != invalidCellIndex,
              "The requested node is not part of the current cell numbering")

    return cell;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Index
HpForest<Dim, TIndex>::Impl::descend(Index base,
                                     Index node,
                                     unsigned nodeLevel,
                                     unsigned targetLevel,
                                     Size trace) const {
    while (nodeLevel < targetLevel) {
        const Node& rNode = this->getNodeByIndex(base, node);

        if (rNode.isLeaf())
            break;

        const Size localIndex =
            (trace >> (nodeLevel * Dim)) & (ChildrenPerNode - 1);
        node = rNode.getChildBegin() + static_cast<Index>(localIndex);
        ++nodeLevel;
    }

    return node;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::Impl::crossBaseNeighbor(CellIndex cell,
                                               BoundaryID boundary,
                                               Size trace,
                                               unsigned level) const {
    const CellRef ref = this->getCellRef(cell);
    const Interface& rInterface =
        interfaces[interfaceIndex(ref.base, boundary)];

    if (rInterface.neighbor == invalidIndex)
        return invalidCellIndex;

    const Index iNeighbor =
        this->descend(rInterface.neighbor,
                      0,
                      0,
                      level,
                      Impl::mapTrace(trace, level, boundary));

    return this->getCellIndex(rInterface.neighbor, iNeighbor);
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::Impl::mapTrace(Size trace,
                                           unsigned level,
                                           BoundaryID boundary) {
    const Size extent = Size(1) << level;
    return HpForest<Dim, TIndex>::replaceAxisCoordinate(
        trace,
        level,
        boundary.getDimension(),
        boundary.getDirection() ? 0 : extent - 1);
}

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>::HpForest()
    : _pImpl(new Impl) {}

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>::HpForest(Size baseCellCount)
    : _pImpl(new Impl) {
    CIE_BEGIN_EXCEPTION_TRACING

    _pImpl->trees.reserve(baseCellCount);
    _pImpl->interfaces.reserve(baseCellCount * Dim * 2);
    _pImpl->nodeToCell.reserve(baseCellCount);

    for (Size iBase = 0; iBase < baseCellCount; ++iBase)
        this->addBaseCell();

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>::HpForest(HpForest&&) noexcept = default;

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>::HpForest(const HpForest& rRhs) {
    if (rRhs._pImpl)
        _pImpl = std::make_unique<Impl>(*rRhs._pImpl);
}

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>&
HpForest<Dim, TIndex>::operator=(HpForest&&) noexcept = default;

template <unsigned Dim, concepts::Integer TIndex>
HpForest<Dim, TIndex>&
HpForest<Dim, TIndex>::operator=(const HpForest& rRhs) {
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
HpForest<Dim, TIndex>::~HpForest() = default;

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Index HpForest<Dim, TIndex>::addBaseCell() {
    CIE_BEGIN_EXCEPTION_TRACING

    Impl& rImpl = *_pImpl;
    CIE_CHECK(rImpl.trees.size() < static_cast<Size>(invalidIndex),
              "Too many base cells for the selected index type")

    const Index base = static_cast<Index>(rImpl.trees.size());

    rImpl.trees.emplace_back();
    rImpl.interfaces.resize(rImpl.interfaces.size() + Dim * 2);
    rImpl.nodeToCell.emplace_back();

    auto& rMapping = rImpl.nodeToCell.back();
    rMapping.resize(1);

    const CellIndex root = rImpl.cells.size();
    rMapping[0] = root;
    rImpl.cells.emplace_back(CellRef{base, 0});
    ++rImpl.liveCells;

    return base;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
void HpForest<Dim, TIndex>::renumber() {
    CIE_BEGIN_EXCEPTION_TRACING

    Impl& rImpl = *_pImpl;
    rImpl.cells.clear();
    rImpl.liveCells = 0;

    for (Index iBase = 0; iBase < static_cast<Index>(rImpl.trees.size());
         ++iBase) {
        const Tree& rTree = rImpl.trees[iBase];
        auto& rMapping = rImpl.nodeToCell[iBase];

        rMapping.resize(std::distance(rTree.begin(), rTree.end()));
        std::fill(rMapping.begin(), rMapping.end(), invalidCellIndex);

        Index node = 0;
        for (auto itNode = rTree.begin(); itNode != rTree.end();
             ++itNode, ++node) {
            if (itNode->isNull())
                continue;

            const CellIndex cell = rImpl.cells.size();
            rMapping[node] = cell;
            rImpl.cells.emplace_back(CellRef{iBase, node});
            ++rImpl.liveCells;
        }
    }

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::baseCellCount() const noexcept {
    return _pImpl ? _pImpl->trees.size() : 0ul;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::cellCount() const noexcept {
    return _pImpl ? _pImpl->liveCells : 0ul;
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::leafCount() const {
    Size count = 0;

    this->forEachLeaf([&count](CellIndex) noexcept { ++count; });

    return count;
}

template <unsigned Dim, concepts::Integer TIndex>
Bool HpForest<Dim, TIndex>::isValid(CellIndex cell) const noexcept {
    return _pImpl && cell < _pImpl->cells.size() &&
           _pImpl->cells[cell].isValid();
}

template <unsigned Dim, concepts::Integer TIndex>
std::span<const typename HpForest<Dim, TIndex>::CellRef>
HpForest<Dim, TIndex>::cellRefs() const noexcept {
    if (!_pImpl)
        return {};
    return std::span<const CellRef>(_pImpl->cells.data(),
                                    _pImpl->cells.size());
}

template <unsigned Dim, concepts::Integer TIndex>
std::span<const typename HpForest<Dim, TIndex>::Tree>
HpForest<Dim, TIndex>::trees() const noexcept {
    if (!_pImpl)
        return {};
    return std::span<const Tree>(_pImpl->trees.data(), _pImpl->trees.size());
}

template <unsigned Dim, concepts::Integer TIndex>
std::span<const DynamicArray<typename HpForest<Dim, TIndex>::CellIndex>>
HpForest<Dim, TIndex>::nodeToCell() const noexcept {
    if (!_pImpl)
        return {};
    return std::span<const DynamicArray<CellIndex>>(
        _pImpl->nodeToCell.data(),
        _pImpl->nodeToCell.size());
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::rootCell(Index base) const {
    CIE_CHECK(_pImpl != nullptr,
              "The refinement forest has no implementation")
    return _pImpl->getCellIndex(base, 0);
}

template <unsigned Dim, concepts::Integer TIndex>
Bool HpForest<Dim, TIndex>::isLeaf(CellIndex cell) const {
    CIE_CHECK(_pImpl != nullptr,
              "The refinement forest has no implementation")
    return _pImpl->getNode(cell).isLeaf();
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::getParent(CellIndex cell) const {
    CIE_BEGIN_EXCEPTION_TRACING

    const Impl& rImpl = *_pImpl;
    const CellRef ref = rImpl.getCellRef(cell);
    const Index iParent =
        rImpl.getNodeByIndex(ref.base, ref.node).getParentIndex();

    if (iParent == invalidIndex)
        return invalidCellIndex;

    return rImpl.getCellIndex(ref.base, iParent);

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Index
HpForest<Dim, TIndex>::getBaseCell(CellIndex cell) const {
    return _pImpl->getCellRef(cell).base;
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpForest<Dim, TIndex>::getLevel(CellIndex cell) const {
    return _pImpl->getNode(cell).getLevel();
}

template <unsigned Dim, concepts::Integer TIndex>
unsigned HpForest<Dim, TIndex>::getDegree(CellIndex cell) const {
    return _pImpl->getNode(cell).getDegree();
}

template <unsigned Dim, concepts::Integer TIndex>
void HpForest<Dim, TIndex>::setDegree(CellIndex cell, unsigned degree) {
    _pImpl->getNode(cell).setDegree(degree);
}

template <unsigned Dim, concepts::Integer TIndex>
Size HpForest<Dim, TIndex>::getTrace(CellIndex cell) const {
    CIE_BEGIN_EXCEPTION_TRACING

    const Impl& rImpl = *_pImpl;
    const CellRef ref = rImpl.getCellRef(cell);
    const Tree& rTree = rImpl.getTree(ref.base);

    Size trace = 0;
    Index node = ref.node;
    unsigned level = rImpl.getNode(cell).getLevel();

    while (node != 0) {
        const Node& rNode = *(rTree.begin() + node);
        const Index iParent = rNode.getParentIndex();

        CIE_CHECK(iParent != invalidIndex,
                  "Encountered an invalid parent while computing a trace")

        const Node& rParent = *(rTree.begin() + iParent);
        const Size localIndex =
            static_cast<Size>(node - rParent.getChildBegin());

        CIE_CHECK(localIndex < ChildrenPerNode,
                  "Invalid child block while computing a trace")

        CIE_CHECK(1 <= level, "Inconsistent node level while computing a trace")

        // The local index of the node at level k is stored at bits [(k-1)d, kd).
        trace |= localIndex << ((level - 1) * Dim);
        node = iParent;
        --level;
    }

    CIE_DEBUG_CHECK(level == 0,
                    "Inconsistent node level while computing a trace")

    return trace;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Box
HpForest<Dim, TIndex>::getReferenceBox(CellIndex cell) const {
    CIE_BEGIN_EXCEPTION_TRACING

    const unsigned level = this->getLevel(cell);
    const Size trace = this->getTrace(cell);
    const Size extent = Size(1) << level;
    const double length = 1.0 / static_cast<double>(extent);

    Box box;
    for (unsigned iAxis = 0; iAxis < Dim; ++iAxis) {
        box.base()[iAxis] = static_cast<double>(HpForest::getAxisCoordinate(
                                trace, level, iAxis)) *
                            length;
        box.lengths()[iAxis] = length;
    }

    return box;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::Point
HpForest<Dim, TIndex>::getCenter(CellIndex cell) const {
    const Box box = this->getReferenceBox(cell);

    Point center;
    for (unsigned iAxis = 0; iAxis < Dim; ++iAxis)
        center[iAxis] = box.base()[iAxis] + 0.5 * box.lengths()[iAxis];

    return center;
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::split(CellIndex cell) {
    CIE_BEGIN_EXCEPTION_TRACING

    Impl& rImpl = *_pImpl;
    const CellRef ref = rImpl.getCellRef(cell);
    Tree& rTree = rImpl.getTree(ref.base);

    {
        const Node& rNode = rImpl.getNodeByIndex(ref.base, ref.node);

        CIE_CHECK(!rNode.isNull(), "Attempt to split a null node")
        CIE_CHECK(rNode.isLeaf(), "Attempt to split a non-leaf node")
        CIE_CHECK(rNode.getLevel() + 1 <= maxLevels,
                  "Maximum refinement level exceeded")
    } // scope rNode

    const Node& rParent = rImpl.getNodeByIndex(ref.base, ref.node);
    const unsigned childLevel = rParent.getLevel() + 1;
    const unsigned childDegree = rParent.getDegree();

    std::array<Node, ChildrenPerNode> children;
    for (Size iChild = 0; iChild < ChildrenPerNode; ++iChild)
        children[iChild] = Node(ref.node, childLevel, childDegree);

    const Index childBegin = rTree.insert(children.begin());

    // The insert may have reallocated the node storage, so do not reuse old references.
    rImpl.getNodeByIndex(ref.base, ref.node).setChildBegin(childBegin);

    auto& rMapping = rImpl.nodeToCell[ref.base];
    const Size requiredSize = static_cast<Size>(childBegin) + ChildrenPerNode;

    if (rMapping.size() < requiredSize) {
        const Size oldSize = rMapping.size();
        rMapping.resize(requiredSize);
        std::fill(rMapping.begin() + oldSize, rMapping.end(), invalidCellIndex);
    }

    const CellIndex firstChild = rImpl.cells.size();
    for (Size iChild = 0; iChild < ChildrenPerNode; ++iChild) {
        const CellIndex iCell = rImpl.cells.size();
        rImpl.cells.emplace_back(
            CellRef{ref.base, static_cast<Index>(childBegin + iChild)});
        rMapping[childBegin + iChild] = iCell;
    }

    rImpl.liveCells += ChildrenPerNode;

    return firstChild;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
void HpForest<Dim, TIndex>::derefine(CellIndex cell) {
    CIE_BEGIN_EXCEPTION_TRACING

    Impl& rImpl = *_pImpl;
    const CellRef ref = rImpl.getCellRef(cell);
    const Node& rNode = rImpl.getNodeByIndex(ref.base, ref.node);

    CIE_CHECK(!rNode.isNull(), "Attempt to derefine a null node")
    CIE_CHECK(!rNode.isLeaf(), "Attempt to derefine a leaf")

    const Index childBegin = rNode.getChildBegin();
    auto& rMapping = rImpl.nodeToCell[ref.base];

    { // Invalidate the dense indices of all descendants before erasing them.
        std::stack<Index> stack;
        for (Size iChild = 0; iChild < ChildrenPerNode; ++iChild)
            stack.push(static_cast<Index>(childBegin + iChild));

        while (!stack.empty()) {
            const Index iNode = stack.top();
            stack.pop();

            const Node& rCurrent = rImpl.getNodeByIndex(ref.base, iNode);

            if (rCurrent.isNull())
                continue;

            CIE_OUT_OF_RANGE_CHECK(iNode < rMapping.size())
            const CellIndex iCell = rMapping[iNode];

            if (iCell != invalidCellIndex) {
                CIE_OUT_OF_RANGE_CHECK(iCell < rImpl.cells.size())
                rImpl.cells[iCell] = CellRef{};
                rMapping[iNode] = invalidCellIndex;
                --rImpl.liveCells;
            }

            if (!rCurrent.isLeaf()) {
                const Index grandChildBegin = rCurrent.getChildBegin();
                for (Size iChild = 0; iChild < ChildrenPerNode; ++iChild)
                    stack.push(static_cast<Index>(grandChildBegin + iChild));
            }
        }
    } // scope stack

    rImpl.getTree(ref.base).erase(childBegin);
    rImpl.getNodeByIndex(ref.base, ref.node).unsetChildBegin();

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
bool HpForest<Dim, TIndex>::applyAdaptationPlan(
    const HpAdaptationPlan& rPlan,
    unsigned minDepth,
    unsigned maxDepth,
    unsigned minDegree,
    unsigned maxDegree) {
    CIE_BEGIN_EXCEPTION_TRACING

    CIE_CHECK(minDepth <= maxDepth,
              "The minimum refinement depth must not exceed the maximum")
    CIE_CHECK(minDegree <= maxDegree,
              "The minimum polynomial degree must not exceed the maximum")
    CIE_CHECK(maxDepth <= maxLevels,
              "The maximum refinement depth exceeds the tree encoding limit")

    std::vector<CellIndex> toRefine;
    std::vector<CellIndex> candidateParents;
    std::vector<std::uint8_t> coarsenMarked(_pImpl->cells.size(), 0u);
    bool changed = false;

    for (const HpAdaptationMark& mark : rPlan.marks()) {
        if (!this->isValid(mark.treeCell))
            continue;

        switch (mark.action) {
        case HpAdaptationAction::Keep:
            break;
        case HpAdaptationAction::HRefine:
            if (this->isLeaf(mark.treeCell) &&
                this->getLevel(mark.treeCell) < maxDepth)
                toRefine.push_back(mark.treeCell);
            break;
        case HpAdaptationAction::HCoarsen:
            if (!this->isLeaf(mark.treeCell))
                break;
            coarsenMarked[mark.treeCell] = 1u;
            if (const CellIndex parent = this->getParent(mark.treeCell);
                parent != invalidCellIndex &&
                this->getLevel(parent) >= minDepth)
                candidateParents.push_back(parent);
            break;
        case HpAdaptationAction::PIncrease:
            CIE_CHECK(this->isLeaf(mark.treeCell),
                      "Polynomial-order marks must target leaf cells")
            CIE_CHECK(minDegree <= mark.targetDegree &&
                          mark.targetDegree <= maxDegree,
                      "The target polynomial degree is outside its bounds")
            CIE_CHECK(this->getDegree(mark.treeCell) < mark.targetDegree,
                      "A p-increase target must exceed the current degree")
            if (this->getDegree(mark.treeCell) != mark.targetDegree) {
                this->setDegree(mark.treeCell, mark.targetDegree);
                changed = true;
            }
            break;
        case HpAdaptationAction::PDecrease:
            CIE_CHECK(this->isLeaf(mark.treeCell),
                      "Polynomial-order marks must target leaf cells")
            CIE_CHECK(minDegree <= mark.targetDegree &&
                          mark.targetDegree <= maxDegree,
                      "The target polynomial degree is outside its bounds")
            CIE_CHECK(mark.targetDegree < this->getDegree(mark.treeCell),
                      "A p-decrease target must be below the current degree")
            this->setDegree(mark.treeCell, mark.targetDegree);
            changed = true;
            break;
        }
    }

    for (const CellIndex cell : toRefine) {
        if (this->isValid(cell) && this->isLeaf(cell) &&
            this->getLevel(cell) < maxDepth) {
            this->split(cell);
            changed = true;
        }
    }

    // Split appends cell IDs, so extend the coarsening lookup without changing
    // the marks associated with the original leaves.
    coarsenMarked.resize(_pImpl->cells.size(), 0u);
    std::sort(candidateParents.begin(), candidateParents.end());
    candidateParents.erase(
        std::unique(candidateParents.begin(), candidateParents.end()),
        candidateParents.end());

    std::vector<CellIndex> children;
    bool coarsened = false;
    for (const CellIndex parent : candidateParents) {
        if (!this->isValid(parent) || this->isLeaf(parent) ||
            this->getLevel(parent) < minDepth)
            continue;

        children.clear();
        this->forEachCell([this, parent, &children](CellIndex cell) {
            if (this->getParent(cell) == parent)
                children.push_back(cell);
        });

        if (children.size() != ChildrenPerNode)
            continue;
        const bool mayCoarsen =
            std::all_of(children.begin(), children.end(), [&](CellIndex child) {
                return this->isLeaf(child) && coarsenMarked[child];
            });
        if (mayCoarsen) {
            this->derefine(parent);
            changed = true;
            coarsened = true;
        }
    }

    if (coarsened)
        this->renumber();
    return changed;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
void HpForest<Dim, TIndex>::setBaseInterface(Index base,
                                             BoundaryID boundary,
                                             const Interface& rInterface) {
    CIE_BEGIN_EXCEPTION_TRACING

    Impl& rImpl = *_pImpl;
    CIE_OUT_OF_RANGE_CHECK(base < rImpl.trees.size())
    CIE_OUT_OF_RANGE_CHECK(boundary.getDimension() < Dim)

    if (rInterface.neighbor != invalidIndex)
        CIE_OUT_OF_RANGE_CHECK(rInterface.neighbor < rImpl.trees.size())

    rImpl.interfaces[Impl::interfaceIndex(base, boundary)] = rInterface;

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
const typename HpForest<Dim, TIndex>::Interface&
HpForest<Dim, TIndex>::getBaseInterface(Index base,
                                        BoundaryID boundary) const {
    CIE_OUT_OF_RANGE_CHECK(base < _pImpl->trees.size())
    CIE_OUT_OF_RANGE_CHECK(boundary.getDimension() < Dim)
    return _pImpl->interfaces[Impl::interfaceIndex(base, boundary)];
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::CellIndex
HpForest<Dim, TIndex>::getNeighbor(CellIndex cell,
                                   BoundaryID boundary) const {
    CIE_BEGIN_EXCEPTION_TRACING

    CIE_OUT_OF_RANGE_CHECK(boundary.getDimension() < Dim)

    const Impl& rImpl = *_pImpl;
    const unsigned axis = boundary.getDimension();
    const bool side = boundary.getDirection();

    const CellRef ref = rImpl.getCellRef(cell);
    const unsigned level = rImpl.getNode(cell).getLevel();
    const Size trace = this->getTrace(cell);
    const Size extent = Size(1) << level;

    Size coordinate = HpForest::getAxisCoordinate(trace, level, axis);

    if (side) {
        if (coordinate + 1 == extent)
            return rImpl.crossBaseNeighbor(cell, boundary, trace, level);
        ++coordinate;
    } else {
        if (coordinate == 0)
            return rImpl.crossBaseNeighbor(cell, boundary, trace, level);
        --coordinate;
    }

    const Index iNeighbor = rImpl.descend(
        ref.base,
        0,
        0,
        level,
        HpForest::replaceAxisCoordinate(trace, level, axis, coordinate));

    return rImpl.getCellIndex(ref.base, iNeighbor);

    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, concepts::Integer TIndex>
typename HpForest<Dim, TIndex>::NeighborType
HpForest<Dim, TIndex>::getNeighborType(CellIndex cell,
                                       BoundaryID boundary) const {
    CIE_BEGIN_EXCEPTION_TRACING

    const CellIndex neighbor = this->getNeighbor(cell, boundary);

    if (!this->isValid(neighbor))
        return NeighborType::External;

    if (this->getLevel(neighbor) == this->getLevel(cell))
        return NeighborType::SameLevel;

    return NeighborType::Coarser;

    CIE_END_EXCEPTION_TRACING
}

template class HpForest<1, std::uint32_t>;

template class HpForest<2, std::uint32_t>;

template class HpForest<3, std::uint32_t>;

} // namespace cie::fem
