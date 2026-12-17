#pragma once

// --- FEM Includes ---
#include "packages/graph/inc/BoundaryID.hpp"
#include "packages/refinement/inc/HpAdaptation.hpp"
#include "packages/refinement/inc/HpNode.hpp"

// --- GEO Includes ---
#include "packages/primitives/inc/Box.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/typedefs.hpp"
#include "packages/stl_extension/inc/DynamicArray.hpp"
#include "packages/stl_extension/inc/StaticArray.hpp"
#include "packages/trees/inc/ContiguousTree.hpp"
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <limits>
#include <memory>
#include <span>

namespace cie::fem {

/// @brief Forest of isotropic hp-refinement trees.
/// @details Every base cell owns one @ref utils::ContiguousTree rooted at its
///          level-0 cell. Topology and the isotropic polynomial degree are the
///          canonical discretization state; masks and global DoFs are derived
///          arrays rebuilt after each adaptation pass. Splitting inherits the
///          parent's degree into its children, while derefinement preserves the
///          degree already stored on the parent.
///
///          Regardless of the underlying tree layout, the public API addresses
///          cells through a dense @ref CellIndex. Splitting a cell appends the
///          new children to the dense numbering, so existing indices stay
///          valid. Derefining a cell invalidates the indices of its descendants.
///          @ref renumber compacts the numbering and invalidates all indices.
///
///          Base cell interfaces are described by the adjacent base cell only.
///          All base cells are assumed to use the same, non-flipped axis
///          orientation, so crossing a face only mirrors the coordinate normal
///          to that face. References returned by @ref getBaseInterface are
///          invalidated by @ref addBaseCell.
///
/// @tparam Dim number of spatial dimensions.
/// @tparam TIndex integer type used to address nodes within a single base cell.
template <unsigned Dim, concepts::Integer TIndex = std::uint32_t> class HpForest {
public:
    using Index = TIndex;

    using Node = HpNode<Dim, Index>;

    using Tree = utils::ContiguousTree<Node, Index>;

    /// @brief Axis-aligned box in a base cell's reference space \f$[0,1]^d\f$.
    using Box = geo::stack::Box<Dim, double>;

    using Point = typename Box::Point;

    using CellIndex = Size;

    static constexpr inline const unsigned dimension = Dim;

    static constexpr inline const Index invalidIndex = Node::invalidIndex;

    static constexpr inline const CellIndex invalidCellIndex =
        std::numeric_limits<CellIndex>::max();

    static constexpr inline const Size ChildrenPerNode = Node::ChildrenPerNode;

    /// @brief Maximum refinement level that can be encoded in a trace.
    static constexpr inline const unsigned maxLevels =
        (bitSize<Size> - 1) / Dim;

    /// @brief Describes one side of a base cell's interface.
    struct Interface {
        /// @brief Adjacent base cell, or @ref invalidIndex on the domain boundary.
        Index neighbor;

        Interface() noexcept;
    }; // struct Interface

    /// @brief Classification of the cell adjacent to a given face.
    enum class NeighborType : std::uint8_t {
        External,
        SameLevel,
        Coarser
    }; // enum class NeighborType

private:
    /// @brief Maps a dense cell index back to its tree node.
    struct CellRef {
        Index base = invalidIndex;

        Index node = invalidIndex;

        [[nodiscard]] bool isValid() const noexcept {
            return base != invalidIndex && node != invalidIndex;
        }
    }; // struct CellRef

public:
    HpForest();

    /// @brief Construct a forest with @p baseCellCount independent roots.
    explicit HpForest(Size baseCellCount);

    HpForest(HpForest&&) noexcept;

    HpForest(const HpForest&);

    HpForest& operator=(HpForest&&) noexcept;

    HpForest& operator=(const HpForest&);

    ~HpForest();

    /// @brief Append a base cell with a single level-0 root cell.
    Index addBaseCell();

    /// @brief Rebuild the dense numbering from the current tree layout.
    /// @details Invalidates all existing @ref CellIndex values and removes
    ///          holes left by derefinement.
    void renumber();

    [[nodiscard]] Size baseCellCount() const noexcept;

    /// @brief Number of live cells in the current numbering.
    [[nodiscard]] Size cellCount() const noexcept;

    /// @brief Number of leaves in the current numbering.
    [[nodiscard]] Size leafCount() const;

    /// @brief Whether @p cell refers to a live cell.
    [[nodiscard]] Bool isValid(CellIndex cell) const noexcept;

    /// @brief The level-0 cell of the given base cell.
    [[nodiscard]] CellIndex rootCell(Index base) const;

    [[nodiscard]] Bool isLeaf(CellIndex cell) const;

    /// @brief The parent of @p cell, or @ref invalidCellIndex for roots.
    [[nodiscard]] CellIndex getParent(CellIndex cell) const;

    /// @brief The base cell @p cell belongs to.
    [[nodiscard]] Index getBaseCell(CellIndex cell) const;

    [[nodiscard]] unsigned getLevel(CellIndex cell) const;

    [[nodiscard]] unsigned getDegree(CellIndex cell) const;

    void setDegree(CellIndex cell, unsigned degree);

    /// @brief Encode the path from the base cell root to @p cell.
    /// @details The local child index of level @p k occupies bits
    ///          \f$[(k-1)d, kd)\f$; the deepest child is stored in the lowest bits.
    [[nodiscard]] Size getTrace(CellIndex cell) const;

    /// @brief Axis-aligned box of @p cell in the base cell's reference space.
    [[nodiscard]] Box getReferenceBox(CellIndex cell) const;

    /// @brief Center of @p cell in the base cell's reference space.
    [[nodiscard]] Point getCenter(CellIndex cell) const;

    /// @brief Split a leaf into its @ref ChildrenPerNode children.
    /// @details The children are appended to the dense numbering in local order:
    ///          the returned index belongs to local child 0, and local child
    ///          @p i has index `firstChild + i`. Existing indices stay valid.
    /// @return Dense index of the first child.
    CellIndex split(CellIndex cell);

    /// @brief Erase all descendants of a non-leaf cell, making it a leaf again.
    /// @details The indices of all erased descendants become invalid.
    void derefine(CellIndex cell);

    /// @brief Apply an adaptation plan to the tree's canonical h/p state.
    [[nodiscard]] bool applyAdaptationPlan(const HpAdaptationPlan& rPlan,
                                           unsigned minDepth,
                                           unsigned maxDepth,
                                           unsigned minDegree,
                                           unsigned maxDegree);

    /// @param boundary face of the base cell, identified by its coordinate axis
    ///        and direction.
    /// @details The neighbor is assumed to have the same axis orientation as
    ///          the current base cell; the shared face is mapped by mirroring
    ///          the coordinate normal to it.
    void setBaseInterface(Index base,
                          BoundaryID boundary,
                          const Interface& rInterface);

    /// @param boundary face of the base cell, identified by its coordinate axis
    ///        and direction.
    [[nodiscard]] const Interface& getBaseInterface(Index base,
                                                    BoundaryID boundary) const;

    /// @brief The cell sharing the given face with @p cell.
    /// @details The result is either a same-level cell (possibly a non-leaf)
    ///          or the coarser leaf covering the adjacent region.
    /// @return @ref invalidCellIndex on external boundaries.
    /// @param boundary face of @p cell, identified by its coordinate axis and
    ///        direction.
    [[nodiscard]] CellIndex getNeighbor(CellIndex cell,
                                        BoundaryID boundary) const;

    /// @brief Classify the cell returned by @ref getNeighbor.
    [[nodiscard]] NeighborType getNeighborType(CellIndex cell,
                                               BoundaryID boundary) const;

    /// @brief Invoke @p rFunctor on every live cell.
    /// @details The functor is called as `f(CellIndex)`. The number of cells is
    ///          snapshotted before the loop, so cells added by splitting during
    ///          the callback are not visited in the same pass.
    template <class TFunctor> void forEachCell(TFunctor&& rFunctor) const;

    /// @brief Invoke @p rFunctor on every leaf.
    /// @details The functor is called as `f(CellIndex)`.
    template <class TFunctor> void forEachLeaf(TFunctor&& rFunctor) const;

    /// @brief Invoke @p rFunctor on every leaf at or below @p cell.
    /// @details The subtree root is included when it is already a leaf.
    template <class TFunctor>
    void forEachLeafDescendant(CellIndex cell, TFunctor&& rFunctor) const;

    /// @brief Extract the coordinate along @p axis from a trace.
    [[nodiscard]] static Size
    getAxisCoordinate(Size trace, unsigned level, unsigned axis) noexcept;

    /// @brief Replace the coordinate along @p axis in a trace.
    [[nodiscard]] static Size replaceAxisCoordinate(Size trace,
                                                    unsigned level,
                                                    unsigned axis,
                                                    Size coordinate) noexcept;

private:
    /// @brief Accessors for the header-defined iteration templates.
    [[nodiscard]] std::span<const CellRef> cellRefs() const noexcept;

    [[nodiscard]] std::span<const Tree> trees() const noexcept;

    [[nodiscard]] std::span<const DynamicArray<CellIndex>>
    nodeToCell() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class HpForest

} // namespace cie::fem

#include "packages/refinement/impl/HpForest_impl.hpp"
