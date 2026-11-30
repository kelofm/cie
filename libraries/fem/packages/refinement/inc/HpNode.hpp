#pragma once

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/typedefs.hpp"
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <cstdint>
#include <limits>

namespace cie::fem {

/// @brief Node of an isotropic hp-refinement tree.
/// @details Siblings are stored contiguously by @ref utils::ContiguousTree,
///          so a node only stores the index of its parent and the begin of its
///          child block. The level is cached to avoid repeated parent walks.
///          The isotropic polynomial degree is stored with each node; masks and
///          global DoFs are derived data kept outside the tree.
/// @tparam Dim number of spatial dimensions.
/// @tparam TIndex integer type used to address nodes within a single base cell.
template <unsigned Dim, concepts::Integer TIndex = std::uint32_t> class HpNode {
    public:
    using Index = TIndex;

    static constexpr inline const unsigned dimension = Dim;

    static constexpr inline const Size ChildrenPerNode = Size(1) << dimension;

    static constexpr inline const Index invalidIndex =
        std::numeric_limits<Index>::max();

    public:
    /// @brief Construct a null node.
    HpNode() noexcept;

    /// @brief Construct a live node.
    HpNode(Index parent, unsigned level, unsigned degree = 0u) noexcept;

    /// @brief Construct the root node of a refinement tree.
    static HpNode makeRoot() noexcept;

    void setNull() noexcept;

    [[nodiscard]] Bool isNull() const noexcept;

    [[nodiscard]] Bool isLeaf() const noexcept;

    [[nodiscard]] Index getParentIndex() const noexcept;

    [[nodiscard]] Index getChildBegin() const noexcept;

    void setChildBegin(Index childBegin) noexcept;

    void unsetChildBegin() noexcept;

    [[nodiscard]] unsigned getLevel() const noexcept;

    void setLevel(unsigned level) noexcept;

    [[nodiscard]] unsigned getDegree() const noexcept;

    void setDegree(unsigned degree) noexcept;

    private:
    static constexpr inline const std::uint8_t nullFlag = 0x1u;

    private:
    Index _parent;

    Index _childBegin;

    std::uint8_t _level;

    unsigned _degree;

    std::uint8_t _flags;
}; // class HpNode

} // namespace cie::fem

#include "packages/refinement/impl/HpNode_impl.hpp"
