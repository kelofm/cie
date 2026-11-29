#pragma once

// --- FEM Includes ---
#include "packages/graph/inc/BoundaryID.hpp"
#include "packages/refinement/inc/HpTree.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/typedefs.hpp"
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <array>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace cie::fem {

/// @brief Tensor-product activation mask of a single hp cell.
/// @details The mask is a view: @p data points into externally managed
///          contiguous storage. @p extents define the logical tensor shape;
///          entries beyond the logical size are unused capacity.
template <unsigned Dim> struct HpMask {
    using Extents = std::array<Size, Dim>;

    Extents extents{};

    std::span<std::uint8_t> data;

    [[nodiscard]] Size size() const noexcept;

    [[nodiscard]] bool empty() const noexcept;

    [[nodiscard]] bool get(Ref<const Extents> rIndex) const noexcept;

    Ref<std::uint8_t> at(Ref<const Extents> rIndex) noexcept;

    /// @brief Change the logical extents, remapping the current entries.
    /// @details The backing storage must be large enough for the new shape.
    void resize(Ref<const Extents> rExtents);
}; // struct HpMask

/// @brief Tensor-product location matrix of a single hp cell.
/// @details Maps every tensor-product mode to a global DoF, or to
///          @ref HpSpace::invalidIndex if the mode is inactive. The matrix is a
///          view into externally managed contiguous storage.
template <unsigned Dim> struct HpLocationMatrix {
    using Extents = std::array<Size, Dim>;

    Extents extents{};

    std::span<Size> data;

    [[nodiscard]] Size size() const noexcept;

    [[nodiscard]] bool empty() const noexcept;

    [[nodiscard]] Size get(Ref<const Extents> rIndex) const noexcept;

    Ref<Size> at(Ref<const Extents> rIndex) noexcept;
}; // struct HpLocationMatrix

/// @brief Multi-level hp DoF assignment built on top of an @ref HpTree.
/// @details Implements the mask and location-matrix construction of Kopp et al.
///          ("Efficient multi-level hp-finite elements in arbitrary dimensions",
///          CMAME 401, 2022) for isotropic bases:
///          - leaves start with a full tensor mask,
///          - activation is propagated across same-level interfaces (@p OR),
///          - internal-boundary slices are deactivated,
///          - deactivation is propagated across same-level interfaces (@p AND),
///          - DoFs are issued from the location matrices without ever connecting
///            a cell to its parent.
///
///          This class only assigns DoFs; it does not evaluate basis functions.
///          The refinement tree is kept separate from the cells: callers build
///          and refine the tree, then construct an @ref HpSpace from it. Every
///          leaf of the tree becomes one finite element.
template <unsigned Dim, concepts::Integer TIndex = std::uint32_t>
class HpSpace {
    public:
    using Tree = HpTree<Dim, TIndex>;

    using Index = typename Tree::Index;

    using CellIndex = typename Tree::CellIndex;

    using Mask = HpMask<Dim>;

    using Extents = typename Mask::Extents;

    using LocationMatrix = HpLocationMatrix<Dim>;

    static constexpr inline const unsigned dimension = Dim;

    static constexpr inline const Size invalidIndex =
        std::numeric_limits<Size>::max();

    public:
    HpSpace() noexcept = default;

    /// @brief Build a non-owning DoF assignment view over external arrays.
    /// @param rTree refinement tree owned by the caller.
    /// @param degrees isotropic polynomial degree of every cell; must have
    ///        @ref Tree::cellCount entries. The span is stored, not copied.
    /// @param masks one mask view per cell.
    /// @param locations one location-matrix view per cell.
    /// @param maskStorage contiguous backing storage for all mask entries.
    /// @param locationStorage contiguous backing storage for all location
    ///        entries. Both storages must be large enough for
    ///        `cellCount * requiredStorageSize(degrees)` entries.
    HpSpace(Ref<const Tree> rTree,
            std::span<unsigned> degrees,
            std::span<Mask> masks,
            std::span<LocationMatrix> locations,
            std::span<std::uint8_t> maskStorage,
            std::span<Size> locationStorage,
            std::span<std::uint8_t> dofOrderStorage);

    CIE_DEFINE_CLASS_DEFAULT_MOVES(HpSpace)

    CIE_DEFINE_CLASS_DEFAULT_COPIES(HpSpace)

    /// @brief Number of entries each cell's mask/location matrix may occupy.
    [[nodiscard]] static Size
    requiredStorageSize(std::span<const unsigned> degrees) noexcept;

    /// @brief Recompute masks, location matrices, and DoFs.
    /// @details Must be called after changing the tree or the degrees.
    void rebuild();

    /// @brief Copy degrees into the externally owned degree array.
    /// @details The size must match @ref cellCount.
    void setDegrees(std::span<const unsigned> degrees);

    /// @brief Set the isotropic degree of a single cell.
    void setDegree(CellIndex cell, unsigned degree);

    [[nodiscard]] const Tree& tree() const;

    [[nodiscard]] Size cellCount() const;

    [[nodiscard]] Size leafCount() const;

    [[nodiscard]] unsigned degree(CellIndex cell) const;

    [[nodiscard]] const Mask& mask(CellIndex cell) const;

    [[nodiscard]] const LocationMatrix& locations(CellIndex cell) const;

    /// @brief Number of global DoFs.
    [[nodiscard]] Size dofCount() const noexcept;

    /// @brief Hierarchical order label of every global DoF.
    [[nodiscard]] std::span<const std::uint8_t> dofOrders() const noexcept;

    /// @brief Whether the given tensor-product mode is active in @p cell.
    [[nodiscard]] bool isActive(CellIndex cell,
                                Ref<const Extents> rIndex) const noexcept;

    /// @brief Path from @p leaf up to its tree root (inclusive).
    [[nodiscard]] std::vector<CellIndex> getChain(CellIndex leaf) const;

    /// @brief DoF map of @p leaf in leaf -> parent -> ... -> root order.
    /// @details Within each mask the entries are ordered like the existing
    ///          ansatz-space evaluation: the first axis varies fastest.
    [[nodiscard]] std::vector<Size> getLocationMap(CellIndex leaf) const;

    /// @brief Linear index of a tensor-product mode.
    /// @details The first axis varies fastest, matching the existing
    ///          ansatz-space evaluation order.
    [[nodiscard]] static Size flatIndex(Ref<const Extents> rExtents,
                                        Ref<const Extents> rIndex) noexcept;

    /// @brief Decode a linear index produced by @ref flatIndex.
    [[nodiscard]] static Extents decodeIndex(Ref<const Extents> rExtents,
                                             Size index) noexcept;

    private:
    void buildMasks();

    void propagate(std::uint8_t op, bool sameLevelOnly);

    void deactivateInternalBoundaries();

    void buildLocationMatrices();

    private:
    Ptr<const Tree> _pTree = nullptr;

    std::span<unsigned> _degrees;

    std::span<Mask> _masks;

    std::span<LocationMatrix> _locations;

    std::span<std::uint8_t> _maskStorage;

    std::span<Size> _locationStorage;

    std::span<std::uint8_t> _dofOrderStorage;

    Size _dofCount = 0;
}; // class HpSpace

} // namespace cie::fem

#include "packages/refinement/impl/HpSpace_impl.hpp"
