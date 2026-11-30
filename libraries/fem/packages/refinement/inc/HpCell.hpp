#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/BasisMask.hpp"
#include "packages/numeric/inc/CellBase.hpp"

// --- GEO Includes ---
#include "packages/partitioning/inc/BoxBoundable.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/typedefs.hpp"
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace cie::fem {

/// @brief Requirements added by an hp cell to the general @ref CellLike
///        interface.
/// @details Hp cells expose the active tensor-product mask and the local-to-global
///          map used by assembly. The tree cell index identifies the leaf from
///          which the flat cell was constructed; it is not needed to evaluate
///          the cell's ansatz.
template <class T>
concept HpCellLike = CellLike<T> && requires(Ref<const T> rCell) {
    typename T::CellIndex;
    {
        rCell.activeContext()
    } -> std::same_as<maths::BasisMask<T::ParametricDimension>>;
    { rCell.dofs() } -> std::same_as<std::span<const Size>>;
    { rCell.orders() } -> std::same_as<std::span<const std::uint8_t>>;
    { rCell.treeCell() } -> std::same_as<typename T::CellIndex>;
};

/// @brief Flat, tree-free finite-element cell produced from a refinement leaf.
/// @details The ansatz space is held by the mesh and identified by @ref ansatzID.
///          The cell owns its geometry and hp activation/DoF metadata, but does
///          not walk the refinement tree during basis evaluation.
template <unsigned Dim,
          concepts::Numeric TValue,
          maths::SpatialTransform TSpatialTransform,
          class TData = void>
class HpCell final : public geo::BoxBoundable<Dim, TValue>,
                     public CellBase<Dim, TValue, TSpatialTransform, TData> {
    public:
    using Base = CellBase<Dim, TValue, TSpatialTransform, TData>;

    using SpatialTransform = TSpatialTransform;

    using ActiveMask = maths::BasisMaskStorage<Dim>;

    using CellIndex = Size;

    using Point = typename geo::BoxBoundable<Dim, TValue>::Point;

    using BoundingBox = typename geo::BoxBoundable<Dim, TValue>::BoundingBox;

    public:
    HpCell(VertexID id,
           AnsatzID ansatzID,
           OrientedAxes<Dim> axes,
           RightRef<SpatialTransform> rSpatialTransform,
           ActiveMask activeMask,
           std::vector<Size> dofs,
           std::vector<std::uint8_t> orders,
           CellIndex treeCell) noexcept
        requires std::is_void_v<TData>;

    HpCell(
        VertexID id,
        AnsatzID ansatzID,
        OrientedAxes<Dim> axes,
        RightRef<SpatialTransform> rSpatialTransform,
        std::conditional_t<std::is_void_v<TData>, std::nullptr_t, TData> data,
        ActiveMask activeMask,
        std::vector<Size> dofs,
        std::vector<std::uint8_t> orders,
        CellIndex treeCell) noexcept
        requires(!std::is_void_v<TData>);

    CIE_DEFINE_CLASS_DEFAULT_MOVES(HpCell)

    CIE_DEFINE_CLASS_DEFAULT_COPIES(HpCell)

    [[nodiscard]] maths::BasisMask<Dim> activeContext() const noexcept {
        return _activeMask.view();
    }

    /// @brief Dense local-to-global map; inactive entries use invalidIndex.
    [[nodiscard]] std::span<const Size> dofs() const noexcept { return _dofs; }

    /// @brief Per-entry polynomial order labels, aligned with the ansatz.
    [[nodiscard]] std::span<const std::uint8_t> orders() const noexcept {
        return _orders;
    }

    [[nodiscard]] CellIndex treeCell() const noexcept { return _treeCell; }

    [[nodiscard]] bool at(Point point) const;

    protected:
    void computeBoundingBoxImpl(Ref<BoundingBox> rBox) const noexcept override;

    private:
    ActiveMask _activeMask;

    std::vector<Size> _dofs;

    std::vector<std::uint8_t> _orders;

    CellIndex _treeCell;
}; // class HpCell

} // namespace cie::fem

#include "packages/refinement/impl/HpCell_impl.hpp"
