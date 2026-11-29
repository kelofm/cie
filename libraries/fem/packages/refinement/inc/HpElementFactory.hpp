#ifndef CIE_FEM_REFINEMENT_HP_ELEMENT_FACTORY_HPP
#define CIE_FEM_REFINEMENT_HP_ELEMENT_FACTORY_HPP

// --- FEM Includes ---
#include "packages/maths/inc/AnsatzSpace.hpp"
#include "packages/maths/inc/BasisMask.hpp"
#include "packages/refinement/inc/HpSpace.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/typedefs.hpp"
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <array>
#include <span>
#include <vector>

namespace cie::fem {

/// @brief Flat, tree-free ansatz space of a single refinement-tree leaf.
/// @details The ansatz contains one transformed single-variate function set per
///          spatial axis. Every refinement level on the leaf -> root chain
///          contributes one block of functions to each axis, expressed in the
///          leaf's local coordinates. @ref activeContext selects the tensor
///          entries that are active for the element.
template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex = std::uint32_t>
class HpElement {
    public:
    using Ansatz = TReferenceAnsatz;

    using Derivative = typename Ansatz::Derivative;

    using SpatialTransform = TSpatialTransform;

    using CellIndex = typename HpSpace<Dim, TIndex>::CellIndex;

    using BasisMask = maths::BasisMask<Dim>;

    using ActiveMask = maths::BasisMaskStorage<Dim>;

    public:
    HpElement(Ansatz ansatz,
              SpatialTransform spatialTransform,
              ActiveMask activeMask,
              std::vector<Size> dofs,
              std::vector<std::uint8_t> orders,
              CellIndex cell);

    CIE_DEFINE_CLASS_DEFAULT_MOVES(HpElement)

    CIE_DEFINE_CLASS_DEFAULT_COPIES(HpElement)

    [[nodiscard]] const Ansatz& ansatz() const noexcept { return _ansatz; }

    [[nodiscard]] const Derivative& derivative() const noexcept {
        return _derivative;
    }

    [[nodiscard]] const SpatialTransform& spatialTransform() const noexcept {
        return _spatialTransform;
    }

    [[nodiscard]] const ActiveMask& activeMask() const noexcept {
        return _activeMask;
    }

    /// @brief Dense local-to-global DoF map; invalidIndex for inactive modes.
    [[nodiscard]] std::span<const Size> dofs() const noexcept {
        return _dofs;
    }

    /// @brief Per-entry order labels aligned with @ref dofs and the ansatz.
    [[nodiscard]] std::span<const std::uint8_t> orders() const noexcept {
        return _orders;
    }

    /// @brief Non-owning active mask for sliced expression evaluation.
    [[nodiscard]] BasisMask activeContext() const noexcept {
        return _activeMask.view();
    }

    [[nodiscard]] CellIndex cell() const noexcept { return _cell; }

    private:
    Ansatz _ansatz;

    Derivative _derivative;

    SpatialTransform _spatialTransform;

    ActiveMask _activeMask;

    std::vector<Size> _dofs;

    std::vector<std::uint8_t> _orders;

    CellIndex _cell;
}; // class HpElement

/// @brief Builds flat element ansatz spaces from a refinement tree.
/// @details For every chain cell, the reference single-variate basis is
///          composed with the affine map taking leaf-local coordinates to that
///          cell's local coordinates. The resulting per-axis function sets are
///          stored in the element ansatz, while the element's active tensor
///          entries are collected into a @ref maths::BasisMaskStorage.
///
///          Spatial transforms are constructed from physical corner points.
///          The caller provides the lower and upper physical corners of every
///          base cell.
template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex = std::uint32_t>
class HpElementFactory {
    public:
    using Space = HpSpace<Dim, TIndex>;

    using Tree = typename Space::Tree;

    using Element = HpElement<Dim, TReferenceAnsatz, TSpatialTransform, TIndex>;

    using Ansatz = TReferenceAnsatz;

    using Basis = typename TReferenceAnsatz::AnsatzSet::value_type;

    using Value = typename Basis::Value;

    using Point = std::array<Value, Dim>;

    using Corners = std::array<Point, 2>;

    using ActiveMask = typename Element::ActiveMask;

    using SpatialTransform = TSpatialTransform;

    using CellIndex = typename Space::CellIndex;

    public:
    /// @param rSpace DoF assignment over the refinement tree.
    /// @param rReferenceAnsatz reference cell ansatz; its first per-axis set is
    ///        used as the single-variate reference basis.
    /// @param baseCorners physical lower/upper corners of each base cell.
    HpElementFactory(Ref<const Space> rSpace,
                     Ref<const TReferenceAnsatz> rReferenceAnsatz,
                     std::span<const Corners> baseCorners);

    CIE_DEFINE_CLASS_DEFAULT_MOVES(HpElementFactory)

    CIE_DEFINE_CLASS_DEFAULT_COPIES(HpElementFactory)

    [[nodiscard]] Element makeElement(typename Space::CellIndex leaf) const;

    [[nodiscard]] std::vector<Element> makeElements() const;

    [[nodiscard]] const Space& space() const noexcept { return *_pSpace; }

    [[nodiscard]] const TReferenceAnsatz& referenceAnsatz() const noexcept {
        return *_pReferenceAnsatz;
    }

    [[nodiscard]] std::span<const Corners> baseCorners() const noexcept {
        return _baseCorners;
    }

    private:
    Ptr<const Space> _pSpace = nullptr;

    Ptr<const TReferenceAnsatz> _pReferenceAnsatz = nullptr;

    std::span<const Corners> _baseCorners;
}; // class HpElementFactory

} // namespace cie::fem

#include "packages/refinement/impl/HpElementFactory_impl.hpp"

#endif
