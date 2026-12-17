#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/AnsatzSpace.hpp"
#include "packages/refinement/inc/ComponentDofLayout.hpp"
#include "packages/refinement/inc/HpCell.hpp"
#include "packages/refinement/inc/HpAssembler.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/typedefs.hpp"

// --- STL Includes ---
#include <array>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace cie::fem {

/// @brief Builds flat hp finite-element cells from a refinement tree.
/// @details The factory composes each ancestor-level basis with the affine map
///          into leaf coordinates. It returns the ansatz spaces and cells in
///          separate contiguous arrays; each cell refers to its ansatz by ID.
///          Spatial transforms are constructed from the physical corner points
///          of the base cells.
template <unsigned Dim,
          class TReferenceAnsatz,
          class TSpatialTransform,
          concepts::Integer TIndex = std::uint32_t,
          class TData = void>
class HpCellFactory {
    public:
    using Space = HpAssembler<Dim, TIndex>;

    using Ansatz = TReferenceAnsatz;

    using Basis = typename TReferenceAnsatz::AnsatzSet::value_type;

    using Value = typename Basis::Value;

    using Cell = HpCell<Dim, Value, TSpatialTransform, TData>;

    using CellIndex = typename Space::CellIndex;

    using Point = std::array<Value, Dim>;

    using Corners = std::array<Point, 2>;

    struct Output {
        std::vector<Ansatz> ansatzes;
        std::vector<Cell> cells;
    };

    static_assert(std::is_void_v<TData> ||
                      std::is_default_constructible_v<TData>,
                  "HpCellFactory value-initializes non-void cell data");

    public:
    /// @param rSpace DoF assignment over the refinement tree.
    /// @param rReferenceAnsatz reference cell ansatz; its first per-axis set is
    ///        used as the single-variate reference basis.
    /// @param baseCorners physical lower/upper corners of every base cell.
    /// @param componentCount number of field DoFs assigned to each spatial mode.
    HpCellFactory(Ref<const Space> rSpace,
                  Ref<const Ansatz> rReferenceAnsatz,
                  std::span<const Corners> baseCorners,
                  std::size_t componentCount = 1);

    CIE_DEFINE_CLASS_DEFAULT_MOVES(HpCellFactory)

    CIE_DEFINE_CLASS_DEFAULT_COPIES(HpCellFactory)

    /// @brief Create one flat hp cell and ansatz space for each tree leaf.
    [[nodiscard]] Output makeCells() const;

    [[nodiscard]] const Space& space() const noexcept { return *_pSpace; }

    [[nodiscard]] const Ansatz& referenceAnsatz() const noexcept {
        return *_pReferenceAnsatz;
    }

    [[nodiscard]] std::span<const Corners> baseCorners() const noexcept {
        return _baseCorners;
    }

    private:
    [[nodiscard]] std::pair<Ansatz, Cell> makeCell(CellIndex leaf,
                                                   AnsatzID ansatzID) const;

    private:
    Ptr<const Space> _pSpace = nullptr;

    Ptr<const Ansatz> _pReferenceAnsatz = nullptr;

    std::span<const Corners> _baseCorners;

    std::size_t _componentCount = 1;
}; // class HpCellFactory

} // namespace cie::fem

#include "packages/refinement/impl/HpCellFactory_impl.hpp"
