#pragma once

// --- External Includes ---
#include "tsl/robin_map.h"

// --- FEM Includes ---
#include "packages/graph/inc/Graph.hpp"
#include "packages/graph/inc/connectivity.hpp"
#include "packages/numeric/inc/CellBase.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/functional.hpp"
#include "packages/stl_extension/inc/DynamicArray.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/types/inc/tags.hpp"
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <limits> // numeric_limits
#include <optional> // optional
#include <ranges> // transform_view
#include <vector>


namespace cie::fem {


class Assembler {
private:
    using DoFMap = tsl::robin_map<
        VertexID,                                   // <== ID of the cell
        DynamicArray<std::optional<std::size_t>>    // <== DoF indices of its basis functions
    >;

    static std::vector<std::size_t>
    makeDenseView(Ref<const DoFMap::mapped_type> rIndices) {
        std::vector<std::size_t> out;
        out.reserve(rIndices.size());
        for (const auto maybeIndex : rIndices)
            out.push_back(maybeIndex.has_value()
                              ? maybeIndex.value()
                              : std::numeric_limits<std::size_t>::max());
        return out;
    }

    static std::vector<std::size_t>
    makeActiveView(Ref<const DoFMap::mapped_type> rIndices) {
        std::vector<std::size_t> out;
        out.reserve(rIndices.size());
        for (const auto maybeIndex : rIndices)
            if (maybeIndex.has_value())
                out.push_back(maybeIndex.value());
        return out;
    }

public:
    using DofPair = std::pair<std::size_t,std::size_t>;

    Assembler() noexcept;

    explicit Assembler(std::size_t dofBegin) noexcept;

    template <
        CellLike TVertexData,
        CellBoundaryLike TEdgeData,
        class TGraphData,
        unsigned Dimension>
    void addGraph(
        Ref<const Graph<TVertexData,TEdgeData,TGraphData>> rGraph,
        Ref<const AnsatzMap<Dimension>> rAnsatzMap,
        std::size_t dofsPerCell);

    template <
        CellLike TCell,
        unsigned Dimension,
        GraphLike TGraph,
        concepts::FunctionWithSignature<
            Ref<const TCell>,
            VertexID
        > TCellGetter>
    requires CellBoundaryLike<typename TGraph::Edge::Data>
    void addGraph(
        Ref<const TGraph> rGraph,
        TCellGetter&& rCellGetter,
        Ref<const AnsatzMap<Dimension>> rAnsatzMap,
        std::size_t dofsPerCell);

    std::size_t dofCount() const noexcept;

    /// @brief Register a cell's local-to-global DoF map.
    /// @details Entries equal to `std::numeric_limits<std::size_t>::max()` are
    ///          treated as inactive and are not stored.
    void addCell(VertexID cellID, std::span<const std::size_t> dofs);

    /// @brief Assign DoFs from a refinement-tree discretization.
    /// @details Every leaf is registered as one cell; its ID is the tree's
    ///          dense cell index and its local DoF map is taken from the
    ///          discretization's location matrix. No graph or ansatz matching
    ///          is involved.
    template <class TDiscretization>
    requires requires (Ref<const TDiscretization> rDiscretization,
                       typename TDiscretization::CellIndex cell) {
        rDiscretization.tree();
        rDiscretization.getLocationMap(cell);
    }
    void addTree(Ref<const TDiscretization> rDiscretization);

    template <concepts::Integer T>
    void reorder(std::span<const T> map);

    template <class TIndex, class TValue>
    void makeCSRMatrix(
        Ref<TIndex> rRowCount,
        Ref<TIndex> rColumnCount,
        Ref<DynamicArray<TIndex>> rRowExtents,
        Ref<DynamicArray<TIndex>> rColumnIndices,
        Ref<DynamicArray<TValue>> rNonzeros,
        std::optional<std::span<const VertexID>> maybeCellIDs = {},
        OptionalRef<mp::ThreadPoolBase> rThreadPool = {}) const;

    template <
        TagLike TParallel = tags::SMP,
        concepts::Integer TIndex,
        class TLocalScalar,
        class TGlobalScalar>
    void addContribution(
        std::span<const TLocalScalar> contribution,
        VertexID cellID,
        std::span<const TIndex> rowExtents,
        std::span<const TIndex> columnIndices,
        std::span<TGlobalScalar> entries) const;

    template <
        TagLike TParallel = tags::SMP,
        class TLocalScalar,
        class TGlobalScalar>
    void addContribution(
        std::span<const TLocalScalar> contribution,
        VertexID cellID,
        std::span<TGlobalScalar> entries) const;

    auto keys() const {
        return std::ranges::views::keys(_dofMap);
    }

    auto values() const {
        return std::ranges::transform_view(
            _dofMap,
            [](const auto& rPair) {return Assembler::makeActiveView(rPair.second);}
        );
    }

    auto items() const {
        return std::ranges::transform_view(
            _dofMap,
            [](const auto& rPair) {
                return std::make_pair(
                    rPair.first,
                    Assembler::makeActiveView(rPair.second));
            }
        );
    }

    /// @brief Dense local DoF map; inactive entries are `max(size_t)`.
    auto denseDofs(VertexID vertexID) const {
        const auto it = _dofMap.find(vertexID);
        CIE_OUT_OF_RANGE_CHECK(it != _dofMap.end(), vertexID)
        return this->makeDenseView(it->second);
    }

    /// @brief Active local DoF map.
    auto activeDofs(VertexID vertexID) const {
        const auto it = _dofMap.find(vertexID);
        CIE_OUT_OF_RANGE_CHECK(it != _dofMap.end(), vertexID)
        return this->makeActiveView(it->second);
    }

    auto operator[](VertexID vertexID) const {
        return this->denseDofs(vertexID);
    }

private:
    std::size_t _dofCounter;

    DoFMap _dofMap;
}; // class Assembler


template <unsigned Dimension, class TIndex>
void makeAnsatzMask(
    Ref<const Assembler> rAssembler,
    std::size_t setSize,
    std::span<TIndex> mask);


} // namespace cie::fem

#include "packages/graph/impl/Assembler_impl.hpp"
