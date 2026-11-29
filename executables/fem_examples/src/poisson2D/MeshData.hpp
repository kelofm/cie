#pragma once

// --- Internal Includes ---
#include "poisson2D/definitions.hpp"
#include "poisson2D/CellData.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/MeshBase.hpp"
#include "packages/numeric/inc/KDTreeQuadraturePointFactory.hpp"
#include "packages/io/inc/GraphML.hpp"
#include "packages/refinement/inc/HpElementFactory.hpp"
#include "packages/refinement/inc/HpSpace.hpp"

// --- Utility Includes ---
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace cie::fem {

/// @brief Data structure common to the entire refinement-tree based mesh.
class MeshData {
    public:
    using DomainData = Scalar;

    using Ansatz = cie::fem::Ansatz;

    using Tree = HpTree<Dimension>;

    using Space = HpSpace<Dimension>;

    using Factory = HpElementFactory<Dimension, Ansatz, SpatialTransform>;

    using Element = typename Factory::Element;

    using Corners = typename Factory::Corners;

    MeshData();

    MeshData(RightRef<Ansatz> rAnsatzSpace,
             RightRef<std::vector<std::pair<DomainData, std::vector<Scalar>>>>
                 domainTriangles,
             std::span<const std::pair<DomainData, Scalar>> domainMap,
             Ref<const cie::io::JSONObject> rConfiguration);

    [[nodiscard]] KDTreeQuadraturePointFactory<Dimension, Scalar, Cell, Scalar>
    makeQuadratureRule(Ref<const Cell> rCell) const;

    void subdomain(std::span<const Scalar> points,
                   std::span<DomainData> subdomains) const;

    std::span<const std::pair<DomainData, Scalar>> domainMap() const noexcept;

    /// @brief Set the physical corner pairs of the base cells.
    void setBaseCorners(std::vector<Corners> baseCorners);

    /// @brief Take ownership of the refinement tree and rebuild everything.
    void buildSpace(Tree tree, unsigned degree);

    /// @brief Rebuild DoF assignment, elements, and cells after tree changes.
    void rebuildDiscretization();

    /// @brief Split qualifying leaves up to @p maxLevel and rebuild.
    void refineLeaves(Ref<const std::function<bool(Size)>> rPredicate,
                      unsigned maxLevel);

    /// @brief Derefine qualifying non-leaf cells, renumber, and rebuild.
    void derefineLeaves(Ref<const std::function<bool(Size)>> rPredicate);

    [[nodiscard]] Tree& tree();

    [[nodiscard]] const Tree& tree() const;

    [[nodiscard]] const Space& space() const;

    [[nodiscard]] Space& space();

    [[nodiscard]] std::span<const std::uint8_t> dofOrders() const;

    [[nodiscard]] std::size_t ansatzCount() const noexcept;

    [[nodiscard]] Ref<const Ansatz> ansatz(std::size_t iAnsatz) const;

    [[nodiscard]] Ref<const typename Ansatz::Derivative>
    ansatzDerivative(std::size_t iAnsatz) const;

    [[nodiscard]] Ref<const Element> element(std::size_t iElement) const;

    /// @brief Look up a cell by its tree cell index.
    [[nodiscard]] Ref<const Cell> cell(Size treeCell) const;

    /// @brief Look up a cell by its tree cell ID.
    [[nodiscard]] Ref<const Cell> cell(VertexID treeCell) const;

    std::span<const std::pair<DomainData, std::vector<Scalar>>>
    domainTriangles() const noexcept {
        return _domainTriangles;
    }

    [[nodiscard]] constexpr std::span<const Cell> cells() const noexcept {
        return _cells;
    }

    [[nodiscard]] constexpr std::span<Cell> cells() noexcept { return _cells; }

    private:
    void buildElementsAndCells();

    private:
    std::vector<QuadraturePoint<Dimension, Scalar, Scalar>> _quadraturePointSet;

    std::vector<std::pair<DomainData, std::vector<Scalar>>> _domainTriangles;

    std::vector<std::pair<DomainData, Scalar>> _domainMap;

    std::vector<Cell> _cells;

    std::vector<Element> _elements;

    /// @brief Maps a tree cell index to its position in @ref _cells.
    std::vector<Size> _cellOrdinal;

    Ansatz _referenceAnsatz;

    std::unique_ptr<Tree> _tree;

    unsigned _degree = 0u;

    std::vector<Corners> _baseCorners;

    std::vector<unsigned> _degrees;

    std::vector<HpMask<Dimension>> _masks;

    std::vector<HpLocationMatrix<Dimension>> _locations;

    std::vector<std::uint8_t> _maskStorage;

    std::vector<Size> _locationStorage;

    std::vector<std::uint8_t> _dofOrderStorage;

    std::optional<Space> _space;

    std::array<unsigned, 2> _treeDepthRange;
}; // class MeshData

} // namespace cie::fem
