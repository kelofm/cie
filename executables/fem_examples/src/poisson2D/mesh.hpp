#pragma once

// --- Internal Includes ---
#include "poisson2D/definitions.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/MeshBase.hpp"
#include "packages/numeric/inc/KDTreeQuadraturePointFactory.hpp"
#include "packages/io/inc/GraphML.hpp"
#include "packages/refinement/inc/HpCellFactory.hpp"
#include "packages/refinement/inc/HpAssembler.hpp"

// --- Geo Includes ---
#include "packages/partitioning/inc/StaticBVH.hpp"

// --- Utility Includes ---
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <memory>
#include <optional>
#include <vector>

namespace cie::fem {

/// @brief Data structure common to the entire refinement-forest based mesh.
class Mesh {
public:
    using DomainData = Scalar;

    using Ansatz = cie::fem::Ansatz;

    using Forest = HpForest<Dimension>;

    using Space = HpAssembler<Dimension>;

    using Factory = HpCellFactory<Dimension,
                                  Ansatz,
                                  SpatialTransform,
                                  std::uint32_t,
                                  CellData>;

    using Corners = typename Factory::Corners;

    using DomainTriangleIndex = geo::StaticBVH<Scalar, Dimension>;

    Mesh();

    Mesh(RightRef<Ansatz> rAnsatzSpace,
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

    /// @brief Take ownership of the refinement forest and rebuild everything.
    void buildSpace(Forest forest, unsigned degree);

    /// @brief Refine leaves until all levels meet the configured lower bound.
    void refineToMinimumDepth(unsigned minDepth);

    /// @brief Rebuild DoF assignment, elements, and cells after forest changes.
    void rebuildDiscretization();

    [[nodiscard]] Forest& forest();

    [[nodiscard]] const Forest& forest() const;

    [[nodiscard]] const Space& space() const;

    [[nodiscard]] Space& space();

    [[nodiscard]] std::span<const std::uint8_t> dofOrders() const;

    [[nodiscard]] std::size_t ansatzCount() const noexcept;

    [[nodiscard]] Ref<const Ansatz> ansatz(std::size_t iAnsatz) const;

    /// @brief Look up a cell by its forest cell index.
    [[nodiscard]] Ref<const Cell> cell(Size treeCell) const;

    /// @brief Look up a cell by its forest cell ID.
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
    struct DomainTriangle {
        std::array<Scalar, 3 * Dimension> vertices;
        DomainData domain;
        std::size_t priority;
    };

    void buildElementsAndCells();

private:
    std::vector<QuadraturePoint<Dimension, Scalar, Scalar>> _quadraturePointSet;

    std::vector<std::pair<DomainData, std::vector<Scalar>>> _domainTriangles;

    std::vector<DomainTriangle> _domainTrianglePrimitives;

    DomainTriangleIndex _domainTriangleIndex;

    std::vector<std::pair<DomainData, Scalar>> _domainMap;

    std::vector<Cell> _cells;

    std::vector<Ansatz> _ansatzes;

    /// @brief Maps a forest cell index to its position in @ref _cells.
    std::vector<Size> _cellOrdinal;

    Ansatz _referenceAnsatz;

    std::unique_ptr<Forest> _forest;

    std::vector<Corners> _baseCorners;

    std::vector<HpMask<Dimension>> _masks;

    std::vector<HpLocationMatrix<Dimension>> _locations;

    std::vector<std::uint8_t> _maskStorage;

    std::vector<Size> _locationStorage;

    std::vector<std::uint8_t> _dofOrderStorage;

    std::optional<Space> _space;

    std::array<unsigned, 2> _treeDepthRange;
}; // class Mesh

void generateMesh(
    Ref<Mesh> rMesh,
    std::span<const Scalar, 2> meshBase,
    std::span<const Scalar, 2> meshLengths,
    RightRef<std::vector<std::pair<Mesh::DomainData, std::vector<Scalar>>>>
        rDomainTriangles,
    std::span<const std::pair<Mesh::DomainData, Scalar>> domainMap,
    Ref<const cie::io::JSONObject> rConfiguration);

} // namespace cie::fem
