#pragma once

// --- Internal Includes ---
#include "poisson2D/definitions.hpp"
#include "poisson2D/CellData.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/MeshBase.hpp"
#include "packages/numeric/inc/KDTreeQuadraturePointFactory.hpp"
#include "packages/io/inc/GraphML.hpp"
#include "packages/refinement/inc/HpSpace.hpp"

// --- Utility Includes ---
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <memory>
#include <optional>
#include <vector>


namespace cie::fem {


/// @brief Data structure common to the entire refinement-tree based mesh.
class MeshData : public MeshBase<Ansatz> {
public:
    using DomainData = Scalar;

    using Tree = HpTree<Dimension>;

    using Space = HpSpace<Dimension>;

    MeshData();

    MeshData(
        RightRef<Ansatz> rAnsatzSpace,
        RightRef<std::vector<std::pair<DomainData,std::vector<Scalar>>>> domainTriangles,
        std::span<const std::pair<DomainData,Scalar>> domainMap,
        Ref<const cie::io::JSONObject> rConfiguration);

    KDTreeQuadraturePointFactory<
        Dimension,
        Scalar,
        Cell,
        Scalar
    > makeQuadratureRule(Ref<const Cell> rCell) const;

    void subdomain(
        std::span<const Scalar> points,
        std::span<DomainData> subdomains) const;

    std::span<const std::pair<
        DomainData,
        Scalar>
    > domainMap() const noexcept;

    void setCells(RightRef<std::vector<Cell>> rCells) noexcept;

    /// @brief Allocate the DoF-assignment storage and build the tree view.
    void buildSpace(Tree tree, unsigned degree);

    [[nodiscard]] const Space& space() const;

    [[nodiscard]] Space& space();

    std::span<const std::pair<
        DomainData,
        std::vector<Scalar>>
    > domainTriangles() const noexcept {
            return _domainTriangles;
    }

    [[nodiscard]] constexpr std::span<const Cell> cells() const noexcept {
        return _cells;
    }

    [[nodiscard]] constexpr std::span<Cell> cells() noexcept {
        return _cells;
    }

private:
    friend struct io::GraphML::Serializer<MeshData>;

    friend struct io::GraphML::Deserializer<MeshData>;

    /// @brief Set of quadrature points for a default local hypercube.
    /// @details These quadrature points are used while constructing
    ///          cell-specific quadrature rules.
    std::vector<QuadraturePoint<Dimension,Scalar,Scalar>> _quadraturePointSet;

    std::vector<std::pair<
        DomainData,
        std::vector<Scalar>>
    > _domainTriangles;

    std::vector<std::pair<
        DomainData,
        Scalar>
    > _domainMap;

    std::vector<Cell> _cells;

    /// @brief Refinement tree owned by the mesh; @ref _space views it.
    std::unique_ptr<Tree> _tree;

    std::vector<unsigned> _degrees;

    std::vector<HpMask<Dimension>> _masks;

    std::vector<HpLocationMatrix<Dimension>> _locations;

    std::vector<std::uint8_t> _maskStorage;

    std::vector<Size> _locationStorage;

    std::optional<Space> _space;

    std::array<unsigned,2> _treeDepthRange;
}; // class MeshData


} // namespace cie::fem
