#pragma once

// --- Internal Includes ---
#include "poisson2D/MeshData.hpp"
#include "poisson2D/CellData.hpp"

// --- Utility Includes ---
#include "packages/io/inc/json.hpp"


namespace cie::fem {


/// @brief Mesh type.
/// @details The mesh is represented by a forest of hp-refinement trees owned by
///          @ref MeshData. Finite elements are the leaves of the trees; DoFs are
///          issued by the refinement tree's location matrices.
class Mesh {
public:
    using Data = MeshData;

    Mesh() = default;

    [[nodiscard]] MeshData& data() noexcept { return _data; }

    [[nodiscard]] const MeshData& data() const noexcept { return _data; }

private:
    MeshData _data;
}; // class Mesh


void generateMesh(
    Ref<Mesh> rMesh,
    std::span<const Scalar,2> meshBase,
    std::span<const Scalar,2> meshLengths,
    RightRef<std::vector<std::pair<
        MeshData::DomainData,
        std::vector<Scalar>>>
    > rDomainTriangles,
    std::span<const std::pair<MeshData::DomainData,Scalar>> domainMap,
    Ref<const cie::io::JSONObject> rConfiguration);


} // namespace cie::fem
