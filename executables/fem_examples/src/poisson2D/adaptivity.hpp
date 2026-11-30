#pragma once

// --- Internal Includes ---
#include "poisson2D/mesh.hpp"

// --- FEM Includes ---
#include "packages/refinement/inc/HpAdaptation.hpp"

namespace cie::fem {

/// @brief Cellwise strong-residual indicator for the source-free Poisson model.
[[nodiscard]] std::vector<Scalar>
computeResidualIndicators(Ref<Mesh> rMesh, std::span<const Scalar> solution);

/// @brief Dörfler h-refinement marking with sibling-based coarsening.
[[nodiscard]] HpAdaptationPlan
makeResidualAdaptationPlan(Ref<const MeshData> rMeshData,
                           std::span<const Scalar> indicators,
                           Scalar refineFraction,
                           Scalar coarsenFraction,
                           unsigned minDepth,
                           unsigned maxDepth);

[[nodiscard]] std::vector<std::uint8_t>
makeAdaptationMarkCodes(Ref<const HpAdaptationPlan> rPlan);

} // namespace cie::fem
