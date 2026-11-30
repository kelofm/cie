#pragma once

// --- Internal Includes ---
#include "poisson2D/mesh.hpp"

// --- FEM Includes ---
#include "packages/refinement/inc/HpAdaptation.hpp"

// --- STL Includes ---
#include <memory>
#include <string_view>

namespace cie::fem {

using RefinementStrategy = HpRefinementStrategy<MeshData, Scalar>;

/// @brief Construct a configured Poisson hp-refinement strategy.
[[nodiscard]] std::unique_ptr<RefinementStrategy>
makeRefinementStrategy(std::string_view type, Scalar fluxJumpWeight);

/// @brief Dörfler h-refinement marking with sibling-based coarsening.
[[nodiscard]] HpAdaptationPlan
makeDorflerHAdaptationPlan(Ref<const MeshData> rMeshData,
                           std::span<const Scalar> indicators,
                           const HpRefinementParameters& rParameters);

[[nodiscard]] std::vector<std::uint8_t>
makeAdaptationMarkCodes(Ref<const HpAdaptationPlan> rPlan);

} // namespace cie::fem
