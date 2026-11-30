#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/typedefs.hpp"

// --- STL Includes ---
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace cie::fem {

/// @brief Requested action for a currently active hp leaf.
/// @details Numeric codes are written to VTK cell data: 0=keep, 1=h-refine,
///          2=h-coarsen, 3=p-increase, 4=p-decrease.
enum class HpAdaptationAction : std::uint8_t {
    Keep = 0,
    HRefine = 1,
    HCoarsen = 2,
    PIncrease = 3,
    PDecrease = 4
};

/// @brief Adaptation decision attached to a tree cell.
/// @details For p-actions, @p targetDegree is the requested new degree. For
///          h-actions and Keep it is ignored. Coarsening marks are attached to
///          each child leaf in the sibling group to be coarsened.
struct HpAdaptationMark {
    Size treeCell = 0;

    HpAdaptationAction action = HpAdaptationAction::Keep;

    unsigned targetDegree = 0;
};

/// @brief Per-iteration adaptation decisions.
class HpAdaptationPlan {
    public:
    HpAdaptationPlan() = default;

    explicit HpAdaptationPlan(std::vector<HpAdaptationMark> marks)
        : _marks(std::move(marks)) {}

    [[nodiscard]] std::span<const HpAdaptationMark> marks() const noexcept {
        return _marks;
    }

    [[nodiscard]] bool hasChanges() const noexcept {
        for (const auto& mark : _marks)
            if (mark.action != HpAdaptationAction::Keep)
                return true;
        return false;
    }

    private:
    std::vector<HpAdaptationMark> _marks;
};

} // namespace cie::fem
