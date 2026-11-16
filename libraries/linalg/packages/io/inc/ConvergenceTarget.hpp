#pragma once

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"
#include "packages/maths/inc/Comparison.hpp"

// --- STL Includes ---
#include <optional>

namespace cie::linalg {

/// @brief Reason why a solver stopped iterating.
enum class TerminationReason : std::uint8_t {
    Undefined,
    TargetReached,
    IterationLimit,
    Exact
}; // enum class TerminationReason

/// @brief Convergence criteria of a solver.
/// @details The relative criterion is interpreted relative to
///          @ref referenceResidual if it is set. Otherwise the solver
///          falls back to its solve-local initial residual.
template <class TScalar> struct ConvergenceTarget {
    std::optional<TScalar> absoluteResidual = {};

    std::optional<TScalar> relativeResidual = {};

    std::optional<TScalar> referenceResidual = {};
}; // struct ConvergenceTarget

/// @brief Check whether a residual satisfies a single optional threshold.
template <class TScalar>
[[nodiscard]] bool
targetSatisfied(const std::optional<TScalar>& rResidual,
                const std::optional<TScalar>& rThreshold,
                Ref<const utils::Comparison<TScalar>> rComparison) {
    if (!rResidual.has_value() || !rThreshold.has_value())
        return false;
    return rComparison.equal(rResidual.value(), rThreshold.value()) ||
           rComparison.less(rResidual.value(), rThreshold.value());
}

/// @brief Check whether a status satisfies a target.
/// @details Both criteria are combined with OR, matching the historical
///          behavior of the linear solvers.
template <class TScalar>
[[nodiscard]] bool
targetSatisfied(const std::optional<TScalar>& rAbsoluteResidual,
                const std::optional<TScalar>& rRelativeResidual,
                Ref<const ConvergenceTarget<TScalar>> rTarget,
                Ref<const utils::Comparison<TScalar>> rComparison) {
    return targetSatisfied(
               rAbsoluteResidual, rTarget.absoluteResidual, rComparison) ||
           targetSatisfied(
               rRelativeResidual, rTarget.relativeResidual, rComparison);
}

/// @brief Safely compute a residual relative to a reference.
template <class TScalar>
[[nodiscard]] TScalar relativeResidual(TScalar absoluteResidual,
                                       TScalar reference) {
    if (!(TScalar(0) < reference))
        return TScalar(0);
    return absoluteResidual / reference;
}

} // namespace cie::linalg
