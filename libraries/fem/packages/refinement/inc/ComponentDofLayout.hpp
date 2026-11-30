#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <limits>
#include <span>
#include <vector>

namespace cie::fem {

class ComponentDofLayout {
    public:
    ComponentDofLayout(std::size_t spatialDofCount,
                       std::size_t componentCount = 1)
        : _spatialDofCount(spatialDofCount)
        , _componentCount(componentCount) {
        CIE_CHECK(0 < componentCount,
                  "A field must have at least one component")
        CIE_CHECK(spatialDofCount <=
                      std::numeric_limits<std::size_t>::max() / componentCount,
                  "Component DoF count overflows size_t")
    }

    [[nodiscard]] constexpr std::size_t spatialDofCount() const noexcept {
        return _spatialDofCount;
    }

    [[nodiscard]] constexpr std::size_t componentCount() const noexcept {
        return _componentCount;
    }

    [[nodiscard]] constexpr std::size_t dofCount() const noexcept {
        return _spatialDofCount * _componentCount;
    }

    [[nodiscard]] constexpr std::size_t
    globalIndex(std::size_t component, std::size_t spatialDof) const {
        CIE_OUT_OF_RANGE_CHECK(component < _componentCount)
        CIE_OUT_OF_RANGE_CHECK(spatialDof < _spatialDofCount)
        return component * _spatialDofCount + spatialDof;
    }

    [[nodiscard]] std::vector<std::size_t>
    expandDofs(std::span<const std::size_t> spatialDofs) const {
        constexpr std::size_t invalidDof =
            std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> expanded(spatialDofs.size() * _componentCount,
                                          invalidDof);
        for (std::size_t component = 0; component < _componentCount;
             ++component)
            for (std::size_t iLocal = 0; iLocal < spatialDofs.size();
                 ++iLocal) {
                const std::size_t spatialDof = spatialDofs[iLocal];
                if (spatialDof != invalidDof)
                    expanded[component * spatialDofs.size() + iLocal] =
                        this->globalIndex(component, spatialDof);
            }
        return expanded;
    }

    [[nodiscard]] std::vector<std::uint8_t>
    expandOrders(std::span<const std::uint8_t> spatialOrders) const {
        std::vector<std::uint8_t> expanded;
        expanded.reserve(spatialOrders.size() * _componentCount);
        for (std::size_t component = 0; component < _componentCount;
             ++component)
            expanded.insert(
                expanded.end(), spatialOrders.begin(), spatialOrders.end());
        return expanded;
    }

    private:
    std::size_t _spatialDofCount;
    std::size_t _componentCount;
};

} // namespace cie::fem
