#pragma once

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <vector>
#include <span>
#include <format>

namespace cie::geo {

template <concepts::Numeric TScalar,
          unsigned Dimension,
          class TAllocator = std::allocator<TScalar>>
class SegmentSet {
public:
    SegmentSet() noexcept
        requires std::is_default_constructible_v<TAllocator>
    = default;

    SegmentSet(std::vector<TScalar, TAllocator>&& rCoordinates)
        : _coordinates(std::move(rCoordinates)) {
        CIE_CHECK(!(_coordinates.size() % Dimension),
                  std::format("coordinate array size must be a multiple of {}, "
                              "but got one with a size of {}",
                              Dimension,
                              _coordinates.size()))
    }

    [[nodiscard]] std::size_t segmentCount() const noexcept {
        return _coordinates.size() / Dimension;
    }

    [[nodiscard]] std::span<TScalar> coordinates() const noexcept {
        return _coordinates();
    }

private:
    /// @brief Stores coordinates as x0, y0, ..., x1, y1, ...
    std::vector<TScalar, TAllocator> _coordinates;
}; // class SegmentSet

} // namespace cie::geo
