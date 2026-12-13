#pragma once

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <span>
#include <algorithm>
#include <numeric>
#include <array>

namespace cie::geo {

template <class TScalar, unsigned Dimension> class LineSegmentView {
public:
    constexpr LineSegmentView() noexcept = default;

    constexpr LineSegmentView(
        std::span<const TScalar, 2 * Dimension> vertices) noexcept
        : _vertices(vertices) {}

    [[nodiscard]] constexpr bool
    isInside(std::span<const TScalar, Dimension> vertex) const noexcept {
        std::array<TScalar, Dimension> segmentDirection, vertexDirection;
        std::transform(_vertices.data() + Dimension,
                       _vertices.data() + 2 * Dimension,
                       _vertices.data(),
                       segmentDirection.data(),
                       std::minus());
        std::transform(_vertices.data() + Dimension,
                       _vertices.data() + 2 * Dimension,
                       vertex.data(),
                       vertexDirection.data(),
                       std::minus());
        const TScalar vertexProjectionNorm =
            std::inner_product(vertexDirection.begin(),
                               vertexDirection.end(),
                               segmentDirection.begin(),
                               static_cast<TScalar>(0));
        if (0 <= vertexProjectionNorm) {
            const TScalar segmentNorm =
                std::inner_product(segmentDirection.begin(),
                                   segmentDirection.end(),
                                   segmentDirection.begin(),
                                   static_cast<TScalar>(0));
            return vertexProjectionNorm <= segmentNorm;
        } /*if 0 <= vertexProjectionNorm*/ else { return false; }
    }

private:
    std::span<const TScalar, 2 * Dimension> _vertices;
}; // class LineSegmentView

} // namespace cie::geo
