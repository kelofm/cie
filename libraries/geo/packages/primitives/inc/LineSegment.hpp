#pragma once

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <span>
#include <algorithm>
#include <limits>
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
        // Segment direction and the query vertex offset from the segment's
        // first endpoint.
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

        // Reject degenerate segments.
        const TScalar segmentNorm = std::inner_product(segmentDirection.begin(),
                                                       segmentDirection.end(),
                                                       segmentDirection.begin(),
                                                       static_cast<TScalar>(0));
        if (segmentNorm <= TScalar(0))
            return false;

        // Reject vertices whose projection falls outside the segment.
        const TScalar vertexProjectionNorm =
            std::inner_product(vertexDirection.begin(),
                               vertexDirection.end(),
                               segmentDirection.begin(),
                               static_cast<TScalar>(0));
        if (vertexProjectionNorm < TScalar(0) ||
            segmentNorm < vertexProjectionNorm)
            return false;

        // Reject vertices that are not on the segment's supporting line.
        const TScalar normalDistanceNorm =
            std::inner_product(vertexDirection.begin(),
                               vertexDirection.end(),
                               vertexDirection.begin(),
                               static_cast<TScalar>(0)) -
            vertexProjectionNorm * vertexProjectionNorm / segmentNorm;
        const TScalar tolerance =
            TScalar(32) * std::numeric_limits<TScalar>::epsilon() * segmentNorm;
        return normalDistanceNorm <= tolerance;
    }

private:
    std::span<const TScalar, 2 * Dimension> _vertices;
}; // class LineSegmentView

} // namespace cie::geo
