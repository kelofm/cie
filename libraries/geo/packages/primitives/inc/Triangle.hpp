#pragma once

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <span>
#include <algorithm>
#include <numeric>
#include <array>
#include <ranges>

namespace cie::geo {

template <class TScalar, unsigned Dimension> class TriangleView {
public:
    constexpr TriangleView() noexcept = default;

    constexpr TriangleView(std::span<const TScalar, 3 * Dimension> vertices)
        : _vertices(vertices) {}

    [[nodiscard]] constexpr bool
    isInside(std::span<const TScalar, Dimension> vertex) const noexcept {
        // Construct edges.
        std::array<std::array<TScalar, Dimension>, 2> edges;
        std::transform(_vertices.data() + Dimension,
                       _vertices.data() + 2 * Dimension,
                       _vertices.data(),
                       edges.front().data(),
                       std::minus());
        std::transform(_vertices.data() + 2 * Dimension,
                       _vertices.data() + 3 * Dimension,
                       _vertices.data(),
                       edges.back().data(),
                       std::minus());

        // Offset query vertex from the triangle's first vertex.
        std::array<TScalar, Dimension> vertexDirection;
        std::transform(vertex.begin(),
                       vertex.end(),
                       _vertices.data(),
                       vertexDirection.data(),
                       std::minus());

        // Compute edge projection norms.
        const std::array<TScalar, 3> edgeProjectionNorms{
            // Edge 0 norm.
            std::inner_product(edges.front().begin(),
                               edges.front().end(),
                               edges.front().data(),
                               static_cast<TScalar>(0)),

            // Edge projection norm.
            std::inner_product(edges.front().begin(),
                               edges.front().end(),
                               edges.back().data(),
                               static_cast<TScalar>(0)),

            // Edge 1 norm.
            std::inner_product(edges.back().begin(),
                               edges.back().end(),
                               edges.back().data(),
                               static_cast<TScalar>(0))};

        // Compute vertex projection norms.
        const std::array<TScalar, 2> vertexProjectionNorms{
            // Projection onto edge 0.
            std::inner_product(edges.front().begin(),
                               edges.front().end(),
                               vertexDirection.data(),
                               static_cast<TScalar>(0)),

            // Projection onto edge 1.
            std::inner_product(edges.back().begin(),
                               edges.back().end(),
                               vertexDirection.data(),
                               static_cast<TScalar>(0))};

        // Compute unnormalized barycentric coordinates.
        const std::array<TScalar, 2> localCoordinates{
            edgeProjectionNorms.back() * vertexProjectionNorms.front() -
                edgeProjectionNorms[1] * vertexProjectionNorms.back(),
            edgeProjectionNorms.front() * vertexProjectionNorms.back() -
                edgeProjectionNorms[1] * vertexProjectionNorms.front()};

        // Check for early exit.
        if (std::ranges::any_of(localCoordinates, [](const TScalar coordinate) {
                return coordinate < 0;
            }))
            return false;

        // No luck => check opposite edge.
        const TScalar projectionDenominator =
            edgeProjectionNorms.front() * edgeProjectionNorms.back() -
            edgeProjectionNorms[1] * edgeProjectionNorms[1];
        if (projectionDenominator <= TScalar(0))
            return false;
        return localCoordinates.front() + localCoordinates.back() <=
               projectionDenominator;
    }

private:
    std::span<const TScalar, 3 * Dimension> _vertices;
}; // class TriangleView

} // namespace cie::geo
