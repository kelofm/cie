#pragma once

// --- STL Includes ---
#include <span>

namespace cie::geo {

template <class TScalar, unsigned Dimension> class VertexView {
public:
    constexpr VertexView() noexcept = default;

    constexpr VertexView(std::span<const TScalar, Dimension> vertex)
        : _vertex(vertex) {}

    [[nodiscard]] constexpr bool
    isInside(std::span<const TScalar, Dimension> vertex) const noexcept {
        for (std::size_t iDimension = 0; iDimension < Dimension; ++iDimension)
            if (vertex[iDimension] != _vertex[iDimension])
                return false;
        return true;
    }

private:
    std::span<const TScalar, Dimension> _vertex;
}; // class VertexView

} // namespace cie::geo
