#pragma once

// help the language server
#include "packages/partitioning/inc/AABBox.hpp"

// --- Utility Includes ---
namespace cie::geo {

template <Size Dimension, concepts::Numeric TCoordinate>
Bool AABBox<Dimension, TCoordinate>::contains(
    const stack::Box<Dimension, TCoordinate>& rBox) const noexcept {
    // All points inside
    for (Size dim = 0; dim < Dimension; ++dim) {
        if (rBox.base()[dim] < this->base()[dim] ||
            this->base()[dim] + this->lengths()[dim] <
                rBox.base()[dim] + rBox.lengths()[dim])
            return false;
    }

    return true;
}

template <Size Dimension, concepts::Numeric TCoordinate>
Bool AABBox<Dimension, TCoordinate>::intersects(
    const stack::Box<Dimension, TCoordinate>& rBox) const noexcept {
    for (Size dimension = 0; dimension < Dimension; ++dimension) {
        const TCoordinate thisUpper =
            this->base()[dimension] + this->lengths()[dimension];
        const TCoordinate otherUpper =
            rBox.base()[dimension] + rBox.lengths()[dimension];
        if (thisUpper <= rBox.base()[dimension] ||
            otherUpper <= this->base()[dimension])
            return false;
    }

    return true;
}

template <Size Dimension, concepts::Numeric TCoordinate>
void AABBox<Dimension, TCoordinate>::include(
    const stack::Box<Dimension, TCoordinate>& rBox) noexcept {
    for (Size dim = 0; dim < Dimension; ++dim) {
        auto dBase = rBox.base()[dim] - this->base()[dim];

        if (dBase < static_cast<TCoordinate>(0)) {
            this->base()[dim] += dBase;
            this->lengths()[dim] -= dBase;
        }

        auto thisMax = this->base()[dim] + this->lengths()[dim];
        auto boxMax = rBox.base()[dim] + rBox.lengths()[dim];

        if (thisMax < boxMax)
            this->lengths()[dim] = boxMax - this->base()[dim];
    } // for dim in range(Dimension)
}

} // namespace cie::geo
