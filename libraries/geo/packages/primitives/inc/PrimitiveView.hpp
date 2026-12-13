#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/Vertex.hpp"
#include "packages/primitives/inc/LineSegment.hpp"
#include "packages/primitives/inc/Triangle.hpp"

namespace cie::geo {

namespace detail {

template <class TScalar, unsigned ParametricDim, unsigned PhysicalDim>
struct PrimitiveViewSelector {};

template <class TScalar, unsigned PhysicalDim>
struct PrimitiveViewSelector<TScalar, 0, PhysicalDim> {
    using type = VertexView<TScalar, PhysicalDim>;
};

template <class TScalar, unsigned PhysicalDim>
    requires(1 <= PhysicalDim)
struct PrimitiveViewSelector<TScalar, 1, PhysicalDim> {
    using type = LineSegmentView<TScalar, PhysicalDim>;
};

template <class TScalar, unsigned PhysicalDim>
    requires(2 <= PhysicalDim)
struct PrimitiveViewSelector<TScalar, 2, PhysicalDim> {
    using type = TriangleView<TScalar, PhysicalDim>;
};

} // namespace detail

template <class TScalar, unsigned ParametricDim, unsigned PhysicalDim>
using PrimitiveView = typename cie::geo::detail::
    PrimitiveViewSelector<TScalar, ParametricDim, PhysicalDim>::type;

} // namespace cie::geo
