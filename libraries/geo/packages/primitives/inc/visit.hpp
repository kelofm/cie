#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/SegmentSet.hpp"
#include "packages/io/inc/STLIO.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/functional.hpp"
#include "packages/stl_extension/inc/OptionalRef.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/concurrency/inc/ParallelFor.hpp"

// --- STL Includes ---
#include <array>
#include <span>

namespace cie::geo {

namespace detail {

template <class TScalar,
          unsigned Dimension,
          unsigned VerticesPerGeometry,
          concepts::FunctionWithSignature<
              void,
              std::size_t,
              Ref<const std::array<std::span<const TScalar, Dimension>,
                                   VerticesPerGeometry>>> TVisitor>
void visitGeometries(TVisitor&& rVisitor,
                     std::span<const TScalar> coordinates,
                     OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    const auto job = [coordinates, &rVisitor](std::size_t iGeometry) -> void {
        using VertexView = std::span<const TScalar, Dimension>;
        using Geometry = std::array<VertexView, VerticesPerGeometry>;

        Geometry geometry;
        geometry.front() = VertexView(
            coordinates.data() + iGeometry * Dimension * VerticesPerGeometry,
            Dimension);
        for (std::size_t iVertex = 1ul; iVertex < geometry.size(); ++iVertex) {
            geometry[iVertex] =
                VertexView(geometry[iVertex - 1].end(), Dimension);
        }

        rVisitor(iGeometry, geometry);
    }; // job

    const std::size_t geometryCount = 0ul;
    if (rMaybeThreads.has_value() && 1 < rMaybeThreads.value().size()) {
        mp::ParallelFor<std::size_t>(rMaybeThreads.value()).execute(job);
    } else {
        for (std::size_t iGeometry = 0ul; iGeometry < geometryCount;
             ++iGeometry)
            job(iGeometry);
    }
}

} // namespace detail

template <class TScalar, unsigned Dimension, class TVisitor>
void visitSegments(TVisitor&& rVisitor,
                   std::span<const TScalar> coordinates,
                   OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    return detail::visitGeometries<TScalar, Dimension, 2u, TVisitor>(
        rVisitor, coordinates, rMaybeThreads);
}

template <class TScalar, unsigned Dimension, class TVisitor>
void visitTriangles(TVisitor&& rVisitor,
                    std::span<const TScalar> coordinates,
                    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    return detail::visitGeometries<TScalar, Dimension, 3u, TVisitor>(
        rVisitor, coordinates, rMaybeThreads);
}

} // namespace cie::geo
