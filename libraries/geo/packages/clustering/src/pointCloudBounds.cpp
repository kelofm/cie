// --- Geo Includes ---
#include "packages/clustering/inc/pointCloudBounds.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/concurrency/inc/ParallelFor.hpp"

// --- STL Includes ---
#include <format>
#include <algorithm>

namespace cie::geo {

template <class TV, unsigned D>
geo::stack::Box<D, TV>
pointCloudBounds(std::span<const TV> coordinates,
                 OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    CIE_CHECK(!(coordinates.size() % 3),
              std::format("coordinate array size must be a multiple of {}, but "
                          "has {} entries",
                          D,
                          coordinates.size()))
    const std::size_t vertexCount = coordinates.size() / D;

    CIE_BEGIN_EXCEPTION_TRACING
        geo::stack::Box<D, TV> box;

        std::fill(box.base().begin(),
                  box.base().end(),
                  std::numeric_limits<TV>::max());
        std::fill(box.lengths().begin(),
                  box.lengths().end(),
                  std::numeric_limits<TV>::min());

        if (!vertexCount)
            return box;

        const auto job =
            [coordinates](std::size_t iVertex,
                          Ref<geo::stack::Box<D, TV>> rBox) -> void {
            for (unsigned iDimension = 0u; iDimension < D; ++iDimension) {
                rBox.base()[iDimension] =
                    std::min<TV>(rBox.base()[iDimension],
                                 coordinates[iVertex * D + iDimension]);
                rBox.lengths()[iDimension] =
                    std::max<TV>(rBox.lengths()[iDimension],
                                 coordinates[iVertex * D + iDimension]);
            } // for iDimension
        }; // job

        if (rMaybeThreads.has_value()) {
            const auto results =
                mp::ParallelFor<std::size_t>(rMaybeThreads.value())
                    .firstPrivate(box)
                    .execute(vertexCount, job)
                    .getPool()
                    .getStorage();
            for (const auto& rStorage : results) {
                Ref<const geo::stack::Box<D, TV>> rBox =
                    rStorage.template get<0>();
                for (unsigned iDimension = 0u; iDimension < D; ++iDimension) {
                    box.base()[iDimension] = std::min<TV>(
                        box.base()[iDimension], rBox.base()[iDimension]);
                    box.lengths()[iDimension] = std::max<TV>(
                        box.lengths()[iDimension], rBox.lengths()[iDimension]);
                }
            }
        } else {
            for (std::size_t iVertex = 0ul; iVertex < vertexCount; ++iVertex)
                job(iVertex, box);
        }

        std::transform(box.lengths().begin(),
                       box.lengths().end(),
                       box.base().begin(),
                       box.lengths().begin(),
                       std::minus<>());
        return box;
    CIE_END_EXCEPTION_TRACING
}

#define CIE_DEFINE_POINT_CLOUD_BOUNDS(TValue, Dimension)                       \
    template geo::stack::Box<Dimension, TValue>                                \
        pointCloudBounds<TValue, Dimension>(std::span<const TValue>,           \
                                            OptionalRef<mp::ThreadPoolBase>);

CIE_DEFINE_POINT_CLOUD_BOUNDS(float, 2)
CIE_DEFINE_POINT_CLOUD_BOUNDS(float, 3)
CIE_DEFINE_POINT_CLOUD_BOUNDS(double, 2)
CIE_DEFINE_POINT_CLOUD_BOUNDS(double, 3)

#undef CIE_DEFINE_POINT_CLOUD_BOUNDS

} // namespace cie::geo
