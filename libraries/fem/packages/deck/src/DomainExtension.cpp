// --- FEM Includes ---
#include "packages/deck/inc/DomainExtension.hpp"

// --- Geo Includes ---
#include "packages/partitioning/inc/StaticBVH.hpp"
#include "packages/primitives/inc/PrimitiveView.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <format>
#include <limits>
#include <ranges>
#include <string>
#include <vector>

namespace cie::fem {

template <class TScalar,
          unsigned ParametricDim,
          unsigned PhysicalDim,
          class TDomainData>
struct DomainExtension<TScalar, ParametricDim, PhysicalDim, TDomainData>::Impl {
    using BVH = geo::StaticBVH<TScalar, PhysicalDim>;

    struct Primitive {
        unsigned iDomain;
        std::size_t priority;
        typename BVH::Bounds bounds;
        std::array<TScalar, (ParametricDim + 1) * PhysicalDim> vertices;
    }; // struct Primitive

    struct DomainBundle {
        std::vector<Primitive> primitives;
        std::vector<typename BVH::Bounds> primitiveBounds;
        TDomainData data;
        BVH bvh;
    }; // struct DomainBundle

    std::vector<DomainBundle> domains;
}; // struct DomainExtension::Impl

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::DomainExtension()
    : _pImpl(new Impl) {}

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::DomainExtension(
    std::span<const Domain> domains,
    std::span<const TDD> domainData,
    Ref<cie::io::JSONObject> rConfiguration,
    [[maybe_unused]] OptionalRef<mp::ThreadPoolBase> rMaybeThreadPool)
    : _pImpl(new Impl) {
    // Sanity checks.
    CIE_CHECK(domains.size() == domainData.size(),
              std::format("got {} domains but {} domain data",
                          domains.size(),
                          domainData.size()))

    // Configuration check.
    CIE_BEGIN_EXCEPTION_TRACING
        cie::io::JSONSchema schema(this->makeSchema());
        schema.validateAndFillDefaults(rConfiguration);
    CIE_END_EXCEPTION_TRACING

    // Build BVHs.
    CIE_BEGIN_EXCEPTION_TRACING
        _pImpl->domains.resize(domains.size());

        for (std::size_t iDomain = 0ul; iDomain < domains.size(); ++iDomain) {
            Ref<const Domain> rDomain = domains[iDomain];
            Ref<typename Impl::DomainBundle> rDomainBundle =
                _pImpl->domains[iDomain];

            // Store the data associated with the domain.
            rDomainBundle.data = domainData[iDomain];

            // Allocate memory for primitives.
            const std::size_t primitiveCount = rDomain.geometryCount();
            rDomainBundle.primitives.reserve(primitiveCount);
            rDomainBundle.primitiveBounds.reserve(primitiveCount);

            // Fill primitive container and related structures.
            for (std::size_t iPrimitive = 0ul; iPrimitive < primitiveCount;
                 ++iPrimitive) {
                // Construct new instances.
                Ref<typename Impl::Primitive> rPrimitive =
                    rDomainBundle.primitives.emplace_back();
                rPrimitive.iDomain = static_cast<unsigned>(iDomain);
                rPrimitive.priority = iDomain;
                Ref<typename Impl::BVH::Bounds> rBounds =
                    rDomainBundle.primitiveBounds.emplace_back();

                // Fill primitive coordinates.
                std::copy_n(rDomain.coordinates().data() +
                                iPrimitive * (ParametricDim + 1) * PhysicalDim,
                            (ParametricDim + 1) * PhysicalDim,
                            rPrimitive.vertices.data());

                // Compute bounds.
                for (unsigned iDimension = 0; iDimension < PhysicalDim;
                     ++iDimension) {
                    rBounds.lower[iDimension] = rPrimitive.vertices[iDimension];
                    rBounds.upper[iDimension] = rPrimitive.vertices[iDimension];
                    for (unsigned iVertex = 1; iVertex < (ParametricDim + 1);
                         ++iVertex) {
                        const TS coordinate =
                            rPrimitive
                                .vertices[iVertex * PhysicalDim + iDimension];
                        rBounds.lower[iDimension] =
                            std::min(rBounds.lower[iDimension], coordinate);
                        rBounds.upper[iDimension] =
                            std::max(rBounds.upper[iDimension], coordinate);
                    } // for iVertex
                } // for iDimension
            } // for iPrimitive

            // Build BVH.
            rDomainBundle.bvh.build(rDomainBundle.primitiveBounds);
        } // for iDomain
    CIE_END_EXCEPTION_TRACING
}

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::DomainExtension(
    DomainExtension&&) noexcept = default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::~DomainExtension() =
    default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>&
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::operator=(
    DomainExtension&&) noexcept = default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
void DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::subdomain(
    std::span<const TS> vertices,
    std::span<Ptr<const TDD>> subdomains,
    std::span<std::size_t> ids) const {
    // Sanity checks.
    CIE_CHECK(PhysicalDim * subdomains.size() == vertices.size(),
              std::format("provided {} subdomain slots but {} coordinate slots "
                          "for {}D points",
                          subdomains.size(),
                          vertices.size(),
                          PhysicalDim))

    CIE_CHECK(subdomains.size() == ids.size(),
              std::format("provided {} subdomain slots but {} ID slots",
                          subdomains.size(),
                          ids.size()))

    // Init.
    std::ranges::fill(subdomains, nullptr);
    std::ranges::fill(ids, std::numeric_limits<std::size_t>::max());

    // Find points and fill output arrays.
    CIE_BEGIN_EXCEPTION_TRACING
        std::vector<std::size_t> selectedPriority(
            subdomains.size(), std::numeric_limits<std::size_t>::max());

        for (const auto& rDomainBundle : _pImpl->domains) {
            const auto visitor =
                [&rDomainBundle, &selectedPriority, vertices, subdomains, ids](
                    std::size_t iVertex, std::size_t iPrimitive) -> bool {
                Ref<const typename Impl::Primitive> rPrimitive =
                    rDomainBundle.primitives[iPrimitive];

                // Early exit if the existing hit has priority over the current hit.
                if (selectedPriority[iVertex] < rPrimitive.priority)
                    return true;

                // Early exit if the vertex is not actually inside the primitive.
                const std::span<const TS, PhysicalDim> vertex(
                    vertices.data() + iVertex * PhysicalDim, PhysicalDim);
                if (!geo::PrimitiveView<TS, ParametricDim, PhysicalDim>(
                         std::span<const TS, (ParametricDim + 1) * PhysicalDim>(
                             rPrimitive.vertices.data(),
                             (ParametricDim + 1) * PhysicalDim))
                         .isInside(vertex))
                    return true;

                // Found a hit => set the output.
                selectedPriority[iVertex] = rPrimitive.priority;
                subdomains[iVertex] = &rDomainBundle.data;
                ids[iVertex] = iPrimitive;

                // Stop the search if the found primitive has the highest priority.
                return rPrimitive.priority != 0ul;
            }; // visitor

            // Perform the search.
            [[maybe_unused]] const auto stats =
                rDomainBundle.bvh.visitPointBatch(vertices, visitor);

            // I explicitly assume no overlapping domains here.
            /// @todo Add support for overlapping domains.
            const bool allFound = std::ranges::none_of(
                subdomains, [](Ptr<const TDD> pSubdomain) -> bool {
                    return pSubdomain == nullptr;
                });
            if (allFound)
                break;
        } // for rDomainBundle
    CIE_END_EXCEPTION_TRACING
}

template <class TS, unsigned ParametricDim, unsigned PhysicalDim, class TDD>
cie::io::JSONObject
DomainExtension<TS, ParametricDim, PhysicalDim, TDD>::makeSchema() const {
    return cie::io::JSONObject(std::string{"{}"});
}

#define CIE_INSTANTIATE_DOMAIN_EXTENSION_WITH_DATA(                            \
    TScalar, ParametricDim, PhysicalDim, TDomainData)                          \
    template class DomainExtension<TScalar,                                    \
                                   ParametricDim,                              \
                                   PhysicalDim,                                \
                                   TDomainData>;

#define CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, ParametricDim, PhysicalDim)  \
    CIE_INSTANTIATE_DOMAIN_EXTENSION_WITH_DATA(                                \
        TScalar, ParametricDim, PhysicalDim, float)                            \
    CIE_INSTANTIATE_DOMAIN_EXTENSION_WITH_DATA(                                \
        TScalar, ParametricDim, PhysicalDim, double)

#define CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(TScalar)                      \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 0, 2)                            \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 1, 2)                            \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 2, 2)

CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(float)
CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(double)

#undef CIE_INSTANTIATE_DOMAIN_EXTENSION_WITH_DATA
#undef CIE_INSTANTIATE_DOMAIN_EXTENSION
#undef CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL

} // namespace cie::fem
