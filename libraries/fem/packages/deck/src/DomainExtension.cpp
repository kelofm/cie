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
#include <string>
#include <vector>

namespace cie::fem {

template <class TScalar, unsigned ParametricDim, unsigned PhysicalDim>
struct DomainExtension<TScalar, ParametricDim, PhysicalDim>::Impl {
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
        BVH bvh;
    }; // struct DomainBundle

    std::vector<DomainBundle> domains;
}; // struct DomainExtension::Impl

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
DomainExtension<TS, ParametricDim, PhysicalDim>::DomainExtension()
    : _pImpl(new Impl) {}

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
DomainExtension<TS, ParametricDim, PhysicalDim>::DomainExtension(
    std::span<const Domain> domains,
    Ref<cie::io::JSONObject> rConfiguration,
    [[maybe_unused]] OptionalRef<mp::ThreadPoolBase> rMaybeThreadPool)
    : _pImpl(new Impl) {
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

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
DomainExtension<TS, ParametricDim, PhysicalDim>::DomainExtension(
    DomainExtension&&) noexcept = default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
DomainExtension<TS, ParametricDim, PhysicalDim>::~DomainExtension() = default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
DomainExtension<TS, ParametricDim, PhysicalDim>&
DomainExtension<TS, ParametricDim, PhysicalDim>::operator=(
    DomainExtension&&) noexcept = default;

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
void DomainExtension<TS, ParametricDim, PhysicalDim>::subdomain(
    std::span<const TS> vertices,
    std::span<std::size_t> domainIndices,
    std::span<std::size_t> primitiveIndices) const {
    // Sanity checks.
    CIE_CHECK(PhysicalDim * domainIndices.size() == vertices.size(),
              std::format("provided {} subdomain slots but {} coordinate slots "
                          "for {}D points",
                          domainIndices.size(),
                          vertices.size(),
                          PhysicalDim))

    CIE_CHECK(domainIndices.size() == primitiveIndices.size(),
              std::format("provided {} subdomain slots but {} ID slots",
                          domainIndices.size(),
                          primitiveIndices.size()))

    // Init.
    std::ranges::fill(domainIndices, std::numeric_limits<std::size_t>::max());
    std::ranges::fill(primitiveIndices,
                      std::numeric_limits<std::size_t>::max());

    // Find points and fill output arrays.
    CIE_BEGIN_EXCEPTION_TRACING
        // Initialize vertex priorities.
        std::vector<std::size_t> selectedPriority(
            domainIndices.size(), std::numeric_limits<std::size_t>::max());

        for (std::size_t iDomain = 0ul; iDomain < _pImpl->domains.size();
             ++iDomain) {
            Ref<const typename Impl::DomainBundle> rDomainBundle =
                _pImpl->domains[iDomain];
            const auto visitor =
                [&rDomainBundle,
                 &selectedPriority,
                 iDomain,
                 vertices,
                 domainIndices,
                 primitiveIndices](std::size_t iVertex,
                                   std::size_t iPrimitive) -> bool {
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
                domainIndices[iVertex] = iDomain;
                primitiveIndices[iVertex] = iPrimitive;

                // Stop the search if the found primitive has the highest priority.
                return rPrimitive.priority != 0ul;
            }; // visitor

            // Perform the search.
            [[maybe_unused]] const auto stats =
                rDomainBundle.bvh.visitPointBatch(vertices, visitor);

            // I explicitly assume no overlapping domains here.
            /// @todo Add support for overlapping domains.
            const bool allFound =
                std::ranges::none_of(domainIndices, [](std::size_t i) -> bool {
                    return i != std::numeric_limits<std::size_t>::max();
                });
            if (allFound)
                break;
        } // for rDomainBundle
    CIE_END_EXCEPTION_TRACING
}

template <class TS, unsigned ParametricDim, unsigned PhysicalDim>
cie::io::JSONObject
DomainExtension<TS, ParametricDim, PhysicalDim>::makeSchema() const {
    return cie::io::JSONObject(std::string{"{}"});
}

template <class TS, unsigned PhysicalDim>
void DomainExtensionUtility<TS, PhysicalDim>::fill(
    Ref<Container> rContainer,
    Ref<const InputDeck<TS, PhysicalDim>> rDeck,
    Ref<cie::io::JSONObject> rConfiguration,
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    const auto job =
        [&rDeck, &rConfiguration, &rMaybeThreads](auto& rExtension) -> void {
        CIE_BEGIN_EXCEPTION_TRACING
            cie::io::JSONSchema schema(DomainExtensionUtility::makeSchema());
            schema.validateAndFillDefaults(rConfiguration);
        CIE_END_EXCEPTION_TRACING
        CIE_BEGIN_EXCEPTION_TRACING
            using Extension = std::remove_cvref_t<decltype(rExtension)>;
            constexpr unsigned parametricDimension =
                Extension::Domain::ParametricDimension;
            const auto& rDomains =
                rDeck.template tesselatedDomains<parametricDimension>();
            cie::io::JSONObject subconfiguration =
                rConfiguration[std::format("{}D", parametricDimension)];
            rExtension = Extension(rDomains, subconfiguration, rMaybeThreads);
        CIE_END_EXCEPTION_TRACING
    }; // job

    std::apply([&job](auto&... rPack) -> void { (job(rPack), ...); },
               rContainer);
}

template <class TS, unsigned PhysicalDim>
cie::io::JSONObject DomainExtensionUtility<TS, PhysicalDim>::makeSchema() {
    CIE_BEGIN_EXCEPTION_TRACING
        cie::io::JSONObject schema;
        Container extensionContainer;
        const auto job = [&schema](const auto& rExtension) -> void {
            constexpr unsigned parametricDimension = std::remove_cvref_t<
                decltype(rExtension)>::Domain::ParametricDimension;
            cie::io::JSONObject subschema = rExtension.makeSchema();
            schema.add(std::format("{}D", parametricDimension), subschema);
        }; // job

        std::apply([&job](const auto&... rPack) { (job(rPack), ...); },
                   extensionContainer);

        return schema;
    CIE_END_EXCEPTION_TRACING
}

#define CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, ParametricDim, PhysicalDim)  \
    template class DomainExtension<TScalar, ParametricDim, PhysicalDim>;

#define CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(TScalar)                      \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 0, 2)                            \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 1, 2)                            \
    CIE_INSTANTIATE_DOMAIN_EXTENSION(TScalar, 2, 2)                            \
    template class DomainExtensionUtility<TScalar, 0>;                         \
    template class DomainExtensionUtility<TScalar, 1>;                         \
    template class DomainExtensionUtility<TScalar, 2>;

CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(float)
CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL(double)

#undef CIE_INSTANTIATE_DOMAIN_EXTENSION_WITH_DATA
#undef CIE_INSTANTIATE_DOMAIN_EXTENSION
#undef CIE_INSTANTIATE_DOMAIN_EXTENSION_PARTIAL

} // namespace cie::fem
