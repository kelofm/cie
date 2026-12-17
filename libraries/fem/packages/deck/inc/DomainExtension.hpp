#pragma once

// --- FEM Includes ---
#include "packages/deck/inc/InputDeck.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <memory>
#include <span>

namespace cie::fem {

/// @brief Class storing spatial search structures and other data related to domains.
/// @details @p DomainExtension expands @ref TesselatedDomain with spatial search features
///          that locate which domain a provided point lies in.
template <class TScalar, unsigned ParametricDim, unsigned PhysicalDim>
class DomainExtension {
public:
    using Domain = TesselatedDomain<TScalar, ParametricDim, PhysicalDim>;

    DomainExtension();

    DomainExtension(std::span<const Domain> domains,
                    Ref<cie::io::JSONObject> rConfiguration,
                    OptionalRef<mp::ThreadPoolBase> rMaybeThreadPool = {});

    DomainExtension(DomainExtension&&) noexcept;

    ~DomainExtension();

    DomainExtension& operator=(DomainExtension&&) noexcept;

    /// @brief Fetch the data associated with domains the provided points lie in.
    /// @param[in] points Input points to locate. Coordinates are expected to be provided
    ///            with directions varying fastest.
    /// @param[out] domainIndices Indices of the domains associated with the domain of each provided
    ///             input point in @p points.
    /// @param[out] primitiveIndices Indices of the geometric object the reqested points are located in.
    void subdomain(std::span<const TScalar> points,
                   std::span<std::size_t> domainIndices,
                   std::span<std::size_t> primitiveIndices) const;

    [[nodiscard]] cie::io::JSONObject makeSchema() const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class DomainExtension

template <class TScalar, unsigned PhysicalDim> class DomainExtensionUtility {
private:
    template <std::size_t... Is>
    static auto makeContainer(std::index_sequence<Is...>)
        -> std::tuple<DomainExtension<TScalar, Is, PhysicalDim>...> {
        return {};
    }

public:
    using Container =
        decltype(makeContainer(std::make_index_sequence<PhysicalDim + 1>()));

    static void fill(Ref<Container> rContainer,
                     Ref<const InputDeck<TScalar, PhysicalDim>> rDeck,
                     Ref<cie::io::JSONObject> rConfiguration,
                     OptionalRef<mp::ThreadPoolBase> rMaybeThreads);

    [[nodiscard]] static cie::io::JSONObject makeSchema();
}; // class DomainExtensionUtility

} // namespace cie::fem
