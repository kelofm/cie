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
template <class TScalar,
          unsigned ParametricDim,
          unsigned PhysicalDim,
          class TData>
class DomainExtension {
public:
    static_assert(!std::is_same_v<TData, void>);

    using Domain = TesselatedDomain<TScalar, ParametricDim, PhysicalDim>;

    DomainExtension();

    DomainExtension(std::span<const Domain> domains,
                    std::span<const TData> domainData,
                    Ref<cie::io::JSONObject> rConfiguration,
                    OptionalRef<mp::ThreadPoolBase> rMaybeThreadPool);

    DomainExtension(DomainExtension&&) noexcept;

    ~DomainExtension();

    DomainExtension& operator=(DomainExtension&&) noexcept;

    /// @brief Fetch the data associated with domains the provided points lie in.
    /// @param[in] points Input points to locate. Coordinates are expected to be provided
    ///            with directions varying fastest.
    /// @param[out] data Pointers to domain data associated with the domain of each provided
    ///             input point in @p points.
    /// @param[out] ids Identifiers of the geometric object the reqested points are located in.
    void subdomain(std::span<const TScalar> points,
                   std::span<Ptr<const TData>> data,
                   std::span<std::size_t> ids) const;

    [[nodiscard]] cie::io::JSONObject makeSchema() const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class DomainExtension

} // namespace cie::fem
