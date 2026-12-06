#pragma once

// --- FEM Includes ---
#include "packages/deck/inc/InputDeck.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- STL Includes ---
#include <memory>
#include <span>

namespace cie::fem {

/// @brief Class storing domains, embedded domains, their related data, and spatial search structures on them.
/// @details @p EmbeddedDeck expands @ref InputDeck with information on what each domain represents
///          (domain or boundary), as well as spatial search features that locate which domain a provided
///          point lies in.
template <class TScalar, unsigned Dim, class TDomainData>
class EmbeddedDeck : public InputDeck<TScalar, Dim> {
public:
    static_assert(!std::is_same_v<TDomainData, void>);

    EmbeddedDeck();

    EmbeddedDeck(Ref<cie::io::JSONObject> rConfiguration);

    EmbeddedDeck(EmbeddedDeck&&) noexcept;

    ~EmbeddedDeck();

    EmbeddedDeck& operator=(EmbeddedDeck&&) noexcept;

    [[nodiscard]] OptionalRef<const TDomainData>
    subdomain(std::string_view domainName) const;

    /// @brief Fetch the data associated with domains the provided points lie in.
    /// @param[in] points Input points to locate. Coordinates are expected to be provided
    ///            with directions varying fastest.
    /// @param[out] data Pointers to domain data associated with the domain of each provided
    ///             input point in @p points.
    void subdomain(std::span<const TScalar> points,
                   std::span<Ptr<const TDomainData>> data) const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class EmbeddedDeck

} // namespace cie::fem
