// --- FEM Includes ---
#include "packages/deck/inc/EmbeddedDeck.hpp"

namespace cie::fem {

template <class TScalar, unsigned Dim, class TDomainData>
struct EmbeddedDeck<TScalar, Dim, TDomainData>::Impl {

}; // struct EmbeddedDeck::Impl

template <class TS, unsigned D, class TDD>
EmbeddedDeck<TS, D, TDD>::EmbeddedDeck()
    : InputDeck<TS, D>()
    , _pImpl(new Impl) {}

template <class TS, unsigned D, class TDD>
EmbeddedDeck<TS, D, TDD>::EmbeddedDeck(Ref<cie::io::JSONObject> rConfiguration)
    : InputDeck<TS, D>(rConfiguration)
    , _pImpl(new Impl) {}

template <class TS, unsigned D, class TDD>
EmbeddedDeck<TS, D, TDD>::EmbeddedDeck(EmbeddedDeck&&) noexcept = default;

template <class TS, unsigned D, class TDD>
EmbeddedDeck<TS, D, TDD>::~EmbeddedDeck() = default;

template <class TS, unsigned D, class TDD>
EmbeddedDeck<TS, D, TDD>&
EmbeddedDeck<TS, D, TDD>::operator=(EmbeddedDeck&&) noexcept = default;

template <class TS, unsigned D, class TDD>
OptionalRef<const TDD>
EmbeddedDeck<TS, D, TDD>::subdomain(std::string_view) const {
    return {};
}

template <class TS, unsigned D, class TDD>
void EmbeddedDeck<TS, D, TDD>::subdomain(std::span<const TS>,
                                         std::span<Ptr<const TDD>>) const {}

#define CIE_INSTANTIATE_EMBEDDED_DECK_WITH_DATA(TScalar, Dim, TDomainData)     \
    template class EmbeddedDeck<TScalar, Dim, TDomainData>;

#define CIE_INSTANTIATE_EMBEDDED_DECK_FULL(TScalar, Dim)                       \
    CIE_INSTANTIATE_EMBEDDED_DECK_WITH_DATA(TScalar, Dim, float)               \
    CIE_INSTANTIATE_EMBEDDED_DECK_WITH_DATA(TScalar, Dim, double)

#define CIE_INSTANTIATE_EMBEDDED_DECK_PARTIAL(TScalar)                         \
    CIE_INSTANTIATE_EMBEDDED_DECK_FULL(TScalar, 2)                             \
    //CIE_INSTANTIATE_EMBEDDED_DECK_FULL(TScalar, 3)

CIE_INSTANTIATE_EMBEDDED_DECK_PARTIAL(float)
CIE_INSTANTIATE_EMBEDDED_DECK_PARTIAL(double)

#undef CIE_INSTANTIATE_EMBEDDED_DECK_WITH_DATA
#undef CIE_INSTANTIATE_EMBEDDED_DECK_FULL
#undef CIE_INSTANTIATE_EMBEDDED_DECK_PARTIAL

} // namespace cie::fem
