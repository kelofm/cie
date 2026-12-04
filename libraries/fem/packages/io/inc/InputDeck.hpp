#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/visit.hpp"
#include "packages/primitives/inc/Box.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <memory>
#include <optional>

namespace cie::fem {

namespace detail {

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class TesselatedBase {
public:
    TesselatedBase();

    TesselatedBase(TesselatedBase&&) noexcept;

    virtual ~TesselatedBase();

    TesselatedBase& operator=(TesselatedBase&&) noexcept;

    [[nodiscard]] std::optional<geo::stack::Box<PhysicalDimension, TScalar>>
    bounds(OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {}) const;

    [[nodiscard]] std::string_view name() const noexcept;

    [[nodiscard]] std::size_t geometryCount() const noexcept;

    [[nodiscard]] unsigned verticesPerGeometry() const noexcept;

    [[nodiscard]] unsigned coordinatesPerVertex() const noexcept;

    [[nodiscard]] std::span<const TScalar> coordinates() const noexcept;

    virtual void load(Ref<cie::io::JSONObject> rConfiguration);

    [[nodiscard]] virtual cie::io::JSONObject makeSchema() const;

protected:
    struct Impl;

    explicit TesselatedBase(std::unique_ptr<Impl> pImpl);

    std::unique_ptr<Impl> _pImpl;
}; // class TesselatedBase

} // namespace detail

template <class TScalar, unsigned Dimension>
class TesselatedDomain
    : public detail::TesselatedBase<TScalar, Dimension, Dimension> {
public:
    using detail::TesselatedBase<TScalar, Dimension, Dimension>::TesselatedBase;

    using detail::TesselatedBase<TScalar, Dimension, Dimension>::operator=;
}; // class TesselatedDomain

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class TesselatedWeakDirichlet
    : public detail::
          TesselatedBase<TScalar, ParametricDimension, PhysicalDimension> {
public:
    TesselatedWeakDirichlet();

    TesselatedWeakDirichlet(TesselatedWeakDirichlet&&) noexcept;

    ~TesselatedWeakDirichlet() override;

    TesselatedWeakDirichlet& operator=(TesselatedWeakDirichlet&&) noexcept;

    [[nodiscard]] std::span<const TScalar> states() const noexcept;

    [[nodiscard]] std::size_t statesPerVertex() const noexcept;

    [[nodiscard]] cie::io::JSONObject makeSchema() const override;

    void load(Ref<cie::io::JSONObject> rConfiguration) override;

    template <class TVisitor>
    void visitGeometries(TVisitor&& rVisitor,
                         OptionalRef<mp::ThreadPoolBase> rMaybeThreads) const {
        using VertexView = std::span<const TScalar, PhysicalDimension>;
        using Geometry = std::array<VertexView, ParametricDimension + 1ul>;

        using StateView = std::span<const TScalar>;
        using GeometryState = std::array<StateView, ParametricDimension + 1ul>;

        const std::size_t statesPerVertex = this->statesPerVertex();

        const auto job = [states = std::span<const TScalar>(this->states()),
                          verticesPerGeometry = this->verticesPerGeometry(),
                          statesPerVertex,
                          &rVisitor](std::size_t iGeometry,
                                     Ref<Geometry> rGeometry) -> void {
            GeometryState state;
            state.front() =
                StateView(states.data() +
                              iGeometry * verticesPerGeometry * statesPerVertex,
                          statesPerVertex);
            for (std::size_t iVertex = 1ul; iVertex < verticesPerGeometry;
                 ++iVertex)
                state[iVertex] =
                    StateView(state[iVertex - 1].end(), statesPerVertex);

            rVisitor(iGeometry, rGeometry, state);
        }; // job

        return geo::detail::visitGeometries<TScalar,
                                            PhysicalDimension,
                                            ParametricDimension + 1ul>(
            job, this->coordinates(), rMaybeThreads);
    } // visitGeometries

private:
    struct Impl;
}; // class TesselatedWeakDirichlet

template <class TScalar, unsigned Dim> class InputDeck {
public:
    using Scalar = TScalar;

    static constexpr inline unsigned Dimension = Dim;

    InputDeck();

    InputDeck(Ref<cie::io::JSONObject> rConfiguration);

    InputDeck(InputDeck&&) noexcept;

    virtual ~InputDeck();

    InputDeck& operator=(InputDeck&&) noexcept;

    [[nodiscard]] std::span<const TesselatedDomain<TScalar, Dim>>
    tesselatedDomains() const noexcept;

    template <unsigned ParametricDimension>
    [[nodiscard]] std::span<
        const TesselatedWeakDirichlet<TScalar, ParametricDimension, Dim>>
    tesselatedWeakDirichlets() const noexcept;

    [[nodiscard]] virtual std::optional<geo::stack::Box<Dim, TScalar>>
    bounds(OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {}) const;

    [[nodiscard]] virtual cie::io::JSONObject makeSchema() const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class InputDeck

template <class T>
concept InputDeckLike =
    std::derived_from<T, InputDeck<typename T::Scalar, T::Dimension>>;

} // namespace cie::fem
