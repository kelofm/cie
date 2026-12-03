#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/visit.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <memory>
#include <vector>

namespace cie::fem {

namespace detail {

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class TesselatedBase {
public:
    TesselatedBase();

    virtual ~TesselatedBase() = default;

    [[nodiscard]] std::size_t geometryCount() const noexcept;

    [[nodiscard]] unsigned verticesPerGeometry() const noexcept;

    [[nodiscard]] unsigned coordinatesPerVertex() const noexcept;

    [[nodiscard]] std::span<const TScalar> coordinates() const noexcept;

    virtual void load(Ref<io::JSONObject> rConfiguration);

    [[nodiscard]] virtual io::JSONSchema makeSchema() const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class TesselatedBase

} // namespace detail

template <class TScalar, unsigned Dimension>
class TesselatedDomain
    : public detail::TesselatedBase<TScalar, Dimension, Dimension> {
public:
    using detail::TesselatedBase<TScalar, Dimension, Dimension>::TesselatedBase;
}; // class TesselatedDomain

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
class TesselatedWeakDirichlet
    : public detail::
          TesselatedBase<TScalar, ParametricDimension, PhysicalDimension> {
public:
    using detail::TesselatedBase<TScalar,
                                 ParametricDimension,
                                 PhysicalDimension>::TesselatedBase;

    [[nodiscard]] std::span<const TScalar> states() const noexcept {
        return _states;
    }

    [[nodiscard]] std::size_t statesPerVertex() const noexcept {
        const std::size_t vertexCount =
            this->coordiantes().size() / this->coordinatesPerVertex();
        return this->states().size() / vertexCount;
    }

    template <class TVisitor>
    void visitGeometries(TVisitor&& rVisitor,
                         OptionalRef<mp::ThreadPoolBase> rMaybeThreads) const {
        using VertexView = std::span<const TScalar, PhysicalDimension>;
        using Geometry = std::array<VertexView, ParametricDimension>;

        using StateView = std::span<const TScalar>;
        using GeometryState = std::array<StateView, ParametricDimension>;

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
            for (std::size_t iVertex = 1ul; iVertex < statesPerVertex;
                 ++iVertex)
                states[iVertex] =
                    StateView(states[iVertex - 1].end(), statesPerVertex);

            rVisitor(iGeometry, rGeometry, state);
        }; // job

        return geo::detail::
            visitGeometries<TScalar, PhysicalDimension, ParametricDimension>(
                job, this->coordinates(), rMaybeThreads);
    } // visitGeometries

private:
    std::vector<TScalar> _states;
}; // class TesselatedWeakDirichlet

template <class TScalar, unsigned Dimension> class InputDeck {
public:
    InputDeck();

    InputDeck(Ref<io::JSONObject> config);

    ~InputDeck();

    [[nodiscard]] std::span<const TesselatedDomain<TScalar, Dimension>>
    domains() const noexcept;

    template <unsigned ParametricDimension>
    [[nodiscard]] std::span<
        const TesselatedWeakDirichlet<TScalar, ParametricDimension, Dimension>>
    tesselatedWeakDirichlets() const noexcept;

    [[nodiscard]] io::JSONObject configuration() const;

    [[nodiscard]] io::JSONObject schema() const;

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class InputDeck

} // namespace cie::fem
