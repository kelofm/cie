// --- FEM Includes ---
#include "packages/io/inc/InputDeck.hpp"
#include "packages/io/inc/VTKHDF.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <format>
#include <tuple>

namespace cie::fem {

namespace detail {

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
struct TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::Impl {
    std::size_t id;

    std::string name;

    std::vector<TScalar> coordinates;

    struct Loader {
        virtual ~Loader() = default;

        virtual void load(Ref<Impl> rImpl,
                          Ref<cie::io::JSONObject> rConfiguration) const = 0;

        [[nodiscard]] virtual cie::io::JSONSchema makeSchema() const = 0;
    }; // struct Loader

    struct HDF5Loader : Loader {
        void load(Ref<Impl>, Ref<cie::io::JSONObject>) const override {}

        [[nodiscard]] cie::io::JSONSchema makeSchema() const override {
            return cie::io::JSONSchema(cie::io::JSONObject(std::string{R"({
    "type" : "object",
    "properties" : {
        "file" : {
            "type" : "string",
            "pattern" : "^.*\\.(h5|hdf|hdf5|vtkhdf)$",
            "default" : "input.vtkhdf"
        },
        "group" : {
            "type" : "string",
            "pattern" : "^/.*$",
            "default" : "/path/to/input/group"
        }
    }
})"}));
        }
    };
}; // struct TesselatedBase::Impl

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::
    TesselatedBase()
    : _pImpl(new Impl) {}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::size_t
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::geometryCount()
    const noexcept {
    return _pImpl->coordinates.size() / this->verticesPerGeometry() /
           this->coordinatesPerVertex();
}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
unsigned TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::
    verticesPerGeometry() const noexcept {
    return ParametricDimension;
}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
unsigned TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::
    coordinatesPerVertex() const noexcept {
    return PhysicalDimension;
}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::span<const TScalar>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::coordinates()
    const noexcept {
    return _pImpl->coordinates;
}

} // namespace detail

template <class TScalar, unsigned Dimension>
struct InputDeck<TScalar, Dimension>::Impl {
    static cie::io::JSONObject makeSchema() {
        return cie::io::JSONObject(std::string{R"({
    "type" : "object",
    "properties" : {
        "dirichlet" : {
            "type" : ""
        }
    }
            })"});
    }

    /// @details Utility function generating a tuple of classes with dimensions
    ///          ranging from @p 1 to @p Dimension.
    template <template <class, unsigned, unsigned> class T, std::size_t... Is>
    static auto makeMemberTuple(std::index_sequence<Is...>)
        -> std::tuple<std::vector<T<TScalar, Is + 1, Dimension>>...> {
        return {};
    }

    std::vector<TesselatedDomain<TScalar, Dimension>> domains;

    using TesselatedWeakDirichletSets =
        decltype(makeMemberTuple<TesselatedWeakDirichlet>(
            std::make_index_sequence<Dimension>()));
    TesselatedWeakDirichletSets tesselatedWeakDirichlets;

    cie::io::JSONObject configuration;
}; // struct InputDeck::Impl

template <class TScalar, unsigned Dimension>
InputDeck<TScalar, Dimension>::InputDeck()
    : _pImpl(new Impl) {}

template <class TScalar, unsigned Dimension>
InputDeck<TScalar, Dimension>::InputDeck(Ref<cie::io::JSONObject> configuration)
    : InputDeck() {
    _pImpl->configuration = configuration;
}

template <class TScalar, unsigned Dimension>
InputDeck<TScalar, Dimension>::~InputDeck() = default;

template <class TScalar, unsigned Dimension>
std::span<const TesselatedDomain<TScalar, Dimension>>
InputDeck<TScalar, Dimension>::domains() const noexcept {
    return _pImpl->domains;
}

template <class TScalar, unsigned Dimension>
template <unsigned ParametricDimension>
std::span<
    const TesselatedWeakDirichlet<TScalar, ParametricDimension, Dimension>>
InputDeck<TScalar, Dimension>::tesselatedWeakDirichlets() const noexcept {
    return std::get<ParametricDimension - 1>(_pImpl->tesselatedWeakDirichlets);
}

#define CIE_INSTANTIATE_INPUT_DECK_2(TScalar, Dimension)                       \
    template class InputDeck<TScalar, Dimension>;                              \
    template std::span<const TesselatedWeakDirichlet<TScalar, 1, Dimension>>   \
    InputDeck<TScalar, Dimension>::tesselatedWeakDirichlets<1>()               \
        const noexcept;                                                        \
    template std::span<const TesselatedWeakDirichlet<TScalar, 2, Dimension>>   \
    InputDeck<TScalar, Dimension>::tesselatedWeakDirichlets<2>()               \
        const noexcept;

CIE_INSTANTIATE_INPUT_DECK_2(float, 2)
CIE_INSTANTIATE_INPUT_DECK_2(double, 2)

} // namespace cie::fem
