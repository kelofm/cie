// --- FEM Includes ---
#include "packages/io/inc/InputDeck.hpp"
#include "packages/io/inc/VTKHDF.hpp"

// --- Geo Includes ---
#include "packages/clustering/inc/pointCloudBounds.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/logging.hpp"

// --- STL Includes ---
#include <filesystem>
#include <format>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace cie::fem {

namespace detail {

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
struct TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::Impl {
    virtual ~Impl() = default;

    std::string name;

    std::vector<TScalar> coordinates;

    struct Loader {
        virtual ~Loader() = default;

        virtual void load(Ref<Impl> rImpl,
                          Ref<cie::io::JSONObject> rConfiguration) const = 0;

        [[nodiscard]] virtual cie::io::JSONObject makeSchema() const = 0;
    }; // struct Loader

#ifdef CIE_ENABLE_HDF5
    struct HDF5Loader : Loader {
        using Prefix = cie::io::VTKHDF::Input::Prefix;

        struct Topology {
            std::vector<std::size_t> connectivity;

            std::vector<std::size_t> offsets;
        }; // struct Topology

        [[nodiscard]] static Topology
        readTopology(Ref<const Prefix> rGroupPrefix,
                     Ref<const cie::io::VTKHDF::Input> rInput) {
            CIE_BEGIN_EXCEPTION_TRACING
                const auto connectivityShape =
                    rInput.datasetShape(rGroupPrefix / "Connectivity");
                CIE_CHECK(
                    connectivityShape.size() == 1,
                    std::format("expecting the \"Connectivity\" dataset of "
                                "group \"{}\" to have rank 1, but got rank {}",
                                rGroupPrefix.string(),
                                connectivityShape.size()))
                std::vector<std::size_t> connectivity(
                    rInput.datasetSize(rGroupPrefix / "Connectivity"));
                rInput.readDataset<std::size_t>(rGroupPrefix / "Connectivity",
                                                connectivity);

                const auto offsetShape =
                    rInput.datasetShape(rGroupPrefix / "Offsets");
                CIE_CHECK(
                    offsetShape.size() == 1,
                    std::format("expecting the \"Offsets\" dataset of group "
                                "\"{}\" to have rank 1, but got rank {}",
                                rGroupPrefix.string(),
                                offsetShape.size()))
                std::vector<std::size_t> offsets(
                    rInput.datasetSize(rGroupPrefix / "Offsets"));
                rInput.readDataset<std::size_t>(rGroupPrefix / "Offsets",
                                                offsets);

                CIE_CHECK(!offsets.empty(),
                          "the VTKHDF offset array must not be empty")
                CIE_CHECK(
                    offsets.front() == 0ul,
                    std::format("expecting the first VTKHDF offset to be 0, "
                                "but got {}",
                                offsets.front()))
                CIE_CHECK(
                    offsets.back() == connectivity.size(),
                    std::format("expecting the last VTKHDF offset to be {}, "
                                "but got {}",
                                connectivity.size(),
                                offsets.back()))

                return Topology{std::move(connectivity), std::move(offsets)};
            CIE_END_EXCEPTION_TRACING
        }

        [[nodiscard]] static std::vector<TScalar>
        expandPointData(std::span<const TScalar> pointData,
                        std::size_t pointComponentCount,
                        std::size_t outputComponentCount,
                        std::size_t pointCount,
                        Ref<const Topology> rTopology) {
            CIE_BEGIN_EXCEPTION_TRACING
                CIE_CHECK(outputComponentCount <= pointComponentCount,
                          std::format("cannot expand {}-component point data "
                                      "into {}-component output",
                                      pointComponentCount,
                                      outputComponentCount))

                constexpr std::size_t verticesPerGeometry =
                    ParametricDimension + 1ul;

                // Expand the connectivity into an STL-style array of per-cell
                // vertices, duplicating shared points.
                std::vector<TScalar> output;
                output.reserve(rTopology.connectivity.size() *
                               outputComponentCount);

                for (std::size_t iCell = 0ul;
                     iCell + 1ul < rTopology.offsets.size();
                     ++iCell) {
                    const std::size_t begin = rTopology.offsets[iCell];
                    const std::size_t end = rTopology.offsets[iCell + 1ul];

                    CIE_CHECK(
                        end - begin == verticesPerGeometry,
                        std::format("expecting {} vertices per geometry, but "
                                    "cell {} has {}",
                                    verticesPerGeometry,
                                    iCell,
                                    end - begin))

                    for (std::size_t iConnectivity = begin; iConnectivity < end;
                         ++iConnectivity) {
                        const std::size_t iPoint =
                            rTopology.connectivity[iConnectivity];
                        CIE_CHECK(
                            iPoint < pointCount,
                            std::format("cell {} references point {}, but the "
                                        "unstructured grid has only {} points",
                                        iCell,
                                        iPoint,
                                        pointCount))

                        const std::size_t pointBegin =
                            iPoint * pointComponentCount;
                        output.insert(output.end(),
                                      pointData.begin() + pointBegin,
                                      pointData.begin() + pointBegin +
                                          outputComponentCount);
                    } // for iConnectivity in range(begin, end)
                } // for iCell in range(offsets.size() - 1)

                return output;
            CIE_END_EXCEPTION_TRACING
        }

        [[nodiscard]] cie::io::JSONObject makeSchema() const override {
            return cie::io::JSONObject(std::string{R"({
    "type" : "object",
    "properties" : {
        "file" : {
            "type" : "string",
            "pattern" : "^.*\\.(h5|hdf|hdf5|vtkhdf)$"
        },
        "group" : {
            "type" : "string",
            "pattern" : "^/.*$"
        },
        "type" : {
            "const" : "tesselated"
        }
    },
    "required" : ["file", "group", "type"]
})"});
        }

        void load(Ref<Impl> rImpl,
                  Ref<cie::io::JSONObject> rConfiguration) const override {
            CIE_BEGIN_EXCEPTION_TRACING
                const auto schema = cie::io::JSONSchema(this->makeSchema());
                schema.validateAndFillDefaults(rConfiguration);
            CIE_END_EXCEPTION_TRACING

            CIE_BEGIN_EXCEPTION_TRACING
                const std::filesystem::path filePath =
                    rConfiguration["file"].as<std::string>();
                const Prefix groupPrefix =
                    rConfiguration["group"].as<std::string>();
                rImpl.name = groupPrefix.filename().string();

                cie::io::VTKHDF::Input input(filePath);

                // Vertex coordinates are stored as a (vertexCount, 3) dataset.
                const auto vertexShape =
                    input.datasetShape(groupPrefix / "Points");
                CIE_CHECK(
                    vertexShape.size() == 2,
                    std::format("expecting the \"Points\" dataset of group "
                                "\"{}\" to have rank 2, but got rank {}",
                                groupPrefix.string(),
                                vertexShape.size()))
                CIE_CHECK(PhysicalDimension <= vertexShape[1],
                          std::format("expecting points with at least {} "
                                      "components, but got {}",
                                      PhysicalDimension,
                                      vertexShape[1]))

                std::vector<TScalar> points(
                    input.datasetSize(groupPrefix / "Points"));
                input.readDataset<TScalar>(groupPrefix / "Points", points);

                const auto topology = readTopology(groupPrefix, input);
                rImpl.coordinates = expandPointData(points,
                                                    vertexShape[1],
                                                    PhysicalDimension,
                                                    vertexShape[0],
                                                    topology);

            CIE_END_EXCEPTION_TRACING
        }
    }; // struct HDF5Loader
#endif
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
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::TesselatedBase(
    std::unique_ptr<Impl> pImpl)
    : _pImpl(std::move(pImpl)) {}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::TesselatedBase(
    TesselatedBase&& rRhs) noexcept = default;

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>&
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::operator=(
    TesselatedBase&& rRhs) noexcept = default;

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::
    ~TesselatedBase() = default;

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::string_view
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::name()
    const noexcept {
    return _pImpl->name;
}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::optional<geo::stack::Box<PhysicalDimension, TScalar>>
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::bounds(
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) const {
    std::optional<geo::stack::Box<PhysicalDimension, TScalar>> maybeBounds;
    CIE_BEGIN_EXCEPTION_TRACING
        if (!this->coordinates().empty())
            maybeBounds = geo::pointCloudBounds<TScalar, PhysicalDimension>(
                this->coordinates(), rMaybeThreads);
    CIE_END_EXCEPTION_TRACING
    return maybeBounds;
}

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
    return ParametricDimension + 1;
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

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
void TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::load(
    Ref<cie::io::JSONObject> rConfiguration) {
    std::unique_ptr<typename Impl::Loader> pLoader;
    cie::io::JSONObject schemaDefinition = this->makeSchema();

    CIE_BEGIN_EXCEPTION_TRACING

#ifdef CIE_ENABLE_HDF5
        // Check whether the input configuration matches the HDF5 loader.
        CIE_BEGIN_EXCEPTION_TRACING
            cie::io::JSONSchema subschema(schemaDefinition["oneOf"][0]);
            if (subschema.isValid(rConfiguration))
                pLoader = std::make_unique<typename Impl::HDF5Loader>();
        CIE_END_EXCEPTION_TRACING
#endif

        CIE_CHECK(pLoader,
                  std::format("No loader could be constructed from the "
                              "following definition:\n{}",
                              (std::stringstream() << schemaDefinition).str()))
    CIE_END_EXCEPTION_TRACING

    CIE_BEGIN_EXCEPTION_TRACING
        pLoader->load(*_pImpl, rConfiguration);
    CIE_END_EXCEPTION_TRACING
}

template <concepts::Numeric TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
cie::io::JSONObject
TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::makeSchema()
    const {
    CIE_BEGIN_EXCEPTION_TRACING
        cie::io::JSONObject schema(std::string{R"({
            "oneOf" : []
        })"});
#ifdef CIE_ENABLE_HDF5
        schema["oneOf"].push_back(typename Impl::HDF5Loader().makeSchema());
#endif
        return schema;
    CIE_END_EXCEPTION_TRACING
}

} // namespace detail

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
struct TesselatedWeakDirichlet<TScalar,
                               ParametricDimension,
                               PhysicalDimension>::Impl
    : detail::TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>::
          Impl {
    std::vector<TScalar> states;

#ifdef CIE_ENABLE_HDF5
    using Base =
        detail::TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>;
    using BaseImpl = typename Base::Impl;
    using BaseHDF5Loader = typename BaseImpl::HDF5Loader;

    struct HDF5Loader : BaseHDF5Loader {
        using Prefix = typename BaseHDF5Loader::Prefix;

        void load(Ref<BaseImpl> rImpl,
                  Ref<cie::io::JSONObject> rConfiguration) const override {
            CIE_BEGIN_EXCEPTION_TRACING
                BaseHDF5Loader::load(rImpl, rConfiguration);

                const std::filesystem::path filePath =
                    rConfiguration["file"].as<std::string>();
                const Prefix groupPrefix =
                    rConfiguration["group"].as<std::string>();
                const std::string stateName =
                    rConfiguration["state"].as<std::string>();

                cie::io::VTKHDF::Input input(filePath);

                // Read the nodal state from PointData.
                const Prefix statePrefix =
                    groupPrefix / "PointData" / stateName;
                const auto stateShape = input.datasetShape(statePrefix);
                CIE_CHECK(
                    stateShape.size() == 1 || stateShape.size() == 2,
                    std::format("expecting the \"{}\" dataset of group "
                                "\"{}\" to have rank 1 or 2, but got rank {}",
                                stateName,
                                statePrefix.parent_path().string(),
                                stateShape.size()))
                const std::size_t stateComponentCount =
                    stateShape.size() == 1 ? 1ul : stateShape[1];
                std::vector<TScalar> pointStates(
                    input.datasetSize(statePrefix));
                input.readDataset<TScalar>(statePrefix, pointStates);

                const auto vertexShape =
                    input.datasetShape(groupPrefix / "Points");
                CIE_CHECK(vertexShape.size() == 2,
                          std::format("expecting the \"Points\" dataset of "
                                      "group \"{}\" to have rank 2, but got "
                                      "rank {}",
                                      groupPrefix.string(),
                                      vertexShape.size()))
                CIE_CHECK(stateShape[0] == vertexShape[0],
                          std::format("expecting PointData \"{}\" to have {} "
                                      "entries, but got {}",
                                      stateName,
                                      vertexShape[0],
                                      stateShape[0]))

                const auto topology =
                    BaseHDF5Loader::readTopology(groupPrefix, input);
                Ref<Impl> rWeakImpl = static_cast<Ref<Impl>>(rImpl);
                rWeakImpl.states =
                    BaseHDF5Loader::expandPointData(pointStates,
                                                    stateComponentCount,
                                                    stateComponentCount,
                                                    vertexShape[0],
                                                    topology);

            CIE_END_EXCEPTION_TRACING
        }

        [[nodiscard]] cie::io::JSONObject makeSchema() const override {
            auto schema = BaseHDF5Loader::makeSchema();
            schema["properties"].add("state",
                                     cie::io::JSONObject(std::string{R"({
    "type" : "string",
    "pattern" : "^.*$"
})"}),
                                     true);
            schema["required"].push_back(std::string("state"));
            return schema;
        }
    }; // struct HDF5Loader
#endif
}; // struct TesselatedWeakDirichlet::Impl

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    TesselatedWeakDirichlet()
    : detail::TesselatedBase<TScalar, ParametricDimension, PhysicalDimension>(
          std::make_unique<Impl>()) {}

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    TesselatedWeakDirichlet(TesselatedWeakDirichlet&&) noexcept = default;

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    ~TesselatedWeakDirichlet() = default;

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>&
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
operator=(TesselatedWeakDirichlet&&) noexcept = default;

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::span<const TScalar>
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    states() const noexcept {
    return static_cast<Ref<const Impl>>(*this->_pImpl).states;
}

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
std::size_t
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    statesPerVertex() const noexcept {
    const std::size_t vertexCount =
        this->coordinates().size() / this->coordinatesPerVertex();
    return vertexCount
               ? static_cast<Ref<const Impl>>(*this->_pImpl).states.size() /
                     vertexCount
               : 0ul;
}

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
cie::io::JSONObject
TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    makeSchema() const {
    CIE_BEGIN_EXCEPTION_TRACING
        cie::io::JSONObject schema(std::string{R"({
            "oneOf" : []
        })"});
#ifdef CIE_ENABLE_HDF5
        schema["oneOf"].push_back(typename Impl::HDF5Loader().makeSchema());
#endif
        return schema;
    CIE_END_EXCEPTION_TRACING
}

template <class TScalar,
          unsigned ParametricDimension,
          unsigned PhysicalDimension>
void TesselatedWeakDirichlet<TScalar, ParametricDimension, PhysicalDimension>::
    load(Ref<cie::io::JSONObject> rConfiguration) {
    std::unique_ptr<typename Impl::Loader> pLoader;
    cie::io::JSONObject schemaDefinition = this->makeSchema();

    CIE_BEGIN_EXCEPTION_TRACING

#ifdef CIE_ENABLE_HDF5
        // Check whether the input configuration matches the HDF5 loader.
        CIE_BEGIN_EXCEPTION_TRACING
            cie::io::JSONSchema subschema(schemaDefinition["oneOf"][0]);
            if (subschema.isValid(rConfiguration))
                pLoader = std::make_unique<typename Impl::HDF5Loader>();
        CIE_END_EXCEPTION_TRACING
#endif

        CIE_CHECK(pLoader,
                  std::format("No loader could be constructed from the "
                              "following definition:\n{}",
                              (std::stringstream() << schemaDefinition).str()))
    CIE_END_EXCEPTION_TRACING

    CIE_BEGIN_EXCEPTION_TRACING
        pLoader->load(*this->_pImpl, rConfiguration);
    CIE_END_EXCEPTION_TRACING
}

template <class TScalar, unsigned Dim> struct InputDeck<TScalar, Dim>::Impl {
    /// @details Utility function generating a tuple of classes with dimensions
    ///          ranging from @p 1 to @p Dimension.
    template <template <class, unsigned, unsigned> class T, std::size_t... Is>
    static auto makeMemberTuple(std::index_sequence<Is...>)
        -> std::tuple<std::vector<T<TScalar, Is + 1, Dimension>>...> {
        return {};
    }

    std::vector<TesselatedDomain<TScalar, Dimension>> tesselatedDomains;

    using TesselatedWeakDirichletSets =
        decltype(makeMemberTuple<TesselatedWeakDirichlet>(
            std::make_index_sequence<Dimension>()));
    TesselatedWeakDirichletSets tesselatedWeakDirichlets;

    struct DefaultDomain {
        TScalar scale = 1;
    }; // struct DefaultDomain
    DefaultDomain defaultDomain;
}; // struct InputDeck::Impl

template <class TScalar, unsigned Dim>
InputDeck<TScalar, Dim>::InputDeck()
    : _pImpl(new Impl) {}

template <class TScalar, unsigned Dim>
InputDeck<TScalar, Dim>::InputDeck(Ref<cie::io::JSONObject> rConfiguration)
    : InputDeck() {
    // Validate the input configuration.
    CIE_BEGIN_EXCEPTION_TRACING
        const auto schema = cie::io::JSONSchema(this->makeSchema());
        schema.validateAndFillDefaults(rConfiguration);
    CIE_END_EXCEPTION_TRACING

    const int verbosity = rConfiguration["verbosity"].as<int>();

    // Load tesselatedDomains.
    CIE_BEGIN_EXCEPTION_TRACING
        CIE_OPTIONAL_LOG_BLOCK(2 <= verbosity, "load tesselatedDomains")
        const std::size_t domainCount =
            rConfiguration["tesselatedDomains"].size();
        for (std::size_t iDomain = 0ul; iDomain < domainCount; ++iDomain) {
            const std::string representation =
                rConfiguration["tesselatedDomains"][iDomain]["type"]
                    .as<std::string>();

            if (representation == "tesselated") {
                _pImpl->tesselatedDomains.emplace_back();
                cie::io::JSONObject domainConfiguration =
                    rConfiguration["tesselatedDomains"][iDomain];
                _pImpl->tesselatedDomains.back().load(domainConfiguration);

                if (3 <= verbosity)
                    utils::LoggerSingleton::get().log(
                        std::format("loaded \"{}\"",
                                    _pImpl->tesselatedDomains.back().name()));
            } /*if representation == "tesselated"*/ else if (representation ==
                                                             "default") {
                _pImpl->defaultDomain.scale = static_cast<TScalar>(
                    rConfiguration["tesselatedDomains"][iDomain]["scale"]
                        .as<double>());
            } /*else if representation == "default"*/ else {
                CIE_THROW(
                    Exception,
                    std::format("invalid domain type: \"{}\"", representation))
            }
        } // for iDomain
    CIE_END_EXCEPTION_TRACING

    // Load dirichlet constraints.
    CIE_BEGIN_EXCEPTION_TRACING
        const auto makeWeakDirichlet =
            [verbosity, &rConfiguration](auto& rWeakDirichletArray) -> void {
            using TWeakDirichlet = typename std::remove_cvref_t<
                decltype(rWeakDirichletArray)>::value_type;
            const std::size_t parametricDimension =
                TWeakDirichlet().verticesPerGeometry() - 1;
            const std::string propertyName =
                std::format("dirichlet-{}d", parametricDimension);
            CIE_OPTIONAL_LOG_BLOCK(2 <= verbosity,
                                   std::format("load {}", propertyName))

            const std::size_t entryCount = rConfiguration[propertyName].size();
            for (std::size_t iEntry = 0ul; iEntry < entryCount; ++iEntry) {
                CIE_BEGIN_EXCEPTION_TRACING
                    rWeakDirichletArray.emplace_back();
                    cie::io::JSONObject weakDirichletConfiguration =
                        rConfiguration[propertyName][iEntry];
                    rWeakDirichletArray.back().load(weakDirichletConfiguration);

                    if (3 <= verbosity)
                        utils::LoggerSingleton::get().log(
                            std::format("loaded \"{}\"",
                                        rWeakDirichletArray.back().name()));
                CIE_END_EXCEPTION_TRACING
            } // for iEntry
        }; // makeDomain

        std::apply(
            [&makeWeakDirichlet](auto&... rPack) -> void {
                (makeWeakDirichlet(rPack), ...);
            },
            _pImpl->tesselatedWeakDirichlets);
    CIE_END_EXCEPTION_TRACING
}

template <class TScalar, unsigned Dim>
InputDeck<TScalar, Dim>::InputDeck(InputDeck&&) noexcept = default;

template <class TScalar, unsigned Dim>
InputDeck<TScalar, Dim>::~InputDeck() = default;

template <class TScalar, unsigned Dim>
InputDeck<TScalar, Dim>&
InputDeck<TScalar, Dim>::operator=(InputDeck&&) noexcept = default;

template <class TScalar, unsigned Dim>
std::span<const TesselatedDomain<TScalar, Dim>>
InputDeck<TScalar, Dim>::tesselatedDomains() const noexcept {
    return _pImpl->tesselatedDomains;
}

template <class TScalar, unsigned Dim>
template <unsigned ParametricDimension>
std::span<const TesselatedWeakDirichlet<TScalar, ParametricDimension, Dim>>
InputDeck<TScalar, Dim>::tesselatedWeakDirichlets() const noexcept {
    return std::get<ParametricDimension - 1>(_pImpl->tesselatedWeakDirichlets);
}

template <class TScalar, unsigned Dim>
std::optional<geo::stack::Box<Dim, TScalar>> InputDeck<TScalar, Dim>::bounds(
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) const {
    std::optional<geo::stack::Box<Dimension, TScalar>> output;

    CIE_BEGIN_EXCEPTION_TRACING
        // Consider domain bounds.
        for (const auto& rDomain : this->tesselatedDomains()) {
            const auto maybeBounds = rDomain.bounds(rMaybeThreads);
            if (maybeBounds.has_value()) {
                if (output.has_value())
                    geo::stack::extend(output.value(), maybeBounds.value());
                else
                    output = maybeBounds;
            } // if maybeBounds
        } // for rDomains

        // Consider dirichlet bounds.
        const auto weakDirichletBounds =
            [&rMaybeThreads, &output](const auto& rWeakDirichletArray) -> void {
            for (const auto& rWeakDirichlet : rWeakDirichletArray) {
                const auto maybeBounds = rWeakDirichlet.bounds(rMaybeThreads);
                if (maybeBounds.has_value()) {
                    if (output.has_value())
                        geo::stack::extend(output.value(), maybeBounds.value());
                    else
                        output = maybeBounds;
                } // if maybeBounds
            } // for rWeakDirichlet
        }; // weakDirichletBounds

        std::apply(
            [&weakDirichletBounds](const auto&... rTuple) -> void {
                (weakDirichletBounds(rTuple), ...);
            },
            _pImpl->tesselatedWeakDirichlets);
    CIE_END_EXCEPTION_TRACING

    return output;
}

template <class TScalar, unsigned Dim>
cie::io::JSONObject InputDeck<TScalar, Dim>::makeSchema() const {
    cie::io::JSONObject schema(std::string{R"({
            "type" : "object",
            "properties" : {
                "verbosity" : {
                    "type" : "integer",
                    "minimum" : 0,
                    "maximum" : 4,
                    "default" : 1
                },
                "tesselatedDomains" : {
                    "type" : "array",
                    "default" : [],
                    "items" : {
                        "oneOf" : [
                            {
                                "type" : "object",
                                "properties" : {
                                    "type" : {
                                        "const" : "default"
                                    },
                                    "scale" : {
                                        "type" : "number",
                                        "minimum" : 0,
                                        "default" : 1e-6
                                    }
                                },
                                "required" : ["type", "scale"]
                            }
                        ]
                    }
                }
            }
        })"});

    // Add domain configuration.
    schema["properties"]["tesselatedDomains"]["items"]["oneOf"].push_back(
        TesselatedDomain<TScalar, Dimension>().makeSchema());

    // Add tesselated weak dirichlet configuration.
    const auto addTesselatedWeakDirichletSchema =
        [&schema](const auto& rTesselatedWeakDirichletArray) -> void {
        typename std::remove_cvref_t<decltype(rTesselatedWeakDirichletArray)>::
            value_type tesselatedWeakDirichlet;
        const std::string propertyName = std::format(
            "dirichlet-{}d", tesselatedWeakDirichlet.verticesPerGeometry() - 1);
        cie::io::JSONObject subschema;
        subschema.add("type", "array");
        subschema.add("items", tesselatedWeakDirichlet.makeSchema());
        subschema.add("default", cie::io::JSONObject(std::string("[]")));
        schema["properties"].add(propertyName, subschema);
    }; // addTesselatedWeakDirichletSchema

    std::apply(
        [&addTesselatedWeakDirichletSchema](const auto&... rPack) -> void {
            (addTesselatedWeakDirichletSchema(rPack), ...);
        },
        _pImpl->tesselatedWeakDirichlets);

    return schema;
}

#define CIE_INSTANTIATE_TESSELATED_WEAK_DIRICHLET(TScalar)                     \
    template class TesselatedWeakDirichlet<TScalar, 1, 2>;                     \
    template class TesselatedWeakDirichlet<TScalar, 2, 2>;

CIE_INSTANTIATE_TESSELATED_WEAK_DIRICHLET(float)
CIE_INSTANTIATE_TESSELATED_WEAK_DIRICHLET(double)
#undef CIE_INSTANTIATE_TESSELATED_WEAK_DIRICHLET

#define CIE_INSTANTIATE_INPUT_DECK_2(TScalar, Dim)                             \
    template class InputDeck<TScalar, Dim>;                                    \
    template std::span<const TesselatedWeakDirichlet<TScalar, 1, Dim>>         \
    InputDeck<TScalar, Dim>::tesselatedWeakDirichlets<1>() const noexcept;     \
    template std::span<const TesselatedWeakDirichlet<TScalar, 2, Dim>>         \
    InputDeck<TScalar, Dim>::tesselatedWeakDirichlets<2>() const noexcept;

CIE_INSTANTIATE_INPUT_DECK_2(float, 2)
CIE_INSTANTIATE_INPUT_DECK_2(double, 2)
#undef CIE_INSTANTIATE_INPUT_DECK_2

} // namespace cie::fem
