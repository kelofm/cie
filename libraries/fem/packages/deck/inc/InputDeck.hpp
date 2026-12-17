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
#include <span>
#include <vector>
#include <string>

namespace cie::fem {

template <concepts::Numeric TScalar,
          unsigned ParametricDim,
          unsigned PhysicalDim>
class TesselatedDomain {
public:
    using Scalar = TScalar;

    inline static constexpr unsigned ParametricDimension = ParametricDim;

    inline static constexpr unsigned PhysicalDimension = PhysicalDim;

    TesselatedDomain();

    /// @brief Construct a tesselation from explicit vertex coordinates.
    /// @param[in] name Domain name.
    /// @param[in] coordinates Vertex coordinates in vertex-major order,
    ///            with each vertex storing @p PhysicalDim components.
    TesselatedDomain(std::string name, std::span<const TScalar> coordinates);

    TesselatedDomain(TesselatedDomain&&) noexcept;

    virtual ~TesselatedDomain();

    TesselatedDomain& operator=(TesselatedDomain&&) noexcept;

    [[nodiscard]] std::optional<geo::stack::Box<PhysicalDim, TScalar>>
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

    explicit TesselatedDomain(std::unique_ptr<Impl> pImpl);

    std::unique_ptr<Impl> _pImpl;
}; // class TesselatedDomain

/// @brief Class responsible for loading and storing the geometric discretizations of domains and boundaries.
/// @details Discretizations are grouped by their parametric dimensions that describe the number of independent
///          variables required to span the domain. The physical dimensions of all discretizations are shared,
///          even if their parametric dimensions are lower (parametric dimensions cannot be higher than physical ones).
///
///          This class does not distinguish between domains and boundaries.
template <class TScalar, unsigned Dim> class InputDeck {
public:
    using Scalar = TScalar;

    static constexpr inline unsigned Dimension = Dim;

    InputDeck();

    InputDeck(Ref<cie::io::JSONObject> rConfiguration);

    InputDeck(InputDeck&&) noexcept;

    virtual ~InputDeck();

    InputDeck& operator=(InputDeck&&) noexcept;

    [[nodiscard]] virtual std::vector<std::string> domainNames() const;

    /// @brief Fetch the set of discretizations of a parametric dimension.
    template <unsigned ParametricDim>
        requires(ParametricDim <= Dim)
    [[nodiscard]] std::span<const TesselatedDomain<TScalar, ParametricDim, Dim>>
    tesselatedDomains() const noexcept;

    /// @brief Compute the bounding box including all stored discretizations.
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
