#pragma once

// --- FEM Includes ---
#include "packages/numeric/inc/QuadraturePoint.hpp"
#include "packages/numeric/inc/CellBase.hpp"
#include "packages/maths/inc/IdentityTransform.hpp"
#include "packages/graph/inc/Graph.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"

// --- STL Includes ---
#include <type_traits>
#include <algorithm>
#include <vector>

namespace cie::fem {

template <class T, class TQuadraturePointData = void>
concept QuadraturePointFactoryLike =
    cie::concepts::UnsignedInteger<
        std::remove_const_t<decltype(T::Dimension)>> &&
    QuadraturePointLike<typename T::Value, TQuadraturePointData> &&
    cie::concepts::Numeric<typename T::Value::Value::Value> &&
    requires(
        T& rInstance,
        std::span<QuadraturePoint<T::Dimension,
                                  typename T::Value::Value::Value,
                                  TQuadraturePointData>> quadraturePoints) {
        { rInstance(quadraturePoints) } -> cie::concepts::UnsignedInteger;
    }; // concept QuadraturePointFactoryLike

template <class T,
          class TCell = CellBase<1, float, maths::IdentityTransform<float, 1>>,
          class TQuadraturePointData = void>
concept QuadratureRuleFactoryLike =
    CellLike<TCell> && requires(const T& constInstance, const TCell& rCell) {
        {
            constInstance(rCell)
        } -> QuadraturePointFactoryLike<TQuadraturePointData>;
    }; // concept QuadratureRuleFactoryLike

template <unsigned Dim,
          concepts::Numeric TValue,
          class TQuadraturePointData = void>
class OuterProductQuadraturePointFactory {
    public:
    static constexpr inline unsigned Dimension = Dim;

    using Value = QuadraturePoint<Dimension, TValue, TQuadraturePointData>;

    constexpr OuterProductQuadraturePointFactory() noexcept;

    constexpr explicit OuterProductQuadraturePointFactory(
        std::span<const QuadraturePoint<1u, TValue, TQuadraturePointData>>
            base) noexcept;

    unsigned operator()(std::span<Value> out) noexcept;

    private:
    bool _done;

    std::span<const QuadraturePoint<1u, TValue, TQuadraturePointData>> _base;

    StaticArray<unsigned, Dimension> _state;
}; // class OuterProductQuadraturePointFactory

template <unsigned Dim,
          concepts::Numeric TValue,
          class TQuadraturePointData = void>
class CachedQuadraturePointFactory {
    public:
    static constexpr inline unsigned Dimension = Dim;

    using Value = QuadraturePoint<Dimension, TValue, TQuadraturePointData>;

    CachedQuadraturePointFactory() noexcept;

    explicit CachedQuadraturePointFactory(
        std::span<const Value> cache) noexcept;

    unsigned operator()(std::span<Value> out) noexcept;

    private:
    std::span<const Value> _cache;
};

template <unsigned Dim,
          concepts::Numeric TValue,
          class TQuadraturePointData = void>
class ScaledQuadraturePointFactory {
    public:
    static constexpr inline unsigned Dimension = Dim;
    using Value = QuadraturePoint<Dimension, TValue, TQuadraturePointData>;

    ScaledQuadraturePointFactory(std::span<const Value> points, TValue scale)
        : _points(points.begin(), points.end()) {
        for (Value& point : _points)
            point.weight() *= scale;
    }

    unsigned operator()(std::span<Value> out) {
        const std::size_t count =
            std::min(out.size(), _points.size() - _offset);
        std::copy_n(_points.begin() + _offset, count, out.begin());
        _offset += count;
        return static_cast<unsigned>(count);
    }

    private:
    std::vector<Value> _points;
    std::size_t _offset = 0;
};

} // namespace cie::fem

#include "packages/numeric/impl/QuadraturePointFactory_impl.hpp"
