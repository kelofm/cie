#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/GaussLegendreQuadrature.hpp"
#include "packages/numeric/inc/QuadraturePoint.hpp"

namespace cie::fem {

template <concepts::Numeric TValue> class TriangleQuadrature {
    public:
    explicit TriangleQuadrature(Size pointsPerAxis)
        : _order(pointsPerAxis)
        , _points() {
        CIE_CHECK(0 < pointsPerAxis,
                  "Triangle quadrature order must be positive")
        GaussLegendreQuadrature<TValue> lineRule(pointsPerAxis);
        _points.reserve(pointsPerAxis * pointsPerAxis);

        for (Size i = 0; i < pointsPerAxis; ++i) {
            const TValue first = (lineRule.nodes()[i] + TValue(1)) / TValue(2);
            for (Size j = 0; j < pointsPerAxis; ++j) {
                const TValue second =
                    (lineRule.nodes()[j] + TValue(1)) / TValue(2);
                const std::array<TValue, 2> position{
                    TValue(2) * first - TValue(1),
                    TValue(2) * (TValue(1) - first) * second - TValue(1)};
                const TValue weight = lineRule.weights()[i] *
                                      lineRule.weights()[j] *
                                      (TValue(1) - first);
                _points.emplace_back(std::span<const TValue, 2>(
                                         position.data(), position.size()),
                                     weight);
            }
        }
    }

    [[nodiscard]] Size order() const noexcept { return _order; }

    [[nodiscard]] Size numberOfNodes() const noexcept { return _points.size(); }

    [[nodiscard]] std::span<const QuadraturePoint<2, TValue>>
    nodes() const noexcept {
        return _points;
    }

    private:
    Size _order;
    DynamicArray<QuadraturePoint<2, TValue>> _points;
};

} // namespace cie::fem
