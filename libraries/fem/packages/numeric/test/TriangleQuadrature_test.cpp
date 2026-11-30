// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/TriangleQuadrature.hpp"
#include "packages/numeric/inc/QuadraturePointFactory.hpp"

namespace cie::fem {

CIE_TEST_CASE("TriangleQuadrature", "[numeric]") {
    CIE_TEST_CASE_INIT("TriangleQuadrature")

    const TriangleQuadrature<double> quadrature(2);
    CIE_TEST_REQUIRE(quadrature.order() == 2);
    CIE_TEST_REQUIRE(quadrature.numberOfNodes() == 4);

    std::array<double, 5> moments{};
    for (const auto& point : quadrature.nodes()) {
        const auto coordinates = Kernel<2, double>::decay(point.position());
        const double x = (coordinates[0] + 1.0) / 2.0;
        const double y = (coordinates[1] + 1.0) / 2.0;
        const double weight = point.weight() / 4.0;
        CIE_TEST_CHECK(-1.0 <= coordinates[0]);
        CIE_TEST_CHECK(-1.0 <= coordinates[1]);
        CIE_TEST_CHECK(coordinates[0] + coordinates[1] <= 0.0);
        moments[0] += weight;
        moments[1] += weight * x;
        moments[2] += weight * y;
        moments[3] += weight * x * x;
        moments[4] += weight * x * y;
    }

    CIE_TEST_CHECK(moments[0] == Approx(1.0 / 2.0));
    CIE_TEST_CHECK(moments[1] == Approx(1.0 / 6.0));
    CIE_TEST_CHECK(moments[2] == Approx(1.0 / 6.0));
    CIE_TEST_CHECK(moments[3] == Approx(1.0 / 12.0));
    CIE_TEST_CHECK(moments[4] == Approx(1.0 / 24.0));

    ScaledQuadraturePointFactory<2, double> scaledFactory(quadrature.nodes(),
                                                          2.0);
    std::array<QuadraturePoint<2, double>, 2> batch{};
    double batchedWeight = 0.0;
    const unsigned firstBatchSize = scaledFactory(batch);
    CIE_TEST_CHECK(firstBatchSize == 2);
    for (unsigned iPoint = 0; iPoint < firstBatchSize; ++iPoint)
        batchedWeight += batch[iPoint].weight();
    const unsigned secondBatchSize = scaledFactory(batch);
    CIE_TEST_CHECK(secondBatchSize == 2);
    for (unsigned iPoint = 0; iPoint < secondBatchSize; ++iPoint)
        batchedWeight += batch[iPoint].weight();
    CIE_TEST_CHECK(scaledFactory(batch) == 0);
    double scaledWeight = 0.0;
    for (const auto& point : quadrature.nodes())
        scaledWeight += 2.0 * point.weight();
    CIE_TEST_CHECK(scaledWeight == Approx(4.0));
    CIE_TEST_CHECK(batchedWeight == Approx(scaledWeight));
}

} // namespace cie::fem
