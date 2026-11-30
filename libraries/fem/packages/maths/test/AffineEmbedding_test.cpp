// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/AffineEmbedding.hpp"

// --- STL Includes ---
#include <numeric>

namespace cie::fem::maths {

CIE_TEST_CASE("AffineEmbedding", "[maths]") {
    CIE_TEST_CASE_INIT("AffineEmbedding")

    {
        CIE_TEST_CASE_INIT("1D => 3D")
        using Embedding = AffineEmbedding<double, 1, 3>;
        const std::array<Embedding::OutPoint, 2> points{
            Embedding::OutPoint{1.0, 2.0, 3.0},
            Embedding::OutPoint{1.0, 5.0, 7.0}};
        const Embedding embedding(points);
        std::array<double, 3> physical{};
        std::array<double, 1> parametric{};
        std::vector<double> buffer(embedding.bufferSize());

        parametric[0] = -1.0;
        embedding.evaluate(parametric, physical, buffer);
        CIE_TEST_CHECK(physical[0] == Approx(1.0));
        CIE_TEST_CHECK(physical[1] == Approx(2.0));
        CIE_TEST_CHECK(physical[2] == Approx(3.0));

        parametric[0] = 1.0;
        embedding.evaluate(parametric, physical, buffer);
        CIE_TEST_CHECK(physical[0] == Approx(1.0));
        CIE_TEST_CHECK(physical[1] == Approx(5.0));
        CIE_TEST_CHECK(physical[2] == Approx(7.0));

        CIE_TEST_CHECK(embedding.makeDerivative().evaluateDeterminant({}, {}) ==
                       Approx(2.5));
        const auto inverse = embedding.makeInverse();
        physical = {1.0, 3.5, 5.0};
        inverse.evaluate(physical, parametric, buffer);
        CIE_TEST_CHECK(parametric[0] == Approx(0.0));

        physical[0] += 4.0;
        inverse.evaluate(physical, parametric, buffer);
        CIE_TEST_CHECK(parametric[0] == Approx(0.0));
    }

    {
        CIE_TEST_CASE_INIT("2D => 3D")
        using Embedding = AffineEmbedding<double, 2, 3>;
        const std::array<Embedding::OutPoint, 3> points{
            Embedding::OutPoint{1.0, 2.0, 3.0},
            Embedding::OutPoint{3.0, 2.0, 3.0},
            Embedding::OutPoint{1.0, 5.0, 7.0}};
        const Embedding embedding(points);
        std::array<double, 3> physical{};
        std::array<double, 2> parametric{0.25, -0.5};
        std::vector<double> buffer(embedding.bufferSize());

        embedding.evaluate(parametric, physical, buffer);
        CIE_TEST_CHECK(physical[0] == Approx(2.25));
        CIE_TEST_CHECK(physical[1] == Approx(2.75));
        CIE_TEST_CHECK(physical[2] == Approx(4.0));
        CIE_TEST_CHECK(embedding.makeDerivative().evaluateDeterminant({}, {}) ==
                       Approx(2.5));
        std::array<double, 6> derivative{};
        const std::array<double, 6> expectedDerivative{
            1.0, 0.0, 0.0, 0.0, 1.5, 2.0};
        embedding.makeDerivative().evaluate(parametric, derivative, buffer);
        CIE_TEST_CHECK(derivative == expectedDerivative);

        const auto inverse = embedding.makeInverse();
        physical[1] -= 3.2;
        physical[2] += 2.4;
        inverse.evaluate(physical, parametric, buffer);
        CIE_TEST_CHECK(parametric[0] == Approx(0.25));
        CIE_TEST_CHECK(parametric[1] == Approx(-0.5));
    }

    {
        CIE_TEST_CASE_INIT("1D => 2D")
        using Embedding = AffineEmbedding<double, 1, 2>;

        std::array<double, 1> in;
        std::array<double, 2> out;

        // Check default-constructed embedding.
        CIE_TEST_CHECK_NOTHROW(Embedding());
        Embedding embedding;
        std::vector<double> buffer(embedding.size());

        in[0] = -1.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(-1.0));
        CIE_TEST_CHECK(out[1] == Approx(-1.0));

        in[0] = 0.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(0.0));
        CIE_TEST_CHECK(out[1] == Approx(-1.0));

        in[0] = 1.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(1.0));
        CIE_TEST_CHECK(out[1] == Approx(-1.0));

        // Check embedding from 2 endpoints.
        std::array<Embedding::OutPoint, 2> transformed;
        transformed[0] = Embedding::OutPoint{10.0, 5.0};
        transformed[1] = Embedding::OutPoint{-2.0, 15.0};
        CIE_TEST_CHECK_NOTHROW(embedding = Embedding(transformed));

        in[0] = -1.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(10.0));
        CIE_TEST_CHECK(out[1] == Approx(5.0));

        in[0] = 0.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(4.0));
        CIE_TEST_CHECK(out[1] == Approx(10.0));

        in[0] = 1.0;
        CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
        CIE_TEST_CHECK(out[0] == Approx(-2.0));
        CIE_TEST_CHECK(out[1] == Approx(15.0));

        // Check the embedding's derivative.
        {
            CIE_TEST_REQUIRE_NOTHROW(embedding.makeDerivative());
            const auto jacobian = embedding.makeDerivative();

            const std::array<double, 2> segment{
                transformed[1][0] - transformed[0][0],
                transformed[1][1] - transformed[0][1]};
            const double segmentNorm = std::sqrt(std::inner_product(
                segment.begin(), segment.end(), segment.begin(), 0.0));

            CIE_TEST_CHECK_NOTHROW(embedding.evaluate(in, out, buffer));
            std::array<double, 1> perturbed;
            constexpr double perturbationNorm = 1e0;
            std::array<double, 2> transformedPerturbed, reference;

            perturbed = in;
            perturbed[0] += perturbationNorm;
            CIE_TEST_CHECK_NOTHROW(
                embedding.evaluate(perturbed, transformedPerturbed, buffer));
            reference[0] =
                (transformedPerturbed[0] - out[0]) / perturbationNorm;
            reference[1] =
                (transformedPerturbed[1] - out[1]) / perturbationNorm;

            std::array<double, 2> test;
            buffer.resize(jacobian.bufferSize());
            CIE_TEST_CHECK_NOTHROW(jacobian.evaluate(in, test, buffer));
            CIE_TEST_CHECK(test[0] == Approx(reference[0]));
            CIE_TEST_CHECK(test[1] == Approx(reference[1]));

            CIE_TEST_CHECK(jacobian.evaluateDeterminant(out, buffer) ==
                           Approx(segmentNorm / 2.0));
        }

        // Check the embedding's inverse.
        CIE_TEST_REQUIRE_NOTHROW(embedding.makeInverse());
        const auto projection = embedding.makeInverse();

        out = std::array<double, 2>{10.0, 5.0};
        buffer.resize(projection.bufferSize());
        CIE_TEST_CHECK_NOTHROW(projection.evaluate(out, in, buffer));
        CIE_TEST_CHECK(in[0] == Approx(-1.0));

        out = std::array<double, 2>{4.0, 10.0};
        CIE_TEST_CHECK_NOTHROW(projection.evaluate(out, in, buffer));
        CIE_TEST_CHECK(in[0] == Approx(0.0).margin(1e-14));

        out = std::array<double, 2>{-2.0, 15.0};
        CIE_TEST_CHECK_NOTHROW(projection.evaluate(out, in, buffer));
        CIE_TEST_CHECK(in[0] == Approx(1.0));

        // Check the embedding's inverse when the input point
        // does not lie on the transformed line segment.
        out = std::array<double, 2>{0.0, 0.0};
        CIE_TEST_CHECK_NOTHROW(projection.evaluate(out, in, buffer));
        CIE_TEST_CHECK(in[0] == Approx(-0.42622950819672134));

        // Check the derivative of the embedding's inverse.
        {
            CIE_TEST_CHECK_NOTHROW(projection.makeDerivative());
            const auto jacobian = projection.makeDerivative();

            const std::array<double, 2> segment{
                transformed[1][0] - transformed[0][0],
                transformed[1][1] - transformed[0][1]};
            const double segmentNorm = std::sqrt(std::inner_product(
                segment.begin(), segment.end(), segment.begin(), 0.0));

            CIE_TEST_CHECK_NOTHROW(projection.evaluate(out, in, buffer));
            std::array<double, 2> reference, perturbed;
            constexpr double perturbationNorm = 1e0;
            std::array<double, 1> transformedPerturbed;

            perturbed = out;
            perturbed[0] += perturbationNorm;
            CIE_TEST_CHECK_NOTHROW(
                projection.evaluate(perturbed, transformedPerturbed, buffer));
            reference[0] = (transformedPerturbed[0] - in[0]) / perturbationNorm;

            perturbed = out;
            perturbed[1] += perturbationNorm;
            CIE_TEST_CHECK_NOTHROW(
                projection.evaluate(perturbed, transformedPerturbed, buffer));
            reference[1] = (transformedPerturbed[0] - in[0]) / perturbationNorm;

            std::array<double, 2> test;
            buffer.resize(jacobian.bufferSize());
            CIE_TEST_CHECK_NOTHROW(jacobian.evaluate(out, test, buffer));
            CIE_TEST_CHECK(test[0] == Approx(reference[0]));
            CIE_TEST_CHECK(test[1] == Approx(reference[1]));

            CIE_TEST_CHECK(jacobian.evaluateDeterminant(out, buffer) ==
                           Approx(2.0 / segmentNorm));
        }
    }
}

} // namespace cie::fem::maths
