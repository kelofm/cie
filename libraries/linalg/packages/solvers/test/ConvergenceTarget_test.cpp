// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- Linalg Includes ---
#include "packages/io/inc/ConvergenceTarget.hpp"
#include "packages/solvers/inc/EisenstatWalker.hpp"
#include "packages/solvers/inc/ConjugateGradients.hpp"
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/constrained_solvers/inc/ConstrainedOperator.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <cmath>
#include <concepts>
#include <span>
#include <vector>


namespace cie::linalg {


CIE_TEST_CASE("Deterministic parallel reductions", "[solvers]")
{
    constexpr std::size_t componentCount = 10000ul;
    std::vector<double> left(componentCount);
    std::vector<double> right(componentCount);
    for (std::size_t i=0ul; i<componentCount; ++i) {
        left[i] = std::sin(0.1 * static_cast<double>(i));
        right[i] = std::cos(0.07 * static_cast<double>(i));
    }
    const std::span<const double> leftView(left);
    const std::span<const double> rightView(right);

    mp::ThreadPoolBase singleThread(1);
    mp::ThreadPoolBase multiThread(4);
    DefaultSpace<double> singleThreadSpace(singleThread);
    DefaultSpace<double> multiThreadSpace(multiThread);

    // The fixed-chunk reduction must not depend on the number of worker threads.
    CIE_TEST_CHECK(
        singleThreadSpace.innerProduct(leftView, rightView)
        == multiThreadSpace.innerProduct(leftView, rightView));
}


CIE_TEST_CASE("Solver control interface", "[solvers]")
{
    using ScalarSpace = DefaultSpace<double>;
    using IndexSpace = DefaultSpace<int>;
    static_assert(std::derived_from<ConjugateGradients<ScalarSpace>, SolverControl<ScalarSpace>>);
    static_assert(std::derived_from<ConstrainedOperator<ScalarSpace,IndexSpace>, SolverControl<ScalarSpace>>);
    CIE_TEST_CHECK(true);
}


CIE_TEST_CASE("Convergence targets", "[solvers]")
{
    const utils::Comparison<double> comparison;

    CIE_TEST_SECTION("absolute criterion") {
        const ConvergenceTarget<double> target {
            .absoluteResidual = 1e-6};
        const bool reached = targetSatisfied(
            std::optional<double>(5e-7),
            std::optional<double>(1.0),
            target,
            comparison);
        const bool exceeded = targetSatisfied(
            std::optional<double>(5e-5),
            std::optional<double>(1e-6),
            target,
            comparison);
        CIE_TEST_CHECK(reached);
        CIE_TEST_CHECK(!exceeded);
    }

    CIE_TEST_SECTION("relative criterion with explicit reference") {
        const ConvergenceTarget<double> target {
            .relativeResidual = 1e-3,
            .referenceResidual = 2.0};
        // 1e-3 * 2.0 = 2e-3
        const bool reached = targetSatisfied(
            std::optional<double>(3e-3),
            std::optional<double>(1e-3),
            target,
            comparison);
        const bool exceeded = targetSatisfied(
            std::optional<double>(3e-3),
            std::optional<double>(2e-3),
            target,
            comparison);
        CIE_TEST_CHECK(reached);
        CIE_TEST_CHECK(!exceeded);
    }

    CIE_TEST_SECTION("unset criteria are disabled") {
        const ConvergenceTarget<double> target;
        const bool reached = targetSatisfied(
            std::optional<double>(0.0),
            std::optional<double>(0.0),
            target,
            comparison);
        CIE_TEST_CHECK(!reached);
    }

    CIE_TEST_SECTION("relative residual guards against zero reference") {
        CIE_TEST_CHECK(relativeResidual(1.0, 0.0) == Approx(0.0));
        CIE_TEST_CHECK(relativeResidual(1.0, 2.0) == Approx(0.5));
    }
}


CIE_TEST_CASE("Eisenstat-Walker forcing term", "[solvers]")
{
    CIE_TEST_SECTION("initial value") {
        const EisenstatWalker<double> walker;
        CIE_TEST_CHECK(walker.initial() == Approx(0.5));
    }

    CIE_TEST_SECTION("update and clamping") {
        EisenstatWalkerConfiguration<double> configuration;
        configuration.initial = 0.5;
        configuration.alpha = 2.0;
        configuration.gamma = 0.9;
        configuration.minimum = 0.1;
        configuration.maximum = 0.9;
        configuration.safeguard = false;

        const EisenstatWalker<double> walker(configuration);
        // 0.9 * (1/10)^2 = 0.009 -> clamped to 0.1
        CIE_TEST_CHECK(walker.update(1.0, 10.0, 0.5) == Approx(0.1));
        // 0.9 * (10/10)^2 = 0.9
        CIE_TEST_CHECK(walker.update(10.0, 10.0, 0.5) == Approx(0.9));
    }

    CIE_TEST_SECTION("child target") {
        EisenstatWalkerConfiguration<double> configuration;
        configuration.referenceScale = 2.0;
        const EisenstatWalker<double> walker(configuration);
        const auto target = walker.target(0.25, 4.0);
        CIE_TEST_CHECK(target.relativeResidual.has_value());
        CIE_TEST_CHECK(target.relativeResidual.value() == Approx(0.25));
        CIE_TEST_CHECK(target.referenceResidual.has_value());
        CIE_TEST_CHECK(target.referenceResidual.value() == Approx(8.0));
    }
}


} // namespace cie::linalg
