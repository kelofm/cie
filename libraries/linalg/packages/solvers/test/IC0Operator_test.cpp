// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/IC0Operator.hpp"
#ifdef CIE_ENABLE_SYCL
    #include "packages/solvers/inc/SYCLIC0Operator.hpp"
#endif

// --- STL Includes ---
#include <cmath>
#include <numeric>
#include <optional>
#include <vector>

namespace cie::linalg {

CIE_TEST_CASE("IC(0) preconditioner", "[solvers]") {
    using T = double;
    using I = int;

    // Symmetric tridiagonal matrix (already contained in the IC(0) pattern).
    const std::vector<T> entries{4, 1, 1, 3, 1, 1, 2};
    const std::vector<I> columnIndices{0, 1, 0, 1, 2, 1, 2};
    const std::vector<I> rowExtents{0, 2, 5, 7};
    const CSRView<const T, const I> matrix(3,
                                           std::span<const I>(rowExtents),
                                           std::span<const I>(columnIndices),
                                           std::span<const T>(entries));

    auto pSpace = std::make_shared<DefaultSpace<T>>();

    for (const bool diagonalScaling : {false, true}) {
        IC0Operator<DefaultSpace<T>, I> preconditioner(
            matrix, pSpace, 1ul, diagonalScaling, std::nullopt, 8ul, T(1));

        const std::vector<T> rhs{1, 2, 3};
        std::vector<T> result(3);

        CIE_TEST_REQUIRE_NOTHROW(preconditioner.product(
            0, std::span<const T>(rhs), 1, std::span<T>(result)));

        // The exact Cholesky factorization of this tridiagonal matrix has the
        // same sparsity pattern, so the converged IC(0) factors solve exactly.
        CIE_TEST_CHECK(result[0] == Approx(2.0 / 9.0));
        CIE_TEST_CHECK(result[1] == Approx(1.0 / 9.0));
        CIE_TEST_CHECK(result[2] == Approx(13.0 / 9.0));
    }
}

CIE_TEST_CASE("IC(0) is SPD", "[solvers]") {
    using T = double;
    using I = int;

    const std::vector<T> entries{4, 1, 1, 3, 1, 1, 2};
    const std::vector<I> columnIndices{0, 1, 0, 1, 2, 1, 2};
    const std::vector<I> rowExtents{0, 2, 5, 7};
    const CSRView<const T, const I> matrix(3,
                                           std::span<const I>(rowExtents),
                                           std::span<const I>(columnIndices),
                                           std::span<const T>(entries));

    auto pSpace = std::make_shared<DefaultSpace<T>>();
    IC0Operator<DefaultSpace<T>, I> preconditioner(
        matrix, pSpace, 1ul, true, std::nullopt, 8ul, T(1));

    const std::vector<T> residual{1, -2, 3};
    std::vector<T> preconditioned(3);
    CIE_TEST_REQUIRE_NOTHROW(preconditioner.product(
        0, std::span<const T>(residual), 1, std::span<T>(preconditioned)));

    const T innerProduct = std::inner_product(
        residual.begin(), residual.end(), preconditioned.begin(), T(0));
    CIE_TEST_CHECK(0 < innerProduct);
}

CIE_TEST_CASE("IC(0) automatic diagonal shift", "[solvers]") {
    using T = double;
    using I = int;

    // SPD matrix whose unshifted IC(0) factorization has a negative pivot.
    const std::vector<T> entries{1.71029343,
                                 -0.61548131,
                                 1.00345201,
                                 0.96657917,
                                 -0.61548131,
                                 0.96657917,
                                 1.14769197};
    const std::vector<I> columnIndices{0, 2, 1, 2, 0, 1, 2};
    const std::vector<I> rowExtents{0, 2, 4, 7};
    const CSRView<const T, const I> matrix(3,
                                           std::span<const I>(rowExtents),
                                           std::span<const I>(columnIndices),
                                           std::span<const T>(entries));

    auto pSpace = std::make_shared<DefaultSpace<T>>();
    std::optional<IC0Operator<DefaultSpace<T>, I>> maybePreconditioner;

    CIE_TEST_REQUIRE_NOTHROW(maybePreconditioner.emplace(
        matrix, pSpace, 1ul, true, std::nullopt, 8ul, T(1)));
    auto& rPreconditioner = maybePreconditioner.value();

    const std::vector<T> residual{1, -1, 1};
    std::vector<T> preconditioned(3);
    CIE_TEST_REQUIRE_NOTHROW(rPreconditioner.product(
        0, std::span<const T>(residual), 1, std::span<T>(preconditioned)));

    for (const T component : preconditioned)
        CIE_TEST_CHECK(std::isfinite(component));

    const T innerProduct = std::inner_product(
        residual.begin(), residual.end(), preconditioned.begin(), T(0));
    CIE_TEST_CHECK(0 < innerProduct);
}

#ifdef CIE_ENABLE_SYCL

CIE_TEST_CASE("IC(0) preconditioner (SYCL)", "[solvers]") {
    using T = double;
    using I = int;

    const std::vector<T> entries{4, 1, 1, 3, 1, 1, 2};
    const std::vector<I> columnIndices{0, 1, 0, 1, 2, 1, 2};
    const std::vector<I> rowExtents{0, 2, 5, 7};

    auto pQueue = std::make_shared<sycl::queue>(sycl::default_selector_v);
    auto pScalarSpace = std::make_shared<SYCLSpace<T>>(pQueue);
    auto pIndexSpace = std::make_shared<SYCLSpace<I>>(pQueue);

    auto deviceEntries = pScalarSpace->makeVector(entries.size());
    auto deviceColumnIndices = pIndexSpace->makeVector(columnIndices.size());
    auto deviceRowExtents = pIndexSpace->makeVector(rowExtents.size());
    pScalarSpace->assign(deviceEntries, entries);
    pIndexSpace->assign(deviceColumnIndices, columnIndices);
    pIndexSpace->assign(deviceRowExtents, rowExtents);

    const CSRView<const T, const I> matrix(
        3,
        {deviceRowExtents.get(), deviceRowExtents.size()},
        {deviceColumnIndices.get(), deviceColumnIndices.size()},
        {deviceEntries.get(), deviceEntries.size()});

    SYCLIC0Operator<SYCLSpace<T>, I> preconditioner(
        matrix, pScalarSpace, 1ul, true, std::nullopt, 32ul, T(1));

    const std::vector<T> rhs{1, 2, 3};
    auto deviceRHS = pScalarSpace->makeVector(rhs.size());
    auto deviceResult = pScalarSpace->makeVector(rhs.size());
    pScalarSpace->assign(deviceRHS, rhs);
    pScalarSpace->fill(deviceResult, 0);

    CIE_TEST_REQUIRE_NOTHROW(
        preconditioner.product(0, deviceRHS, 1, deviceResult));

    std::vector<T> result(rhs.size());
    pScalarSpace->assign(result, deviceResult);

    CIE_TEST_CHECK(result[0] == Approx(2.0 / 9.0));
    CIE_TEST_CHECK(result[1] == Approx(1.0 / 9.0));
    CIE_TEST_CHECK(result[2] == Approx(13.0 / 9.0));
}

#endif

} // namespace cie::linalg
