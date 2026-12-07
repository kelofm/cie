// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/ILU0Operator.hpp"
#ifdef CIE_ENABLE_SYCL
    #include "packages/solvers/inc/SYCLILU0Operator.hpp"
#endif

// --- STL Includes ---
#include <vector>

namespace cie::linalg {

CIE_TEST_CASE("ILU(0) preconditioner", "[solvers]") {
    using T = double;
    using I = int;

    // Symmetric tridiagonal matrix (already contained in the ILU(0) pattern).
    const std::vector<T> entries{4, 1, 1, 3, 1, 1, 2};
    const std::vector<I> columnIndices{0, 1, 0, 1, 2, 1, 2};
    const std::vector<I> rowExtents{0, 2, 5, 7};
    const CSRView<const T, const I> matrix(3,
                                           std::span<const I>(rowExtents),
                                           std::span<const I>(columnIndices),
                                           std::span<const T>(entries));

    auto pSpace = std::make_shared<DefaultSpace<T>>();

    for (const bool diagonalScaling : {false, true}) {
        ILU0Operator<DefaultSpace<T>, I> preconditioner(
            matrix, pSpace, 100ul, diagonalScaling, 8ul, T(1));

        const std::vector<T> rhs{1, 2, 3};
        std::vector<T> result(3);

        CIE_TEST_REQUIRE_NOTHROW(preconditioner.product(
            0, std::span<const T>(rhs), 1, std::span<T>(result)));

        // The exact LU factorization of this tridiagonal matrix has the same
        // sparsity pattern, so the converged ILU(0) factors solve exactly.
        CIE_TEST_CHECK(result[0] == Approx(2.0 / 9.0));
        CIE_TEST_CHECK(result[1] == Approx(1.0 / 9.0));
        CIE_TEST_CHECK(result[2] == Approx(13.0 / 9.0));
    }
}

CIE_TEST_CASE("ILU(0) scaling", "[solvers]") {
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
    ILU0Operator<DefaultSpace<T>, I> preconditioner(
        matrix, pSpace, 100ul, true, 8ul, T(1));

    const std::vector<T> rhs{1, 2, 3};
    std::vector<T> result{10, 20, 30};
    const std::vector<T> initial{10, 20, 30};

    CIE_TEST_REQUIRE_NOTHROW(preconditioner.product(
        2, std::span<const T>(rhs), -3, std::span<T>(result)));

    // out = 2 * initial - 3 * A^{-1} rhs
    CIE_TEST_CHECK(result[0] == Approx(2 * initial[0] - 3 * 2.0 / 9.0));
    CIE_TEST_CHECK(result[1] == Approx(2 * initial[1] - 3 * 1.0 / 9.0));
    CIE_TEST_CHECK(result[2] == Approx(2 * initial[2] - 3 * 13.0 / 9.0));
}

#ifdef CIE_ENABLE_SYCL

CIE_TEST_CASE("ILU(0) preconditioner (SYCL)", "[solvers]") {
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

    SYCLILU0Operator<SYCLSpace<T>, I> preconditioner(
        matrix, pScalarSpace, 100ul, true);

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
