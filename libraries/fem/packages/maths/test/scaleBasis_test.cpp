// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/Polynomial.hpp"
#include "packages/maths/inc/scaleBasis.hpp"

// --- STL Includes ---
#include <cmath>
#include <vector>

namespace cie::fem::maths {

namespace {

using BasisPolynomial = maths::Polynomial<double>;

std::vector<BasisPolynomial> makeBasis() {
    return {
        BasisPolynomial(BasisPolynomial::Coefficients{1.0}),
        BasisPolynomial(BasisPolynomial::Coefficients{0.0, 1.0}),
        BasisPolynomial(BasisPolynomial::Coefficients{0.0, 0.0, 1.0}),
    };
} // makeBasis

} // namespace

CIE_TEST_CASE("scaleBasis", "[maths]") {
    const auto checkScale = [](Ref<const std::vector<BasisPolynomial>> rBasis,
                               std::size_t iBasis,
                               std::size_t iCoefficient,
                               double expected) -> void {
        CIE_TEST_CHECK(rBasis[iBasis].coefficients()[iCoefficient] ==
                       Approx(expected));
    };

    {
        auto basis = makeBasis();
        scaleBasis(basis, BasisNormalization::None);
        checkScale(basis, 0, 0, 1.0);
        checkScale(basis, 1, 1, 1.0);
        checkScale(basis, 2, 2, 1.0);
    }

    {
        auto basis = makeBasis();
        scaleBasis(basis, BasisNormalization::L2);
        checkScale(basis, 0, 0, 1.0 / std::sqrt(2.0));
        checkScale(basis, 1, 1, std::sqrt(1.5));
        checkScale(basis, 2, 2, std::sqrt(2.5));
    }

    {
        auto basis = makeBasis();
        scaleBasis(basis, BasisNormalization::H1Seminorm);
        checkScale(basis, 0, 0, 1.0);
        checkScale(basis, 1, 1, 1.0 / std::sqrt(2.0));
        checkScale(basis, 2, 2, std::sqrt(3.0 / 8.0));
    }

    {
        auto basis = makeBasis();
        scaleBasis(basis, BasisNormalization::H1);
        checkScale(basis, 0, 0, 1.0 / std::sqrt(2.0));
        checkScale(basis, 1, 1, std::sqrt(3.0 / 8.0));
        checkScale(basis, 2, 2, std::sqrt(15.0 / 46.0));
    }
}

} // namespace cie::fem::maths
