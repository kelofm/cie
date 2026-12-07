// --- FEM Includes ---
#include "packages/maths/inc/scaleBasis.hpp"
#include "packages/maths/inc/Polynomial.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

// --- STL Includes ---
#include <cmath>

namespace cie::fem::maths {

namespace detail {

template <concepts::Numeric TValue>
TValue basisNormalizationScale(std::span<const TValue> coefficients,
                               BasisNormalization normalization) {
    if (normalization == BasisNormalization::None)
        return static_cast<TValue>(1);

    const std::size_t coefficientCount = coefficients.size();
    const TValue two = static_cast<TValue>(2);
    TValue valueNormSquared = static_cast<TValue>(0);
    TValue derivativeNormSquared = static_cast<TValue>(0);

    // \int_{-1}^{1} x^k dx = 2 / (k + 1) for even k and zero otherwise.
    for (std::size_t i = 0ul; i < coefficientCount; ++i) {
        for (std::size_t j = 0ul; j < coefficientCount; ++j) {
            if (0ul == (i + j) % 2ul)
                valueNormSquared += coefficients[i] * coefficients[j] * two /
                                    static_cast<TValue>(i + j + 1ul);
        } // for j
    } // for i

    if (1ul < coefficientCount) {
        for (std::size_t i = 0ul; i + 1ul < coefficientCount; ++i) {
            const TValue derivativeI =
                static_cast<TValue>(i + 1ul) * coefficients[i + 1ul];
            for (std::size_t j = 0ul; j + 1ul < coefficientCount; ++j) {
                if (0ul == (i + j) % 2ul) {
                    const TValue derivativeJ =
                        static_cast<TValue>(j + 1ul) * coefficients[j + 1ul];
                    derivativeNormSquared += derivativeI * derivativeJ * two /
                                             static_cast<TValue>(i + j + 1ul);
                } // if even
            } // for j
        } // for i
    } // if has derivative

    TValue normSquared = static_cast<TValue>(0);
    switch (normalization) {
    case BasisNormalization::L2:
        normSquared = valueNormSquared;
        break;
    case BasisNormalization::H1Seminorm:
        normSquared = derivativeNormSquared;
        break;
    case BasisNormalization::H1:
        normSquared = valueNormSquared + derivativeNormSquared;
        break;
    case BasisNormalization::None:
        return static_cast<TValue>(1);
    }

    if (!(static_cast<TValue>(0) < normSquared))
        return static_cast<TValue>(1);

    return static_cast<TValue>(1) / std::sqrt(normSquared);
} // basisNormalizationScale

} // namespace detail

template <class TPolynomial>
void scaleBasis(std::span<TPolynomial> basis,
                BasisNormalization normalization) {
    if (normalization == BasisNormalization::None)
        return;

    using Value = typename TPolynomial::Value;

    for (auto& rPolynomial : basis) {
        const auto coefficients = rPolynomial.coefficients();
        const auto scale =
            detail::basisNormalizationScale<Value>(coefficients, normalization);
        if (scale == static_cast<Value>(1))
            continue;

        if constexpr (TPolynomial::hasStaticCoefficients) {
            typename TPolynomial::Coefficients scaled;
            for (std::size_t iCoefficient = 0ul; iCoefficient < scaled.size();
                 ++iCoefficient)
                scaled[iCoefficient] = scale * coefficients[iCoefficient];
            rPolynomial = TPolynomial(std::move(scaled));
        } else {
            typename TPolynomial::Coefficients scaled(
                coefficients.begin(),
                coefficients.end(),
                rPolynomial.get_allocator());
            for (auto& rCoefficient : scaled)
                rCoefficient *= scale;
            rPolynomial = TPolynomial(std::move(scaled));
        }
    } // for rPolynomial in basis
} // scaleBasis

template <class TPolynomial, class TAllocator>
void scaleBasis(std::vector<TPolynomial, TAllocator>& rBasis,
                BasisNormalization normalization) {
    scaleBasis(std::span<TPolynomial>(rBasis), normalization);
} // scaleBasis

using TrackedFloatPolynomial =
    Polynomial<float, -1, TrackedStandardAllocator<float>>;
using TrackedDoublePolynomial =
    Polynomial<double, -1, TrackedStandardAllocator<double>>;

#define CIE_INSTANTIATE_SCALE_BASIS(POLYNOMIAL)                                \
    template void scaleBasis<POLYNOMIAL>(std::span<POLYNOMIAL>,                \
                                         BasisNormalization);                  \
    template void scaleBasis<POLYNOMIAL, std::allocator<POLYNOMIAL>>(          \
        std::vector<POLYNOMIAL, std::allocator<POLYNOMIAL>>&,                  \
        BasisNormalization);

CIE_INSTANTIATE_SCALE_BASIS(Polynomial<float>)
CIE_INSTANTIATE_SCALE_BASIS(Polynomial<double>)
CIE_INSTANTIATE_SCALE_BASIS(TrackedFloatPolynomial)
CIE_INSTANTIATE_SCALE_BASIS(TrackedDoublePolynomial)

#undef CIE_INSTANTIATE_SCALE_BASIS

} // namespace cie::fem::maths
