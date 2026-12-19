// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"

// --- Internal Includes ---
#include "packages/spline/inc/basisfunctions.hpp"

// --- STL Includes ---
#include <string>
#include <cmath>
#include <stdexcept>

namespace cie::geo {

double evaluateBSplineBasis(double t,
                            size_t i,
                            size_t p,
                            std::span<const double> knotVector) {
    constexpr double tolerance = 1e-12; // Numerically zero.
    const size_t m = knotVector.size() - 1;

    // Clamp input to knot vector.
    const std::size_t iKnotSpan = std::min<std::size_t>(i, m - p - 1);

    if (t < knotVector.front() || t > knotVector.back())
        CIE_THROW(OutOfRangeException, "t is not within the interval!")

    if (p == 0) {
        return ((t >= knotVector[iKnotSpan]) &&
                (t < knotVector[iKnotSpan +
                                1])) || // t is in [t_i, t_{iKnotSpan+1}]
               (std::abs(knotVector.back() - knotVector[iKnotSpan + 1]) <
                    tolerance && // corner case of t = t_n
                std::abs(knotVector.back() - t) < tolerance);
    } else {
        double result = 0.0;

        double a = t - knotVector[iKnotSpan];
        double b = knotVector[iKnotSpan + p] - knotVector[iKnotSpan];

        if (std::abs(b) > tolerance) {
            result +=
                a / b * evaluateBSplineBasis(t, iKnotSpan, p - 1, knotVector);
        }

        a = knotVector[iKnotSpan + p + 1] - t;
        b = knotVector[iKnotSpan + p + 1] - knotVector[iKnotSpan + 1];

        if (std::abs(b) > tolerance) {
            result += a / b *
                      evaluateBSplineBasis(t, iKnotSpan + 1, p - 1, knotVector);
        }

        return result;
    }
}

double evaluateBSplineDerivative(double t,
                                 size_t i,
                                 size_t p,
                                 std::span<const double> knotVector) {
    if (p == 0)
        CIE_THROW(std::runtime_error,
                  "Invalid polynomial degree! (" + std::to_string(p) + ")")

    double factor1 = knotVector[i + p] - knotVector[i];
    double factor2 = knotVector[i + p + 1] - knotVector[i + 1];

    if (std::abs(factor1) > 1e-10) {
        factor1 = p / factor1 * evaluateBSplineBasis(t, i, p - 1, knotVector);
    }

    if (std::abs(factor2) > 1e-10) {
        factor2 =
            p / factor2 * evaluateBSplineBasis(t, i + 1, p - 1, knotVector);
    }

    return factor1 - factor2;
}

} // namespace cie::geo
