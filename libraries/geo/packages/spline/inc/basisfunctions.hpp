#pragma once

// --- STL Includes ---
#include <span>
#include <cstddef>

namespace cie::geo {

/// Evaluates one B-Spline basis function.
/// @param t The parametric coordinate
/// @param i The basis function index
/// @param p The polynomial degree
/// @param knotVector
/// @return The function value.
/// @note Knots and function indices are clamped to the provided range.
double evaluateBSplineBasis(double t,
                            size_t i,
                            size_t p,
                            std::span<const double> knotVector);

//! Computes derivative of evaluateBSplineBasis, otherwise equivalent.
double evaluateBSplineDerivative(double t,
                                 size_t i,
                                 size_t p,
                                 std::span<const double> knotVector);

} // namespace cie::geo
