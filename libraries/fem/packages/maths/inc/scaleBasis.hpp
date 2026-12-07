#pragma once

// --- STL Includes ---
#include <span>
#include <cstdint>
#include <vector>

namespace cie::fem::maths {

/// @brief Norm used when normalizing a set of scalar basis functions.
enum class BasisNormalization : std::uint8_t {
    None,
    L2,
    H1Seminorm,
    H1,
}; // enum class BasisNormalization

/// @brief Normalize a set of scalar basis functions in place.
/// @details The norm is evaluated on the reference interval @f$[-1,1]@f$.
///          The derivatives stored separately by @ref AnsatzSpace are not
///          updated; construct them after normalizing the basis functions.
template <class TPolynomial>
void scaleBasis(std::span<TPolynomial> basis, BasisNormalization normalization);

template <class TPolynomial, class TAllocator>
void scaleBasis(std::vector<TPolynomial, TAllocator>& rBasis,
                BasisNormalization normalization);

} // namespace cie::fem::maths
