// --- FEM Includes ---
#include "packages/refinement/inc/HpForest.hpp"

// --- STL Includes ---
#include <cstdint>

namespace cie::fem {

template class HpForest<1, std::uint32_t>;

template class HpForest<2, std::uint32_t>;

template class HpForest<3, std::uint32_t>;

} // namespace cie::fem
