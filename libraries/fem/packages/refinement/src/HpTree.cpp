// --- FEM Includes ---
#include "packages/refinement/inc/HpTree.hpp"

// --- STL Includes ---
#include <cstdint>


namespace cie::fem {


template class HpTree<1,std::uint32_t>;

template class HpTree<2,std::uint32_t>;

template class HpTree<3,std::uint32_t>;


} // namespace cie::fem
