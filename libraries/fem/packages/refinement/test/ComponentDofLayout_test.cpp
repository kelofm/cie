// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/refinement/inc/ComponentDofLayout.hpp"

namespace cie::fem {

CIE_TEST_CASE("ComponentDofLayout", "[refinement]") {
    CIE_TEST_CASE_INIT("ComponentDofLayout")

    constexpr std::size_t invalidDof = std::numeric_limits<std::size_t>::max();
    const ComponentDofLayout layout(5, 3);
    CIE_TEST_REQUIRE(layout.dofCount() == 15);
    CIE_TEST_CHECK(layout.globalIndex(0, 4) == 4);
    CIE_TEST_CHECK(layout.globalIndex(1, 0) == 5);
    CIE_TEST_CHECK(layout.globalIndex(2, 4) == 14);

    const std::array<std::size_t, 3> spatialDofs{2, invalidDof, 4};
    const auto expanded = layout.expandDofs(spatialDofs);
    CIE_TEST_REQUIRE(expanded.size() == 9);
    CIE_TEST_CHECK(expanded ==
                   std::vector<std::size_t>{
                       2, invalidDof, 4, 7, invalidDof, 9, 12, invalidDof, 14});

    const std::array<std::uint8_t, 2> spatialOrders{1, 3};
    CIE_TEST_CHECK(layout.expandOrders(spatialOrders) ==
                   std::vector<std::uint8_t>{1, 3, 1, 3, 1, 3});
}

} // namespace cie::fem
