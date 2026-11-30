// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- Internal Includes ---
#include "packages/partitioning/inc/AABBox.hpp"

namespace cie::geo {

CIE_TEST_CASE("AABBox", "[partitioning]") {
    CIE_TEST_CASE_INIT("AABBox")

    {
        CIE_TEST_CASE_INIT("2D floating point")

        using BoundingBox = AABBox<2, Double>;

        // Define reference box.
        //    y
        //
        //    ^
        //    |
        // (0, 1)    (1, 1)
        //    + ------ +
        //    |        |
        //    |   RB   |
        //    |        |
        //    + ------ + ---- >  x
        // (0, 0)    (1, 0)
        const BoundingBox refBox(BoundingBox::Point{0.0, 0.0},
                                 BoundingBox::Point{1.0, 1.0});
        BoundingBox testBox;

        // Define lengths
        constexpr BoundingBox::Coordinate L = 1.0;
        constexpr BoundingBox::Coordinate L2 = 2.0 * L;
        constexpr BoundingBox::Coordinate hL = L / 2.0;
        constexpr BoundingBox::Coordinate l = 0.1;
        constexpr BoundingBox::Coordinate hl = l / 2.0;

        /* --- y: negative side --- */

        // x: negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-L2, -L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-hl, -L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: inside
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{hL - hl, -L2},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L - hl, -L2},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: positive side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{L2, -L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        /* --- y: intersect negative side --- */

        // x: negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-L2, -hl}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-hl, -hl}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: inside
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{hL - hl, -hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: intersect positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L - hl, -hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: positive side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{L2, -hl}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        /* --- y: inside --- */

        // x: negative side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{-L2, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect negative side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{-hl, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: inside
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{hL - hl, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == true);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: intersect positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L - hl, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L2, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        /* --- y: intersect positive side --- */

        // x: negative side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{-L2, L - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect negative side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{-hl, L - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: inside
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{hL - hl, L - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: intersect positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L - hl, L - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // x: positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L2, L - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        /* --- y: positive side --- */

        // x: negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-L2, L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect negative side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{-hl, L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: inside
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{hL - hl, L2},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: intersect positive side
        // -> completely outside
        testBox = BoundingBox(BoundingBox::Point{L - hl, L2},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // x: positive side
        // -> completely outside
        testBox =
            BoundingBox(BoundingBox::Point{L2, L2}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        /* --- Marginal cases --- */

        // Overlap from inside while sharing the negative face
        testBox = BoundingBox(BoundingBox::Point{0.0, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == true);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // Touch positive side from the outside
        testBox = BoundingBox(BoundingBox::Point{L, hL - hl},
                              BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // Overlap from inside while sharing the negative corner
        testBox =
            BoundingBox(BoundingBox::Point{0.0, 0.0}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == true);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // Touch positive corner from the outside
        testBox =
            BoundingBox(BoundingBox::Point{L, L}, BoundingBox::Point{l, l});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == false);

        // The query encloses the reference box.
        testBox = BoundingBox(BoundingBox::Point{-1.0, -1.0},
                              BoundingBox::Point{3.0, 3.0});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        // The query crosses the reference box without any query corner inside.
        testBox = BoundingBox(BoundingBox::Point{-1.0, 0.4},
                              BoundingBox::Point{3.0, 0.2});
        CIE_TEST_CHECK(refBox.contains(testBox) == false);
        CIE_TEST_CHECK(refBox.intersects(testBox) == true);

        /* --- Box expansion --- */

        auto expandedRefBox = refBox;

        testBox = BoundingBox(BoundingBox::Point{0.0, 0.0},
                              BoundingBox::Point{L2, l});
        CIE_TEST_CHECK_NOTHROW(expandedRefBox.include(testBox));
        CIE_TEST_CHECK(expandedRefBox.base()[0] == Approx(0.0));
        CIE_TEST_CHECK(expandedRefBox.base()[1] == Approx(0.0));
        CIE_TEST_CHECK(expandedRefBox.lengths()[0] == Approx(L2));
        CIE_TEST_CHECK(expandedRefBox.lengths()[1] == Approx(L));

        testBox =
            BoundingBox(BoundingBox::Point{-l, -hl}, BoundingBox::Point{l, L2});
        CIE_TEST_CHECK_NOTHROW(expandedRefBox.include(testBox));
        CIE_TEST_CHECK(expandedRefBox.base()[0] == Approx(-l));
        CIE_TEST_CHECK(expandedRefBox.base()[1] == Approx(-hl));
        CIE_TEST_CHECK(expandedRefBox.lengths()[0] == Approx(L2 + l));
        CIE_TEST_CHECK(expandedRefBox.lengths()[1] == Approx(L2));
    }
}

} // namespace cie::geo
