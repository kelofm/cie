// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/BasisMask.hpp"

namespace cie::fem::maths {

CIE_TEST_CASE("BasisMask", "[maths]") {
    CIE_TEST_CASE_INIT("BasisMask")

    using Mask = BasisMask<2>;
    using Storage = BasisMaskStorage<2>;
    using Shape = Mask::Shape;

    // Full masks.
    {
        const auto storage = Storage::full(Shape{3, 2});
        const auto mask = storage.view();
        CIE_TEST_REQUIRE(mask.count() == 6);
        CIE_TEST_CHECK(mask.test(Shape{0, 0}));
        CIE_TEST_CHECK(mask.test(Shape{2, 1}));
        CIE_TEST_CHECK(!mask.test(Shape{3, 0}));
        CIE_TEST_CHECK(Mask::wordCount(Shape{3, 2}) == 1);
    }

    // Range construction and expansion.
    {
        const auto storage = Storage::fromRanges(
            Shape{3, 3}, Shape{0, 0}, std::array<Mask::Value, 4>{0, 2, 2, 3});
        const auto mask = storage.view();
        CIE_TEST_REQUIRE(mask.count() == 2);

        std::array<Mask::Value, 2> indices;
        CIE_TEST_REQUIRE(mask.expand(Shape{3, 3}, indices));
        CIE_TEST_CHECK(indices[0] == 6);
        CIE_TEST_CHECK(indices[1] == 7);
    }

    // Sub-masks and offsets.
    {
        const auto storage = Storage::fromRanges(
            Shape{4, 4}, Shape{0, 0}, std::array<Mask::Value, 4>{1, 4, 1, 3});
        CIE_TEST_REQUIRE(storage.count() == 6);

        const auto slice =
            Storage::slice(storage.view(), Shape{2, 1}, Shape{1, 2});
        CIE_TEST_REQUIRE(slice.count() == 2);
        CIE_TEST_CHECK(slice.offset()[0] == 2);
        CIE_TEST_CHECK(slice.offset()[1] == 1);

        std::array<Mask::Value, 2> indices;
        CIE_TEST_REQUIRE(slice.view().expand(Shape{4, 4}, indices));
        CIE_TEST_CHECK(indices[0] == 6);
        CIE_TEST_CHECK(indices[1] == 10);
    }

    // Tensor products and appended axes.
    {
        using Mask1D = BasisMask<1>;
        using Storage1D = BasisMaskStorage<1>;
        const auto rows =
            Storage1D::fromRanges(Mask1D::Shape{3},
                                  Mask1D::Shape{0},
                                  std::array<Mask1D::Value, 2>{0, 2});
        const auto columns =
            Storage1D::fromRanges(Mask1D::Shape{3},
                                  Mask1D::Shape{0},
                                  std::array<Mask1D::Value, 2>{1, 3});

        BasisMaskArena arena;
        const auto product =
            tensorProduct<1>(rows.view(), columns.view(), arena);
        CIE_TEST_REQUIRE(product.count() == rows.count() * columns.count());
        arena.reset();

        const auto expanded = appendActiveAxis<1>(rows.view(), 2, arena);
        CIE_TEST_REQUIRE(expanded.count() == rows.count() * 2);
    }

    // Arena reuse.
    {
        BasisMaskArena arena;
        const auto first = arena.allocate(2);
        CIE_TEST_CHECK(first.size() == 2);
        CIE_TEST_CHECK(first[0] == 0);
        arena.reset();
        const auto second = arena.allocate(1);
        CIE_TEST_CHECK(second.size() == 1);
        CIE_TEST_CHECK(arena.size() == 1);
    }
}

} // namespace cie::fem::maths
