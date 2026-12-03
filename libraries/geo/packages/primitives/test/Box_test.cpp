// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- Linalg Includes ---
#include "packages/types/inc/arraytypes.hpp"

// --- Internal Includes ---
#include "packages/primitives/inc/Box.hpp"


namespace cie::geo {


namespace {

template <unsigned Dimension>
using TestBox = stack::Box<Dimension, Double>;

template <unsigned Dimension>
TestBox<Dimension> makeBox(const DoubleArray<Dimension>& rBase,
                           const DoubleArray<Dimension>& rLengths) {
    return TestBox<Dimension>(rBase, rLengths);
}

template <unsigned Dimension>
void checkBox(const TestBox<Dimension>& rBox,
              const DoubleArray<Dimension>& rBase,
              const DoubleArray<Dimension>& rLengths) {
    for (unsigned iDimension = 0u; iDimension < Dimension; ++iDimension) {
        CIE_TEST_CHECK(rBox.base()[iDimension] == Approx(rBase[iDimension]));
        CIE_TEST_CHECK(rBox.lengths()[iDimension] ==
                       Approx(rLengths[iDimension]));
    } // for iDimension in range(Dimension)
}

} // namespace


CIE_TEST_CASE("stack::Box::extend", "[primitives][box]")
{
    CIE_TEST_CASE_INIT("stack::Box::extend")

    // Extension lies before the target: the target must grow in the negative
    // direction without losing its original far end.
    {
        auto target = makeBox<1>({10.0}, {1.0});
        const auto extension = makeBox<1>({0.0}, {1.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {0.0}, {11.0});
    }

    // Extension lies after the target: the target must grow in the positive
    // direction.
    {
        auto target = makeBox<1>({0.0}, {1.0});
        const auto extension = makeBox<1>({10.0}, {1.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {0.0}, {11.0});
    }

    // Extension is strictly inside the target: the target must not change.
    {
        auto target = makeBox<1>({-5.0}, {10.0});
        const auto extension = makeBox<1>({0.0}, {1.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {-5.0}, {10.0});
    }

    // Target is strictly inside the extension: the target becomes the
    // extension.
    {
        auto target = makeBox<1>({2.0}, {1.0});
        const auto extension = makeBox<1>({0.0}, {10.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {0.0}, {10.0});
    }

    // Negative coordinates on both sides.
    {
        auto target = makeBox<1>({-5.0}, {2.0});
        const auto extension = makeBox<1>({-10.0}, {1.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {-10.0}, {7.0});
    }

    // Extension grows the target in different directions per dimension.
    {
        auto target = makeBox<2>({1.0, 2.0}, {1.0, 1.0});
        const auto extension = makeBox<2>({-1.0, 3.0}, {1.0, 2.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {-1.0, 2.0}, {3.0, 3.0});
    }

    // Extending a box with itself is a no-op.
    {
        auto target = makeBox<2>({1.0, 2.0}, {3.0, 4.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, target));
        checkBox(target, {1.0, 2.0}, {3.0, 4.0});
    }

    // Degenerate (zero-length) boxes are valid extensions and targets.
    {
        auto target = makeBox<2>({1.0, 1.0}, {0.0, 0.0});
        const auto extension = makeBox<2>({2.0, 0.0}, {1.0, 1.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {1.0, 0.0}, {2.0, 1.0});
    }

    // 3D boxes.
    {
        auto target = makeBox<3>({0.0, 0.0, 0.0}, {1.0, 1.0, 1.0});
        const auto extension =
            makeBox<3>({-1.0, 0.5, 2.0}, {0.5, 0.25, 3.0});
        CIE_TEST_REQUIRE_NOTHROW(stack::extend(target, extension));
        checkBox(target, {-1.0, 0.0, 0.0}, {2.0, 1.0, 5.0});
    }
}


} // namespace cie::geo
