// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/refinement/inc/HpForest.hpp"

// --- STL Includes ---
#include <cstdint>

namespace cie::fem {

CIE_TEST_CASE("HpForest", "[refinement]") {
    using Tree = HpForest<2, std::uint32_t>;
    using Cell = Tree::CellIndex;
    using Interface = Tree::Interface;

    CIE_TEST_SECTION("Initial state") {
        CIE_TEST_CASE_INIT("HpForest - Initial state")
        Tree tree(1);

        CIE_TEST_CHECK(tree.baseCellCount() == 1);
        CIE_TEST_CHECK(tree.cellCount() == 1);
        CIE_TEST_CHECK(tree.leafCount() == 1);

        const Cell root = tree.rootCell(0);
        CIE_TEST_CHECK(tree.isValid(root));
        CIE_TEST_CHECK(tree.isLeaf(root));
        CIE_TEST_CHECK(tree.getLevel(root) == 0);
        CIE_TEST_CHECK(tree.getTrace(root) == 0);

        const auto box = tree.getReferenceBox(root);
        CIE_TEST_CHECK(box.base()[0] == Approx(0.0));
        CIE_TEST_CHECK(box.base()[1] == Approx(0.0));
        CIE_TEST_CHECK(box.lengths()[0] == Approx(1.0));
        CIE_TEST_CHECK(box.lengths()[1] == Approx(1.0));
    }

    CIE_TEST_SECTION("First split") {
        CIE_TEST_CASE_INIT("HpForest - First split")
        Tree tree(1);

        const Cell root = tree.rootCell(0);
        tree.setDegree(root, 4u);
        const Cell iChild = tree.split(root);

        CIE_TEST_CHECK(tree.isValid(root));
        CIE_TEST_CHECK(!tree.isLeaf(root));
        CIE_TEST_CHECK(tree.getDegree(root) == 4u);
        CIE_TEST_CHECK(tree.cellCount() == 5);
        CIE_TEST_CHECK(tree.leafCount() == 4);

        for (std::uint32_t iChildLocal = 0; iChildLocal < 4; ++iChildLocal) {
            const Cell child = iChild + iChildLocal;
            CIE_TEST_CHECK(tree.isLeaf(child));
            CIE_TEST_CHECK(tree.getLevel(child) == 1);
            CIE_TEST_CHECK(tree.getDegree(child) == 4u);
            CIE_TEST_CHECK(tree.getTrace(child) == iChildLocal);

            const auto box = tree.getReferenceBox(child);
            CIE_TEST_CHECK(box.base()[0] == Approx(0.5 * (iChildLocal & 1u)));
            CIE_TEST_CHECK(box.base()[1] ==
                           Approx(0.5 * ((iChildLocal >> 1u) & 1u)));
            CIE_TEST_CHECK(box.lengths()[0] == Approx(0.5));
            CIE_TEST_CHECK(box.lengths()[1] == Approx(0.5));
        }
    }

    CIE_TEST_SECTION("Second level") {
        CIE_TEST_CASE_INIT("HpForest - Second level")
        Tree tree(1);

        const Cell root = tree.rootCell(0);
        const Cell iChild = tree.split(root);
        const Cell sibling = iChild + 1;
        const Cell iGrandChild = tree.split(iChild);

        CIE_TEST_CHECK(tree.isValid(sibling));
        CIE_TEST_CHECK(tree.getTrace(sibling) == 1);
        CIE_TEST_CHECK(tree.cellCount() == 9);
        CIE_TEST_CHECK(tree.leafCount() == 7);
        CIE_TEST_CHECK(!tree.isLeaf(iChild));

        // local child 3 of local child 0: trace = (0 at level 1) | (3 at level 2)
        const Cell grandChild = iGrandChild + 3;
        CIE_TEST_CHECK(tree.getLevel(grandChild) == 2);
        CIE_TEST_CHECK(tree.getTrace(grandChild) == 12);

        const auto box = tree.getReferenceBox(grandChild);
        CIE_TEST_CHECK(box.base()[0] == Approx(0.25));
        CIE_TEST_CHECK(box.base()[1] == Approx(0.25));
        CIE_TEST_CHECK(box.lengths()[0] == Approx(0.25));
        CIE_TEST_CHECK(box.lengths()[1] == Approx(0.25));

        const auto center = tree.getCenter(grandChild);
        CIE_TEST_CHECK(center[0] == Approx(0.375));
        CIE_TEST_CHECK(center[1] == Approx(0.375));
    }

    CIE_TEST_SECTION("Leaf descendants") {
        CIE_TEST_CASE_INIT("HpForest - Leaf descendants")
        Tree tree(1);
        const Cell root = tree.rootCell(0);
        const Cell firstChild = tree.split(root);
        tree.split(firstChild);

        Size rootLeafCount = 0;
        tree.forEachLeafDescendant(root, [&](Cell leaf) {
            CIE_TEST_CHECK(tree.isLeaf(leaf));
            ++rootLeafCount;
        });
        CIE_TEST_CHECK(rootLeafCount == 7);

        Size refinedChildLeafCount = 0;
        tree.forEachLeafDescendant(firstChild, [&](Cell leaf) {
            CIE_TEST_CHECK(tree.isLeaf(leaf));
            ++refinedChildLeafCount;
        });
        CIE_TEST_CHECK(refinedChildLeafCount == 4);

        Size leafCount = 0;
        tree.forEachLeafDescendant(firstChild + 1, [&](Cell leaf) {
            CIE_TEST_CHECK(leaf == firstChild + 1);
            ++leafCount;
        });
        CIE_TEST_CHECK(leafCount == 1);
    }

    CIE_TEST_SECTION("Three dimensions") {
        CIE_TEST_CASE_INIT("HpForest - 3D")
        using Tree3 = HpForest<3, std::uint32_t>;
        using Cell3 = Tree3::CellIndex;

        Tree3 tree(1);
        const Cell3 iChild = tree.split(tree.rootCell(0));

        CIE_TEST_CHECK(tree.cellCount() == 9);
        CIE_TEST_CHECK(tree.leafCount() == 8);

        const Cell3 child = iChild + 5; // x = 1, y = 0, z = 1
        CIE_TEST_CHECK(tree.getLevel(child) == 1);
        CIE_TEST_CHECK(tree.getTrace(child) == 5);

        const auto box = tree.getReferenceBox(child);
        CIE_TEST_CHECK(box.base()[0] == Approx(0.5));
        CIE_TEST_CHECK(box.base()[1] == Approx(0.0));
        CIE_TEST_CHECK(box.base()[2] == Approx(0.5));

        const Cell3 left = tree.getNeighbor(child, BoundaryID(0, false));
        CIE_TEST_CHECK(left == iChild + 4);

        const Cell3 bottom = tree.getNeighbor(child, BoundaryID(1, false));
        CIE_TEST_CHECK(!tree.isValid(bottom));

        const Cell3 back = tree.getNeighbor(child, BoundaryID(2, false));
        CIE_TEST_CHECK(back == iChild + 1);
    }

    CIE_TEST_SECTION("Neighbors within a base cell") {
        CIE_TEST_CASE_INIT("HpForest - Neighbors within a base cell")
        Tree tree(1);

        const Cell root = tree.rootCell(0);
        const Cell iChild = tree.split(root);
        const Cell iGrandChild = tree.split(iChild);

        {                                  // leaf at level 1
            const Cell child = iChild + 1; // x = 1, y = 0

            const Cell right = tree.getNeighbor(child, BoundaryID(0, true));
            CIE_TEST_CHECK(!tree.isValid(right));
            CIE_TEST_CHECK(tree.getNeighborType(child, BoundaryID(0, true)) ==
                           Tree::NeighborType::External);

            const Cell top = tree.getNeighbor(child, BoundaryID(1, true));
            CIE_TEST_CHECK(top == iChild + 3);
            CIE_TEST_CHECK(tree.getNeighborType(child, BoundaryID(1, true)) ==
                           Tree::NeighborType::SameLevel);

            const Cell left = tree.getNeighbor(child, BoundaryID(0, false));
            CIE_TEST_CHECK(left == iChild);
            CIE_TEST_CHECK(tree.getNeighborType(child, BoundaryID(0, false)) ==
                           Tree::NeighborType::SameLevel);
        }

        {                              // internal cell at level 1
            const Cell child = iChild; // x = 0, y = 0, refined

            const Cell right = tree.getNeighbor(child, BoundaryID(0, true));
            CIE_TEST_CHECK(right == iChild + 1);
            CIE_TEST_CHECK(tree.getLevel(right) == 1);
            CIE_TEST_CHECK(tree.isLeaf(right));
        }

        {                                        // leaf at level 2
            const Cell grandChild = iGrandChild; // x = 0, y = 0

            const Cell right =
                tree.getNeighbor(grandChild, BoundaryID(0, true));
            CIE_TEST_CHECK(right == iGrandChild + 1);
            CIE_TEST_CHECK(tree.getLevel(right) == 2);
            CIE_TEST_CHECK(
                tree.getNeighborType(grandChild, BoundaryID(0, true)) ==
                Tree::NeighborType::SameLevel);

            const Cell top = tree.getNeighbor(grandChild, BoundaryID(1, true));
            CIE_TEST_CHECK(top == iGrandChild + 2);
            CIE_TEST_CHECK(tree.getLevel(top) == 2);
            CIE_TEST_CHECK(
                tree.getNeighborType(grandChild, BoundaryID(1, true)) ==
                Tree::NeighborType::SameLevel);
        }

        { // leaf at level 2 next to the unrefined level-1 sibling
            const Cell grandChild = iGrandChild + 3; // x = 1, y = 1

            const Cell right =
                tree.getNeighbor(grandChild, BoundaryID(0, true));
            CIE_TEST_CHECK(right == iChild + 1);
            CIE_TEST_CHECK(tree.getLevel(right) == 1);
            CIE_TEST_CHECK(tree.isLeaf(right));
            CIE_TEST_CHECK(
                tree.getNeighborType(grandChild, BoundaryID(0, true)) ==
                Tree::NeighborType::Coarser);

            const Cell top = tree.getNeighbor(grandChild, BoundaryID(1, true));
            CIE_TEST_CHECK(top == iChild + 2);
            CIE_TEST_CHECK(tree.getLevel(top) == 1);
            CIE_TEST_CHECK(
                tree.getNeighborType(grandChild, BoundaryID(1, true)) ==
                Tree::NeighborType::Coarser);
        }
    }

    CIE_TEST_SECTION("Cross-base neighbors") {
        CIE_TEST_CASE_INIT("HpForest - Cross-base neighbors")
        Tree tree(2);

        Interface forward;
        forward.neighbor = 1;
        tree.setBaseInterface(0, BoundaryID(0, true), forward);

        Interface backward;
        backward.neighbor = 0;
        tree.setBaseInterface(1, BoundaryID(0, false), backward);

        const Cell iChild = tree.split(tree.rootCell(0));

        {                                  // neighbor base cell is coarser
            const Cell child = iChild + 1; // x = 1, y = 0
            const Cell neighbor = tree.getNeighbor(child, BoundaryID(0, true));

            CIE_TEST_CHECK(tree.isValid(neighbor));
            CIE_TEST_CHECK(tree.getLevel(neighbor) == 0);
            CIE_TEST_CHECK(tree.getNeighborType(child, BoundaryID(0, true)) ==
                           Tree::NeighborType::Coarser);
        }

        { // neighbor base cell has the same level
            const Cell iChild1 = tree.split(tree.rootCell(1));

            const Cell child = iChild + 1; // x = 1, y = 0
            const Cell neighbor = tree.getNeighbor(child, BoundaryID(0, true));

            CIE_TEST_CHECK(tree.isValid(neighbor));
            CIE_TEST_CHECK(tree.getLevel(neighbor) == 1);
            CIE_TEST_CHECK(tree.getTrace(neighbor) == 0);
            CIE_TEST_CHECK(tree.getNeighborType(child, BoundaryID(0, true)) ==
                           Tree::NeighborType::SameLevel);

            { // mirrored direction
                const Cell leftChild =
                    iChild1; // x = 0, y = 0 in the right base cell
                const Cell leftNeighbor =
                    tree.getNeighbor(leftChild, BoundaryID(0, false));

                CIE_TEST_CHECK(tree.isValid(leftNeighbor));
                CIE_TEST_CHECK(tree.getLevel(leftNeighbor) == 1);
                CIE_TEST_CHECK(tree.getTrace(leftNeighbor) == 1);
            }
        }

        { // external boundary
            const Cell neighbor =
                tree.getNeighbor(tree.rootCell(0), BoundaryID(0, false));
            CIE_TEST_CHECK(!tree.isValid(neighbor));
            CIE_TEST_CHECK(
                tree.getNeighborType(tree.rootCell(0), BoundaryID(0, false)) ==
                Tree::NeighborType::External);
        }
    }

    CIE_TEST_SECTION("Derefinement and renumbering") {
        CIE_TEST_CASE_INIT("HpForest - Derefinement and renumbering")
        Tree tree(1);

        const Cell root = tree.rootCell(0);
        tree.setDegree(root, 3u);
        const Cell iChild = tree.split(root);
        tree.split(iChild);
        tree.setDegree(iChild, 5u);

        CIE_TEST_CHECK(tree.leafCount() == 7);

        tree.derefine(root);

        CIE_TEST_CHECK(tree.cellCount() == 1);
        CIE_TEST_CHECK(tree.leafCount() == 1);
        CIE_TEST_CHECK(tree.isLeaf(root));
        CIE_TEST_CHECK(tree.getDegree(root) == 3u);
        CIE_TEST_CHECK(!tree.isValid(iChild));

        tree.renumber();

        const Cell newRoot = tree.rootCell(0);
        CIE_TEST_CHECK(newRoot == 0);
        CIE_TEST_CHECK(tree.cellCount() == 1);
        CIE_TEST_CHECK(!tree.isValid(iChild));

        const Cell iNewChild = tree.split(newRoot);
        CIE_TEST_CHECK(tree.cellCount() == 5);
        CIE_TEST_CHECK(tree.leafCount() == 4);

        const Cell child = iNewChild + 1;
        const Cell left = tree.getNeighbor(child, BoundaryID(0, false));
        CIE_TEST_CHECK(left == iNewChild);
    }

    CIE_TEST_SECTION("Adaptation plan and inherited polynomial degree") {
        Tree tree(1);
        const Cell root = tree.rootCell(0);
        tree.setDegree(root, 3u);

        const HpAdaptationPlan refinePlan(
            {HpAdaptationMark{root, HpAdaptationAction::HRefine, 0u}});
        CIE_TEST_CHECK(tree.applyAdaptationPlan(refinePlan, 0u, 2u, 1u, 5u));

        const Cell firstChild = root + 1u;
        CIE_TEST_CHECK(tree.leafCount() == 4u);
        CIE_TEST_CHECK(tree.getDegree(firstChild) == 3u);

        const HpAdaptationPlan pPlan(
            {HpAdaptationMark{firstChild, HpAdaptationAction::PIncrease, 4u}});
        CIE_TEST_CHECK(tree.applyAdaptationPlan(pPlan, 0u, 2u, 1u, 5u));
        CIE_TEST_CHECK(tree.getDegree(firstChild) == 4u);

        const Cell firstGrandchild = tree.split(firstChild);
        CIE_TEST_CHECK(tree.getDegree(firstGrandchild) == 4u);

        std::vector<HpAdaptationMark> coarsenMarks;
        tree.forEachCell([&](Cell cell) {
            if (tree.getParent(cell) == firstChild && tree.isLeaf(cell))
                coarsenMarks.push_back(
                    HpAdaptationMark{cell, HpAdaptationAction::HCoarsen, 0u});
        });
        const HpAdaptationPlan coarsenPlan(std::move(coarsenMarks));
        CIE_TEST_CHECK(tree.applyAdaptationPlan(coarsenPlan, 0u, 2u, 1u, 5u));
        CIE_TEST_CHECK(tree.isLeaf(firstChild));
        CIE_TEST_CHECK(tree.getDegree(firstChild) == 4u);

        coarsenMarks.clear();
        tree.forEachCell([&](Cell cell) {
            if (tree.getParent(cell) == root && tree.isLeaf(cell))
                coarsenMarks.push_back(
                    HpAdaptationMark{cell, HpAdaptationAction::HCoarsen, 0u});
        });
        CIE_TEST_CHECK(tree.applyAdaptationPlan(
            HpAdaptationPlan(std::move(coarsenMarks)), 0u, 2u, 1u, 5u));
        CIE_TEST_CHECK(tree.isLeaf(root));
        CIE_TEST_CHECK(tree.getDegree(root) == 3u);
    }
}

} // namespace cie::fem
