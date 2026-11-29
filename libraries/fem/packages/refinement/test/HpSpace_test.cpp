// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/graph/inc/Assembler.hpp"
#include "packages/refinement/inc/HpSpace.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <vector>

namespace cie::fem {

namespace {

using TestTree = HpTree<2, std::uint32_t>;

/// @brief Owner of the arrays backing a non-owning @ref HpSpace.
template <unsigned Dim, class TIndex = std::uint32_t> class TestSpace {
    public:
    using Tree = HpTree<Dim, TIndex>;

    using Space = HpSpace<Dim, TIndex>;

    TestSpace(Tree tree, unsigned degree)
        : _tree(std::make_unique<Tree>(std::move(tree))) {
        _degrees.assign(_tree->cellCount(), degree);
        this->bind();
    }

    TestSpace(Tree tree, std::span<const unsigned> degrees)
        : _tree(std::make_unique<Tree>(std::move(tree)))
        , _degrees(degrees.begin(), degrees.end()) {
        this->bind();
    }

    void setDegrees(std::span<const unsigned> degrees) {
        _degrees.assign(degrees.begin(), degrees.end());
        this->bind();
    }

    void rebuild() {
        const Size cellCount = _tree->cellCount();
        if (_degrees.size() != cellCount) {
            const unsigned fallback = _degrees.empty() ? 0u : _degrees.back();
            _degrees.resize(cellCount, fallback);
        } // if degrees size mismatch
        this->bind();
    }

    [[nodiscard]] Tree& tree() noexcept { return *_tree; }

    [[nodiscard]] const Tree& tree() const noexcept { return *_tree; }

    [[nodiscard]] Space& space() noexcept { return *_space; }

    [[nodiscard]] const Space& space() const noexcept { return *_space; }

    private:
    void bind() {
        const Size cellCount = _tree->cellCount();
        const Size capacity = Space::requiredStorageSize(_degrees);

        _masks.resize(cellCount);
        _locations.resize(cellCount);
        _maskStorage.assign(cellCount * capacity, std::uint8_t(0));
        _locationStorage.assign(cellCount * capacity, Space::invalidIndex);
        _dofOrderStorage.assign(cellCount * capacity, std::uint8_t(0));

        _space.reset();
        _space.emplace(*_tree,
                       _degrees,
                       _masks,
                       _locations,
                       _maskStorage,
                       _locationStorage,
                       _dofOrderStorage);
    }

    private:
    std::unique_ptr<Tree> _tree;

    std::vector<unsigned> _degrees;

    std::vector<HpMask<Dim>> _masks;

    std::vector<HpLocationMatrix<Dim>> _locations;

    std::vector<std::uint8_t> _maskStorage;

    std::vector<Size> _locationStorage;

    std::vector<std::uint8_t> _dofOrderStorage;

    std::optional<Space> _space;
}; // class TestSpace

TestTree makeTwoBaseCells() {
    TestTree tree(2);

    TestTree::Interface forward;
    forward.neighbor = 1;
    tree.setBaseInterface(0, BoundaryID(0, true), forward);

    TestTree::Interface backward;
    backward.neighbor = 0;
    tree.setBaseInterface(1, BoundaryID(0, false), backward);

    return tree;
}

TestTree makeFourBaseCells() {
    TestTree tree(4);

    TestTree::Interface forward, backward;
    forward.neighbor = 1;
    backward.neighbor = 0;
    tree.setBaseInterface(0, BoundaryID(0, true), forward);
    tree.setBaseInterface(1, BoundaryID(0, false), backward);
    forward.neighbor = 3;
    backward.neighbor = 2;
    tree.setBaseInterface(2, BoundaryID(0, true), forward);
    tree.setBaseInterface(3, BoundaryID(0, false), backward);
    forward.neighbor = 2;
    backward.neighbor = 0;
    tree.setBaseInterface(0, BoundaryID(1, true), forward);
    tree.setBaseInterface(2, BoundaryID(1, false), backward);
    forward.neighbor = 3;
    backward.neighbor = 1;
    tree.setBaseInterface(1, BoundaryID(1, true), forward);
    tree.setBaseInterface(3, BoundaryID(1, false), backward);

    return tree;
}

/// @brief Check the mask rules for same-level interfaces and internal boundaries.
template <class TSpace> void checkMaskInvariants(Ref<const TSpace> rSpace) {
    const auto& rTree = rSpace.tree();
    using Extents = typename TSpace::Extents;
    constexpr unsigned dim = TSpace::dimension;

    rTree.forEachCell([&](typename TSpace::CellIndex cell) {
        const auto& rMask = rSpace.mask(cell);

        for (unsigned axis = 0u; axis < dim; ++axis) {
            for (unsigned side = 0u; side < 2u; ++side) {
                const typename TSpace::CellIndex neighbor =
                    rTree.getNeighbor(cell, BoundaryID(axis, side != 0u));

                if (!rTree.isValid(neighbor))
                    continue;

                const auto& rNeighborMask = rSpace.mask(neighbor);

                if (rTree.getLevel(cell) != rTree.getLevel(neighbor)) {
                    if (rMask.extents[axis] <= side)
                        continue;

                    for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
                        const Extents index =
                            TSpace::decodeIndex(rMask.extents, iFlat);
                        if (static_cast<unsigned>(index[axis]) == side)
                            CIE_TEST_CHECK(!rMask.get(index));
                    } // for iFlat
                    continue;
                } // if levels differ

                Extents tangentialExtents = rMask.extents;
                for (unsigned otherAxis = 0u; otherAxis < dim; ++otherAxis)
                    if (otherAxis != axis)
                        tangentialExtents[otherAxis] =
                            std::max(rMask.extents[otherAxis],
                                     rNeighborMask.extents[otherAxis]);

                Extents index{};
                Size tangentialCount = 1;
                for (unsigned otherAxis = 0u; otherAxis < dim; ++otherAxis)
                    if (otherAxis != axis)
                        tangentialCount *= tangentialExtents[otherAxis];

                for (Size iTangential = 0ul; iTangential < tangentialCount;
                     ++iTangential) {
                    Size buffer = iTangential;
                    for (unsigned otherAxis = dim; otherAxis-- > 0u;) {
                        if (otherAxis == axis)
                            continue;
                        index[otherAxis] =
                            buffer % tangentialExtents[otherAxis];
                        buffer /= tangentialExtents[otherAxis];
                    } // for otherAxis

                    Extents leftIndex = index;
                    Extents rightIndex = index;
                    leftIndex[axis] = side;
                    rightIndex[axis] = side ? 0u : 1u;

                    CIE_TEST_CHECK(rMask.get(leftIndex) ==
                                   rNeighborMask.get(rightIndex));
                } // for iTangential
            } // for side
        } // for axis
    });
}

/// @brief Check location matrices connect same-level neighbours only.
template <class TSpace> void checkLocationInvariants(Ref<const TSpace> rSpace) {
    const auto& rTree = rSpace.tree();
    using Extents = typename TSpace::Extents;
    constexpr unsigned dim = TSpace::dimension;

    const auto collectDofs = [&rSpace](typename TSpace::CellIndex cell) {
        const auto& rMask = rSpace.mask(cell);
        const auto& rLocations = rSpace.locations(cell);
        std::vector<Size> dofs;
        for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
            const auto index = TSpace::decodeIndex(rMask.extents, iFlat);
            if (rMask.get(index))
                dofs.push_back(rLocations.get(index));
        } // for iFlat
        return dofs;
    };

    rTree.forEachCell([&](typename TSpace::CellIndex cell) {
        const auto parent = rTree.getParent(cell);
        if (rTree.isValid(parent)) {
            const auto dofs = collectDofs(cell);
            const auto parentDofs = collectDofs(parent);
            for (Size dof : dofs)
                CIE_TEST_CHECK(std::find(parentDofs.begin(),
                                         parentDofs.end(),
                                         dof) == parentDofs.end());
        } // if parent

        const auto& rMask = rSpace.mask(cell);
        const auto& rLocations = rSpace.locations(cell);

        for (unsigned axis = 0u; axis < dim; ++axis) {
            const auto neighbor =
                rTree.getNeighbor(cell, BoundaryID(axis, true));
            if (!rTree.isValid(neighbor))
                continue;
            if (rTree.getLevel(cell) != rTree.getLevel(neighbor))
                continue;

            const auto& rNeighborMask = rSpace.mask(neighbor);
            const auto& rNeighborLocations = rSpace.locations(neighbor);

            Extents tangentialExtents = rMask.extents;
            for (unsigned otherAxis = 0u; otherAxis < dim; ++otherAxis)
                if (otherAxis != axis)
                    tangentialExtents[otherAxis] =
                        std::max(rMask.extents[otherAxis],
                                 rNeighborMask.extents[otherAxis]);

            Extents index{};
            Size tangentialCount = 1;
            for (unsigned otherAxis = 0u; otherAxis < dim; ++otherAxis)
                if (otherAxis != axis)
                    tangentialCount *= tangentialExtents[otherAxis];

            for (Size iTangential = 0ul; iTangential < tangentialCount;
                 ++iTangential) {
                Size buffer = iTangential;
                for (unsigned otherAxis = dim; otherAxis-- > 0u;) {
                    if (otherAxis == axis)
                        continue;
                    index[otherAxis] = buffer % tangentialExtents[otherAxis];
                    buffer /= tangentialExtents[otherAxis];
                } // for otherAxis

                Extents leftIndex = index;
                Extents rightIndex = index;
                leftIndex[axis] = 1u;
                rightIndex[axis] = 0u;

                if (!rMask.get(leftIndex) || !rNeighborMask.get(rightIndex))
                    continue;

                CIE_TEST_CHECK(rLocations.get(leftIndex) ==
                               rNeighborLocations.get(rightIndex));
            } // for iTangential
        } // for axis
    });
}

} // namespace

CIE_TEST_CASE("HpSpace", "[refinement]") {
    CIE_TEST_CASE_INIT("HpSpace")

    CIE_TEST_SECTION("Single cell") {
        TestSpace<2> host(TestTree(1), 2u);
        auto& space = host.space();

        CIE_TEST_CHECK(space.leafCount() == 1);
        CIE_TEST_CHECK(space.dofCount() == 9);

        const auto root = host.tree().rootCell(0);
        const auto& rMask = space.mask(root);
        CIE_TEST_CHECK(rMask.extents[0] == 3);
        CIE_TEST_CHECK(rMask.extents[1] == 3);

        std::vector<std::uint8_t> entries;
        for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
            const auto index =
                HpSpace<2, std::uint32_t>::decodeIndex(rMask.extents, iFlat);
            entries.push_back(rMask.get(index) ? 1u : 0u);
        } // for iFlat
        CIE_TEST_CHECK(
            std::all_of(entries.begin(), entries.end(), [](std::uint8_t entry) {
                return entry != 0;
            }));

        const auto map = space.getLocationMap(root);
        CIE_TEST_CHECK(map.size() == 9);
        CIE_TEST_CHECK(std::set<Size>(map.begin(), map.end()).size() == 9);
    }

    CIE_TEST_SECTION("Location map ordering") {
        TestSpace<2> host(TestTree(1), 2u);
        auto& space = host.space();
        const auto root = host.tree().rootCell(0);
        const auto& rMask = space.mask(root);
        const auto& rLocations = space.locations(root);

        std::vector<Size> expected;
        for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
            const auto index =
                HpSpace<2, std::uint32_t>::decodeIndex(rMask.extents, iFlat);
            if (rMask.get(index))
                expected.push_back(rLocations.get(index));
        } // for iFlat

        CIE_TEST_CHECK(space.getLocationMap(root) == expected);
    }

    CIE_TEST_SECTION("Two unrefined base cells share an interface") {
        TestSpace<2> host(makeTwoBaseCells(), 1u);
        auto& space = host.space();

        CIE_TEST_CHECK(space.leafCount() == 2);
        CIE_TEST_CHECK(space.dofCount() == 6);

        const auto left = space.getLocationMap(0);
        const auto right = space.getLocationMap(1);
        CIE_TEST_CHECK(left.size() == 4);
        CIE_TEST_CHECK(right.size() == 4);

        Size shared = 0;
        for (Size dof : left)
            if (std::find(right.begin(), right.end(), dof) != right.end())
                ++shared;
        CIE_TEST_CHECK(shared == 2);
    }

    CIE_TEST_SECTION("Uniform grids reproduce the conforming DoF count") {
        for (unsigned degree : {1u, 2u, 3u}) {
            TestSpace<2> host(makeFourBaseCells(), degree);
            const Size expected = (2 * degree + 1) * (2 * degree + 1);
            CIE_TEST_CHECK(host.space().dofCount() == expected);
        }
    }

    CIE_TEST_SECTION("Coarse-fine interface") {
        auto tree = makeTwoBaseCells();
        tree.split(tree.rootCell(1));

        TestSpace<2> host(std::move(tree), 1u);
        auto& space = host.space();

        CIE_TEST_CHECK(space.leafCount() == 5);

        const auto coarse = host.tree().rootCell(0);
        const auto& rCoarseMask = space.mask(coarse);
        for (Size iFlat = 0ul; iFlat < rCoarseMask.size(); ++iFlat) {
            const auto index = HpSpace<2, std::uint32_t>::decodeIndex(
                rCoarseMask.extents, iFlat);
            CIE_TEST_CHECK(rCoarseMask.get(index));
        } // for iFlat

        const auto parent = host.tree().rootCell(1);
        const auto& rParentMask = space.mask(parent);
        CIE_TEST_CHECK(!rParentMask.empty());

        Size parentActive = 0;
        for (Size iFlat = 0ul; iFlat < rParentMask.size(); ++iFlat) {
            const auto index = HpSpace<2, std::uint32_t>::decodeIndex(
                rParentMask.extents, iFlat);
            parentActive += rParentMask.get(index) ? 1u : 0u;
        } // for iFlat
        CIE_TEST_CHECK(parentActive == 2);

        const auto coarseMap = space.getLocationMap(coarse);
        Size sharedParentDofs = 0;
        for (Size iFlat = 0ul; iFlat < rParentMask.size(); ++iFlat) {
            const auto index = HpSpace<2, std::uint32_t>::decodeIndex(
                rParentMask.extents, iFlat);
            if (!rParentMask.get(index))
                continue;
            const Size dof = space.locations(parent).get(index);
            if (std::find(coarseMap.begin(), coarseMap.end(), dof) !=
                coarseMap.end())
                ++sharedParentDofs;
        } // for iFlat
        CIE_TEST_CHECK(sharedParentDofs == parentActive);
    }

    CIE_TEST_SECTION("Mask invariants: 1D") {
        HpTree<1, std::uint32_t> tree(2);

        HpTree<1, std::uint32_t>::Interface forward, backward;
        forward.neighbor = 1;
        backward.neighbor = 0;
        tree.setBaseInterface(0, BoundaryID(0, true), forward);
        tree.setBaseInterface(1, BoundaryID(0, false), backward);

        tree.split(tree.rootCell(1));
        TestSpace<1> host(std::move(tree), 2u);
        checkMaskInvariants(host.space());
        checkLocationInvariants(host.space());
    }

    CIE_TEST_SECTION("Mask invariants: 2x2 base cells, two-level refinement") {
        auto tree = makeFourBaseCells();
        tree.split(tree.split(tree.rootCell(3)));
        TestSpace<2> host(std::move(tree), 1u);
        checkMaskInvariants(host.space());
        checkLocationInvariants(host.space());
    }

    CIE_TEST_SECTION("Mask invariants: 3D") {
        HpTree<3, std::uint32_t> tree(2);

        HpTree<3, std::uint32_t>::Interface forward, backward;
        forward.neighbor = 1;
        backward.neighbor = 0;
        tree.setBaseInterface(0, BoundaryID(0, true), forward);
        tree.setBaseInterface(1, BoundaryID(0, false), backward);

        tree.split(tree.rootCell(1));
        TestSpace<3> host(std::move(tree), 1u);
        checkMaskInvariants(host.space());
        checkLocationInvariants(host.space());
    }

    CIE_TEST_SECTION("Graded isotropic degrees") {
        const std::array<unsigned, 2> degrees{1u, 2u};
        TestSpace<2> host(makeTwoBaseCells(),
                          std::span<const unsigned>(degrees));
        auto& space = host.space();

        CIE_TEST_CHECK(space.getLocationMap(0).size() == 5);
        CIE_TEST_CHECK(space.getLocationMap(1).size() == 9);
        CIE_TEST_CHECK(space.dofCount() == 11);
        checkMaskInvariants(space);
        checkLocationInvariants(space);
    }

    CIE_TEST_SECTION("Rebuild after refinement") {
        TestSpace<2> host(makeTwoBaseCells(), 1u);
        host.tree().split(host.tree().rootCell(1));

        std::vector<unsigned> degrees(host.tree().cellCount(), 1u);
        host.setDegrees(degrees);

        CIE_TEST_CHECK(host.space().leafCount() == 5);
        checkMaskInvariants(host.space());
        checkLocationInvariants(host.space());
    }

    CIE_TEST_SECTION("Rebuild after derefinement") {
        TestSpace<2> host(makeTwoBaseCells(), 1u);
        host.tree().split(host.tree().rootCell(1));
        host.rebuild();

        CIE_TEST_CHECK(host.space().leafCount() == 5);

        host.tree().derefine(host.tree().rootCell(1));
        host.tree().renumber();
        host.rebuild();

        CIE_TEST_CHECK(host.space().leafCount() == 2);
        checkMaskInvariants(host.space());
        checkLocationInvariants(host.space());
    }

    CIE_TEST_SECTION("Assembler::addTree") {
        TestSpace<2> host(makeTwoBaseCells(), 1u);
        Assembler assembler;
        assembler.addTree(host.space());

        CIE_TEST_CHECK(assembler.dofCount() == 6);

        const auto left = assembler[VertexID(0)];
        const auto right = assembler[VertexID(1)];
        CIE_TEST_CHECK(left.size() == 4);
        CIE_TEST_CHECK(right.size() == 4);
    }
}

} // namespace cie::fem
