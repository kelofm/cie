// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/LegendrePolynomial.hpp"
#include "packages/maths/inc/Polynomial.hpp"
#include "packages/maths/inc/ScaleTranslateTransform.hpp"
#include "packages/refinement/inc/HpCellFactory.hpp"
#include "packages/refinement/inc/HpSpace.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace cie::fem {

namespace {

constexpr unsigned Dim = 2u;

using Basis = maths::Polynomial<double>;

using Ansatz = maths::AnsatzSpace<Basis, Dim>;

using Tree = HpForest<Dim, std::uint32_t>;

using Space = HpSpace<Dim, std::uint32_t>;

using Factory =
    HpCellFactory<Dim, Ansatz, maths::ScaleTranslateTransform<double, Dim>>;

/// @brief Owner of the arrays backing the non-owning HpSpace.
class TestSpace {
    public:
    TestSpace(Tree tree, unsigned degree)
        : _tree(std::move(tree)) {
        _tree.forEachCell(
            [this, degree](Size cell) { _tree.setDegree(cell, degree); });
        this->bind();
    }

    [[nodiscard]] Tree& tree() noexcept { return _tree; }

    [[nodiscard]] const Tree& tree() const noexcept { return _tree; }

    [[nodiscard]] Space& space() noexcept { return *_space; }

    [[nodiscard]] const Space& space() const noexcept { return *_space; }

    private:
    void bind() {
        const Size cellCount = _tree.cellCount();
        const Size capacity = Space::requiredStorageSize(_tree);

        _masks.resize(cellCount);
        _locations.resize(cellCount);
        _maskStorage.assign(cellCount * capacity, std::uint8_t(0));
        _locationStorage.assign(cellCount * capacity, Space::invalidIndex);
        _dofOrderStorage.assign(cellCount * capacity, std::uint8_t(0));

        _space.reset();
        _space.emplace(_tree,
                       _masks,
                       _locations,
                       _maskStorage,
                       _locationStorage,
                       _dofOrderStorage);
    }

    private:
    Tree _tree;

    std::vector<HpMask<Dim>> _masks;

    std::vector<HpLocationMatrix<Dim>> _locations;

    std::vector<std::uint8_t> _maskStorage;

    std::vector<Size> _locationStorage;

    std::vector<std::uint8_t> _dofOrderStorage;

    std::optional<Space> _space;
}; // class TestSpace

Ansatz makeReferenceAnsatz(unsigned degree) {
    Ansatz::AnsatzSet reference;
    reference.reserve(degree + 1u);
    for (unsigned iFunction = 0u; iFunction <= degree; ++iFunction) {
        const maths::IntegratedLegendrePolynomial<double> function(iFunction);
        reference.emplace_back(function.coefficients());
    }
    return Ansatz(std::move(reference));
}

std::vector<Basis::Derivative>
makeReferenceDerivatives(Ref<const Ansatz> rReference) {
    const auto referenceSet = rReference.ansatzSet(0ul);
    std::vector<Basis::Derivative> derivatives;
    derivatives.reserve(referenceSet.size());
    for (Ref<const Basis> rFunction : referenceSet)
        derivatives.emplace_back(rFunction.makeDerivative());
    return derivatives;
}

double evaluate(Ref<const Basis> rFunction, double coordinate) {
    const std::array<double, 1> in{coordinate};
    std::array<double, 1> out{};
    rFunction.evaluate(in, out, {});
    return out.front();
}

/// @brief Direct tree-walking reference values for every active entry.
struct ReferenceEvaluation {
    std::map<Size, double> values;

    std::map<Size, std::array<double, Dim>> derivatives;
}; // struct ReferenceEvaluation

ReferenceEvaluation
evaluateReference(Ref<const Space> rSpace,
                  Ref<const Ansatz> rReference,
                  typename Space::CellIndex leaf,
                  Ref<const std::array<double, Dim>> rPoint) {
    const auto& rTree = rSpace.tree();
    const auto leafBox = rTree.getReferenceBox(leaf);
    const auto referenceSet = rReference.ansatzSet(0ul);
    const auto referenceDerivatives = makeReferenceDerivatives(rReference);

    const auto chain = rSpace.getChain(leaf);

    std::vector<Size> blockOffsets;
    std::vector<Size> blockCounts;
    Size axisSize = 0ul;
    for (const auto cell : chain) {
        const auto& rMask = rSpace.mask(cell);
        Size blockCount = static_cast<Size>(rSpace.degree(cell)) + 1ul;
        for (unsigned axis = 0u; axis < Dim; ++axis)
            blockCount = std::max(blockCount, rMask.extents[axis]);
        blockOffsets.push_back(axisSize);
        blockCounts.push_back(blockCount);
        axisSize += blockCount;
    } // for cell

    Space::Extents shape;
    shape.fill(axisSize);

    ReferenceEvaluation output;
    for (Size iBlock = 0ul; iBlock < chain.size(); ++iBlock) {
        const auto cell = chain[iBlock];
        const auto cellBox = rTree.getReferenceBox(cell);

        std::array<double, Dim> scale, offset, local;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            scale[axis] = leafBox.lengths()[axis] / cellBox.lengths()[axis];
            offset[axis] = 2.0 * (leafBox.base()[axis] - cellBox.base()[axis]) /
                               cellBox.lengths()[axis] +
                           scale[axis] - 1.0;
            local[axis] = scale[axis] * rPoint[axis] + offset[axis];
        } // for axis

        const auto& rMask = rSpace.mask(cell);
        for (Size iFlat = 0ul; iFlat < rMask.size(); ++iFlat) {
            const auto localIndex = Space::decodeIndex(rMask.extents, iFlat);
            if (!rMask.get(localIndex))
                continue;

            Space::Extents globalIndex;
            for (unsigned axis = 0u; axis < Dim; ++axis)
                globalIndex[axis] = blockOffsets[iBlock] + localIndex[axis];
            const Size flat = Space::flatIndex(shape, globalIndex);

            double value = 1.0;
            std::array<double, Dim> derivative;
            for (unsigned axis = 0u; axis < Dim; ++axis) {
                value *= evaluate(referenceSet[localIndex[axis]], local[axis]);
                derivative[axis] =
                    scale[axis] *
                    evaluate(referenceDerivatives[localIndex[axis]],
                             local[axis]);
                for (unsigned otherAxis = 0u; otherAxis < Dim; ++otherAxis)
                    if (otherAxis != axis)
                        derivative[axis] *=
                            evaluate(referenceSet[localIndex[otherAxis]],
                                     local[otherAxis]);
            } // for axis

            output.values.emplace(flat, value);
            output.derivatives.emplace(flat, derivative);
        } // for iFlat
    } // for iBlock

    return output;
}

} // namespace

CIE_TEST_CASE("HpCellFactory", "[refinement]") {
    CIE_TEST_CASE_INIT("HpCellFactory")
    static_assert(CellLike<Factory::Cell>);
    static_assert(HpCellLike<Factory::Cell>);
    static_assert(::cie::concepts::SamplableGeometry<Factory::Cell>);

    constexpr unsigned degree = 3u;
    const Ansatz referenceAnsatz = makeReferenceAnsatz(degree);
    const Factory::Corners baseCorners{
        {Factory::Point{0.0, 0.0}, Factory::Point{2.0, 1.0}}};
    const std::array<Factory::Corners, 1> cornerArray{baseCorners};

    CIE_TEST_SECTION("Root element") {
        TestSpace host(Tree(1), degree);
        Factory factory(host.space(), referenceAnsatz, cornerArray);
        auto output = factory.makeCells();
        CIE_TEST_REQUIRE(output.cells.size() == 1);
        CIE_TEST_REQUIRE(output.ansatzes.size() == 1);
        auto& cell = output.cells.front();
        const unsigned iAnsatz =
            static_cast<unsigned>(std::as_const(cell).ansatzID());
        CIE_TEST_CHECK(iAnsatz == 0u);
        const auto& ansatz = output.ansatzes[iAnsatz];
        const auto derivative = ansatz.makeDerivative();

        // The root map is the identity.
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            const auto elementSet = ansatz.ansatzSet(axis);
            const auto referenceSet = referenceAnsatz.ansatzSet(0ul);
            CIE_TEST_REQUIRE(elementSet.size() == referenceSet.size());
            for (Size iFunction = 0ul; iFunction < referenceSet.size();
                 ++iFunction) {
                const auto elementCoefficients =
                    elementSet[iFunction].coefficients();
                const auto referenceCoefficients =
                    referenceSet[iFunction].coefficients();
                CIE_TEST_REQUIRE(elementCoefficients.size() ==
                                 referenceCoefficients.size());
                for (Size iCoefficient = 0ul;
                     iCoefficient < referenceCoefficients.size();
                     ++iCoefficient)
                    CIE_TEST_CHECK(elementCoefficients[iCoefficient] ==
                                   Approx(referenceCoefficients[iCoefficient]));
            } // for iFunction
        } // for axis

        const std::array<double, Dim> point{0.25, -0.5};
        const auto reference = evaluateReference(
            host.space(), referenceAnsatz, host.tree().rootCell(0), point);

        const auto context = cell.activeContext();
        std::vector<double> values(context.count());
        std::vector<double> buffer(ansatz.bufferSize());
        ansatz.evaluate(point, values, buffer, Ansatz::InContext{context});

        std::vector<Size> flatIndices(context.count());
        CIE_TEST_REQUIRE(context.expand(ansatz.contextBounds(), flatIndices));
        for (Size iEntry = 0ul; iEntry < values.size(); ++iEntry)
            CIE_TEST_CHECK(values[iEntry] ==
                           Approx(reference.values.at(flatIndices[iEntry])));

        std::vector<double> derivatives(derivative.size());
        std::vector<double> derivativeBuffer(derivative.bufferSize());
        derivative.evaluate(point,
                            derivatives,
                            derivativeBuffer,
                            Ansatz::Derivative::InContext{context});
        for (Size iEntry = 0ul; iEntry < flatIndices.size(); ++iEntry)
            for (unsigned axis = 0u; axis < Dim; ++axis)
                CIE_TEST_CHECK(
                    derivatives[axis * flatIndices.size() + iEntry] ==
                    Approx(
                        reference.derivatives.at(flatIndices[iEntry])[axis]));

        // The root element spans the full physical base cell.
        std::array<double, Dim> local;
        std::array<double, Dim> global;
        std::vector<double> transformBuffer(
            cell.makeSpatialTransform().bufferSize());
        for (unsigned axis = 0u; axis < Dim; ++axis)
            local[axis] = axis == 0u ? 1.0 : -1.0;
        cell.makeSpatialTransform().evaluate(local, global, transformBuffer);
        CIE_TEST_CHECK(global[0] == Approx(2.0));
        CIE_TEST_CHECK(global[1] == Approx(0.0));

        const auto& boundingBox = cell.boundingBox();
        CIE_TEST_CHECK(boundingBox.base()[0] == Approx(0.0));
        CIE_TEST_CHECK(boundingBox.base()[1] == Approx(0.0));
        CIE_TEST_CHECK(boundingBox.lengths()[0] == Approx(2.0));
        CIE_TEST_CHECK(boundingBox.lengths()[1] == Approx(1.0));
        CIE_TEST_CHECK(cell.at(Factory::Point{1.0, 0.5}));
        CIE_TEST_CHECK(!cell.at(Factory::Point{3.0, 0.5}));
    }

    CIE_TEST_SECTION("Refined element") {
        Tree tree(1);
        const auto firstChild = tree.split(tree.rootCell(0));
        TestSpace host(std::move(tree), degree);
        Factory factory(host.space(), referenceAnsatz, cornerArray);

        const auto leaf = firstChild; // lower-left quarter of the base cell
        auto output = factory.makeCells();
        const auto cellIterator = std::find_if(
            output.cells.begin(),
            output.cells.end(),
            [leaf](const auto& rCell) { return rCell.treeCell() == leaf; });
        CIE_TEST_REQUIRE(cellIterator != output.cells.end());
        const auto& cell = *cellIterator;
        const auto& ansatz =
            output.ansatzes[static_cast<unsigned>(cell.ansatzID())];
        const auto derivative = ansatz.makeDerivative();
        const auto& rTree = host.tree();
        const auto referenceBox = rTree.getReferenceBox(leaf);

        const std::array<double, Dim> point{0.125, -0.375};
        const auto reference =
            evaluateReference(host.space(), referenceAnsatz, leaf, point);

        const auto context = cell.activeContext();
        std::vector<double> values(context.count());
        std::vector<double> buffer(ansatz.bufferSize());
        ansatz.evaluate(point, values, buffer, Ansatz::InContext{context});

        std::vector<Size> flatIndices(context.count());
        CIE_TEST_REQUIRE(context.expand(ansatz.contextBounds(), flatIndices));
        CIE_TEST_REQUIRE(values.size() == reference.values.size());
        for (Size iEntry = 0ul; iEntry < values.size(); ++iEntry)
            CIE_TEST_CHECK(values[iEntry] ==
                           Approx(reference.values.at(flatIndices[iEntry])));

        std::vector<double> derivatives(derivative.size());
        std::vector<double> derivativeBuffer(derivative.bufferSize());
        derivative.evaluate(point,
                            derivatives,
                            derivativeBuffer,
                            Ansatz::Derivative::InContext{context});
        for (Size iEntry = 0ul; iEntry < flatIndices.size(); ++iEntry)
            for (unsigned axis = 0u; axis < Dim; ++axis)
                CIE_TEST_CHECK(
                    derivatives[axis * flatIndices.size() + iEntry] ==
                    Approx(
                        reference.derivatives.at(flatIndices[iEntry])[axis]));

        // Check the physical box of the refined element.
        std::array<double, Dim> local, global;
        std::vector<double> transformBuffer(
            cell.makeSpatialTransform().bufferSize());

        std::array<double, Dim> expectedLower, expectedUpper;
        for (unsigned axis = 0u; axis < Dim; ++axis) {
            expectedLower[axis] =
                baseCorners[0][axis] +
                referenceBox.base()[axis] *
                    (baseCorners[1][axis] - baseCorners[0][axis]);
            expectedUpper[axis] =
                baseCorners[0][axis] +
                (referenceBox.base()[axis] + referenceBox.lengths()[axis]) *
                    (baseCorners[1][axis] - baseCorners[0][axis]);
        } // for axis

        for (unsigned axis = 0u; axis < Dim; ++axis)
            local[axis] = -1.0;
        cell.makeSpatialTransform().evaluate(local, global, transformBuffer);
        for (unsigned axis = 0u; axis < Dim; ++axis)
            CIE_TEST_CHECK(global[axis] == Approx(expectedLower[axis]));

        for (unsigned axis = 0u; axis < Dim; ++axis)
            local[axis] = 1.0;
        cell.makeSpatialTransform().evaluate(local, global, transformBuffer);
        for (unsigned axis = 0u; axis < Dim; ++axis)
            CIE_TEST_CHECK(global[axis] == Approx(expectedUpper[axis]));
    }

    CIE_TEST_SECTION("All leaves") {
        Tree tree(1);
        tree.split(tree.rootCell(0));
        TestSpace host(std::move(tree), degree);
        Factory factory(host.space(), referenceAnsatz, cornerArray);
        const auto output = factory.makeCells();
        CIE_TEST_CHECK(output.cells.size() == host.space().leafCount());
        CIE_TEST_CHECK(output.ansatzes.size() == output.cells.size());
        for (Size iCell = 0ul; iCell < output.cells.size(); ++iCell)
            CIE_TEST_CHECK(
                output.cells[iCell].treeCell() ==
                host.space().getChain(output.cells[iCell].treeCell()).front());
    }

    CIE_TEST_SECTION("Component DoFs") {
        TestSpace host(Tree(1), degree);
        constexpr std::size_t componentCount = 3;
        Factory factory(
            host.space(), referenceAnsatz, cornerArray, componentCount);
        const auto output = factory.makeCells();
        CIE_TEST_REQUIRE(output.cells.size() == 1);
        const auto& cell = output.cells.front();
        const auto& ansatz = output.ansatzes.front();
        const auto spatialDofs =
            host.space().getLocationMap(host.tree().rootCell(0));
        const auto expectedDofs =
            ComponentDofLayout(host.space().dofCount(), componentCount)
                .expandDofs(spatialDofs);

        CIE_TEST_CHECK(cell.dofs().size() == componentCount * ansatz.size());
        CIE_TEST_CHECK(std::equal(
            cell.dofs().begin(), cell.dofs().end(), expectedDofs.begin()));
        CIE_TEST_CHECK(cell.orders().size() == ansatz.size());
    }
}

} // namespace cie::fem
