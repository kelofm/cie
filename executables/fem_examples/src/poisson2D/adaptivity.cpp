// --- Internal Includes ---
#include "poisson2D/adaptivity.hpp"

// --- FEM Includes ---
#include "packages/utilities/inc/kernel.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace cie::fem {

std::vector<Scalar>
computeResidualIndicators(Ref<Mesh> rMesh, std::span<const Scalar> solution) {
    auto cells = rMesh.data().cells();
    std::vector<Scalar> indicators(cells.size(), Scalar(0));

    using FirstDerivative = typename Basis::Derivative;
    using SecondDerivative = typename FirstDerivative::Derivative;
    using QuadraturePoint =
        cie::fem::QuadraturePoint<Dimension, Scalar, Scalar>;

    constexpr std::size_t QuadratureBatchSize = 2048;
    std::vector<QuadraturePoint> quadratureBatch(QuadratureBatchSize);

    for (std::size_t iCell = 0; iCell < cells.size(); ++iCell) {
        Cell& rCell = cells[iCell];
        const Cell& rConstCell = rCell;
        const auto rAnsatz = rMesh.data().ansatz(rConstCell.ansatzID());

        std::array<std::span<const Basis>, Dimension> basisSets;
        std::array<std::vector<SecondDerivative>, Dimension>
            secondDerivativeSets;
        std::array<std::vector<Scalar>, Dimension> basisValues;
        std::array<std::vector<Scalar>, Dimension> secondDerivativeValues;
        std::array<Size, Dimension> extents{};

        for (unsigned axis = 0; axis < Dimension; ++axis) {
            basisSets[axis] = rAnsatz.ansatzSet(axis);
            extents[axis] = basisSets[axis].size();
            secondDerivativeSets[axis].reserve(extents[axis]);
            basisValues[axis].resize(extents[axis]);
            secondDerivativeValues[axis].resize(extents[axis]);

            for (const Basis& rBasis : basisSets[axis]) {
                const FirstDerivative firstDerivative = rBasis.makeDerivative();
                secondDerivativeSets[axis].emplace_back(
                    firstDerivative.makeDerivative());
            }
        }

        // The Poisson example maps each reference axis to one physical axis.
        // For its affine cell maps, d^2/dx_a^2 = (2/h_a)^2 d^2/dr_a^2.
        const auto& rBox = rCell.boundingBox();
        std::array<Scalar, Dimension> inverseLengthSquared{};
        Scalar cellSize = 0;
        for (unsigned axis = 0; axis < Dimension; ++axis) {
            const Scalar length = rBox.lengths()[axis];
            CIE_CHECK(length > 0, "A cell must have positive physical length")
            inverseLengthSquared[axis] = 4.0 / (length * length);
            cellSize = std::max(cellSize, length);
        }

        const auto jacobian = rConstCell.makeJacobian();
        std::array<Scalar, Dimension> center{};
        std::array<Scalar, decltype(jacobian)::bufferSize()> jacobianBuffer{};
        const Scalar jacobianDeterminant =
            std::abs(jacobian.evaluateDeterminant(center, jacobianBuffer));

        const auto dofs = rConstCell.dofs();
        CIE_CHECK(dofs.size() == rAnsatz.size(),
                  "The cell's DoF map does not match its ansatz")

        auto quadratureRule = rMesh.data().makeQuadratureRule(rConstCell);
        Scalar residualNormSquared = 0;
        while (true) {
            const unsigned pointCount = quadratureRule(quadratureBatch);
            if (pointCount == 0)
                break;

            for (unsigned iPoint = 0; iPoint < pointCount; ++iPoint) {
                const auto& rPoint = quadratureBatch[iPoint];
                // Domain ID zero is the fictitious background. Estimate only
                // the PDE residual over the physical part of the cut cell.
                if (rPoint.data() == 0)
                    continue;

                const auto coordinates =
                    Kernel<Dimension, Scalar>::decay(rPoint.position());
                for (unsigned axis = 0; axis < Dimension; ++axis) {
                    const std::array<Scalar, 1> coordinate{coordinates[axis]};
                    std::array<Scalar, 1> value{};
                    for (Size iBasis = 0; iBasis < extents[axis]; ++iBasis) {
                        basisSets[axis][iBasis].evaluate(coordinate, value, {});
                        basisValues[axis][iBasis] = value[0];
                        secondDerivativeSets[axis][iBasis].evaluate(
                            coordinate, value, {});
                        secondDerivativeValues[axis][iBasis] = value[0];
                    }
                }

                Scalar laplacian = 0;
                for (Size iFlat = 0; iFlat < dofs.size(); ++iFlat) {
                    const Size dof = dofs[iFlat];
                    if (dof == std::numeric_limits<Size>::max())
                        continue;
                    CIE_OUT_OF_RANGE_CHECK(dof < solution.size())

                    std::array<Size, Dimension> index{};
                    Size remainder = iFlat;
                    for (unsigned axis = 0; axis < Dimension; ++axis) {
                        index[axis] = remainder % extents[axis];
                        remainder /= extents[axis];
                    }

                    Scalar basisLaplacian = 0;
                    for (unsigned axis = 0; axis < Dimension; ++axis) {
                        Scalar term =
                            secondDerivativeValues[axis][index[axis]] *
                            inverseLengthSquared[axis];
                        for (unsigned otherAxis = 0; otherAxis < Dimension;
                             ++otherAxis) {
                            if (otherAxis != axis)
                                term *=
                                    basisValues[otherAxis][index[otherAxis]];
                        }
                        basisLaplacian += term;
                    }
                    laplacian += solution[dof] * basisLaplacian;
                }

                // This benchmark has no volumetric source: R_K = -kappa Δu_h.
                const Scalar residual = -rConstCell.data() * laplacian;
                residualNormSquared +=
                    rPoint.weight() * jacobianDeterminant * residual * residual;
            }
        }

        indicators[iCell] = cellSize * std::sqrt(residualNormSquared);
    }

    return indicators;
}

HpAdaptationPlan makeResidualAdaptationPlan(Ref<const MeshData> rMeshData,
                                            std::span<const Scalar> indicators,
                                            Scalar refineFraction,
                                            Scalar coarsenFraction,
                                            unsigned minDepth,
                                            unsigned maxDepth) {
    CIE_CHECK(indicators.size() == rMeshData.cells().size(),
              "One residual indicator is required per leaf cell")
    CIE_CHECK(0 < refineFraction && refineFraction <= 1,
              "The refine fraction must lie in (0, 1]")
    CIE_CHECK(0 <= coarsenFraction && coarsenFraction < 1,
              "The coarsen fraction must lie in [0, 1)")
    CIE_CHECK(minDepth <= maxDepth,
              "The minimum refinement depth must not exceed the maximum")

    const auto& rTree = rMeshData.tree();
    const auto cells = rMeshData.cells();
    std::vector<HpAdaptationMark> marks;
    marks.reserve(cells.size());
    std::vector<Size> leafOrdinal(rTree.cellCount(), rTree.invalidCellIndex);
    Scalar maximumIndicator = 0;

    for (Size iCell = 0; iCell < cells.size(); ++iCell) {
        const Size treeCell = cells[iCell].treeCell();
        leafOrdinal[treeCell] = iCell;
        marks.push_back(
            HpAdaptationMark{treeCell, HpAdaptationAction::Keep, 0u});
        maximumIndicator = std::max(maximumIndicator, indicators[iCell]);
    }

    // Dörfler marking: mark the largest refinable indicators until they
    // account for the configured fraction of the squared total indicator.
    std::vector<Size> refinementCandidates;
    Scalar totalIndicatorSquared = 0;
    for (Size iCell = 0; iCell < cells.size(); ++iCell) {
        if (rTree.getLevel(cells[iCell].treeCell()) < maxDepth) {
            refinementCandidates.push_back(iCell);
            totalIndicatorSquared += indicators[iCell] * indicators[iCell];
        }
    }
    std::sort(refinementCandidates.begin(),
              refinementCandidates.end(),
              [&](Size left, Size right) {
                  return indicators[left] > indicators[right];
              });

    Scalar markedIndicatorSquared = 0;
    const Scalar targetIndicatorSquared =
        refineFraction * totalIndicatorSquared;
    for (const Size iCell : refinementCandidates) {
        if (totalIndicatorSquared == 0 ||
            markedIndicatorSquared >= targetIndicatorSquared)
            break;
        marks[iCell].action = HpAdaptationAction::HRefine;
        markedIndicatorSquared += indicators[iCell] * indicators[iCell];
    }

    // Coarsen only complete sibling groups whose indicators are uniformly
    // small. The action is recorded on each child so it can be visualized on
    // the current leaf mesh; MeshData applies it to their common parent.
    const Scalar coarsenThreshold = coarsenFraction * maximumIndicator;
    std::vector<std::vector<Size>> children(rTree.cellCount());
    rTree.forEachCell([&](Size cell) {
        const Size parent = rTree.getParent(cell);
        if (parent != rTree.invalidCellIndex)
            children[parent].push_back(cell);
    });

    for (Size parent = 0; parent < children.size(); ++parent) {
        if (children[parent].size() != rTree.ChildrenPerNode ||
            rTree.getLevel(parent) < minDepth)
            continue;

        bool mayCoarsen = true;
        for (const Size child : children[parent]) {
            if (!rTree.isLeaf(child) ||
                leafOrdinal[child] == rTree.invalidCellIndex) {
                mayCoarsen = false;
                break;
            }
            const Size iCell = leafOrdinal[child];
            if (marks[iCell].action != HpAdaptationAction::Keep ||
                indicators[iCell] > coarsenThreshold) {
                mayCoarsen = false;
                break;
            }
        }
        if (mayCoarsen)
            for (const Size child : children[parent])
                marks[leafOrdinal[child]].action = HpAdaptationAction::HCoarsen;
    }

    return HpAdaptationPlan(std::move(marks));
}

std::vector<std::uint8_t>
makeAdaptationMarkCodes(Ref<const HpAdaptationPlan> rPlan) {
    std::vector<std::uint8_t> codes;
    codes.reserve(rPlan.marks().size());
    for (const HpAdaptationMark& mark : rPlan.marks())
        codes.push_back(static_cast<std::uint8_t>(mark.action));
    return codes;
}

} // namespace cie::fem
