// --- Internal Includes ---
#include "poisson2D/adaptivity.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/GaussLegendreQuadrature.hpp"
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

namespace {

Scalar materialScale(Ref<const MeshData> rMeshData,
                     MeshData::DomainData domain) {
    for (const auto& [id, scale] : rMeshData.domainMap())
        if (id == domain)
            return scale;
    return Scalar(0);
}

class PoissonIndicatorUtilities {
    public:
    static Scalar evaluateBasis(Ref<const Basis> rBasis, Scalar coordinate) {
        Scalar value = 0;
        for (auto it = rBasis.coefficients().rbegin();
             it != rBasis.coefficients().rend();
             ++it)
            value = value * coordinate + *it;
        return value;
    }

    static Scalar evaluateBasisDerivative(Ref<const Basis> rBasis,
                                          Scalar coordinate) {
        Scalar value = 0;
        const auto coefficients = rBasis.coefficients();
        for (Size iCoefficient = coefficients.size(); iCoefficient > 1;
             --iCoefficient)
            value = value * coordinate + static_cast<Scalar>(iCoefficient - 1) *
                                             coefficients[iCoefficient - 1];
        return value;
    }

    static Scalar normalDerivative(Ref<const MeshData> rMeshData,
                                   Ref<const Cell> rCell,
                                   std::span<const Scalar> solution,
                                   unsigned axis,
                                   std::span<const Scalar, Dimension> point) {
        const auto& box = rCell.boundingBox();
        const auto& ansatz = rMeshData.ansatz(rCell.ansatzID());
        const auto basis = ansatz.ansatzSet();
        constexpr Size BasisCapacity =
            std::numeric_limits<std::uint8_t>::max() + Size(1);
        CIE_CHECK(basis.size() <= BasisCapacity,
                  "The basis exceeds the polynomial-order representation")
        std::array<Scalar, Dimension> coordinates{};
        std::array<std::array<Scalar, BasisCapacity>, Dimension> values{};
        std::array<std::array<Scalar, BasisCapacity>, Dimension> derivatives{};
        for (unsigned dimension = 0; dimension < Dimension; ++dimension) {
            coordinates[dimension] =
                2 * (point[dimension] - box.base()[dimension]) /
                    box.lengths()[dimension] -
                1;
            for (Size iBasis = 0; iBasis < basis.size(); ++iBasis) {
                values[dimension][iBasis] =
                    evaluateBasis(basis[iBasis], coordinates[dimension]);
                derivatives[dimension][iBasis] = evaluateBasisDerivative(
                    basis[iBasis], coordinates[dimension]);
            }
        }

        Scalar gradient = 0;
        std::array<Size, Dimension> index{};
        const auto dofs = rCell.dofs();
        for (Size iFlat = 0; iFlat < dofs.size(); ++iFlat) {
            const Size dof = dofs[iFlat];
            if (dof == std::numeric_limits<Size>::max())
                continue;
            CIE_OUT_OF_RANGE_CHECK(dof < solution.size())
            Size remainder = iFlat;
            for (unsigned dimension = 0; dimension < Dimension; ++dimension) {
                index[dimension] = remainder % basis.size();
                remainder /= basis.size();
            }
            Scalar basisDerivative =
                derivatives[axis][index[axis]] * (2 / box.lengths()[axis]);
            for (unsigned dimension = 0; dimension < Dimension; ++dimension)
                if (dimension != axis)
                    basisDerivative *= values[dimension][index[dimension]];
            gradient += solution[dof] * basisDerivative;
        }
        return gradient;
    }
};

std::vector<Scalar> computePoissonIndicators(Ref<const MeshData> rMeshData,
                                             std::span<const Scalar> solution,
                                             Scalar fluxJumpWeight) {
    const auto cells = rMeshData.cells();
    std::vector<Scalar> indicatorNormsSquared(cells.size(), Scalar(0));

    using FirstDerivative = typename Basis::Derivative;
    using SecondDerivative = typename FirstDerivative::Derivative;
    using QuadraturePoint =
        cie::fem::QuadraturePoint<Dimension, Scalar, Scalar>;

    constexpr std::size_t QuadratureBatchSize = 2048;
    std::vector<QuadraturePoint> quadratureBatch(QuadratureBatchSize);

    for (std::size_t iCell = 0; iCell < cells.size(); ++iCell) {
        const Cell& rCell = cells[iCell];
        const Cell& rConstCell = rCell;
        const auto& rAnsatz = rMeshData.ansatz(rConstCell.ansatzID());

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

        auto quadratureRule = rMeshData.makeQuadratureRule(rConstCell);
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
                const Scalar residual =
                    -materialScale(rMeshData, rPoint.data()) * laplacian;
                residualNormSquared +=
                    rPoint.weight() * jacobianDeterminant * residual * residual;
            }
        }

        indicatorNormsSquared[iCell] =
            cellSize * cellSize * residualNormSquared;
    }

    if (fluxJumpWeight > 0) {
        const auto& tree = rMeshData.tree();
        std::vector<Cell::BoundingBox> boxes;
        boxes.reserve(cells.size());
        for (const Cell& cell : cells)
            boxes.push_back(cell.boundingBox());
        Size maximumDegree = 1;
        tree.forEachLeaf([&](Size treeCell) {
            maximumDegree =
                std::max<Size>(maximumDegree, tree.getDegree(treeCell));
        });
        const GaussLegendreQuadrature<Scalar> faceRule(maximumDegree + 1);
        std::vector<Size> cellOrdinal(tree.cellCount(),
                                      std::numeric_limits<Size>::max());
        for (Size iCell = 0; iCell < cells.size(); ++iCell)
            cellOrdinal[cells[iCell].treeCell()] = iCell;

        for (Size iCell = 0; iCell < cells.size(); ++iCell) {
            const Cell& cell = cells[iCell];
            const Size treeCell = cell.treeCell();
            const auto& box = boxes[iCell];
            for (unsigned axis = 0; axis < Dimension; ++axis) {
                const Size neighbor =
                    tree.getNeighbor(treeCell, BoundaryID(axis, true));
                if (!tree.isValid(neighbor))
                    continue;

                tree.forEachLeafDescendant(
                    neighbor, [&](Size neighborTreeCell) {
                        const Size neighborOrdinal =
                            cellOrdinal[neighborTreeCell];
                        CIE_CHECK(
                            neighborOrdinal != std::numeric_limits<Size>::max(),
                            "Neighbor leaf is missing from the mesh cells")
                        const auto& neighborBox = boxes[neighborOrdinal];
                        const unsigned tangentAxis = 1u - axis;
                        const Scalar faceCoordinate =
                            box.base()[axis] + box.lengths()[axis];
                        const Scalar neighborFaceCoordinate =
                            neighborBox.base()[axis];
                        const Scalar coordinateTolerance =
                            64 * std::numeric_limits<Scalar>::epsilon() *
                            std::max(std::abs(faceCoordinate), Scalar(1));
                        if (std::abs(faceCoordinate - neighborFaceCoordinate) >
                            coordinateTolerance)
                            return;

                        const Scalar faceBegin =
                            std::max(box.base()[tangentAxis],
                                     neighborBox.base()[tangentAxis]);
                        const Scalar faceEnd =
                            std::min(box.base()[tangentAxis] +
                                         box.lengths()[tangentAxis],
                                     neighborBox.base()[tangentAxis] +
                                         neighborBox.lengths()[tangentAxis]);
                        if (faceEnd <= faceBegin)
                            return;

                        Scalar jumpNormSquared = 0;
                        const Scalar offset =
                            1e-8 * std::min(box.lengths()[axis],
                                            neighborBox.lengths()[axis]);
                        for (Size iNode = 0; iNode < faceRule.numberOfNodes();
                             ++iNode) {
                            std::array<Scalar, Dimension> point{};
                            point[axis] = faceCoordinate;
                            point[tangentAxis] =
                                faceBegin + (faceEnd - faceBegin) *
                                                (faceRule.nodes()[iNode] + 1) /
                                                2;

                            std::array<Scalar, Dimension> negativePoint = point;
                            std::array<Scalar, Dimension> positivePoint = point;
                            negativePoint[axis] -= offset;
                            positivePoint[axis] += offset;
                            std::array<MeshData::DomainData, 1>
                                negativeDomain{};
                            std::array<MeshData::DomainData, 1>
                                positiveDomain{};
                            rMeshData.subdomain(negativePoint, negativeDomain);
                            rMeshData.subdomain(positivePoint, positiveDomain);
                            if (negativeDomain[0] == 0 ||
                                positiveDomain[0] == 0)
                                continue;

                            const Scalar negativeFlux =
                                materialScale(rMeshData, negativeDomain[0]) *
                                PoissonIndicatorUtilities::normalDerivative(
                                    rMeshData,
                                    cells[iCell],
                                    solution,
                                    axis,
                                    point);
                            const Scalar positiveFlux =
                                materialScale(rMeshData, positiveDomain[0]) *
                                PoissonIndicatorUtilities::normalDerivative(
                                    rMeshData,
                                    cells[neighborOrdinal],
                                    solution,
                                    axis,
                                    point);
                            const Scalar jump = negativeFlux - positiveFlux;
                            jumpNormSquared += faceRule.weights()[iNode] *
                                               (faceEnd - faceBegin) / 2 *
                                               jump * jump;
                        }

                        const Scalar contribution =
                            Scalar(0.5) * fluxJumpWeight *
                            (faceEnd - faceBegin) * jumpNormSquared;
                        indicatorNormsSquared[iCell] += contribution;
                        indicatorNormsSquared[neighborOrdinal] += contribution;
                    });
            }
        }
    }

    std::vector<Scalar> indicators(indicatorNormsSquared.size());
    std::transform(indicatorNormsSquared.begin(),
                   indicatorNormsSquared.end(),
                   indicators.begin(),
                   [](Scalar value) { return std::sqrt(value); });
    return indicators;
}

class PoissonRefinementStrategy : public RefinementStrategy {
    public:
    HpAdaptationPlan
    makePlan(Ref<const MeshData> rMeshData,
             std::span<const Scalar> indicators,
             const HpRefinementParameters& rParameters) const final {
        return makeDorflerHAdaptationPlan(rMeshData, indicators, rParameters);
    }
};

class ResidualRefinementStrategy final : public PoissonRefinementStrategy {
    public:
    std::vector<Scalar>
    computeIndicators(Ref<const MeshData> rMeshData,
                      std::span<const Scalar> solution) const override {
        return computePoissonIndicators(rMeshData, solution, Scalar(0));
    }
};

class ResidualFluxJumpRefinementStrategy final
    : public PoissonRefinementStrategy {
    public:
    explicit ResidualFluxJumpRefinementStrategy(Scalar fluxJumpWeight)
        : _fluxJumpWeight(fluxJumpWeight) {}

    std::vector<Scalar>
    computeIndicators(Ref<const MeshData> rMeshData,
                      std::span<const Scalar> solution) const override {
        return computePoissonIndicators(rMeshData, solution, _fluxJumpWeight);
    }

    private:
    Scalar _fluxJumpWeight;
};

} // namespace

std::unique_ptr<RefinementStrategy>
makeRefinementStrategy(std::string_view type, Scalar fluxJumpWeight) {
    if (type == "residual")
        return std::make_unique<ResidualRefinementStrategy>();
    if (type == "residual-flux-jump")
        return std::make_unique<ResidualFluxJumpRefinementStrategy>(
            fluxJumpWeight);
    CIE_THROW(Exception,
              std::format("unsupported refinement strategy '{}'", type))
}

HpAdaptationPlan
makeDorflerHAdaptationPlan(Ref<const MeshData> rMeshData,
                           std::span<const Scalar> indicators,
                           const HpRefinementParameters& rParameters) {
    const Scalar refineFraction = rParameters.refineFraction;
    const Scalar coarsenFraction = rParameters.coarsenFraction;
    const unsigned minDepth = rParameters.minDepth;
    const unsigned maxDepth = rParameters.maxDepth;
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
