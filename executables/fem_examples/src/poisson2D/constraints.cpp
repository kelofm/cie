// --- Internal Includes ---
#include "poisson2D/constraints.hpp"

// --- FEM Includes ---
#include "packages/integrands/inc/DirichletPenaltyIntegrand.hpp"
#include "packages/numeric/inc/GaussLegendreQuadrature.hpp"
#include "packages/numeric/inc/QuadraturePointFactory.hpp"
#include "packages/utilities/inc/IntegrandProcessor.hpp"

// --- GEO Includes ---
#include "packages/trees/inc/ContiguousSpaceTree.hpp"

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"

// --- Utility Includes ---
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/io/inc/json.hpp"
#include "packages/io/inc/Serializer.hpp"

// --- STL Includes ---
#include <algorithm>
#include <regex>

namespace cie::fem {

BoundaryCell::BoundaryCell(unsigned id,
                           std::size_t ansatzID,
                           RightRef<typename Base::SpatialTransform> rEmbedding,
                           Ref<const std::array<Scalar, 2>> state,
                           Ref<const Cell> rCell) noexcept
    : Base(id, ansatzID, OrientedAxes<1>(), std::move(rEmbedding))
    , _pCell(&rCell)
    , _state(state) {}

BoundaryMeshData::BoundaryMeshData(
    std::span<const QuadraturePoint<1, Scalar>> quadraturePointSet,
    RightRef<std::vector<BoundaryCell>> rBoundaryCells)
    : _quadraturePointSet(quadraturePointSet.begin(), quadraturePointSet.end())
    , _cells(std::move(rBoundaryCells)) {}

CachedQuadraturePointFactory<1, Scalar>
BoundaryMeshData::makeQuadratureRule(Ref<const BoundaryCell>) const {
    return CachedQuadraturePointFactory<1, Scalar>{_quadraturePointSet};
}

struct DirichletBoundary : public maths::ExpressionTraits<Scalar> {
    using maths::ExpressionTraits<Scalar>::Span;
    using maths::ExpressionTraits<Scalar>::ConstSpan;
    using maths::ExpressionTraits<Scalar>::BufferSpan;

    template <template <class...> class, class>
    using Rebind = DirichletBoundary;

    constexpr DirichletBoundary() noexcept = default;

    constexpr DirichletBoundary(
        Ref<const std::span<const Scalar, 2>> rState) noexcept
        : _state() {
        std::copy_n(rState.data(), rState.size(), _state.data());
    }

    void evaluate(ConstSpan position, Span state, BufferSpan) const noexcept {
        state.front() =
            _state.front() * (1.0 - 0.5 * (position.front() + 1.0)) +
            _state.back() * (0.5 * (position.front() + 1.0));
    }

    unsigned size() const noexcept { return 1; }

    constexpr unsigned bufferSize() const noexcept { return 0u; }

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary) const {
        cie::io::BinarySerializer::serialize(
            rStream, _state.data(), _state.size());
    }

    template <class TAllocator>
    static void deserialize(Ref<cie::io::Traits::DeserializerStream> rStream,
                            Ref<DirichletBoundary> rInstance,
                            Ref<const TAllocator> rAllocator,
                            tags::Binary) {
        cie::io::BinarySerializer::deserialize(rStream,
                                               rInstance._state.data(),
                                               rInstance._state.size(),
                                               rAllocator);
    }

private:
    std::array<Scalar, 2> _state;
}; // class DirichletBoundary

/// @brief Definition of a boundary segment in parametric space.
struct ParametricBoundarySegment {
    std::size_t iCell;
    Scalar segmentBegin;
    Scalar segmentEnd;
}; // struct ParametricBoundarySegment

void partitionBoundaryCell(
    Ref<maths::AffineEmbedding<Scalar, 1u, Dimension>> rTransform,
    Ref<const BVH> rBVH,
    std::span<const Cell> cells,
    unsigned minBoundaryTreeDepth,
    unsigned maxBoundaryTreeDepth,
    Ref<DynamicArray<ParametricBoundarySegment>> rOutput) {
    rOutput.clear();
    CIE_BEGIN_EXCEPTION_TRACING
        using TreePrimitive = geo::Cube<1, Scalar>;
        using Tree = geo::ContiguousSpaceTree<TreePrimitive, unsigned>;
        Tree tree(Tree::Point{-1.0}, 2.0);
        std::vector<Scalar> buffer;

        const auto visitor = [&](Ref<const Tree::Node> rNode,
                                 unsigned level) -> bool {
            // Skip processing if the minimum depth has not yet been reached.
            if (level < minBoundaryTreeDepth)
                return true;

            // Stop processing if the maximum depth is reached.
            if (maxBoundaryTreeDepth < level)
                return false;

            // Recover the node's geometry (line segment in parametric space).
            Scalar base, edgeLength;
            tree.getNodeGeometry(rNode, &base, &edgeLength);

            // Define sample points in the boundary cell's parametric space.
            const std::array<Scalar, 1> parametricBase{base},
                parametricOpposite{base + edgeLength};

            // Transform sample points to the global coordinate space.
            std::array<Scalar, Dimension> physicalBase, physicalOpposite;
            buffer.resize(rTransform.bufferSize());
            rTransform.evaluate(parametricBase, physicalBase, buffer);
            rTransform.evaluate(parametricOpposite, physicalOpposite, buffer);

            // Check whether the two endpoints are in different cells.
            Cell::Point basePoint, oppositePoint;
            std::copy(
                physicalBase.begin(), physicalBase.end(), basePoint.begin());
            std::copy(physicalOpposite.begin(),
                      physicalOpposite.end(),
                      oppositePoint.begin());
            const auto maybeBaseCell = rBVH.findPoint(
                std::span<const Scalar, Dimension>(basePoint.data(), Dimension),
                [&cells, &basePoint](std::size_t iCell) {
                    return cells[iCell].at(basePoint);
                });
            const auto maybeOppositeCell =
                rBVH.findPoint(std::span<const Scalar, Dimension>(
                                   oppositePoint.data(), Dimension),
                               [&cells, &oppositePoint](std::size_t iCell) {
                                   return cells[iCell].at(oppositePoint);
                               });
            const std::size_t iBaseCell = maybeBaseCell.value_or(cells.size());
            const std::size_t iOppositeCell =
                maybeOppositeCell.value_or(cells.size());

            // Extend the output if both endpoints lie in the same cell.
            if (iBaseCell == iOppositeCell && iBaseCell != cells.size() &&
                iOppositeCell != cells.size()) {
                auto itSegment = std::lower_bound(
                    rOutput.begin(),
                    rOutput.end(),
                    iBaseCell,
                    [](Ref<const ParametricBoundarySegment> rSegment,
                       std::size_t iBaseCell) {
                        return iBaseCell < rSegment.iCell;
                    });
                if (itSegment == rOutput.end()) {
                    rOutput.emplace_back(ParametricBoundarySegment{
                        .iCell = iBaseCell,
                        .segmentBegin = base,
                        .segmentEnd = base + edgeLength});
                } else if (itSegment->iCell != iBaseCell) {
                    rOutput.insert(itSegment,
                                   ParametricBoundarySegment{
                                       .iCell = iBaseCell,
                                       .segmentBegin = base,
                                       .segmentEnd = base + edgeLength});
                } else {
                    itSegment->segmentBegin =
                        std::min(itSegment->segmentBegin, base);
                    itSegment->segmentEnd =
                        std::max(itSegment->segmentEnd, base + edgeLength);
                }
            }

            return iBaseCell != iOppositeCell &&
                   (iBaseCell != cells.size() || iOppositeCell != cells.size());
        }; // visitor

        tree.scan(visitor);
    CIE_END_EXCEPTION_TRACING
}

std::vector<BoundarySegment>
makeBoundary(Ref<const cie::io::JSONObject> configuration) {
    std::vector<BoundarySegment> output;
    CIE_BEGIN_EXCEPTION_TRACING
        const std::filesystem::path boundaryFile =
            configuration["file-path"].as<std::string>();
        std::cout << "reading " << boundaryFile << std::endl;
        std::ifstream file(boundaryFile);
        const std::string floatingPointRegex(
            R"(-?(?:(?:(?:[1-9][0-9]*)(?:\.[0-9]*)?)|(?:0(?:\.[0-9]*)?))(?:[eE][\+-]?[0-9]+)?)");
        const std::regex pattern(std::format("^({}),({}),({}),({}),({}),({}).*",
                                             floatingPointRegex,
                                             floatingPointRegex,
                                             floatingPointRegex,
                                             floatingPointRegex,
                                             floatingPointRegex,
                                             floatingPointRegex));
        std::string line, component;
        while (std::getline(file, line)) {
            std::match_results<std::string::iterator> match;
            if (std::regex_match(line.begin(), line.end(), match, pattern)) {
                CIE_CHECK(match.size() == 6 + 1,
                          std::format(
                              "invalid lin in boundary file: '{}' ({} matches)",
                              line,
                              match.size()))
                BoundarySegment segment;
                std::transform(match.begin() + 1,
                               match.end(),
                               segment.begin(),
                               [](const auto& rSubMatch) -> Scalar {
                                   const std::string& rString = rSubMatch.str();
                                   return static_cast<Scalar>(
                                       std::stold(rString));
                               });
                output.push_back(segment);
            } // if regex_match
        } // while getline
    CIE_END_EXCEPTION_TRACING

    return output;
}

BoundaryMesh
generateBoundaryMesh(std::span<const BoundarySegment> tesselatedBoundary,
                     Ref<const BVH> rBVH,
                     std::span<const Cell> cells,
                     Ref<const cie::io::JSONObject> rConfiguration,
                     Ref<DynamicArray<BoundarySegment>> rBoundarySegments) {
    BoundaryMesh boundary;
    std::vector<BoundaryCell> boundaryCells;

    // Parse user input.
    const std::size_t minTreeDepth =
        rConfiguration["integration"]["min-tree-depth"].as<std::size_t>();
    const std::size_t maxTreeDepth =
        rConfiguration["integration"]["max-tree-depth"].as<std::size_t>();
    const Scalar minSegmentNorm =
        rConfiguration["integration"]["min-domain-norm"].as<double>();

    // Generate edges for the non-conforming boundary mesh,
    // and cut them by the cells they're located in.
    using Point = maths::AffineEmbedding<Scalar, 1u, Dimension>::OutPoint;
    std::vector<Scalar> buffer;

    for (Ref<const BoundarySegment> rPhysicalSegment : tesselatedBoundary) {
        const std::array<Point, 2> transformed{
            Point{rPhysicalSegment[0], rPhysicalSegment[1]},
            Point{rPhysicalSegment[2], rPhysicalSegment[3]}};
        maths::AffineEmbedding<Scalar, 1u, Dimension> transform(transformed);
        buffer.resize(transform.bufferSize());

        DynamicArray<ParametricBoundarySegment> boundarySegments;
        partitionBoundaryCell(transform,
                              rBVH,
                              cells,
                              minTreeDepth,
                              maxTreeDepth,
                              boundarySegments);

        for (Ref<const ParametricBoundarySegment> rParametricSegment :
             boundarySegments) {
            std::array<Point, 2> segmentEndPoints;
            transform.evaluate({&rParametricSegment.segmentBegin, 1},
                               segmentEndPoints.front(),
                               buffer);
            transform.evaluate({&rParametricSegment.segmentEnd, 1},
                               segmentEndPoints.back(),
                               buffer);

            const Scalar segmentNorm = std::pow(segmentEndPoints.back()[0] -
                                                    segmentEndPoints.front()[0],
                                                static_cast<Scalar>(2)) +
                                       std::pow(segmentEndPoints.back()[1] -
                                                    segmentEndPoints.front()[1],
                                                static_cast<Scalar>(2));

            if (minSegmentNorm < segmentNorm) {
                const auto id = boundary.vertices().size();
                const std::array<Scalar, 2> state{
                    Scalar(rPhysicalSegment[4] *
                               (1.0 -
                                0.5 * (rParametricSegment.segmentBegin + 1.0)) +
                           rPhysicalSegment[5] *
                               (0.5 * (rParametricSegment.segmentBegin + 1.0))),
                    Scalar(rPhysicalSegment[4] *
                               (1.0 -
                                0.5 * (rParametricSegment.segmentEnd + 1.0)) +
                           rPhysicalSegment[5] *
                               (0.5 * (rParametricSegment.segmentEnd + 1.0)))};
                boundary.insert(BoundaryMesh::Vertex(id, {}));
                boundaryCells.emplace_back(
                    id,
                    cells[rParametricSegment.iCell].ansatzID(),
                    maths::AffineEmbedding<Scalar, 1u, Dimension>(
                        segmentEndPoints),
                    state,
                    cells[rParametricSegment.iCell]);
                rBoundarySegments.push_back({segmentEndPoints.front().front(),
                                             segmentEndPoints.front().back(),
                                             segmentEndPoints.back().front(),
                                             segmentEndPoints.back().back(),
                                             state.front(),
                                             state.back()});
            }
        } // for rParametricSegment in boundarySegments
    } // for iCorner in range(1, corners.size())

    // Generate quadrature points.
    CIE_BEGIN_EXCEPTION_TRACING
        GaussLegendreQuadrature<Scalar> quadrature(
            rConfiguration["integration"]["template"]["order"]
                .as<std::size_t>());
        DynamicArray<QuadraturePoint<1, Scalar>> points;
        points.reserve(quadrature.numberOfNodes());
        for (std::size_t iPoint = 0ul; iPoint < quadrature.numberOfNodes();
             ++iPoint) {
            points.emplace_back(quadrature.nodes()[iPoint],
                                quadrature.weights()[iPoint]);
        }
        boundary.data() = BoundaryMeshData(points, std::move(boundaryCells));
    CIE_END_EXCEPTION_TRACING

    return boundary;
}

DynamicArray<BoundarySegment> integrateBoundaryConstraints(
    Ref<Mesh> rMesh,
    std::span<const BoundarySegment> tesselatedBoundary,
    Ref<const Assembler> rAssembler,
    Ref<const BVH> rBVH,
    std::span<const Cell> cells,
    linalg::CSRView<Scalar, const int> lhs,
    Ref<DynamicArray<int>> rConstraintRowExtents,
    Ref<DynamicArray<int>> rConstraintColumnIndices,
    Ref<DynamicArray<Scalar>> rConstraintEntries,
    Ref<DynamicArray<Scalar>> rConstraintGaps,
    Ref<mp::ThreadPoolBase> rThreads,
    Ref<const cie::io::JSONObject> rConfiguration) {
    DynamicArray<BoundarySegment> boundarySegments;

    using LHSIntegrand = DirichletPenaltyLHSIntegrand<
        Ansatz,
        maths::AffineEmbedding<Scalar, 1u, Dimension>,
        Cell>;
    using RHSIntegrand = DirichletPenaltyRHSIntegrand<
        DirichletBoundary,
        Ansatz,
        maths::AffineEmbedding<Scalar, 1u, Dimension>,
        Cell>;

    CIE_BEGIN_EXCEPTION_TRACING
        auto logBlock = utils::LoggerSingleton::get().newBlock(
            "weak boundary condition imposition");

        // Load the boundary mesh.
        const auto boundaryMesh = generateBoundaryMesh(
            tesselatedBoundary, rBVH, cells, rConfiguration, boundarySegments);

        // Construct a new linear system containing only
        // contributions from constraints.
        std::vector<VertexID> constrainedCellIDs;
        {
            tsl::robin_set<VertexID> constrainedCellIDSet;
            for (Ref<const BoundaryCell> rBoundaryCell :
                 boundaryMesh.data().cells())
                constrainedCellIDSet.insert(
                    rBoundaryCell.getEmbeddingCell().id());
            constrainedCellIDs.insert(constrainedCellIDs.end(),
                                      constrainedCellIDSet.begin(),
                                      constrainedCellIDSet.end());
        }

        int rowCount, columnCount;
        rAssembler.makeCSRMatrix(rowCount,
                                 columnCount,
                                 rConstraintRowExtents,
                                 rConstraintColumnIndices,
                                 rConstraintEntries,
                                 constrainedCellIDs);

        // Extend the constraint system to match the unconstrained system's size.
        rConstraintRowExtents.resize(lhs.rowCount() + 1);
        std::fill(rConstraintRowExtents.begin() + rowCount,
                  rConstraintRowExtents.end(),
                  rConstraintRowExtents[rowCount]);
        rowCount = lhs.rowCount();
        columnCount = lhs.columnCount();

        linalg::CSRView<Scalar, int> constraintGradient(
            columnCount,
            rConstraintRowExtents,
            rConstraintColumnIndices,
            rConstraintEntries);
        rConstraintGaps.resize(rowCount);
        std::fill(constraintGradient.entries().begin(),
                  constraintGradient.entries().end(),
                  Scalar(0));
        std::fill(rConstraintGaps.begin(), rConstraintGaps.end(), Scalar(0));

        // Define callbacks for the integrand processors.
        const auto quadratureRuleFactory =
            [&boundaryMesh](Ref<const BoundaryCell> rBoundaryCell) {
                return boundaryMesh.data().makeQuadratureRule(rBoundaryCell);
            };

        const Scalar penaltyFactor =
            rConfiguration["penalty-factor"].as<double>();
        const auto lhsIntegrandFactory =
            [&rMesh, penaltyFactor](
                Ref<const BoundaryCell> rBoundaryCell) -> LHSIntegrand {
            return makeDirichletPenaltyLHSIntegrand(
                penaltyFactor,
                rMesh.ansatz(rBoundaryCell.ansatzID()),
                rBoundaryCell.makeSpatialTransform(),
                rBoundaryCell.getEmbeddingCell());
        };
        const auto rhsIntegrandFactory =
            [&rMesh, penaltyFactor](
                Ref<const BoundaryCell> rBoundaryCell) -> RHSIntegrand {
            return makeDirichletPenaltyRHSIntegrand(
                DirichletBoundary(rBoundaryCell.state()),
                penaltyFactor,
                rMesh.ansatz(rBoundaryCell.ansatzID()),
                rBoundaryCell.makeSpatialTransform(),
                rBoundaryCell.getEmbeddingCell());
        };

        // Boundary cell IDs are dense (0 .. N-1) and match the order of the
        // boundary cell container, so they can be looked up directly
        // instead of scanning the container for every cell.
        const auto& rBoundaryCells = boundaryMesh.data().cells();
        const auto boundaryCellByID =
            [&rBoundaryCells](VertexID cellID) -> Ref<const BoundaryCell> {
            const std::size_t index =
                static_cast<std::size_t>(VertexID::Value(cellID));
            CIE_CHECK(index < rBoundaryCells.size(),
                      std::format("boundary cell ID {} not found",
                                  VertexID::Value(cellID)))
            return rBoundaryCells[index];
        };
        const auto lhsIntegralSink = [&](std::span<const VertexID> cellIDs,
                                         std::span<const Scalar> results) {
            std::vector<std::size_t> resultOffsets(cellIDs.size() + 1ul, 0ul);
            std::vector<std::size_t> localSizes(cellIDs.size());
            for (std::size_t iCell = 0ul; iCell < cellIDs.size(); ++iCell) {
                const auto& rEmbeddingCell =
                    boundaryCellByID(cellIDs[iCell]).getEmbeddingCell();
                localSizes[iCell] =
                    rMesh.ansatz(rEmbeddingCell.ansatzID()).size();
                resultOffsets[iCell + 1] =
                    resultOffsets[iCell] +
                    localSizes[iCell] * localSizes[iCell];
            } // for iCell

            CIE_CHECK(
                resultOffsets.back() == results.size(),
                "Boundary integrand output does not match the local systems")

            for (std::size_t iCell = 0ul; iCell < cellIDs.size(); ++iCell) {
                const auto& rEmbeddingCell =
                    boundaryCellByID(cellIDs[iCell]).getEmbeddingCell();
                const std::size_t localSize = localSizes[iCell];
                const std::span<const Scalar> contribution(
                    results.data() + resultOffsets[iCell],
                    localSize * localSize);
                rAssembler.addContribution<tags::SMP, int>(
                    contribution,
                    rEmbeddingCell.id(),
                    constraintGradient.rowExtents(),
                    constraintGradient.columnIndices(),
                    constraintGradient.entries());
            }
        };
        const auto rhsIntegralSink = [&](std::span<const VertexID> cellIDs,
                                         std::span<const Scalar> results) {
            std::vector<std::size_t> resultOffsets(cellIDs.size() + 1ul, 0ul);
            std::vector<std::size_t> localSizes(cellIDs.size());
            for (std::size_t iCell = 0ul; iCell < cellIDs.size(); ++iCell) {
                const auto& rEmbeddingCell =
                    boundaryCellByID(cellIDs[iCell]).getEmbeddingCell();
                localSizes[iCell] =
                    rMesh.ansatz(rEmbeddingCell.ansatzID()).size();
                resultOffsets[iCell + 1] =
                    resultOffsets[iCell] + localSizes[iCell];
            } // for iCell

            CIE_CHECK(
                resultOffsets.back() == results.size(),
                "Boundary integrand output does not match the local systems")

            for (std::size_t iCell = 0ul; iCell < cellIDs.size(); ++iCell) {
                const auto& rEmbeddingCell =
                    boundaryCellByID(cellIDs[iCell]).getEmbeddingCell();
                const std::span<const Scalar> contribution(
                    results.data() + resultOffsets[iCell], localSizes[iCell]);
                rAssembler.addContribution<tags::SMP>(
                    contribution,
                    rEmbeddingCell.id(),
                    std::span<Scalar>(rConstraintGaps));
            }
        };

        // Integrate the matrix and vector contributions independently so each can
        // expose a single input-to-output hyperslab mapping.
        auto lhsExecutionProperties =
            IntegrandProcessor<1, LHSIntegrand>::Properties{
                .integrandBatchSize =
                    rConfiguration["lhs-integrand"]["batch-size"]
                        .as<std::size_t>(),
                .verbosity =
                    rConfiguration["lhs-integrand"]["verbosity"].as<int>()};
        auto rhsExecutionProperties =
            IntegrandProcessor<1, RHSIntegrand>::Properties{
                .integrandBatchSize =
                    rConfiguration["rhs-integrand"]["batch-size"]
                        .as<std::size_t>(),
                .verbosity =
                    rConfiguration["rhs-integrand"]["verbosity"].as<int>()};

        const auto applyMaxTileSizes =
            [](Ref<const cie::io::JSONObject> rProcessorConfiguration,
               auto& rProperties) {
                const auto maxTileSizes =
                    rProcessorConfiguration["max-tile-sizes"];
                if (!maxTileSizes.is<std::nullptr_t>()) {
                    for (std::size_t iDimension = 0ul;
                         iDimension < maxTileSizes.size();
                         ++iDimension) {
                        if (maxTileSizes[iDimension].is<std::nullptr_t>())
                            continue;
                        CIE_CHECK(iDimension < rProperties.maxTileSizes.size(),
                                  "Too many max-tile-sizes entries for the "
                                  "integrand context")
                        rProperties.maxTileSizes[iDimension] =
                            maxTileSizes[iDimension].as<std::size_t>();
                    }
                }
            };
        applyMaxTileSizes(rConfiguration["lhs-integrand"],
                          lhsExecutionProperties);
        applyMaxTileSizes(rConfiguration["rhs-integrand"],
                          rhsExecutionProperties);

        if (rThreads.size() == 1) {
            auto pLHSProcessor =
                std::make_unique<IntegrandProcessor<1, LHSIntegrand>>();
            auto pRHSProcessor =
                std::make_unique<IntegrandProcessor<1, RHSIntegrand>>();
            pLHSProcessor->process(
                std::span<const BoundaryCell>(rBoundaryCells),
                quadratureRuleFactory,
                lhsIntegrandFactory,
                lhsIntegralSink,
                lhsExecutionProperties);
            pRHSProcessor->process(
                std::span<const BoundaryCell>(rBoundaryCells),
                quadratureRuleFactory,
                rhsIntegrandFactory,
                rhsIntegralSink,
                rhsExecutionProperties);
        } else {
            auto pLHSProcessor =
                std::make_unique<ParallelIntegrandProcessor<1, LHSIntegrand>>(
                    rThreads);
            auto pRHSProcessor =
                std::make_unique<ParallelIntegrandProcessor<1, RHSIntegrand>>(
                    rThreads);
            pLHSProcessor->process(
                std::span<const BoundaryCell>(rBoundaryCells),
                quadratureRuleFactory,
                lhsIntegrandFactory,
                lhsIntegralSink,
                lhsExecutionProperties);
            pRHSProcessor->process(
                std::span<const BoundaryCell>(rBoundaryCells),
                quadratureRuleFactory,
                rhsIntegrandFactory,
                rhsIntegralSink,
                rhsExecutionProperties);
        }

        //            // Shrink the constraint system.
        //            {
        //                std::vector<int> swapConstraintRowExtents(1, 0);
        //                swapConstraintRowExtents.reserve(rConstraintColumnIndices.size());
        //                std::vector<Scalar> swapConstraintGaps;
        //                swapConstraintGaps.reserve(rConstraintGaps.size());
        //
        //                for (int iRow=0ul; iRow<lhs.rowCount(); ++iRow) {
        //                    const int rowSize = rConstraintRowExtents[iRow + 1] - rConstraintRowExtents[iRow];
        //                    if (rowSize) [[unlikely]] {
        //                        swapConstraintRowExtents.push_back(rConstraintRowExtents[iRow + 1]);
        //                        swapConstraintGaps.push_back(rConstraintGaps[iRow]);
        //                    }
        //                } // for iRow
        //
        //                rConstraintRowExtents = std::move(swapConstraintRowExtents);
        //                rConstraintGaps = std::move(swapConstraintGaps);
        //            }

        return boundarySegments;
    CIE_END_EXCEPTION_TRACING
}

BVH makeBoundingVolumeHierarchy(std::span<const Cell> cells) {
    auto logBlock = utils::LoggerSingleton::get().newBlock("make BVH");

    std::vector<BVH::Bounds> cellBounds;
    cellBounds.reserve(cells.size());
    for (const Cell& cell : cells) {
        const auto& box = cell.boundingBox();
        cellBounds.push_back(BVH::Bounds::fromBaseLengths(
            std::span<const Scalar, Dimension>(box.base().data(), Dimension),
            std::span<const Scalar, Dimension>(box.lengths().data(),
                                               Dimension)));
    }
    return BVH(cellBounds, 8);
}

} // namespace cie::fem
