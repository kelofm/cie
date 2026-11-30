// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- GEO Includes ---
#include "packages/partitioning/inc/StaticBVH.hpp"

// --- STL Includes ---
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace cie::geo {

CIE_TEST_CASE("StaticBVH point and box queries", "[partitioning]") {
    CIE_TEST_CASE_INIT("StaticBVH point and box queries")

    using Index = StaticBVH<double, 2, std::size_t>;
    std::vector<Index::Bounds> bounds;
    constexpr std::size_t cellsPerAxis = 32;
    bounds.reserve(cellsPerAxis * cellsPerAxis);
    for (std::size_t y = 0; y < cellsPerAxis; ++y) {
        for (std::size_t x = 0; x < cellsPerAxis; ++x) {
            Index::Bounds box;
            box.lower = {2.0 * x, 2.0 * y};
            box.upper = {2.0 * x + 1.0, 2.0 * y + 1.0};
            bounds.push_back(box);
        }
    }

    const Index index(bounds, 4);
    const std::array<double, 2> point{20.5, 14.5};
    std::vector<std::size_t> pointCandidates;
    const auto pointStats = index.visitPointCandidates(
        point, [&pointCandidates](std::size_t primitiveID) {
            pointCandidates.push_back(primitiveID);
            return true;
        });

    CIE_TEST_CHECK(pointCandidates.size() == 1);
    CIE_TEST_CHECK(pointStats.candidateCount == 1);
    CIE_TEST_CHECK(pointStats.visitedNodes < index.nodeCount());

    const std::array<double, 2> boundaryPoint{20.0, 14.0};
    std::size_t boundaryCandidateCount = 0;
    const auto boundaryStats = index.visitPointCandidates(
        boundaryPoint, [&boundaryCandidateCount](std::size_t) {
            ++boundaryCandidateCount;
            return true;
        });
    CIE_TEST_CHECK(boundaryCandidateCount > 0);
    CIE_TEST_CHECK(boundaryStats.candidateCount == boundaryCandidateCount);

    Index::Bounds query;
    query.lower = {20.5, 14.5};
    query.upper = {21.5, 15.5};
    std::vector<std::size_t> boxCandidates;
    const auto boxStats = index.visitBoxCandidates(
        query, [&boxCandidates](std::size_t primitiveID) {
            boxCandidates.push_back(primitiveID);
            return true;
        });
    CIE_TEST_CHECK(boxCandidates.size() == 1);
    CIE_TEST_CHECK(boxStats.candidateCount == 1);

    const std::array<double, 4> pointBatch{20.5, 14.5, 40.5, 30.5};
    std::vector<std::pair<std::size_t, std::size_t>> batchCandidates;
    const auto batchStats = index.visitPointBatch(
        pointBatch,
        [&batchCandidates](std::size_t pointIndex, std::size_t primitiveID) {
            batchCandidates.emplace_back(pointIndex, primitiveID);
            return true;
        });
    CIE_TEST_CHECK(batchStats.candidateCount == 2);
    CIE_TEST_CHECK(batchCandidates.size() == 2);
    CIE_TEST_CHECK(batchCandidates[0].first == 0);
    CIE_TEST_CHECK(batchCandidates[1].first == 1);

    std::array<Index::Bounds, 2> overlappingBounds{bounds[0], bounds[0]};
    const Index overlappingIndex(overlappingBounds, 1);
    const std::array<double, 2> overlapPoint{0.5, 0.5};
    const auto selected = overlappingIndex.findPoint(
        overlapPoint, [](std::size_t) { return true; });
    CIE_TEST_CHECK(selected.has_value());
    CIE_TEST_CHECK(selected.value() == 0);

    const Index emptyIndex;
    CIE_TEST_CHECK(emptyIndex.primitiveCount() == 0);
    CIE_TEST_CHECK(emptyIndex.nodeCount() == 0);
    CIE_TEST_CHECK(
        emptyIndex.visitPointCandidates(point, [](std::size_t) { return true; })
            .candidateCount == 0);
}

} // namespace cie::geo
