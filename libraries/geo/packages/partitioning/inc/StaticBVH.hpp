#pragma once

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/basic_concepts.hpp"
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <vector>

namespace cie::geo {

/// @brief Immutable binary BVH over axis-aligned primitive bounds.
/// @details Primitive IDs refer to the order of the bounds passed to build.
///          The index owns its node and ID storage, but not the primitives.
template <concepts::Numeric TCoordinate,
          unsigned Dimension,
          concepts::UnsignedInteger TObjectIndex = std::size_t>
class StaticBVH {
    public:
    using Point = std::array<TCoordinate, Dimension>;

    struct Bounds {
        Point lower{};
        Point upper{};

        [[nodiscard]] static Bounds fromBaseLengths(
            std::span<const TCoordinate, Dimension> base,
            std::span<const TCoordinate, Dimension> lengths) noexcept {
            Bounds bounds;
            for (unsigned axis = 0; axis < Dimension; ++axis) {
                bounds.lower[axis] = base[axis];
                bounds.upper[axis] = base[axis] + lengths[axis];
            }
            return bounds;
        }
    };

    struct QueryStatistics {
        std::size_t visitedNodes = 0;
        std::size_t candidateCount = 0;
    };

    StaticBVH() = default;

    explicit StaticBVH(std::span<const Bounds> primitiveBounds,
                       std::size_t leafCapacity = 8) {
        this->build(primitiveBounds, leafCapacity);
    }

    void build(std::span<const Bounds> primitiveBounds,
               std::size_t leafCapacity = 8) {
        CIE_CHECK(leafCapacity > 0, "BVH leaf capacity must be positive")
        CIE_CHECK(primitiveBounds.size() <=
                      std::numeric_limits<TObjectIndex>::max(),
                  "BVH primitive count exceeds the selected index type")

        _nodes.clear();
        _primitiveIDs.resize(primitiveBounds.size());
        std::iota(_primitiveIDs.begin(), _primitiveIDs.end(), TObjectIndex(0));
        _primitiveBounds.assign(primitiveBounds.begin(), primitiveBounds.end());
        _leafCapacity = leafCapacity;
        if (!_primitiveIDs.empty())
            this->buildNode(0, _primitiveIDs.size());
    }

    [[nodiscard]] std::size_t primitiveCount() const noexcept {
        return _primitiveIDs.size();
    }

    [[nodiscard]] std::size_t nodeCount() const noexcept {
        return _nodes.size();
    }

    [[nodiscard]] std::size_t leafCapacity() const noexcept {
        return _leafCapacity;
    }

    /// @brief Return the lowest-ID primitive passing the exact predicate.
    template <class TPredicate>
    [[nodiscard]] std::optional<TObjectIndex>
    findPoint(std::span<const TCoordinate, Dimension> point,
              TPredicate&& rExactPredicate) const {
        std::optional<TObjectIndex> result;
        [[maybe_unused]] const QueryStatistics statistics =
            this->visitPointCandidates(
                point, [&result, &rExactPredicate](TObjectIndex primitiveID) {
                    if (!rExactPredicate(primitiveID))
                        return true;
                    if (!result || primitiveID < *result)
                        result = primitiveID;
                    return true;
                });
        return result;
    }

    /// @brief Visit primitive bounds containing a point, inclusively.
    /// @details Return false from the visitor to stop this query early.
    template <class TVisitor>
    [[nodiscard]] QueryStatistics
    visitPointCandidates(std::span<const TCoordinate, Dimension> point,
                         TVisitor&& rVisitor) const {
        QueryStatistics statistics;
        if (_nodes.empty())
            return statistics;

        const auto visit = [this, point, &rVisitor, &statistics](
                               auto&& rVisit, std::size_t nodeIndex) -> bool {
            const Node& rNode = _nodes[nodeIndex];
            ++statistics.visitedNodes;
            if (!contains(rNode.bounds, point))
                return true;

            if (rNode.isLeaf()) {
                for (std::size_t iID = rNode.first;
                     iID < rNode.first + rNode.count;
                     ++iID) {
                    const TObjectIndex primitiveID = _primitiveIDs[iID];
                    if (!contains(_primitiveBounds[primitiveID], point))
                        continue;
                    ++statistics.candidateCount;
                    if (!rVisitor(primitiveID))
                        return false;
                }
                return true;
            }

            return rVisit(rVisit, rNode.left) && rVisit(rVisit, rNode.right);
        };
        visit(visit, 0);
        return statistics;
    }

    /// @brief Visit primitive bounds intersecting a query box, inclusively.
    /// @details Return false from the visitor to stop this query early.
    template <class TVisitor>
    [[nodiscard]] QueryStatistics
    visitBoxCandidates(const Bounds& query, TVisitor&& rVisitor) const {
        QueryStatistics statistics;
        if (_nodes.empty())
            return statistics;

        const auto visit = [this, &query, &rVisitor, &statistics](
                               auto&& rVisit, std::size_t nodeIndex) -> bool {
            const Node& rNode = _nodes[nodeIndex];
            ++statistics.visitedNodes;
            if (!intersects(rNode.bounds, query))
                return true;

            if (rNode.isLeaf()) {
                for (std::size_t iID = rNode.first;
                     iID < rNode.first + rNode.count;
                     ++iID) {
                    const TObjectIndex primitiveID = _primitiveIDs[iID];
                    if (!intersects(_primitiveBounds[primitiveID], query))
                        continue;
                    ++statistics.candidateCount;
                    if (!rVisitor(primitiveID))
                        return false;
                }
                return true;
            }

            return rVisit(rVisit, rNode.left) && rVisit(rVisit, rNode.right);
        };
        visit(visit, 0);
        return statistics;
    }

    /// @brief Query a packed sequence of points in point-major order.
    /// @details Returning false from the visitor stops the current point query;
    ///          the next point in the batch is still processed.
    template <class TVisitor>
    [[nodiscard]] QueryStatistics
    visitPointBatch(std::span<const TCoordinate> points,
                    TVisitor&& rVisitor) const {
        CIE_CHECK(points.size() % Dimension == 0,
                  "Point batch size must be divisible by the BVH dimension")
        QueryStatistics total;
        const std::size_t pointCount = points.size() / Dimension;
        for (std::size_t iPoint = 0; iPoint < pointCount; ++iPoint) {
            const std::span<const TCoordinate, Dimension> point(
                points.data() + iPoint * Dimension, Dimension);
            const QueryStatistics statistics = this->visitPointCandidates(
                point, [&rVisitor, iPoint](TObjectIndex primitiveID) {
                    return rVisitor(iPoint, primitiveID);
                });
            total.visitedNodes += statistics.visitedNodes;
            total.candidateCount += statistics.candidateCount;
        }
        return total;
    }

    private:
    struct Node {
        Bounds bounds;
        std::size_t first = 0;
        std::size_t count = 0;
        std::size_t left = 0;
        std::size_t right = 0;

        [[nodiscard]] bool isLeaf() const noexcept { return count != 0; }
    };

    static bool
    contains(const Bounds& bounds,
             std::span<const TCoordinate, Dimension> point) noexcept {
        for (unsigned axis = 0; axis < Dimension; ++axis)
            if (point[axis] < bounds.lower[axis] ||
                bounds.upper[axis] < point[axis])
                return false;
        return true;
    }

    static bool intersects(const Bounds& left, const Bounds& right) noexcept {
        for (unsigned axis = 0; axis < Dimension; ++axis)
            if (left.upper[axis] < right.lower[axis] ||
                right.upper[axis] < left.lower[axis])
                return false;
        return true;
    }

    std::size_t buildNode(std::size_t begin, std::size_t end) {
        const std::size_t nodeIndex = _nodes.size();
        _nodes.emplace_back();

        Node node;
        node.bounds = _primitiveBounds[_primitiveIDs[begin]];
        Point centroidLower{};
        Point centroidUpper{};
        for (unsigned axis = 0; axis < Dimension; ++axis) {
            const TCoordinate centroid = midpoint(node.bounds, axis);
            centroidLower[axis] = centroid;
            centroidUpper[axis] = centroid;
        }

        for (std::size_t iID = begin + 1; iID < end; ++iID) {
            const Bounds& bounds = _primitiveBounds[_primitiveIDs[iID]];
            include(node.bounds, bounds);
            for (unsigned axis = 0; axis < Dimension; ++axis) {
                const TCoordinate centroid = midpoint(bounds, axis);
                centroidLower[axis] = std::min(centroidLower[axis], centroid);
                centroidUpper[axis] = std::max(centroidUpper[axis], centroid);
            }
        }

        const std::size_t count = end - begin;
        unsigned splitAxis = 0;
        for (unsigned axis = 1; axis < Dimension; ++axis)
            if (centroidUpper[splitAxis] - centroidLower[splitAxis] <
                centroidUpper[axis] - centroidLower[axis])
                splitAxis = axis;

        const TCoordinate centroidExtent =
            centroidUpper[splitAxis] - centroidLower[splitAxis];
        if (count <= _leafCapacity || centroidExtent == TCoordinate(0)) {
            node.first = begin;
            node.count = count;
            _nodes[nodeIndex] = node;
            return nodeIndex;
        }

        const std::size_t middle = begin + count / 2;
        std::nth_element(
            _primitiveIDs.begin() + begin,
            _primitiveIDs.begin() + middle,
            _primitiveIDs.begin() + end,
            [this, splitAxis](TObjectIndex left, TObjectIndex right) {
                return midpoint(_primitiveBounds[left], splitAxis) <
                       midpoint(_primitiveBounds[right], splitAxis);
            });

        node.left = this->buildNode(begin, middle);
        node.right = this->buildNode(middle, end);
        _nodes[nodeIndex] = node;
        return nodeIndex;
    }

    static TCoordinate midpoint(const Bounds& bounds, unsigned axis) noexcept {
        return bounds.lower[axis] +
               (bounds.upper[axis] - bounds.lower[axis]) / TCoordinate(2);
    }

    static void include(Bounds& target, const Bounds& source) noexcept {
        for (unsigned axis = 0; axis < Dimension; ++axis) {
            target.lower[axis] =
                std::min(target.lower[axis], source.lower[axis]);
            target.upper[axis] =
                std::max(target.upper[axis], source.upper[axis]);
        }
    }

    std::vector<Node> _nodes;
    std::vector<TObjectIndex> _primitiveIDs;
    std::vector<Bounds> _primitiveBounds;
    std::size_t _leafCapacity = 8;
};

} // namespace cie::geo
