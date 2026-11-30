// --- Internal Includes ---
#include "poisson2D/MeshData.hpp"

// --- FEM Includes ---
#include "packages/numeric/inc/GaussLegendreQuadrature.hpp"
#include "packages/numeric/inc/QuadraturePointFactory.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <format>
#include <limits>

namespace cie::fem {

MeshData::MeshData()
    : _quadraturePointSet() {}

MeshData::MeshData(
    RightRef<Ansatz> rAnsatzSpace,
    RightRef<std::vector<std::pair<DomainData, std::vector<Scalar>>>>
        rDomainTriangles,
    std::span<const std::pair<DomainData, Scalar>> domainMap,
    Ref<const cie::io::JSONObject> rConfiguration)
    : _quadraturePointSet()
    , _domainTriangles(std::move(rDomainTriangles))
    , _domainTrianglePrimitives()
    , _domainTriangleIndex()
    , _domainMap(domainMap.begin(), domainMap.end())
    , _cells()
    , _ansatzes()
    , _referenceAnsatz(std::move(rAnsatzSpace))
    , _treeDepthRange() {
    std::vector<DomainTriangleIndex::Bounds> triangleBounds;
    for (std::size_t iDomain = 0; iDomain < _domainTriangles.size();
         ++iDomain) {
        const auto& [domain, coordinates] = _domainTriangles[iDomain];
        CIE_CHECK(
            coordinates.size() % (3 * Dimension) == 0,
            "Tessellated domain coordinates must contain complete triangles")
        const std::size_t triangleCount = coordinates.size() / (3 * Dimension);
        for (std::size_t iTriangle = 0; iTriangle < triangleCount;
             ++iTriangle) {
            DomainTriangle primitive{
                .vertices = {}, .domain = domain, .priority = iDomain};
            std::copy_n(coordinates.data() + iTriangle * 3 * Dimension,
                        3 * Dimension,
                        primitive.vertices.data());

            DomainTriangleIndex::Bounds bounds;
            for (unsigned axis = 0; axis < Dimension; ++axis) {
                bounds.lower[axis] = primitive.vertices[axis];
                bounds.upper[axis] = primitive.vertices[axis];
                for (unsigned vertex = 1; vertex < 3; ++vertex) {
                    const Scalar coordinate =
                        primitive.vertices[vertex * Dimension + axis];
                    bounds.lower[axis] =
                        std::min(bounds.lower[axis], coordinate);
                    bounds.upper[axis] =
                        std::max(bounds.upper[axis], coordinate);
                }
            }
            _domainTrianglePrimitives.push_back(primitive);
            triangleBounds.push_back(bounds);
        }
    }
    _domainTriangleIndex.build(triangleBounds);

    // Cache quadrature points.
    // Generate 1D quadrature points.
    DynamicArray<QuadraturePoint<1, Scalar, Scalar>> basePoints;
    OuterProductQuadraturePointFactory<Dimension, Scalar, Scalar> generator;

    CIE_BEGIN_EXCEPTION_TRACING
    const std::size_t integrationOrder =
        rConfiguration["integration"]["template"]["order"].as<std::size_t>();
    _treeDepthRange.front() =
        rConfiguration["integration"]["min-tree-depth"].as<std::size_t>();
    _treeDepthRange.back() =
        rConfiguration["integration"]["max-tree-depth"].as<std::size_t>();

    GaussLegendreQuadrature<Scalar> quadrature(integrationOrder);
    basePoints.reserve(quadrature.numberOfNodes());
    for (std::size_t iNode = 0ul; iNode < quadrature.numberOfNodes(); ++iNode) {
        basePoints.emplace_back(quadrature.nodes()[iNode],
                                quadrature.weights()[iNode]);
    }
    generator = OuterProductQuadraturePointFactory<Dimension, Scalar, Scalar>(
        basePoints);
    CIE_END_EXCEPTION_TRACING

    // Generate nD quadrature points.
    constexpr std::size_t initialSize = 0x10;
    constexpr Scalar growFactor = 2.0;
    std::size_t pointCount = 0ul;
    _quadraturePointSet.resize(initialSize);

    while (true) {
        // Extend the container if necessary.
        if (!(pointCount < _quadraturePointSet.size())) {
            _quadraturePointSet.resize(growFactor * _quadraturePointSet.size());
        }

        std::span<QuadraturePoint<Dimension, Scalar, Scalar>> targetSpan(
            _quadraturePointSet.data() + pointCount,
            _quadraturePointSet.data() + _quadraturePointSet.size());

        // Request a new batch of quadrature points.
        const unsigned newPointCount = generator(targetSpan);
        pointCount += newPointCount;

        if (!newPointCount)
            break;
    }

    _quadraturePointSet.resize(pointCount);
    _quadraturePointSet.shrink_to_fit();
}

KDTreeQuadraturePointFactory<Dimension, Scalar, Cell, Scalar>
MeshData::makeQuadratureRule(Ref<const Cell> rCell) const {
    return KDTreeQuadraturePointFactory<Dimension, Scalar, Cell, Scalar>(
        *this,
        rCell,
        std::span<const QuadraturePoint<Dimension, Scalar, Scalar>>(
            _quadraturePointSet.data(), _quadraturePointSet.size()),
        _treeDepthRange);
}

namespace impl {

constexpr Scalar orientation(std::span<const Scalar, Dimension> a,
                             std::span<const Scalar, Dimension> b,
                             std::span<const Scalar, Dimension> p) noexcept {
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
}

constexpr bool
isInTriangle(std::span<const Scalar, Dimension> point,
             std::span<const Scalar, 3 * Dimension> triangle) noexcept {
    const std::span<const Scalar, Dimension> a(triangle.data(), Dimension);
    const std::span<const Scalar, Dimension> b(triangle.data() + Dimension,
                                               Dimension);
    const std::span<const Scalar, Dimension> c(triangle.data() + 2 * Dimension,
                                               Dimension);
    const Scalar abx = b[0] - a[0];
    const Scalar aby = b[1] - a[1];
    const Scalar bcx = c[0] - b[0];
    const Scalar bcy = c[1] - b[1];
    const Scalar cax = a[0] - c[0];
    const Scalar cay = a[1] - c[1];
    const Scalar edgeScale = std::max(
        {abx * abx + aby * aby, bcx * bcx + bcy * bcy, cax * cax + cay * cay});
    if (edgeScale == 0)
        return false;

    const Scalar tolerance =
        32 * std::numeric_limits<Scalar>::epsilon() * edgeScale;
    if (std::abs(orientation(a, b, c)) <= tolerance)
        return false;

    const Scalar sideA = orientation(a, b, point);
    const Scalar sideB = orientation(b, c, point);
    const Scalar sideC = orientation(c, a, point);
    const bool hasNegative =
        sideA < -tolerance || sideB < -tolerance || sideC < -tolerance;
    const bool hasPositive =
        sideA > tolerance || sideB > tolerance || sideC > tolerance;
    return !(hasNegative && hasPositive);
}

} // namespace impl

void MeshData::subdomain(std::span<const Scalar> points,
                         std::span<DomainData> subdomains) const {
    CIE_CHECK(Dimension * subdomains.size() == points.size(), "")
    CIE_BEGIN_EXCEPTION_TRACING
    std::vector<std::size_t> selectedPriority(
        subdomains.size(), std::numeric_limits<std::size_t>::max());
    std::fill(subdomains.begin(), subdomains.end(), DomainData(0));
    [[maybe_unused]] const auto queryStatistics =
        _domainTriangleIndex.visitPointBatch(
            points,
            [this, points, &selectedPriority, subdomains](
                std::size_t iPoint, std::size_t triangleIndex) {
                const DomainTriangle& triangle =
                    _domainTrianglePrimitives[triangleIndex];
                if (triangle.priority >= selectedPriority[iPoint])
                    return true;

                const std::span<const Scalar, Dimension> point(
                    points.data() + iPoint * Dimension, Dimension);
                if (!impl::isInTriangle(point, triangle.vertices))
                    return true;

                selectedPriority[iPoint] = triangle.priority;
                subdomains[iPoint] = triangle.domain;
                if (triangle.priority == 0)
                    return false;
                return true;
            });
    CIE_END_EXCEPTION_TRACING
}

std::span<const std::pair<MeshData::DomainData, Scalar>>
MeshData::domainMap() const noexcept {
    return _domainMap;
}

void MeshData::setBaseCorners(std::vector<Corners> baseCorners) {
    _baseCorners = std::move(baseCorners);
}

void MeshData::buildSpace(Tree tree, unsigned degree) {
    _tree = std::make_unique<Tree>(std::move(tree));
    _tree->forEachCell(
        [this, degree](Size cell) { _tree->setDegree(cell, degree); });
}

void MeshData::refineToMinimumDepth(unsigned minDepth) {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")

    while (true) {
        std::vector<Size> toSplit;
        _tree->forEachLeaf([&](Size cell) {
            if (_tree->getLevel(cell) < minDepth)
                toSplit.push_back(cell);
        });
        if (toSplit.empty())
            break;
        for (const Size cell : toSplit)
            _tree->split(cell);
    }
}

void MeshData::rebuildDiscretization() {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")

    const Size cellCount = _tree->cellCount();
    const Size capacity = Space::requiredStorageSize(*_tree);
    _masks.resize(cellCount);
    _locations.resize(cellCount);
    _maskStorage.assign(cellCount * capacity, std::uint8_t(0));
    _locationStorage.assign(cellCount * capacity, Space::invalidIndex);
    _dofOrderStorage.assign(cellCount * capacity, std::uint8_t(0));

    _space.reset();
    _space.emplace(*_tree,
                   _masks,
                   _locations,
                   _maskStorage,
                   _locationStorage,
                   _dofOrderStorage);

    this->buildElementsAndCells();
}

void MeshData::buildElementsAndCells() {
    CIE_CHECK(_space.has_value(), "The DoF assignment has not been built yet")

    Factory factory(_space.value(), _referenceAnsatz, _baseCorners);
    auto output = factory.makeCells();
    _ansatzes = std::move(output.ansatzes);

    _cells.clear();
    _cells = std::move(output.cells);

    _cellOrdinal.assign(_tree->cellCount(), std::numeric_limits<Size>::max());

    for (Size iCell = 0ul; iCell < _cells.size(); ++iCell) {
        auto& rCell = _cells[iCell];
        rCell.data() = Scalar(1);
        _cellOrdinal[rCell.treeCell()] = iCell;
    } // for iCell
}

MeshData::Tree& MeshData::tree() {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")
    return *_tree;
}

const MeshData::Tree& MeshData::tree() const {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")
    return *_tree;
}

const MeshData::Space& MeshData::space() const {
    CIE_CHECK(_space.has_value(),
              "The mesh DoF assignment has not been built yet")
    return _space.value();
}

MeshData::Space& MeshData::space() {
    CIE_CHECK(_space.has_value(),
              "The mesh DoF assignment has not been built yet")
    return _space.value();
}

std::span<const std::uint8_t> MeshData::dofOrders() const {
    return this->space().dofOrders();
}

std::size_t MeshData::ansatzCount() const noexcept { return _ansatzes.size(); }

Ref<const Ansatz> MeshData::ansatz(std::size_t iAnsatz) const {
    CIE_OUT_OF_RANGE_CHECK(iAnsatz < _ansatzes.size())
    return _ansatzes[iAnsatz];
}

Ref<const Cell> MeshData::cell(Size treeCell) const {
    CIE_OUT_OF_RANGE_CHECK(treeCell < _cellOrdinal.size())
    const Size iCell = _cellOrdinal[treeCell];
    CIE_CHECK(iCell != std::numeric_limits<Size>::max(),
              std::format("tree cell {} is not an element", treeCell))
    return _cells[iCell];
}

Ref<const Cell> MeshData::cell(VertexID treeCell) const {
    return this->cell(static_cast<Size>(VertexID::Value(treeCell)));
}

} // namespace cie::fem
