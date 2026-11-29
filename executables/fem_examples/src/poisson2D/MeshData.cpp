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
    , _domainMap(domainMap.begin(), domainMap.end())
    , _cells()
    , _elements()
    , _referenceAnsatz(std::move(rAnsatzSpace))
    , _treeDepthRange() {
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

/// @details Checks whether a reference point is on the negative side
///          (opposite the normal) of a line segment defined by two points.
constexpr bool negativeSide(std::span<const Scalar, Dimension> reference,
                            std::span<const Scalar, Dimension> begin,
                            std::span<const Scalar, Dimension> end) noexcept {
    std::array<Scalar, Dimension> normal, relative;

    std::transform(reference.begin(),
                   reference.end(),
                   begin.begin(),
                   relative.begin(),
                   std::minus<Scalar>());

    if constexpr (Dimension == 2) {
        const std::array<Scalar, 2> diff{end[0] - begin[0], end[1] - begin[1]};
        normal[0] = diff[1];
        normal[1] = -diff[0];
    } else
        static_assert(Dimension == 2, "unsupported dimension");

    return std::inner_product(relative.begin(),
                              relative.end(),
                              normal.begin(),
                              static_cast<Scalar>(0)) < static_cast<Scalar>(0);
}

constexpr bool
isInTriangle(std::span<const Scalar, Dimension> reference,
             std::span<const Scalar, 3 * Dimension> triangle) noexcept {
    bool output = true;
    for (std::size_t iSegment = 0ul; iSegment < 3ul; ++iSegment) {
        std::array<Scalar, 2 * Dimension> segment;
        for (std::size_t iVertex = iSegment; iVertex < iSegment + 2; ++iVertex)
            std::copy_n(triangle.data() + (iVertex % 3) * Dimension,
                        Dimension,
                        segment.data() + (iVertex - iSegment) * Dimension);
        output =
            output &&
            negativeSide(reference,
                         std::span<const Scalar, Dimension>(
                             triangle.data() + iSegment * Dimension, Dimension),
                         std::span<const Scalar, Dimension>(
                             triangle.data() + ((iSegment + 1) % 3) * Dimension,
                             Dimension));
    }
    return output;
}

} // namespace impl

void MeshData::subdomain(std::span<const Scalar> points,
                         std::span<DomainData> subdomains) const {
    CIE_CHECK(Dimension * subdomains.size() == points.size(), "")
    CIE_BEGIN_EXCEPTION_TRACING
    for (std::size_t iPoint = 0ul; iPoint < subdomains.size(); ++iPoint) {
        const std::span<const Scalar, Dimension> reference(
            points.data() + iPoint * Dimension, Dimension);
        std::optional<DomainData> maybeDomain;

        for (const auto& [rDomain, rTriangles] : _domainTriangles) {
            const std::size_t triangleCount = rTriangles.size() / 3 / Dimension;
            for (std::size_t iTriangle = 0ul; iTriangle < triangleCount;
                 ++iTriangle) {
                const std::span<const Scalar, 3 * Dimension> triangle(
                    rTriangles.data() + iTriangle * 3 * Dimension,
                    3 * Dimension);
                if (impl::isInTriangle(reference, triangle)) {
                    maybeDomain = rDomain;
                    break;
                }
            } // for iTriangle in triangleCount
            if (maybeDomain.has_value())
                break;
        } // for rDomain, rTriangles in _domainTriangles

        subdomains[iPoint] = maybeDomain.has_value()
                                 ? maybeDomain.value()
                                 : static_cast<DomainData>(0);
    } // for iPoint in range(subdomains.size())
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
    _degree = degree;
    this->rebuildDiscretization();
}

void MeshData::rebuildDiscretization() {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")

    const Size cellCount = _tree->cellCount();
    _degrees.assign(cellCount, _degree);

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

    this->buildElementsAndCells();
}

void MeshData::buildElementsAndCells() {
    CIE_CHECK(_space.has_value(), "The DoF assignment has not been built yet")

    Factory factory(_space.value(), _referenceAnsatz, _baseCorners);
    _elements = factory.makeElements();

    _cells.clear();
    _cells.reserve(_elements.size());

    _cellOrdinal.assign(_tree->cellCount(), std::numeric_limits<Size>::max());

    for (Size iElement = 0ul; iElement < _elements.size(); ++iElement) {
        const auto& rElement = _elements[iElement];
        _cells.emplace_back(
            VertexID(rElement.cell()),
            AnsatzID(iElement),
            Scalar(1),
            OrientedAxes<Dimension>(),
            SpatialTransform(rElement.spatialTransform()),
            rElement.activeContext(),
            rElement.dofs(),
            rElement.orders());
        _cellOrdinal[rElement.cell()] = iElement;
    } // for iElement
}

void MeshData::refineLeaves(Ref<const std::function<bool(Size)>> rPredicate,
                            unsigned maxLevel) {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")

    bool changed = true;
    while (changed) {
        changed = false;
        std::vector<Size> toSplit;
        _tree->forEachLeaf([&] (Size cell) {
            if (_tree->getLevel(cell) < maxLevel && rPredicate(cell))
                toSplit.push_back(cell);
        });

        for (const Size cell : toSplit) {
            _tree->split(cell);
            changed = true;
        }
    } // while changed

    this->rebuildDiscretization();
}

void MeshData::derefineLeaves(
    Ref<const std::function<bool(Size)>> rPredicate) {
    CIE_CHECK(_tree != nullptr, "The mesh has no refinement tree")

    std::vector<Size> toDerefine;
    _tree->forEachCell([&] (Size cell) {
        if (!_tree->isLeaf(cell) && rPredicate(cell))
            toDerefine.push_back(cell);
    });

    for (const Size cell : toDerefine) {
        if (!_tree->isValid(cell) || _tree->isLeaf(cell))
            continue;
        _tree->derefine(cell);
    }

    if (!toDerefine.empty()) {
        _tree->renumber();
        this->rebuildDiscretization();
    }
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

std::size_t MeshData::ansatzCount() const noexcept {
    return _elements.size();
}

Ref<const Ansatz> MeshData::ansatz(std::size_t iAnsatz) const {
    CIE_OUT_OF_RANGE_CHECK(iAnsatz < _elements.size())
    return _elements[iAnsatz].ansatz();
}

Ref<const typename Ansatz::Derivative>
MeshData::ansatzDerivative(std::size_t iAnsatz) const {
    CIE_OUT_OF_RANGE_CHECK(iAnsatz < _elements.size())
    return _elements[iAnsatz].derivative();
}

Ref<const MeshData::Element> MeshData::element(std::size_t iElement) const {
    CIE_OUT_OF_RANGE_CHECK(iElement < _elements.size())
    return _elements[iElement];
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
