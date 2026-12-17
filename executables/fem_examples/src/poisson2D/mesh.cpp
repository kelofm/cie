// --- Internal Includes ---
#include "poisson2D/mesh.hpp"
#include "poisson2D/definitions.hpp"
#include "poisson2D/mesh.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/LegendrePolynomial.hpp"
#include "packages/maths/inc/scaleBasis.hpp"
#include "packages/maths/inc/LagrangePolynomial.hpp"
#include "packages/numeric/inc/GaussLegendreQuadrature.hpp"
#include "packages/numeric/inc/QuadraturePointFactory.hpp"

// --- Utility Includes ---
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/io/inc/json.hpp"
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <numbers>
#include <format>
#include <limits>

namespace cie::fem {

Mesh::Mesh()
    : _quadraturePointSet() {}

Mesh::Mesh(RightRef<Ansatz> rAnsatzSpace,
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
            rConfiguration["integration"]["template"]["order"]
                .as<std::size_t>();
        _treeDepthRange.front() =
            rConfiguration["integration"]["min-tree-depth"].as<std::size_t>();
        _treeDepthRange.back() =
            rConfiguration["integration"]["max-tree-depth"].as<std::size_t>();

        GaussLegendreQuadrature<Scalar> quadrature(integrationOrder);
        basePoints.reserve(quadrature.numberOfNodes());
        for (std::size_t iNode = 0ul; iNode < quadrature.numberOfNodes();
             ++iNode) {
            basePoints.emplace_back(quadrature.nodes()[iNode],
                                    quadrature.weights()[iNode]);
        }
        generator =
            OuterProductQuadraturePointFactory<Dimension, Scalar, Scalar>(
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
Mesh::makeQuadratureRule(Ref<const Cell> rCell) const {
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

void Mesh::subdomain(std::span<const Scalar> points,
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

std::span<const std::pair<Mesh::DomainData, Scalar>>
Mesh::domainMap() const noexcept {
    return _domainMap;
}

void Mesh::setBaseCorners(std::vector<Corners> baseCorners) {
    _baseCorners = std::move(baseCorners);
}

void Mesh::buildSpace(Forest forest, unsigned degree) {
    _forest = std::make_unique<Forest>(std::move(forest));
    _forest->forEachCell(
        [this, degree](Size cell) { _forest->setDegree(cell, degree); });
}

void Mesh::refineToMinimumDepth(unsigned minDepth) {
    CIE_CHECK(_forest != nullptr, "The mesh has no refinement forest")

    while (true) {
        std::vector<Size> toSplit;
        _forest->forEachLeaf([&](Size cell) {
            if (_forest->getLevel(cell) < minDepth)
                toSplit.push_back(cell);
        });
        if (toSplit.empty())
            break;
        for (const Size cell : toSplit)
            _forest->split(cell);
    }
}

void Mesh::rebuildDiscretization() {
    CIE_CHECK(_forest != nullptr, "The mesh has no refinement forest")

    const Size cellCount = _forest->cellCount();
    const Size capacity = Space::requiredStorageSize(*_forest);
    _masks.resize(cellCount);
    _locations.resize(cellCount);
    _maskStorage.assign(cellCount * capacity, std::uint8_t(0));
    _locationStorage.assign(cellCount * capacity, Space::invalidIndex);
    _dofOrderStorage.assign(cellCount * capacity, std::uint8_t(0));

    _space.reset();
    _space.emplace(*_forest,
                   _masks,
                   _locations,
                   _maskStorage,
                   _locationStorage,
                   _dofOrderStorage);

    this->buildElementsAndCells();
}

void Mesh::buildElementsAndCells() {
    CIE_CHECK(_space.has_value(), "The DoF assignment has not been built yet")

    Factory factory(_space.value(), _referenceAnsatz, _baseCorners);
    auto output = factory.makeCells();
    _ansatzes = std::move(output.ansatzes);

    _cells.clear();
    _cells = std::move(output.cells);

    _cellOrdinal.assign(_forest->cellCount(), std::numeric_limits<Size>::max());

    for (Size iCell = 0ul; iCell < _cells.size(); ++iCell) {
        auto& rCell = _cells[iCell];
        rCell.data() = Scalar(1);
        _cellOrdinal[rCell.treeCell()] = iCell;
    } // for iCell
}

Mesh::Forest& Mesh::forest() {
    CIE_CHECK(_forest != nullptr, "The mesh has no refinement forest")
    return *_forest;
}

const Mesh::Forest& Mesh::forest() const {
    CIE_CHECK(_forest != nullptr, "The mesh has no refinement forest")
    return *_forest;
}

const Mesh::Space& Mesh::space() const {
    CIE_CHECK(_space.has_value(),
              "The mesh DoF assignment has not been built yet")
    return _space.value();
}

Mesh::Space& Mesh::space() {
    CIE_CHECK(_space.has_value(),
              "The mesh DoF assignment has not been built yet")
    return _space.value();
}

std::span<const std::uint8_t> Mesh::dofOrders() const {
    return this->space().dofOrders();
}

std::size_t Mesh::ansatzCount() const noexcept { return _ansatzes.size(); }

Ref<const Ansatz> Mesh::ansatz(std::size_t iAnsatz) const {
    CIE_OUT_OF_RANGE_CHECK(iAnsatz < _ansatzes.size())
    return _ansatzes[iAnsatz];
}

Ref<const Cell> Mesh::cell(Size treeCell) const {
    CIE_OUT_OF_RANGE_CHECK(treeCell < _cellOrdinal.size())
    const Size iCell = _cellOrdinal[treeCell];
    CIE_CHECK(iCell != std::numeric_limits<Size>::max(),
              std::format("forest cell {} is not an element", treeCell))
    return _cells[iCell];
}

Ref<const Cell> Mesh::cell(VertexID treeCell) const {
    return this->cell(static_cast<Size>(VertexID::Value(treeCell)));
}

void parseGeometricDiscretization(
    Ref<const cie::io::JSONObject> rConfiguration,
    std::span<const Scalar> bboxBase,
    std::span<const Scalar> bboxLengths,
    std::span<Scalar, Dimension> meshBase,
    std::span<Scalar, Dimension> meshLengths,
    std::span<std::size_t, Dimension> meshResolution) {
    CIE_BEGIN_EXCEPTION_TRACING
        const std::string discretizationType =
            rConfiguration["type"].as<std::string>();

        // The configuration defines a uniform cartesian grid.
        if (discretizationType == "uniform-cartesian-grid") {
            const Scalar meshLength =
                *std::max_element(bboxLengths.begin(), bboxLengths.end());
            std::fill(meshLengths.begin(), meshLengths.end(), meshLength);
            std::copy(bboxBase.begin(), bboxBase.end(), meshBase.begin());

            meshResolution.front() =
                rConfiguration["resolution"].as<std::size_t>();
            meshResolution.back() =
                rConfiguration["resolution"].as<std::size_t>();
        } // if discretizationType == "uniform-cartesian-grid"

        // The configuration defines a cartesian grid with potentially
        // different number of cells in each coordinate direction.
        else if (discretizationType == "cartesian-grid-2d") {
            const auto rangeConfiguration = rConfiguration["range"];
            if (rangeConfiguration.is<std::nullptr_t>()) {
                std::copy(bboxLengths.begin(),
                          bboxLengths.end(),
                          meshLengths.begin());
                std::copy(bboxBase.begin(), bboxBase.end(), meshBase.begin());
            } /*adaptive range*/ else {
                for (unsigned iDimension = 0u; iDimension < Dimension;
                     ++iDimension) {
                    meshBase[iDimension] =
                        rangeConfiguration[0][iDimension].as<double>();
                    meshLengths[iDimension] =
                        rangeConfiguration[1][iDimension].as<double>() -
                        meshBase[iDimension];
                }
            }

            for (unsigned iDimension = 0u; iDimension < Dimension; ++iDimension)
                meshResolution[iDimension] =
                    rConfiguration["resolution"][iDimension].as<std::size_t>();
        } // if discretizationType == "cartesian-grid-2d"

        else
            CIE_THROW(
                Exception,
                std::format("unsupported geometric discretization type \"{}\"",
                            discretizationType))
    CIE_END_EXCEPTION_TRACING
}

void generateMesh(
    Ref<Mesh> rMesh,
    std::span<const Scalar, Dimension> bboxBase,
    std::span<const Scalar, Dimension> bboxLengths,
    RightRef<std::vector<std::pair<Mesh::DomainData, std::vector<Scalar>>>>
        rDomainTriangles,
    std::span<const std::pair<Mesh::DomainData, Scalar>> domainMap,
    Ref<const cie::io::JSONObject> rConfiguration) {
    auto logBlock = utils::LoggerSingleton::get().newBlock("generate mesh");

    std::array<std::size_t, Dimension> meshResolution{0ul, 0ul};
    std::array<Scalar, Dimension> meshBase, meshLengths;
    parseGeometricDiscretization(rConfiguration["geometric"],
                                 bboxBase,
                                 bboxLengths,
                                 meshBase,
                                 meshLengths,
                                 meshResolution);
    std::cout << std::format("mesh covers\n\tx in [{}, {}]\n\ty in [{}, {}]\n",
                             meshBase.front(),
                             meshBase.front() + meshLengths.front(),
                             meshBase.back(),
                             meshBase.back() + meshLengths.back());

    // Define an ansatz space and its derivatives.
    // In this example, every cell will use the same ansatz space.
    Ansatz ansatzSpace;

    const std::size_t basisCount = polynomialOrder + 1;
    TrackedStandardAllocator<Scalar> scalarAllocator;
    TrackedStandardAllocator<Basis> basisAllocator;
    std::vector<Basis> basisFunctions;
    std::vector<Basis::Derivative> basisDerivatives;
    basisFunctions.reserve(basisCount);
    basisDerivatives.reserve(basisCount);

    {
        auto logBlock =
            utils::LoggerSingleton::get().newBlock("generate basis functions");

        enum class BasisType { IntegratedLegendre, Lagrange };
        BasisType basisType = BasisType::IntegratedLegendre;

        {
            const std::string basisName =
                rConfiguration["functional"]["type"].as<std::string>();
            if (basisName == "legendre")
                basisType = BasisType::IntegratedLegendre;
            else if (basisName == "lagrange")
                basisType = BasisType::Lagrange;
            else
                CIE_THROW(Exception,
                          "unhandled basis type '" << basisName << "'")
        }

        // Construct basis functions.
        for (unsigned iBasis = 0u; iBasis < basisCount; ++iBasis) {
            // Generate a 1D polynomial serving as one of the basis functions.
            Basis::Coefficients polynomialCoefficients(scalarAllocator);
            polynomialCoefficients.resize(basisCount);

            if (basisType == BasisType::IntegratedLegendre) {
                maths::IntegratedLegendrePolynomial<Scalar> basis(iBasis);
                CIE_CHECK(basis.coefficients().size() <=
                              polynomialCoefficients.size(),
                          "basis function " << iBasis
                                            << " is expected to have at most "
                                            << polynomialCoefficients.size()
                                            << " coefficients, but has "
                                            << basis.coefficients().size())
                std::copy_n(basis.coefficients().data(),
                            basis.coefficients().size(),
                            polynomialCoefficients.data());
                std::fill_n(
                    polynomialCoefficients.data() + basis.coefficients().size(),
                    basis.coefficients().size() < polynomialCoefficients.size()
                        ? polynomialCoefficients.size() -
                              basis.coefficients().size()
                        : 0u,
                    0.0);
            } else if (basisType == BasisType::Lagrange) {
                std::vector<Scalar> nodes(basisCount);
                const Scalar nodeAngle = std::numbers::pi / polynomialOrder;
                for (std::size_t iNode = 0ul; iNode < nodes.size(); ++iNode)
                    nodes[iNode] = std::cos(iNode * nodeAngle);
                maths::LagrangePolynomial<Scalar> basis(nodes, iBasis);
                CIE_CHECK(basis.coefficients().size() <=
                              polynomialCoefficients.size(),
                          "basis function " << iBasis
                                            << " is expected to have at most "
                                            << polynomialCoefficients.size()
                                            << " coefficients, but has "
                                            << basis.coefficients().size())
                std::copy_n(basis.coefficients().data(),
                            basis.coefficients().size(),
                            polynomialCoefficients.data());
                std::fill_n(
                    polynomialCoefficients.data() + basis.coefficients().size(),
                    basis.coefficients().size() < polynomialCoefficients.size()
                        ? polynomialCoefficients.size() -
                              basis.coefficients().size()
                        : 0u,
                    0.0);
            }

            basisFunctions.emplace_back(std::move(polynomialCoefficients));
        } // for iBasis in range(polynomialOrder + 1)

        if (basisType == BasisType::IntegratedLegendre) {
            maths::scaleBasis(std::span<Basis>(basisFunctions),
                              maths::BasisNormalization::H1Seminorm);
        }

        for (std::size_t iBasis = 0ul; iBasis < basisFunctions.size();
             ++iBasis) {
            std::cout << "basis " << iBasis << " [";
            for (const auto coefficient : basisFunctions[iBasis].coefficients())
                std::cout << coefficient << ",";
            std::cout << "],\n";
        }

        // Construct the derivatives of all basis functions.
        for (unsigned iBasis = 0u; iBasis < basisCount; ++iBasis) {
            Ref<Basis> rBasis = basisFunctions[iBasis];
            basisDerivatives.emplace_back(rBasis.makeDerivative());
        } // for iBasis in range(polynomialOrder + 1)

        typename Ansatz::AnsatzSet ansatzSet(basisAllocator);
        ansatzSet.insert(ansatzSet.end(),
                         std::make_move_iterator(basisFunctions.begin()),
                         std::make_move_iterator(basisFunctions.end()));
        ansatzSpace = Ansatz(std::move(ansatzSet));
    }

    rMesh = Mesh(std::move(ansatzSpace),
                 std::move(rDomainTriangles),
                 domainMap,
                 rConfiguration);

    // Insert the base cells into a refinement-forest forest.
    using Forest = HpForest<Dimension>;
    Forest forest;
    std::vector<Mesh::Corners> baseCorners;

    const Size gridCellCount = std::accumulate(meshResolution.begin(),
                                               meshResolution.end(),
                                               1ul,
                                               std::multiplies<Size>());
    std::vector<typename Forest::Index> baseOfGridCell(gridCellCount,
                                                       Forest::invalidIndex);

    std::array<Scalar, Dimension> edgeLengths;
    std::transform(meshLengths.begin(),
                   meshLengths.end(),
                   meshResolution.begin(),
                   edgeLengths.begin(),
                   std::divides<Scalar>());

    const bool discardDefaultCells =
        rConfiguration["geometric"]["discard-default-cells"].as<bool>();

    const auto gridIndex = [&meshResolution](Size iRow, Size iColumn) -> Size {
        return iRow * meshResolution[0] + iColumn;
    };

    for (Size iCellRow : std::ranges::views::iota(0ul, meshResolution[1])) {
        for (Size iCellColumn :
             std::ranges::views::iota(0ul, meshResolution[0])) {
            // The forest defines the cell's local axes; physical space is
            // always mapped with increasing coordinates.
            StaticArray<StaticArray<Scalar, Dimension>, 2> transformed;
            for (unsigned iDimension = 0u; iDimension < Dimension;
                 ++iDimension) {
                const Scalar coordinate = iDimension == 0
                                              ? static_cast<Scalar>(iCellColumn)
                                              : static_cast<Scalar>(iCellRow);
                transformed[0][iDimension] =
                    meshBase[iDimension] + coordinate * edgeLengths[iDimension];
                transformed[1][iDimension] =
                    transformed[0][iDimension] + edgeLengths[iDimension];
            }

            SpatialTransform transform(transformed.begin(), transformed.end());
            bool isInDefaultDomain = false;
            {
                // Ignore the cell if it lies completely inside the default domain.
                std::array<Scalar, Dimension * intPow(2, Dimension)> corners;
                std::vector<Scalar> buffer;
                buffer.resize(transform.bufferSize());
                std::size_t iCorner = 0ul;
                ParametricSpace<Dimension,
                                Scalar,
                                ParametricSpaceType::Cartesian>::
                    iterateCorners([&](std::span<const std::uint8_t, Dimension>
                                           state) -> bool {
                        CIE_CHECK(iCorner < intPow(2, Dimension), "")
                        std::array<Scalar, Dimension> parametricCorner;
                        std::transform(state.begin(),
                                       state.end(),
                                       parametricCorner.begin(),
                                       [](std::uint8_t c) -> Scalar {
                                           return c ? 1 : -1;
                                       });
                        transform.evaluate(
                            parametricCorner,
                            {corners.data() + iCorner * Dimension, Dimension},
                            buffer);
                        ++iCorner;
                        return true;
                    });

                std::array<Mesh::DomainData, intPow(2, Dimension)> subdomains;
                rMesh.subdomain(corners, subdomains);
                isInDefaultDomain =
                    std::none_of(subdomains.begin(),
                                 subdomains.end(),
                                 [](auto s) -> bool { return s; });
            }

            if (discardDefaultCells && isInDefaultDomain)
                continue;

            const typename Forest::Index iBase = forest.addBaseCell();
            baseOfGridCell[gridIndex(iCellRow, iCellColumn)] = iBase;

            Mesh::Corners corners;
            for (unsigned iDimension = 0u; iDimension < Dimension;
                 ++iDimension) {
                corners[0][iDimension] = transformed[0][iDimension];
                corners[1][iDimension] = transformed[1][iDimension];
            } // for iDimension
            baseCorners.push_back(corners);
        } // for iCellColumn
    } // for iCellRow

    // Connect adjacent base cells across the forest's base interfaces.
    for (Size iCellRow : std::ranges::views::iota(0ul, meshResolution[1])) {
        for (Size iCellColumn :
             std::ranges::views::iota(0ul, meshResolution[0])) {
            const typename Forest::Index iBase =
                baseOfGridCell[gridIndex(iCellRow, iCellColumn)];
            if (iBase == Forest::invalidIndex)
                continue;

            if (iCellColumn + 1ul < meshResolution[0]) {
                const typename Forest::Index iRight =
                    baseOfGridCell[gridIndex(iCellRow, iCellColumn + 1ul)];
                if (iRight != Forest::invalidIndex) {
                    Forest::Interface forward, backward;
                    forward.neighbor = iRight;
                    backward.neighbor = iBase;
                    forest.setBaseInterface(
                        iBase, BoundaryID(0, true), forward);
                    forest.setBaseInterface(
                        iRight, BoundaryID(0, false), backward);
                }
            } // if iCellColumn

            if (iCellRow + 1ul < meshResolution[1]) {
                const typename Forest::Index iTop =
                    baseOfGridCell[gridIndex(iCellRow + 1ul, iCellColumn)];
                if (iTop != Forest::invalidIndex) {
                    Forest::Interface forward, backward;
                    forward.neighbor = iTop;
                    backward.neighbor = iBase;
                    forest.setBaseInterface(
                        iBase, BoundaryID(1, true), forward);
                    forest.setBaseInterface(
                        iTop, BoundaryID(1, false), backward);
                }
            } // if iCellRow
        } // for iCellColumn
    } // for iCellRow

    rMesh.setBaseCorners(std::move(baseCorners));
    rMesh.buildSpace(std::move(forest), static_cast<unsigned>(polynomialOrder));

    std::cout << "generated " << rMesh.forest().leafCount()
              << " base cells in the refinement forest\n";
}

} // namespace cie::fem
