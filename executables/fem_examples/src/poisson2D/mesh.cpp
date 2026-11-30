// --- Internal Includes ---
#include "poisson2D/definitions.hpp"
#include "poisson2D/mesh.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/LegendrePolynomial.hpp"
#include "packages/maths/inc/LagrangePolynomial.hpp"

// --- Utility Includes ---
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <numbers>


namespace cie::fem {


void parseGeometricDiscretization(
    Ref<const cie::io::JSONObject> rConfiguration,
    std::span<const Scalar> bboxBase,
    std::span<const Scalar> bboxLengths,
    std::span<Scalar,Dimension> meshBase,
    std::span<Scalar,Dimension> meshLengths,
    std::span<std::size_t,Dimension> meshResolution) {
        CIE_BEGIN_EXCEPTION_TRACING
            const std::string discretizationType = rConfiguration["type"].as<std::string>();

            // The configuration defines a uniform cartesian grid.
            if (discretizationType == "uniform-cartesian-grid") {
                const Scalar meshLength = *std::max_element(bboxLengths.begin(), bboxLengths.end());
                std::fill(
                    meshLengths.begin(),
                    meshLengths.end(),
                    meshLength);
                std::copy(
                    bboxBase.begin(),
                    bboxBase.end(),
                    meshBase.begin());

                meshResolution.front() = rConfiguration["resolution"].as<std::size_t>();
                meshResolution.back() = rConfiguration["resolution"].as<std::size_t>();
            } // if discretizationType == "uniform-cartesian-grid"

            // The configuration defines a cartesian grid with potentially
            // different number of cells in each coordinate direction.
            else if (discretizationType == "cartesian-grid-2d") {
                const auto rangeConfiguration = rConfiguration["range"];
                if (rangeConfiguration.is<std::nullptr_t>()) {
                    std::copy(
                        bboxLengths.begin(),
                        bboxLengths.end(),
                        meshLengths.begin());
                    std::copy(
                        bboxBase.begin(),
                        bboxBase.end(),
                        meshBase.begin());
                } /*adaptive range*/ else {
                    for (unsigned iDimension=0u; iDimension<Dimension; ++iDimension) {
                        meshBase[iDimension] = rangeConfiguration[0][iDimension].as<double>();
                        meshLengths[iDimension] = rangeConfiguration[1][iDimension].as<double>() - meshBase[iDimension];
                    }
                }

                for (unsigned iDimension=0u; iDimension<Dimension; ++iDimension)
                    meshResolution[iDimension] = rConfiguration["resolution"][iDimension].as<std::size_t>();
            } // if discretizationType == "cartesian-grid-2d"

            else CIE_THROW(Exception, std::format(
                "unsupported geometric discretization type \"{}\"",
                discretizationType))
        CIE_END_EXCEPTION_TRACING
}


void generateMesh(
    Ref<Mesh> rMesh,
    std::span<const Scalar,Dimension> bboxBase,
    std::span<const Scalar,Dimension> bboxLengths,
    RightRef<std::vector<std::pair<
        MeshData::DomainData,
        std::vector<Scalar>>>
    > rDomainTriangles,
    std::span<const std::pair<MeshData::DomainData,Scalar>> domainMap,
    Ref<const cie::io::JSONObject> rConfiguration) {
        auto logBlock = utils::LoggerSingleton::get().newBlock("generate mesh");

        std::array<std::size_t,Dimension> meshResolution {0ul, 0ul};
        std::array<Scalar,Dimension> meshBase, meshLengths;
        parseGeometricDiscretization(
            rConfiguration["geometric"],
            bboxBase,
            bboxLengths,
            meshBase,
            meshLengths,
            meshResolution);
        std::cout << std::format(
            "mesh covers\n\tx in [{}, {}]\n\ty in [{}, {}]\n",
            meshBase.front(), meshBase.front() + meshLengths.front(),
            meshBase.back(), meshBase.back() + meshLengths.back());

        // Define an ansatz space and its derivatives.
        // In this example, every cell will use the same ansatz space.
        Ansatz ansatzSpace;

        const std::size_t basisCount = polynomialOrder + 1;
        TrackedStandardAllocator<Scalar> scalarAllocator(
            std::allocator<Scalar>(), integrandAllocatorStats);
        TrackedStandardAllocator<Basis> basisAllocator(
            std::allocator<Basis>(), integrandAllocatorStats);
        std::vector<Basis> basisFunctions;
        std::vector<Basis::Derivative> basisDerivatives;
        basisFunctions.reserve(basisCount);
        basisDerivatives.reserve(basisCount);

        {
            auto logBlock = utils::LoggerSingleton::get().newBlock("generate basis functions");

            enum class BasisType {
                IntegratedLegendre,
                Lagrange};
            BasisType basisType = BasisType::IntegratedLegendre;

            {
                const std::string basisName = rConfiguration["functional"]["type"].as<std::string>();
                if (basisName == "legendre") basisType = BasisType::IntegratedLegendre;
                else if (basisName == "lagrange") basisType = BasisType::Lagrange;
                else CIE_THROW(Exception, "unhandled basis type '" << basisName << "'")
            }

            // Construct basis functions.
            for (unsigned iBasis=0u; iBasis<basisCount; ++iBasis) {
                // Generate a 1D polynomial serving as one of the basis functions.
                Basis::Coefficients polynomialCoefficients(scalarAllocator);
                polynomialCoefficients.resize(basisCount);

                if (basisType == BasisType::IntegratedLegendre) {
                    maths::IntegratedLegendrePolynomial<Scalar> basis(iBasis);
                    CIE_CHECK(
                    basis.coefficients().size() <= polynomialCoefficients.size(),
                        "basis function " << iBasis << " is expected to have at most "
                        << polynomialCoefficients.size() << " coefficients, but has "
                        << basis.coefficients().size())
                    std::copy_n(
                        basis.coefficients().data(),
                        basis.coefficients().size(),
                        polynomialCoefficients.data());
                    std::fill_n(
                        polynomialCoefficients.data() + basis.coefficients().size(),
                        basis.coefficients().size() < polynomialCoefficients.size()
                            ? polynomialCoefficients.size() - basis.coefficients().size()
                            : 0u,
                        0.0);
                } else if (basisType == BasisType::Lagrange) {
                    std::vector<Scalar> nodes(basisCount);
                    const Scalar nodeAngle = std::numbers::pi / polynomialOrder;
                    for (std::size_t iNode=0ul; iNode<nodes.size(); ++iNode) nodes[iNode] = std::cos(iNode * nodeAngle);
                    maths::LagrangePolynomial<Scalar> basis(
                        nodes,
                        iBasis);
                    CIE_CHECK(
                        basis.coefficients().size() <= polynomialCoefficients.size(),
                        "basis function " << iBasis << " is expected to have at most "
                        << polynomialCoefficients.size() << " coefficients, but has "
                        << basis.coefficients().size())
                    std::copy_n(
                        basis.coefficients().data(),
                        basis.coefficients().size(),
                        polynomialCoefficients.data());
                    std::fill_n(
                        polynomialCoefficients.data() + basis.coefficients().size(),
                        basis.coefficients().size() < polynomialCoefficients.size()
                            ? polynomialCoefficients.size() - basis.coefficients().size()
                            : 0u,
                        0.0);
                }

                std::cout << "basis " << iBasis << " [";
                for (auto c : polynomialCoefficients) std::cout << c << ",";
                std::cout << "],\n";
                basisFunctions.emplace_back(std::move(polynomialCoefficients));
            } // for iBasis in range(polynomialOrder + 1)

            // Construct the derivatives of all basis functions.
            for (unsigned iBasis=0u; iBasis<basisCount; ++iBasis) {
                Ref<Basis> rBasis = basisFunctions[iBasis];
                basisDerivatives.emplace_back(rBasis.makeDerivative());
            } // for iBasis in range(polynomialOrder + 1)

            typename Ansatz::AnsatzSet ansatzSet(basisAllocator);
            ansatzSet.insert(ansatzSet.end(),
                std::make_move_iterator(basisFunctions.begin()),
                std::make_move_iterator(basisFunctions.end()));
            ansatzSpace = Ansatz(std::move(ansatzSet));
        }

        rMesh.data() = MeshData(
            std::move(ansatzSpace),
            std::move(rDomainTriangles),
            domainMap,
            rConfiguration);

        // Insert the base cells into a refinement-tree forest.
        using Tree = HpTree<Dimension>;

        Tree tree;

        std::vector<MeshData::Corners> baseCorners;

        const Size gridCellCount = std::accumulate(
            meshResolution.begin(),
            meshResolution.end(),
            1ul,
            std::multiplies<Size>());
        std::vector<typename Tree::Index> baseOfGridCell(
            gridCellCount,
            Tree::invalidIndex);

        std::array<Scalar,Dimension> edgeLengths;
        std::transform(
            meshLengths.begin(),
            meshLengths.end(),
            meshResolution.begin(),
            edgeLengths.begin(),
            std::divides<Scalar>());

        const bool discardDefaultCells = rConfiguration["geometric"]["discard-default-cells"].as<bool>();

        const auto gridIndex = [&meshResolution] (Size iRow, Size iColumn) -> Size {
            return iRow * meshResolution[0] + iColumn;
        };

        for (Size iCellRow : std::ranges::views::iota(0ul, meshResolution[1])) {
            for (Size iCellColumn : std::ranges::views::iota(0ul, meshResolution[0])) {
                // The tree defines the cell's local axes; physical space is
                // always mapped with increasing coordinates.
                StaticArray<StaticArray<Scalar,Dimension>,2> transformed;
                for (unsigned iDimension=0u; iDimension<Dimension; ++iDimension) {
                    const Scalar coordinate = iDimension == 0
                        ? static_cast<Scalar>(iCellColumn)
                        : static_cast<Scalar>(iCellRow);
                    transformed[0][iDimension] = meshBase[iDimension] + coordinate * edgeLengths[iDimension];
                    transformed[1][iDimension] = transformed[0][iDimension] + edgeLengths[iDimension];
                }

                SpatialTransform transform(transformed.begin(), transformed.end());
                bool isInDefaultDomain = false;
                {
                    // Ignore the cell if it lies completely inside the default domain.
                    std::array<Scalar,Dimension*intPow(2,Dimension)> corners;
                    std::vector<Scalar> buffer;
                    buffer.resize(transform.bufferSize());
                    std::size_t iCorner = 0ul;
                    ParametricSpace<Dimension,Scalar,ParametricSpaceType::Cartesian>::iterateCorners(
                        [&] (std::span<const std::uint8_t,Dimension> state) -> bool {
                            CIE_CHECK(iCorner < intPow(2,Dimension), "")
                            std::array<Scalar,Dimension> parametricCorner;
                            std::transform(
                                state.begin(),
                                state.end(),
                                parametricCorner.begin(),
                                [] (std::uint8_t c) -> Scalar {return c ? 1 : -1;});
                            transform.evaluate(
                                parametricCorner,
                                {corners.data() + iCorner * Dimension, Dimension},
                                buffer);
                            ++iCorner;
                            return true;
                        });

                    std::array<MeshData::DomainData,intPow(2,Dimension)> subdomains;
                    rMesh.data().subdomain(
                        corners,
                        subdomains);
                    isInDefaultDomain = std::none_of(
                        subdomains.begin(),
                        subdomains.end(),
                        [] (auto s) -> bool {return s;});
                }

                if (discardDefaultCells && isInDefaultDomain) continue;

                const typename Tree::Index iBase = tree.addBaseCell();
                baseOfGridCell[gridIndex(iCellRow, iCellColumn)] = iBase;

                MeshData::Corners corners;
                for (unsigned iDimension = 0u; iDimension < Dimension;
                     ++iDimension) {
                    corners[0][iDimension] = transformed[0][iDimension];
                    corners[1][iDimension] = transformed[1][iDimension];
                } // for iDimension
                baseCorners.push_back(corners);
            } // for iCellColumn
        } // for iCellRow

        // Connect adjacent base cells across the tree's base interfaces.
        for (Size iCellRow : std::ranges::views::iota(0ul, meshResolution[1])) {
            for (Size iCellColumn : std::ranges::views::iota(0ul, meshResolution[0])) {
                const typename Tree::Index iBase = baseOfGridCell[gridIndex(iCellRow, iCellColumn)];
                if (iBase == Tree::invalidIndex) continue;

                if (iCellColumn + 1ul < meshResolution[0]) {
                    const typename Tree::Index iRight = baseOfGridCell[gridIndex(iCellRow, iCellColumn + 1ul)];
                    if (iRight != Tree::invalidIndex) {
                        Tree::Interface forward, backward;
                        forward.neighbor = iRight;
                        backward.neighbor = iBase;
                        tree.setBaseInterface(iBase, BoundaryID(0, true), forward);
                        tree.setBaseInterface(iRight, BoundaryID(0, false), backward);
                    }
                } // if iCellColumn

                if (iCellRow + 1ul < meshResolution[1]) {
                    const typename Tree::Index iTop = baseOfGridCell[gridIndex(iCellRow + 1ul, iCellColumn)];
                    if (iTop != Tree::invalidIndex) {
                        Tree::Interface forward, backward;
                        forward.neighbor = iTop;
                        backward.neighbor = iBase;
                        tree.setBaseInterface(iBase, BoundaryID(1, true), forward);
                        tree.setBaseInterface(iTop, BoundaryID(1, false), backward);
                    }
                } // if iCellRow
            } // for iCellColumn
        } // for iCellRow

        rMesh.data().setBaseCorners(std::move(baseCorners));
        rMesh.data().buildSpace(
            std::move(tree),
            static_cast<unsigned>(polynomialOrder));

        std::cout << "generated " << rMesh.data().tree().leafCount()
                  << " base cells in the refinement tree\n";
}


} // namespace cie::fem
