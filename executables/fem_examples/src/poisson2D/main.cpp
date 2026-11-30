// --- Internal Includes ---
#include "poisson2D/definitions.hpp"
#include "poisson2D/adaptivity.hpp"
#include "poisson2D/configuration.hpp"
#include "poisson2D/MeshData.hpp"
#include "poisson2D/mesh.hpp"
#include "poisson2D/integration.hpp"
#include "poisson2D/constraints.hpp"
#include "poisson2D/solver.hpp"
#include "poisson2D/postprocessing.hpp"

// --- FEM Includes ---
#include "packages/graph/inc/Assembler.hpp"

// --- GEO Includes ---
#include "packages/io/inc/STLIO.hpp"

// --- Utility Includes ---
#include "packages/commandline/inc/ArgParse.hpp"
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/logging/inc/LogBlock.hpp"
#include "packages/io/inc/json.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace cie::fem {

void readTesselatedDomain(Ref<std::istream> rStream,
                          Ref<std::vector<Scalar>> rOutput,
                          std::span<Scalar, Dimension> bboxBase,
                          std::span<Scalar, Dimension> bboxLengths) {
    CIE_BEGIN_EXCEPTION_TRACING
    std::array<Scalar, Dimension> bboxEnd;
    std::transform(bboxBase.begin(),
                   bboxBase.end(),
                   bboxLengths.begin(),
                   bboxEnd.begin(),
                   std::plus<Scalar>());

    // Read the provided STL input.
    cie::io::STLIO::Input<Scalar, Dimension> io(rStream);
    rOutput.resize(io.triangleCount() * 3 * Dimension);
    io.execute(rOutput);

    // Extend the bounding box.
    std::cout << std::endl;
    for (std::size_t iVertex = 0ul; iVertex < 3 * io.triangleCount();
         ++iVertex) {
        for (unsigned iDimension = 0u; iDimension < Dimension; ++iDimension) {
            bboxBase[iDimension] =
                std::min<Scalar>(bboxBase[iDimension],
                                 rOutput[iVertex * Dimension + iDimension]);
            bboxEnd[iDimension] = std::max<Scalar>(
                bboxEnd[iDimension], rOutput[iVertex * Dimension + iDimension]);
        }
    }

    // Set the bounding box.
    std::transform(bboxEnd.begin(),
                   bboxEnd.end(),
                   bboxBase.begin(),
                   bboxLengths.begin(),
                   std::minus<Scalar>());
    CIE_END_EXCEPTION_TRACING
}

int main(Ref<const cie::io::JSONObject> rConfiguration) {
    polynomialOrder = rConfiguration["discretization"]["functional"]["order"]
                          .as<std::size_t>();
    CIE_CHECK(polynomialOrder > 0,
              "functional polynomial order must be positive")
    const auto refinementConfiguration =
        rConfiguration["discretization"]["refinement"];
    const bool useResidualRefinement =
        !refinementConfiguration.is<std::nullptr_t>();
    unsigned maxAdaptivityIterations = 1u;
    HpRefinementParameters refinementParameters;
    refinementParameters.minDegree = static_cast<unsigned>(polynomialOrder);
    refinementParameters.maxDegree = static_cast<unsigned>(polynomialOrder);
    Scalar fluxJumpWeight = 1;
    std::unique_ptr<RefinementStrategy> refinementStrategy;
    if (useResidualRefinement) {
        const std::string refinementType =
            refinementConfiguration["type"].as<std::string>();
        maxAdaptivityIterations = static_cast<unsigned>(
            refinementConfiguration["max-iterations"].as<Size>());
        refinementParameters.minDepth = static_cast<unsigned>(
            refinementConfiguration["min-depth"].as<Size>());
        refinementParameters.maxDepth = static_cast<unsigned>(
            refinementConfiguration["max-depth"].as<Size>());
        refinementParameters.minDegree = static_cast<unsigned>(
            refinementConfiguration["min-order"].as<Size>());
        refinementParameters.maxDegree = static_cast<unsigned>(
            refinementConfiguration["max-order"].as<Size>());
        refinementParameters.refineFraction =
            refinementConfiguration["refine-fraction"].as<Scalar>();
        refinementParameters.coarsenFraction =
            refinementConfiguration["coarsen-fraction"].as<Scalar>();
        if (refinementType == "residual-flux-jump")
            fluxJumpWeight =
                refinementConfiguration["flux-jump-weight"].as<Scalar>();
        refinementStrategy =
            makeRefinementStrategy(refinementType, fluxJumpWeight);

        CIE_CHECK(refinementParameters.minDepth <=
                      refinementParameters.maxDepth,
                  "minimum refinement depth exceeds maximum depth")
        CIE_CHECK(refinementParameters.minDegree <= polynomialOrder &&
                      polynomialOrder <= refinementParameters.maxDegree,
                  "initial polynomial order lies outside the configured bounds")
        CIE_CHECK(
            refinementParameters.maxDegree <=
                std::numeric_limits<std::uint8_t>::max(),
            "polynomial-order bounds exceed the order-label representation")
        CIE_CHECK(refinementParameters.maxDepth <= HpTree<Dimension>::maxLevels,
                  "maximum refinement depth exceeds the tree's encoding limit")
    }
    Mesh mesh;
    mp::ThreadPoolBase threads;

    // Read the dirichlet input and set mesh boundaries.
    const auto tesselatedBoundary =
        makeBoundary(rConfiguration["dirichlet-1d"]);
    std::array<Scalar, 2> bboxBase{std::numeric_limits<Scalar>::max(),
                                   std::numeric_limits<Scalar>::max()},
        bboxLengths{std::numeric_limits<Scalar>::lowest(),
                    std::numeric_limits<Scalar>::lowest()};

    {
        std::array<Scalar, 2> bboxEnd = bboxLengths;
        for (const auto& rSegment : tesselatedBoundary) {
            for (unsigned iPoint = 0u; iPoint < 2; ++iPoint) {
                for (unsigned iDimension = 0u; iDimension < Dimension;
                     ++iDimension) {
                    bboxBase[iDimension] =
                        std::min<Scalar>(bboxBase[iDimension],
                                         rSegment[iDimension + iPoint * 2]);
                    bboxEnd[iDimension] = std::max<Scalar>(
                        bboxEnd[iDimension], rSegment[iDimension + iPoint * 2]);
                } // for iDimension
            } // for iPoint
        } // for rSegment
        std::transform(bboxEnd.begin(),
                       bboxEnd.end(),
                       bboxBase.begin(),
                       bboxLengths.begin(),
                       std::minus<Scalar>());
    }

    // Read domain input and extend mesh boundaries if necessary.
    std::vector<std::pair<MeshData::DomainData, std::vector<Scalar>>>
        domainTriangles;
    std::vector<std::pair<MeshData::DomainData, Scalar>> domainMap;
    domainMap.emplace_back(domainMap.size(), 0);

    for (const auto& domainConfiguration : rConfiguration["domains"]) {
        const std::string domainType =
            domainConfiguration["type"].as<std::string>();
        const MeshData::DomainData domainID = domainMap.size();

        // Current settings define the default (fictitious) domain.
        if (domainType == "default") {
            domainMap[0].second = domainConfiguration["scale"].as<double>();
        }

        // Current settings define a triangulated domain.
        else if (domainType == "tesselated") {
            const std::filesystem::path domainFilePath =
                domainConfiguration["file-path"].as<std::string>();
            auto logBlock = cie::utils::LoggerSingleton::get().newBlock(
                std::format("reading {}", domainFilePath.string()));
            domainTriangles.push_back({domainID, {}});
            std::ifstream stlFile(domainFilePath, std::ios::binary);
            readTesselatedDomain(
                stlFile, domainTriangles.back().second, bboxBase, bboxLengths);
            domainMap.emplace_back(domainID,
                                   domainConfiguration["scale"].as<double>());
        } else
            CIE_THROW(Exception,
                      std::format("unsupported domain type: '{}'", domainType))
    }

    // Fill the mesh with cells and boundaries.
    generateMesh(mesh,
                 bboxBase,
                 bboxLengths,
                 std::move(domainTriangles),
                 domainMap,
                 rConfiguration["discretization"]);

    if (useResidualRefinement)
        mesh.data().refineToMinimumDepth(refinementParameters.minDepth);

    // All finite-element objects are regenerated from the tree at the start of
    // every iteration. Only the tree (including its p-orders) survives an
    // adaptation pass.
    Assembler assembler;
    int rowCount = 0, columnCount = 0;
    DynamicArray<int> rowExtents, columnIndices;
    DynamicArray<Scalar> entries, rhs;
    DynamicArray<int> constraintRowExtents, constraintColumnIndices;
    DynamicArray<Scalar> constraintEntries, constraintGaps, solution;
    DynamicArray<BoundarySegment> boundarySegments;
    std::optional<BVH> bvh;
    std::vector<Scalar> indicators;
    std::vector<std::uint8_t> adaptationMarkCodes;

    for (unsigned iIteration = 0u; iIteration < maxAdaptivityIterations;
         ++iIteration) {
        auto iterationLog = utils::LoggerSingleton::get().newBlock(
            std::format("adaptivity iteration {}", iIteration + 1u));

        mesh.data().rebuildDiscretization();
        assembler = Assembler();

        // Assign DoFs from the tree. Every object below is iteration-local;
        // the tree is the only discretization state carried forward.
        {
            auto logBlock = utils::LoggerSingleton::get().newBlock(
                "assign degrees of freedom");
            for (Ref<const Cell> rCell : mesh.data().cells())
                assembler.addCell(rCell.id(), rCell.dofs());
            std::cout << "assigned " << assembler.dofCount() << " DoFs\n";
        }

        // Build the BVH used by embedded-boundary integration and postprocessing.
        bvh.emplace(makeBoundingVolumeHierarchy(
            mesh.data().cells(), bboxBase, bboxLengths));
        const auto bvhView = bvh->makeView();

        rowExtents.clear();
        columnIndices.clear();
        entries.clear();
        {
            auto logBlock = utils::LoggerSingleton::get().newBlock(
                "compute sparsity pattern");
            assembler.makeCSRMatrix(rowCount,
                                    columnCount,
                                    rowExtents,
                                    columnIndices,
                                    entries,
                                    {},
                                    threads);
        }
        rhs.resize(rowCount);
        std::fill(rhs.begin(), rhs.end(), Scalar(0));
        linalg::CSRView<Scalar, int> lhs(
            columnCount, rowExtents, columnIndices, entries);

        integrateStiffness(mesh,
                           mesh.data().cells(),
                           assembler,
                           lhs,
                           rConfiguration["discretization"]["integration"],
                           threads);

        constraintRowExtents.clear();
        constraintColumnIndices.clear();
        constraintEntries.clear();
        constraintGaps.clear();
        boundarySegments =
            integrateBoundaryConstraints(mesh,
                                         tesselatedBoundary,
                                         assembler,
                                         bvhView,
                                         mesh.data().cells(),
                                         lhs,
                                         constraintRowExtents,
                                         constraintColumnIndices,
                                         constraintEntries,
                                         constraintGaps,
                                         threads,
                                         rConfiguration["dirichlet-1d"]);

        linalg::CSRView<Scalar, int> constraintGradients(
            columnCount,
            constraintRowExtents,
            constraintColumnIndices,
            constraintEntries);

        // This example has no volumetric or Neumann load; loading enters via
        // the Dirichlet constraints.
        solution.resize(rhs.size());
        std::fill(solution.begin(), solution.end(), Scalar(0));
        {
            auto logBlock =
                utils::LoggerSingleton::get().newBlock("solve linear system");
            solve(lhs,
                  solution,
                  rhs,
                  constraintGradients,
                  constraintGaps,
                  assembler,
                  threads,
                  rConfiguration["linear-system"]);
        }

        if (!useResidualRefinement) {
            indicators.clear();
            adaptationMarkCodes.clear();
            break;
        }

        indicators =
            refinementStrategy->computeIndicators(mesh.data(), solution);
        const HpAdaptationPlan plan = refinementStrategy->makePlan(
            mesh.data(), indicators, refinementParameters);
        adaptationMarkCodes = makeAdaptationMarkCodes(plan);

        Size refineMarkCount = 0;
        Size coarsenMarkCount = 0;
        Scalar indicatorNormSquared = 0;
        for (const Scalar indicator : indicators)
            indicatorNormSquared += indicator * indicator;
        for (const HpAdaptationMark& mark : plan.marks()) {
            refineMarkCount +=
                mark.action == HpAdaptationAction::HRefine ? 1u : 0u;
            coarsenMarkCount +=
                mark.action == HpAdaptationAction::HCoarsen ? 1u : 0u;
        }
        std::cout << "residual indicator norm "
                  << std::sqrt(indicatorNormSquared) << ", h-refine marks "
                  << refineMarkCount << ", h-coarsen marks " << coarsenMarkCount
                  << '\n';

        const bool reachedIterationLimit =
            iIteration + 1u == maxAdaptivityIterations;
        if (!plan.hasChanges() || reachedIterationLimit)
            break;

        if (!mesh.data().tree().applyAdaptationPlan(
                plan,
                refinementParameters.minDepth,
                refinementParameters.maxDepth,
                refinementParameters.minDegree,
                refinementParameters.maxDegree))
            break;
    }

    // The final iteration's sparse arrays, constraints, solution, cells, and
    // indicators remain alive for postprocessing.
    linalg::CSRView<Scalar, int> lhs(
        columnCount, rowExtents, columnIndices, entries);
    const std::span<const Scalar> load(constraintGaps);
    CIE_CHECK(bvh.has_value(), "Adaptivity loop did not produce a solution") {
        auto logBlock = utils::LoggerSingleton::get().newBlock("postprocess");
        postprocess(bboxBase,
                    bboxLengths,
                    lhs,
                    solution,
                    rhs,
                    load,
                    indicators,
                    adaptationMarkCodes,
                    mesh,
                    bvh.value(),
                    boundarySegments,
                    assembler,
                    rConfiguration,
                    threads);
    }

    return 0;
}

} // namespace cie::fem

int main(int argc, const char** argv) {
    const auto logBlock = cie::utils::LoggerSingleton::get().newBlock("main");
    cie::utils::ArgParse parser("2D Poisson Example");
    parser.addPositional("config-path")
        .addFlag({"-h", "--help"}, "Print this help and exit.");

    cie::utils::ArgParse::Results arguments;
    try {
        arguments = parser.parseArguments(argc - 1, argv + 1);
    } catch (cie::Exception& rException) {
        std::cerr << rException.what() << std::endl;
        return 1;
    }

    if (arguments.get<bool>("h")) {
        parser.help(std::cout);
        return 0;
    }

    const std::filesystem::path configPath =
        arguments.get<std::filesystem::path>("config-path");
    cie::io::JSONObject configuration;

    // Read the provided configuration file.
    CIE_BEGIN_EXCEPTION_TRACING
    std::cout << "Read input configuration from " << configPath << ".\n";
    std::ifstream configFile(configPath);
    configuration = cie::io::JSONObject(configFile);
    CIE_END_EXCEPTION_TRACING

    // Validate the provided configuration and apply defaults to it.
    CIE_BEGIN_EXCEPTION_TRACING
    cie::io::JSONSchema configSchema;
    cie::fem::makeSchema(configSchema);
    configSchema.validateAndFillDefaults(configuration);

    const auto& rMaybeSchemaPath = configuration["write-schema"];
    if (!rMaybeSchemaPath.is<std::nullptr_t>()) {
        const std::filesystem::path schemaPath =
            rMaybeSchemaPath.as<std::string>();
        configSchema.resolve();
        std::ofstream file(schemaPath);
        file << configSchema;
    }
    CIE_END_EXCEPTION_TRACING

    // Write the augmented configuration.
    CIE_BEGIN_EXCEPTION_TRACING
    const auto& rMaybeAppliedConfigPath =
        configuration["write-applied-configuration"];
    if (!rMaybeAppliedConfigPath.is<std::nullptr_t>()) {
        const std::filesystem::path appliedConfigPath =
            rMaybeAppliedConfigPath.as<std::string>();
        std::cout << "Write applied configuration to " << appliedConfigPath
                  << ".\n";
        std::ofstream appliedConfigFile(appliedConfigPath);
        configuration.prettyPrint(appliedConfigFile);
    }
    CIE_END_EXCEPTION_TRACING

    try {
        return cie::fem::main(configuration);
    } catch (cie::Exception& rException) {
        std::cerr << rException.what() << std::endl;
        return 1;
    }
}
