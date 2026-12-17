// --- Internal Includes ---
#include "poisson2D/postprocessing.hpp"

// --- FEM Includes ---
#include "packages/io/inc/VTKHDF.hpp"
#include "packages/postprocessing/inc/AnsatzSpacePostprocessor.hpp"
#include "packages/refinement/inc/ComponentDofLayout.hpp"

// --- Utility Includes ---
#include "packages/logging/inc/LoggerSingleton.hpp"

// --- STL Includes ---
#include <cstdint>
#include <optional>

namespace cie::fem {

void sumComponents(std::span<const Scalar> components,
                   std::size_t componentCount,
                   std::span<Scalar> sums) {
    const std::size_t itemCount = components.size() / componentCount;
    for (std::size_t iItem = 0ul; iItem < itemCount; ++iItem) {
        sums[iItem] =
            std::accumulate(components.begin() + componentCount * iItem,
                            components.begin() + componentCount * (iItem + 1),
                            Scalar(0));
    }
}

namespace {

std::uint8_t getFieldComponentCount(Ref<const Mesh> rMesh,
                                    Ref<const Assembler> rAssembler) {
    const std::size_t spatialDofCount = rMesh.dofOrders().size();
    CIE_CHECK(0 < spatialDofCount, "The mesh has no spatial DoFs")
    CIE_CHECK(
        rAssembler.dofCount() % spatialDofCount == 0,
        "The assembled DoF count is not divisible by the spatial DoF count")
    const std::size_t componentCount = rAssembler.dofCount() / spatialDofCount;
    CIE_CHECK(0 < componentCount &&
                  componentCount <= std::numeric_limits<std::uint8_t>::max(),
              "The field component count is outside the supported range")
    return static_cast<std::uint8_t>(componentCount);
}

/// @brief Split a field into one component per requested ansatz order.
/// @details Components are interleaved per DoF (`orderCount * iDoF + iOrder`),
///          which is the layout expected by the cell-based field writer.
std::vector<Scalar>
splitFieldComponents(std::span<const Scalar> fieldValues,
                     std::span<const std::uint8_t> dofOrders,
                     std::span<const std::uint8_t> requestedOrders) {
    CIE_CHECK(fieldValues.size() == dofOrders.size(),
              "inconsistent field and DoF count")
    const std::size_t orderCount = requestedOrders.size();
    std::vector<Scalar> components(fieldValues.size() * orderCount, Scalar(0));
    for (std::size_t iDoF = 0ul; iDoF < fieldValues.size(); ++iDoF)
        for (std::size_t iOrder = 0ul; iOrder < orderCount; ++iOrder)
            if (dofOrders[iDoF] == requestedOrders[iOrder])
                components[orderCount * iDoF + iOrder] = fieldValues[iDoF];
    return components;
}

std::optional<Scalar> parseReplaceNans(Ref<const cie::io::JSONObject> rConfig) {
    return rConfig.is<std::nullptr_t>()
               ? std::optional<Scalar>{}
               : std::optional<Scalar>(rConfig.as<Scalar>());
}

} // unnamed namespace

void scatter(Ref<cie::io::VTKHDF::Output> rIO,
             std::string_view groupName,
             std::span<const Scalar> coordinates,
             std::vector<std::pair<std::string, std::span<const Scalar>>>
                 fieldCoefficients,
             Ref<const Mesh> rMesh,
             Ref<const BVH> rBVH,
             Ref<const Assembler> rAssembler,
             bool writeComponents,
             std::optional<Scalar> maybeNanReplacement,
             Ref<mp::ThreadPoolBase> rThreads) {
    CIE_BEGIN_EXCEPTION_TRACING
        const std::uint8_t fieldComponentCount =
            getFieldComponentCount(rMesh, rAssembler);
        // Select polynomial components to collect.
        std::vector<std::uint8_t> requestedOrders;
        if (writeComponents) {
            requestedOrders.resize(polynomialOrder);
            std::iota(requestedOrders.begin(),
                      requestedOrders.end(),
                      std::uint8_t(1));
        } else {
            requestedOrders.push_back(0);
        }

        // Allocate memory for the output values.
        const std::size_t pointCount = coordinates.size() / Dimension;
        std::vector<std::span<const Scalar>> input;
        input.reserve(fieldCoefficients.size());
        std::transform(fieldCoefficients.begin(),
                       fieldCoefficients.end(),
                       std::back_inserter(input),
                       [](const auto& rPair) { return rPair.second; });

        std::vector<Scalar> outputBuffer(fieldCoefficients.size() *
                                         fieldComponentCount *
                                         requestedOrders.size() * pointCount);
        std::vector<std::span<Scalar>> output;
        output.reserve(fieldCoefficients.size());
        for (std::size_t iField = 0ul; iField < fieldCoefficients.size();
             ++iField)
            output.emplace_back(
                outputBuffer.data() + iField * fieldComponentCount *
                                          requestedOrders.size() * pointCount,
                fieldComponentCount * requestedOrders.size() * pointCount);

        // Perform the interpolation.
        AnsatzSpacePostprocessor<Ansatz> postprocessor(maybeNanReplacement);
        postprocessor.interpolate(
            Kernel<Dimension, Scalar>::cast<PhysicalCoordinate<Scalar>>(
                coordinates),
            rMesh,
            rAssembler,
            rBVH,
            input,
            fieldComponentCount,
            writeComponents,
            requestedOrders,
            output,
            rThreads);

        for (std::size_t iField = 0ul; iField < fieldCoefficients.size();
             ++iField) {
            std::string fieldName = fieldCoefficients[iField].first;
            if (writeComponents)
                fieldName += "-components";
            rIO.writeFieldVariables<Scalar>(
                groupName,
                {{fieldName,
                  {fieldComponentCount * requestedOrders.size()},
                  output[iField]}});
        } // for iField

        // If components were requested, they need to be summed up
        // to output the complete field as well.
        if (writeComponents) {
            for (std::size_t iField = 0ul; iField < fieldCoefficients.size();
                 ++iField) {
                const std::size_t itemCount =
                    output[iField].size() / requestedOrders.size();
                for (std::size_t iItem = 0ul; iItem < itemCount; ++iItem) {
                    output[iField][iItem] = std::accumulate(
                        output[iField].begin() + requestedOrders.size() * iItem,
                        output[iField].begin() +
                            requestedOrders.size() * (iItem + 1),
                        Scalar(0));
                } // for iItem

                rIO.writeFieldVariables<Scalar>(
                    groupName,
                    {{fieldCoefficients[iField].first,
                      {fieldComponentCount},
                      {output[iField].data(), itemCount}}});
            } // for iField
        } // if writeComponents
    CIE_END_EXCEPTION_TRACING
}

void postprocess(std::span<const Scalar> meshBase,
                 std::span<const Scalar> meshLengths,
                 linalg::CSRView<Scalar, int> lhs,
                 std::span<const Scalar> solution,
                 std::span<const Scalar> rhs,
                 std::span<const Scalar> load,
                 std::span<const Scalar> residualIndicators,
                 std::span<const std::uint8_t> adaptationMarks,
                 Ref<const Mesh> rMesh,
                 Ref<const BVH> rBVH,
                 std::span<const BoundarySegment> boundarySegments,
                 Ref<const Assembler> rAssembler,
                 Ref<const cie::io::JSONObject> rConfiguration,
                 Ref<mp::ThreadPoolBase> rThreads) {
    CIE_BEGIN_EXCEPTION_TRACING
        using Postprocessor = AnsatzSpacePostprocessor<Ansatz>;

        // Validate the input fields once. The interpolation is linear and assumes
        // finite inputs; if these are finite, the results are expected to be
        // finite as well.
        Postprocessor::validateFinite(solution, "state");
        Postprocessor::validateFinite(load, "load");
        Postprocessor::validateFinite(rhs, "rhs");

        // Compute the residual.
        std::vector<Scalar> residual(rhs.begin(), rhs.end());
        {
            Eigen::Map<const Eigen::SparseMatrix<Scalar, Eigen::RowMajor, int>>
                lhsAdaptor(lhs.rowCount(),
                           lhs.columnCount(),
                           lhs.entries().size(),
                           lhs.rowExtents().data(),
                           lhs.columnIndices().data(),
                           lhs.entries().data());
            Eigen::Map<const Eigen::Matrix<Scalar, Eigen::Dynamic, 1>>
                solutionAdaptor(solution.data(), solution.size());
            Eigen::Map<Eigen::Matrix<Scalar, Eigen::Dynamic, 1>>
                residualAdaptor(residual.data(), residual.size());
            residualAdaptor.noalias() -= lhsAdaptor * solutionAdaptor;
        }

        // Global hierarchical DoF orders for component output.
        const std::uint8_t fieldComponentCount =
            getFieldComponentCount(rMesh, rAssembler);
        const ComponentDofLayout dofLayout(rMesh.dofOrders().size(),
                                           fieldComponentCount);
        const auto dofOrders = dofLayout.expandOrders(rMesh.dofOrders());

        // Define which polynomial components of the solution we request.
        // In this case, all of them.
        std::vector<std::uint8_t> requestedOrders(polynomialOrder);
        std::iota(
            requestedOrders.begin(), requestedOrders.end(), std::uint8_t(1));

        {
            cie::io::VTKHDF::Output io;
            const auto discretizationConfig =
                rConfiguration["discretization"]["postprocessing"];
            const auto maybeDiscretizationReplaceNans =
                parseReplaceNans(discretizationConfig["replace-nans"]);

            // Write the mesh.
            io.writeCells("cells", rMesh.cells());

            if (!residualIndicators.empty() || !adaptationMarks.empty()) {
                CIE_CHECK(residualIndicators.size() == rMesh.cells().size(),
                          "Expected one residual indicator per leaf cell")
                CIE_CHECK(adaptationMarks.size() == rMesh.cells().size(),
                          "Expected one adaptation mark per leaf cell")
                io.writeCellVariables<Scalar>(
                    "cells", {{"residual-indicator", {1}, residualIndicators}});
                io.writeCellVariables<std::uint8_t>(
                    "cells", {{"adaptation-mark", {1}, adaptationMarks}});
            }

            std::vector<std::size_t> refinementLevels;
            std::vector<unsigned> polynomialOrders;
            refinementLevels.reserve(rMesh.cells().size());
            polynomialOrders.reserve(rMesh.cells().size());
            for (Ref<const Cell> rCell : rMesh.cells()) {
                refinementLevels.push_back(
                    rMesh.forest().getLevel(rCell.treeCell()));
                polynomialOrders.push_back(
                    rMesh.forest().getDegree(rCell.treeCell()));
            }
            io.writeCellVariables<std::size_t>(
                "cells", {{"refinement-level", {1}, refinementLevels}});
            io.writeCellVariables<unsigned>(
                "cells", {{"polynomial-order", {1}, polynomialOrders}});

            // Write solution, load and residual.
            {
                std::vector<std::pair<std::string, std::span<const Scalar>>>
                    fieldCoefficients;
                if (discretizationConfig["state"].as<bool>())
                    fieldCoefficients.emplace_back("state", solution);
                if (discretizationConfig["load"].as<bool>())
                    fieldCoefficients.emplace_back("load", load);
                if (discretizationConfig["residual"].as<bool>())
                    fieldCoefficients.emplace_back("residual", residual);

                // Per-order components, mirroring the scatter output.
                if (discretizationConfig["write-components"].as<bool>()) {
                    std::vector<std::vector<Scalar>> componentStorage;
                    componentStorage.reserve(fieldCoefficients.size());
                    for (const auto& rField : fieldCoefficients)
                        componentStorage.push_back(splitFieldComponents(
                            rField.second, dofOrders, requestedOrders));

                    std::vector<std::pair<std::string, std::span<const Scalar>>>
                        componentFields;
                    componentFields.reserve(componentStorage.size());
                    for (std::size_t iField = 0ul;
                         iField < componentStorage.size();
                         ++iField)
                        componentFields.emplace_back(
                            fieldCoefficients[iField].first + "-components",
                            componentStorage[iField]);

                    io.writeFieldVariables<Scalar>("cells",
                                                   rMesh,
                                                   rMesh.cells(),
                                                   rAssembler,
                                                   componentFields);
                } // if write-components

                io.writeFieldVariables<Scalar>("cells",
                                               rMesh,
                                               rMesh.cells(),
                                               rAssembler,
                                               fieldCoefficients);
            }

            // Write cell IDs.
            if (discretizationConfig["cell-id"].as<bool>()) {
                std::vector<std::size_t> buffer;
                buffer.reserve(rMesh.cells().size());
                for (Ref<const Cell> rCell : rMesh.cells()) {
                    buffer.push_back(rCell.id());
                }
                io.writeCellVariables<std::size_t>("cells",
                                                   {{"id", {1}, buffer}});
            }

            // Write DoF IDs. Variable per-element ansatz sizes are padded
            // to the maximum width using the invalid sentinel.
            if (discretizationConfig["dof-id"].as<bool>()) {
                std::size_t maxAnsatzSize = 0ul;
                for (Ref<const Cell> rCell : rMesh.cells())
                    maxAnsatzSize = std::max<std::size_t>(
                        maxAnsatzSize, rAssembler.denseDofs(rCell.id()).size());

                std::vector<std::size_t> buffer;
                buffer.reserve(rMesh.cells().size() * maxAnsatzSize);
                for (Ref<const Cell> rCell : rMesh.cells()) {
                    const auto rDoFIDs = rAssembler.denseDofs(rCell.id());
                    buffer.insert(buffer.end(), rDoFIDs.begin(), rDoFIDs.end());
                    buffer.resize(buffer.size() +
                                      (maxAnsatzSize - rDoFIDs.size()),
                                  std::numeric_limits<std::size_t>::max());
                } // for rCell
                io.writeCellVariables<std::size_t>(
                    "cells", {{"DoFs", {maxAnsatzSize}, buffer}});
            }

            // Write triangulated domains.
            std::size_t iTesselatedDomain = 0ul;
            for (const auto domainConfig : rConfiguration["domains"]) {
                if (domainConfig["type"].as<std::string>() == "default")
                    continue;
                const auto& [rDomainID, rTriangles] =
                    rMesh.domainTriangles()[iTesselatedDomain++];

                // Write triangulation.
                const std::string domainName =
                    std::format("domain-{}", rDomainID);
                io.writeSTL<Scalar, Dimension>(domainName, rTriangles);

                std::vector<std::pair<std::string, std::span<const Scalar>>>
                    fieldCoefficients;
                if (domainConfig["postprocessing"]["state"].as<bool>())
                    fieldCoefficients.emplace_back("state", solution);
                if (domainConfig["postprocessing"]["load"].as<bool>())
                    fieldCoefficients.emplace_back("load", load);
                if (domainConfig["postprocessing"]["residual"].as<bool>())
                    fieldCoefficients.emplace_back("residual", residual);

                const auto maybeReplaceNans = parseReplaceNans(
                    domainConfig["postprocessing"]["replace-nans"]);
                scatter(io,
                        domainName,
                        rTriangles,
                        fieldCoefficients,
                        rMesh,
                        rBVH,
                        rAssembler,
                        domainConfig["postprocessing"]["write-components"]
                            .as<bool>(),
                        maybeReplaceNans,
                        rThreads);
            } // for rDomain, rTriangles in rMesh.domainTriangles()

            // Write dirichlet constraints.
            {
                std::vector<Scalar> segmentPoints(boundarySegments.size() * 2 *
                                                  Dimension);
                std::vector<Scalar> segmentStates(boundarySegments.size() * 2);
                for (std::size_t iSegment = 0ul;
                     iSegment < boundarySegments.size();
                     ++iSegment) {
                    std::copy_n(boundarySegments[iSegment].data(),
                                Dimension,
                                segmentPoints.data() +
                                    iSegment * 2 * Dimension);
                    std::copy_n(boundarySegments[iSegment].data() + Dimension,
                                Dimension,
                                segmentPoints.data() +
                                    iSegment * 2 * Dimension + Dimension);
                    std::copy_n(boundarySegments[iSegment].data() + Dimension +
                                    Dimension,
                                2,
                                segmentStates.data() + iSegment * 2);
                }
                io.writeSegments<Scalar, Dimension>("dirichlet-1d",
                                                    segmentPoints);
                io.writeFieldVariables<Scalar>(
                    "dirichlet-1d", {{"prescribed-state", {1}, segmentStates}});

                const auto constraintConfig =
                    rConfiguration["dirichlet-1d"]["postprocessing"];
                const auto maybeReplaceNans =
                    parseReplaceNans(constraintConfig["replace-nans"]);
                std::vector<std::pair<std::string, std::span<const Scalar>>>
                    fieldCoefficients;
                if (constraintConfig["state"].as<bool>())
                    fieldCoefficients.emplace_back("state", solution);
                if (constraintConfig["load"].as<bool>())
                    fieldCoefficients.emplace_back("load", load);
                if (constraintConfig["residual"].as<bool>())
                    fieldCoefficients.emplace_back("residual", residual);
                scatter(io,
                        "dirichlet-1d",
                        segmentPoints,
                        fieldCoefficients,
                        rMesh,
                        rBVH,
                        rAssembler,
                        constraintConfig["write-components"].as<bool>(),
                        maybeReplaceNans,
                        rThreads);
            }

            // Pointwise sampling.
            {
                auto logBlock =
                    utils::LoggerSingleton::get().newBlock("scatter");

                // Parse configuration.
                std::array<std::size_t, Dimension> scatterResolution;

                {
                    const auto resolutionConfig =
                        discretizationConfig["resolution"];
                    if (resolutionConfig.is<std::size_t>() ||
                        resolutionConfig.is<double>()) {
                        std::fill(scatterResolution.begin(),
                                  scatterResolution.end(),
                                  resolutionConfig.as<std::size_t>());
                    } else {
                        const auto resolution =
                            resolutionConfig.as<std::vector<std::size_t>>();
                        CIE_CHECK(
                            resolution.size() == Dimension,
                            std::format("expecting an array of size {}, but "
                                        "got one with {} items",
                                        Dimension,
                                        resolution.size()))
                        std::copy(resolution.begin(),
                                  resolution.end(),
                                  scatterResolution.begin());
                    }
                }

                std::array<Scalar, Dimension> postprocessDelta;
                for (std::size_t iDimension = 0ul; iDimension < Dimension;
                     ++iDimension)
                    postprocessDelta[iDimension] =
                        meshLengths[iDimension] /
                        (scatterResolution[iDimension] - 1);
                Postprocessor::validateFinite(
                    std::span<const Scalar>(postprocessDelta),
                    "postprocess delta");

                const std::size_t sampleCount =
                    std::accumulate(scatterResolution.begin(),
                                    scatterResolution.end(),
                                    1ul,
                                    std::multiplies<std::size_t>());
                std::vector<Scalar> sampleCoordinates(sampleCount * Dimension);

                // Sample the bounding box on a regular grid. The cell
                // containing each sample is resolved by the scatter
                // postprocessor, which needs the cell's ansatz anyway.
                for (std::size_t iSample = 0ul; iSample < sampleCount;
                     ++iSample) {
                    const std::size_t iSampleY = iSample / scatterResolution[0];
                    const std::size_t iSampleX =
                        iSample - iSampleY * scatterResolution[0];
                    const auto physicalCoordinates =
                        Kernel<Dimension, Scalar>::cast<
                            PhysicalCoordinate<Scalar>>(
                            std::span<Scalar, Dimension>{
                                sampleCoordinates.data() + iSample * Dimension,
                                Dimension});
                    physicalCoordinates[0] =
                        meshBase[0] + iSampleX * postprocessDelta[0];
                    physicalCoordinates[1] =
                        meshBase[1] + iSampleY * postprocessDelta[1];
                }

                io.writePointCloud<Scalar, Dimension>(
                    "scatter", sampleCoordinates, scatterResolution);
                std::vector<std::pair<std::string, std::span<const Scalar>>>
                    fieldCoefficients;
                if (discretizationConfig["state"].as<bool>())
                    fieldCoefficients.emplace_back("state", solution);
                if (discretizationConfig["load"].as<bool>())
                    fieldCoefficients.emplace_back("load", load);
                if (discretizationConfig["residual"].as<bool>())
                    fieldCoefficients.emplace_back("residual", residual);
                scatter(io,
                        "scatter",
                        sampleCoordinates,
                        fieldCoefficients,
                        rMesh,
                        rBVH,
                        rAssembler,
                        discretizationConfig["write-components"].as<bool>(),
                        maybeDiscretizationReplaceNans,
                        rThreads);
            }
        }
    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem
