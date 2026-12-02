// --- Internal Includes ---
#include "poisson2D/integration.hpp"

// --- FEM Includes ---
#include "packages/integrands/inc/LinearIsotropicStiffnessIntegrand.hpp"
#include "packages/integrands/inc/ScaledMultiMaterialIntegrand.hpp"
#include "packages/utilities/inc/IntegrandProcessor.hpp"
#include "packages/utilities/inc/SYCLIntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/logging/inc/LogBlock.hpp"
#include "packages/logging/inc/LoggerSingleton.hpp"

// --- STL Includes ---
#include <ranges>

namespace cie::fem {

void integrateStiffness(Ref<const Mesh> rMesh,
                        std::span<const Cell> cells,
                        Ref<const Assembler> rAssembler,
                        linalg::CSRView<Scalar, int> lhs,
                        Ref<const cie::io::JSONObject> rConfiguration,
                        Ref<mp::ThreadPoolBase> rThreads) {
    auto logBlock =
        utils::LoggerSingleton::get().newBlock("integrate stiffness matrix");
    const std::size_t quadratureBatchSize =
        rConfiguration["batch-size"].as<std::size_t>();

    using IntegrandBase =
        LinearIsotropicStiffnessIntegrand<Ansatz::Derivative, SpatialTransform>;
    using Integrand = ScaledMultiMaterialIntegrand<IntegrandBase, Scalar, 2>;

    std::vector<
        std::unique_ptr<IntegrandProcessor<Dimension, Integrand, Scalar>>>
        integrandProcessors;
    std::vector<std::size_t> partitions;
    partitions.push_back(0ul);

    const std::string integrandProcessorDeviceName =
        rConfiguration["device"].as<std::string>();

    CIE_BEGIN_EXCEPTION_TRACING
#ifdef CIE_ENABLE_SYCL
    if (integrandProcessorDeviceName == "sycl") {
        auto logBlock =
            utils::LoggerSingleton::get().newBlock("discover SYCL devices");
        // Prefer accelerators, but fall back to host devices so that
        // enabling SYCL does not silently skip the integration on
        // machines without a GPU backend.
        std::vector<sycl::device> devices =
            sycl::device::get_devices(sycl::info::device_type::gpu);
        if (devices.empty()) {
            devices = sycl::device::get_devices(sycl::info::device_type::cpu);
            if (!devices.empty())
                std::cout << "no SYCL GPU found; falling back to host device(s)"
                          << std::endl;
        }
        CIE_CHECK(!devices.empty(), "no SYCL devices available for integration")
        for (const auto& device : devices) {
            std::cout << device.get_info<sycl::info::device::name>()
                      << std::endl;
        } // for device
        for (const auto& device : devices) {
            partitions.push_back(
                std::min(partitions.back() + cells.size() / devices.size(),
                         cells.size()));
            integrandProcessors.emplace_back(
                std::make_unique<
                    SYCLIntegrandProcessor<Dimension, Integrand, Scalar>>(
                    std::make_shared<sycl::queue>(device)));
        } // for device in devices
        partitions.back() = cells.size();
    } else if (integrandProcessorDeviceName == "host") {
        partitions.push_back(cells.size());
        if (rThreads.size() == 1) {
            integrandProcessors.emplace_back(
                std::make_unique<
                    IntegrandProcessor<Dimension, Integrand, Scalar>>());
        } else {
            integrandProcessors.emplace_back(
                std::make_unique<
                    ParallelIntegrandProcessor<Dimension, Integrand, Scalar>>(
                    rThreads));
        }
    } else
        CIE_THROW(Exception,
                  std::format("unsupported device \"{}\" for integration",
                              integrandProcessorDeviceName))
#else
    CIE_CHECK(integrandProcessorDeviceName == "host",
              std::format("unsupported device \"{}\" for integration",
                          integrandProcessorDeviceName))
    partitions.push_back(cells.size());
    if (rThreads.size() == 1) {
        if (2 <= rConfiguration["verbosity"].as<int>())
            std::cout << "processing integrands on 1 host thread\n";
        integrandProcessors.emplace_back(
            std::make_unique<
                IntegrandProcessor<Dimension, Integrand, Scalar>>());
    } else {
        if (2 <= rConfiguration["verbosity"].as<int>())
            std::cout << "processing integrands on " << rThreads.size()
                      << " host threads\n";
        integrandProcessors.emplace_back(
            std::make_unique<
                ParallelIntegrandProcessor<Dimension, Integrand, Scalar>>(
                rThreads));
    }
#endif
    CIE_END_EXCEPTION_TRACING

    CIE_CHECK(integrandProcessors.size() + 1ul == partitions.size(),
              "no integrand processor was created for the selected device")

    CIE_BEGIN_EXCEPTION_TRACING
    const auto quadratureRuleFactory = [&rMesh](Ref<const Cell> rCell) {
        return rMesh.makeQuadratureRule(rCell);
    };

    const auto makeTrackedAnsatzDerivative =
        [](Ref<const Ansatz> rAnsatz,
           Ref<AllocatorStats> rAllocationStats) -> Ansatz::Derivative {
        TrackedStandardAllocator<Scalar> scalarAllocator(
            std::allocator<Scalar>(), rAllocationStats);
        TrackedStandardAllocator<Basis> basisAllocator(std::allocator<Basis>(),
                                                       rAllocationStats);
        std::array<typename Ansatz::AnsatzSet, Dimension> sets;
        for (unsigned iAxis = 0u; iAxis < Dimension; ++iAxis) {
            sets[iAxis] = typename Ansatz::AnsatzSet(basisAllocator);
            const auto basisFunctions = rAnsatz.ansatzSet(iAxis);
            sets[iAxis].reserve(basisFunctions.size());
            for (Ref<const Basis> rBasis : basisFunctions)
                sets[iAxis].emplace_back(rBasis.coefficients(),
                                         scalarAllocator);
        }
        return typename Ansatz::Derivative(std::move(sets), basisAllocator);
    };

    const auto integrandFactory =
        [&rMesh, &makeTrackedAnsatzDerivative](
            Ref<const Cell> rCell,
            Ref<AllocatorStats> rAllocationStats) -> Integrand {
        CIE_CHECK(rMesh.domainMap().size() == 2, "")
        std::span<const std::pair<Mesh::DomainData, Scalar>, 2> domainData(
            rMesh.domainMap().data(), 2);
        return Integrand(
            IntegrandBase(rCell.data(),
                          makeTrackedAnsatzDerivative(
                              rMesh.ansatz(rCell.ansatzID()), rAllocationStats),
                          rCell.makeJacobian()),
            domainData);
    };

    const auto integralSink = [&lhs, &rAssembler, &rThreads, &rMesh](
                                  std::span<const VertexID> cellIDs,
                                  std::span<const Scalar> results) {
        std::vector<std::size_t> resultOffsets(cellIDs.size() + 1ul, 0ul);
        std::vector<std::size_t> localSizes(cellIDs.size());

        for (std::size_t iCell = 0ul; iCell < cellIDs.size(); ++iCell) {
            const auto& rCell = rMesh.cell(cellIDs[iCell]);
            localSizes[iCell] = rMesh.ansatz(rCell.ansatzID()).size();
            resultOffsets[iCell + 1] =
                resultOffsets[iCell] + localSizes[iCell] * localSizes[iCell];
        } // for iCell

        CIE_CHECK(resultOffsets.back() == results.size(),
                  "Integrand output does not match the batch's local systems")

        mp::ParallelFor<std::size_t>(rThreads).execute(
            cellIDs.size(),
            [&lhs, &rAssembler, cellIDs, results, &resultOffsets, &localSizes](
                std::size_t iCell) {
                const std::size_t localSize = localSizes[iCell];
                rAssembler.addContribution<tags::SMP, int>(
                    std::span<const Scalar>(results.data() +
                                                resultOffsets[iCell],
                                            localSize * localSize),
                    cellIDs[iCell],
                    lhs.rowExtents(),
                    lhs.columnIndices(),
                    lhs.entries());
            });
    };

    IntegrandProcessor<Dimension, Integrand, Scalar>::Properties
        executionProperties{.integrandBatchSize = quadratureBatchSize,
                            .verbosity = rConfiguration["verbosity"].as<int>()};
    const auto maxTileSizes = rConfiguration["max-tile-sizes"];
    if (!maxTileSizes.is<std::nullptr_t>()) {
        for (std::size_t iDimension = 0ul; iDimension < maxTileSizes.size();
             ++iDimension) {
            if (maxTileSizes[iDimension].is<std::nullptr_t>())
                continue;
            CIE_CHECK(iDimension < executionProperties.maxTileSizes.size(),
                      "Too many entries in \"max-tile-sizes\" for the "
                      "integrand context")
            executionProperties.maxTileSizes[iDimension] =
                maxTileSizes[iDimension].as<std::size_t>();
        }
    }

    {
        std::vector<std::thread> jobs;
        jobs.reserve(integrandProcessors.size());
        for (std::size_t iPartition = 0ul;
             iPartition < integrandProcessors.size();
             ++iPartition) {
            jobs.emplace_back([&, iPartition]() {
                integrandProcessors[iPartition]->process(
                    std::span<const Cell>(
                        cells.begin() + partitions[iPartition],
                        cells.begin() + partitions[iPartition + 1]),
                    quadratureRuleFactory,
                    integrandFactory,
                    integralSink,
                    executionProperties);
            });
        }
        for (Ref<std::thread> rJob : jobs)
            rJob.join();
        jobs.clear();
    }
    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem
