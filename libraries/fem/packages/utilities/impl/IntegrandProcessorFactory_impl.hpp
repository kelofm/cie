#pragma once

// --- FEM Includes ---
#include "packages/utilities/inc/IntegrandProcessorFactory.hpp"
#include "packages/utilities/inc/SYCLIntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/logging/inc/LogBlock.hpp"

// --- STL Includes ---
#include <optional>

namespace cie::fem {

template <unsigned D, class TI, class TQD>
std::vector<typename IntegrandProcessorFactory<D, TI, TQD>::WorkPackage>
IntegrandProcessorFactory<D, TI, TQD>::make(
    std::size_t cellCount,
    Ref<cie::io::JSONObject> rConfiguration,
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) const {
    std::vector<WorkPackage> packages;

    CIE_BEGIN_EXCEPTION_TRACING
        cie::io::JSONSchema schema(this->makeSchema());
        schema.validateAndFillDefaults(rConfiguration);
    CIE_END_EXCEPTION_TRACING

    CIE_BEGIN_EXCEPTION_TRACING
        const std::string processorDevice =
            rConfiguration["device"].as<std::string>();

        const int verbosity = rConfiguration["verbosity"].as<int>();

#ifdef CIE_ENABLE_SYCL
        if (processorDevice == "sycl") {
            std::optional<utils::LogBlock> maybeLogBlock;
            if (2 <= verbosity)
                maybeLogBlock.emplace(utils::LoggerSingleton::get().newBlock(
                    "discover SYCL devices"));

            // Prefer accelerators, but fall back to host devices so that
            // enabling SYCL does not silently skip the integration on
            // machines without a GPU backend.
            std::vector<sycl::device> devices =
                sycl::device::get_devices(sycl::info::device_type::gpu);
            if (devices.empty()) {
                devices =
                    sycl::device::get_devices(sycl::info::device_type::cpu);
                if (!devices.empty())
                    std::cout << "no SYCL GPU found; falling back to host "
                                 "device(s)\n";
            }

            CIE_CHECK(!devices.empty(),
                      "no SYCL devices available for integration")

            for (const auto& device : devices) {
                if (3 <= verbosity)
                    std::cout << std::format(
                        "{}\n", device.get_info<sycl::info::device::name>());

                const std::size_t iLastCell =
                    packages.empty() ? 0ul : packages.back().range.back();

                packages.emplace_back(WorkPackage{
                    .pProcessor =
                        std::make_unique<SYCLIntegrandProcessor<D, TI, TQD>>(
                            std::make_shared<sycl::queue>(device)),
                    .range{iLastCell,
                           std::min(iLastCell + cellCount / devices.size(),
                                    cellCount)}});
            } // for device in devices

            packages.back().range.back() = cellCount;

        } else if (processorDevice == "host") {
            if (!rMaybeThreads.has_value() ||
                rMaybeThreads.value().size() == 1) {
                packages.emplace_back(WorkPackage{
                    .pProcessor =
                        std::make_unique<IntegrandProcessor<D, TI, TQD>>(),
                    .range = {0ul, cellCount}});
            } else {
                packages.emplace_back(
                    WorkPackage{.pProcessor = std::make_unique<
                                    ParallelIntegrandProcessor<D, TI, TQD>>(),
                                .range = {0ul, cellCount}});
            }
        } else
            CIE_THROW(Exception,
                      std::format("unsupported device \"{}\" for integration",
                                  processorDevice))
#else

#endif
    CIE_END_EXCEPTION_TRACING
}

template <unsigned D, class TI, class TQD>
cie::io::JSONObject IntegrandProcessorFactory<D, TI, TQD>::makeSchema() const {
    cie::io::JSONObject schema = std::string{R"({
        "$id" : "cie/fem/integrand-processor-factory",
        "type" : "object",
        "description" : "Settings related to the construction of integrand processors.",
        "properties" : {
            "device" : {
                "type" : "string",
                "enum" : ["host"],
                "default" : "host"
            },
            "verbosity" : {
                "type" : "integer",
                "minimum" : 0,
                "maximum" : 4,
                "default" : 1,
                "description" : "Logging level (0 - none, 1 - warnings, 2 - summaries, 3 - iteration summaries, 4 - debug)."
            }
        }
    })"};

#ifdef CIE_ENABLE_SYCL
    schema["properties"]["device"]["enum"].push_back(std::string{"sycl"});
#endif
}

} // namespace cie::fem
