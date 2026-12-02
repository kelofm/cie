#pragma once

// --- FEM Includes ---
#include "packages/utilities/inc/IntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/io/inc/json.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- STL Includes ---
#include <vector>
#include <memory>

namespace cie::fem {

template <unsigned Dim, class TIntegrand, class TQuadraturePointData = void>
class IntegrandProcessorFactory {
    public:
    using Processor = IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData>;

    struct WorkPackage {
        std::unique_ptr<Processor> pProcessor;
        std::array<std::size_t, 2> range;
    }; // struct WorkPackage

    [[nodiscard]] virtual std::vector<WorkPackage>
    make(std::size_t cellCount,
         Ref<cie::io::JSONObject> rConfiguration,
         OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {}) const;

    [[nodiscard]] virtual cie::io::JSONObject makeSchema() const;
}; // class IntegrandProcessorFactory

} // namespace cie::fem
