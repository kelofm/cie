#pragma once

// --- Utility Includes ---
#include "packages/concurrency/inc/sycl.hpp"

// --- FEM Includes ---
#include "packages/utilities/inc/IntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Traits.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

namespace cie::fem {

#ifdef CIE_ENABLE_SYCL
template <unsigned Dim,
          maths::SliceableExpression TIntegrand,
          class TQuadraturePointData = void>
class SYCLIntegrandProcessor
    : public IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData> {
    public:
    /// @brief Construct a processor evaluating integrands in SYCL kernels.
    /// @param pQueue Queue to submit the kernels to.
    SYCLIntegrandProcessor(std::shared_ptr<sycl::queue> pQueue);

    ~SYCLIntegrandProcessor();

    protected:
    using Base = IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData>;

    void execute(std::span<typename TIntegrand::Value> output,
                 Ref<const typename Base::Properties> rExecutionProperties,
                 Ref<const AllocatorStats> rAllocationStats) override;

    struct Impl;
    std::unique_ptr<Impl> _pSYCLImpl;
}; // class SYCLIntegrandProcessor
#endif // CIE_ENABLE_SYCL

} // namespace cie::fem

#include "packages/utilities/impl/SYCLIntegrandProcessor_impl.hpp"
