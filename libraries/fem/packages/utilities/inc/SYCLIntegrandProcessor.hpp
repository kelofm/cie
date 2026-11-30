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
    /// @param pIntegrandMemoryStats Statistics object shared with the allocators
    ///        the integrand factory constructs the integrands with. It is used to
    ///        measure the dynamic memory footprint of each integrand, based on
    ///        which device memory is budgeted. Required for (and only used with)
    ///        dynamically sized integrands; the stats must not be shared with
    ///        integrand construction happening concurrently on other threads.
    SYCLIntegrandProcessor(std::shared_ptr<sycl::queue> pQueue,
                           Ptr<AllocatorStats> pIntegrandMemoryStats = nullptr);

    ~SYCLIntegrandProcessor();

    protected:
    using Base = IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData>;

    void
    execute(std::span<typename TIntegrand::Value> output,
            Ref<const typename Base::Properties> rExecutionProperties) override;

    struct Impl;
    std::unique_ptr<Impl> _pSYCLImpl;
}; // class SYCLIntegrandProcessor
#endif // CIE_ENABLE_SYCL

} // namespace cie::fem

#include "packages/utilities/impl/SYCLIntegrandProcessor_impl.hpp"
