#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Expression.hpp"
#include "packages/maths/inc/HyperSlab.hpp"
#include "packages/numeric/inc/QuadraturePointFactory.hpp"

// --- Utility Includes ---
#include "packages/compile_time/packages/concepts/inc/functional.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

// --- STL Includes ---
#include <array>
#include <span>
#include <memory>
#include <optional>

namespace cie::fem {

/// @brief A factory constructing an integrand for a cell.
/// @details Factories may either ignore allocation tracking or accept the
///          processor's allocation tracker to have their tracked allocations
///          measured. The latter is required for dynamically sized integrands
///          offloaded to SYCL.
template <class TFactory, class TIntegrand, class TCell>
concept IntegrandFactoryLike =
    concepts::FunctionWithSignature<TFactory, TIntegrand, Ref<const TCell>> ||
    concepts::FunctionWithSignature<TFactory,
                                    TIntegrand,
                                    Ref<const TCell>,
                                    Ref<AllocatorStats>>;

template <unsigned Dim,
          maths::SliceableExpression TIntegrand,
          class TQuadraturePointData = void>
class IntegrandProcessor {
    public:
    static inline constexpr unsigned Dimension = Dim;

    using ContextTiling = Tiling<TIntegrand::Context::Dimension,
                                 typename TIntegrand::Context::Value>;

    struct Properties {
        std::optional<std::size_t> integrandBatchSize;
        std::optional<std::uint8_t> verbosity;
        /// Maximum tile extent for each Context axis; an empty optional means unbounded.
        std::array<std::optional<std::size_t>, TIntegrand::Context::Dimension>
            maxTileSizes{};
    };

    IntegrandProcessor();

    explicit IntegrandProcessor(
        RightRef<std::unique_ptr<ContextTiling>> rpTiling);

    virtual ~IntegrandProcessor();

    /// @details If a cell has an `activeContext()` method returning either Context or InContext,
    ///          that context is tiled. Otherwise the complete context bounds are used. Each input
    ///          context is tiled independently and all tile combinations are evaluated.
    template <CellLike TCell,
              QuadratureRuleFactoryLike<TCell, TQuadraturePointData>
                  TQuadratureRuleFactory,
              IntegrandFactoryLike<TIntegrand, TCell> TIntegrandFactory,
              concepts::FunctionWithSignature<
                  void,
                  std::span<const VertexID>,
                  std::span<const typename TIntegrand::Value>> TIntegralSink>
    void process(std::span<const TCell> cells,
                 Ref<const TQuadratureRuleFactory> rQuadratureRuleFactory,
                 TIntegrandFactory&& rIntegrandFactory,
                 TIntegralSink&& rIntegralSink,
                 Ref<const Properties> rExecutionProperties);

    virtual std::unique_ptr<Properties> makeDefaultProperties() const;

    protected:
    virtual void execute(std::span<typename TIntegrand::Value> output,
                         Ref<const Properties> rExecutionProperties,
                         Ref<const AllocatorStats> rAllocationStats);

    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class IntegrandProcessor

template <unsigned Dim,
          maths::SliceableExpression TIntegrand,
          class TQuadraturePointData = void>
class ParallelIntegrandProcessor
    : public IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData> {
    public:
    ParallelIntegrandProcessor(Ref<mp::ThreadPoolBase> rThreads);

    private:
    using Base = IntegrandProcessor<Dim, TIntegrand, TQuadraturePointData>;

    void execute(std::span<typename TIntegrand::Value> output,
                 Ref<const typename Base::Properties> rExecutionProperties,
                 Ref<const AllocatorStats> rAllocationStats) override;

    Ptr<mp::ThreadPoolBase> _pThreads;
}; // class ParallelIntegrandProcessor

} // namespace cie::fem

#include "packages/utilities/impl/IntegrandProcessor_impl.hpp"
