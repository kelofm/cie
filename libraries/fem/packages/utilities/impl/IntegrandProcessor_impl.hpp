#pragma once

// help the language server
#include "packages/utilities/inc/IntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/concurrency/inc/ParallelFor.hpp"
#include "packages/io/inc/Serializer.hpp"
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

// --- STL Includes ---
#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <deque>
#include <format>
#include <limits>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <vector>

namespace cie::fem {

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
struct IntegrandProcessor<Dim, TIntegrand, TQD>::Impl {
    using QPoint = QuadraturePoint<Dimension, typename TIntegrand::Value, TQD>;
    using Context = typename TIntegrand::Context;
    using InContext = typename TIntegrand::InContext;
    using OutContext = typename TIntegrand::OutContext;

    static constexpr std::size_t InputCount = std::tuple_size_v<InContext>;

    struct Tile {
        InContext inContext;
        std::size_t iOutputMapBegin;
        std::size_t outputCount;
        std::size_t bufferSize;
    };

    struct Cell {
        TIntegrand integrand;
        VertexID cellID;
        std::size_t iQuadraturePointBegin;
        std::size_t quadraturePointCount;
        std::size_t iTileBegin;
        std::size_t tileCount;
        std::size_t iOutputBegin;
        std::size_t outputSize;
        std::size_t iWorkBegin;
        std::size_t iWorkEnd;
        /// Dynamic memory allocated while constructing the integrand, measured
        /// through the integrand allocators' shared AllocatorStats (0 if untracked).
        std::size_t integrandMemory;
        /// Number of dynamic allocations made while constructing the integrand.
        std::size_t integrandAllocationCount;
    };

    using ContextStorage = maths::BasisMaskStorage<Context::Dimension>;

    std::vector<Cell> cells;
    std::vector<Tile> tiles;
    std::vector<typename OutContext::Value> outputMap;
    std::vector<QPoint> quadraturePoints;
    /// Owns the bit storage of complete and tiled input masks. A deque keeps
    /// element addresses stable while masks are appended.
    std::deque<ContextStorage> contextStorage;
    std::unique_ptr<
        typename IntegrandProcessor<Dim, TIntegrand, TQD>::ContextTiling>
        pTiling;

    std::size_t assignWorkRanges() {
        std::size_t iWorkEnd = 0ul;
        for (auto& rCell : cells) {
            rCell.iWorkBegin = iWorkEnd;
            CIE_CHECK(rCell.tileCount == 0ul ||
                          rCell.quadraturePointCount <=
                              std::numeric_limits<std::size_t>::max() /
                                  rCell.tileCount,
                      "Tiled integrand work count overflow")
            const std::size_t cellWorkCount =
                rCell.quadraturePointCount * rCell.tileCount;
            CIE_CHECK(cellWorkCount <=
                          std::numeric_limits<std::size_t>::max() - iWorkEnd,
                      "Tiled integrand work count overflow")
            iWorkEnd += cellWorkCount;
            rCell.iWorkEnd = iWorkEnd;
        }
        return iWorkEnd;
    }
}; // struct IntegrandProcessor::Impl

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
IntegrandProcessor<Dim, TIntegrand, TQD>::IntegrandProcessor()
    : IntegrandProcessor([] {
        using Context = typename TIntegrand::Context;
        std::array<typename Context::Value, Context::Dimension> tileShape;
        tileShape.fill(std::numeric_limits<typename Context::Value>::max());
        return std::make_unique<ContextTiling>(tileShape);
    }()) {}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
IntegrandProcessor<Dim, TIntegrand, TQD>::IntegrandProcessor(
    RightRef<std::unique_ptr<ContextTiling>> rpTiling)
    : _pImpl(new Impl) {
    CIE_CHECK(rpTiling, "IntegrandProcessor requires a non-null tiling policy")
    _pImpl->pTiling = std::move(rpTiling);
}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
IntegrandProcessor<Dim, TIntegrand, TQD>::~IntegrandProcessor() = default;

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
template <CellLike TCell,
          QuadratureRuleFactoryLike<TCell, TQD> TQuadratureRuleFactory,
          IntegrandFactoryLike<TIntegrand, TCell> TIntegrandFactory,
          concepts::FunctionWithSignature<
              void,
              std::span<const VertexID>,
              std::span<const typename TIntegrand::Value>> TIntegralSink>
void IntegrandProcessor<Dim, TIntegrand, TQD>::process(
    std::span<const TCell> cells,
    Ref<const TQuadratureRuleFactory> rQuadratureRuleFactory,
    TIntegrandFactory&& rIntegrandFactory,
    TIntegralSink&& rIntegralSink,
    Ref<const Properties> rExecutionProperties) {
    using Context = typename TIntegrand::Context;
    using InContext = typename TIntegrand::InContext;
    using OutContext = typename TIntegrand::OutContext;

    CIE_BEGIN_EXCEPTION_TRACING

    AllocatorStats allocationStats;
    // Integrands constructed by the factory may retain allocators pointing to
    // the local tracker, so destroy them before the tracker goes out of scope
    // even if processing exits early.
    struct IntegrandCleanup {
        Impl* pImpl;

        ~IntegrandCleanup() { pImpl->cells.clear(); }
    }; // struct IntegrandCleanup
    const IntegrandCleanup integrandCleanup{_pImpl.get()};

    auto pDefaultProperties = this->makeDefaultProperties();
    const std::size_t batchSize =
        rExecutionProperties.integrandBatchSize.has_value()
            ? rExecutionProperties.integrandBatchSize.value()
            : pDefaultProperties->integrandBatchSize.value();
    CIE_CHECK(0ul < batchSize, "IntegrandProcessor batch size must be positive")

    const ContextTiling* pTiling = _pImpl->pTiling.get();
    std::unique_ptr<ContextTiling> pConfiguredTiling;
    const bool hasConfiguredTileSize =
        std::any_of(rExecutionProperties.maxTileSizes.begin(),
                    rExecutionProperties.maxTileSizes.end(),
                    [](const auto& rSize) { return rSize.has_value(); });
    if (hasConfiguredTileSize) {
        std::array<typename Context::Value, Context::Dimension> tileShape{};
        for (unsigned iDimension = 0u; iDimension < Context::Dimension;
             ++iDimension) {
            const std::size_t tileSize =
                rExecutionProperties.maxTileSizes[iDimension].value_or(
                    static_cast<std::size_t>(
                        std::numeric_limits<typename Context::Value>::max()));
            CIE_CHECK(0ul < tileSize &&
                          tileSize <= static_cast<std::size_t>(
                                          std::numeric_limits<
                                              typename Context::Value>::max()),
                      "Configured tile sizes must fit the integrand context "
                      "index type")
            tileShape[iDimension] =
                static_cast<typename Context::Value>(tileSize);
        }
        pConfiguredTiling = std::make_unique<ContextTiling>(tileShape);
        pTiling = pConfiguredTiling.get();
    }

    auto& rQuadraturePoints = _pImpl->quadraturePoints;
    auto& rCells = _pImpl->cells;
    auto& rTiles = _pImpl->tiles;
    auto& rOutputMap = _pImpl->outputMap;
    rCells.clear();
    rTiles.clear();
    rOutputMap.clear();
    _pImpl->contextStorage.clear();
    rQuadraturePoints.resize(batchSize);

    std::vector<VertexID> cellIDs;
    std::vector<typename TIntegrand::Value> output;
    std::size_t quadraturePointCount = 0ul;
    std::size_t outputSize = 0ul;

    const auto appendCellWork =
        [&](Ref<const TCell> rCell,
            TIntegrand&& rIntegrand,
            const std::size_t iQuadraturePointBegin,
            const std::size_t cellQuadraturePointCount,
            const std::size_t integrandMemory,
            const std::size_t integrandAllocationCount) -> void {
        // Create the complete input context used to determine the dense output shape.
        const auto contextBounds = rIntegrand.contextBounds();
        auto& rCompleteStorage =
            _pImpl->contextStorage.emplace_back(contextBounds);
        rCompleteStorage.setAll();
        InContext completeInContext;
        completeInContext.fill(rCompleteStorage.view());

        maths::BasisMaskArena arena;
        const OutContext completeOutContext =
            rIntegrand.outContext(completeInContext, arena);
        const std::size_t cellOutputSize = rIntegrand.size(completeInContext);
        CIE_CHECK(
            completeOutContext.count() == cellOutputSize,
            "A complete integrand context must map to its complete output")

        std::array<typename OutContext::Value, OutContext::Dimension>
            outputBounds{};
        for (unsigned iDimension = 0u; iDimension < OutContext::Dimension;
             ++iDimension) {
            CIE_CHECK(completeOutContext.offset()[iDimension] == 0,
                      "Complete output contexts must be zero-based")
            outputBounds[iDimension] = completeOutContext.shape()[iDimension];
        }
        arena.reset();

        // A cell may provide either one active mask (shared by each operand) or the
        // full operand-context array. If it does not expose activeContext(), preserve
        // the legacy behavior and activate the complete ansatz space.
        InContext activeInContext = completeInContext;
        if constexpr (requires { rCell.activeContext(); }) {
            using ActiveContext =
                std::remove_cvref_t<decltype(rCell.activeContext())>;
            if constexpr (std::is_same_v<ActiveContext, InContext>) {
                activeInContext = rCell.activeContext();
            } else if constexpr (std::is_same_v<ActiveContext, Context>) {
                activeInContext.fill(rCell.activeContext());
            } else {
                static_assert(std::is_same_v<ActiveContext, Context> ||
                                  std::is_same_v<ActiveContext, InContext>,
                              "Cell::activeContext() must return the integrand "
                              "Context or InContext");
            }
        }

        // Tile each input independently and evaluate every combination. This is
        // necessary for bilinear forms: a row tile paired with a different column
        // tile contributes an off-diagonal block. Tiling the bounding box and
        // intersecting it with the active mask keeps the per-tile output bounded
        // by the configured maximum tile sizes.
        std::array<std::vector<Context>, Impl::InputCount> axisTiles;
        for (std::size_t iInput = 0ul; iInput < Impl::InputCount; ++iInput) {
            const Context& rMask = activeInContext[iInput];
            std::array<typename Context::Value, 2 * Context::Dimension>
                regionData;
            for (unsigned iDimension = 0u; iDimension < Context::Dimension;
                 ++iDimension) {
                regionData[2 * iDimension] = rMask.offset()[iDimension];
                regionData[2 * iDimension + 1] =
                    rMask.offset()[iDimension] + rMask.shape()[iDimension];
            }
            const HyperSlab<Context::Dimension, typename Context::Value> region(
                regionData);

            const std::size_t rawTileCount = pTiling->count(region);
            std::vector<HyperSlab<Context::Dimension, typename Context::Value>>
                tileRegions(rawTileCount);
            CIE_CHECK(pTiling->tile(region, tileRegions),
                      "Failed to tile an active input context")

            axisTiles[iInput].reserve(rawTileCount);
            for (const auto& rTileRegion : tileRegions) {
                typename Context::Shape offset, shape;
                for (unsigned iDimension = 0u; iDimension < Context::Dimension;
                     ++iDimension) {
                    const auto begin = rTileRegion.data()[2 * iDimension];
                    const auto end = rTileRegion.data()[2 * iDimension + 1];
                    offset[iDimension] = begin;
                    shape[iDimension] = end - begin;
                }
                auto& rStorage = _pImpl->contextStorage.emplace_back(
                    maths::BasisMaskStorage<Context::Dimension>::slice(
                        rMask, offset, shape));
                if (rStorage.count() != 0ul)
                    axisTiles[iInput].push_back(rStorage.view());
            } // for rTileRegion
        } // for iInput

        const std::size_t iTileBegin = rTiles.size();
        InContext currentInContext;
        const auto appendTileCombination =
            [&](auto&& rSelf, const std::size_t iInput) -> void {
            if (iInput < Impl::InputCount) {
                for (const Context& rContext : axisTiles[iInput]) {
                    currentInContext[iInput] = rContext;
                    rSelf(rSelf, iInput + 1ul);
                }
                return;
            }

            const OutContext outContext =
                rIntegrand.outContext(currentInContext, arena);
            const std::size_t tileOutputCount =
                rIntegrand.size(currentInContext);
            CIE_CHECK(outContext.count() == tileOutputCount,
                      "A sliced integrand result must match its output mask")
            const std::size_t iOutputMapBegin = rOutputMap.size();
            rOutputMap.resize(iOutputMapBegin + tileOutputCount);
            const auto localMap =
                std::span<typename OutContext::Value>(rOutputMap)
                    .subspan(iOutputMapBegin, tileOutputCount);
            CIE_CHECK(outContext.expand(outputBounds, localMap),
                      "A sliced output mask lies outside the complete output")
            arena.reset();

            rTiles.push_back(typename Impl::Tile{
                .inContext = currentInContext,
                .iOutputMapBegin = iOutputMapBegin,
                .outputCount = tileOutputCount,
                .bufferSize = rIntegrand.bufferSize(currentInContext)});
        };
        appendTileCombination(appendTileCombination, 0ul);

        rCells.push_back(typename Impl::Cell{
            .integrand = std::move(rIntegrand),
            .cellID = rCell.id(),
            .iQuadraturePointBegin = iQuadraturePointBegin,
            .quadraturePointCount = cellQuadraturePointCount,
            .iTileBegin = iTileBegin,
            .tileCount = rTiles.size() - iTileBegin,
            .iOutputBegin = outputSize,
            .outputSize = cellOutputSize,
            .iWorkBegin = 0ul,
            .iWorkEnd = 0ul,
            .integrandMemory = integrandMemory,
            .integrandAllocationCount = integrandAllocationCount});
        outputSize += cellOutputSize;
    };

    const auto flushBatch = [&]() -> void {
        if (quadraturePointCount == 0ul)
            return;

        rQuadraturePoints.resize(quadraturePointCount);
        output.resize(outputSize);
        this->execute(output, rExecutionProperties, allocationStats);

        cellIDs.resize(rCells.size());
        std::transform(rCells.begin(),
                       rCells.end(),
                       cellIDs.begin(),
                       [](Ref<const typename Impl::Cell> rCell) -> VertexID {
                           return rCell.cellID;
                       });
        rIntegralSink(cellIDs, output);

        rCells.clear();
        rTiles.clear();
        rOutputMap.clear();
        _pImpl->contextStorage.clear();
        outputSize = 0ul;
        quadraturePointCount = 0ul;
        rQuadraturePoints.resize(batchSize);
    };

    for (std::size_t iCell = 0ul; iCell < cells.size(); ++iCell) {
        Ref<const TCell> rCell = cells[iCell];
        auto quadraturePointFactory = rQuadratureRuleFactory(rCell);
        bool cellAddedToBatch = false;

        while (true) {
            if (quadraturePointCount == batchSize) {
                flushBatch();
                cellAddedToBatch = false;
            }

            std::span<typename Impl::QPoint> availableQuadraturePoints(
                rQuadraturePoints.data() + quadraturePointCount,
                batchSize - quadraturePointCount);
            const std::size_t newPointCount =
                quadraturePointFactory(availableQuadraturePoints);
            CIE_CHECK(newPointCount <= availableQuadraturePoints.size(),
                      "Quadrature rule factory returned more points than the "
                      "available span")

            if (newPointCount == 0ul) {
                if (quadraturePointCount == batchSize) {
                    flushBatch();
                    cellAddedToBatch = false;
                    continue;
                }
                break;
            }

            if (!cellAddedToBatch) {
                const std::size_t iQuadraturePointBegin = quadraturePointCount;
                // Bracket construction with cumulative allocator
                // statistics. Do not reset them: earlier integrands may
                // still own allocations tracked by the same stats object.
                const std::size_t allocatedBytesBefore =
                    allocationStats.current();
                const std::size_t allocationCountBefore =
                    allocationStats.count();
                TIntegrand constructedIntegrand = [&]() -> TIntegrand {
                    if constexpr (concepts::FunctionWithSignature<
                                      TIntegrandFactory,
                                      TIntegrand,
                                      Ref<const TCell>,
                                      Ref<AllocatorStats>>) {
                        return rIntegrandFactory(rCell, allocationStats);
                    } else {
                        return rIntegrandFactory(rCell);
                    }
                }();
                const std::size_t allocatedBytesAfter =
                    allocationStats.current();
                const std::size_t integrandMemory =
                    allocatedBytesAfter - allocatedBytesBefore;
                const std::size_t integrandAllocationCount =
                    allocationStats.count() - allocationCountBefore;
                appendCellWork(rCell,
                               std::move(constructedIntegrand),
                               iQuadraturePointBegin,
                               newPointCount,
                               integrandMemory,
                               integrandAllocationCount);
                cellAddedToBatch = true;
            } else {
                rCells.back().quadraturePointCount += newPointCount;
            }
            quadraturePointCount += newPointCount;
        }
    }
    flushBatch();
    CIE_END_EXCEPTION_TRACING
}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
std::unique_ptr<typename IntegrandProcessor<Dim, TIntegrand, TQD>::Properties>
IntegrandProcessor<Dim, TIntegrand, TQD>::makeDefaultProperties() const {
    return std::make_unique<Properties>(Properties{
        .integrandBatchSize = 0x8000, .verbosity = 1, .maxTileSizes = {}});
}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
void IntegrandProcessor<Dim, TIntegrand, TQD>::execute(
    std::span<typename TIntegrand::Value> output,
    Ref<const Properties> rExecutionProperties,
    Ref<const AllocatorStats>) {
    const auto timer = utils::LoggerSingleton::get().startTimer();
    const auto& rQuadraturePoints = _pImpl->quadraturePoints;
    CIE_CHECK(output.size() ==
                  std::accumulate(_pImpl->cells.begin(),
                                  _pImpl->cells.end(),
                                  std::size_t(0),
                                  [](std::size_t sum,
                                     Ref<const typename Impl::Cell> rCell) {
                                      return sum + rCell.outputSize;
                                  }),
              "Output span does not match the cell work batch")
    std::fill(output.begin(),
              output.end(),
              static_cast<typename TIntegrand::Value>(0));

    std::size_t integrandCount = 0ul;
    std::vector<typename TIntegrand::Value> result;
    std::vector<typename TIntegrand::Value> buffer;
    for (const auto& rCell : _pImpl->cells) {
        integrandCount += rCell.tileCount;
        for (std::size_t iQuadraturePoint = rCell.iQuadraturePointBegin;
             iQuadraturePoint <
             rCell.iQuadraturePointBegin + rCell.quadraturePointCount;
             ++iQuadraturePoint) {
            for (std::size_t iTile = 0ul; iTile < rCell.tileCount; ++iTile) {
                const auto& rTile = _pImpl->tiles[rCell.iTileBegin + iTile];
                result.resize(rTile.outputCount);
                buffer.resize(rTile.bufferSize);
                rQuadraturePoints[iQuadraturePoint].evaluate(
                    rCell.integrand, result, buffer, rTile.inContext);
                for (std::size_t iComponent = 0ul;
                     iComponent < rTile.outputCount;
                     ++iComponent) {
                    output[rCell.iOutputBegin +
                           _pImpl->outputMap[rTile.iOutputMapBegin +
                                             iComponent]] += result[iComponent];
                }
            }
        }
    }

    if (rExecutionProperties.verbosity &&
        3 <= rExecutionProperties.verbosity.value()) {
        utils::LoggerSingleton::get().logElapsed(
            std::format(
                "evaluated {} tiled integrand(s) at {} quadrature point(s) in",
                integrandCount,
                rQuadraturePoints.size()),
            timer);
    }
}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
ParallelIntegrandProcessor<Dim, TIntegrand, TQD>::ParallelIntegrandProcessor(
    Ref<mp::ThreadPoolBase> rThreads)
    : _pThreads(&rThreads) {}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
void ParallelIntegrandProcessor<Dim, TIntegrand, TQD>::execute(
    std::span<typename TIntegrand::Value> output,
    Ref<const typename Base::Properties> rExecutionProperties,
    Ref<const AllocatorStats>) {
    const auto timer = utils::LoggerSingleton::get().startTimer();
    const auto& rCells = this->_pImpl->cells;
    const auto& rTiles = this->_pImpl->tiles;
    const auto& rQuadraturePoints = this->_pImpl->quadraturePoints;
    const std::size_t workCount = this->_pImpl->assignWorkRanges();
    std::fill(output.begin(),
              output.end(),
              static_cast<typename TIntegrand::Value>(0));
    if (workCount == 0ul)
        return;

    mp::ParallelFor<std::size_t>(*_pThreads)
        .firstPrivate(std::vector<typename TIntegrand::Value>(),
                      std::vector<typename TIntegrand::Value>())
        .execute(
            workCount,
            [output,
             pCells = rCells.data(),
             pCellEnd = rCells.data() + rCells.size(),
             pTiles = rTiles.data(),
             pOutputMap = this->_pImpl->outputMap.data(),
             pQuadraturePoints = rQuadraturePoints.data()](
                std::size_t iWork,
                Ref<std::vector<typename TIntegrand::Value>> rResult,
                Ref<std::vector<typename TIntegrand::Value>> rBuffer) {
                const auto pCell = std::upper_bound(
                    pCells,
                    pCellEnd,
                    iWork,
                    [](std::size_t iWork,
                       Ref<const typename Base::Impl::Cell> rCell) {
                        return iWork < rCell.iWorkEnd;
                    });
                const auto& rCell = *pCell;
                const std::size_t iLocalWork = iWork - rCell.iWorkBegin;
                const std::size_t iTile = iLocalWork % rCell.tileCount;
                const std::size_t iQuadraturePoint =
                    rCell.iQuadraturePointBegin + iLocalWork / rCell.tileCount;
                const auto& rTile = pTiles[rCell.iTileBegin + iTile];
                rResult.resize(rTile.outputCount);
                rBuffer.resize(rTile.bufferSize);
                pQuadraturePoints[iQuadraturePoint].evaluate(
                    rCell.integrand, rResult, rBuffer, rTile.inContext);
                for (std::size_t iComponent = 0ul;
                     iComponent < rTile.outputCount;
                     ++iComponent) {
                    auto& rOutput =
                        output[rCell.iOutputBegin +
                               pOutputMap[rTile.iOutputMapBegin + iComponent]];
                    std::atomic_ref<typename TIntegrand::Value>(rOutput) +=
                        rResult[iComponent];
                }
            });

    if (rExecutionProperties.verbosity &&
        3 <= rExecutionProperties.verbosity.value()) {
        utils::LoggerSingleton::get().logElapsed(
            std::format(
                "evaluated {} tiled integrand(s) at {} quadrature point(s) in",
                workCount,
                rQuadraturePoints.size()),
            timer);
    }
}

} // namespace cie::fem
