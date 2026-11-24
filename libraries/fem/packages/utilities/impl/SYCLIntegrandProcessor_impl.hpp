#pragma once

// --- FEM Includes ---
#include "packages/utilities/inc/SYCLIntegrandProcessor.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/LinearAllocator.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

// --- STL Includes ---
#include <cstdint>
#include <tuple>

namespace cie::fem {

#ifdef CIE_ENABLE_SYCL

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
struct SYCLIntegrandProcessor<Dim, TIntegrand, TQD>::Impl {
    using Base = IntegrandProcessor<Dim, TIntegrand, TQD>;
    using Cell = typename Base::Impl::Cell;
    using Tile = typename Base::Impl::Tile;
    using QPoint = typename Base::Impl::QPoint;
    using OutContext = typename TIntegrand::OutContext;

    /// @brief The integrand type with its dynamically sized components rebound to a
    ///        linear allocator, enabling device-side deserialization into a memory pool.
    using DeviceIntegrand =
        typename TIntegrand::template Rebind<LinearAllocator, std::byte>;

    std::shared_ptr<sycl::queue> pQueue;

    /// @brief Cell record for dynamically sized integrands, which live at an
    ///        offset in the device-side memory pool.
    struct DynamicCell {
        std::size_t iQuadraturePointBegin;
        std::size_t quadraturePointCount;
        std::size_t iTileBegin;
        std::size_t tileCount;
        std::size_t iOutputBegin;
        std::size_t outputSize;
        std::size_t iWorkBegin;
        std::size_t iWorkEnd;
        /// Range of the integrand's serialized representation.
        std::size_t iSerializedBegin;
        std::size_t serializedSize;
        /// Range of the integrand's block in the device memory pool: the object
        /// storage is followed by persistent arena metadata and its allocation buffer.
        std::size_t iPoolObjectBegin;
        std::size_t iPoolArenaBegin;
        std::size_t iPoolBufferBegin;
        std::size_t arenaSize;
    }; // struct DynamicCell

    /// @brief Kernel deserializing one integrand per work item from its
    ///        serialized representation into the device memory pool.
    struct DeserializationKernel {
        Ptr<const DynamicCell> pCells;
        Ptr<std::byte> pPool;
        Ptr<const std::byte> pSerialized;
        std::size_t cellCount;

        void operator()(sycl::nd_item<1> item) const noexcept {
            const std::size_t iCell = item.get_global_linear_id();
            if (cellCount <= iCell)
                return;
            const DynamicCell& rCell = pCells[iCell];

            // Default-construct the integrand; its empty dynamic components hold
            // null-arena allocators that are replaced during deserialization.
            DeviceIntegrand* const pIntegrand =
                reinterpret_cast<DeviceIntegrand*>(pPool +
                                                   rCell.iPoolObjectBegin);
            new (pIntegrand) DeviceIntegrand();

            // Keep the arena metadata in the pool as allocator instances retain
            // a pointer to it after this setup kernel completes.
            LinearArena* const pArena =
                reinterpret_cast<LinearArena*>(pPool + rCell.iPoolArenaBegin);
            pArena->buffer = std::span<std::byte>(
                pPool + rCell.iPoolBufferBegin, rCell.arenaSize);
            pArena->state = 0ul;
            LinearAllocator<std::byte> allocator(*pArena);

            cie::io::ByteDeserializer serialized(
                pSerialized + rCell.iSerializedBegin, rCell.serializedSize);
            cie::io::BinarySerializer::deserialize(
                serialized, *pIntegrand, allocator);
        }
    }; // struct DeserializationKernel

    /// @brief Evaluation kernel for dynamically sized integrands.
    struct DynamicKernel {
        Ptr<const DynamicCell> pCells;
        Ptr<const std::byte> pPool;
        Ptr<const Tile> pTiles;
        Ptr<const typename OutContext::Value> pOutputMap;
        Ptr<const QPoint> pQuadraturePoints;
        Ptr<typename TIntegrand::Value> pOutput;
        Ptr<typename TIntegrand::Value> pBuffer;
        std::size_t workItemCount;
        std::size_t cellCount;
        std::size_t maxBufferSize;
        std::size_t bufferStride;

        void operator()(sycl::nd_item<1> item) const noexcept {
            const std::size_t iWork = item.get_global_linear_id();
            if (workItemCount <= iWork)
                return;

            const auto pCell = std::upper_bound(
                pCells,
                pCells + cellCount,
                iWork,
                [](std::size_t iWork, const DynamicCell& rCell) {
                    return iWork < rCell.iWorkEnd;
                });
            if (pCell == pCells + cellCount)
                return;

            const DynamicCell& rCell = *pCell;
            const DeviceIntegrand& rIntegrand =
                *reinterpret_cast<const DeviceIntegrand*>(
                    pPool + rCell.iPoolObjectBegin);
            const std::size_t iLocalWork = iWork - rCell.iWorkBegin;
            const std::size_t iTile = iLocalWork % rCell.tileCount;
            const std::size_t iQuadraturePoint =
                rCell.iQuadraturePointBegin + iLocalWork / rCell.tileCount;
            const Tile& rTile = pTiles[rCell.iTileBegin + iTile];
            const std::size_t iBufferBegin = iWork * bufferStride;
            const std::span<typename TIntegrand::Value> buffer(
                pBuffer + iBufferBegin, rIntegrand.bufferSize(rTile.inContext));
            const std::span<typename TIntegrand::Value> result(
                pBuffer + iBufferBegin + maxBufferSize, rTile.outputCount);
            pQuadraturePoints[iQuadraturePoint].evaluate(
                rIntegrand, result, buffer, rTile.inContext);

            for (std::size_t iComponent = 0ul; iComponent < rTile.outputCount;
                 ++iComponent) {
                auto& rOutput =
                    pOutput[rCell.iOutputBegin +
                            pOutputMap[rTile.iOutputMapBegin + iComponent]];
                sycl::atomic_ref<typename TIntegrand::Value,
                                 sycl::memory_order::relaxed,
                                 sycl::memory_scope::device,
                                 sycl::access::address_space::global_space>(
                    rOutput) += result[iComponent];
            }
        }
    }; // struct DynamicKernel
};

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
SYCLIntegrandProcessor<Dim, TIntegrand, TQD>::SYCLIntegrandProcessor(
    std::shared_ptr<sycl::queue> pQueue,
    Ptr<AllocatorStats> pIntegrandMemoryStats)
    : _pSYCLImpl(new Impl) {
    _pSYCLImpl->pQueue = std::move(pQueue);
    this->_pImpl->pIntegrandStats = pIntegrandMemoryStats;
}

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
SYCLIntegrandProcessor<Dim, TIntegrand, TQD>::~SYCLIntegrandProcessor() =
    default;

template <unsigned Dim, maths::SliceableExpression TIntegrand, class TQD>
void SYCLIntegrandProcessor<Dim, TIntegrand, TQD>::execute(
    std::span<typename TIntegrand::Value> output,
    Ref<const typename Base::Properties> rExecutionProperties) {
    Ref<sycl::queue> rQueue = *_pSYCLImpl->pQueue;
    const auto& rCells = this->_pImpl->cells;
    const auto& rTiles = this->_pImpl->tiles;
    const auto& rOutputMap = this->_pImpl->outputMap;
    const auto& rQuadraturePoints = this->_pImpl->quadraturePoints;
    const std::size_t workItemCount = this->_pImpl->assignWorkRanges();
    std::size_t maxBufferSize = 0ul;
    std::size_t maxResultSize = 0ul;
    for (const auto& rCell : rCells) {
        for (std::size_t iTile = 0ul; iTile < rCell.tileCount; ++iTile) {
            const auto& rTile = rTiles[rCell.iTileBegin + iTile];
            maxBufferSize =
                std::max(maxBufferSize,
                         static_cast<std::size_t>(
                             rCell.integrand.bufferSize(rTile.inContext)));
            maxResultSize = std::max(maxResultSize, rTile.outputCount);
        }
    }
    std::fill(output.begin(),
              output.end(),
              static_cast<typename TIntegrand::Value>(0));
    if (workItemCount == 0ul)
        return;

    const std::string deviceName =
        rQueue.get_device().get_info<sycl::info::device::name>();
    std::string_view trimmedDeviceName = deviceName;
    trimmedDeviceName.remove_suffix(std::distance(
        deviceName.crbegin(),
        std::find_if(deviceName.crbegin(), deviceName.crend(), [](int c) {
            return !std::isspace(c);
        })));
    std::optional<utils::LogBlock> maybeLogBlock;
    if (rExecutionProperties.verbosity &&
        3 <= rExecutionProperties.verbosity.value())
        maybeLogBlock.emplace(
            std::format("evaluate {} tiled work item(s) on {}",
                        workItemCount,
                        trimmedDeviceName),
            utils::LoggerSingleton::get());

    constexpr std::size_t kernelMaxWorkGroupSize = 256;
    const std::size_t workItemsPerGroup =
        std::min(workItemCount, kernelMaxWorkGroupSize);
    const std::size_t groupCount =
        (workItemCount + workItemsPerGroup - 1ul) / workItemsPerGroup;
    const sycl::nd_range<1> evaluationRange(workItemsPerGroup * groupCount,
                                            workItemsPerGroup);
    const std::size_t bufferStride = maxBufferSize + maxResultSize;

    // Input masks are non-owning views. Gather their bit storage into one contiguous
    // device buffer and rebind the tile masks to device-side spans before copying.
    constexpr std::size_t inputCount =
        std::tuple_size_v<typename TIntegrand::InContext>;
    using Context = typename TIntegrand::Context;

    std::vector<typename Impl::Tile> deviceTiles(rTiles.begin(), rTiles.end());
    std::vector<std::uint64_t> contextWords;
    std::vector<std::size_t> contextWordOffsets(rTiles.size() * inputCount);
    std::vector<std::size_t> contextWordCounts(rTiles.size() * inputCount);
    for (std::size_t iTile = 0ul; iTile < rTiles.size(); ++iTile) {
        for (std::size_t iInput = 0ul; iInput < inputCount; ++iInput) {
            const auto words = rTiles[iTile].inContext[iInput].words();
            const std::size_t iFlat = iTile * inputCount + iInput;
            contextWordOffsets[iFlat] = contextWords.size();
            contextWordCounts[iFlat] = words.size();
            contextWords.insert(contextWords.end(), words.begin(), words.end());
        }
    }

    auto pDeviceTiles =
        makeDeviceMemory<typename Impl::Tile>(deviceTiles.size(), rQueue);
    auto pDeviceContextWords =
        makeDeviceMemory<std::uint64_t>(contextWords.size(), rQueue);
    auto pDeviceOutputMap =
        makeDeviceMemory<typename TIntegrand::OutContext::Value>(
            rOutputMap.size(), rQueue);
    auto pDeviceQuadraturePoints = makeDeviceMemory<typename Impl::QPoint>(
        rQuadraturePoints.size(), rQueue);
    auto pDeviceOutput =
        makeDeviceMemory<typename TIntegrand::Value>(output.size(), rQueue);
    auto pDeviceBuffer = makeDeviceMemory<typename TIntegrand::Value>(
        workItemCount * bufferStride, rQueue);

    if (!contextWords.empty())
        rQueue.copy(contextWords.data(),
                    pDeviceContextWords.get(),
                    contextWords.size());
    rQueue.wait_and_throw();

    for (std::size_t iTile = 0ul; iTile < rTiles.size(); ++iTile) {
        for (std::size_t iInput = 0ul; iInput < inputCount; ++iInput) {
            const std::size_t iFlat = iTile * inputCount + iInput;
            const std::size_t wordCount = contextWordCounts[iFlat];
            const std::span<const std::uint64_t> words =
                wordCount == 0ul
                    ? std::span<const std::uint64_t>()
                    : std::span<const std::uint64_t>(
                          pDeviceContextWords.get() + contextWordOffsets[iFlat],
                          wordCount);
            deviceTiles[iTile].inContext[iInput] =
                Context(words,
                        rTiles[iTile].inContext[iInput].shape(),
                        rTiles[iTile].inContext[iInput].offset());
        }
    }

    rQueue.copy(deviceTiles.data(), pDeviceTiles.get(), deviceTiles.size());
    rQueue.copy(rOutputMap.data(), pDeviceOutputMap.get(), rOutputMap.size());
    rQueue.copy(rQuadraturePoints.data(),
                pDeviceQuadraturePoints.get(),
                rQuadraturePoints.size());
    rQueue.fill(pDeviceOutput.get(),
                static_cast<typename TIntegrand::Value>(0),
                output.size());
    rQueue.wait_and_throw();

    {
        // Dynamically sized integrands are serialized on the host, moved to
        // the device, then deserialized on the device into a memory pool from
        // which their dynamic components allocate through a linear allocator.
        using DeviceIntegrand = typename Impl::DeviceIntegrand;
        static_assert(BinarySerializable<TIntegrand>,
                      "Dynamically sized integrands must be serializable");
        static_assert(
            std::is_default_constructible_v<DeviceIntegrand>,
            "Dynamically sized integrands must be default constructible "
            "after rebinding their allocators");
        if constexpr (!maths::StaticExpression<TIntegrand>) {
            CIE_CHECK(this->_pImpl->pIntegrandStats != nullptr,
                      "SYCLIntegrandProcessor requires integrand allocator "
                      "statistics "
                      "(AllocatorStats) for dynamically sized integrands")
        }

        // Serialize the integrands and lay out the device memory pool. Each
        // cell occupies one pool block: aligned object storage followed by its arena.
        constexpr std::size_t alignment = alignof(std::max_align_t);
        const auto alignUp = [](const std::size_t size) {
            return (size + alignment - 1ul) / alignment * alignment;
        };
        std::vector<std::byte> serializedIntegrands;
        std::vector<typename Impl::DynamicCell> deviceCells(rCells.size());
        std::size_t poolSize = 0ul;
        for (std::size_t iCell = 0ul; iCell < rCells.size(); ++iCell) {
            const auto& rCell = rCells[iCell];
            if constexpr (!maths::StaticExpression<TIntegrand>) {
                CIE_CHECK(this->_pImpl->pIntegrandStats != nullptr,
                          "Dynamic integrands must be constructed with tracked "
                          "allocators "
                          "sharing the statistics object passed to "
                          "SYCLIntegrandProcessor")
            }
            std::ostringstream stream;
            cie::io::BinarySerializer::serialize(stream, rCell.integrand);
            const std::string bytes = stream.str();

            auto& rDeviceCell = deviceCells[iCell];
            rDeviceCell.iSerializedBegin = serializedIntegrands.size();
            rDeviceCell.serializedSize = bytes.size();
            serializedIntegrands.insert(
                serializedIntegrands.end(),
                reinterpret_cast<Ptr<const std::byte>>(bytes.data()),
                reinterpret_cast<Ptr<const std::byte>>(bytes.data()) +
                    bytes.size());
            rDeviceCell.iPoolObjectBegin = poolSize;
            rDeviceCell.iPoolArenaBegin =
                poolSize + alignUp(sizeof(DeviceIntegrand));
            rDeviceCell.iPoolBufferBegin =
                rDeviceCell.iPoolArenaBegin + alignUp(sizeof(LinearArena));

            // The arena accommodates the integrand's tracked dynamic memory
            // plus the worst-case alignment padding of one allocation each.
            const std::size_t trackedArenaSize =
                rCell.integrandMemory +
                (alignment - 1ul) * (rCell.integrandAllocationCount + 2ul);

            // Leave a small safety reserve for allocator/container behavior
            // that can differ between host construction and device-side
            // deserialization (for example, vector growth policies).
            rDeviceCell.arenaSize =
                std::max<std::size_t>(trackedArenaSize, 4096ul);
            poolSize =
                rDeviceCell.iPoolBufferBegin + alignUp(rDeviceCell.arenaSize);
            rDeviceCell.iQuadraturePointBegin = rCell.iQuadraturePointBegin;
            rDeviceCell.quadraturePointCount = rCell.quadraturePointCount;
            rDeviceCell.iTileBegin = rCell.iTileBegin;
            rDeviceCell.tileCount = rCell.tileCount;
            rDeviceCell.iOutputBegin = rCell.iOutputBegin;
            rDeviceCell.outputSize = rCell.outputSize;
            rDeviceCell.iWorkBegin = rCell.iWorkBegin;
            rDeviceCell.iWorkEnd = rCell.iWorkEnd;
        }

        auto pDeviceCells = makeDeviceMemory<typename Impl::DynamicCell>(
            deviceCells.size(), rQueue);
        auto pDevicePool = makeDeviceMemory<std::byte>(poolSize, rQueue);
        auto pDeviceSerialized =
            makeDeviceMemory<std::byte>(serializedIntegrands.size(), rQueue);

        rQueue.copy(deviceCells.data(), pDeviceCells.get(), deviceCells.size());
        rQueue.copy(serializedIntegrands.data(),
                    pDeviceSerialized.get(),
                    serializedIntegrands.size());
        rQueue.wait_and_throw();

        // Deserialize one integrand per device work item, with an isolated
        // arena block for each integrand.
        {
            const std::size_t deserializationWorkItemsPerGroup =
                std::min(rCells.size(), kernelMaxWorkGroupSize);
            const std::size_t deserializationGroupCount =
                (rCells.size() + deserializationWorkItemsPerGroup - 1ul) /
                deserializationWorkItemsPerGroup;
            const sycl::nd_range<1> deserializationRange(
                deserializationWorkItemsPerGroup * deserializationGroupCount,
                deserializationWorkItemsPerGroup);
            rQueue.submit([&](sycl::handler& rHandler) {
                rHandler.parallel_for<typename Impl::DeserializationKernel>(
                    deserializationRange,
                    typename Impl::DeserializationKernel{
                        .pCells = pDeviceCells.get(),
                        .pPool = pDevicePool.get(),
                        .pSerialized = pDeviceSerialized.get(),
                        .cellCount = rCells.size()});
            });
            rQueue.wait_and_throw();
        }

        // Evaluate all dynamic integrands in parallel over the batch.
        rQueue.submit([&](sycl::handler& rHandler) {
            rHandler.parallel_for<typename Impl::DynamicKernel>(
                evaluationRange,
                typename Impl::DynamicKernel{
                    .pCells = pDeviceCells.get(),
                    .pPool = pDevicePool.get(),
                    .pTiles = pDeviceTiles.get(),
                    .pOutputMap = pDeviceOutputMap.get(),
                    .pQuadraturePoints = pDeviceQuadraturePoints.get(),
                    .pOutput = pDeviceOutput.get(),
                    .pBuffer = pDeviceBuffer.get(),
                    .workItemCount = workItemCount,
                    .cellCount = rCells.size(),
                    .maxBufferSize = maxBufferSize,
                    .bufferStride = bufferStride});
        });
        rQueue.wait_and_throw();
    }
    rQueue.copy(pDeviceOutput.get(), output.data(), output.size())
        .wait_and_throw();
}

#endif // CIE_ENABLE_SYCL

} // namespace cie::fem
