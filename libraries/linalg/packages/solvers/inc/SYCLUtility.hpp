#ifdef CIE_ENABLE_SYCL

#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/SYCLSpace.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <format>
#include <string_view>


namespace cie::linalg {


/// @brief Checks whether a USM allocation is accessible from the device of @p rQueue.
/// @details Host backends (such as AdaptiveCpp's OpenMP device) back all USM
///          allocations, including `sycl::malloc_device` ones, with host memory.
///          `sycl::get_pointer_type` therefore reports these allocations as
///          `sycl::usm::alloc::host`, which is valid on CPU devices.
[[nodiscard]] inline bool isAccessibleFromDevice(
    const void* pMemory,
    Ref<const sycl::queue> rQueue) {
        if (!pMemory)
            return true;

        const auto allocationType = sycl::get_pointer_type(
            pMemory,
            rQueue.get_context());
        const bool isCPUDevice = rQueue.get_device().is_cpu();
        return allocationType == sycl::usm::alloc::device
            || allocationType == sycl::usm::alloc::shared
            || (isCPUDevice && allocationType == sycl::usm::alloc::host);
} // isAccessibleFromDevice


/// @brief Checks whether all buffers of a CSR matrix are accessible from the device of @p rQueue.
template <class TValue, class TIndex>
[[nodiscard]] inline bool isAccessibleFromDevice(
    CSRView<const TValue,const TIndex> matrix,
    Ref<const sycl::queue> rQueue) {
        return isAccessibleFromDevice(matrix.rowExtents().data(), rQueue)
            && isAccessibleFromDevice(matrix.columnIndices().data(), rQueue)
            && isAccessibleFromDevice(matrix.entries().data(), rQueue);
} // isAccessibleFromDevice


/// @brief Checks whether a USM allocation is accessible from the device of @p rQueue,
///        throwing an exception naming @p rBuffer otherwise.
inline void checkAccessibleFromDevice(
    const void* pMemory,
    Ref<const sycl::queue> rQueue,
    std::string_view rBuffer) {
        CIE_CHECK(
            isAccessibleFromDevice(pMemory, rQueue),
            std::format("{} is not allocated on a SYCL device", rBuffer))
} // checkAccessibleFromDevice


/// @brief Checks whether all buffers of a CSR matrix are accessible from the device
///        of @p rQueue, throwing an exception naming @p rMatrix otherwise.
template <class TValue, class TIndex>
inline void checkAccessibleFromDevice(
    CSRView<const TValue,const TIndex> matrix,
    Ref<const sycl::queue> rQueue,
    std::string_view rMatrix = "input matrix") {
        CIE_CHECK(
            isAccessibleFromDevice(matrix, rQueue),
            std::format("{} is not allocated on a SYCL device", rMatrix))
} // checkAccessibleFromDevice


} // namespace cie::linalg

#endif
