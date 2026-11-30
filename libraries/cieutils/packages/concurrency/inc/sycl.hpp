#pragma once

// --- External Includes ---
#ifdef CIE_ENABLE_SYCL
#ifndef SYCL_LANGUAGE_VERSION
#define SYCL_LANGUAGE_VERSION 2020
#endif
#include "sycl/sycl.hpp"
#include <stdexcept>

namespace std {

// libstdc++ vector growth calls this helper. Device code cannot link its
// exception implementation, so trap there while preserving host exceptions.
#if defined(ACPP_UNIVERSAL_TARGET) && defined(__acpp_if_target_host) &&        \
    defined(__acpp_if_target_device)
ACPP_UNIVERSAL_TARGET
inline __attribute__((always_inline)) void
__throw_length_error(const char* message) {
    __acpp_if_target_host(throw length_error(message);) __builtin_trap();
}
#elif defined(__SYCL_DEVICE_ONLY__)
inline __attribute__((always_inline)) void __throw_length_error(const char*) {
    __builtin_trap();
}
#else
inline __attribute__((always_inline)) void
__throw_length_error(const char* message) {
    throw length_error(message);
}
#endif

} // namespace std
#endif

// --- Utility Includes ---
#include "packages/stl_extension/inc/DynamicArray.hpp"
#include "packages/logging/inc/LoggerSingleton.hpp"

// --- STL Includes ---
#include <memory>
#include <format>

namespace cie {

template <class T>
using DynamicSharedArray =
#ifdef CIE_ENABLE_SYCL
    DynamicArray<T, sycl::usm_allocator<T, sycl::usm::alloc::shared>>
#else
    DynamicArray<T>
#endif
    ;

#ifdef CIE_ENABLE_SYCL
template <class T> class DeviceMemoryDeleter {
    public:
    constexpr DeviceMemoryDeleter(sycl::queue& rQueue) noexcept
        : _pQueue(&rQueue) {}

    constexpr DeviceMemoryDeleter() noexcept
        : _pQueue(nullptr) {}

    void operator()(T* p) const {
        //utils::LoggerSingleton::get().log(std::format(
        //    "SYCL: deallocate {}",
        //    static_cast<void*>(p)));
        sycl::free(p, *_pQueue);
    }

    private:
    Ptr<sycl::queue> _pQueue;
}; // class DeviceMemoryDeleter

template <class T>
using DeviceMemory = std::unique_ptr<T, DeviceMemoryDeleter<T>>;

template <class T>
DeviceMemory<T> makeDeviceMemory(std::size_t size, Ref<sycl::queue> rQueue) {
    T* p = sycl::malloc_device<T>(size, rQueue);
    //utils::LoggerSingleton::get().log(std::format(
    //    "SYCL: allocate {} bytes at {}",
    //    size * sizeof(T),
    //    static_cast<void*>(p)));
    return DeviceMemory<T>(p, DeviceMemoryDeleter<T>(rQueue));
}
#endif

} // namespace cie
