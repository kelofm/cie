#pragma once

// --- Utility Includes ---
#include "packages/logging/inc/LoggerSingleton.hpp"
#include "packages/logging/inc/LogBlock.hpp"
#ifdef CIE_ENABLE_PROFILING
    #include "packages/logging/inc/Profiler.hpp"
#endif

// --- STL Includes ---
#include <optional>

#define CIE_LOG_BLOCK(blockName)                                               \
    const auto LOG_BLOCK =                                                     \
        cie::utils::LoggerSingleton::get().newBlock(blockName);

#define CIE_OPTIONAL_LOG_BLOCK(predicate, blockName)                           \
    std::optional<cie::utils::LogBlock> MAYBE_LOG_BLOCK;                       \
    if (predicate)                                                             \
        MAYBE_LOG_BLOCK.emplace(                                               \
            cie::utils::LoggerSingleton::get().newBlock(blockName));

#ifdef CIE_ENABLE_PROFILING
    #define CIE_DEFINE_SCOPE_PROFILER_MACRO(CIE_TIME_UNIT)                     \
        thread_local static auto& CIE_SCOPE_PROFILED_ITEM =                    \
            cie::utils::ProfilerSingleton<CIE_TIME_UNIT>::get().create(        \
                std::source_location::current());                              \
        auto CIE_SCOPE_PROFILER =                                              \
            cie::utils::ProfilerSingleton<CIE_TIME_UNIT>::get().profile(       \
                CIE_SCOPE_PROFILED_ITEM);

    #define CIE_PROFILE_SCOPE_MILLI                                            \
        CIE_DEFINE_SCOPE_PROFILER_MACRO(std::chrono::milliseconds)

    #define CIE_PROFILE_SCOPE_MICRO                                            \
        CIE_DEFINE_SCOPE_PROFILER_MACRO(std::chrono::microseconds)

    #define CIE_PROFILE_SCOPE_NANO                                             \
        CIE_DEFINE_SCOPE_PROFILER_MACRO(std::chrono::nanoseconds)

    #define CIE_PROFILE_SCOPE CIE_PROFILE_SCOPE_MICRO

//#undef CIE_DEFINE_SCOPE_PROFILER_MACRO

#else
    #define CIE_PROFILE_SCOPE_MILLI

    #define CIE_PROFILE_SCOPE_MICRO

    #define CIE_PROFILE_SCOPE_NANO

    #define CIE_PROFILE_SCOPE
#endif
