# Shared compiler and optimization settings for all CiE projects.
#
# Every library and executable includes this module so that the same options
# are available whether a project is built through the top-level project or
# standalone. Call cie_apply_optimizations(<target>) on every target that
# should be optimized.
#
# The module deliberately avoids compiler-specific attributes. It selects
# flags from the compiler family and checks optional flags before using them.

include_guard(GLOBAL)

include(CheckIPOSupported)
include(CheckCXXCompilerFlag)


# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------
option(CIE_ENABLE_PYTHON         "Build Python bindings (implies shared libraries)" OFF)
option(CIE_ENABLE_LTO            "Enable link-time optimization" ON)
option(CIE_ENABLE_NATIVE_ARCH    "Optimize for the build host's CPU" ON)
option(CIE_ENABLE_FAST_MATH      "Enable -ffast-math (non-IEEE arithmetic)" OFF)
option(CIE_ENABLE_PGO            "Enable profile-guided optimization" OFF)
option(CIE_ENABLE_SPLIT_DWARF    "Use -gsplit-dwarf for debug information" ON)
option(CIE_ENABLE_SECTION_GC     "Emit function/data sections and garbage-collect them" OFF)
option(CIE_ENABLE_FNO_PLT        "Use -fno-plt on ELF targets" ON)
option(CIE_ENABLE_NO_SEMANTIC_INTERPOSITION "Allow intra-DSO optimization of shared libraries" ON)
option(CIE_ENABLE_VISIBILITY_INLINES_HIDDEN "Hide inline symbols in shared libraries" ON)
option(CIE_ENABLE_AS_NEEDED      "Use -Wl,--as-needed on ELF targets" ON)
option(CIE_BUILD_TESTS           "Build testrunners" ON)

set(CIE_OPTIMIZATION_LEVEL "" CACHE STRING
    "Override the build type's -O level (0..3; RelWithDebInfo defaults to 3)")
set(CIE_PGO_MODE    "use" CACHE STRING "PGO phase: 'generate' or 'use'")
set(CIE_PGO_PROFILE ""    CACHE PATH   "PGO profile directory (GCC) or .profdata file (Clang)")
set(CIE_NATIVE_ARCH_FLAGS_OVERRIDE "" CACHE STRING
    "Explicit flags to use instead of auto-detected native tuning (e.g. -march=x86-64-v3)")


# ---------------------------------------------------------------------------
# Compiler family helpers
# ---------------------------------------------------------------------------
set(CIE_CLANG_LIKE FALSE)
if(CMAKE_CXX_COMPILER_ID MATCHES "^(Clang|AppleClang|IntelLLVM)$")
    set(CIE_CLANG_LIKE TRUE)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    set(CIE_CLANG_LIKE FALSE)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CIE_CLANG_LIKE FALSE)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    message(FATAL_ERROR "MSVC is not supported yet")
endif()


# ---------------------------------------------------------------------------
# Native architecture tuning
# ---------------------------------------------------------------------------
set(CIE_NATIVE_ARCH_FLAGS "")
set(CIE_UNIVERSAL_BUILD FALSE)
if(APPLE AND CMAKE_OSX_ARCHITECTURES)
    list(LENGTH CMAKE_OSX_ARCHITECTURES _cie_osx_arch_count)
    if(_cie_osx_arch_count GREATER 1)
        set(CIE_UNIVERSAL_BUILD TRUE)
    endif()
endif()

if(CIE_ENABLE_NATIVE_ARCH AND (CMAKE_CROSSCOMPILING OR CIE_UNIVERSAL_BUILD))
    message(WARNING
        "Cross-compiling or universal build: native architecture tuning is "
        "disabled. Pass -DCIE_ENABLE_NATIVE_ARCH=OFF to silence this warning.")
elseif(CIE_ENABLE_NATIVE_ARCH)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64|i[3-6]86)$")
        if(CIE_CLANG_LIKE OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
            set(CIE_NATIVE_ARCH_FLAGS "-march=native;-mtune=native")
        elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
            set(CIE_NATIVE_ARCH_FLAGS "-xHost")
        endif()
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$")
        # -march is not accepted for AArch64; -mcpu is.
        check_cxx_compiler_flag("-mcpu=native" CIE_HAS_MCPU_NATIVE)
        if(CIE_HAS_MCPU_NATIVE)
            set(CIE_NATIVE_ARCH_FLAGS "-mcpu=native")
        else()
            message(WARNING
                "Compiler '${CMAKE_CXX_COMPILER_ID}' does not support "
                "'-mcpu=native'; native architecture tuning is disabled. "
                "Pass -DCIE_ENABLE_NATIVE_ARCH=OFF to silence this warning.")
        endif()
    else()
        message(WARNING
            "Unsupported processor '${CMAKE_SYSTEM_PROCESSOR}' for native "
            "architecture tuning; the flag will be omitted.")
    endif()
endif()

if(CIE_NATIVE_ARCH_FLAGS_OVERRIDE)
    separate_arguments(_cie_native_override UNIX_COMMAND "${CIE_NATIVE_ARCH_FLAGS_OVERRIDE}")
    set(CIE_NATIVE_ARCH_FLAGS "${_cie_native_override}")
endif()


# ---------------------------------------------------------------------------
# Optimization flags shared by all targets
# ---------------------------------------------------------------------------
set(CIE_COMMON_COMPILE_FLAGS "")
set(CIE_COMMON_LINK_FLAGS "")

set(CIE_EFFECTIVE_OPTIMIZATION "build type")
if(CIE_OPTIMIZATION_LEVEL)
    if(NOT CIE_OPTIMIZATION_LEVEL MATCHES "^(0|1|2|3)$")
        message(FATAL_ERROR
            "CIE_OPTIMIZATION_LEVEL must be one of 0, 1, 2, 3 "
            "(got '${CIE_OPTIMIZATION_LEVEL}').")
    endif()
    set(CIE_EFFECTIVE_OPTIMIZATION "${CIE_OPTIMIZATION_LEVEL}")
elseif(CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
    # -O3 is measurably faster than the build type's default -O2 on the
    # poisson2D workload. Override with -DCIE_OPTIMIZATION_LEVEL=2.
    set(CIE_EFFECTIVE_OPTIMIZATION "3 (RelWithDebInfo default)")
    set(CIE_OPTIMIZATION_LEVEL "3")
endif()

if(CIE_OPTIMIZATION_LEVEL)
    # Applied to both compilation and (link-time) optimization so that LTO
    # uses the same level as the compile steps.
    list(APPEND CIE_COMMON_COMPILE_FLAGS "-O${CIE_OPTIMIZATION_LEVEL}")
    list(APPEND CIE_COMMON_LINK_FLAGS    "-O${CIE_OPTIMIZATION_LEVEL}")
endif()

if(CIE_ENABLE_FAST_MATH)
    message(WARNING
        "CIE_ENABLE_FAST_MATH is enabled: floating-point results and NaN/Inf "
        "handling may change. Use only for benchmarking unless you have "
        "verified the numerical behavior.")
    list(APPEND CIE_COMMON_COMPILE_FLAGS "-ffast-math")
    # Clang diagnoses uses of NaN/Infinity (e.g. std::isfinite) under
    # -ffast-math. Those diagnostics are expected for this opt-in mode and
    # must not break -Werror builds; the numerical caveat remains.
    if(CMAKE_CXX_COMPILER_ID MATCHES "^(Clang|AppleClang|IntelLLVM)$")
        list(APPEND CIE_COMMON_COMPILE_FLAGS "-Wno-nan-infinity-disabled")
    endif()
endif()

if(CIE_ENABLE_FNO_PLT AND NOT APPLE AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    list(APPEND CIE_COMMON_COMPILE_FLAGS "-fno-plt")
endif()

# GCC does not support split DWARF together with LTO (it silently disables it
# and emits a note), so only request it when it can actually be used.
if(CIE_ENABLE_SPLIT_DWARF
   AND NOT APPLE
   AND CMAKE_BUILD_TYPE MATCHES "^(RelWithDebInfo|Debug)$"
   AND (NOT CIE_ENABLE_LTO OR CIE_CLANG_LIKE))
    list(APPEND CIE_COMMON_COMPILE_FLAGS "-gsplit-dwarf")
endif()

if(CIE_ENABLE_SECTION_GC AND NOT CIE_ENABLE_LTO)
    list(APPEND CIE_COMMON_COMPILE_FLAGS "-ffunction-sections" "-fdata-sections")
    if(APPLE)
        list(APPEND CIE_COMMON_LINK_FLAGS "-Wl,-dead_strip")
    else()
        list(APPEND CIE_COMMON_LINK_FLAGS "-Wl,--gc-sections")
    endif()
endif()

if(CIE_ENABLE_AS_NEEDED AND NOT APPLE)
    list(APPEND CIE_COMMON_LINK_FLAGS "-Wl,--as-needed")
endif()


# ---------------------------------------------------------------------------
# Profile-guided optimization
# ---------------------------------------------------------------------------
set(CIE_PGO_COMPILE_FLAGS "")
set(CIE_PGO_LINK_FLAGS "")

if(CIE_ENABLE_PGO)
    if(NOT CIE_PGO_MODE MATCHES "^(generate|use)$")
        message(FATAL_ERROR
            "CIE_PGO_MODE must be 'generate' or 'use' (got '${CIE_PGO_MODE}').")
    endif()

    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        # GCC profile data lives in a directory.
        if(CIE_PGO_MODE STREQUAL "generate")
            if(CIE_PGO_PROFILE)
                file(MAKE_DIRECTORY "${CIE_PGO_PROFILE}")
                list(APPEND CIE_PGO_COMPILE_FLAGS "-fprofile-generate=${CIE_PGO_PROFILE}")
                list(APPEND CIE_PGO_LINK_FLAGS    "-fprofile-generate=${CIE_PGO_PROFILE}")
            else()
                list(APPEND CIE_PGO_COMPILE_FLAGS "-fprofile-generate")
                list(APPEND CIE_PGO_LINK_FLAGS    "-fprofile-generate")
            endif()
        else()
            if(NOT CIE_PGO_PROFILE OR NOT IS_DIRECTORY "${CIE_PGO_PROFILE}")
                message(FATAL_ERROR
                    "GCC PGO 'use' requires CIE_PGO_PROFILE to point to an "
                    "existing profile directory (got '${CIE_PGO_PROFILE}').")
            endif()
            list(APPEND CIE_PGO_COMPILE_FLAGS
                "-fprofile-use=${CIE_PGO_PROFILE}"
                "-fprofile-correction"
                # TUs that were not exercised during training have no .gcda
                # file. This is expected for a partial workload and must not
                # turn into an error because the projects build with -Werror.
                "-Wno-missing-profile"
                "-Wno-error=coverage-mismatch")
        endif()
    else()
        # Clang-family profile data is a single .profdata file.
        if(CIE_PGO_MODE STREQUAL "generate")
            list(APPEND CIE_PGO_COMPILE_FLAGS "-fprofile-instr-generate")
            list(APPEND CIE_PGO_LINK_FLAGS    "-fprofile-instr-generate")
        else()
            if(NOT CIE_PGO_PROFILE OR NOT EXISTS "${CIE_PGO_PROFILE}")
                message(FATAL_ERROR
                    "Clang-family PGO 'use' requires CIE_PGO_PROFILE to point "
                    "to an existing .profdata file (got '${CIE_PGO_PROFILE}').")
            endif()
            list(APPEND CIE_PGO_COMPILE_FLAGS
                "-fprofile-instr-use=${CIE_PGO_PROFILE}"
                # Not every function/translation unit is covered by the
                # training workload. Clang's corresponding diagnostics must
                # not become errors in -Werror builds.
                "-Wno-profile-instr-missing"
                "-Wno-profile-instr-out-of-date"
                "-Wno-profile-instr-unprofiled")
        endif()
    endif()

    message(STATUS "PGO phase: ${CIE_PGO_MODE} (profile: '${CIE_PGO_PROFILE}')")
endif()


# ---------------------------------------------------------------------------
# Per-target application
# ---------------------------------------------------------------------------
function(cie_apply_optimizations target)
    get_target_property(_type ${target} TYPE)

    # Native architecture tuning.
    if(CIE_NATIVE_ARCH_FLAGS)
        target_compile_options(${target} PRIVATE ${CIE_NATIVE_ARCH_FLAGS})
    endif()

    # Flags shared by all targets.
    if(CIE_COMMON_COMPILE_FLAGS)
        target_compile_options(${target} PRIVATE ${CIE_COMMON_COMPILE_FLAGS})
    endif()

    # Shared-library-specific optimizations.
    if(_type STREQUAL "SHARED_LIBRARY" OR _type STREQUAL "MODULE_LIBRARY")
        if(CIE_ENABLE_NO_SEMANTIC_INTERPOSITION AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
            target_compile_options(${target} PRIVATE "-fno-semantic-interposition")
        endif()
        if(CIE_ENABLE_VISIBILITY_INLINES_HIDDEN
           AND (CIE_CLANG_LIKE OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU"))
            target_compile_options(${target} PRIVATE "-fvisibility-inlines-hidden")
        endif()
    endif()

    # Link flags (not meaningful for static/object libraries).
    if(NOT _type STREQUAL "STATIC_LIBRARY" AND NOT _type STREQUAL "OBJECT_LIBRARY")
        if(CIE_COMMON_LINK_FLAGS)
            target_link_options(${target} PRIVATE ${CIE_COMMON_LINK_FLAGS})
        endif()
        if(CIE_PGO_LINK_FLAGS)
            target_link_options(${target} PRIVATE ${CIE_PGO_LINK_FLAGS})
        endif()
    endif()

    # PGO compile flags.
    if(CIE_PGO_COMPILE_FLAGS)
        target_compile_options(${target} PRIVATE ${CIE_PGO_COMPILE_FLAGS})
    endif()

    # LTO / IPO. Debug builds are excluded by default because LTO makes them
    # very slow to build and degrades debugging.
    if(CIE_ENABLE_LTO AND NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        if(NOT DEFINED CIE_IPO_SUPPORTED)
            check_ipo_supported(RESULT _ipo LANGUAGES CXX)
            set(CIE_IPO_SUPPORTED "${_ipo}" CACHE INTERNAL "")
        endif()
        if(CIE_IPO_SUPPORTED)
            set_property(TARGET ${target} PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
        else()
            message(WARNING
                "Interprocedural optimization is not supported by "
                "'${CMAKE_CXX_COMPILER_ID}'; LTO is disabled for ${target}.")
        endif()
    endif()
endfunction()


# ---------------------------------------------------------------------------
# Configuration summary
# ---------------------------------------------------------------------------
message(STATUS
    "CiE compiler options: "
    "LTO=${CIE_ENABLE_LTO}, "
    "O=${CIE_EFFECTIVE_OPTIMIZATION}, "
    "native=${CIE_ENABLE_NATIVE_ARCH}, "
    "fast-math=${CIE_ENABLE_FAST_MATH}, "
    "PGO=${CIE_ENABLE_PGO}, "
    "Python=${CIE_ENABLE_PYTHON}, "
    "split-dwarf=${CIE_ENABLE_SPLIT_DWARF}")
