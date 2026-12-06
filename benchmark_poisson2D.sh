#!/bin/bash
#
# Benchmark poisson2D across compiler/optimization configurations.
#
# Each configuration gets its own clean build directory (build.sh wipes the
# CMake cache on every invocation) and is run several times. The script reports
# wall-clock time and the '< main | ...' time printed by the application.
#
# Examples:
#   ./benchmark_poisson2D.sh                          # acpp, baseline/lto/lto-native
#   ./benchmark_poisson2D.sh -c gcc -r 5 all
#   ./benchmark_poisson2D.sh -c acpp lto-native pgo
#
set -euo pipefail

scriptDir="$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"

compiler="acpp"
buildType="RelWithDebInfo"
reps=3
baseDir="$scriptDir/build-bench"
configDir="$scriptDir/executables/fem_examples/src/poisson2D/closed_dirichlet_loop"
jobCount=""
skipBuild=0
configs=()

print_help() {
    echo "Usage: $(basename "$0") [OPTION [ARGUMENT]] [CONFIG ...]"
    echo "Configurations:"
    echo "  baseline            shared libraries, -O2, no LTO, no native tuning"
    echo "  static              static libraries, -O2, no LTO, no native tuning"
    echo "  lto                 static libraries, -O2, LTO, no native tuning"
    echo "  lto-native          static libraries, -O2, LTO, native tuning"
    echo "  lto-native-o3       static libraries, -O3, LTO, native tuning (project default)"
    echo "  lto-native-fastmath lto-native with -ffast-math (numerics change!)"
    echo "  pgo                 static libraries, LTO, native tuning, PGO (project default -O3)"
    echo "  all                 all of the above"
    echo "Options:"
    echo "-b base-dir       : Directory for build trees and results (default: build-bench)."
    echo "-c compiler-name  : Compiler family [gcc, clang, intel, acpp] (default: acpp)."
    echo "-d config-dir     : Directory containing the poisson2D config.json."
    echo "-h                : Print this help and exit."
    echo "-j job-count      : Number of compilation jobs."
    echo "-r repetitions    : Number of runs per configuration (default: 3)."
    echo "-s                : Skip building; reuse existing build directories."
    echo "-t build-type     : Build type [Debug, Release, RelWithDebInfo]."
}

now_ns() {
    python3 -c 'import time; print(time.time_ns())'
}

absolute_path() {
    python3 -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$1"
}

while getopts ":b:c:d:hj:r:st:" arg; do
    case "$arg" in
        b) baseDir="$OPTARG" ;;
        c) compiler="$OPTARG" ;;
        d) configDir="$OPTARG" ;;
        h) print_help; exit 0 ;;
        j) jobCount="$OPTARG" ;;
        r) reps="$OPTARG" ;;
        s) skipBuild=1 ;;
        t) buildType="$OPTARG" ;;
        \?) print_help; echo "Error: unknown option -$OPTARG" >&2; exit 1 ;;
        :) print_help; echo "Error: option -$OPTARG requires an argument" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [ ${#configs[@]} -eq 0 ] && [ $# -gt 0 ]; then
    configs=("$@")
elif [ ${#configs[@]} -eq 0 ]; then
    configs=(baseline lto lto-native)
fi

# Expand 'all' without associative arrays (macOS ships bash 3.2).
if [ "${configs[0]}" = "all" ]; then
    configs=(baseline static lto lto-native lto-native-o3 lto-native-fastmath pgo)
fi

baseDir="$(absolute_path "$baseDir")"
configDir="$(absolute_path "$configDir")"

if [ ! -f "$configDir/config.json" ]; then
    echo "Error: '$configDir/config.json' not found." >&2
    exit 1
fi

if [ -z "$jobCount" ]; then
    case "$(uname -s)" in
        Linux*) jobCount="$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN)" ;;
        Darwin*) jobCount="$(sysctl -n hw.physicalcpu)" ;;
        *) jobCount=1 ;;
    esac
fi

mkdir -p "$baseDir/logs"

config_flags() {
    flags=()
    case "$1" in
        baseline)
            # Reproduce the pre-optimization configuration as closely as
            # possible: shared libraries, -O2, no LTO/native tuning, and none
            # of the new optional flags.
            flags=(-O 2 -L -n
                -o -DCIEUTILS_BUILD_SHARED_LIBRARY=ON
                -o -DLINALG_BUILD_SHARED_LIBRARY=ON
                -o -DGEO_BUILD_SHARED_LIBRARY=ON
                -o -DFEM_BUILD_SHARED_LIBRARY=ON
                -o -DCIE_ENABLE_FNO_PLT=OFF
                -o -DCIE_ENABLE_SPLIT_DWARF=OFF
                -o -DCIE_ENABLE_NO_SEMANTIC_INTERPOSITION=OFF
                -o -DCIE_ENABLE_VISIBILITY_INLINES_HIDDEN=OFF
                -o -DCIE_ENABLE_AS_NEEDED=OFF)
            ;;
        static)               flags=(-O 2 -L -n) ;;
        lto)                  flags=(-O 2 -n) ;;
        lto-native)           flags=(-O 2) ;;
        lto-native-o3)        flags=(-O 3) ;;
        lto-native-fastmath)  flags=(-O 2 -f) ;;
        pgo)                  flags=() ;;
        *)
            echo "Error: unknown configuration '$1'." >&2
            exit 1
            ;;
    esac
}

build_config() {
    local config="$1"
    local buildDir="$baseDir/$config"
    local log="$baseDir/logs/$config-build.log"
    config_flags "$config"  # sets 'flags'

    if [ "$skipBuild" -eq 1 ]; then
        echo "[$config] skipping build"
        return
    fi

    echo "[$config] building..."
    if [ "$config" = "pgo" ]; then
        "$scriptDir/pgo.sh" \
            -c "$compiler" \
            -t "$buildType" \
            -b "$buildDir" \
            -p "$baseDir/pgo-profile" \
            -j "$jobCount" \
            "${flags[@]+"${flags[@]}"}" > "$log" 2>&1
    else
        "$scriptDir/build.sh" \
            -c "$compiler" \
            -t "$buildType" \
            -b "$buildDir" \
            -i "$buildDir/install" \
            -j "$jobCount" \
            -T \
            -a cieutils -a linalg -a geo -a fem -a fem_examples \
            "${flags[@]+"${flags[@]}"}" > "$log" 2>&1
    fi
}

run_config() {
    local config="$1"
    local buildDir="$baseDir/$config"
    local results="$baseDir/$config.results"

    if [ ! -x "$buildDir/bin/poisson2D" ]; then
        echo "Error: '$buildDir/bin/poisson2D' not found; build the configuration first." >&2
        exit 1
    fi

    : > "$results"
    echo "[$config] running $reps time(s)..."
    pushd "$configDir" >/dev/null
    for ((i = 1; i <= reps; ++i)); do
        local log="$baseDir/logs/$config-run-$i.log"
        local start end status=0
        rm -f cie.log
        start="$(now_ns)"
        if "$buildDir/bin/poisson2D" config.json > "$log" 2>&1; then
            status=0
        else
            status=$?
        fi
        end="$(now_ns)"
        local wall_ms=$(( (end - start) / 1000000 ))
        local main_ms
        main_ms="$(grep -o '< main | [0-9]* \[ms\]' cie.log | tail -1 | awk '{print $4}' || true)"
        if [ -f cie.log ]; then
            cp cie.log "$baseDir/logs/$config-run-$i.cie.log"
        fi
        if [ "$status" -ne 0 ]; then
            echo "FAIL $status $wall_ms ${main_ms:-0}" >> "$results"
        else
            echo "$wall_ms ${main_ms:-0}" >> "$results"
        fi
    done
    popd >/dev/null
}

median() {
    sort -n | awk '{a[NR]=$1} END {if (NR == 0) print 0; else print a[int((NR + 1) / 2)]}'
}

for config in "${configs[@]}"; do
    build_config "$config"
    run_config "$config"
done

echo
printf '%-24s %12s %12s %12s\n' "configuration" "min wall/ms" "median/ms" "min main/ms"
printf '%-24s %12s %12s %12s\n' "-------------" "-----------" "---------" "-----------"
for config in "${configs[@]}"; do
    results="$baseDir/$config.results"
    if [ -f "$results" ]; then
        if grep -q '^FAIL' "$results"; then
            printf '%-24s %12s %12s %12s\n' "$config" "FAILED" "-" "-"
        else
            minWall="$(awk '$1 ~ /^[0-9]+$/ {print $1}' "$results" | sort -n | head -1)"
            medWall="$(awk '$1 ~ /^[0-9]+$/ {print $1}' "$results" | median)"
            minMain="$(awk '$1 ~ /^[0-9]+$/ {print $2}' "$results" | sort -n | head -1)"
            printf '%-24s %12s %12s %12s\n' "$config" "$minWall" "$medWall" "$minMain"
        fi
    fi
done
echo
echo "Raw results: $baseDir/<config>.results"
echo "Logs:        $baseDir/logs"
