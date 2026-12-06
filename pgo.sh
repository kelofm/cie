#!/bin/bash
#
# Two-phase profile-guided optimization workflow for CiE.
#
# Phase 1 builds an instrumented tree, runs the configured training workload
# (poisson2D by default) and leaves the profiles in an external directory.
# Phase 2 wipes the CMake cache of the same build directory and rebuilds with
# the collected profiles. Using the same build directory for both phases is
# important for GCC, whose .gcda file names encode the absolute object path.
#
# Examples:
#   ./pgo.sh                       # AdaptiveCpp/Clang, RelWithDebInfo
#   ./pgo.sh -c gcc                # GCC
#   ./pgo.sh -c acpp -f -O 3       # fast-math + -O3 (benchmark experiment)
#   ./pgo.sh -r 3                  # three training runs
#
set -euo pipefail

scriptDir="$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"

compiler="acpp"
buildType="RelWithDebInfo"
buildDir="$scriptDir/build-pgo"
profileRoot="$scriptDir/build-pgo-profile"
configDir="$scriptDir/executables/fem_examples/src/poisson2D/closed_dirichlet_loop"
trainingRuns=2
jobCount=""
buildFlags=()

print_help() {
    echo "Usage: $(basename "$0") [OPTION [ARGUMENT]]"
    echo "-b build-dir      : Build directory used for both phases (default: build-pgo)."
    echo "-c compiler-name  : Compiler family [gcc, clang, intel, acpp] (default: acpp)."
    echo "-d config-dir     : Directory containing the training config.json."
    echo "-f                : Enable fast-math (non-IEEE; benchmark only)."
    echo "-h                : Print this help and exit."
    echo "-j job-count      : Number of compilation jobs."
    echo "-L                : Disable LTO."
    echo "-n                : Disable native CPU tuning."
    echo "-O level          : Override the optimization level [0..3]."
    echo "-o cmake-option   : Forward an additional option to CMake (repeatable)."
    echo "-p profile-dir    : Directory for generated profiles (default: build-pgo-profile)."
    echo "-r run-count      : Number of training runs (default: 2)."
    echo "-t build-type     : Build type [Debug, Release, RelWithDebInfo]."
}

absolute_path() {
    python3 -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$1"
}

now_ns() {
    python3 -c 'import time; print(time.time_ns())'
}

find_llvm_profdata() {
    local cc="$1"
    local major=""
    major="$("$cc" --version 2>/dev/null | sed -nE 's/.*clang version ([0-9]+).*/\1/p' | head -1)"
    local candidate
    if [ -n "$major" ]; then
        candidate="llvm-profdata-${major}"
        if command -v "$candidate" >/dev/null 2>&1; then
            command -v "$candidate"
            return 0
        fi
    fi
    if command -v llvm-profdata >/dev/null 2>&1; then
        command -v llvm-profdata
        return 0
    fi
    return 1
}

while getopts ":b:c:d:fhj:LnO:o:p:r:t:" arg; do
    case "$arg" in
        b) buildDir="$OPTARG" ;;
        c) compiler="$OPTARG" ;;
        d) configDir="$OPTARG" ;;
        f) buildFlags+=("-f") ;;
        h) print_help; exit 0 ;;
        j) jobCount="$OPTARG" ;;
        L) buildFlags+=("-L") ;;
        n) buildFlags+=("-n") ;;
        O) buildFlags+=("-O" "$OPTARG") ;;
        o) buildFlags+=("-o" "$OPTARG") ;;
        p) profileRoot="$OPTARG" ;;
        r) trainingRuns="$OPTARG" ;;
        t) buildType="$OPTARG" ;;
        \?) print_help; echo "Error: unknown option -$OPTARG" >&2; exit 1 ;;
        :) print_help; echo "Error: option -$OPTARG requires an argument" >&2; exit 1 ;;
    esac
done

buildDir="$(absolute_path "$buildDir")"
profileRoot="$(absolute_path "$profileRoot")"
configDir="$(absolute_path "$configDir")"

if [ ! -f "$configDir/config.json" ]; then
    echo "Error: training configuration '$configDir/config.json' not found." >&2
    exit 1
fi

if [ -z "$jobCount" ]; then
    case "$(uname -s)" in
        Linux*) jobCount="$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN)" ;;
        Darwin*) jobCount="$(sysctl -n hw.physicalcpu)" ;;
        *) jobCount=1 ;;
    esac
fi

case "$compiler" in
    gcc) family="gnu" ;;
    clang|acpp|intel) family="clang" ;;
    *)
        echo "Error: unsupported compiler family '$compiler'." >&2
        exit 1
        ;;
esac

# Clean the profile directory: stale profiles from a previous run must not be
# mixed with the new ones.
rm -rf "$profileRoot"
mkdir -p "$profileRoot"

commonBuildArgs=(
    "$scriptDir/build.sh"
    -c "$compiler"
    -t "$buildType"
    -b "$buildDir"
    -i "$buildDir/install"
    -j "$jobCount"
    -T
    -a cieutils -a linalg -a geo -a fem -a fem_examples
    "${buildFlags[@]+"${buildFlags[@]}"}"
)

echo "=== PGO phase 1/2: instrumented build ==="
"${commonBuildArgs[@]}" -P generate -R "$profileRoot"

if [ "$family" = "gnu" ]; then
    if ! find "$profileRoot" -name '*.gcda' -print -quit | grep -q .; then
        echo "Error: GCC did not produce any .gcda files in '$profileRoot'." >&2
        exit 1
    fi
else
    profdata="$(find_llvm_profdata "$compiler")" || {
        echo "Error: could not find a matching llvm-profdata for '$compiler'." >&2
        exit 1
    }
fi

echo "=== PGO training: $trainingRuns run(s) in $configDir ==="
pushd "$configDir" >/dev/null
for ((i = 1; i <= trainingRuns; ++i)); do
    start="$(now_ns)"
    if [ "$family" = "gnu" ]; then
        "$buildDir/bin/poisson2D" config.json
    else
        LLVM_PROFILE_FILE="$profileRoot/poisson2D-%p.profraw" \
            "$buildDir/bin/poisson2D" config.json
    fi
    end="$(now_ns)"
    echo "training run $i: $(( (end - start) / 1000000 )) ms"
done
popd >/dev/null

if [ "$family" = "gnu" ]; then
    profilePath="$profileRoot"
    echo "Profile files: $(find "$profileRoot" -name '*.gcda' | wc -l)"
else
    shopt -s nullglob
    rawProfiles=("$profileRoot"/*.profraw)
    shopt -u nullglob
    if [ ${#rawProfiles[@]} -eq 0 ]; then
        echo "Error: no .profraw files were produced in '$profileRoot'." >&2
        exit 1
    fi
    profilePath="$profileRoot/default.profdata"
    "$profdata" merge -o "$profilePath" "${rawProfiles[@]}"
    echo "Merged $((${#rawProfiles[@]})) profile(s) into '$profilePath'."
fi

echo "=== PGO phase 2/2: optimized build ==="
# build.sh wipes the CMake cache, but the profile directory lives outside the
# build tree and survives. Keeping the same build directory path is required
# for GCC to find the .gcda files again.
"${commonBuildArgs[@]}" -P use -R "$profilePath"

echo "=== Verifying optimized build ==="
pushd "$configDir" >/dev/null
start="$(now_ns)"
"$buildDir/bin/poisson2D" config.json >/dev/null 2>&1
end="$(now_ns)"
mainTime="$(grep -o "< main | [0-9]* \[ms\]" cie.log | tail -1 || true)"
popd >/dev/null
echo "PGO build: $(( (end - start) / 1000000 )) ms wall ${mainTime:+($mainTime)}"
