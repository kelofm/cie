#pragma once

// --- Linalg Includes ---
#include "packages/utilities/inc/CSRView.hpp"

// --- Utility Includes ---
#include "packages/concurrency/inc/ParallelFor.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/macros/inc/checks.hpp"
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cie::linalg::detail {

template <class TIndex>
TIndex findEntry(std::span<const TIndex> rowExtents,
                 std::span<const TIndex> columnIndices,
                 TIndex iRow,
                 TIndex iColumn) {
    const auto begin = columnIndices.begin() + rowExtents[iRow];
    const auto end = columnIndices.begin() + rowExtents[iRow + 1];
    const auto it = std::lower_bound(begin, end, iColumn);
    if (it != end && *it == iColumn)
        return static_cast<TIndex>(std::distance(columnIndices.begin(), it));
    return std::numeric_limits<TIndex>::max();
} // findEntry

/// @brief Backend-independent host-side data shared by the incomplete
///        factorizations.
/// @details The sparsity pattern and the diagonally scaled matrix entries are
///          needed by every incomplete factorization, regardless of the
///          backend that eventually stores and applies the factors.
template <class TIndex, class TValue> struct FactorizationData {
    std::vector<TIndex> rowExtents;

    std::vector<TIndex> columnIndices;

    std::vector<TIndex> rowDiagonalIndices;

    std::vector<TIndex> entryRows;

    std::vector<TValue> scaling;

    std::vector<TValue> scaledEntries;

    [[nodiscard]] TIndex rowCount() const noexcept {
        return static_cast<TIndex>(rowExtents.size() - 1);
    }

    [[nodiscard]] TIndex entryCount() const noexcept {
        return static_cast<TIndex>(scaledEntries.size());
    }
}; // struct FactorizationData

template <class TIndex, class TValue>
FactorizationData<TIndex, TValue>
buildFactorizationData(TIndex columnCount,
                       std::span<const TIndex> rowExtents,
                       std::span<const TIndex> columnIndices,
                       std::span<const TValue> entries,
                       bool diagonalScaling) {
    CIE_CHECK(0 < rowExtents.size(),
              std::format("expecting the row extents of a CSR matrix to have "
                          "at least 1 entry, but it has none"))
    CIE_CHECK(static_cast<TIndex>(rowExtents.size() - 1) == columnCount,
              std::format("the CSR matrix must be square: {} rows, {} columns",
                          rowExtents.size() - 1,
                          columnCount))
    CIE_CHECK(
        columnIndices.size() == entries.size(),
        std::format("number of column indices ({}) is inconsistent with the "
                    "number of entries ({}) in the provided CSR matrix",
                    columnIndices.size(),
                    entries.size()))

    const TIndex rowCount = static_cast<TIndex>(rowExtents.size() - 1);
    const TIndex entryCount = static_cast<TIndex>(entries.size());
    const TIndex invalid = std::numeric_limits<TIndex>::max();

    FactorizationData<TIndex, TValue> result;
    result.rowExtents.assign(rowExtents.begin(), rowExtents.end());
    result.columnIndices.assign(columnIndices.begin(), columnIndices.end());
    result.rowDiagonalIndices.resize(rowCount);
    result.entryRows.resize(entryCount);

    // Find diagonals and assign each entry to its row.
    for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
        const TIndex iDiagonal =
            findEntry(rowExtents, columnIndices, iRow, iRow);
        CIE_CHECK(iDiagonal != invalid,
                  std::format("row {} has no diagonal entry", iRow))
        CIE_CHECK(
            static_cast<TValue>(entries[iDiagonal]) != static_cast<TValue>(0),
            std::format("row {} has an explicit zero on its diagonal", iRow))
        result.rowDiagonalIndices[iRow] = iDiagonal;

        for (TIndex iEntry = rowExtents[iRow]; iEntry < rowExtents[iRow + 1];
             ++iEntry)
            result.entryRows[iEntry] = iRow;
    } // for iRow in range(rowCount)

    // Diagonal scaling and initial guess (the scaled matrix itself).
    result.scaling.resize(rowCount, static_cast<TValue>(1));
    if (diagonalScaling) {
        for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
            const TValue diagonal =
                static_cast<TValue>(entries[result.rowDiagonalIndices[iRow]]);
            result.scaling[iRow] =
                static_cast<TValue>(1) / std::sqrt(std::abs(diagonal));
        }
    }

    result.scaledEntries.resize(entryCount);
    for (TIndex iEntry = 0; iEntry < entryCount; ++iEntry) {
        const TIndex iRow = result.entryRows[iEntry];
        const TIndex iColumn = columnIndices[iEntry];
        result.scaledEntries[iEntry] = static_cast<TValue>(entries[iEntry]) *
                                       result.scaling[iRow] *
                                       result.scaling[iColumn];
    } // for iEntry in range(entryCount)

    return result;
} // buildFactorizationData

/// @brief Interaction graph of an incomplete factorization.
/// @details For every factor entry, @ref offsets determines the range of
///          bilinear terms @f$f_{first} f_{second}@f$ that participate in its
///          update. The graph is stored in compressed form so it can be copied
///          to a backend unchanged.
template <class TIndex> struct InteractionGraph {
    std::vector<TIndex> offsets;

    std::vector<TIndex> firstIndices;

    std::vector<TIndex> secondIndices;

    [[nodiscard]] TIndex targetCount() const noexcept {
        return static_cast<TIndex>(offsets.size() - 1);
    }
}; // struct InteractionGraph

template <class TIndex>
InteractionGraph<TIndex> makeInteractionGraph(
    const std::vector<std::vector<std::pair<TIndex, TIndex>>>& rInteractions) {
    InteractionGraph<TIndex> graph;
    graph.offsets.resize(rInteractions.size() + 1ul, static_cast<TIndex>(0));
    for (std::size_t iEntry = 0ul; iEntry < rInteractions.size(); ++iEntry)
        graph.offsets[iEntry + 1ul] =
            graph.offsets[iEntry] +
            static_cast<TIndex>(rInteractions[iEntry].size());

    graph.firstIndices.reserve(graph.offsets.back());
    graph.secondIndices.reserve(graph.offsets.back());
    for (const auto& rEntryInteractions : rInteractions)
        for (const auto& rInteraction : rEntryInteractions) {
            graph.firstIndices.push_back(rInteraction.first);
            graph.secondIndices.push_back(rInteraction.second);
        }

    return graph;
} // makeInteractionGraph

/// @brief Build the interaction graph of the ILU(0) update formulas.
template <class TIndex, class TValue>
InteractionGraph<TIndex>
buildILU0Interactions(const FactorizationData<TIndex, TValue>& rData) {
    const TIndex rowCount = rData.rowCount();
    const TIndex entryCount = rData.entryCount();
    const TIndex invalid = std::numeric_limits<TIndex>::max();

    // A pair (e_ik,e_kj) contributes to e_ij if both entries exist and the
    // update formula for e_ij includes k in its sum.
    std::vector<std::vector<std::pair<TIndex, TIndex>>> interactions(
        entryCount);
    for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
        for (TIndex iLowerEntry = rData.rowExtents[iRow];
             iLowerEntry < rData.rowExtents[iRow + 1];
             ++iLowerEntry) {
            const TIndex k = rData.columnIndices[iLowerEntry];
            if (iRow <= k)
                continue; // L entries are strictly lower.

            for (TIndex iUpperEntry = rData.rowExtents[k];
                 iUpperEntry < rData.rowExtents[k + 1];
                 ++iUpperEntry) {
                const TIndex j = rData.columnIndices[iUpperEntry];
                if (j < k)
                    continue; // U entries are upper triangular (including the diagonal).

                const TIndex iTargetEntry =
                    findEntry(std::span<const TIndex>(rData.rowExtents),
                              std::span<const TIndex>(rData.columnIndices),
                              iRow,
                              j);
                if (iTargetEntry == invalid)
                    continue;

                // For an L entry (i > j), the sum only runs up to j - 1.
                if (j < iRow && j <= k)
                    continue;

                interactions[iTargetEntry].emplace_back(iLowerEntry,
                                                        iUpperEntry);
            } // for iUpperEntry in row k
        } // for iLowerEntry in row iRow
    } // for iRow in range(rowCount)

    return makeInteractionGraph(interactions);
} // buildILU0Interactions

/// @brief Build the interaction graph of the IC(0) update formulas.
template <class TIndex, class TValue>
InteractionGraph<TIndex>
buildIC0Interactions(const FactorizationData<TIndex, TValue>& rData) {
    const TIndex rowCount = rData.rowCount();
    const TIndex entryCount = rData.entryCount();
    const TIndex invalid = std::numeric_limits<TIndex>::max();

    // A pair (e_ki,e_kj) contributes to e_{min(i,j),max(i,j)} if the target
    // entry exists in the upper triangular sparsity pattern.
    std::vector<std::vector<std::pair<TIndex, TIndex>>> interactions(
        entryCount);
    for (TIndex k = 0; k < rowCount; ++k) {
        for (TIndex iFirst = rData.rowExtents[k];
             iFirst < rData.rowExtents[k + 1];
             ++iFirst) {
            if (rData.columnIndices[iFirst] <= k)
                continue; // only strictly upper entries of row k

            for (TIndex iSecond = iFirst; iSecond < rData.rowExtents[k + 1];
                 ++iSecond) {
                if (rData.columnIndices[iSecond] <= k)
                    continue;

                const TIndex i = std::min(rData.columnIndices[iFirst],
                                          rData.columnIndices[iSecond]);
                const TIndex j = std::max(rData.columnIndices[iFirst],
                                          rData.columnIndices[iSecond]);
                const TIndex iTargetEntry =
                    findEntry(std::span<const TIndex>(rData.rowExtents),
                              std::span<const TIndex>(rData.columnIndices),
                              i,
                              j);
                if (iTargetEntry != invalid)
                    interactions[iTargetEntry].emplace_back(iFirst, iSecond);
            } // for iSecond
        } // for iFirst
    } // for k

    return makeInteractionGraph(interactions);
} // buildIC0Interactions

/// @brief CSC-like structure of the strictly upper triangular entries.
template <class TIndex> struct ColumnPattern {
    std::vector<TIndex> offsets;

    std::vector<TIndex> entryIndices;
}; // struct ColumnPattern

template <class TIndex, class TValue>
ColumnPattern<TIndex>
buildStrictUpperColumnPattern(const FactorizationData<TIndex, TValue>& rData) {
    const TIndex rowCount = rData.rowCount();
    const TIndex entryCount = rData.entryCount();

    ColumnPattern<TIndex> pattern;
    pattern.offsets.assign(rowCount + 1ul, static_cast<TIndex>(0));
    for (TIndex iEntry = 0; iEntry < entryCount; ++iEntry) {
        const TIndex iRow = rData.entryRows[iEntry];
        const TIndex iColumn = rData.columnIndices[iEntry];
        if (iRow < iColumn)
            ++pattern.offsets[iColumn + 1];
    }
    for (TIndex iRow = 0; iRow < rowCount; ++iRow)
        pattern.offsets[iRow + 1] += pattern.offsets[iRow];

    pattern.entryIndices.resize(pattern.offsets.back());
    std::vector<TIndex> cursors(pattern.offsets.begin(),
                                pattern.offsets.end() - 1);
    for (TIndex iEntry = 0; iEntry < entryCount; ++iEntry) {
        const TIndex iRow = rData.entryRows[iEntry];
        const TIndex iColumn = rData.columnIndices[iEntry];
        if (iRow < iColumn)
            pattern.entryIndices[cursors[iColumn]++] = iEntry;
    }

    return pattern;
} // buildStrictUpperColumnPattern

/// @brief Perform one in-place IC(0) sweep in Gaussian elimination order.
/// @return @p false if a non-positive or non-finite pivot was encountered.
template <class TIndex, class TValue>
bool sweepIC0(const FactorizationData<TIndex, TValue>& rData,
              const InteractionGraph<TIndex>& rInteractions,
              TValue shift,
              std::span<TValue> factor) {
    const TIndex rowCount = rData.rowCount();
    for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
        for (TIndex iEntry = rData.rowExtents[iRow];
             iEntry < rData.rowExtents[iRow + 1];
             ++iEntry) {
            const TIndex iColumn = rData.columnIndices[iEntry];
            if (iColumn < iRow)
                continue;

            TValue sum = static_cast<TValue>(0);
            for (TIndex iInteraction = rInteractions.offsets[iEntry];
                 iInteraction < rInteractions.offsets[iEntry + 1];
                 ++iInteraction)
                sum += factor[rInteractions.firstIndices[iInteraction]] *
                       factor[rInteractions.secondIndices[iInteraction]];

            TValue diagonalEntry = rData.scaledEntries[iEntry] - sum;
            if (iRow == iColumn) {
                diagonalEntry += shift;
                if (!std::isfinite(diagonalEntry) ||
                    !(static_cast<TValue>(0) < diagonalEntry))
                    return false;
                factor[iEntry] = std::sqrt(diagonalEntry);
            } else {
                const TValue diagonal = factor[rData.rowDiagonalIndices[iRow]];
                if (!std::isfinite(diagonal) ||
                    !(static_cast<TValue>(0) < diagonal))
                    return false;
                factor[iEntry] = diagonalEntry / diagonal;
            }
        } // for iEntry
    } // for iRow

    return true;
} // sweepIC0

/// @brief Compute the IC(0) factors on the host and select a diagonal shift.
/// @details The returned factor contains the first row-ordered sweep. The
///          diagonal shift (explicit or automatically selected) is applied to
///          @p rData before returning.
template <class TIndex, class TValue>
std::vector<TValue>
computeIC0HostFactorization(FactorizationData<TIndex, TValue>& rData,
                            const InteractionGraph<TIndex>& rInteractions,
                            std::optional<TValue> diagonalShift) {
    std::vector<TValue> factor(rData.entryCount(), static_cast<TValue>(0));
    const auto attempt = [&](TValue shift) -> bool {
        std::fill(factor.begin(), factor.end(), static_cast<TValue>(0));
        return sweepIC0(rData, rInteractions, shift, std::span<TValue>(factor));
    };

    TValue shift = static_cast<TValue>(0);
    if (diagonalShift.has_value()) {
        shift = diagonalShift.value();
        CIE_CHECK(
            attempt(shift),
            std::format("IC(0) breakdown with the requested diagonal shift {}",
                        shift))
    } else if (!attempt(shift)) {
        shift = static_cast<TValue>(1e-2);
        bool found = false;
        for (std::size_t iAttempt = 0ul; iAttempt < 0x20ul; ++iAttempt) {
            if (attempt(shift)) {
                found = true;
                break;
            }
            shift *= static_cast<TValue>(2);
        } // for iAttempt
        CIE_CHECK(found,
                  "IC(0) breakdown: no acceptable diagonal shift was found")
    }

    // Apply the shift to the diagonals of the scaled matrix.
    if (!(shift == static_cast<TValue>(0)))
        for (TIndex iRow = 0; iRow < rData.rowCount(); ++iRow)
            rData.scaledEntries[rData.rowDiagonalIndices[iRow]] += shift;

    return factor;
} // computeIC0HostFactorization

template <class TIndex, class TValue>
void checkIC0Pivots(const FactorizationData<TIndex, TValue>& rData,
                    std::span<const TValue> factor) {
    for (TIndex iRow = 0; iRow < rData.rowCount(); ++iRow) {
        const TValue diagonal = factor[rData.rowDiagonalIndices[iRow]];
        CIE_CHECK(
            std::isfinite(diagonal) && static_cast<TValue>(0) < diagonal,
            std::format("IC(0) breakdown: non-positive pivot {} in row {}",
                        diagonal,
                        iRow))
    } // for iRow
} // checkIC0Pivots

/// @brief Copy a vector from a linalg space to host memory.
template <class TSpace, class T>
std::vector<T> copyToHost(TSpace& rSpace, std::span<const T> source) {
    std::vector<T> output(source.size());
    if (!source.empty())
        rSpace.assign(rSpace.view(std::span<T>(output)),
                      rSpace.view(std::span<const T>(source)));
    return output;
} // copyToHost

/// @brief Create a linalg space vector and fill it from host memory.
template <class TSpace, class T>
typename TSpace::Vector makeVectorFrom(TSpace& rSpace,
                                       std::span<const T> source) {
    typename TSpace::Vector output = rSpace.makeVector(source.size());
    if (!source.empty())
        rSpace.assign(rSpace.view(output),
                      rSpace.view(std::span<const T>(source)));
    return output;
} // makeVectorFrom

template <class TSpace, class T>
typename TSpace::Vector makeVectorFrom(TSpace& rSpace,
                                       const std::vector<T>& rSource) {
    return makeVectorFrom(rSpace, std::span<const T>(rSource));
} // makeVectorFrom

template <class TIndex, class TFunction>
void parallelFor(TIndex count,
                 OptionalRef<mp::ThreadPoolBase> maybeThreads,
                 TFunction function) {
    if (count == static_cast<TIndex>(0))
        return;

    if (maybeThreads.has_value())
        mp::ParallelFor<TIndex>(maybeThreads.value()).execute(count, function);
    else
        for (TIndex i = 0; i < count; ++i)
            function(i);
} // parallelFor

/// @brief Work buffers for applying an incomplete factorization through a
///        truncated Neumann series.
template <class TSpace> struct NeumannBuffers {
    NeumannBuffers() noexcept = default;

    NeumannBuffers(TSpace& rSpace, std::size_t size)
        : previous(rSpace.makeVector(size))
        , next(rSpace.makeVector(size))
        , intermediate(rSpace.makeVector(size))
        , result(rSpace.makeVector(size)) {}

    typename TSpace::Vector previous;

    typename TSpace::Vector next;

    typename TSpace::Vector intermediate;

    typename TSpace::Vector result;
}; // struct NeumannBuffers

template <class TIndex, class TValue>
std::vector<TValue> extractDiagonal(std::span<const TIndex> rowDiagonalIndices,
                                    std::span<const TValue> entries) {
    std::vector<TValue> diagonal(rowDiagonalIndices.size());
    for (std::size_t iRow = 0ul; iRow < rowDiagonalIndices.size(); ++iRow)
        diagonal[iRow] = entries[rowDiagonalIndices[iRow]];
    return diagonal;
} // extractDiagonal

template <class TIndex, class TValue> struct HostCSR {
    std::vector<TIndex> rowExtents;

    std::vector<TIndex> columnIndices;

    std::vector<TValue> entries;
}; // struct HostCSR

/// @brief Copy a CSR matrix from a linalg space to host memory.
template <class TSpace, class TIndex>
HostCSR<TIndex, typename TSpace::Value>
copyCSRToHost(CSRView<const typename TSpace::Value, const TIndex> matrix,
              TSpace& rScalarSpace,
              typename TSpace::template Rebind<TIndex>& rIndexSpace) {
    return HostCSR<TIndex, typename TSpace::Value>{
        copyToHost(rIndexSpace, matrix.rowExtents()),
        copyToHost(rIndexSpace, matrix.columnIndices()),
        copyToHost(rScalarSpace, matrix.entries())};
} // copyCSRToHost

/// @brief Host-side setup shared by the ILU(0) implementations.
template <class TIndex, class TValue> struct ILU0HostData {
    FactorizationData<TIndex, TValue> factorization;

    std::vector<TIndex> entryDiagonalIndices;

    InteractionGraph<TIndex> interactions;
}; // struct ILU0HostData

template <class TSpace, class TIndex>
ILU0HostData<TIndex, typename TSpace::Value>
buildILU0HostData(CSRView<const typename TSpace::Value, const TIndex> matrix,
                  TSpace& rScalarSpace,
                  typename TSpace::template Rebind<TIndex>& rIndexSpace,
                  bool diagonalScaling) {
    const auto hostCSR = copyCSRToHost(matrix, rScalarSpace, rIndexSpace);
    ILU0HostData<TIndex, typename TSpace::Value> result{
        buildFactorizationData<TIndex, typename TSpace::Value>(
            matrix.columnCount(),
            std::span<const TIndex>(hostCSR.rowExtents),
            std::span<const TIndex>(hostCSR.columnIndices),
            std::span<const typename TSpace::Value>(hostCSR.entries),
            diagonalScaling),
        {},
        {}};

    result.entryDiagonalIndices.resize(result.factorization.entryCount());
    for (TIndex iEntry = 0; iEntry < result.factorization.entryCount();
         ++iEntry)
        result.entryDiagonalIndices[iEntry] =
            result.factorization
                .rowDiagonalIndices[result.factorization.columnIndices[iEntry]];

    result.interactions = buildILU0Interactions(result.factorization);
    return result;
} // buildILU0HostData

/// @brief Host-side setup shared by the IC(0) implementations.
template <class TIndex, class TValue> struct IC0HostData {
    FactorizationData<TIndex, TValue> factorization;

    InteractionGraph<TIndex> interactions;

    ColumnPattern<TIndex> columnPattern;
}; // struct IC0HostData

template <class TSpace, class TIndex>
IC0HostData<TIndex, typename TSpace::Value>
buildIC0HostData(CSRView<const typename TSpace::Value, const TIndex> matrix,
                 TSpace& rScalarSpace,
                 typename TSpace::template Rebind<TIndex>& rIndexSpace,
                 bool diagonalScaling) {
    const auto hostCSR = copyCSRToHost(matrix, rScalarSpace, rIndexSpace);
    IC0HostData<TIndex, typename TSpace::Value> result{
        buildFactorizationData<TIndex, typename TSpace::Value>(
            matrix.columnCount(),
            std::span<const TIndex>(hostCSR.rowExtents),
            std::span<const TIndex>(hostCSR.columnIndices),
            std::span<const typename TSpace::Value>(hostCSR.entries),
            diagonalScaling),
        {},
        {}};

    result.interactions = buildIC0Interactions(result.factorization);
    result.columnPattern = buildStrictUpperColumnPattern(result.factorization);
    return result;
} // buildIC0HostData

template <class TIndex, class TValue>
void checkProductDimensions(CSRView<const TValue, const TIndex> lhs,
                            std::size_t inputSize,
                            std::size_t outputSize) {
    CIE_CHECK(
        static_cast<std::size_t>(lhs.rowCount()) == outputSize &&
            inputSize == static_cast<std::size_t>(lhs.columnCount()),
        std::format("Incompatible matrix-vector product: [{}x{}] * [{}] = [{}]",
                    lhs.rowCount(),
                    lhs.columnCount(),
                    inputSize,
                    outputSize))
} // checkProductDimensions

/// @brief Apply a truncated, relaxed Neumann series to a triangular solve.
/// @details Computes approximately
///          @f[
///             x = T^{-1} b \approx \sum_{j=0}^{m-1} (-\omega D^{-1} N)^j
///                 \omega D^{-1} b,
///          @f]
///          where @f$T = D + N@f$, @f$D@f$ is the diagonal (or the identity
///          for a unit triangular factor), and @f$N@f$ is the strict
///          triangular part. All iterations are Jacobi-style updates, so rows
///          are independent and the whole solve is parallelizable.
///
/// @tparam TDivideByDiagonal Whether @f$D@f$ is non-unit.
/// @param rMultiply Callable returning @f$N x@f$ for a given row.
/// @param rhsScaling Optional component-wise scaling applied to @p rhs.
template <bool TDivideByDiagonal, class TIndex, class TValue, class TMultiply>
void neumannSeries(TIndex rowCount,
                   std::size_t termCount,
                   TValue relaxation,
                   std::span<const TValue> diagonal,
                   std::span<const TValue> rhs,
                   std::span<const TValue> rhsScaling,
                   std::span<TValue> previous,
                   std::span<TValue> next,
                   std::span<TValue> sum,
                   TMultiply multiply,
                   OptionalRef<mp::ThreadPoolBase> maybeThreads) {
    parallelFor(rowCount, maybeThreads, [&](TIndex iRow) -> void {
        TValue value = rhs[iRow];
        if (!rhsScaling.empty())
            value *= rhsScaling[iRow];
        if constexpr (TDivideByDiagonal)
            value /= diagonal[iRow];
        value *= relaxation;
        previous[iRow] = value;
        sum[iRow] = value;
    });

    for (std::size_t iTerm = 1ul; iTerm < termCount; ++iTerm) {
        parallelFor(rowCount, maybeThreads, [&](TIndex iRow) -> void {
            TValue value =
                -relaxation * multiply(iRow, std::span<const TValue>(previous));
            if constexpr (TDivideByDiagonal)
                value /= diagonal[iRow];
            next[iRow] = value;
            sum[iRow] += value;
        });
        std::swap(previous, next);
    } // for iTerm
} // neumannSeries

/// @brief Approximate @f$U^{-1} b@f$ for an upper triangular factor.
template <class TIndex, class TValue>
void applyNeumannUpper(TIndex rowCount,
                       std::size_t termCount,
                       TValue relaxation,
                       std::span<const TIndex> rowExtents,
                       std::span<const TIndex> columnIndices,
                       std::span<const TValue> entries,
                       std::span<const TValue> diagonal,
                       std::span<const TValue> rhs,
                       std::span<const TValue> rhsScaling,
                       std::span<TValue> previous,
                       std::span<TValue> next,
                       std::span<TValue> sum,
                       OptionalRef<mp::ThreadPoolBase> maybeThreads) {
    const auto multiply = [rowExtents, columnIndices, entries](
                              TIndex iRow,
                              std::span<const TValue> previous) -> TValue {
        TValue value = static_cast<TValue>(0);
        for (TIndex iEntry = rowExtents[iRow]; iEntry < rowExtents[iRow + 1];
             ++iEntry) {
            const TIndex iColumn = columnIndices[iEntry];
            if (iRow < iColumn)
                value += entries[iEntry] * previous[iColumn];
        } // for iEntry
        return value;
    }; // multiply

    neumannSeries<true, TIndex, TValue>(rowCount,
                                        termCount,
                                        relaxation,
                                        diagonal,
                                        rhs,
                                        rhsScaling,
                                        previous,
                                        next,
                                        sum,
                                        multiply,
                                        maybeThreads);
} // applyNeumannUpper

/// @brief Approximate @f$U^{-T} b@f$ for an upper triangular factor,
///        traversing the factor by columns.
template <class TIndex, class TValue>
void applyNeumannUpperTransposed(TIndex rowCount,
                                 std::size_t termCount,
                                 TValue relaxation,
                                 std::span<const TIndex> columnOffsets,
                                 std::span<const TIndex> columnEntryIndices,
                                 std::span<const TIndex> entryRows,
                                 std::span<const TValue> entries,
                                 std::span<const TValue> diagonal,
                                 std::span<const TValue> rhs,
                                 std::span<const TValue> rhsScaling,
                                 std::span<TValue> previous,
                                 std::span<TValue> next,
                                 std::span<TValue> sum,
                                 OptionalRef<mp::ThreadPoolBase> maybeThreads) {
    const auto multiply =
        [columnOffsets, columnEntryIndices, entryRows, entries](
            TIndex iRow, std::span<const TValue> previous) -> TValue {
        TValue value = static_cast<TValue>(0);
        for (TIndex iColumnEntry = columnOffsets[iRow];
             iColumnEntry < columnOffsets[iRow + 1];
             ++iColumnEntry) {
            const TIndex iEntry = columnEntryIndices[iColumnEntry];
            value += entries[iEntry] * previous[entryRows[iEntry]];
        } // for iColumnEntry
        return value;
    }; // multiply

    neumannSeries<true, TIndex, TValue>(rowCount,
                                        termCount,
                                        relaxation,
                                        diagonal,
                                        rhs,
                                        rhsScaling,
                                        previous,
                                        next,
                                        sum,
                                        multiply,
                                        maybeThreads);
} // applyNeumannUpperTransposed

/// @brief Approximate @f$L^{-1} b@f$ for a unit lower triangular factor.
template <class TIndex, class TValue>
void applyNeumannUnitLower(TIndex rowCount,
                           std::size_t termCount,
                           TValue relaxation,
                           std::span<const TIndex> rowExtents,
                           std::span<const TIndex> columnIndices,
                           std::span<const TValue> entries,
                           std::span<const TValue> rhs,
                           std::span<const TValue> rhsScaling,
                           std::span<TValue> previous,
                           std::span<TValue> next,
                           std::span<TValue> sum,
                           OptionalRef<mp::ThreadPoolBase> maybeThreads) {
    const auto multiply = [rowExtents, columnIndices, entries](
                              TIndex iRow,
                              std::span<const TValue> previous) -> TValue {
        TValue value = static_cast<TValue>(0);
        for (TIndex iEntry = rowExtents[iRow]; iEntry < rowExtents[iRow + 1];
             ++iEntry) {
            const TIndex iColumn = columnIndices[iEntry];
            if (iColumn < iRow)
                value += entries[iEntry] * previous[iColumn];
        } // for iEntry
        return value;
    }; // multiply

    neumannSeries<false, TIndex, TValue>(rowCount,
                                         termCount,
                                         relaxation,
                                         std::span<const TValue>{},
                                         rhs,
                                         rhsScaling,
                                         previous,
                                         next,
                                         sum,
                                         multiply,
                                         maybeThreads);
} // applyNeumannUnitLower

/// @brief Accumulate the scaled preconditioned result into the output.
template <class TIndex, class TValue>
void combineProduct(TIndex rowCount,
                    TValue inScale,
                    TValue outScale,
                    std::span<const TValue> scaling,
                    std::span<const TValue> work,
                    std::span<TValue> out,
                    OptionalRef<mp::ThreadPoolBase> maybeThreads) {
    parallelFor(rowCount, maybeThreads, [&](TIndex iRow) -> void {
        out[iRow] = inScale * out[iRow] + outScale * scaling[iRow] * work[iRow];
    });
} // combineProduct

} // namespace cie::linalg::detail
