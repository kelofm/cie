#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/SYCLSpace.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace cie::linalg::detail {

template <class TSpace> struct IsSYCLSpace : std::false_type {};

#ifdef CIE_ENABLE_SYCL

template <class T> struct IsSYCLSpace<SYCLSpace<T>> : std::true_type {};

#endif

/// @brief Rebinds a scalar space to a different value type.
/// @details Scalar spaces only manage their own value type, while incomplete
///          factorizations also need spaces for index arrays and matrix values.
template <class TSpace, class T> struct RebindSpace {
    using Type = DefaultSpace<T>;

    static Type make(std::shared_ptr<TSpace>) { return Type(); }
}; // struct RebindSpace

#ifdef CIE_ENABLE_SYCL

template <class T, class U> struct RebindSpace<SYCLSpace<T>, U> {
    using Type = SYCLSpace<U>;

    static Type make(std::shared_ptr<SYCLSpace<T>> pSpace) {
        return Type(pSpace->getQueue());
    }
}; // struct RebindSpace

#endif

template <class TSpace, class T>
void assignToVector(TSpace& rSpace,
                    typename TSpace::Vector& rTarget,
                    std::span<const T> source) {
    rSpace.assign(rSpace.view(rTarget), source);
} // assignToVector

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

/// @brief Backend-independent data shared by incomplete factorizations.
template <class TIndex, class TValue> struct FactorizationData {
    std::vector<TIndex> rowDiagonalIndices;

    std::vector<TIndex> entryRows;

    std::vector<TValue> scaling;

    std::vector<TValue> scaledEntries;
}; // struct FactorizationData

template <class TIndex, class TValue, class TMatrixValue>
FactorizationData<TIndex, TValue>
buildFactorizationData(TIndex columnCount,
                       std::span<const TIndex> rowExtents,
                       std::span<const TIndex> columnIndices,
                       std::span<const TMatrixValue> entries,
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

} // namespace cie::linalg::detail
