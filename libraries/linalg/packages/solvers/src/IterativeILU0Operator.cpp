// --- Linalg Includes ---
#include "packages/solvers/inc/IterativeILU0Operator.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"
#include "packages/concurrency/inc/ParallelFor.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace cie::linalg {

namespace detail {

template <class TIndex, class TValue> struct ILU0FactorData {
    std::vector<TIndex> rowDiagonalIndices;

    std::vector<TIndex> entryDiagonalIndices;

    std::vector<TIndex> entryRows;

    std::vector<TIndex> interactionOffsets;

    std::vector<TIndex> interactionLowerIndices;

    std::vector<TIndex> interactionUpperIndices;

    std::vector<TValue> scaling;

    std::vector<TValue> scaledEntries;
}; // struct ILU0FactorData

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

template <class TIndex, class TValue, class TMatrixValue>
ILU0FactorData<TIndex, TValue>
buildILU0FactorData(TIndex columnCount,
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

    ILU0FactorData<TIndex, TValue> result;
    result.rowDiagonalIndices.resize(rowCount);
    result.entryDiagonalIndices.resize(entryCount);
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

    // Collect all products that contribute to entries in the sparsity pattern.
    // A pair (e_ik,e_kj) contributes to e_ij if both entries exist and
    // the update formula for e_ij includes k in its sum.
    std::vector<std::vector<std::pair<TIndex, TIndex>>> interactions(
        entryCount);
    for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
        for (TIndex iLowerEntry = rowExtents[iRow];
             iLowerEntry < rowExtents[iRow + 1];
             ++iLowerEntry) {
            const TIndex k = columnIndices[iLowerEntry];
            if (iRow <= k)
                continue; // L entries are strictly lower.

            for (TIndex iUpperEntry = rowExtents[k];
                 iUpperEntry < rowExtents[k + 1];
                 ++iUpperEntry) {
                const TIndex j = columnIndices[iUpperEntry];
                if (j < k)
                    continue; // U entries are upper triangular (including the diagonal).

                const TIndex iTargetEntry =
                    findEntry(rowExtents, columnIndices, iRow, j);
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

    result.interactionOffsets.resize(static_cast<std::size_t>(entryCount) +
                                     1ul);
    result.interactionOffsets[0] = static_cast<TIndex>(0);
    for (TIndex iEntry = 0; iEntry < entryCount; ++iEntry)
        result.interactionOffsets[iEntry + 1] =
            result.interactionOffsets[iEntry] +
            static_cast<TIndex>(interactions[iEntry].size());

    const TIndex interactionCount = result.interactionOffsets.back();
    result.interactionLowerIndices.reserve(interactionCount);
    result.interactionUpperIndices.reserve(interactionCount);
    for (const auto& rInteractions : interactions) {
        for (const auto& rInteraction : rInteractions) {
            result.interactionLowerIndices.push_back(rInteraction.first);
            result.interactionUpperIndices.push_back(rInteraction.second);
        }
    } // for rInteractions in interactions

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
        result.entryDiagonalIndices[iEntry] =
            result.rowDiagonalIndices[iColumn];
    } // for iEntry in range(entryCount)

    return result;
} // buildILU0FactorData

} // namespace detail

template <LinalgSpaceLike TS, class TI, class TMV>
IterativeILU0Operator<TS, TI, TMV>::IterativeILU0Operator(
    CSRView<const TMV, const TI> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling)
    : _lhs(lhs)
    , _pSpace(pSpace)
    , _sweeps(sweeps)
    , _auxiliarySpace(detail::ILU0AuxiliarySpace<TS, TI>::make(pSpace))
    , _entries()
    , _buffer()
    , _scaledEntries()
    , _scaling()
    , _work()
    , _work2()
    , _rowDiagonalIndices()
    , _entryDiagonalIndices()
    , _entryRows()
    , _interactionOffsets()
    , _interactionLowerIndices()
    , _interactionUpperIndices() {
    CIE_BEGIN_EXCEPTION_TRACING
    CIE_CHECK_POINTER(_pSpace)

    auto matrixValueSpace = detail::ILU0AuxiliarySpace<TS, TMV>::make(_pSpace);

    std::vector<TI> rowExtents(_lhs.rowExtents().size());
    _auxiliarySpace.assign(rowExtents, _auxiliarySpace.view(_lhs.rowExtents()));
    std::vector<TI> columnIndices(_lhs.columnIndices().size());
    _auxiliarySpace.assign(columnIndices,
                           _auxiliarySpace.view(_lhs.columnIndices()));
    std::vector<TMV> entries(_lhs.entries().size());
    matrixValueSpace.assign(entries, matrixValueSpace.view(_lhs.entries()));

    auto data = detail::buildILU0FactorData<TI, Value, TMV>(
        _lhs.columnCount(),
        std::span<const TI>(rowExtents),
        std::span<const TI>(columnIndices),
        std::span<const TMV>(entries),
        diagonalScaling);

    const std::size_t rowCount = static_cast<std::size_t>(_lhs.rowCount());
    const std::size_t entryCount = _lhs.entries().size();

    _entries = _pSpace->makeVector(entryCount);
    _buffer = _pSpace->makeVector(entryCount);
    _scaledEntries = _pSpace->makeVector(entryCount);
    _scaling = _pSpace->makeVector(rowCount);
    _work = _pSpace->makeVector(rowCount);
    _work2 = _pSpace->makeVector(rowCount);

    _rowDiagonalIndices = _auxiliarySpace.makeVector(rowCount);
    _entryDiagonalIndices = _auxiliarySpace.makeVector(entryCount);
    _entryRows = _auxiliarySpace.makeVector(entryCount);
    _interactionOffsets = _auxiliarySpace.makeVector(entryCount + 1ul);
    _interactionLowerIndices =
        _auxiliarySpace.makeVector(data.interactionLowerIndices.size());
    _interactionUpperIndices =
        _auxiliarySpace.makeVector(data.interactionUpperIndices.size());

    detail::assignToVector(
        *_pSpace, _entries, std::span<const Value>(data.scaledEntries));
    detail::assignToVector(
        *_pSpace, _scaledEntries, std::span<const Value>(data.scaledEntries));
    detail::assignToVector(
        *_pSpace, _scaling, std::span<const Value>(data.scaling));
    detail::assignToVector(_auxiliarySpace,
                           _rowDiagonalIndices,
                           std::span<const TI>(data.rowDiagonalIndices));
    detail::assignToVector(_auxiliarySpace,
                           _entryDiagonalIndices,
                           std::span<const TI>(data.entryDiagonalIndices));
    detail::assignToVector(
        _auxiliarySpace, _entryRows, std::span<const TI>(data.entryRows));
    detail::assignToVector(_auxiliarySpace,
                           _interactionOffsets,
                           std::span<const TI>(data.interactionOffsets));
    detail::assignToVector(_auxiliarySpace,
                           _interactionLowerIndices,
                           std::span<const TI>(data.interactionLowerIndices));
    detail::assignToVector(_auxiliarySpace,
                           _interactionUpperIndices,
                           std::span<const TI>(data.interactionUpperIndices));

    if constexpr (detail::IsSYCLSpace<TS>::value) {
        this->sweepSYCL();
    } else {
        this->sweepCPU();
    }
    CIE_END_EXCEPTION_TRACING
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeILU0Operator<TS, TI, TMV>::sweepCPU() {
    if constexpr (!detail::IsSYCLSpace<TS>::value) {
        if (_sweeps == 0ul || _lhs.entries().empty())
            return;

        const std::size_t entryCount = _lhs.entries().size();
        const auto kernel = [this](std::size_t iEntry_) -> void {
            const TI iEntry = static_cast<TI>(iEntry_);
            const TI iRow = _entryRows[iEntry];
            const TI iColumn = _lhs.columnIndices()[iEntry];

            Value sum = static_cast<Value>(0);
            for (TI iInteraction = _interactionOffsets[iEntry];
                 iInteraction < _interactionOffsets[iEntry + 1];
                 ++iInteraction) {
                sum += _entries[_interactionLowerIndices[iInteraction]] *
                       _entries[_interactionUpperIndices[iInteraction]];
            } // for iInteraction

            if (iRow > iColumn)
                _buffer[iEntry] = (_scaledEntries[iEntry] - sum) /
                                  _entries[_entryDiagonalIndices[iEntry]];
            else
                _buffer[iEntry] = _scaledEntries[iEntry] - sum;
        }; // kernel

        auto maybeThreads = _pSpace->getThreads();
        if (maybeThreads.has_value()) {
            auto loop = mp::ParallelFor<TI>(maybeThreads.value());
            for (std::size_t iSweep = 0ul; iSweep < _sweeps; ++iSweep) {
                loop.execute(entryCount, kernel);
                std::swap(_entries, _buffer);
            }
        } else {
            for (std::size_t iSweep = 0ul; iSweep < _sweeps; ++iSweep) {
                for (std::size_t iEntry = 0ul; iEntry < entryCount; ++iEntry)
                    kernel(iEntry);
                std::swap(_entries, _buffer);
            }
        }
    }
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeILU0Operator<TS, TI, TMV>::sweepSYCL() {
#ifdef CIE_ENABLE_SYCL
    if constexpr (detail::IsSYCLSpace<TS>::value) {
        if (_sweeps == 0ul || _lhs.entries().empty())
            return;

        const std::size_t entryCount = _lhs.entries().size();
        auto pQueue = _pSpace->getQueue();

        Ptr<const Value> pScaledEntries = _scaledEntries.get();
        Ptr<const TI> pEntryRows = _entryRows.get();
        Ptr<const TI> pEntryDiagonalIndices = _entryDiagonalIndices.get();
        Ptr<const TI> pInteractionOffsets = _interactionOffsets.get();
        Ptr<const TI> pInteractionLowerIndices = _interactionLowerIndices.get();
        Ptr<const TI> pInteractionUpperIndices = _interactionUpperIndices.get();
        Ptr<const TI> pColumnIndices = _lhs.columnIndices().data();

        for (std::size_t iSweep = 0ul; iSweep < _sweeps; ++iSweep) {
            Ptr<const Value> pEntries = _entries.get();
            Ptr<Value> pBuffer = _buffer.get();

            pQueue
                ->parallel_for(
                    sycl::range<1>(entryCount),
                    [=](sycl::item<1> item) -> void {
                        const TI iEntry = static_cast<TI>(item.get_linear_id());
                        const TI iRow = pEntryRows[iEntry];
                        const TI iColumn = pColumnIndices[iEntry];

                        Value sum = static_cast<Value>(0);
                        for (TI iInteraction = pInteractionOffsets[iEntry];
                             iInteraction < pInteractionOffsets[iEntry + 1];
                             ++iInteraction) {
                            sum +=
                                pEntries
                                    [pInteractionLowerIndices[iInteraction]] *
                                pEntries
                                    [pInteractionUpperIndices[iInteraction]];
                        } // for iInteraction

                        if (iRow > iColumn)
                            pBuffer[iEntry] =
                                (pScaledEntries[iEntry] - sum) /
                                pEntries[pEntryDiagonalIndices[iEntry]];
                        else
                            pBuffer[iEntry] = pScaledEntries[iEntry] - sum;
                    })
                .wait_and_throw();

            std::swap(_entries, _buffer);
        } // for iSweep
    }
#endif
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeILU0Operator<TS, TI, TMV>::productCPU(
    Value inScale,
    typename Space::ConstVectorView in,
    Value outScale,
    typename Space::VectorView out) {
    (void)inScale;
    (void)in;
    (void)outScale;
    (void)out;
    if constexpr (!detail::IsSYCLSpace<TS>::value) {
        const TI rowCount = _lhs.rowCount();

        // Forward substitution: L y = D b (L has a unit diagonal).
        for (TI iRow = 0; iRow < rowCount; ++iRow) {
            Value sum = _scaling[iRow] * in[iRow];
            for (TI iEntry = _lhs.rowExtents()[iRow];
                 iEntry < _lhs.rowExtents()[iRow + 1];
                 ++iEntry) {
                const TI iColumn = _lhs.columnIndices()[iEntry];
                if (iColumn < iRow)
                    sum -= _entries[iEntry] * _work[iColumn];
            } // for iEntry
            _work[iRow] = sum;
        } // for iRow

        // Backward substitution: U x = y.
        for (TI iRow = rowCount; 0 < iRow; --iRow) {
            const TI row = iRow - 1;
            Value sum = _work[row];
            for (TI iEntry = _lhs.rowExtents()[row];
                 iEntry < _lhs.rowExtents()[row + 1];
                 ++iEntry) {
                const TI iColumn = _lhs.columnIndices()[iEntry];
                if (row < iColumn)
                    sum -= _entries[iEntry] * _work2[iColumn];
            } // for iEntry
            _work2[row] = sum / _entries[_rowDiagonalIndices[row]];
        } // for iRow

        for (TI iRow = 0; iRow < rowCount; ++iRow)
            out[iRow] =
                inScale * out[iRow] + outScale * _scaling[iRow] * _work2[iRow];
    }
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeILU0Operator<TS, TI, TMV>::productSYCL(
    Value inScale,
    typename Space::ConstVectorView in,
    Value outScale,
    typename Space::VectorView out) {
    (void)inScale;
    (void)in;
    (void)outScale;
    (void)out;
#ifdef CIE_ENABLE_SYCL
    if constexpr (detail::IsSYCLSpace<TS>::value) {
        const TI rowCount = _lhs.rowCount();

        auto pQueue = _pSpace->getQueue();
        Ptr<const Value> pIn = in.get();
        Ptr<Value> pOut = out.get();
        Ptr<const Value> pFactors = _entries.get();
        Ptr<const Value> pScaling = _scaling.get();
        Ptr<Value> pWork = _work.get();
        Ptr<Value> pWork2 = _work2.get();
        Ptr<const TI> pRowExtents = _lhs.rowExtents().data();
        Ptr<const TI> pColumnIndices = _lhs.columnIndices().data();
        Ptr<const TI> pRowDiagonalIndices = _rowDiagonalIndices.get();

        pQueue
            ->single_task([=]() -> void {
                // Forward substitution: L y = D b.
                for (TI iRow = 0; iRow < rowCount; ++iRow) {
                    Value sum = pScaling[iRow] * pIn[iRow];
                    for (TI iEntry = pRowExtents[iRow];
                         iEntry < pRowExtents[iRow + 1];
                         ++iEntry) {
                        const TI iColumn = pColumnIndices[iEntry];
                        if (iColumn < iRow)
                            sum -= pFactors[iEntry] * pWork[iColumn];
                    } // for iEntry
                    pWork[iRow] = sum;
                } // for iRow

                // Backward substitution: U x = y.
                for (TI iRow = rowCount; 0 < iRow; --iRow) {
                    const TI row = iRow - 1;
                    Value sum = pWork[row];
                    for (TI iEntry = pRowExtents[row];
                         iEntry < pRowExtents[row + 1];
                         ++iEntry) {
                        const TI iColumn = pColumnIndices[iEntry];
                        if (row < iColumn)
                            sum -= pFactors[iEntry] * pWork2[iColumn];
                    } // for iEntry
                    pWork2[row] = sum / pFactors[pRowDiagonalIndices[row]];
                } // for iRow

                for (TI iRow = 0; iRow < rowCount; ++iRow)
                    pOut[iRow] = inScale * pOut[iRow] +
                                 outScale * pScaling[iRow] * pWork2[iRow];
            })
            .wait_and_throw();
    }
#endif
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeILU0Operator<TS, TI, TMV>::product(
    typename Space::Value inScale,
    typename Space::ConstVectorView in,
    typename Space::Value outScale,
    typename Space::VectorView out) {
    // Sanity checks.
    CIE_CHECK(
        _lhs.rowCount() == static_cast<TI>(out.size()) &&
            in.size() == static_cast<std::size_t>(_lhs.columnCount()),
        std::format("Incompatible matrix-vector product: [{}x{}] * [{}] = [{}]",
                    _lhs.rowCount(),
                    _lhs.columnCount(),
                    in.size(),
                    out.size()))

    CIE_BEGIN_EXCEPTION_TRACING
    if constexpr (detail::IsSYCLSpace<TS>::value) {
        this->productSYCL(inScale, in, outScale, out);
    } else {
        this->productCPU(inScale, in, outScale, out);
    }
    CIE_END_EXCEPTION_TRACING
}

template <class TV, class TI, class TMV>
IterativeILU0Operator<DefaultSpace<TV>, TI, TMV>
makeIterativeILU0Operator(CSRView<const TMV, const TI> matrix,
                          std::shared_ptr<DefaultSpace<TV>> pSpace,
                          std::size_t sweeps,
                          bool diagonalScaling) {
    return IterativeILU0Operator<DefaultSpace<TV>, TI, TMV>(
        matrix, pSpace, sweeps, diagonalScaling);
}

template class IterativeILU0Operator<DefaultSpace<float>, int, float>;
template class IterativeILU0Operator<DefaultSpace<float>, std::size_t, float>;
template class IterativeILU0Operator<DefaultSpace<double>, int, double>;
template class IterativeILU0Operator<DefaultSpace<double>, std::size_t, double>;

#define CIE_DEFINE_ITERATIVE_ILU0_FACTORY(TV, TI, TMV)                         \
    template IterativeILU0Operator<DefaultSpace<TV>, TI, TMV>                  \
    makeIterativeILU0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,       \
                                           std::shared_ptr<DefaultSpace<TV>>,  \
                                           std::size_t,                        \
                                           bool);

CIE_DEFINE_ITERATIVE_ILU0_FACTORY(float, int, float)
CIE_DEFINE_ITERATIVE_ILU0_FACTORY(float, std::size_t, float)
CIE_DEFINE_ITERATIVE_ILU0_FACTORY(double, int, double)
CIE_DEFINE_ITERATIVE_ILU0_FACTORY(double, std::size_t, double)

#undef CIE_DEFINE_ITERATIVE_ILU0_FACTORY

#ifdef CIE_ENABLE_SYCL

template <class TV, class TI, class TMV>
IterativeILU0Operator<SYCLSpace<TV>, TI, TMV>
makeIterativeILU0Operator(CSRView<const TMV, const TI> matrix,
                          std::shared_ptr<SYCLSpace<TV>> pSpace,
                          std::size_t sweeps,
                          bool diagonalScaling) {
    return IterativeILU0Operator<SYCLSpace<TV>, TI, TMV>(
        matrix, pSpace, sweeps, diagonalScaling);
}

template class IterativeILU0Operator<SYCLSpace<float>, int, float>;
template class IterativeILU0Operator<SYCLSpace<float>, std::size_t, float>;
template class IterativeILU0Operator<SYCLSpace<double>, int, double>;
template class IterativeILU0Operator<SYCLSpace<double>, std::size_t, double>;

#define CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(TV, TI, TMV)                    \
    template IterativeILU0Operator<SYCLSpace<TV>, TI, TMV>                     \
    makeIterativeILU0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,       \
                                           std::shared_ptr<SYCLSpace<TV>>,     \
                                           std::size_t,                        \
                                           bool);

CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(float, int, float)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(float, std::size_t, float)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(double, int, double)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(double, std::size_t, double)

#undef CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY

#endif

} // namespace cie::linalg
