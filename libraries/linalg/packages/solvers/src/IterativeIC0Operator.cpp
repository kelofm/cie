// --- Linalg Includes ---
#include "packages/solvers/inc/IterativeIC0Operator.hpp"
#include "packages/solvers/inc/SYCLUtility.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace cie::linalg {

namespace detail {

/// @brief Runs one deterministic IC(0) sweep in Gaussian elimination order.
/// @details This is used to select a diagonal shift that admits an incomplete
///          Cholesky factorization. The same sweep order is used by the actual
///          factorization, so a successful trial guarantees a successful
///          factorization.
template <class TIndex, class TValue>
bool sweepIC0RowOrdered(
    TIndex rowCount,
    std::span<const TIndex> rowExtents,
    std::span<const TIndex> columnIndices,
    std::span<const TValue> scaledEntries,
    const std::vector<std::vector<std::pair<TIndex, TIndex>>>& rInteractions,
    std::span<const TIndex> rowDiagonalIndices,
    TValue shift,
    std::vector<TValue>& rFactor) {
    rFactor.assign(scaledEntries.size(), static_cast<TValue>(0));

    for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
        for (TIndex iEntry = rowExtents[iRow]; iEntry < rowExtents[iRow + 1];
             ++iEntry) {
            const TIndex iColumn = columnIndices[iEntry];
            if (iColumn < iRow)
                continue;

            TValue sum = static_cast<TValue>(0);
            for (const auto& rInteraction : rInteractions[iEntry])
                sum +=
                    rFactor[rInteraction.first] * rFactor[rInteraction.second];

            TValue diagonalEntry = scaledEntries[iEntry] - sum;
            if (iRow == iColumn) {
                diagonalEntry += shift;
                if (!std::isfinite(diagonalEntry) ||
                    !(static_cast<TValue>(0) < diagonalEntry))
                    return false;
                rFactor[iEntry] = std::sqrt(diagonalEntry);
            } else {
                const TValue diagonal = rFactor[rowDiagonalIndices[iRow]];
                if (!std::isfinite(diagonal) ||
                    !(static_cast<TValue>(0) < diagonal))
                    return false;
                rFactor[iEntry] = diagonalEntry / diagonal;
            }
        } // for iEntry
    } // for iRow

    return true;
} // sweepIC0RowOrdered

} // namespace detail

template <LinalgSpaceLike TS, class TI, class TMV>
IterativeIC0Operator<TS, TI, TMV>::IterativeIC0Operator(
    CSRView<const TMV, const TI> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling,
    std::optional<Value> diagonalShift,
    std::size_t inverseTerms,
    Value inverseRelaxation)
    : _lhs(lhs)
    , _pSpace(pSpace)
    , _sweeps(sweeps)
    , _inverseTerms(std::max<std::size_t>(1ul, inverseTerms))
    , _inverseRelaxation(inverseRelaxation)
    , _pIndexSpace(pSpace->template rebind<TI>())
    , _entries()
    , _buffer()
    , _scaledEntries()
    , _scaling()
    , _work()
    , _work2()
    , _work3()
    , _rowDiagonalIndices()
    , _entryRows()
    , _upperEntryIndices()
    , _interactionOffsets()
    , _interactionFirstIndices()
    , _interactionSecondIndices()
    , _columnOffsets()
    , _columnEntryIndices() {
    CIE_BEGIN_EXCEPTION_TRACING
        CIE_CHECK_POINTER(_pSpace)

#ifdef CIE_ENABLE_SYCL
        if constexpr (detail::IsSYCLSpace<TS>::value)
            checkAccessibleFromDevice(lhs, *_pSpace->getQueue());
#endif

        auto pMatrixValueSpace = _pSpace->template rebind<TMV>();

        std::vector<TI> rowExtents(_lhs.rowExtents().size());
        _pIndexSpace->assign(rowExtents, _pIndexSpace->view(_lhs.rowExtents()));
        std::vector<TI> columnIndices(_lhs.columnIndices().size());
        _pIndexSpace->assign(columnIndices,
                             _pIndexSpace->view(_lhs.columnIndices()));
        std::vector<TMV> entries(_lhs.entries().size());
        pMatrixValueSpace->assign(entries,
                                  pMatrixValueSpace->view(_lhs.entries()));

        auto data = detail::buildFactorizationData<TI, Value, TMV>(
            _lhs.columnCount(),
            std::span<const TI>(rowExtents),
            std::span<const TI>(columnIndices),
            std::span<const TMV>(entries),
            diagonalScaling);

        const std::size_t rowCount = static_cast<std::size_t>(_lhs.rowCount());
        const std::size_t entryCount = _lhs.entries().size();
        const TI rowCountIndex = static_cast<TI>(rowCount);
        const TI entryCountIndex = static_cast<TI>(entryCount);
        const TI invalid = std::numeric_limits<TI>::max();

        // Collect the upper triangular factor entries.
        std::vector<TI> upperEntryIndices;
        upperEntryIndices.reserve(entryCount);
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry)
            if (data.entryRows[iEntry] <= columnIndices[iEntry])
                upperEntryIndices.push_back(iEntry);

        // Collect all products that contribute to entries in the upper triangular
        // sparsity pattern. A pair (e_ki,e_kj) contributes to e_{min(i,j),max(i,j)}
        // if the target entry exists.
        std::vector<std::vector<std::pair<TI, TI>>> interactions(entryCount);
        for (TI k = 0; k < rowCountIndex; ++k) {
            for (TI iFirst = rowExtents[k]; iFirst < rowExtents[k + 1];
                 ++iFirst) {
                if (columnIndices[iFirst] <= k)
                    continue; // only strictly upper entries of row k

                for (TI iSecond = iFirst; iSecond < rowExtents[k + 1];
                     ++iSecond) {
                    if (columnIndices[iSecond] <= k)
                        continue;

                    const TI i =
                        std::min(columnIndices[iFirst], columnIndices[iSecond]);
                    const TI j =
                        std::max(columnIndices[iFirst], columnIndices[iSecond]);
                    const TI iTargetEntry =
                        detail::findEntry(std::span<const TI>(rowExtents),
                                          std::span<const TI>(columnIndices),
                                          i,
                                          j);
                    if (iTargetEntry != invalid)
                        interactions[iTargetEntry].emplace_back(iFirst,
                                                                iSecond);
                } // for iSecond
            } // for iFirst
        } // for k

        // Choose a diagonal shift that admits an IC(0) factorization. The shifted
        // preconditioner remains SPD and usually only differs slightly from A.
        std::vector<Value> hostFactor;
        const auto tryShift = [&](Value shift) -> bool {
            return detail::sweepIC0RowOrdered<TI, Value>(
                rowCountIndex,
                std::span<const TI>(rowExtents),
                std::span<const TI>(columnIndices),
                std::span<const Value>(data.scaledEntries),
                interactions,
                std::span<const TI>(data.rowDiagonalIndices),
                shift,
                hostFactor);
        };

        Value shift = static_cast<Value>(0);
        if (diagonalShift.has_value()) {
            shift = diagonalShift.value();
            CIE_CHECK(
                tryShift(shift),
                std::format(
                    "IC(0) breakdown with the requested diagonal shift {}",
                    shift))
        } else if (!tryShift(shift)) {
            shift = static_cast<Value>(1e-2);
            bool found = false;
            for (std::size_t iAttempt = 0ul; iAttempt < 0x20ul; ++iAttempt) {
                if (tryShift(shift)) {
                    found = true;
                    break;
                }
                shift *= static_cast<Value>(2);
            } // for iAttempt
            CIE_CHECK(found,
                      "IC(0) breakdown: no acceptable diagonal shift was found")
        }

        // Apply the shift to the diagonals of the scaled matrix.
        if (!(shift == static_cast<Value>(0)))
            for (TI iRow = 0; iRow < rowCountIndex; ++iRow)
                data.scaledEntries[data.rowDiagonalIndices[iRow]] += shift;

        std::vector<TI> interactionOffsets(entryCount + 1ul);
        interactionOffsets[0] = static_cast<TI>(0);
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry)
            interactionOffsets[iEntry + 1] =
                interactionOffsets[iEntry] +
                static_cast<TI>(interactions[iEntry].size());

        const TI interactionCount = interactionOffsets.back();
        std::vector<TI> interactionFirstIndices;
        std::vector<TI> interactionSecondIndices;
        interactionFirstIndices.reserve(interactionCount);
        interactionSecondIndices.reserve(interactionCount);
        for (const auto& rInteractions : interactions) {
            for (const auto& rInteraction : rInteractions) {
                interactionFirstIndices.push_back(rInteraction.first);
                interactionSecondIndices.push_back(rInteraction.second);
            }
        } // for rInteractions in interactions

        // Build a CSC-like structure for the strictly upper triangular entries so
        // the forward solve with U^T can traverse columns efficiently.
        std::vector<TI> columnOffsets(rowCount + 1ul, static_cast<TI>(0));
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry) {
            const TI iRow = data.entryRows[iEntry];
            const TI iColumn = columnIndices[iEntry];
            if (iRow < iColumn)
                ++columnOffsets[iColumn + 1];
        }
        for (TI iRow = 0; iRow < rowCountIndex; ++iRow)
            columnOffsets[iRow + 1] += columnOffsets[iRow];

        std::vector<TI> columnEntryIndices(columnOffsets.back());
        std::vector<TI> columnCursors(columnOffsets.begin(),
                                      columnOffsets.end() - 1);
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry) {
            const TI iRow = data.entryRows[iEntry];
            const TI iColumn = columnIndices[iEntry];
            if (iRow < iColumn)
                columnEntryIndices[columnCursors[iColumn]++] = iEntry;
        }

        _entries = _pSpace->makeVector(entryCount);
        _buffer = _pSpace->makeVector(entryCount);
        _scaledEntries = _pSpace->makeVector(entryCount);
        _scaling = _pSpace->makeVector(rowCount);
        _work = _pSpace->makeVector(rowCount);
        _work2 = _pSpace->makeVector(rowCount);
        _work3 = _pSpace->makeVector(rowCount);

        _rowDiagonalIndices = _pIndexSpace->makeVector(rowCount);
        _entryRows = _pIndexSpace->makeVector(entryCount);
        _upperEntryIndices = _pIndexSpace->makeVector(upperEntryIndices.size());
        _interactionOffsets = _pIndexSpace->makeVector(entryCount + 1ul);
        _interactionFirstIndices =
            _pIndexSpace->makeVector(interactionFirstIndices.size());
        _interactionSecondIndices =
            _pIndexSpace->makeVector(interactionSecondIndices.size());
        _columnOffsets = _pIndexSpace->makeVector(rowCount + 1ul);
        _columnEntryIndices =
            _pIndexSpace->makeVector(columnEntryIndices.size());

        _pSpace->assign(_entries, std::span<const Value>(data.scaledEntries));
        _pSpace->assign(_scaledEntries,
                        std::span<const Value>(data.scaledEntries));
        _pSpace->assign(_scaling, std::span<const Value>(data.scaling));
        _pIndexSpace->assign(_rowDiagonalIndices,
                             std::span<const TI>(data.rowDiagonalIndices));
        _pIndexSpace->assign(_entryRows, std::span<const TI>(data.entryRows));
        _pIndexSpace->assign(_upperEntryIndices,
                             std::span<const TI>(upperEntryIndices));
        _pIndexSpace->assign(_interactionOffsets,
                             std::span<const TI>(interactionOffsets));
        _pIndexSpace->assign(_interactionFirstIndices,
                             std::span<const TI>(interactionFirstIndices));
        _pIndexSpace->assign(_interactionSecondIndices,
                             std::span<const TI>(interactionSecondIndices));
        _pIndexSpace->assign(_columnOffsets,
                             std::span<const TI>(columnOffsets));
        _pIndexSpace->assign(_columnEntryIndices,
                             std::span<const TI>(columnEntryIndices));

        if constexpr (detail::IsSYCLSpace<TS>::value) {
            // The robust row-ordered factorization is serial. It has already been
            // computed on the host for the diagonal-shift search, so upload that
            // result instead of running a one-work-item kernel on the device.
            if (_sweeps != 0ul && !hostFactor.empty())
                _pSpace->assign(_entries, std::span<const Value>(hostFactor));
        } else {
            this->sweepCPU();
        }

        // The incomplete Cholesky factorization must have positive real pivots.
#ifdef CIE_ENABLE_SYCL
        if constexpr (detail::IsSYCLSpace<TS>::value) {
            auto deviceDiagonals = _pSpace->makeVector(rowCount);
            auto pQueue = _pSpace->getQueue();
            Ptr<const Value> pEntries = _entries.get();
            Ptr<const TI> pRowDiagonalIndices = _rowDiagonalIndices.get();
            Ptr<Value> pDiagonals = deviceDiagonals.get();

            pQueue
                ->parallel_for(sycl::range<1>(rowCount),
                               [=](sycl::item<1> item) -> void {
                                   const TI iRow =
                                       static_cast<TI>(item.get_linear_id());
                                   pDiagonals[iRow] =
                                       pEntries[pRowDiagonalIndices[iRow]];
                               })
                .wait_and_throw();

            std::vector<Value> diagonals(rowCount);
            _pSpace->assign(diagonals, deviceDiagonals);
            for (TI iRow = 0; iRow < rowCountIndex; ++iRow) {
                const Value diagonal = diagonals[iRow];
                CIE_CHECK(
                    std::isfinite(diagonal) && static_cast<Value>(0) < diagonal,
                    std::format(
                        "IC(0) breakdown: non-positive pivot {} in row {}",
                        diagonal,
                        iRow))
            } // for iRow
        } else
#endif
        {
            for (TI iRow = 0; iRow < rowCountIndex; ++iRow) {
                const Value diagonal = _entries[_rowDiagonalIndices[iRow]];
                CIE_CHECK(
                    std::isfinite(diagonal) && static_cast<Value>(0) < diagonal,
                    std::format(
                        "IC(0) breakdown: non-positive pivot {} in row {}",
                        diagonal,
                        iRow))
            } // for iRow
        }
    CIE_END_EXCEPTION_TRACING
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeIC0Operator<TS, TI, TMV>::sweepCPU() {
    if constexpr (!detail::IsSYCLSpace<TS>::value) {
        if (_sweeps == 0ul || 0ul == _upperEntryIndices.size())
            return;

        const TI rowCount = _lhs.rowCount();
        for (std::size_t iSweep = 0ul; iSweep < _sweeps; ++iSweep) {
            for (TI iRow = 0; iRow < rowCount; ++iRow) {
                for (TI iEntry = _lhs.rowExtents()[iRow];
                     iEntry < _lhs.rowExtents()[iRow + 1];
                     ++iEntry) {
                    const TI iColumn = _lhs.columnIndices()[iEntry];
                    if (iColumn < iRow)
                        continue;

                    Value sum = static_cast<Value>(0);
                    for (TI iInteraction = _interactionOffsets[iEntry];
                         iInteraction < _interactionOffsets[iEntry + 1];
                         ++iInteraction) {
                        sum +=
                            _entries[_interactionFirstIndices[iInteraction]] *
                            _entries[_interactionSecondIndices[iInteraction]];
                    } // for iInteraction

                    const Value diagonalEntry = _scaledEntries[iEntry] - sum;
                    if (iRow == iColumn)
                        _entries[iEntry] = std::sqrt(diagonalEntry);
                    else
                        _entries[iEntry] =
                            diagonalEntry / _entries[_rowDiagonalIndices[iRow]];
                } // for iEntry
            } // for iRow
        } // for iSweep
    }
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeIC0Operator<TS, TI, TMV>::sweepSYCL() {
#ifdef CIE_ENABLE_SYCL
    if constexpr (detail::IsSYCLSpace<TS>::value) {
        if (_sweeps == 0ul || 0ul == _upperEntryIndices.size())
            return;

        auto pQueue = _pSpace->getQueue();
        Ptr<const Value> pScaledEntries = _scaledEntries.get();
        Ptr<Value> pEntries = _entries.get();
        Ptr<const TI> pRowExtents = _lhs.rowExtents().data();
        Ptr<const TI> pColumnIndices = _lhs.columnIndices().data();
        Ptr<const TI> pRowDiagonalIndices = _rowDiagonalIndices.get();
        Ptr<const TI> pInteractionOffsets = _interactionOffsets.get();
        Ptr<const TI> pInteractionFirstIndices = _interactionFirstIndices.get();
        Ptr<const TI> pInteractionSecondIndices =
            _interactionSecondIndices.get();
        const TI rowCount = _lhs.rowCount();
        const std::size_t sweepCount = _sweeps;

        pQueue
            ->single_task([=]() -> void {
                for (std::size_t iSweep = 0ul; iSweep < sweepCount; ++iSweep) {
                    for (TI iRow = 0; iRow < rowCount; ++iRow) {
                        for (TI iEntry = pRowExtents[iRow];
                             iEntry < pRowExtents[iRow + 1];
                             ++iEntry) {
                            const TI iColumn = pColumnIndices[iEntry];
                            if (iColumn < iRow)
                                continue;

                            Value sum = static_cast<Value>(0);
                            for (TI iInteraction = pInteractionOffsets[iEntry];
                                 iInteraction < pInteractionOffsets[iEntry + 1];
                                 ++iInteraction) {
                                sum += pEntries[pInteractionFirstIndices
                                                    [iInteraction]] *
                                       pEntries[pInteractionSecondIndices
                                                    [iInteraction]];
                            } // for iInteraction

                            const Value diagonalEntry =
                                pScaledEntries[iEntry] - sum;
                            if (iRow == iColumn)
                                pEntries[iEntry] = sycl::sqrt(diagonalEntry);
                            else
                                pEntries[iEntry] =
                                    diagonalEntry /
                                    pEntries[pRowDiagonalIndices[iRow]];
                        } // for iEntry
                    } // for iRow
                } // for iSweep
            })
            .wait_and_throw();
    }
#endif
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeIC0Operator<TS, TI, TMV>::productCPU(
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

        // Forward substitution: U^T y = D b.
        for (TI iRow = 0; iRow < rowCount; ++iRow) {
            Value sum = _scaling[iRow] * in[iRow];
            for (TI iColumnEntry = _columnOffsets[iRow];
                 iColumnEntry < _columnOffsets[iRow + 1];
                 ++iColumnEntry) {
                const TI iEntry = _columnEntryIndices[iColumnEntry];
                sum -= _entries[iEntry] * _work[_entryRows[iEntry]];
            } // for iColumnEntry
            _work[iRow] = sum / _entries[_rowDiagonalIndices[iRow]];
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
                    sum -= _entries[iEntry] * _work[iColumn];
            } // for iEntry
            _work[row] = sum / _entries[_rowDiagonalIndices[row]];
        } // for iRow

        for (TI iRow = 0; iRow < rowCount; ++iRow)
            out[iRow] =
                inScale * out[iRow] + outScale * _scaling[iRow] * _work[iRow];
    }
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeIC0Operator<TS, TI, TMV>::productSYCL(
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
        const std::size_t rowCountSize = static_cast<std::size_t>(rowCount);

        auto pQueue = _pSpace->getQueue();
        Ptr<const Value> pIn = in.get();
        Ptr<Value> pOut = out.get();
        Ptr<const Value> pFactors = _entries.get();
        Ptr<const Value> pScaling = _scaling.get();
        const Value omega = _inverseRelaxation;

        Ptr<Value> pSum = _work3.get();
        Ptr<const TI> pRowExtents = _lhs.rowExtents().data();
        Ptr<const TI> pColumnIndices = _lhs.columnIndices().data();
        Ptr<const TI> pRowDiagonalIndices = _rowDiagonalIndices.get();
        Ptr<const TI> pEntryRows = _entryRows.get();
        Ptr<const TI> pColumnOffsets = _columnOffsets.get();
        Ptr<const TI> pColumnEntryIndices = _columnEntryIndices.get();

        // The inverse IC factors are approximated by the truncated Neumann
        // series
        //     U^{-1} ~ sum_{j=0}^{m-1} (-D^{-1}N)^j D^{-1},
        // where N is the strict upper part of U. We apply the transpose series
        // first and then the forward series, giving G_m G_m^T, which is SPD.
        {
            Ptr<Value> pPrevious = _work.get();
            Ptr<Value> pNext = _work2.get();

            // q_0 = D^{-1} D b
            pQueue
                ->parallel_for(sycl::range<1>(rowCountSize),
                               [=](sycl::item<1> item) -> void {
                                   const TI iRow =
                                       static_cast<TI>(item.get_linear_id());
                                   const Value value =
                                       omega * pScaling[iRow] * pIn[iRow] /
                                       pFactors[pRowDiagonalIndices[iRow]];
                                   pPrevious[iRow] = value;
                                   pSum[iRow] = value;
                               })
                .wait_and_throw();

            for (std::size_t iTerm = 1ul; iTerm < _inverseTerms; ++iTerm) {
                pQueue
                    ->parallel_for(
                        sycl::range<1>(rowCountSize),
                        [=](sycl::item<1> item) -> void {
                            const TI iRow =
                                static_cast<TI>(item.get_linear_id());
                            Value sum = static_cast<Value>(0);
                            for (TI iColumnEntry = pColumnOffsets[iRow];
                                 iColumnEntry < pColumnOffsets[iRow + 1];
                                 ++iColumnEntry) {
                                const TI iEntry =
                                    pColumnEntryIndices[iColumnEntry];
                                sum += pFactors[iEntry] *
                                       pPrevious[pEntryRows[iEntry]];
                            } // for iColumnEntry
                            const Value value =
                                -omega * sum /
                                pFactors[pRowDiagonalIndices[iRow]];
                            pNext[iRow] = value;
                            pSum[iRow] += value;
                        })
                    .wait_and_throw();

                std::swap(pPrevious, pNext);
            } // for iTerm
        }

        {
            Ptr<Value> pPrevious = _work.get();
            Ptr<Value> pNext = _work2.get();

            // q_0 = D^{-1} y
            pQueue
                ->parallel_for(sycl::range<1>(rowCountSize),
                               [=](sycl::item<1> item) -> void {
                                   const TI iRow =
                                       static_cast<TI>(item.get_linear_id());
                                   const Value value =
                                       omega * pSum[iRow] /
                                       pFactors[pRowDiagonalIndices[iRow]];
                                   pPrevious[iRow] = value;
                                   pSum[iRow] = value;
                               })
                .wait_and_throw();

            for (std::size_t iTerm = 1ul; iTerm < _inverseTerms; ++iTerm) {
                pQueue
                    ->parallel_for(
                        sycl::range<1>(rowCountSize),
                        [=](sycl::item<1> item) -> void {
                            const TI iRow =
                                static_cast<TI>(item.get_linear_id());
                            Value sum = static_cast<Value>(0);
                            for (TI iEntry = pRowExtents[iRow];
                                 iEntry < pRowExtents[iRow + 1];
                                 ++iEntry) {
                                const TI iColumn = pColumnIndices[iEntry];
                                if (iRow < iColumn)
                                    sum +=
                                        pFactors[iEntry] * pPrevious[iColumn];
                            } // for iEntry
                            const Value value =
                                -omega * sum /
                                pFactors[pRowDiagonalIndices[iRow]];
                            pNext[iRow] = value;
                            pSum[iRow] += value;
                        })
                    .wait_and_throw();

                std::swap(pPrevious, pNext);
            } // for iTerm
        }

        pQueue
            ->parallel_for(sycl::range<1>(rowCountSize),
                           [=](sycl::item<1> item) -> void {
                               const TI iRow =
                                   static_cast<TI>(item.get_linear_id());
                               pOut[iRow] =
                                   inScale * pOut[iRow] +
                                   outScale * pScaling[iRow] * pSum[iRow];
                           })
            .wait_and_throw();
    }
#endif
}

template <LinalgSpaceLike TS, class TI, class TMV>
void IterativeIC0Operator<TS, TI, TMV>::product(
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
IterativeIC0Operator<DefaultSpace<TV>, TI, TMV>
makeIterativeIC0Operator(CSRView<const TMV, const TI> matrix,
                         std::shared_ptr<DefaultSpace<TV>> pSpace,
                         std::size_t sweeps,
                         bool diagonalScaling,
                         std::optional<TV> diagonalShift,
                         std::size_t inverseTerms,
                         TV inverseRelaxation) {
    return IterativeIC0Operator<DefaultSpace<TV>, TI, TMV>(matrix,
                                                           pSpace,
                                                           sweeps,
                                                           diagonalScaling,
                                                           diagonalShift,
                                                           inverseTerms,
                                                           inverseRelaxation);
}

template class IterativeIC0Operator<DefaultSpace<float>, int, float>;
template class IterativeIC0Operator<DefaultSpace<float>, std::size_t, float>;
template class IterativeIC0Operator<DefaultSpace<double>, int, double>;
template class IterativeIC0Operator<DefaultSpace<double>, std::size_t, double>;

#define CIE_DEFINE_ITERATIVE_IC0_FACTORY(TV, TI, TMV)                          \
    template IterativeIC0Operator<DefaultSpace<TV>, TI, TMV>                   \
    makeIterativeIC0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,        \
                                          std::shared_ptr<DefaultSpace<TV>>,   \
                                          std::size_t,                         \
                                          bool,                                \
                                          std::optional<TV>,                   \
                                          std::size_t,                         \
                                          TV);

CIE_DEFINE_ITERATIVE_IC0_FACTORY(float, int, float)
CIE_DEFINE_ITERATIVE_IC0_FACTORY(float, std::size_t, float)
CIE_DEFINE_ITERATIVE_IC0_FACTORY(double, int, double)
CIE_DEFINE_ITERATIVE_IC0_FACTORY(double, std::size_t, double)

#undef CIE_DEFINE_ITERATIVE_IC0_FACTORY

#ifdef CIE_ENABLE_SYCL

template <class TV, class TI, class TMV>
IterativeIC0Operator<SYCLSpace<TV>, TI, TMV>
makeIterativeIC0Operator(CSRView<const TMV, const TI> matrix,
                         std::shared_ptr<SYCLSpace<TV>> pSpace,
                         std::size_t sweeps,
                         bool diagonalScaling,
                         std::optional<TV> diagonalShift,
                         std::size_t inverseTerms,
                         TV inverseRelaxation) {
    return IterativeIC0Operator<SYCLSpace<TV>, TI, TMV>(matrix,
                                                        pSpace,
                                                        sweeps,
                                                        diagonalScaling,
                                                        diagonalShift,
                                                        inverseTerms,
                                                        inverseRelaxation);
}

template class IterativeIC0Operator<SYCLSpace<float>, int, float>;
template class IterativeIC0Operator<SYCLSpace<float>, std::size_t, float>;
template class IterativeIC0Operator<SYCLSpace<double>, int, double>;
template class IterativeIC0Operator<SYCLSpace<double>, std::size_t, double>;

    #define CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY(TV, TI, TMV)                 \
        template IterativeIC0Operator<SYCLSpace<TV>, TI, TMV>                  \
        makeIterativeIC0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,    \
                                              std::shared_ptr<SYCLSpace<TV>>,  \
                                              std::size_t,                     \
                                              bool,                            \
                                              std::optional<TV>,               \
                                              std::size_t,                     \
                                              TV);

CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY(float, int, float)
CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY(float, std::size_t, float)
CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY(double, int, double)
CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY(double, std::size_t, double)

    #undef CIE_DEFINE_ITERATIVE_IC0_SYCL_FACTORY

#endif

} // namespace cie::linalg
