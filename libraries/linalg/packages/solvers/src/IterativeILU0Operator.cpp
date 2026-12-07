// --- Linalg Includes ---
#include "packages/solvers/inc/IterativeILU0Operator.hpp"
#include "packages/solvers/inc/SYCLUtility.hpp"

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

template <LinalgSpaceLike TS, class TI, class TMV>
IterativeILU0Operator<TS, TI, TMV>::IterativeILU0Operator(
    CSRView<const TMV, const TI> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling)
    : _lhs(lhs)
    , _pSpace(pSpace)
    , _sweeps(sweeps)
    , _pIndexSpace(pSpace->template rebind<TI>())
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

        std::vector<TI> entryDiagonalIndices(entryCount);
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry)
            entryDiagonalIndices[iEntry] =
                data.rowDiagonalIndices[columnIndices[iEntry]];

        // Collect all products that contribute to entries in the sparsity pattern.
        // A pair (e_ik,e_kj) contributes to e_ij if both entries exist and
        // the update formula for e_ij includes k in its sum.
        std::vector<std::vector<std::pair<TI, TI>>> interactions(entryCount);
        for (TI iRow = 0; iRow < rowCountIndex; ++iRow) {
            for (TI iLowerEntry = rowExtents[iRow];
                 iLowerEntry < rowExtents[iRow + 1];
                 ++iLowerEntry) {
                const TI k = columnIndices[iLowerEntry];
                if (iRow <= k)
                    continue; // L entries are strictly lower.

                for (TI iUpperEntry = rowExtents[k];
                     iUpperEntry < rowExtents[k + 1];
                     ++iUpperEntry) {
                    const TI j = columnIndices[iUpperEntry];
                    if (j < k)
                        continue; // U entries are upper triangular (including the diagonal).

                    const TI iTargetEntry =
                        detail::findEntry(std::span<const TI>(rowExtents),
                                          std::span<const TI>(columnIndices),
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

        std::vector<TI> interactionOffsets(entryCount + 1ul);
        interactionOffsets[0] = static_cast<TI>(0);
        for (TI iEntry = 0; iEntry < entryCountIndex; ++iEntry)
            interactionOffsets[iEntry + 1] =
                interactionOffsets[iEntry] +
                static_cast<TI>(interactions[iEntry].size());

        const TI interactionCount = interactionOffsets.back();
        std::vector<TI> interactionLowerIndices;
        std::vector<TI> interactionUpperIndices;
        interactionLowerIndices.reserve(interactionCount);
        interactionUpperIndices.reserve(interactionCount);
        for (const auto& rInteractions : interactions) {
            for (const auto& rInteraction : rInteractions) {
                interactionLowerIndices.push_back(rInteraction.first);
                interactionUpperIndices.push_back(rInteraction.second);
            }
        } // for rInteractions in interactions

        _entries = _pSpace->makeVector(entryCount);
        _buffer = _pSpace->makeVector(entryCount);
        _scaledEntries = _pSpace->makeVector(entryCount);
        _scaling = _pSpace->makeVector(rowCount);
        _work = _pSpace->makeVector(rowCount);
        _work2 = _pSpace->makeVector(rowCount);

        _rowDiagonalIndices = _pIndexSpace->makeVector(rowCount);
        _entryDiagonalIndices = _pIndexSpace->makeVector(entryCount);
        _entryRows = _pIndexSpace->makeVector(entryCount);
        _interactionOffsets = _pIndexSpace->makeVector(entryCount + 1ul);
        _interactionLowerIndices =
            _pIndexSpace->makeVector(interactionLowerIndices.size());
        _interactionUpperIndices =
            _pIndexSpace->makeVector(interactionUpperIndices.size());

        _pSpace->assign(_entries, std::span<const Value>(data.scaledEntries));
        _pSpace->assign(_scaledEntries,
                        std::span<const Value>(data.scaledEntries));
        _pSpace->assign(_scaling, std::span<const Value>(data.scaling));
        _pIndexSpace->assign(_rowDiagonalIndices,
                             std::span<const TI>(data.rowDiagonalIndices));
        _pIndexSpace->assign(_entryDiagonalIndices,
                             std::span<const TI>(entryDiagonalIndices));
        _pIndexSpace->assign(_entryRows, std::span<const TI>(data.entryRows));
        _pIndexSpace->assign(_interactionOffsets,
                             std::span<const TI>(interactionOffsets));
        _pIndexSpace->assign(_interactionLowerIndices,
                             std::span<const TI>(interactionLowerIndices));
        _pIndexSpace->assign(_interactionUpperIndices,
                             std::span<const TI>(interactionUpperIndices));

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

    #define CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(TV, TI, TMV)                \
        template IterativeILU0Operator<SYCLSpace<TV>, TI, TMV>                 \
        makeIterativeILU0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,   \
                                               std::shared_ptr<SYCLSpace<TV>>, \
                                               std::size_t,                    \
                                               bool);

CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(float, int, float)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(float, std::size_t, float)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(double, int, double)
CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY(double, std::size_t, double)

    #undef CIE_DEFINE_ITERATIVE_ILU0_SYCL_FACTORY

#endif

} // namespace cie::linalg
