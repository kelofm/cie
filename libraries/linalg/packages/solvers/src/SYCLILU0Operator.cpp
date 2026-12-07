#ifdef CIE_ENABLE_SYCL

    // --- Linalg Includes ---
    #include "packages/solvers/inc/SYCLILU0Operator.hpp"
    #include "packages/solvers/impl/IncompleteFactorization_impl.hpp"
    #include "packages/solvers/inc/SYCLUtility.hpp"

    // --- Utility Includes ---
    #include "packages/macros/inc/checks.hpp"
    #include "packages/macros/inc/exceptions.hpp"

    // --- STL Includes ---
    #include <span>
    #include <utility>
    #include <vector>

namespace cie::linalg {

template <class TSpace, class TIndex>
struct SYCLILU0Operator<TSpace, TIndex>::Impl {
    using Value = typename TSpace::Value;

    using IndexSpace = typename TSpace::template Rebind<TIndex>;

    Impl(CSRView<const Value, const TIndex> lhs,
         std::shared_ptr<TSpace> pSpace,
         std::size_t sweeps,
         bool diagonalScaling)
        : _lhs(lhs)
        , _pSpace(std::move(pSpace))
        , _entries()
        , _scaling()
        , _work()
        , _work2()
        , _rowDiagonalIndices()
        , _entryDiagonalIndices()
        , _entryRows()
        , _interactionOffsets()
        , _interactionFirstIndices()
        , _interactionSecondIndices() {
        CIE_BEGIN_EXCEPTION_TRACING
            CIE_CHECK_POINTER(_pSpace)
            checkAccessibleFromDevice(_lhs, *_pSpace->getQueue());

            auto& rSpace = *_pSpace;
            auto pIndexSpace = _pSpace->template rebind<TIndex>();
            auto& rIndexSpace = *pIndexSpace;

            const auto hostData = detail::buildILU0HostData(
                _lhs, rSpace, rIndexSpace, diagonalScaling);
            const auto& data = hostData.factorization;
            const auto& interactions = hostData.interactions;
            const TIndex entryCount = data.entryCount();

            _entries = detail::makeVectorFrom(rSpace, data.scaledEntries);
            _scaling = detail::makeVectorFrom(rSpace, data.scaling);
            _work = rSpace.makeVector(data.rowCount());
            _work2 = rSpace.makeVector(data.rowCount());

            _rowDiagonalIndices =
                detail::makeVectorFrom(rIndexSpace, data.rowDiagonalIndices);
            _entryDiagonalIndices = detail::makeVectorFrom(
                rIndexSpace, hostData.entryDiagonalIndices);
            _entryRows = detail::makeVectorFrom(rIndexSpace, data.entryRows);
            _interactionOffsets =
                detail::makeVectorFrom(rIndexSpace, interactions.offsets);
            _interactionFirstIndices =
                detail::makeVectorFrom(rIndexSpace, interactions.firstIndices);
            _interactionSecondIndices =
                detail::makeVectorFrom(rIndexSpace, interactions.secondIndices);

            if (sweeps == 0ul || entryCount == 0)
                return;

            const std::size_t sweepCount = sweeps;
            auto buffer = rSpace.makeVector(entryCount);
            auto pQueue = _pSpace->getQueue();

            Ptr<const TIndex> pEntryRows = _entryRows.get();
            Ptr<const TIndex> pEntryDiagonalIndices =
                _entryDiagonalIndices.get();
            Ptr<const TIndex> pInteractionOffsets = _interactionOffsets.get();
            Ptr<const TIndex> pInteractionFirstIndices =
                _interactionFirstIndices.get();
            Ptr<const TIndex> pInteractionSecondIndices =
                _interactionSecondIndices.get();
            Ptr<const TIndex> pColumnIndices = _lhs.columnIndices().data();

            // The scaled entries are only needed during the sweeps.
            auto deviceScaledEntries =
                detail::makeVectorFrom(rSpace, data.scaledEntries);

            for (std::size_t iSweep = 0ul; iSweep < sweepCount; ++iSweep) {
                Ptr<const Value> pEntries = _entries.get();
                Ptr<Value> pBuffer = buffer.get();
                Ptr<const Value> pScaled = deviceScaledEntries.get();

                pQueue
                    ->parallel_for(
                        sycl::range<1>(static_cast<std::size_t>(entryCount)),
                        [=](sycl::item<1> item) -> void {
                            const TIndex iEntry =
                                static_cast<TIndex>(item.get_linear_id());
                            const TIndex iRow = pEntryRows[iEntry];
                            const TIndex iColumn = pColumnIndices[iEntry];

                            Value sum = static_cast<Value>(0);
                            for (TIndex iInteraction =
                                     pInteractionOffsets[iEntry];
                                 iInteraction < pInteractionOffsets[iEntry + 1];
                                 ++iInteraction)
                                sum += pEntries[pInteractionFirstIndices
                                                    [iInteraction]] *
                                       pEntries[pInteractionSecondIndices
                                                    [iInteraction]];

                            if (iRow > iColumn)
                                pBuffer[iEntry] =
                                    (pScaled[iEntry] - sum) /
                                    pEntries[pEntryDiagonalIndices[iEntry]];
                            else
                                pBuffer[iEntry] = pScaled[iEntry] - sum;
                        })
                    .wait_and_throw();

                std::swap(_entries, buffer);
            } // for iSweep
        CIE_END_EXCEPTION_TRACING
    }

    CSRView<const Value, const TIndex> _lhs;

    std::shared_ptr<TSpace> _pSpace;

    typename TSpace::Vector _entries;

    typename TSpace::Vector _scaling;

    typename TSpace::Vector _work;

    typename TSpace::Vector _work2;

    typename IndexSpace::Vector _rowDiagonalIndices;

    typename IndexSpace::Vector _entryDiagonalIndices;

    typename IndexSpace::Vector _entryRows;

    typename IndexSpace::Vector _interactionOffsets;

    typename IndexSpace::Vector _interactionFirstIndices;

    typename IndexSpace::Vector _interactionSecondIndices;
}; // struct SYCLILU0Operator::Impl

template <class TSpace, class TIndex>
SYCLILU0Operator<TSpace, TIndex>::SYCLILU0Operator(
    CSRView<const Value, const TIndex> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling)
    : _pImpl(new Impl(lhs, std::move(pSpace), sweeps, diagonalScaling)) {}

template <class TSpace, class TIndex>
SYCLILU0Operator<TSpace, TIndex>::SYCLILU0Operator(
    SYCLILU0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
SYCLILU0Operator<TSpace, TIndex>& SYCLILU0Operator<TSpace, TIndex>::operator=(
    SYCLILU0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
SYCLILU0Operator<TSpace, TIndex>::~SYCLILU0Operator() = default;

template <class TSpace, class TIndex>
void SYCLILU0Operator<TSpace, TIndex>::product(
    typename Space::Value inScale,
    typename Space::ConstVectorView in,
    typename Space::Value outScale,
    typename Space::VectorView out) {
    detail::checkProductDimensions(_pImpl->_lhs, in.size(), out.size());

    CIE_BEGIN_EXCEPTION_TRACING
        auto& rImpl = *_pImpl;
        const TIndex rowCount = rImpl._lhs.rowCount();

        auto pQueue = rImpl._pSpace->getQueue();
        Ptr<const Value> pIn = in.get();
        Ptr<Value> pOut = out.get();
        Ptr<const Value> pFactors = rImpl._entries.get();
        Ptr<const Value> pScaling = rImpl._scaling.get();
        Ptr<Value> pWork = rImpl._work.get();
        Ptr<Value> pWork2 = rImpl._work2.get();
        Ptr<const TIndex> pRowExtents = rImpl._lhs.rowExtents().data();
        Ptr<const TIndex> pColumnIndices = rImpl._lhs.columnIndices().data();
        Ptr<const TIndex> pRowDiagonalIndices = rImpl._rowDiagonalIndices.get();

        pQueue
            ->single_task([=]() -> void {
                // Forward substitution: L y = D b (L has a unit diagonal).
                for (TIndex iRow = 0; iRow < rowCount; ++iRow) {
                    Value sum = pScaling[iRow] * pIn[iRow];
                    for (TIndex iEntry = pRowExtents[iRow];
                         iEntry < pRowExtents[iRow + 1];
                         ++iEntry) {
                        const TIndex iColumn = pColumnIndices[iEntry];
                        if (iColumn < iRow)
                            sum -= pFactors[iEntry] * pWork[iColumn];
                    } // for iEntry
                    pWork[iRow] = sum;
                } // for iRow

                // Backward substitution: U x = y.
                for (TIndex iRow = rowCount; 0 < iRow; --iRow) {
                    const TIndex row = iRow - 1;
                    Value sum = pWork[row];
                    for (TIndex iEntry = pRowExtents[row];
                         iEntry < pRowExtents[row + 1];
                         ++iEntry) {
                        const TIndex iColumn = pColumnIndices[iEntry];
                        if (row < iColumn)
                            sum -= pFactors[iEntry] * pWork2[iColumn];
                    } // for iEntry
                    pWork2[row] = sum / pFactors[pRowDiagonalIndices[row]];
                } // for iRow

                for (TIndex iRow = 0; iRow < rowCount; ++iRow)
                    pOut[iRow] = inScale * pOut[iRow] +
                                 outScale * pScaling[iRow] * pWork2[iRow];
            })
            .wait_and_throw();
    CIE_END_EXCEPTION_TRACING
}

template <class TV, class TI, class TMV>
SYCLILU0Operator<SYCLSpace<TV>, TI>
makeILU0Operator(CSRView<const TMV, const TI> matrix,
                 std::shared_ptr<SYCLSpace<TV>> pSpace,
                 std::size_t sweeps,
                 bool diagonalScaling) {
    static_assert(
        std::same_as<TV, TMV>,
        "the matrix value type must match the scalar space value type");
    return SYCLILU0Operator<SYCLSpace<TV>, TI>(
        matrix, std::move(pSpace), sweeps, diagonalScaling);
}

template class SYCLILU0Operator<SYCLSpace<float>, int>;
template class SYCLILU0Operator<SYCLSpace<float>, std::size_t>;
template class SYCLILU0Operator<SYCLSpace<double>, int>;
template class SYCLILU0Operator<SYCLSpace<double>, std::size_t>;

    #define CIE_DEFINE_ILU0_SYCL_FACTORY(TV, TI, TMV)                          \
        template SYCLILU0Operator<SYCLSpace<TV>, TI>                           \
        makeILU0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,            \
                                      std::shared_ptr<SYCLSpace<TV>>,          \
                                      std::size_t,                             \
                                      bool);

CIE_DEFINE_ILU0_SYCL_FACTORY(float, int, float)
CIE_DEFINE_ILU0_SYCL_FACTORY(float, std::size_t, float)
CIE_DEFINE_ILU0_SYCL_FACTORY(double, int, double)
CIE_DEFINE_ILU0_SYCL_FACTORY(double, std::size_t, double)

    #undef CIE_DEFINE_ILU0_SYCL_FACTORY

} // namespace cie::linalg

#endif
