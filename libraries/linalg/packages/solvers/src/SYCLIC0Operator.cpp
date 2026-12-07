#ifdef CIE_ENABLE_SYCL

    // --- Linalg Includes ---
    #include "packages/solvers/inc/SYCLIC0Operator.hpp"
    #include "packages/solvers/impl/IncompleteFactorization_impl.hpp"
    #include "packages/solvers/inc/SYCLUtility.hpp"

    // --- Utility Includes ---
    #include "packages/macros/inc/checks.hpp"
    #include "packages/macros/inc/exceptions.hpp"

    // --- STL Includes ---
    #include <algorithm>
    #include <optional>
    #include <span>
    #include <utility>
    #include <vector>

namespace cie::linalg {

template <class TSpace, class TIndex>
struct SYCLIC0Operator<TSpace, TIndex>::Impl {
    using Value = typename TSpace::Value;

    using IndexSpace = typename TSpace::template Rebind<TIndex>;

    Impl(CSRView<const Value, const TIndex> lhs,
         std::shared_ptr<TSpace> pSpace,
         std::size_t sweeps,
         bool diagonalScaling,
         std::optional<Value> diagonalShift,
         std::size_t inverseTerms,
         Value inverseRelaxation)
        : _lhs(lhs)
        , _pSpace(std::move(pSpace))
        , _entries()
        , _scaling()
        , _work()
        , _work2()
        , _work3()
        , _rowDiagonalIndices()
        , _entryRows()
        , _columnOffsets()
        , _columnEntryIndices()
        , _inverseTerms(std::max<std::size_t>(1ul, inverseTerms))
        , _inverseRelaxation(inverseRelaxation) {
        CIE_BEGIN_EXCEPTION_TRACING
            CIE_CHECK_POINTER(_pSpace)
            checkAccessibleFromDevice(_lhs, *_pSpace->getQueue());

            auto& rSpace = *_pSpace;
            auto pIndexSpace = _pSpace->template rebind<TIndex>();
            auto& rIndexSpace = *pIndexSpace;

            auto hostData = detail::buildIC0HostData(
                _lhs, rSpace, rIndexSpace, diagonalScaling);
            auto& data = hostData.factorization;
            const auto& interactions = hostData.interactions;
            auto hostFactor = detail::computeIC0HostFactorization(
                data, interactions, diagonalShift);

            // The host factorization is serial; perform all requested sweeps
            // before uploading the factors.
            for (std::size_t iSweep = 1ul; iSweep < sweeps; ++iSweep)
                detail::sweepIC0(data,
                                 interactions,
                                 static_cast<Value>(0),
                                 std::span<Value>(hostFactor));

            const auto& rFinalFactor =
                sweeps == 0ul ? data.scaledEntries : hostFactor;
            detail::checkIC0Pivots(data, std::span<const Value>(rFinalFactor));

            const auto& columnPattern = hostData.columnPattern;

            _entries = detail::makeVectorFrom(rSpace, rFinalFactor);
            _scaling = detail::makeVectorFrom(rSpace, data.scaling);
            _work = rSpace.makeVector(data.rowCount());
            _work2 = rSpace.makeVector(data.rowCount());
            _work3 = rSpace.makeVector(data.rowCount());

            _rowDiagonalIndices =
                detail::makeVectorFrom(rIndexSpace, data.rowDiagonalIndices);
            _entryRows = detail::makeVectorFrom(rIndexSpace, data.entryRows);
            _columnOffsets =
                detail::makeVectorFrom(rIndexSpace, columnPattern.offsets);
            _columnEntryIndices =
                detail::makeVectorFrom(rIndexSpace, columnPattern.entryIndices);
        CIE_END_EXCEPTION_TRACING
    }

    CSRView<const Value, const TIndex> _lhs;

    std::shared_ptr<TSpace> _pSpace;

    typename TSpace::Vector _entries;

    typename TSpace::Vector _scaling;

    typename TSpace::Vector _work;

    typename TSpace::Vector _work2;

    typename TSpace::Vector _work3;

    typename IndexSpace::Vector _rowDiagonalIndices;

    typename IndexSpace::Vector _entryRows;

    typename IndexSpace::Vector _columnOffsets;

    typename IndexSpace::Vector _columnEntryIndices;

    std::size_t _inverseTerms;

    Value _inverseRelaxation;
}; // struct SYCLIC0Operator::Impl

template <class TSpace, class TIndex>
SYCLIC0Operator<TSpace, TIndex>::SYCLIC0Operator(
    CSRView<const Value, const TIndex> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling,
    std::optional<Value> diagonalShift,
    std::size_t inverseTerms,
    Value inverseRelaxation)
    : _pImpl(new Impl(lhs,
                      std::move(pSpace),
                      sweeps,
                      diagonalScaling,
                      diagonalShift,
                      inverseTerms,
                      inverseRelaxation)) {}

template <class TSpace, class TIndex>
SYCLIC0Operator<TSpace, TIndex>::SYCLIC0Operator(SYCLIC0Operator&&) noexcept =
    default;

template <class TSpace, class TIndex>
SYCLIC0Operator<TSpace, TIndex>& SYCLIC0Operator<TSpace, TIndex>::operator=(
    SYCLIC0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
SYCLIC0Operator<TSpace, TIndex>::~SYCLIC0Operator() = default;

template <class TSpace, class TIndex>
void SYCLIC0Operator<TSpace, TIndex>::product(
    typename Space::Value inScale,
    typename Space::ConstVectorView in,
    typename Space::Value outScale,
    typename Space::VectorView out) {
    detail::checkProductDimensions(_pImpl->_lhs, in.size(), out.size());

    CIE_BEGIN_EXCEPTION_TRACING
        auto& rImpl = *_pImpl;
        const std::size_t rowCount =
            static_cast<std::size_t>(rImpl._lhs.rowCount());

        auto pQueue = rImpl._pSpace->getQueue();
        Ptr<const Value> pIn = in.get();
        Ptr<Value> pOut = out.get();
        Ptr<const Value> pFactors = rImpl._entries.get();
        Ptr<const Value> pScaling = rImpl._scaling.get();
        const Value omega = rImpl._inverseRelaxation;

        Ptr<Value> pSum = rImpl._work3.get();
        Ptr<const TIndex> pRowExtents = rImpl._lhs.rowExtents().data();
        Ptr<const TIndex> pColumnIndices = rImpl._lhs.columnIndices().data();
        Ptr<const TIndex> pRowDiagonalIndices = rImpl._rowDiagonalIndices.get();
        Ptr<const TIndex> pEntryRows = rImpl._entryRows.get();
        Ptr<const TIndex> pColumnOffsets = rImpl._columnOffsets.get();
        Ptr<const TIndex> pColumnEntryIndices = rImpl._columnEntryIndices.get();

        // The inverse IC factors are approximated by the truncated Neumann
        // series
        //     U^{-1} ~ sum_{j=0}^{m-1} (-D^{-1}N)^j D^{-1},
        // where N is the strict upper part of U. We apply the transpose series
        // first and then the forward series, giving G_m G_m^T, which is SPD.
        {
            Ptr<Value> pPrevious = rImpl._work.get();
            Ptr<Value> pNext = rImpl._work2.get();

            // q_0 = D^{-1} D b
            pQueue
                ->parallel_for(sycl::range<1>(rowCount),
                               [=](sycl::item<1> item) -> void {
                                   const TIndex iRow = static_cast<TIndex>(
                                       item.get_linear_id());
                                   const Value value =
                                       omega * pScaling[iRow] * pIn[iRow] /
                                       pFactors[pRowDiagonalIndices[iRow]];
                                   pPrevious[iRow] = value;
                                   pSum[iRow] = value;
                               })
                .wait_and_throw();

            for (std::size_t iTerm = 1ul; iTerm < rImpl._inverseTerms;
                 ++iTerm) {
                pQueue
                    ->parallel_for(
                        sycl::range<1>(rowCount),
                        [=](sycl::item<1> item) -> void {
                            const TIndex iRow =
                                static_cast<TIndex>(item.get_linear_id());
                            Value sum = static_cast<Value>(0);
                            for (TIndex iColumnEntry = pColumnOffsets[iRow];
                                 iColumnEntry < pColumnOffsets[iRow + 1];
                                 ++iColumnEntry) {
                                const TIndex iEntry =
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
            Ptr<Value> pPrevious = rImpl._work.get();
            Ptr<Value> pNext = rImpl._work2.get();

            // q_0 = D^{-1} y
            pQueue
                ->parallel_for(sycl::range<1>(rowCount),
                               [=](sycl::item<1> item) -> void {
                                   const TIndex iRow = static_cast<TIndex>(
                                       item.get_linear_id());
                                   const Value value =
                                       omega * pSum[iRow] /
                                       pFactors[pRowDiagonalIndices[iRow]];
                                   pPrevious[iRow] = value;
                                   pSum[iRow] = value;
                               })
                .wait_and_throw();

            for (std::size_t iTerm = 1ul; iTerm < rImpl._inverseTerms;
                 ++iTerm) {
                pQueue
                    ->parallel_for(
                        sycl::range<1>(rowCount),
                        [=](sycl::item<1> item) -> void {
                            const TIndex iRow =
                                static_cast<TIndex>(item.get_linear_id());
                            Value sum = static_cast<Value>(0);
                            for (TIndex iEntry = pRowExtents[iRow];
                                 iEntry < pRowExtents[iRow + 1];
                                 ++iEntry) {
                                const TIndex iColumn = pColumnIndices[iEntry];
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
            ->parallel_for(sycl::range<1>(rowCount),
                           [=](sycl::item<1> item) -> void {
                               const TIndex iRow =
                                   static_cast<TIndex>(item.get_linear_id());
                               pOut[iRow] =
                                   inScale * pOut[iRow] +
                                   outScale * pScaling[iRow] * pSum[iRow];
                           })
            .wait_and_throw();
    CIE_END_EXCEPTION_TRACING
}

template <class TV, class TI, class TMV>
SYCLIC0Operator<SYCLSpace<TV>, TI>
makeIC0Operator(CSRView<const TMV, const TI> matrix,
                std::shared_ptr<SYCLSpace<TV>> pSpace,
                std::size_t sweeps,
                bool diagonalScaling,
                std::optional<TV> diagonalShift,
                std::size_t inverseTerms,
                TV inverseRelaxation) {
    static_assert(
        std::same_as<TV, TMV>,
        "the matrix value type must match the scalar space value type");
    return SYCLIC0Operator<SYCLSpace<TV>, TI>(matrix,
                                              std::move(pSpace),
                                              sweeps,
                                              diagonalScaling,
                                              diagonalShift,
                                              inverseTerms,
                                              inverseRelaxation);
}

template class SYCLIC0Operator<SYCLSpace<float>, int>;
template class SYCLIC0Operator<SYCLSpace<float>, std::size_t>;
template class SYCLIC0Operator<SYCLSpace<double>, int>;
template class SYCLIC0Operator<SYCLSpace<double>, std::size_t>;

    #define CIE_DEFINE_IC0_SYCL_FACTORY(TV, TI, TMV)                           \
        template SYCLIC0Operator<SYCLSpace<TV>, TI>                            \
        makeIC0Operator<TV, TI, TMV>(CSRView<const TMV, const TI>,             \
                                     std::shared_ptr<SYCLSpace<TV>>,           \
                                     std::size_t,                              \
                                     bool,                                     \
                                     std::optional<TV>,                        \
                                     std::size_t,                              \
                                     TV);

CIE_DEFINE_IC0_SYCL_FACTORY(float, int, float)
CIE_DEFINE_IC0_SYCL_FACTORY(float, std::size_t, float)
CIE_DEFINE_IC0_SYCL_FACTORY(double, int, double)
CIE_DEFINE_IC0_SYCL_FACTORY(double, std::size_t, double)

    #undef CIE_DEFINE_IC0_SYCL_FACTORY

} // namespace cie::linalg

#endif
