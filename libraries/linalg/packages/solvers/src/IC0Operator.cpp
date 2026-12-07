// --- Linalg Includes ---
#include "packages/solvers/inc/IC0Operator.hpp"
#include "packages/solvers/impl/IncompleteFactorization_impl.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <algorithm>
#include <span>
#include <utility>
#include <vector>

namespace cie::linalg {

template <class TSpace, class TIndex> struct IC0Operator<TSpace, TIndex>::Impl {
    using Value = typename TSpace::Value;

    using IndexSpace = typename TSpace::template Rebind<TIndex>;

    using Buffers = detail::NeumannBuffers<TSpace>;

    Impl(CSRView<const Value, const TIndex> lhs,
         std::shared_ptr<TSpace> pSpace,
         std::size_t sweeps,
         bool diagonalScaling,
         std::optional<Value> diagonalShift,
         std::size_t inverseTerms,
         Value inverseRelaxation)
        : _lhs(lhs)
        , _entries()
        , _scaling()
        , _diagonal()
        , _buffers()
        , _maybeThreads()
        , _inverseTerms(std::max<std::size_t>(1ul, inverseTerms))
        , _inverseRelaxation(inverseRelaxation)
        , _entryRows()
        , _columnOffsets()
        , _columnEntryIndices() {
        CIE_BEGIN_EXCEPTION_TRACING
            CIE_CHECK_POINTER(pSpace)
            _maybeThreads = pSpace->getThreads();

            auto& rSpace = *pSpace;
            auto pIndexSpace = pSpace->template rebind<TIndex>();
            auto& rIndexSpace = *pIndexSpace;

            auto hostData = detail::buildIC0HostData(
                _lhs, rSpace, rIndexSpace, diagonalScaling);
            auto& data = hostData.factorization;
            const auto& interactions = hostData.interactions;
            auto hostFactor = detail::computeIC0HostFactorization(
                data, interactions, diagonalShift);

            // The first sweep is already contained in hostFactor. Run the
            // remaining requested sweeps on the host before uploading the
            // factors, since the host factorization is serial anyway.
            for (std::size_t iSweep = 1ul; iSweep < sweeps; ++iSweep)
                detail::sweepIC0(data,
                                 interactions,
                                 static_cast<Value>(0),
                                 std::span<Value>(hostFactor));

            const auto& rFinalFactor =
                sweeps == 0ul ? data.scaledEntries : hostFactor;
            detail::checkIC0Pivots(data, std::span<const Value>(rFinalFactor));

            const auto diagonal = detail::extractDiagonal<TIndex, Value>(
                std::span<const TIndex>(data.rowDiagonalIndices),
                std::span<const Value>(rFinalFactor));
            const auto& columnPattern = hostData.columnPattern;

            _entries = detail::makeVectorFrom(rSpace, rFinalFactor);
            _scaling = detail::makeVectorFrom(rSpace, data.scaling);
            _diagonal = detail::makeVectorFrom(rSpace, diagonal);
            _buffers =
                Buffers(rSpace, static_cast<std::size_t>(data.rowCount()));

            _entryRows = detail::makeVectorFrom(rIndexSpace, data.entryRows);
            _columnOffsets =
                detail::makeVectorFrom(rIndexSpace, columnPattern.offsets);
            _columnEntryIndices =
                detail::makeVectorFrom(rIndexSpace, columnPattern.entryIndices);
        CIE_END_EXCEPTION_TRACING
    }

    CSRView<const Value, const TIndex> _lhs;

    typename TSpace::Vector _entries;

    typename TSpace::Vector _scaling;

    typename TSpace::Vector _diagonal;

    Buffers _buffers;

    OptionalRef<mp::ThreadPoolBase> _maybeThreads;

    std::size_t _inverseTerms;

    Value _inverseRelaxation;

    typename IndexSpace::Vector _entryRows;

    typename IndexSpace::Vector _columnOffsets;

    typename IndexSpace::Vector _columnEntryIndices;
}; // struct IC0Operator::Impl

template <class TSpace, class TIndex>
IC0Operator<TSpace, TIndex>::IC0Operator(CSRView<const Value, const TIndex> lhs,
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
IC0Operator<TSpace, TIndex>::IC0Operator(IC0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
IC0Operator<TSpace, TIndex>&
IC0Operator<TSpace, TIndex>::operator=(IC0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
IC0Operator<TSpace, TIndex>::~IC0Operator() = default;

template <class TSpace, class TIndex>
void IC0Operator<TSpace, TIndex>::product(typename Space::Value inScale,
                                          typename Space::ConstVectorView in,
                                          typename Space::Value outScale,
                                          typename Space::VectorView out) {
    detail::checkProductDimensions(_pImpl->_lhs, in.size(), out.size());

    CIE_BEGIN_EXCEPTION_TRACING
        auto& rImpl = *_pImpl;
        auto& rBuffers = rImpl._buffers;
        const TIndex rowCount = rImpl._lhs.rowCount();
        const auto maybeThreads = rImpl._maybeThreads;

        const std::span<Value> previous(rBuffers.previous);
        const std::span<Value> next(rBuffers.next);
        const std::span<Value> intermediate(rBuffers.intermediate);
        const std::span<Value> result(rBuffers.result);

        detail::applyNeumannUpperTransposed<TIndex, Value>(
            rowCount,
            rImpl._inverseTerms,
            rImpl._inverseRelaxation,
            std::span<const TIndex>(rImpl._columnOffsets),
            std::span<const TIndex>(rImpl._columnEntryIndices),
            std::span<const TIndex>(rImpl._entryRows),
            std::span<const Value>(rImpl._entries),
            std::span<const Value>(rImpl._diagonal),
            in,
            std::span<const Value>(rImpl._scaling),
            previous,
            next,
            intermediate,
            maybeThreads);

        detail::applyNeumannUpper<TIndex, Value>(
            rowCount,
            rImpl._inverseTerms,
            rImpl._inverseRelaxation,
            rImpl._lhs.rowExtents(),
            rImpl._lhs.columnIndices(),
            std::span<const Value>(rImpl._entries),
            std::span<const Value>(rImpl._diagonal),
            intermediate,
            std::span<const Value>{},
            previous,
            next,
            result,
            maybeThreads);

        detail::combineProduct<TIndex, Value>(
            rowCount,
            inScale,
            outScale,
            std::span<const Value>(rImpl._scaling),
            result,
            out,
            maybeThreads);
    CIE_END_EXCEPTION_TRACING
}

template <class TV, class TI, class TMV>
IC0Operator<DefaultSpace<TV>, TI>
makeIC0Operator(CSRView<const TMV, const TI> matrix,
                std::shared_ptr<DefaultSpace<TV>> pSpace,
                std::size_t sweeps,
                bool diagonalScaling,
                std::optional<TV> diagonalShift,
                std::size_t inverseTerms,
                TV inverseRelaxation) {
    static_assert(
        std::same_as<TV, TMV>,
        "the matrix value type must match the scalar space value type");
    return IC0Operator<DefaultSpace<TV>, TI>(matrix,
                                             std::move(pSpace),
                                             sweeps,
                                             diagonalScaling,
                                             diagonalShift,
                                             inverseTerms,
                                             inverseRelaxation);
}

template class IC0Operator<DefaultSpace<float>, int>;
template class IC0Operator<DefaultSpace<float>, std::size_t>;
template class IC0Operator<DefaultSpace<double>, int>;
template class IC0Operator<DefaultSpace<double>, std::size_t>;

#define CIE_DEFINE_IC0_FACTORY(TV, TI, TMV)                                    \
    template IC0Operator<DefaultSpace<TV>, TI> makeIC0Operator<TV, TI, TMV>(   \
        CSRView<const TMV, const TI>,                                          \
        std::shared_ptr<DefaultSpace<TV>>,                                     \
        std::size_t,                                                           \
        bool,                                                                  \
        std::optional<TV>,                                                     \
        std::size_t,                                                           \
        TV);

CIE_DEFINE_IC0_FACTORY(float, int, float)
CIE_DEFINE_IC0_FACTORY(float, std::size_t, float)
CIE_DEFINE_IC0_FACTORY(double, int, double)
CIE_DEFINE_IC0_FACTORY(double, std::size_t, double)

#undef CIE_DEFINE_IC0_FACTORY

} // namespace cie::linalg
