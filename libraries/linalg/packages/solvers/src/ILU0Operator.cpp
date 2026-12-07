// --- Linalg Includes ---
#include "packages/solvers/inc/ILU0Operator.hpp"
#include "packages/solvers/impl/IncompleteFactorization_impl.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/macros/inc/exceptions.hpp"
#include "packages/concurrency/inc/ParallelFor.hpp"

// --- STL Includes ---
#include <algorithm>
#include <utility>
#include <vector>

namespace cie::linalg {

template <class TSpace, class TIndex>
struct ILU0Operator<TSpace, TIndex>::Impl {
    using Value = typename TSpace::Value;

    using IndexSpace = typename TSpace::template Rebind<TIndex>;

    using Buffers = detail::NeumannBuffers<TSpace>;

    Impl(CSRView<const Value, const TIndex> lhs,
         std::shared_ptr<TSpace> pSpace,
         std::size_t sweeps,
         bool diagonalScaling,
         std::size_t inverseTerms,
         Value inverseRelaxation)
        : _lhs(lhs)
        , _entries()
        , _scaling()
        , _diagonal()
        , _buffers()
        , _maybeThreads()
        , _inverseTerms(std::max<std::size_t>(1ul, inverseTerms))
        , _inverseRelaxation(inverseRelaxation) {
        CIE_BEGIN_EXCEPTION_TRACING
            CIE_CHECK_POINTER(pSpace)
            _maybeThreads = pSpace->getThreads();

            auto& rSpace = *pSpace;
            auto pIndexSpace = pSpace->template rebind<TIndex>();
            auto& rIndexSpace = *pIndexSpace;

            const auto hostData = detail::buildILU0HostData(
                _lhs, rSpace, rIndexSpace, diagonalScaling);
            const auto& data = hostData.factorization;
            const auto& interactions = hostData.interactions;
            const TIndex entryCount = data.entryCount();

            _entries = detail::makeVectorFrom(rSpace, data.scaledEntries);
            _scaling = detail::makeVectorFrom(rSpace, data.scaling);
            _buffers =
                Buffers(rSpace, static_cast<std::size_t>(data.rowCount()));

            if (sweeps != 0ul && entryCount != 0) {
                const auto& rScaledEntries = data.scaledEntries;
                auto buffer = rSpace.makeVector(entryCount);
                const auto kernel =
                    [this, &data, &interactions, &rScaledEntries, &buffer](
                        std::size_t iEntry_) -> void {
                    const TIndex iEntry = static_cast<TIndex>(iEntry_);
                    const TIndex iRow = data.entryRows[iEntry];
                    const TIndex iColumn = _lhs.columnIndices()[iEntry];

                    Value sum = static_cast<Value>(0);
                    for (TIndex iInteraction = interactions.offsets[iEntry];
                         iInteraction < interactions.offsets[iEntry + 1];
                         ++iInteraction)
                        sum +=
                            _entries[interactions.firstIndices[iInteraction]] *
                            _entries[interactions.secondIndices[iInteraction]];

                    if (iRow > iColumn)
                        buffer[iEntry] =
                            (rScaledEntries[iEntry] - sum) /
                            _entries[data.rowDiagonalIndices[iColumn]];
                    else
                        buffer[iEntry] = rScaledEntries[iEntry] - sum;
                }; // kernel

                if (_maybeThreads.has_value()) {
                    auto loop = mp::ParallelFor<TIndex>(_maybeThreads.value());
                    for (std::size_t iSweep = 0ul; iSweep < sweeps; ++iSweep) {
                        loop.execute(entryCount, kernel);
                        std::swap(_entries, buffer);
                    }
                } else {
                    for (std::size_t iSweep = 0ul; iSweep < sweeps; ++iSweep) {
                        for (TIndex iEntry = 0; iEntry < entryCount; ++iEntry)
                            kernel(static_cast<std::size_t>(iEntry));
                        std::swap(_entries, buffer);
                    }
                }
            }

            const auto diagonal = detail::extractDiagonal<TIndex, Value>(
                std::span<const TIndex>(data.rowDiagonalIndices),
                std::span<const Value>(_entries));
            _diagonal = detail::makeVectorFrom(rSpace, diagonal);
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
}; // struct ILU0Operator::Impl

template <class TSpace, class TIndex>
ILU0Operator<TSpace, TIndex>::ILU0Operator(
    CSRView<const Value, const TIndex> lhs,
    std::shared_ptr<Space> pSpace,
    std::size_t sweeps,
    bool diagonalScaling,
    std::size_t inverseTerms,
    Value inverseRelaxation)
    : _pImpl(new Impl(lhs,
                      std::move(pSpace),
                      sweeps,
                      diagonalScaling,
                      inverseTerms,
                      inverseRelaxation)) {}

template <class TSpace, class TIndex>
ILU0Operator<TSpace, TIndex>::ILU0Operator(ILU0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
ILU0Operator<TSpace, TIndex>&
ILU0Operator<TSpace, TIndex>::operator=(ILU0Operator&&) noexcept = default;

template <class TSpace, class TIndex>
ILU0Operator<TSpace, TIndex>::~ILU0Operator() = default;

template <class TSpace, class TIndex>
void ILU0Operator<TSpace, TIndex>::product(typename Space::Value inScale,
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

        detail::applyNeumannUnitLower<TIndex, Value>(
            rowCount,
            rImpl._inverseTerms,
            rImpl._inverseRelaxation,
            rImpl._lhs.rowExtents(),
            rImpl._lhs.columnIndices(),
            std::span<const Value>(rImpl._entries),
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
ILU0Operator<DefaultSpace<TV>, TI>
makeILU0Operator(CSRView<const TMV, const TI> matrix,
                 std::shared_ptr<DefaultSpace<TV>> pSpace,
                 std::size_t sweeps,
                 bool diagonalScaling,
                 std::size_t inverseTerms,
                 TV inverseRelaxation) {
    static_assert(
        std::same_as<TV, TMV>,
        "the matrix value type must match the scalar space value type");
    return ILU0Operator<DefaultSpace<TV>, TI>(matrix,
                                              std::move(pSpace),
                                              sweeps,
                                              diagonalScaling,
                                              inverseTerms,
                                              inverseRelaxation);
}

template class ILU0Operator<DefaultSpace<float>, int>;
template class ILU0Operator<DefaultSpace<float>, std::size_t>;
template class ILU0Operator<DefaultSpace<double>, int>;
template class ILU0Operator<DefaultSpace<double>, std::size_t>;

#define CIE_DEFINE_ILU0_FACTORY(TV, TI, TMV)                                   \
    template ILU0Operator<DefaultSpace<TV>, TI> makeILU0Operator<TV, TI, TMV>( \
        CSRView<const TMV, const TI>,                                          \
        std::shared_ptr<DefaultSpace<TV>>,                                     \
        std::size_t,                                                           \
        bool,                                                                  \
        std::size_t,                                                           \
        TV);

CIE_DEFINE_ILU0_FACTORY(float, int, float)
CIE_DEFINE_ILU0_FACTORY(float, std::size_t, float)
CIE_DEFINE_ILU0_FACTORY(double, int, double)
CIE_DEFINE_ILU0_FACTORY(double, std::size_t, double)

#undef CIE_DEFINE_ILU0_FACTORY

} // namespace cie::linalg
