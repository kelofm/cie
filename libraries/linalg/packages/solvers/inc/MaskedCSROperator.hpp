#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <span>


namespace cie::linalg {


/// @brief Linear operator representing a scaled matrix-vector product in CSR format.
template <class TIndex, class TValue, class TMatrixValue = TValue, class TMaskIndex = TIndex>
class MaskedCSROperator
    : public LinearOperator<DefaultSpace<TValue>> {
private:
    using Space = DefaultSpace<TValue>;

public:
    static constexpr Size defaultPartitionsPerThread = 2;

    constexpr MaskedCSROperator() noexcept = default;

    MaskedCSROperator(
        CSRView<const TMatrixValue,const TIndex> lhs,
        std::span<const TMaskIndex> mask,
        TMaskIndex threshold,
        OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {},
        Size partitionsPerThread = defaultPartitionsPerThread);

    /// @copydoc LinearOperator::product
    void product(
        typename Space::Value inScale,
        typename Space::ConstVectorView in,
        typename Space::Value outScale,
        typename Space::VectorView out) override;

protected:
    CSRView<const TMatrixValue,const TIndex> _lhs;

    std::span<const TMaskIndex> _mask;

    TMaskIndex _threshold;

    OptionalRef<mp::ThreadPoolBase> _maybeThreads;

    Size _partitionsPerThread = defaultPartitionsPerThread;
}; // class MaskedCSROperator


} // namespace cie::linalg
