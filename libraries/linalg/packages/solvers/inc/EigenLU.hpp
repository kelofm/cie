#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- STL Includes ---
#include <memory>

namespace cie::linalg {

template <class TValue, class TIndex>
class EigenLU : public LinearOperator<DefaultSpace<TValue>> {
    private:
    using Space = DefaultSpace<TValue>;

    public:
    EigenLU();

    EigenLU(EigenLU&&) noexcept;

    EigenLU(const EigenLU&) = delete;

    EigenLU& operator=(EigenLU&&) noexcept;

    EigenLU& operator=(const EigenLU&) = delete;

    ~EigenLU();

    EigenLU(CSRView<const TValue, const TIndex> lhs,
            OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {});

    /// @copydoc LinearOperator::product
    void product(typename Space::Value inScale,
                 typename Space::ConstVectorView in,
                 typename Space::Value outScale,
                 typename Space::VectorView out) override;

    protected:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class EigenLU

} // namespace cie::linalg
