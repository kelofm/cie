#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/IterativeSolver.hpp"
#include "packages/solvers/inc/LinearOperator.hpp"

// --- STL Includes ---
#include <memory>
#include <type_traits>
#include <optional>


namespace cie::linalg {


template <LinalgSpaceLike TSpace>
class ConjugateGradients : public IterativeSolver<TSpace> {
private:
    using Base = IterativeSolver<TSpace>;

public:
    using typename Base::Status;

    using typename Base::Target;

    ConjugateGradients()
    requires std::is_default_constructible_v<TSpace>;

    ConjugateGradients(
        std::shared_ptr<LinearOperator<TSpace>> pLhs,
        std::shared_ptr<TSpace> pSpace,
        std::shared_ptr<LinearOperator<TSpace>> pPreconditioner = nullptr,
        Status configuration = {},
        Verbosity verbosity = Verbosity::Warnings);

    ConjugateGradients(
        std::shared_ptr<LinearOperator<TSpace>> pLhs,
        std::shared_ptr<TSpace> pSpace,
        std::shared_ptr<LinearOperator<TSpace>> pPreconditioner,
        Target target,
        std::optional<std::size_t> iterationLimit,
        Verbosity verbosity = Verbosity::Warnings);

    /// @copydoc LinearOperator::product
    void product(
        typename TSpace::Value inScale,
        typename TSpace::ConstVectorView in,
        typename TSpace::Value outScale,
        typename TSpace::VectorView out) override;

protected:
    std::shared_ptr<LinearOperator<TSpace>> _pLhs, _pPreconditioner;

    std::shared_ptr<TSpace> _pSpace;

    Verbosity _verbosity;
}; // class ConjugateGradients


} // namespace cie::linalg
