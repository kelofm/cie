#pragma once

// --- Linalg Includes ---
#include "packages/solvers/inc/LinearOperator.hpp"
#include "packages/solvers/inc/SolverControl.hpp"
#include "packages/io/inc/StatusStream.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"


namespace cie::linalg {


template <LinalgSpaceLike TSpace>
class LoggedOperator : public LinearOperator<TSpace> {
public:
    constexpr LoggedOperator()
        : LoggedOperator(std::make_shared<StatusStream<typename TSpace::Value>>())
    {}

    explicit LoggedOperator(Ref<const std::shared_ptr<StatusStream<typename TSpace::Value>>> rpLogger)
        : _pLogger(rpLogger)
    {}

    [[nodiscard]] std::shared_ptr<StatusStream<typename TSpace::Value>> streamLogger() const {
        CIE_CHECK_POINTER(_pLogger)
        return _pLogger;
    }

    virtual void setLogger(Ref<const std::shared_ptr<StatusStream<typename TSpace::Value>>> rpLogger) {
        _pLogger = rpLogger;
    }

    /// @brief Query whether this operator has a controllable convergence target.
    /// @details The default implementation returns nullptr. Iterative and constrained solvers
    ///          override this to expose their @ref SolverControl interface. Direct solvers and
    ///          fixed-work smoothers intentionally do not expose one.
    [[nodiscard]] virtual SolverControl<TSpace>* solverControl() noexcept {
        return nullptr;
    }

    [[nodiscard]] virtual const SolverControl<TSpace>* solverControl() const noexcept {
        return nullptr;
    }

private:
    std::shared_ptr<StatusStream<typename TSpace::Value>> _pLogger;
}; // class LoggedOperator


template <LinearOperatorLike TOperator>
class LoggedOperatorWrapper
    :   public TOperator,
        public LoggedOperator<typename TOperator::LinalgSpace> {
public:
    template <class ...TArgs>
    LoggedOperatorWrapper(TArgs&& ... rArgs)
        : TOperator(std::forward<TArgs>(rArgs)...)
    {}

    using typename TOperator::LinalgSpace;

    /// @copydoc LinearOperator::product
    void product(
        typename LinalgSpace::Value inScale,
        typename LinalgSpace::ConstVectorView in,
        typename LinalgSpace::Value outScale,
        typename LinalgSpace::VectorView out) override {
            TOperator::product(inScale, in, outScale, out);
    }

    [[nodiscard]] SolverControl<LinalgSpace>* solverControl() noexcept override {
        if constexpr (requires (TOperator& rOperator) { rOperator.solverControl(); }) {
            return static_cast<TOperator*>(this)->solverControl();
        } else {
            return nullptr;
        }
    }

    [[nodiscard]] const SolverControl<LinalgSpace>* solverControl() const noexcept override {
        if constexpr (requires (const TOperator& rOperator) { rOperator.solverControl(); }) {
            return static_cast<const TOperator*>(this)->solverControl();
        } else {
            return nullptr;
        }
    }
}; // class LoggedOperatorWrapper


template <LinearOperatorLike TOperator, class ...TArgs>
std::shared_ptr<LoggedOperatorWrapper<TOperator>>
makeLoggedOperator(TArgs&&... rArgs) {
    return std::make_shared<LoggedOperatorWrapper<TOperator>>(
        std::forward<TArgs>(rArgs)...);
}


} // namespace cie::linalg
