#pragma once

// --- Linalg Includes ---
#include "packages/io/inc/ConvergenceTarget.hpp"
#include "packages/solvers/inc/LinalgSpace.hpp"
#include "packages/solvers/inc/LoggedOperator.hpp"
#include "packages/solvers/inc/SolverControl.hpp"
#include "packages/io/inc/StatusStream.hpp"
#include "packages/utilities/inc/CSRView.hpp"


namespace cie::linalg {


template <class TScalar>
class ConstrainedStatusStream : public StatusStream<TScalar> {
public:
    using typename StatusStream<TScalar>::Status;

    ConstrainedStatusStream();

    ConstrainedStatusStream(
        ConvergenceTarget<TScalar> constraintTarget,
        ConvergenceTarget<TScalar> linearSystemTarget,
        OptionalRef<std::ostream> rMaybeStream = {},
        utils::Comparison<TScalar> scalarComparison = {});

    /// @brief Compatibility overload accepting status-style configurations.
    ConstrainedStatusStream(
        Status constraintConfiguration,
        Status linearSystemConfiguration,
        OptionalRef<std::ostream> rMaybeStream = {},
        utils::Comparison<TScalar> scalarComparison = {});

    ConstrainedStatusStream(ConstrainedStatusStream&&) noexcept;

    ~ConstrainedStatusStream() override;

    ConstrainedStatusStream& operator=(ConstrainedStatusStream&&) noexcept;

    void report(
        StatusReportType reportType,
        Verbosity verbosity) override;

    [[nodiscard]] Ref<const ConvergenceTarget<TScalar>> constraintTarget() const;

    [[nodiscard]] Ref<const Status> constraintStatus() const;

    void configureConstraints(ConvergenceTarget<TScalar> target);

    /// @brief Compatibility shim mapping a status-style configuration to a target.
    [[nodiscard]] Status constraintConfiguration() const;

    /// @brief Compatibility shim mapping a status-style configuration to a target.
    void configureConstraints(Status configuration);

    void submitConstraintStatus(Status status);

private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class ConstrainedStatusStream


template <LinalgSpaceLike TScalarSpace, LinalgSpaceLike TIndexSpace>
class ConstrainedOperator
    :   public LoggedOperator<TScalarSpace>,
        public SolverControl<TScalarSpace> {
public:
    using ScalarSpace = TScalarSpace;

    using IndexSpace = TIndexSpace;

    using Scalar = typename ScalarSpace::Value;

    using Index = typename IndexSpace::Value;

    using Target = ConvergenceTarget<Scalar>;

    using Status = typename StatusStream<Scalar>::Status;

    ConstrainedOperator() noexcept = default;

    ConstrainedOperator(
        std::shared_ptr<ScalarSpace> pScalarSpace,
        std::shared_ptr<IndexSpace> pIndexSpace,
        CSRView<const Scalar,const Index> constraintGradients,
        typename ScalarSpace::ConstVectorView constraintGaps);

    [[nodiscard]] Target target() const override {
        return _constraintTarget;
    }

    void setTarget(Target target) override {
        _constraintTarget = target;
        if (_pLogger)
            _pLogger->configureConstraints(target);
    }

    [[nodiscard]] Status status() const override {
        return _pLogger ? _pLogger->constraintStatus() : Status();
    }

    [[nodiscard]] SolverControl<ScalarSpace>* solverControl() noexcept override {
        return this;
    }

    [[nodiscard]] const SolverControl<ScalarSpace>* solverControl() const noexcept override {
        return this;
    }

    void setLogger(Ref<const std::shared_ptr<StatusStream<Scalar>>> rpLogger) override {
        LoggedOperator<ScalarSpace>::setLogger(rpLogger);
        _pLogger = std::dynamic_pointer_cast<ConstrainedStatusStream<Scalar>>(rpLogger);
    }

protected:
    std::shared_ptr<const ScalarSpace> scalarSpace() const {
        return _pScalarSpace;
    }

    std::shared_ptr<ScalarSpace> scalarSpace() {
        return _pScalarSpace;
    }

    std::shared_ptr<const IndexSpace> indexSpace() const {
        return _pIndexSpace;
    }

    std::shared_ptr<IndexSpace> indexSpace() {
        return _pIndexSpace;
    }

    CSRView<const Scalar,const Index> constraintGradients() const noexcept {
        return _constraintGradients;
    }

    typename TScalarSpace::ConstVectorView constraintGaps() const noexcept {
        return _constraintGaps;
    }

    /// @brief Install the logger used by both the constrained solver and its inner linear solver.
    void setConstrainedLogger(std::shared_ptr<ConstrainedStatusStream<Scalar>> pLogger) {
        if (pLogger)
            this->setLogger(std::static_pointer_cast<StatusStream<Scalar>>(pLogger));
        else
            _pLogger.reset();
    }

    [[nodiscard]] std::shared_ptr<ConstrainedStatusStream<Scalar>> constrainedLogger() const noexcept {
        return _pLogger;
    }

private:
    std::shared_ptr<ScalarSpace> _pScalarSpace;

    std::shared_ptr<IndexSpace> _pIndexSpace;

    CSRView<const Scalar,const Index> _constraintGradients;

    typename TScalarSpace::ConstVectorView _constraintGaps;

    Target _constraintTarget;

    std::shared_ptr<ConstrainedStatusStream<Scalar>> _pLogger;
}; // class ConstrainedOperator


} // namespace cie::linalg
