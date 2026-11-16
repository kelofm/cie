#pragma once

// --- Linalg Includes ---
#include "packages/io/inc/ConvergenceTarget.hpp"
#include "packages/solvers/inc/LoggedOperator.hpp"
#include "packages/solvers/inc/LinalgSpace.hpp"
#include "packages/solvers/inc/SolverControl.hpp"

// --- STL Includes ---
#include <optional>


namespace cie::linalg {


template <LinalgSpaceLike TSpace>
class IterativeSolver
    :   public LoggedOperator<TSpace>,
        public SolverControl<TSpace> {
public:
    using StreamLogger = StatusStream<typename TSpace::Value>;

    using Status = typename StreamLogger::Status;

    using Target = ConvergenceTarget<typename TSpace::Value>;

    IterativeSolver() = default;

    explicit IterativeSolver(Ref<const Status> rConfiguration);

    IterativeSolver(Target target, std::optional<std::size_t> iterationLimit);

    [[nodiscard]] Status configuration() const;

    [[nodiscard]] Status status() const override;

    void configure(Ref<const Status> rConfiguration);

    [[nodiscard]] Target target() const override;

    void setTarget(Target target) override;

    [[nodiscard]] std::optional<std::size_t> iterationLimit() const noexcept;

    void setIterationLimit(std::optional<std::size_t> iterationLimit) noexcept;

    [[nodiscard]] SolverControl<TSpace>* solverControl() noexcept override {
        return this;
    }

    [[nodiscard]] const SolverControl<TSpace>* solverControl() const noexcept override {
        return this;
    }

protected:
    void updateStatus(Ref<const Status> rStatus);

private:
    Target _target;

    std::optional<std::size_t> _iterationLimit;
}; // class IterativeSolver


} // namespace cie::linalg
