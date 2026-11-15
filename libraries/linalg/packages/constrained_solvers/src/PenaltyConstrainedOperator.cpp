// --- Linalg Includes ---
#include "packages/constrained_solvers/inc/PenaltyConstrainedOperator.hpp"
#include "packages/solvers/inc/EisenstatWalker.hpp"
#include "packages/io/inc/StatusStream.hpp"
#include "packages/utilities/inc/CSRUtility.hpp"
#include "packages/solvers/inc/CSROperator.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <cmath>
#include <optional>


namespace cie::linalg {


template <NumericLike T, IntegerLike I>
struct PenaltyConstrainedOperator<T,I>::Impl {
    using Interface = PenaltyConstrainedOperator<T,I>;

    CSRView<const T,const I> unconstrainedLhs;

    typename Interface::IndexSpace::Vector constrainedRowExtents;

    typename Interface::IndexSpace::Vector constrainedColumnIndices;

    typename Interface::ScalarSpace::Vector constrainedEntries;

    std::shared_ptr<LoggedOperator<typename Interface::ScalarSpace>> pLinearOperator;

    std::shared_ptr<LinearOperator<typename Interface::ScalarSpace>> pConstraintGradientOperator;


    T penaltyFactor;

    std::size_t maxIterations;

    ConvergenceTarget<T> constraintTarget;

    std::optional<EisenstatWalker<T>> forcingTerm;

    Verbosity verbosity;
}; // struct PenaltyConstrainedOperator::Impl


template <NumericLike T, IntegerLike I>
PenaltyConstrainedOperator<T,I>& PenaltyConstrainedOperator<T,I>::operator=(PenaltyConstrainedOperator&&) noexcept = default;


template <NumericLike T, IntegerLike I>
PenaltyConstrainedOperator<T,I>::~PenaltyConstrainedOperator() = default;


template <NumericLike T, IntegerLike I>
PenaltyConstrainedOperator<T,I>::PenaltyConstrainedOperator(
    Ref<const cie::io::JSONObject> rConfiguration,
    std::shared_ptr<ScalarSpace> pScalarSpace,
    std::shared_ptr<IndexSpace> pIndexSpace,
    CSRView<const Scalar,const Index> constraintGradients,
    typename ScalarSpace::ConstVectorView constraintGaps,
    CSRView<const Scalar,const Index> lhs,
    OptionalRef<LinearSolverFactory<ScalarSpace,IndexSpace>> rMaybeSolverFactory)
        :   Base(
                pScalarSpace,
                pIndexSpace,
                constraintGradients,
                constraintGaps),
            _pImpl(new Impl) {
                CIE_BEGIN_EXCEPTION_TRACING
                    // Parse configuration.
                    _pImpl->penaltyFactor = rConfiguration["penalty-factor"].as<double>();
                    _pImpl->verbosity = (Verbosity)rConfiguration["verbosity"].as<int>();
                    _pImpl->maxIterations = static_cast<std::size_t>(rConfiguration["max-iterations"].as<double>());

                    ConvergenceTarget<T> constraintTarget {
                        .absoluteResidual = static_cast<T>(rConfiguration["absolute-residual"].as<double>()),
                        .relativeResidual = static_cast<T>(rConfiguration["relative-residual"].as<double>())};
                    if (rConfiguration.hasKey("reference-residual") && !rConfiguration["reference-residual"].is<std::nullptr_t>())
                        constraintTarget.referenceResidual = static_cast<T>(rConfiguration["reference-residual"].as<double>());
                    _pImpl->constraintTarget = constraintTarget;

                    // Parse optional forcing term configuration.
                    if (rConfiguration.hasKey("forcing-term") && !rConfiguration["forcing-term"].is<std::nullptr_t>()) {
                        const auto forcingConfiguration = rConfiguration["forcing-term"];
                        EisenstatWalkerConfiguration<T> walkerConfiguration;
                        if (forcingConfiguration.hasKey("initial"))
                            walkerConfiguration.initial = static_cast<T>(forcingConfiguration["initial"].as<double>());
                        if (forcingConfiguration.hasKey("alpha"))
                            walkerConfiguration.alpha = static_cast<T>(forcingConfiguration["alpha"].as<double>());
                        if (forcingConfiguration.hasKey("gamma"))
                            walkerConfiguration.gamma = static_cast<T>(forcingConfiguration["gamma"].as<double>());
                        if (forcingConfiguration.hasKey("minimum"))
                            walkerConfiguration.minimum = static_cast<T>(forcingConfiguration["minimum"].as<double>());
                        if (forcingConfiguration.hasKey("maximum"))
                            walkerConfiguration.maximum = static_cast<T>(forcingConfiguration["maximum"].as<double>());
                        if (forcingConfiguration.hasKey("reference-scale"))
                            walkerConfiguration.referenceScale = static_cast<T>(forcingConfiguration["reference-scale"].as<double>());
                        if (forcingConfiguration.hasKey("safeguard"))
                            walkerConfiguration.safeguard = forcingConfiguration["safeguard"].as<bool>();
                        _pImpl->forcingTerm.emplace(walkerConfiguration);
                    }
                CIE_END_EXCEPTION_TRACING
                CIE_BEGIN_EXCEPTION_TRACING
                    // Compute constrained LHS.
                    _pImpl->constrainedRowExtents.insert(
                        _pImpl->constrainedRowExtents.end(),
                        constraintGradients.rowExtents().begin(),
                        constraintGradients.rowExtents().end());
                    _pImpl->constrainedColumnIndices.insert(
                        _pImpl->constrainedColumnIndices.end(),
                        constraintGradients.columnIndices().begin(),
                        constraintGradients.columnIndices().end());
                    _pImpl->constrainedEntries.insert(
                        _pImpl->constrainedEntries.end(),
                        constraintGradients.entries().begin(),
                        constraintGradients.entries().end());
                    CSRUtility<T,I> utility(pScalarSpace->getThreads());
                    utility.sum(
                        _pImpl->constrainedRowExtents,
                        _pImpl->constrainedColumnIndices,
                        _pImpl->constrainedEntries,
                        lhs,
                        _pImpl->penaltyFactor);

                    // Construct an operator for the constrained LHS.
                    CSRView<const T,const I> constrainedLHS(
                            lhs.columnCount(),
                            _pImpl->constrainedRowExtents,
                            _pImpl->constrainedColumnIndices,
                            _pImpl->constrainedEntries);
                    Ref<LinearSolverFactory<ScalarSpace,IndexSpace>> rSolverFactory = rMaybeSolverFactory.has_value()
                        ? rMaybeSolverFactory.value()
                        : LinearSolverFactory<ScalarSpace,IndexSpace>::template Singleton<LinearSolverFactory<ScalarSpace,IndexSpace>>::get();
                    const auto maybeLinearOperator = rSolverFactory.make(
                        rConfiguration["linear-solver"],
                        pScalarSpace,
                        pIndexSpace,
                        constrainedLHS);
                    CIE_CHECK(
                        maybeLinearOperator.has_value(),
                        "linear solver could not be constructed")

                    _pImpl->pLinearOperator = maybeLinearOperator.value();

                    // Construct an operator for the constraint gradients.
                    _pImpl->pConstraintGradientOperator = std::make_shared<CSROperator<I,T,T>>(constraintGradients);

                    // Set logger stream.
                    auto pLogger = std::make_shared<ConstrainedStatusStream<T>>(
                        _pImpl->constraintTarget,
                        _pImpl->pLinearOperator->streamLogger()->linearSystemTarget(),
                        _pImpl->pLinearOperator->streamLogger()->stream(),
                        _pImpl->pLinearOperator->streamLogger()->scalarComparison());
                    this->setConstrainedLogger(pLogger);
                    this->setTarget(_pImpl->constraintTarget);
                    _pImpl->pLinearOperator->setLogger(pLogger);
                CIE_END_EXCEPTION_TRACING
}


template <NumericLike T, IntegerLike I>
void PenaltyConstrainedOperator<T,I>::product(
    typename ScalarSpace::Value inScale,
    typename ScalarSpace::ConstVectorView in,
    typename ScalarSpace::Value outScale,
    typename ScalarSpace::VectorView out) {
        CIE_BEGIN_EXCEPTION_TRACING
            auto pLogger = this->constrainedLogger();
            CIE_CHECK_POINTER(pLogger)
            this->scalarSpace()->scale(out, inScale);

            // Allocate buffers.
            typename ScalarSpace::Vector constrainedRHS = this->scalarSpace()->makeVector(in.size());
            typename ScalarSpace::Vector solutionUpdate = this->scalarSpace()->makeVector(out.size());
            typename ScalarSpace::Vector solution       = this->scalarSpace()->makeVector(out.size());
            this->scalarSpace()->fill(solutionUpdate, 0);
            this->scalarSpace()->assign(solution, out);

            // Compute the initial constraint violation.
            typename ScalarSpace::Vector constraintResidual = this->scalarSpace()->makeVector(this->constraintGaps().size());
            this->scalarSpace()->assign(
                constraintResidual,
                this->constraintGaps());
            _pImpl->pConstraintGradientOperator->product(1, solution, 1, constraintResidual);
            T constraintResidualNorm = std::sqrt(this->scalarSpace()->innerProduct(
                constraintResidual,
                constraintResidual));

            // Compute the initial RHS.
            this->scalarSpace()->assign(
                constrainedRHS,
                in);
            this->scalarSpace()->add(
                constrainedRHS,
                this->constraintGaps(),
                -_pImpl->penaltyFactor);

            // Natural scale of the inner linear system. The forcing term controls how
            // much the inner residual has to be reduced relative to this scale.
            T innerReference = std::sqrt(this->scalarSpace()->innerProduct(
                constrainedRHS,
                constrainedRHS));

            // Check for early exit possibilities.
            const ConvergenceTarget<T> target = this->target();
            const T reference = target.referenceResidual.value_or(constraintResidualNorm);
            typename StatusStream<T>::Status status {
                .iterationCount = {},
                .absoluteResidual = constraintResidualNorm,
                .relativeResidual = relativeResidual(constraintResidualNorm, reference)};

            pLogger->submitConstraintStatus(status);
            if (targetSatisfied(
                    status.absoluteResidual,
                    status.relativeResidual,
                    target,
                    pLogger->scalarComparison())) {
                        status.termination = TerminationReason::TargetReached;
                        pLogger->submitConstraintStatus(status);
                        pLogger->report(
                            StatusReportType::Termination,
                            _pImpl->verbosity);
                        return;
            } else {
                pLogger->report(
                    StatusReportType::Iteration,
                    _pImpl->verbosity);
            }
            CIE_CHECK(constraintResidualNorm, "")

            auto lagrangeMultipliers = this->scalarSpace()->makeVector(this->constraintGaps().size());
            auto rhsBuffer = this->scalarSpace()->makeVector(this->constraintGaps().size());
            this->scalarSpace()->fill(lagrangeMultipliers, 0);

            // Install the inner target controller.
            SolverControl<ScalarSpace>* pInnerControl = _pImpl->pLinearOperator->solverControl();
            const std::optional<ConvergenceTarget<T>> previousInnerTarget = pInnerControl
                ? std::optional<ConvergenceTarget<T>>(pInnerControl->target())
                : std::nullopt;

            T forcingTerm = _pImpl->forcingTerm ? _pImpl->forcingTerm->initial() : T(0);

            // Run the constraint loop.
            for (std::size_t iConstraintIteration=0ul; iConstraintIteration<_pImpl->maxIterations; ++iConstraintIteration) {
                // Update the inner solver's target before solving.
                if (_pImpl->forcingTerm && pInnerControl) {
                    innerReference = std::sqrt(this->scalarSpace()->innerProduct(
                        constrainedRHS,
                        constrainedRHS));
                    pInnerControl->setTarget(_pImpl->forcingTerm->target(forcingTerm, innerReference));
                }

                // Solve the current linear system and apply the update.
                CIE_BEGIN_EXCEPTION_TRACING
                    _pImpl->pLinearOperator->product(0, constrainedRHS, 1, solutionUpdate);
                    this->scalarSpace()->assign(solution, solutionUpdate);
                CIE_END_EXCEPTION_TRACING

                // Compute the constraint violation.
                this->scalarSpace()->assign(
                    constraintResidual,
                    this->constraintGaps());
                _pImpl->pConstraintGradientOperator->product(1, solution, 1, constraintResidual);
                const T nextConstraintResidualNorm = std::sqrt(this->scalarSpace()->innerProduct(
                    constraintResidual,
                    constraintResidual));

                // Update RHS.
                this->scalarSpace()->add(
                    constrainedRHS,
                    constraintResidual,
                    -_pImpl->penaltyFactor);

                // Check for convergence.
                status.iterationCount = iConstraintIteration;
                status.absoluteResidual = nextConstraintResidualNorm;
                status.relativeResidual = relativeResidual(nextConstraintResidualNorm, reference);
                const bool converged = targetSatisfied(
                    status.absoluteResidual,
                    status.relativeResidual,
                    target,
                    pLogger->scalarComparison());
                const bool lastIteration = iConstraintIteration == _pImpl->maxIterations - 1;
                status.termination = converged
                    ? TerminationReason::TargetReached
                    : (lastIteration ? TerminationReason::IterationLimit : TerminationReason::Undefined);
                pLogger->submitConstraintStatus(status);
                if (converged || lastIteration) {
                    pLogger->report(
                        StatusReportType::Termination,
                        _pImpl->verbosity);
                    break;
                } else {
                    pLogger->report(
                        StatusReportType::Iteration,
                        _pImpl->verbosity);
                }

                // Prepare the forcing term for the next outer iteration.
                // If the inner solver hit its iteration limit, its residual is not a reliable
                // indicator of outer convergence. Keep the current forcing term in that case.
                const bool innerTargetReached = !pInnerControl
                    || pInnerControl->status().termination != TerminationReason::IterationLimit;
                if (_pImpl->forcingTerm && innerTargetReached)
                    forcingTerm = _pImpl->forcingTerm->update(
                        nextConstraintResidualNorm,
                        constraintResidualNorm,
                        forcingTerm);
                constraintResidualNorm = nextConstraintResidualNorm;
            } // for iConstraintIteration

            // Restore the inner solver's original target.
            if (pInnerControl && previousInnerTarget.has_value())
                pInnerControl->setTarget(previousInnerTarget.value());

            this->scalarSpace()->add(
                out,
                solution, outScale);
        CIE_END_EXCEPTION_TRACING
}


#define CIE_INSTANTIATE_PENALTY_OPERATOR(T, I)  \
    template class PenaltyConstrainedOperator<T,I>;

CIE_INSTANTIATE_PENALTY_OPERATOR(float, int)

CIE_INSTANTIATE_PENALTY_OPERATOR(double, int)

#undef CIE_INSTANTIATE_PENALTY_OPERATOR


} // namespace cie::linalg
