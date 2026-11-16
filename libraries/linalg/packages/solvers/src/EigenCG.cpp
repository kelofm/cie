// --- External Includes ---
#include "Eigen/Sparse"
#include "Eigen/IterativeLinearSolvers"

// --- Linalg Includes ---
#include "packages/solvers/inc/EigenCG.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"
#include "packages/logging/inc/LoggerSingleton.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <variant>
#include <format>
#include <optional>


namespace cie::linalg {


template <class T, class I>
struct EigenCG<T,I>::Impl {
    using EigenMatrix = Eigen::SparseMatrix<T,Eigen::RowMajor,I>;

    using EigenAdaptor = Eigen::Map<const EigenMatrix>;

    std::variant<
        Eigen::ConjugateGradient<
            EigenMatrix,
            Eigen::Lower | Eigen::Upper,
            Eigen::IdentityPreconditioner>,
        Eigen::ConjugateGradient<
            EigenMatrix,
            Eigen::Lower | Eigen::Upper,
            Eigen::DiagonalPreconditioner<T>>
    > solver;

    std::vector<T> buffer;

    std::size_t maxIterations;

    T relativeResidual;

    OptionalRef<mp::ThreadPoolBase> maybeThreads;

    Verbosity verbosity;
}; // struct Impl


template <class T, class I>
EigenCG<T,I>::EigenCG(EigenCG&&) noexcept = default;


template <class T, class I>
EigenCG<T,I>& EigenCG<T,I>::operator=(EigenCG&&) noexcept = default;


template <class T, class I>
EigenCG<T,I>::~EigenCG() = default;


template <class T, class I>
EigenCG<T,I>::EigenCG(
    CSRView<const T,const I> lhs,
    I maxIterations,
    T relativeResidual,
    std::string_view preconditionerName,
    Verbosity verbosity,
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads)
        :   IterativeSolver<DefaultSpace<T>>(typename EigenCG::Status {
                .iterationCount = static_cast<std::size_t>(maxIterations),
                .relativeResidual = relativeResidual}),
            _pImpl(new Impl) {
            typename Impl::EigenAdaptor lhsAdaptor(
                lhs.rowCount(),
                lhs.columnCount(),
                lhs.entries().size(),
                lhs.rowExtents().data(),
                lhs.columnIndices().data(),
                lhs.entries().data());
            if (preconditionerName == "identity") {
                CIE_BEGIN_EXCEPTION_TRACING
                    _pImpl->solver.template emplace<Eigen::ConjugateGradient<
                        typename Impl::EigenMatrix,
                        Eigen::Lower | Eigen::Upper,
                        Eigen::IdentityPreconditioner>>();
                CIE_END_EXCEPTION_TRACING
            } else if (preconditionerName == "diagonal") {
                CIE_BEGIN_EXCEPTION_TRACING
                    _pImpl->solver.template emplace<Eigen::ConjugateGradient<
                        typename Impl::EigenMatrix,
                        Eigen::Lower | Eigen::Upper,
                        Eigen::DiagonalPreconditioner<T>>>();
                CIE_END_EXCEPTION_TRACING
            } else
                CIE_THROW(
                    Exception,
                    std::format(
                        "unsupported preconditioner \"{}\"",
                        preconditionerName))

            CIE_BEGIN_EXCEPTION_TRACING
                std::visit(
                    [lhsAdaptor, maxIterations, relativeResidual] (auto& rSolver) {
                        rSolver.setMaxIterations(maxIterations);
                        if (T(0) < relativeResidual)
                            rSolver.setTolerance(relativeResidual);
                        rSolver.compute(lhsAdaptor);},
                    _pImpl->solver);
            CIE_END_EXCEPTION_TRACING

            _pImpl->buffer.resize(lhs.rowCount(), T(0));
            _pImpl->maxIterations = static_cast<std::size_t>(maxIterations);
            _pImpl->relativeResidual = relativeResidual;
            _pImpl->maybeThreads = rMaybeThreads;
            _pImpl->verbosity = verbosity;
}


template <class T, class I>
EigenCG<T,I>::EigenCG(
    CSRView<const T,const I> lhs,
    Target target,
    I maxIterations,
    std::string_view preconditionerName,
    Verbosity verbosity,
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads)
        : EigenCG(
            lhs,
            maxIterations,
            target.relativeResidual.value_or(T(0)),
            preconditionerName,
            verbosity,
            rMaybeThreads) {
                this->setTarget(target);
}


template <class T, class I>
void EigenCG<T,I>::product(
    typename Space::Value inScale,
    typename Space::ConstVectorView in,
    typename Space::Value outScale,
    typename Space::VectorView out) {
        CIE_BEGIN_EXCEPTION_TRACING
            std::optional<utils::LogBlock> maybeLogBlock;
            if (Verbosity::Termination <= _pImpl->verbosity)
                maybeLogBlock.emplace("EigenCG", utils::LoggerSingleton::get());

            using EigenSpan        = Eigen::Map<const Eigen::Matrix<T,Eigen::Dynamic,1>>;
            using EigenMutableSpan = Eigen::Map<Eigen::Matrix<T,Eigen::Dynamic,1>>;

            const DefaultSpace<T> space(_pImpl->maybeThreads);
            const T rhsNorm = std::sqrt(std::max(T(0), space.innerProduct(in, in)));

            // A zero right hand side has a zero solution for nonsingular systems.
            if (!(T(0) < rhsNorm)) {
                if (inScale == static_cast<T>(0))
                    space.fill(out, T(0));
                else
                    space.scale(out, inScale);

                const Status status {
                    .iterationCount = std::size_t(0),
                    .absoluteResidual = T(0),
                    .relativeResidual = T(0),
                    .termination = TerminationReason::Exact};
                this->updateStatus(status);
                this->streamLogger()->report(
                    StatusReportType::Termination,
                    _pImpl->verbosity);
                return;
            }

            const Target target = this->target();
            const std::size_t maxIterations = this->iterationLimit().value_or(_pImpl->maxIterations);

            // Translate the target to Eigen's relative residual convention (||r|| / ||b||).
            std::optional<T> absoluteTarget;
            if (target.absoluteResidual.has_value() && T(0) < target.absoluteResidual.value())
                absoluteTarget = target.absoluteResidual.value();

            if (target.relativeResidual.has_value() && T(0) < target.relativeResidual.value()) {
                const T reference = target.referenceResidual.value_or(rhsNorm);
                const T relativeAbsolute = target.relativeResidual.value() * reference;
                absoluteTarget = absoluteTarget.has_value()
                    ? std::max(absoluteTarget.value(), relativeAbsolute)
                    : relativeAbsolute;
            }

            std::optional<T> maybeTolerance;
            if (absoluteTarget.has_value() && T(0) < absoluteTarget.value())
                maybeTolerance = absoluteTarget.value() / rhsNorm;

            EigenSpan inAdaptor(in.data(), in.size(), 1);
            EigenMutableSpan bufferAdaptor(_pImpl->buffer.data(), _pImpl->buffer.size(), 1);
            EigenMutableSpan outAdaptor(out.data(), out.size(), 1);

            Status status {
                .iterationCount   = {},
                .absoluteResidual = {},
                .relativeResidual = T(1)};
            this->updateStatus(status);
            this->streamLogger()->report(
                StatusReportType::Iteration,
                _pImpl->verbosity);

            std::size_t iterations = 0;
            T error = 0;
            std::visit(
                [&] (auto& rSolver) {
                    rSolver.setMaxIterations(static_cast<I>(maxIterations));
                    if (maybeTolerance.has_value())
                        rSolver.setTolerance(maybeTolerance.value());
                    else if (T(0) < _pImpl->relativeResidual)
                        rSolver.setTolerance(_pImpl->relativeResidual);

                    if (inScale == static_cast<T>(0)) {
                        outAdaptor = rSolver.solve(inAdaptor);
                        space.scale(out, outScale);
                    } else {
                        space.scale(out, inScale);
                        bufferAdaptor = rSolver.solve(inAdaptor);
                        space.add(out, _pImpl->buffer, outScale);
                    }

                    iterations = static_cast<std::size_t>(rSolver.iterations());
                    error = rSolver.error();
                },
                _pImpl->solver);

            const T absoluteResidual = error * rhsNorm;
            const T reference = target.referenceResidual.value_or(rhsNorm);
            status = Status {
                .iterationCount = iterations,
                .absoluteResidual = absoluteResidual,
                .relativeResidual = relativeResidual(absoluteResidual, reference)};
            status.termination = targetSatisfied(
                status.absoluteResidual,
                status.relativeResidual,
                target,
                this->streamLogger()->scalarComparison())
                    ? TerminationReason::TargetReached
                    : TerminationReason::IterationLimit;

            this->updateStatus(status);
            this->streamLogger()->report(
                StatusReportType::Termination,
                _pImpl->verbosity);
        CIE_END_EXCEPTION_TRACING
}


#define CIE_INSTANTIATE_EIGEN_CG(T, I) template class EigenCG<T,I>;

CIE_INSTANTIATE_EIGEN_CG(float, int)
CIE_INSTANTIATE_EIGEN_CG(double, int)

#undef CIE_INSTANTIATE_EIGEN_CG


} // namespace cie::linalg
