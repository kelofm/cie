// --- Linalg Includes ---
#include "packages/solvers/inc/IterativeSolver.hpp"
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/SYCLSpace.hpp"


namespace cie::linalg {


template <LinalgSpaceLike TS>
IterativeSolver<TS>::IterativeSolver(Ref<const Status> rConfiguration)
    : LoggedOperator<TS>() {
        this->configure(rConfiguration);
}


template <LinalgSpaceLike TS>
IterativeSolver<TS>::IterativeSolver(
    Target target,
    std::optional<std::size_t> iterationLimit)
        : LoggedOperator<TS>(),
          _target(target),
          _iterationLimit(iterationLimit) {
            this->streamLogger()->configureLinearSystem(_target);
}


template <LinalgSpaceLike TS>
typename IterativeSolver<TS>::Status IterativeSolver<TS>::configuration() const {
    return Status {
        .iterationCount = _iterationLimit,
        .absoluteResidual = _target.absoluteResidual,
        .relativeResidual = _target.relativeResidual};
}


template <LinalgSpaceLike TS>
typename IterativeSolver<TS>::Status IterativeSolver<TS>::status() const {
    return this->streamLogger()->linearSystemStatus();
}


template <LinalgSpaceLike TS>
void IterativeSolver<TS>::configure(Ref<const Status> rConfiguration) {
    _target = Target {
        .absoluteResidual = rConfiguration.absoluteResidual,
        .relativeResidual = rConfiguration.relativeResidual};
    _iterationLimit = rConfiguration.iterationCount;
    this->streamLogger()->configureLinearSystem(_target);
}


template <LinalgSpaceLike TS>
typename IterativeSolver<TS>::Target IterativeSolver<TS>::target() const {
    return _target;
}


template <LinalgSpaceLike TS>
void IterativeSolver<TS>::setTarget(Target target) {
    _target = target;
    this->streamLogger()->configureLinearSystem(_target);
}


template <LinalgSpaceLike TS>
std::optional<std::size_t> IterativeSolver<TS>::iterationLimit() const noexcept {
    return _iterationLimit;
}


template <LinalgSpaceLike TS>
void IterativeSolver<TS>::setIterationLimit(std::optional<std::size_t> iterationLimit) noexcept {
    _iterationLimit = iterationLimit;
}


template <LinalgSpaceLike TS>
void IterativeSolver<TS>::updateStatus(Ref<const Status> rStatus) {
    this->streamLogger()->submitLinearSystemStatus(rStatus);
}


#define CIE_INSTANTIATE_ITERATIVE_SOLVER(T)         \
    template class IterativeSolver<DefaultSpace<T>>;


CIE_INSTANTIATE_ITERATIVE_SOLVER(float)
CIE_INSTANTIATE_ITERATIVE_SOLVER(double)


#undef CIE_INSTANTIATE_ITERATIVE_SOLVER


#ifdef CIE_ENABLE_SYCL

template class IterativeSolver<SYCLSpace<float>>;
template class IterativeSolver<SYCLSpace<double>>;

#endif

} // namespace cie::linalg
