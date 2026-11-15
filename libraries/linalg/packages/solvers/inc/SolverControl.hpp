#pragma once

// --- Linalg Includes ---
#include "packages/io/inc/ConvergenceTarget.hpp"
#include "packages/io/inc/StatusStream.hpp"
#include "packages/solvers/inc/LinalgSpace.hpp"


namespace cie::linalg {


/// @brief Capability interface for operators whose convergence target can be controlled by a parent solver.
/// @details Direct solvers and fixed-work smoothers do not implement this interface. They are treated as
///          exact or fixed-work operators by their parents.
template <LinalgSpaceLike TSpace>
class SolverControl {
public:
    using Space = TSpace;

    using Scalar = typename TSpace::Value;

    using Target = ConvergenceTarget<Scalar>;

    using Status = typename StatusStream<Scalar>::Status;

    virtual ~SolverControl() = default;

    /// @brief Current convergence target of the solver.
    [[nodiscard]] virtual Target target() const = 0;

    /// @brief Override the convergence target for subsequent solves.
    /// @note The target applies to subsequent calls on this solver instance and is not
    ///       intended to be mutated concurrently.
    virtual void setTarget(Target target) = 0;

    /// @brief Current convergence status of the solver.
    [[nodiscard]] virtual Status status() const = 0;
}; // class SolverControl


} // namespace cie::linalg
