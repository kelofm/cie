#pragma once

// --- Linalg Includes ---
#include "packages/io/inc/ConvergenceTarget.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>


namespace cie::linalg {


/// @brief Configuration of an Eisenstat-Walker forcing term.
template <class TScalar>
struct EisenstatWalkerConfiguration {
    /// Forcing term used for the first outer iteration.
    TScalar initial = TScalar(5e-1);

    /// Exponent of the residual ratio.
    TScalar alpha = TScalar(2);

    /// Scaling factor of the residual ratio.
    TScalar gamma = TScalar(9e-1);

    /// Lower bound of the forcing term.
    TScalar minimum = TScalar(1e-2);

    /// Upper bound of the forcing term.
    TScalar maximum = TScalar(9e-1);

    /// Scale applied to the parent residual when constructing the child target.
    TScalar referenceScale = TScalar(1);

    /// Prevent the forcing term from shrinking too abruptly.
    bool safeguard = true;
}; // struct EisenstatWalkerConfiguration


/// @brief Eisenstat-Walker choice-2 forcing term with safeguards.
template <class TScalar>
class EisenstatWalker {
public:
    explicit EisenstatWalker(EisenstatWalkerConfiguration<TScalar> configuration = {})
        : _configuration(configuration)
    {}

    [[nodiscard]] const EisenstatWalkerConfiguration<TScalar>& configuration() const noexcept {
        return _configuration;
    }

    [[nodiscard]] TScalar initial() const noexcept {
        return this->clamp(_configuration.initial);
    }

    /// @brief Compute the forcing term for the next outer iteration.
    /// @param currentResidual Norm of the current outer residual.
    /// @param previousResidual Norm of the previous outer residual.
    /// @param previousForcingTerm Forcing term used for the previous inner solve.
    [[nodiscard]] TScalar update(
        TScalar currentResidual,
        TScalar previousResidual,
        TScalar previousForcingTerm) const {
            if (!(TScalar(0) < previousResidual))
                return this->clamp(_configuration.initial);

            const TScalar ratio = currentResidual / previousResidual;
            TScalar eta = _configuration.gamma * std::pow(ratio, _configuration.alpha);

            if (_configuration.safeguard) {
                const TScalar lowerBound = _configuration.gamma
                    * std::pow(previousForcingTerm, _configuration.alpha);
                eta = std::max(eta, lowerBound);
            }
            return this->clamp(eta);
    }

    /// @brief Construct a child target from a forcing term and the parent residual.
    [[nodiscard]] ConvergenceTarget<TScalar> target(
        TScalar forcingTerm,
        TScalar parentResidual) const {
            ConvergenceTarget<TScalar> target;
            target.relativeResidual = this->clamp(forcingTerm);
            target.referenceResidual = _configuration.referenceScale * parentResidual;
            return target;
    }

private:
    [[nodiscard]] TScalar clamp(TScalar value) const noexcept {
        return std::clamp(
            value,
            std::min(_configuration.minimum, _configuration.maximum),
            std::max(_configuration.minimum, _configuration.maximum));
    }

    EisenstatWalkerConfiguration<TScalar> _configuration;
}; // class EisenstatWalker


} // namespace cie::linalg
