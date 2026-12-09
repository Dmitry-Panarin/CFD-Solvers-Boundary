#pragma once

#include "../numerics/rk4.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace cfd::boundary_layer {

struct SimilaritySample {
    double eta;
    double f;
    double df;
    double ddf;
};

enum class IntegrationStatus {
    success,
    invalid_parameters,
    numerical_error
};

struct IntegrationResult {
    std::vector<SimilaritySample> profile;
    IntegrationStatus status = IntegrationStatus::invalid_parameters;
    std::size_t completed_steps = 0;
};

// Success means completion of the IVP, not satisfaction of a far-field condition.
// Invalid parameters yield an empty profile; numerical errors retain the finite prefix.
// Allocation failures propagate as standard library exceptions.
[[nodiscard]] IntegrationResult integrate_blasius(double s, double eta_max, std::size_t steps);

struct ShootingConfig {
    double eta_max = 10.0;
    std::size_t steps = 1000;
    double s_low = 0.1;
    double s_high = 1.0;
    double residual_tolerance = 1.0e-10;
    double s_tolerance = 1.0e-12;
    std::size_t max_iterations = 100;
};

enum class ShootingStatus {
    success,
    invalid_parameters,
    no_sign_change,
    numerical_error,
    no_convergence
};

struct ShootingIteration {
    double s_low;
    double s_high;
    double s;
    double residual;
};

struct ShootingResult {
    double s = 0.0;
    std::vector<SimilaritySample> profile;
    std::optional<double> residual;
    std::size_t iterations = 0;
    std::size_t integrations = 0;
    ShootingStatus status = ShootingStatus::invalid_parameters;
    std::vector<ShootingIteration> history;
};

// s, profile and residual describe the last successful IVP evaluation, if any.
// iterations counts attempted midpoints; history contains only finite midpoint evaluations.
// Endpoint roots require zero bisection iterations. Allocation failures propagate.
[[nodiscard]] ShootingResult solve_blasius_shooting(const ShootingConfig& config = {});

struct TopferConfig {
    double xi_max = 10.0;
    std::size_t steps = 1000;
    double decay_tolerance = 1.0e-10;
};

enum class TopferStatus {
    success,
    invalid_parameters,
    numerical_error,
    insufficient_domain
};

struct TopferResult {
    double s = 0.0;
    double A = 0.0;
    double a = 0.0;
    std::vector<SimilaritySample> profile;
    double eta_max = 0.0;
    double auxiliary_ddf_end = 0.0;
    TopferStatus status = TopferStatus::invalid_parameters;
    std::size_t integrations = 0;
};

// Exactly one auxiliary IVP for valid input. Success additionally requires
// |g''(xi_max)| <= decay_tolerance; this is a diagnostic, not an error bound.
// insufficient_domain retains the scaled profile for inspection.
// Invalid or numerical failures return an empty profile. Allocation failures propagate.
[[nodiscard]] TopferResult solve_blasius_topfer(const TopferConfig& config = {});

// Blasius equation: f''' + f * f'' = 0 (no factor of 0.5).
// State components are {f, f', f''}; the system is autonomous.
[[nodiscard]] inline numerics::State<3> blasius_rhs(
    double /* eta */, const numerics::State<3>& state)
{
    return {state[1], state[2], -state[0] * state[2]};
}

} // namespace cfd::boundary_layer
