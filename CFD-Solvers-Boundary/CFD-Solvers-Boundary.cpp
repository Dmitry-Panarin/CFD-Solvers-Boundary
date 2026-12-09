#include "numerics/rk4.hpp"

#include "boundary_layer/blasius.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {

using cfd::numerics::State;
using cfd::numerics::rk4_step;

bool check_rk4()
{
    const auto exponential = [](double, const State<1>& y) -> State<1> {
        return {y[0]};
    };
    // State = {position, velocity}; exact solution = {cos(t), -sin(t)}.
    const auto oscillator = [](double, const State<2>& y) -> State<2> {
        return {y[1], -y[0]};
    };
    const auto nonautonomous = [](double t, const State<1>&) -> State<1> {
        return {t};
    };
    const auto integrate = []<std::size_t N>(auto&& derivative, State<N> y,
                                            double h, int steps) {
        // Compute time from the index to avoid accumulated time drift.
        for (int i = 0; i < steps; ++i) {
            y = rk4_step(derivative, static_cast<double>(i) * h, y, h);
        }
        return y;
    };
    bool passed = true;
    double previous_exp_error = 0.0;
    double previous_osc_error = 0.0;
    std::cout << std::scientific << std::setprecision(12);
    std::cout << "Endpoint t = 1; oscillator error uses the infinity norm.\n";
    for (int steps : {10, 20, 40}) {
        const double h = 1.0 / static_cast<double>(steps);
        const auto exp_y = integrate(exponential, State<1>{1.0}, h, steps);
        const auto osc_y = integrate(oscillator, State<2>{1.0, 0.0}, h, steps);
        const auto time_y = integrate(nonautonomous, State<1>{0.0}, h, steps);
        const double exp_error = std::abs(exp_y[0] - std::exp(1.0));
        const double position_error = std::abs(osc_y[0] - std::cos(1.0));
        const double velocity_error = std::abs(osc_y[1] + std::sin(1.0));
        const double osc_error = std::max(position_error, velocity_error);
        const double time_error = std::abs(time_y[0] - 0.5);
        std::cout << "h=" << h << "\n"
                  << "  exponential: y=" << exp_y[0] << " error=" << exp_error << "\n"
                  << "  oscillator: y=" << osc_y[0] << " velocity=" << osc_y[1]
                  << " position_error=" << position_error
                  << " velocity_error=" << velocity_error << "\n"
                  << "  nonautonomous: y=" << time_y[0] << " error=" << time_error << "\n";
        passed = passed && std::isfinite(exp_error) && exp_error < 3.0e-6
                        && std::isfinite(osc_error) && osc_error < 1.0e-6
                        && std::isfinite(time_error) && time_error < 1.0e-14;
        if (steps != 10) {
            const double exp_order = std::log2(previous_exp_error / exp_error);
            const double osc_order = std::log2(previous_osc_error / osc_error);
            std::cout << "  exponential ratio=" << previous_exp_error / exp_error
                      << " order=" << exp_order << "\n"
                      << "  oscillator ratio=" << previous_osc_error / osc_error
                      << " order=" << osc_order << "\n";
            passed = passed && std::isfinite(exp_order) && exp_order > 3.8 && exp_order < 4.2
                            && std::isfinite(osc_order) && osc_order > 3.8 && osc_order < 4.2;
        }
        previous_exp_error = exp_error;
        previous_osc_error = osc_error;
    }
    // Check input preservation, a zero step, and a backward step.
    const State<1> initial{1.0};
    const auto forward = rk4_step(exponential, 0.0, initial, 0.1);
    const auto unchanged = rk4_step(exponential, 0.0, initial, 0.0);
    const auto backward = rk4_step(exponential, 0.1, forward, -0.1);
    const bool extra_passed = initial[0] == 1.0 && unchanged == initial
                          && std::abs(backward[0] - 1.0) < 2.0e-8;
    passed = passed && extra_passed;
    std::cout << "Input preservation, zero step, backward step: "
              << (extra_passed ? "PASS" : "FAIL") << "\n";
    return passed;
}

bool check_blasius()
{
    using cfd::boundary_layer::blasius_rhs;
    const State<3> sample{1.0, 2.0, 3.0};
    const State<3> wall{0.0, 0.0, 0.5};
    const State<3> zero{};
    const bool sample_passed = blasius_rhs(0.0, sample) == State<3>{2.0, 3.0, -3.0};
    const bool wall_passed = blasius_rhs(0.0, wall) == State<3>{0.0, 0.5, 0.0};
    const bool zero_passed = blasius_rhs(0.0, zero) == zero;
    const bool autonomy_passed = blasius_rhs(7.0, sample) == blasius_rhs(0.0, sample);
    const bool rhs_passed = sample_passed && wall_passed && zero_passed && autonomy_passed;
    std::cout << "Blasius RHS {1, 2, 3}: " << (sample_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius RHS {0, 0, 0.5}: " << (wall_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius RHS zero: " << (zero_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius autonomy: " << (autonomy_passed ? "PASS" : "FAIL") << "\n";
    // Reference values from a hand evaluation of the four RK4 stages.
    const auto blasius_next = rk4_step(blasius_rhs, 0.0, wall, 0.1);
    const State<3> expected{0.0025, 0.049998958333333333, 0.4999583359375};
    bool step_passed = true;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        step_passed = step_passed && std::isfinite(blasius_next[i])
                   && std::abs(blasius_next[i] - expected[i]) < 1.0e-14;
    }
    const bool preserved = sample == State<3>{1.0, 2.0, 3.0}
                        && wall == State<3>{0.0, 0.0, 0.5} && zero == State<3>{};
    std::cout << "Blasius RHS cases and autonomy: " << (rhs_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius RK4 step (h=0.1): {" << blasius_next[0] << ", "
              << blasius_next[1] << ", " << blasius_next[2] << "} "
              << (step_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius input preservation: " << (preserved ? "PASS" : "FAIL") << "\n";
    return rhs_passed && step_passed && preserved;
}

bool check_blasius_integration()
{
    using namespace cfd::boundary_layer;
    const auto valid_profile = [](const IntegrationResult& result, std::size_t steps,
                                  double s, double eta_max) {
        if (result.status != IntegrationStatus::success || result.completed_steps != steps
            || result.profile.size() != steps + 1) {
            return false;
        }
        const auto& first = result.profile.front();
        if (first.eta != 0.0 || first.f != 0.0 || first.df != 0.0 || first.ddf != s
            || result.profile.back().eta != eta_max) {
            return false;
        }
        double previous_df = 0.0;
        double previous_eta = -1.0;
        for (const auto& point : result.profile) {
            if (!std::isfinite(point.eta) || !std::isfinite(point.f)
                || !std::isfinite(point.df) || !std::isfinite(point.ddf)
                || point.eta <= previous_eta || point.df < previous_df - 1.0e-12
                || point.ddf < -1.0e-12) {
                return false;
            }
            previous_eta = point.eta;
            previous_df = point.df;
        }
        return true;
    };
    const auto zero = integrate_blasius(0.0, 10.0, 1000);
    bool zero_passed = valid_profile(zero, 1000, 0.0, 10.0);
    for (const auto& point : zero.profile) {
        zero_passed = zero_passed && point.f == 0.0 && point.df == 0.0 && point.ddf == 0.0;
    }

    constexpr double s = 0.469599988;
    const auto coarse = integrate_blasius(s, 10.0, 250);
    const auto medium = integrate_blasius(s, 10.0, 500);
    const auto fine = integrate_blasius(s, 10.0, 1000);
    bool reference_passed = valid_profile(coarse, 250, s, 10.0)
                        && valid_profile(medium, 500, s, 10.0)
                        && valid_profile(fine, 1000, s, 10.0);
    bool refinement_passed = false;
    if (reference_passed) {
        for (const auto* result : {&coarse, &medium, &fine}) {
            const auto& last = result->profile.back();
            std::cout << "Blasius IVP steps=" << result->completed_steps
                      << " points=" << result->profile.size() << " f=" << last.f
                      << " df=" << last.df << " ddf=" << last.ddf
                      << " abs(df-1)=" << std::abs(last.df - 1.0) << "\n";
        }
        // Compare the entire state at shared grid points, not only the far-field slope.
        double coarse_difference = 0.0;
        double fine_difference = 0.0;
        for (std::size_t i = 0; i < coarse.profile.size(); ++i) {
            const auto& a = coarse.profile[i];
            const auto& b = medium.profile[2 * i];
            const auto& c = fine.profile[4 * i];
            coarse_difference = std::max({coarse_difference, std::abs(a.f - b.f),
                                          std::abs(a.df - b.df), std::abs(a.ddf - b.ddf)});
            fine_difference = std::max({fine_difference, std::abs(b.f - c.f),
                                        std::abs(b.df - c.df), std::abs(b.ddf - c.ddf)});
        }
        const double order = std::log2(coarse_difference / fine_difference);
        refinement_passed = std::isfinite(order) && order > 3.8 && order < 4.2;
        reference_passed = std::abs(fine.profile.back().df - 1.0) < 1.0e-7;
        std::cout << "Blasius grid differences=" << coarse_difference << ", "
                  << fine_difference << " order=" << order << "\n";
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto invalid = [](double curvature, double end, std::size_t steps) {
        const auto result = integrate_blasius(curvature, end, steps);
        return result.status == IntegrationStatus::invalid_parameters
            && result.completed_steps == 0 && result.profile.empty();
    };
    const bool invalid_passed = invalid(nan, 10.0, 10) && invalid(inf, 10.0, 10)
        && invalid(s, nan, 10) && invalid(s, inf, 10) && invalid(s, 0.0, 10)
        && invalid(s, -1.0, 10) && invalid(s, 10.0, 0)
        && invalid(s, 10.0, std::numeric_limits<std::size_t>::max())
        && invalid(s, 10.0, std::vector<SimilaritySample>{}.max_size())
        && invalid(s, std::numeric_limits<double>::denorm_min(), 2);
    const auto divergent = integrate_blasius(-1.0, 10.0, 1000);
    bool divergence_passed = divergent.status == IntegrationStatus::numerical_error
                         && divergent.completed_steps > 0 && divergent.completed_steps < 1000
                         && divergent.profile.size() == divergent.completed_steps + 1;
    for (const auto& point : divergent.profile) {
        divergence_passed = divergence_passed && std::isfinite(point.eta)
            && std::isfinite(point.f) && std::isfinite(point.df) && std::isfinite(point.ddf);
    }
    const auto overflow = integrate_blasius(std::numeric_limits<double>::max(), 10.0, 10);
    divergence_passed = divergence_passed && overflow.status == IntegrationStatus::numerical_error
                    && overflow.completed_steps == 0 && overflow.profile.size() == 1;
    std::cout << "Blasius IVP zero: " << (zero_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP reference/profile: " << (reference_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP refinement: " << (refinement_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP invalid parameters: " << (invalid_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP divergence: " << (divergence_passed ? "PASS" : "FAIL")
              << " completed_steps=" << divergent.completed_steps
              << " retained_points=" << divergent.profile.size() << "\n";
    return zero_passed && reference_passed && refinement_passed && invalid_passed && divergence_passed;
}

bool check_blasius_shooting()
{
    using namespace cfd::boundary_layer;
    const auto valid_solution = [](const ShootingResult& result, const ShootingConfig& config) {
        if (result.status != ShootingStatus::success || !result.residual
            || std::abs(*result.residual) > config.residual_tolerance
            || result.profile.size() != config.steps + 1) {
            return false;
        }
        const auto& first = result.profile.front();
        const auto& last = result.profile.back();
        bool valid = first.eta == 0.0 && first.f == 0.0 && first.df == 0.0
                  && first.ddf == result.s && last.eta == config.eta_max
                  && last.df - 1.0 == *result.residual
                  && result.history.size() == result.iterations
                  && result.integrations == result.iterations + 2;
        for (const auto& entry : result.history) {
            valid = valid && entry.s_low < entry.s && entry.s < entry.s_high
                && std::isfinite(entry.residual);
        }
        return valid;
    };
    bool grids_passed = true;
    for (std::size_t steps : {250u, 500u, 1000u}) {
        ShootingConfig config;
        config.steps = steps;
        const auto result = solve_blasius_shooting(config);
        const bool valid = valid_solution(result, config)
                        && std::abs(result.s - 0.469599988) <= 1.0e-7;
        grids_passed = grids_passed && valid;
        std::cout << "Shooting grid steps=" << steps << " s=" << result.s;
        if (result.residual) {
            std::cout << " residual=" << *result.residual;
        }
        std::cout << " iterations=" << result.iterations << " integrations=" << result.integrations
                  << " " << (valid ? "PASS" : "FAIL") << "\n";
    }
    bool domains_passed = true;
    for (int end : {4, 6, 8, 10, 12}) {
        ShootingConfig config;
        config.eta_max = static_cast<double>(end);
        config.steps = static_cast<std::size_t>(end) * 100; // h = 0.01 for every domain.
        const auto result = solve_blasius_shooting(config);
        const bool valid = valid_solution(result, config);
        domains_passed = domains_passed && valid;
        std::cout << "Shooting domain eta_max=" << end << " h=0.01 s=" << result.s;
        if (result.residual) {
            std::cout << " residual=" << *result.residual;
        }
        std::cout << " " << (valid ? "PASS" : "FAIL") << "\n";
    }
    bool table_passed = true;
    for (double s : {0.1, 0.2, 0.4, 0.6, 0.8, 1.0}) {
        const auto result = integrate_blasius(s, 10.0, 1000);
        if (result.status != IntegrationStatus::success) {
            table_passed = false;
        } else {
            std::cout << "Residual table s=" << s << " R=" << result.profile.back().df - 1.0 << "\n";
        }
    }
    ShootingConfig config;
    config.s_high = 0.2;
    const auto no_root = solve_blasius_shooting(config);
    const bool bracket_passed = no_root.status == ShootingStatus::no_sign_change
                            && no_root.integrations == 2 && no_root.iterations == 0;
    config = {};
    config.max_iterations = 1;
    const auto limited = solve_blasius_shooting(config);
    const bool limit_passed = limited.status == ShootingStatus::no_convergence
                          && limited.iterations == 1 && limited.integrations == 3;
    config = {};
    config.s_tolerance = 2.0;
    const auto narrow = solve_blasius_shooting(config);
    const bool width_passed = narrow.status == ShootingStatus::no_convergence && narrow.residual
                          && std::abs(*narrow.residual) > config.residual_tolerance;

    const auto reference = solve_blasius_shooting();
    config = {};
    config.s_low = reference.s;
    const auto low_root = solve_blasius_shooting(config);
    config = {};
    config.s_high = reference.s;
    const auto high_root = solve_blasius_shooting(config);
    const bool endpoints_passed = low_root.status == ShootingStatus::success
        && high_root.status == ShootingStatus::success && low_root.iterations == 0
        && high_root.iterations == 0 && low_root.integrations == 1 && high_root.integrations == 2
        && low_root.residual && high_root.residual
        && std::abs(*low_root.residual) <= config.residual_tolerance
        && std::abs(*high_root.residual) <= config.residual_tolerance;

    const auto invalid = [](const ShootingConfig& bad) {
        const auto result = solve_blasius_shooting(bad);
        return result.status == ShootingStatus::invalid_parameters && result.integrations == 0
            && result.iterations == 0 && result.profile.empty() && !result.residual;
    };
    bool invalid_passed = true;
    for (double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        config = {}; config.eta_max = bad;
        invalid_passed = invalid(config) && invalid_passed;
        config = {}; config.residual_tolerance = bad;
        invalid_passed = invalid(config) && invalid_passed;
        config = {}; config.s_tolerance = bad;
        invalid_passed = invalid(config) && invalid_passed;
    }
    for (double bad : {std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        config = {}; config.s_low = bad;
        invalid_passed = invalid(config) && invalid_passed;
        config = {}; config.s_high = bad;
        invalid_passed = invalid(config) && invalid_passed;
    }
    config = {}; config.s_low = config.s_high;
    invalid_passed = invalid(config) && invalid_passed;
    config = {}; config.s_low = 2.0;
    invalid_passed = invalid(config) && invalid_passed;
    config = {}; config.steps = 0;
    invalid_passed = invalid(config) && invalid_passed;
    config = {}; config.steps = std::numeric_limits<std::size_t>::max();
    invalid_passed = invalid(config) && invalid_passed;
    config = {}; config.eta_max = std::numeric_limits<double>::denorm_min();
    invalid_passed = invalid(config) && invalid_passed;
    config = {}; config.max_iterations = 0;
    invalid_passed = invalid(config) && invalid_passed;

    config = {}; config.s_low = -1.0;
    const auto failed_low = solve_blasius_shooting(config);
    config = {}; config.s_high = std::numeric_limits<double>::max();
    const auto failed_high = solve_blasius_shooting(config);
    const bool numerical_passed = failed_low.status == ShootingStatus::numerical_error
        && failed_low.integrations == 1 && !failed_low.residual && failed_low.profile.empty()
        && failed_high.status == ShootingStatus::numerical_error && failed_high.integrations == 2
        && failed_high.residual && !failed_high.profile.empty() && failed_high.s == config.s_low;
    std::cout << "Shooting checks: grids=" << grids_passed << " domains=" << domains_passed
              << " table=" << table_passed << " no_sign_change=" << bracket_passed
              << " iteration_limit=" << limit_passed << " width_not_success=" << width_passed
              << " endpoint_roots=" << endpoints_passed << " invalid=" << invalid_passed
              << " numerical_error=" << numerical_passed << " (1=PASS)\n";
    return grids_passed && domains_passed && table_passed && bracket_passed && limit_passed
        && width_passed && endpoints_passed && invalid_passed && numerical_passed;
}

} // namespace

int main()
{
    const bool rk4_passed = check_rk4();
    const bool blasius_passed = check_blasius();
    const bool integration_passed = check_blasius_integration();
    const bool shooting_passed = check_blasius_shooting();
    const bool passed = rk4_passed && blasius_passed && integration_passed && shooting_passed;
    std::cout << (passed ? "All checks passed.\n" : "Checks failed.\n");
    return passed ? 0 : 1;
}
