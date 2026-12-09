#include "numerics/rk4.hpp"

#include "boundary_layer/blasius.hpp"

#include <algorithm>
#include <array>
#include <chrono>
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

bool check_blasius_topfer()
{
    using namespace cfd::boundary_layer;
    constexpr double reference = 0.469599988;
    const TopferConfig config;
    const auto result = solve_blasius_topfer(config);
    // An independent IVP in the checker verifies every transformed component.
    // This additional check is not part of the one-integration solver.
    const auto auxiliary = integrate_blasius(1.0, config.xi_max, config.steps);
    bool profile_passed = result.status == TopferStatus::success && result.integrations == 1
        && result.profile.size() == config.steps + 1
        && auxiliary.status == IntegrationStatus::success;
    if (profile_passed) {
        const double A = auxiliary.profile.back().df;
        const double a = 1.0 / std::sqrt(A);
        const double a2 = a * a;
        const double a3 = a2 * a;
        profile_passed = result.A == A && result.a == a && result.s == a3
            && result.eta_max == config.xi_max / a
            && result.auxiliary_ddf_end == auxiliary.profile.back().ddf;
        double previous_eta = -1.0;
        double previous_f = 0.0;
        double previous_df = 0.0;
        for (std::size_t i = 0; i < result.profile.size(); ++i) {
            const auto& actual = result.profile[i];
            const auto& source = auxiliary.profile[i];
            // These indices label corresponding auxiliary and transformed points,
            // not points of two independently integrated physical profiles.
            profile_passed = profile_passed && actual.eta == source.eta / a
                && actual.f == a * source.f && actual.df == a2 * source.df
                && actual.ddf == a3 * source.ddf
                && std::isfinite(actual.eta) && std::isfinite(actual.f)
                && std::isfinite(actual.df) && std::isfinite(actual.ddf)
                && actual.eta > previous_eta && actual.f >= previous_f - 1.0e-12
                && actual.df >= previous_df - 1.0e-12 && actual.ddf >= -1.0e-12;
            previous_eta = actual.eta;
            previous_f = actual.f;
            previous_df = actual.df;
        }
        const auto& first = result.profile.front();
        profile_passed = profile_passed && first.eta == 0.0 && first.f == 0.0
            && first.df == 0.0 && first.ddf == result.s
            && std::abs(result.profile.back().df - 1.0) < 1.0e-14
            && std::abs(result.s - reference) <= 1.0e-7;
    }
    std::array<double, 3> grid_s{};
    bool grids_passed = true;
    std::size_t grid_index = 0;
    for (std::size_t steps : {250u, 500u, 1000u}) {
        TopferConfig grid;
        grid.steps = steps;
        const auto computed = solve_blasius_topfer(grid);
        grid_s[grid_index++] = computed.s;
        grids_passed = grids_passed && computed.status == TopferStatus::success
            && computed.integrations == 1 && std::abs(computed.s - reference) <= 1.0e-7;
        std::cout << "Topfer grid steps=" << steps << " s=" << computed.s
                  << " error=" << std::abs(computed.s - reference)
                  << " A=" << computed.A << " a=" << computed.a
                  << " eta_max=" << computed.eta_max << "\n";
    }
    const double grid_order = std::log2(std::abs(grid_s[0] - grid_s[1])
                                    / std::abs(grid_s[1] - grid_s[2]));
    grids_passed = grids_passed && std::isfinite(grid_order) && grid_order > 3.8 && grid_order < 4.2;
    std::cout << "Topfer grid order=" << grid_order << "\n";
    bool domains_passed = true;
    for (int end : {4, 6, 8, 10, 12}) {
        TopferConfig domain;
        domain.xi_max = static_cast<double>(end);
        domain.steps = static_cast<std::size_t>(end) * 100;
        const auto computed = solve_blasius_topfer(domain);
        const auto expected_status = std::abs(computed.auxiliary_ddf_end) <= domain.decay_tolerance
                                   ? TopferStatus::success : TopferStatus::insufficient_domain;
        domains_passed = domains_passed && computed.status == expected_status
            && computed.integrations == 1 && computed.profile.size() == domain.steps + 1;
        std::cout << "Topfer domain xi_max=" << end << " h_xi=0.01 s=" << computed.s
                  << " error=" << std::abs(computed.s - reference)
                  << " eta_max=" << computed.eta_max << " gddf_end=" << computed.auxiliary_ddf_end
                  << " status=" << (computed.status == TopferStatus::success ? "success" : "insufficient_domain")
                  << "\n";
    }
    const auto invalid = [](const TopferConfig& bad) {
        const auto computed = solve_blasius_topfer(bad);
        return computed.status == TopferStatus::invalid_parameters
            && computed.integrations == 0 && computed.profile.empty();
    };
    bool invalid_passed = true;
    for (double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        TopferConfig bad_config;
        bad_config.xi_max = bad;
        invalid_passed = invalid(bad_config) && invalid_passed;
        bad_config = {}; bad_config.decay_tolerance = bad;
        invalid_passed = invalid(bad_config) && invalid_passed;
    }
    TopferConfig bad;
    bad.steps = 0;
    invalid_passed = invalid(bad) && invalid_passed;
    bad = {}; bad.steps = std::numeric_limits<std::size_t>::max();
    invalid_passed = invalid(bad) && invalid_passed;
    bad = {}; bad.xi_max = std::numeric_limits<double>::denorm_min();
    invalid_passed = invalid(bad) && invalid_passed;
    bad = {}; bad.xi_max = 1.0;
    const auto short_domain = solve_blasius_topfer(bad);
    const bool short_passed = short_domain.status == TopferStatus::insufficient_domain
        && short_domain.integrations == 1 && short_domain.profile.size() == bad.steps + 1
        && std::abs(short_domain.profile.back().df - 1.0) < 1.0e-14
        && std::abs(short_domain.auxiliary_ddf_end) > bad.decay_tolerance;
    bad = {}; bad.xi_max = 1.0e100; bad.steps = 1;
    const auto failed = solve_blasius_topfer(bad);
    const bool numerical_passed = failed.status == TopferStatus::numerical_error
        && failed.integrations == 1 && failed.profile.empty();
    const auto shooting = solve_blasius_shooting();
    const bool comparison_passed = shooting.status == ShootingStatus::success
        && result.status == TopferStatus::success && std::abs(shooting.s - result.s) < 1.0e-7;
    std::cout << "Shooting vs Topfer |delta_s|=" << std::abs(shooting.s - result.s) << "\n";
#ifdef NDEBUG
    // Time complete solver calls, including result construction, but no console I/O.
    // Warm up both methods; alternate their measurement order to reduce ordering bias.
    const auto warm_shooting = solve_blasius_shooting();
    const auto warm_topfer = solve_blasius_topfer();
    bool timing_passed = warm_shooting.status == ShootingStatus::success
                     && warm_topfer.status == TopferStatus::success;
    std::array<double, 31> shooting_times{};
    std::array<double, 31> topfer_times{};
    for (std::size_t i = 0; i < shooting_times.size(); ++i) {
        const auto time_shooting = [&] {
            const auto start = std::chrono::steady_clock::now();
            const auto computed = solve_blasius_shooting();
            const auto stop = std::chrono::steady_clock::now();
            shooting_times[i] = std::chrono::duration<double, std::micro>(stop - start).count();
            timing_passed = timing_passed && computed.status == ShootingStatus::success
                && computed.s == shooting.s && computed.profile.size() == 1001;
        };
        const auto time_topfer = [&] {
            const auto start = std::chrono::steady_clock::now();
            const auto computed = solve_blasius_topfer();
            const auto stop = std::chrono::steady_clock::now();
            topfer_times[i] = std::chrono::duration<double, std::micro>(stop - start).count();
            timing_passed = timing_passed && computed.status == TopferStatus::success
                && computed.s == result.s && computed.profile.size() == 1001;
        };
        if (i % 2 == 0) { time_shooting(); time_topfer(); }
        else { time_topfer(); time_shooting(); }
    }
    std::sort(shooting_times.begin(), shooting_times.end());
    std::sort(topfer_times.begin(), topfer_times.end());
    std::cout << "Release benchmark (31 runs, microseconds; destruction excluded):\n"
              << "Shooting eta_max=10 steps=1000 s=" << shooting.s
              << " error=" << std::abs(shooting.s - reference)
              << " integrations=" << shooting.integrations << " median_us=" << shooting_times[15] << "\n"
              << "Topfer xi_max=10 steps=1000 eta_max=" << result.eta_max << " s=" << result.s
              << " error=" << std::abs(result.s - reference)
              << " integrations=" << result.integrations << " median_us=" << topfer_times[15]
              << " ratio=" << shooting_times[15] / topfer_times[15] << "\n";
#else
    const bool timing_passed = true;
#endif
    std::cout << "Topfer checks: profile=" << profile_passed << " grids=" << grids_passed
              << " domains=" << domains_passed << " invalid=" << invalid_passed
              << " insufficient_domain=" << short_passed << " numerical=" << numerical_passed
              << " comparison=" << comparison_passed << " timing=" << timing_passed << " (1=PASS)\n";
    return profile_passed && grids_passed && domains_passed && invalid_passed && short_passed
        && numerical_passed && comparison_passed && timing_passed;
}

} // namespace

int main()
{
    const bool rk4_passed = check_rk4();
    const bool blasius_passed = check_blasius();
    const bool integration_passed = check_blasius_integration();
    const bool shooting_passed = check_blasius_shooting();
    const bool topfer_passed = check_blasius_topfer();
    const bool passed = rk4_passed && blasius_passed && integration_passed && shooting_passed && topfer_passed;
    std::cout << (passed ? "All checks passed.\n" : "Checks failed.\n");
    return passed ? 0 : 1;
}
