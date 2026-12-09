#include "blasius.hpp"

#include <cmath>
#include <numeric>
#include <utility>

namespace cfd::boundary_layer {

IntegrationResult integrate_blasius(double s, double eta_max, std::size_t steps)
{
    IntegrationResult result;
    // Проверка до прибавления единицы исключает переполнение числа точек.
    if (!std::isfinite(s) || !std::isfinite(eta_max) || eta_max <= 0.0
        || steps == 0 || steps >= result.profile.max_size()) {
        return result;
    }
    const double h = eta_max / static_cast<double>(steps);
    if (!std::isfinite(h) || h <= 0.0) {
        return result;
    }

    result.profile.reserve(steps + 1);
    numerics::State<3> state{0.0, 0.0, s};
    result.profile.push_back({0.0, state[0], state[1], state[2]});
    for (std::size_t i = 0; i < steps; ++i) {
        const double eta = result.profile.back().eta;
        const double next_eta = (i + 1 == steps) ? eta_max : static_cast<double>(i + 1) * h;
        const auto next = numerics::rk4_step(blasius_rhs, eta, state, h);
        if (!std::isfinite(next_eta) || next_eta <= eta
            || !std::isfinite(next[0]) || !std::isfinite(next[1]) || !std::isfinite(next[2])) {
            result.status = IntegrationStatus::numerical_error;
            return result;
        }
        result.profile.push_back({next_eta, next[0], next[1], next[2]});
        state = next;
        ++result.completed_steps;
    }
    result.status = IntegrationStatus::success;
    return result;
}

ShootingResult solve_blasius_shooting(const ShootingConfig& config)
{
    ShootingResult result;
    if (!std::isfinite(config.eta_max) || config.eta_max <= 0.0
        || config.steps == 0 || config.steps >= result.profile.max_size()
        || !std::isfinite(config.s_low) || !std::isfinite(config.s_high)
        || config.s_low >= config.s_high
        || !std::isfinite(config.residual_tolerance) || config.residual_tolerance <= 0.0
        || !std::isfinite(config.s_tolerance) || config.s_tolerance <= 0.0
        || config.max_iterations == 0) {
        return result;
    }
    const double h = config.eta_max / static_cast<double>(config.steps);
    if (!std::isfinite(h) || h <= 0.0) {
        return result;
    }
    // При неудачной пробе сохраняем согласованные данные последнего успешного расчёта.
    const auto evaluate = [&](double s) {
        ++result.integrations;
        auto integration = integrate_blasius(s, config.eta_max, config.steps);
        if (integration.status != IntegrationStatus::success) {
            result.status = ShootingStatus::numerical_error;
            return false;
        }
        const double residual = integration.profile.back().df - 1.0;
        if (!std::isfinite(residual)) {
            result.status = ShootingStatus::numerical_error;
            return false;
        }
        result.s = s;
        result.residual = residual;
        result.profile = std::move(integration.profile);
        return true;
    };
    const auto converged = [&] {
        if (std::abs(*result.residual) <= config.residual_tolerance) {
            result.status = ShootingStatus::success;
            return true;
        }
        return false;
    };
    double low = config.s_low;
    double high = config.s_high;
    if (!evaluate(low) || converged()) {
        return result;
    }
    double low_residual = *result.residual;
    if (!evaluate(high) || converged()) {
        return result;
    }
    if (std::signbit(low_residual) == std::signbit(*result.residual)) {
        result.status = ShootingStatus::no_sign_change;
        return result;
    }
    result.status = ShootingStatus::no_convergence;
    while (result.iterations < config.max_iterations) {
        const double midpoint = std::midpoint(low, high);
        if (midpoint == low || midpoint == high) {
            return result;
        }
        ++result.iterations;
        if (!evaluate(midpoint)) {
            return result;
        }
        result.history.push_back({low, high, midpoint, *result.residual});
        if (converged()) {
            return result;
        }
        // Узкий интервал не гарантирует малую невязку при погрешности интегрирования и округления.
        if (midpoint - low <= config.s_tolerance / 2.0
            && high - midpoint <= config.s_tolerance / 2.0) {
            return result;
        }
        if (std::signbit(low_residual) == std::signbit(*result.residual)) {
            low = midpoint;
            low_residual = *result.residual;
        } else {
            high = midpoint;
        }
    }
    return result;
}

TopferResult solve_blasius_topfer(const TopferConfig& config)
{
    TopferResult result;
    if (!std::isfinite(config.xi_max) || config.xi_max <= 0.0
        || config.steps == 0 || config.steps >= result.profile.max_size()
        || !std::isfinite(config.decay_tolerance) || config.decay_tolerance <= 0.0) {
        return result;
    }
    const double h = config.xi_max / static_cast<double>(config.steps);
    if (!std::isfinite(h) || h <= 0.0) {
        return result;
    }
    result.integrations = 1;
    auto auxiliary = integrate_blasius(1.0, config.xi_max, config.steps);
    result.status = TopferStatus::numerical_error;
    if (auxiliary.status != IntegrationStatus::success) {
        return result;
    }
    const double A = auxiliary.profile.back().df;
    if (!std::isfinite(A) || A <= 0.0) {
        return result;
    }
    const double a = 1.0 / std::sqrt(A);
    const double a2 = a * a;
    const double s = a2 * a;
    if (!std::isfinite(a) || a <= 0.0 || !std::isfinite(a2) || a2 <= 0.0
        || !std::isfinite(s) || s <= 0.0) {
        return result;
    }
    const double auxiliary_ddf_end = auxiliary.profile.back().ddf;
    double previous_eta = -1.0;
    for (auto& point : auxiliary.profile) {
        // Масштабирование координаты обязательно: производные относятся уже к eta, а не к xi.
        point = {point.eta / a, a * point.f, a2 * point.df, s * point.ddf};
        if (!std::isfinite(point.eta) || point.eta <= previous_eta
            || !std::isfinite(point.f) || !std::isfinite(point.df) || !std::isfinite(point.ddf)) {
            return result;
        }
        previous_eta = point.eta;
    }
    result.s = s;
    result.A = A;
    result.a = a;
    result.auxiliary_ddf_end = auxiliary_ddf_end;
    result.eta_max = auxiliary.profile.back().eta;
    result.profile = std::move(auxiliary.profile);
    result.status = std::abs(auxiliary_ddf_end) <= config.decay_tolerance
                  ? TopferStatus::success : TopferStatus::insufficient_domain;
    return result;
}

} // Пространство имён cfd::boundary_layer.
