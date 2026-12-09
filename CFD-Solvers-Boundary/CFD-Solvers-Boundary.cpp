#include "numerics/rk4.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

int main()
{
    using cfd::numerics::State;
    using cfd::numerics::rk4_step;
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
    std::cout << (passed ? "All checks passed.\n" : "Checks failed.\n");
    return passed ? 0 : 1;
}
