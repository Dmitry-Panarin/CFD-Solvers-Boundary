#pragma once

#include <array>
#include <cstddef>
#include <utility>

namespace cfd::numerics {

template <std::size_t N>
using State = std::array<double, N>;

// The derivative accepts (double, const State<N>&) and returns State<N>.
// Fixed-size stage storage does not allocate; the derivative controls its own allocations.
template <std::size_t N, typename Derivative>
[[nodiscard]] State<N> rk4_step(Derivative&& derivative, double t,
                              const State<N>& state, double h)
{
    const State<N> k1 = derivative(t, state);
    State<N> stage{};
    for (std::size_t i = 0; i < N; ++i) {
        stage[i] = state[i] + 0.5 * h * k1[i];
    }
    const State<N> k2 = derivative(t + 0.5 * h, std::as_const(stage));
    for (std::size_t i = 0; i < N; ++i) {
        stage[i] = state[i] + 0.5 * h * k2[i];
    }
    const State<N> k3 = derivative(t + 0.5 * h, std::as_const(stage));
    for (std::size_t i = 0; i < N; ++i) {
        stage[i] = state[i] + h * k3[i];
    }
    const State<N> k4 = derivative(t + h, std::as_const(stage));
    State<N> result{};
    for (std::size_t i = 0; i < N; ++i) {
        result[i] = state[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return result;
}

} // namespace cfd::numerics
