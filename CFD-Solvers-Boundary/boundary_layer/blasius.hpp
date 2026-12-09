#pragma once

#include "../numerics/rk4.hpp"

namespace cfd::boundary_layer {

// Blasius equation: f''' + f * f'' = 0 (no factor of 0.5).
// State components are {f, f', f''}; the system is autonomous.
[[nodiscard]] inline numerics::State<3> blasius_rhs(
    double /* eta */, const numerics::State<3>& state)
{
    return {state[1], state[2], -state[0] * state[2]};
}

} // namespace cfd::boundary_layer
