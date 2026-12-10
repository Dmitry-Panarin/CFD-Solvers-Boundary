#include "simulation/advection.hpp"

#include <algorithm>
#include <cmath>

namespace cfd::simulation {
namespace {

using State = numerics::State<2>;

/** @brief Интегрирует векторное поле с масштабированием шага для линий тока. */
std::optional<flow::Point> integrate(const flow::StructuredGrid& grid, flow::Point point,
                                     double step, bool spatial)
{
    if (!grid.contains(point) || !std::isfinite(step)) {
        return std::nullopt;
    }
    const auto spacing = grid.spacing();
    const auto low = grid.minimum();
    const auto high = grid.maximum();
    bool crossed = false;
    auto derivative = [&](double, const State& state) -> State {
        const flow::Point where{state[0], state[1]};
        crossed |= !grid.contains(where);
        // Ограничение промежуточной стадии применяется лишь для обнаружения выхода.
        const auto velocity = grid.sample({std::clamp(where.x, low.x, high.x),
                                           std::clamp(where.y, low.y, high.y)});
        if (!velocity) {
            return {};
        }
        const auto [u, v] = *velocity;
        const double rate = std::max(std::abs(u) / spacing.x, std::abs(v) / spacing.y);
        return spatial && rate > 0 ? State{u / rate, v / rate} : State{u, v};
    };
    const auto result = numerics::rk4_step<2>(derivative, 0, {point.x, point.y}, step);
    const flow::Point next{result[0], result[1]};
    if (crossed || !grid.contains(next)) {
        return std::nullopt;
    }
    return next;
}

} // Пространство имён без внешнего связывания.

std::optional<flow::Point> advect(const flow::StructuredGrid& grid, flow::Point point, double step)
{
    return integrate(grid, point, step, false);
}

std::vector<flow::Point> trace(const flow::StructuredGrid& grid, flow::Point seed)
{
    if (!grid.contains(seed)) {
        return {};
    }
    std::vector<flow::Point> points;
    const auto append = [&](double step) {
        auto point = seed;
        for (int i = 0; i < 2400; ++i) {
            auto next = integrate(grid, point, step, true);
            // При приближении к границе уменьшаем шаг линии, чтобы закончить её у края.
            for (double fraction = 0.5; !next && fraction >= 1.0 / 128; fraction *= 0.5) {
                next = integrate(grid, point, step * fraction, true);
            }
            if (!next || (next->x == point.x && next->y == point.y)) {
                break;
            }
            points.push_back(*next);
            point = *next;
        }
    };
    append(-0.55);
    std::reverse(points.begin(), points.end());
    points.push_back(seed);
    append(0.55);
    return points;
}

void ParticleSystem::release(Particle& particle, const flow::StructuredGrid& grid)
{
    const auto minimum = grid.minimum();
    const auto maximum = grid.maximum();
    const double fraction = std::generate_canonical<double, 53>(generator_);
    particle.position = {minimum.x, std::lerp(minimum.y, maximum.y, fraction)};
    particle.next = 0;
    particle.count = 0;
}

void ParticleSystem::reset(const flow::StructuredGrid& grid, std::size_t count, std::uint32_t seed)
{
    generator_.seed(seed);
    particles_.resize(std::min<std::size_t>(count, 10000));
    time_ = accumulator_ = 0;
    ticks_ = 0;
    step_ = 0.002;
    const auto h = grid.spacing();
    for (const auto& node : grid.nodes()) {
        const auto [u, v] = node.velocity;
        const double rate = std::max(std::abs(u) / h.x, std::abs(v) / h.y);
        if (rate > 0) {
            step_ = std::min(step_, 0.5 / rate);
        }
    }
    for (auto& particle : particles_) {
        release(particle, grid);
    }
}

void ParticleSystem::advance(const flow::StructuredGrid& grid, double elapsed, double speed)
{
    if (!(elapsed > 0 && speed > 0 && step_ > 0) || !std::isfinite(elapsed * speed)) {
        return;
    }
    constexpr int max_steps = 40;
    accumulator_ = std::min(accumulator_ + elapsed * speed, max_steps * step_);
    for (int iteration = 0; iteration < max_steps && accumulator_ >= step_ * (1 - 1e-10); ++iteration) {
        accumulator_ -= step_;
        time_ += step_;
        ++ticks_;
        for (auto& particle : particles_) {
            const auto next = advect(grid, particle.position, step_);
            if (!next) {
                release(particle, grid);
                continue;
            }
            particle.position = *next;
            if (ticks_ % 4 == 0) {
                particle.history[particle.next] = *next;
                particle.next = (particle.next + 1) % Particle::capacity;
                particle.count = std::min(particle.count + 1, Particle::capacity);
            }
        }
    }
}

} // Пространство имён cfd::simulation.
