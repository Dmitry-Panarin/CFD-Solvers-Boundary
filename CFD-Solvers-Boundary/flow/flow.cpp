#include "flow/flow.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace cfd::flow {

StructuredGrid::StructuredGrid(Point minimum, Point maximum, std::size_t nx, std::size_t ny,
                               std::vector<Velocity> velocities)
    : minimum_(minimum), maximum_(maximum), spacing_{}, nx_(nx), ny_(ny)
{
    if (nx < 2 || ny < 2 || nx > velocities.size() / ny || nx * ny != velocities.size() ||
        !std::isfinite(maximum.x - minimum.x) || !std::isfinite(maximum.y - minimum.y) ||
        !(maximum.x > minimum.x && maximum.y > minimum.y)) {
        throw std::invalid_argument("Invalid structured grid");
    }
    spacing_ = {(maximum.x - minimum.x) / (nx - 1), (maximum.y - minimum.y) / (ny - 1)};
    if (!(spacing_.x > 0 && spacing_.y > 0)) {
        throw std::invalid_argument("Unrepresentable grid spacing");
    }
    nodes_.reserve(velocities.size());
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const auto velocity = velocities[j * nx + i];
            if (!std::isfinite(velocity.u) || !std::isfinite(velocity.v)) {
                throw std::invalid_argument("Non-finite grid velocity");
            }
            nodes_.push_back({{std::lerp(minimum.x, maximum.x, double(i) / (nx - 1)),
                               std::lerp(minimum.y, maximum.y, double(j) / (ny - 1))}, velocity});
        }
    }
}

const Node& StructuredGrid::at(std::size_t i, std::size_t j) const
{
    if (i >= nx_ || j >= ny_) {
        throw std::out_of_range("Grid index outside domain");
    }
    return nodes_[j * nx_ + i];
}

bool StructuredGrid::contains(Point p) const
{
    return p.x >= minimum_.x && p.x <= maximum_.x &&
           p.y >= minimum_.y && p.y <= maximum_.y;
}

std::optional<Velocity> StructuredGrid::sample(Point p) const
{
    if (!contains(p)) {
        return std::nullopt;
    }
    const double x = (p.x - minimum_.x) / spacing_.x;
    const double y = (p.y - minimum_.y) / spacing_.y;
    const auto i = std::min(nx_ - 2, static_cast<std::size_t>(x));
    const auto j = std::min(ny_ - 2, static_cast<std::size_t>(y));
    const double tx = std::clamp(x - i, 0.0, 1.0);
    const double ty = std::clamp(y - j, 0.0, 1.0);
    const auto& a = at(i, j).velocity;
    const auto& b = at(i + 1, j).velocity;
    const auto& c = at(i, j + 1).velocity;
    const auto& d = at(i + 1, j + 1).velocity;
    return Velocity{std::lerp(std::lerp(a.u, b.u, tx), std::lerp(c.u, d.u, tx), ty),
                    std::lerp(std::lerp(a.v, b.v, tx), std::lerp(c.v, d.v, tx), ty)};
}

double exponent(double beta)
{
    return beta / (2 - beta);
}

double external_velocity(const FlowConfig& config, double x)
{
    return config.u_ref * std::pow(x / config.x_ref, exponent(config.beta));
}

double similarity_length(const FlowConfig& config, double x)
{
    return std::sqrt(2 * config.nu * x / ((1 + exponent(config.beta)) * external_velocity(config, x)));
}

Velocity physical_velocity(const FlowConfig& config, const numerics::SimilarityProfile& profile, Point p)
{
    const double m = exponent(config.beta);
    const double ue = external_velocity(config, p.x);
    const double length = similarity_length(config, p.x);
    const double eta = p.y / length;
    const auto& end = profile.nodes().back();
    const auto s = eta > end.eta
        ? boundary_layer::SimilaritySample{eta, end.f + (eta - end.eta), 1, 0}
        : profile.sample(eta).value();
    // Перегруппировка сохраняет малый член вытеснения при больших eta.
    const double transverse = -2 * m * eta * s.df + (1 + m) *
        (eta > end.eta ? end.eta - end.f : std::fma(eta, s.df, -s.f));
    return {ue * s.df, (ue * length / (2 * p.x)) * transverse};
}

SimilarityMetrics integrate_metrics(const numerics::SimilarityProfile& profile)
{
    const auto& nodes = profile.nodes();
    SimilarityMetrics out{-1, 0, 0};
    const double offset = std::sqrt(3.0 / 5);
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        const auto& a = nodes[i - 1];
        const auto& b = nodes[i];
        if (out.eta99 < 0 && a.df <= 0.99 && b.df >= 0.99) {
            double low = a.eta;
            double high = b.eta;
            for (int iteration = 0; iteration < 35; ++iteration) {
                const double middle = std::midpoint(low, high);
                (profile.sample(middle)->df < 0.99 ? low : high) = middle;
            }
            out.eta99 = std::midpoint(low, high);
        }
        const double mid = std::midpoint(a.eta, b.eta);
        const double half = (b.eta - a.eta) / 2;
        const double ua = profile.sample(mid - half * offset)->df;
        const double ub = profile.sample(mid)->df;
        const double uc = profile.sample(mid + half * offset)->df;
        out.displacement += half * (5 * (1 - ua) + 8 * (1 - ub) + 5 * (1 - uc)) / 9;
        out.momentum += half * (5 * ua * (1 - ua) + 8 * ub * (1 - ub) + 5 * uc * (1 - uc)) / 9;
    }
    if (!(out.eta99 >= 0 && out.displacement > 0 && out.momentum > 0) ||
        !std::isfinite(out.displacement + out.momentum)) {
        throw std::runtime_error("Profile does not support boundary-layer metrics");
    }
    return out;
}

BoundaryLayerMetrics FlowSolution::metrics(double x) const
{
    if (!(x >= config.x_min && x <= config.x_max)) {
        throw std::out_of_range("Section outside flow domain");
    }
    const double ue = external_velocity(config, x);
    const double length = similarity_length(config, x);
    const double shear = profile.nodes().front().ddf;
    const double cf = 2 * (config.nu / length / ue) * shear;
    const BoundaryLayerMetrics result{
        similarity.eta99 * length, similarity.displacement * length, similarity.momentum * length,
        similarity.displacement / similarity.momentum, config.rho * config.nu * ue / length * shear,
        cf, ue * x / config.nu
    };
    if (!std::isfinite(result.delta99) || !std::isfinite(result.delta_star) ||
        !std::isfinite(result.theta) || !std::isfinite(result.shape) ||
        !std::isfinite(result.tau_wall) || !std::isfinite(result.cf) || !std::isfinite(result.reynolds) ||
        !(result.theta > 0 && result.reynolds > 0)) {
        throw std::runtime_error("Non-representable boundary-layer metrics");
    }
    return result;
}

const char* method_name(Method method)
{
    switch (method) {
    case Method::topfer: return "Topfer";
    case Method::shooting: return "RK4 shooting";
    case Method::falkner_skan: return "Midpoint / Newton";
    }
    return "Unknown";
}

FlowSolution solve(const FlowConfig& config)
{
    using namespace boundary_layer;
    for (const double value : {config.u_ref, config.x_ref, config.nu, config.rho,
                              config.x_min, config.x_max, config.height}) {
        if (!std::isfinite(value) || value <= 0) {
            throw std::invalid_argument("Physical parameters must be positive and finite");
        }
    }
    if (config.x_max <= config.x_min || config.nx < 2 || config.ny < 2 ||
        config.nx > 800 || config.ny > 800 || config.steps < 100 || config.steps > 4000 ||
        !(config.eta_max >= 8 && config.eta_max <= 22) ||
        !(config.beta >= minimum_beta && config.beta <= maximum_beta) ||
        (config.method != Method::falkner_skan && config.beta != 0)) {
        throw std::invalid_argument("Check bounds, node counts, profile steps, eta max and beta");
    }
    for (const double x : {config.x_min, config.x_max}) {
        const double ue = external_velocity(config, x);
        const double length = similarity_length(config, x);
        if (!(ue > 0 && length > 0) || !std::isfinite(ue) || !std::isfinite(length) ||
            !std::isfinite(config.height / length)) {
            throw std::invalid_argument("Similarity scaling exceeds numerical range");
        }
    }

    std::vector<SimilaritySample> nodes;
    Diagnostics diagnostics;
    switch (config.method) {
    case Method::topfer: {
        auto result = solve_blasius_topfer({config.eta_max, config.steps, 1e-10});
        if (result.status != TopferStatus::success) {
            throw std::runtime_error("Topfer failed the decay check");
        }
        nodes = std::move(result.profile);
        diagnostics.integrations = result.integrations;
        break;
    }
    case Method::shooting: {
        ShootingConfig shooting;
        shooting.eta_max = config.eta_max;
        shooting.steps = config.steps;
        auto result = solve_blasius_shooting(shooting);
        if (result.status != ShootingStatus::success) {
            throw std::runtime_error("Blasius shooting failed");
        }
        nodes = std::move(result.profile);
        diagnostics.residual = result.residual;
        diagnostics.iterations = result.iterations;
        diagnostics.integrations = result.integrations;
        break;
    }
    case Method::falkner_skan: {
        auto result = solve_falkner_skan({config.beta, config.eta_max, config.steps});
        if (!result.error.empty()) {
            throw std::runtime_error(result.error);
        }
        nodes = std::move(result.profile);
        diagnostics.residual = result.residual;
        diagnostics.mesh_change = result.mesh_change;
        diagnostics.domain_change = result.domain_change;
        if (config.beta == 0) {
            diagnostics.integrations = 1;
        } else {
            diagnostics.iterations = result.iterations;
        }
        break;
    }
    default: throw std::invalid_argument("Unknown solver");
    }
    numerics::SimilarityProfile profile(std::move(nodes));
    const auto& last = profile.nodes().back();
    if (std::abs(last.df - 1) > 1e-8 || std::abs(last.ddf) > 1e-6) {
        throw std::runtime_error("Profile tail did not reach the external flow");
    }
    if (config.method == Method::shooting || (config.method == Method::falkner_skan && config.beta != 0)) {
        diagnostics.boundary_residual = std::abs(last.df - 1);
    }

    const auto similarity = integrate_metrics(profile);
    std::vector<Velocity> velocities;
    velocities.reserve(config.nx * config.ny);
    for (std::size_t j = 0; j < config.ny; ++j) {
        for (std::size_t i = 0; i < config.nx; ++i) {
            const Point point{std::lerp(config.x_min, config.x_max, double(i) / (config.nx - 1)),
                              config.height * (double(j) / (config.ny - 1))};
            velocities.push_back(physical_velocity(config, profile, point));
        }
    }
    FlowSolution solution{config, std::move(profile),
        StructuredGrid({config.x_min, 0}, {config.x_max, config.height},
                       config.nx, config.ny, std::move(velocities)), similarity, diagnostics};
    static_cast<void>(solution.metrics(config.x_min));
    static_cast<void>(solution.metrics(config.x_max));
    return solution;
}

} // Пространство имён cfd::flow.
