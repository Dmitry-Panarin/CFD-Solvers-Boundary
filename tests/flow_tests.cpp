#include "flow/flow.hpp"
#include "io/csv_export.hpp"
#include "io/experiment_export.hpp"
#include "simulation/advection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace {

namespace flow = cfd::flow;
namespace bl = cfd::boundary_layer;
namespace simulation = cfd::simulation;

/** @brief Проверяет условие одинаково в Debug и Release с указанием строки. */
void check(bool condition, std::string_view description,
           std::source_location where = std::source_location::current())
{
    if (!condition) throw std::runtime_error(std::to_string(where.line()) + ": " + std::string(description));
}

/** @brief Проверяет абсолютную погрешность с выводом сравниваемых чисел. */
void near(double value, double reference, double tolerance, std::string_view name,
          std::source_location where = std::source_location::current())
{
    if (!(std::abs(value - reference) <= tolerance)) {
        std::ostringstream message;
        message << std::setprecision(14) << name << ": " << value << " versus " << reference
                << ", tolerance " << tolerance;
        check(false, message.str(), where);
    }
}

/** @brief Проверяет ожидаемый тип исключения. */
template <typename Exception, typename Function>
void rejects(Function function)
{
    try {
        function();
    } catch (const Exception&) {
        return;
    }
    check(false, "Expected exception");
}

/** @brief Проверяет краевые условия, ветвь, сеточную сходимость и расширение области. */
void falkner_skan()
{
    const auto zero = bl::solve_falkner_skan();
    const auto topfer = bl::solve_blasius_topfer({10, 400, 1e-10});
    check(zero.error.empty() && zero.profile.size() == topfer.profile.size(), "beta=0 solve");
    for (std::size_t i = 0; i < zero.profile.size(); ++i) {
        near(zero.profile[i].df, topfer.profile[i].df, 0, "Blasius df identity");
        near(zero.profile[i].f, topfer.profile[i].f, 0, "Blasius f identity");
        near(zero.profile[i].ddf, topfer.profile[i].ddf, 0, "Blasius ddf identity");
    }
    const std::array betas{-0.18, -0.15, -0.1, -0.01, 0.1, 0.3, 0.5, 0.75, 1.0};
    for (const double beta : betas) {
        const auto result = bl::solve_falkner_skan({beta, 10, 400});
        check(result.error.empty() && !result.profile.empty(), result.error);
        const auto& first = result.profile.front();
        const auto& last = result.profile.back();
        near(first.f, 0, 1e-12, "wall f");
        near(first.df, 0, 1e-12, "wall df");
        near(last.df, 1, 1e-10, "far-field df");
        near(last.ddf, 0, 1e-8, "far-field decay");
        check(first.ddf > 0 && result.residual && *result.residual < 1e-11, "branch and defect");
        for (const auto& sample : result.profile) {
            check(sample.df >= -1e-9 && sample.df <= 1.0000001 && sample.ddf >= -1e-7, "physical profile");
        }
        check(result.mesh_change && *result.mesh_change < 8e-4, "mesh convergence");
        check(result.domain_change && *result.domain_change < 2e-5, "domain convergence");
        std::cout << "beta=" << beta << " f''(0)=" << first.ddf << " mesh=" << *result.mesh_change
                  << " domain=" << *result.domain_change << " defect=" << *result.residual << '\n';
        if (beta == 1) near(first.ddf, 1.232588, 1e-4, "Hiemenz wall shear");
        if (beta == -0.18) {
            near(first.ddf, 0.12864, 2e-4, "adverse-gradient wall shear");
            const auto finer = bl::solve_falkner_skan({beta, 10, 800});
            const auto larger = bl::solve_falkner_skan({beta, 14, 560});
            check(finer.error.empty() && larger.error.empty(), "independent grid and domain solutions");
            check(*finer.mesh_change < *result.mesh_change / 3, "second-order mesh improvement");
            near(first.ddf, larger.profile.front().ddf, 2e-6, "independent domain check");
            near(first.ddf, finer.profile.front().ddf, 1e-4, "independent refinement check");
        }
    }
    for (int tick = -18; tick <= 100; ++tick) {
        const auto result = bl::solve_falkner_skan({tick / 100.0, 10, 400});
        check(result.error.empty(), "beta scan " + std::to_string(tick) + ": " + result.error);
    }
    const auto rejected = bl::solve_falkner_skan({-0.19, 10, 400});
    check(!rejected.error.empty() && rejected.profile.empty(), "unsupported branch");
    check(!bl::solve_falkner_skan({0.3, 2, 400}).error.empty(), "insufficient domain rejected");
}

/** @brief Проверяет Эрмитов интерполянт на точном полиноме пятой степени. */
void interpolation()
{
    const cfd::numerics::SimilarityProfile profile({{0, 0, 0, 0}, {1, 1, 5, 20}, {2, 32, 80, 160}});
    for (const double eta : {0.0, 0.1, 0.4, 1.0, 1.2, 1.8, 2.0}) {
        const auto s = profile.sample(eta).value();
        near(s.f, std::pow(eta, 5), 2e-13, "interpolated f");
        near(s.df, 5 * std::pow(eta, 4), 2e-13, "interpolated df");
        near(s.ddf, 20 * std::pow(eta, 3), 3e-13, "interpolated ddf");
    }
    check(!profile.sample(-0.1) && !profile.sample(2.1), "extrapolation rejected");
    check(!profile.sample(std::numeric_limits<double>::quiet_NaN()), "NaN eta rejected");
    rejects<std::invalid_argument>([] { cfd::numerics::SimilarityProfile bad({{0, 0, 0, 0}}); });
    rejects<std::invalid_argument>([] { cfd::numerics::SimilarityProfile bad({{1, 0, 0, 0}, {1, 1, 1, 1}}); });
    rejects<std::invalid_argument>([] {
        cfd::numerics::SimilarityProfile bad({{0, 0, 0, 0}, {1, 1, INFINITY, 1}});
    });
}

/** @brief Оценивает дивергенцию билинейно интерполированного поля в фиксированных точках. */
double divergence_error(const flow::StructuredGrid& grid)
{
    double error = 0;
    constexpr double h = 1e-6;
    for (const auto& p : {flow::Point{0.317, 0.00307}, {0.413, 0.0047}, {0.5834, 0.00241},
                          {0.7932, 0.00184}, {0.8741, 0.00856}}) {
        const double du = grid.sample({p.x + h, p.y})->u - grid.sample({p.x - h, p.y})->u;
        const double dv = grid.sample({p.x, p.y + h})->v - grid.sample({p.x, p.y - h})->v;
        error += std::pow((du + dv) / (2 * h), 2);
    }
    return std::sqrt(error / 5);
}

/** @brief Проверяет стенку, внешний поток, формулы Блазиуса и несжимаемость. */
void field()
{
    flow::FlowConfig c;
    const auto solution = flow::solve(c);
    for (std::size_t i = 0; i < c.nx; ++i) {
        const auto wall = solution.grid.at(i, 0).velocity;
        near(wall.u, 0, 1e-12, "no slip");
        near(wall.v, 0, 1e-12, "no penetration");
        near(solution.grid.at(i, c.ny - 1).velocity.u / flow::external_velocity(c, solution.grid.at(i, 0).point.x),
             1, 6e-6, "external velocity");
    }
    const flow::Point point{0.7, 0.007};
    const double eta = point.y * std::sqrt(c.u_ref / (2 * c.nu * point.x));
    const auto s = solution.profile.sample(eta).value();
    const auto v = flow::physical_velocity(c, solution.profile, point);
    near(v.u, c.u_ref * s.df, 1e-13, "Blasius u");
    near(v.v, std::sqrt(c.nu * c.u_ref / (2 * point.x)) * (eta * s.df - s.f), 1e-13, "Blasius v");
    check(v.v > 0, "nonzero transverse velocity");
    const auto tail = flow::physical_velocity(c, solution.profile, {point.x, 2.0});
    near(tail.u, c.u_ref, 0, "tail velocity");
    near(tail.v, flow::physical_velocity(c, solution.profile, {point.x, 4.0}).v, 1e-14, "linear f tail");
    check(!solution.grid.sample({0, 0}), "outside point");
    rejects<std::out_of_range>([&] { static_cast<void>(solution.grid.at(c.nx, 0)); });
    for (const double beta : {-0.18, 0.0, 0.7, 1.0}) {
        c.method = flow::Method::falkner_skan;
        c.beta = beta;
        c.nx = 17;
        c.ny = 13;
        const double coarse = divergence_error(flow::solve(c).grid);
        c.nx = 129;
        c.ny = 97;
        const double fine = divergence_error(flow::solve(c).grid);
        check(fine < coarse * 0.35, "divergence improves under refinement");
        std::cout << "beta=" << beta << " divergence_rms_coarse=" << coarse
                  << " divergence_rms_fine=" << fine << " 1/s\n";
    }
    c.nu = 0;
    rejects<std::invalid_argument>([&] { static_cast<void>(flow::solve(c)); });
    c.nu = 1.5e-5;
    c.x_min = c.x_max;
    rejects<std::invalid_argument>([&] { static_cast<void>(flow::solve(c)); });
}

/** @brief Проверяет характеристики Блазиуса в масштабе x/sqrt(Re_x). */
void metrics()
{
    const auto solution = flow::solve({});
    const auto m = solution.metrics(1);
    const double scale = std::sqrt(m.reynolds);
    near(m.delta99 * scale, 4.90999, 0.03, "99% boundary-layer thickness");
    near(m.delta_star * scale, 1.72079, 2e-4, "displacement thickness");
    near(m.theta * scale, 0.664115, 2e-4, "momentum thickness");
    near(m.shape, 2.5911, 3e-4, "shape factor");
    near(m.cf * scale, 0.664115, 2e-5, "skin friction");
    near(m.tau_wall, 0.5 * solution.config.rho * m.cf, 1e-12, "wall stress");
    std::cout << "x=1: delta99=" << m.delta99 << " delta_star=" << m.delta_star
              << " theta=" << m.theta << " H=" << m.shape << " tau_w=" << m.tau_wall
              << " Cf=" << m.cf << " Re_x=" << m.reynolds << '\n';
}

/** @brief Проверяет перенос RK4, стенку, выход, seed, сброс и фиксированный шаг. */
void particles()
{
    const flow::StructuredGrid uniform({0, 0}, {2, 1}, 2, 2,
        {{0.5, 0}, {0.5, 0}, {0.5, 0}, {0.5, 0}});
    const auto next = simulation::advect(uniform, {0.12, 0.32}, 0.3).value();
    near(next.x, 0.27, 1e-12, "uniform advection x");
    near(next.y, 0.32, 1e-12, "uniform advection y");
    check(!simulation::advect(uniform, {1.96, 0.32}, 0.3), "outlet");
    const flow::StructuredGrid linear({0, 0}, {2, 1}, 2, 2,
        {{0.5, 0}, {0.5, 0}, {0.5, -1}, {0.5, -1}});
    const auto trajectory = simulation::advect(linear, {0.1, 0.4}, 0.1).value();
    near(trajectory.y, 0.4 * std::exp(-0.1), 4e-8, "linear analytic trajectory");
    check(simulation::advect(linear, {0.1, 0}, 0.1)->y == 0, "trajectory at wall");
    const auto line = simulation::trace(uniform, {0.7, 0.31});
    check(line.front().x < 0.7 && line.back().x > 0.7, "line traced in both directions");
    for (const auto p : line) near(p.y, 0.31, 1e-12, "uniform streamline");

    simulation::ParticleSystem a, b;
    a.reset(linear, 140, 123456);
    b.reset(linear, 140, 123456);
    for (int i = 0; i < 60; ++i) a.advance(linear, 1.0 / 60, 1);
    for (int i = 0; i < 120; ++i) b.advance(linear, 1.0 / 120, 1);
    near(a.time(), 1, 1e-12, "simulated time");
    near(a.time(), b.time(), 0, "frame-rate independent time");
    for (std::size_t i = 0; i < a.particles().size(); ++i) {
        const auto p = a.particles()[i].position;
        near(p.x, b.particles()[i].position.x, 0, "fixed-step x reproducibility");
        near(p.y, b.particles()[i].position.y, 0, "fixed-step y reproducibility");
        check(linear.contains(p), "particle remains inside");
    }
    a.reset(linear, 140, 123456);
    b.reset(linear, 140, 123456);
    check(a.time() == 0 && a.particles().front().count == 0, "reset clears clock and trail");
    near(a.particles().front().position.y, b.particles().front().position.y, 0, "reset reapplies seed");
    a.advance(linear, 55, 1);
    check(a.time() <= 40 * a.step() + 1e-14, "catch-up cap");

    const flow::StructuredGrid fast({0, 0}, {0.01, 1}, 2, 2,
        {{1, 0}, {1, 0}, {1, 0}, {1, 0}});
    a.reset(fast, 1, 7);
    const double initial_y = a.particles().front().position.y;
    a.advance(fast, 0.012, 1);
    check(a.particles().front().position.x < 0.01 && a.particles().front().position.y != initial_y,
          "particle respawns after outlet");
}

/** @brief Проверяет CSV, количество строк, точность и ошибки потока. */
void exports()
{
    flow::FlowConfig config;
    config.nx = 9;
    config.ny = 7;
    const auto solution = flow::solve(config);
    std::ostringstream field, metrics, profile, configuration;
    cfd::io::export_field_csv(field, solution.grid);
    cfd::io::export_metrics_csv(metrics, solution);
    cfd::io::export_profile_csv(profile, solution.profile.nodes());
    cfd::io::export_config(configuration, solution);
    const auto checked_text = [](const std::ostringstream& output, const std::string& header,
                                 std::size_t rows) {
        const auto text = output.str();
        check(text.starts_with(header + "\n"), header);
        check(std::count(text.begin(), text.end(), '\n') == static_cast<std::ptrdiff_t>(rows + 1), "CSV row count");
        return text;
    };
    auto text = checked_text(field, "x,y,u,v", config.nx * config.ny);
    checked_text(metrics, "x,delta99,delta_star,theta,H,tau_w,Cf,Re_x", config.nx);
    checked_text(profile, "eta,f,df,ddf", solution.profile.nodes().size());
    check(configuration.str().find("status=success\n") != std::string::npos, "config status");
    std::istringstream record(text.substr(text.rfind('\n', text.size() - 2) + 1));
    double x{}, y{}, u{}, v{};
    char delimiter{};
    record >> x >> delimiter >> y >> delimiter >> u >> delimiter >> v;
    const auto node = solution.grid.at(config.nx - 1, config.ny - 1);
    check(bool(record), "CSV numeric data");
    near(x, node.point.x, 0, "round-trip x");
    near(y, node.point.y, 0, "round-trip y");
    near(u, node.velocity.u, 0, "round-trip u");
    near(v, node.velocity.v, 0, "round-trip v");
    std::ostream unavailable(nullptr);
    rejects<std::ios_base::failure>([&] { cfd::io::export_field_csv(unavailable, solution.grid); });
    rejects<std::ios_base::failure>([&] { cfd::io::export_metrics_csv(unavailable, solution); });
}

} // Пространство имён без внешнего связывания.

/** @brief Запускает одну группу проверок графически независимого физического ядра. */
int main(int argc, char** argv)
{
    const std::array<std::pair<std::string_view, void(*)()>, 6> groups{{
        {"falkner_skan", falkner_skan}, {"interpolation", interpolation}, {"field", field},
        {"metrics", metrics}, {"particles", particles}, {"experiment_export", exports}
    }};
    std::cout << std::setprecision(9);
    try {
        for (const auto& [name, test] : groups) {
            if (argc == 2 && name == argv[1]) {
                test();
                return 0;
            }
        }
        check(false, "Unknown test group");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
    }
    return 1;
}
