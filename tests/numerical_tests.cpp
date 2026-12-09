#include "numerics/rk4.hpp"
#include "io/csv_export.hpp"

#include "boundary_layer/blasius.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cstdint>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <array>
#include <cmath>
#include <exception>
#include <source_location>
#include <string_view>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {

using cfd::numerics::State;
using cfd::numerics::rk4_step;

/**
 * @brief Сообщает условие и строку исходника при нарушении критерия теста.
 * @param condition Проверенное условие без изменения численного допуска.
 * @param expression Текст критерия для диагностики причины ошибки.
 * @param location Место вызова; автоматически подставляется компилятором.
 * @return Переданное логическое значение.
 */
bool check_condition(bool condition, std::string_view expression,
                     const std::source_location& location = std::source_location::current())
{
    if (!condition) {
        std::cerr << location.file_name() << ':' << location.line()
                  << ": FAIL: " << expression << '\n';
    }
    return condition;
}


/** @brief Проверяет выражение, сохраняя его текст и место вызова без повторного вычисления. */
#define CFD_CHECK(...) check_condition((__VA_ARGS__), #__VA_ARGS__)

/**
 * @brief Проверяет RK4 на экспоненте, осцилляторе и неавтономной задаче на [0,1].
 * @details Для шагов 0.1, 0.05, 0.025 сравнивает аналитические решения и порядок (3.8,4.2).
 * Дополнительно проверяет неизменность входа, нулевой и отрицательный шаги.
 * @return true, если все критерии выполнены; диагностика выводится в консоль.
 */
bool check_rk4()
{
    const auto exponential = [](double, const State<1>& y) -> State<1> {
        return {y[0]};
    };
    // Состояние — {положение, скорость}; точное решение — {cos(t), -sin(t)}.
    const auto oscillator = [](double, const State<2>& y) -> State<2> {
        return {y[1], -y[0]};
    };
    const auto nonautonomous = [](double t, const State<1>&) -> State<1> {
        return {t};
    };
    const auto integrate = []<std::size_t N>(auto&& derivative, State<N> y,
                                            double h, int steps) {
        // Вычисление времени по индексу исключает накопление ошибки суммирования шагов.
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
        passed = CFD_CHECK(passed && std::isfinite(exp_error) && exp_error < 3.0e-6
                        && std::isfinite(osc_error) && osc_error < 1.0e-6
                        && std::isfinite(time_error) && time_error < 1.0e-14);
        if (steps != 10) {
            const double exp_order = std::log2(previous_exp_error / exp_error);
            const double osc_order = std::log2(previous_osc_error / osc_error);
            std::cout << "  exponential ratio=" << previous_exp_error / exp_error
                      << " order=" << exp_order << "\n"
                      << "  oscillator ratio=" << previous_osc_error / osc_error
                      << " order=" << osc_order << "\n";
            passed = CFD_CHECK(passed && std::isfinite(exp_order) && exp_order > 3.8 && exp_order < 4.2
                            && std::isfinite(osc_order) && osc_order > 3.8 && osc_order < 4.2);
        }
        previous_exp_error = exp_error;
        previous_osc_error = osc_error;
    }
    // Проверяем неизменность входа, нулевой шаг и обратное интегрирование.
    const State<1> initial{1.0};
    const auto forward = rk4_step(exponential, 0.0, initial, 0.1);
    const auto unchanged = rk4_step(exponential, 0.0, initial, 0.0);
    const auto backward = rk4_step(exponential, 0.1, forward, -0.1);
    const bool extra_passed = CFD_CHECK(initial[0] == 1.0 && unchanged == initial
                          && std::abs(backward[0] - 1.0) < 2.0e-8);
    passed = CFD_CHECK(passed && extra_passed);
    std::cout << "Input preservation, zero step, backward step: "
              << (extra_passed ? "PASS" : "FAIL") << "\n";
    return passed;
}

/**
 * @brief Проверяет правую часть Блазиуса и один шаг существующего RK4.
 * @return true при совпадении трёх проб RHS, автономности, сохранении входа и ошибке шага менее 1e-14.
 */
bool check_blasius()
{
    using cfd::boundary_layer::blasius_rhs;
    const State<3> sample{1.0, 2.0, 3.0};
    const State<3> wall{0.0, 0.0, 0.5};
    const State<3> zero{};
    const bool sample_passed = CFD_CHECK(blasius_rhs(0.0, sample) == State<3>{2.0, 3.0, -3.0});
    const bool wall_passed = CFD_CHECK(blasius_rhs(0.0, wall) == State<3>{0.0, 0.5, 0.0});
    const bool zero_passed = CFD_CHECK(blasius_rhs(0.0, zero) == zero);
    const bool autonomy_passed = CFD_CHECK(blasius_rhs(7.0, sample) == blasius_rhs(0.0, sample));
    const bool rhs_passed = CFD_CHECK(sample_passed && wall_passed && zero_passed && autonomy_passed);
    std::cout << "Blasius RHS {1, 2, 3}: " << (sample_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius RHS {0, 0, 0.5}: " << (wall_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius RHS zero: " << (zero_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius autonomy: " << (autonomy_passed ? "PASS" : "FAIL") << "\n";
    // Эталонные значения получены ручным вычислением четырёх стадий RK4.
    const auto blasius_next = rk4_step(blasius_rhs, 0.0, wall, 0.1);
    const State<3> expected{0.0025, 0.049998958333333333, 0.4999583359375};
    bool step_passed = true;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        step_passed = CFD_CHECK(step_passed && std::isfinite(blasius_next[i])
                   && std::abs(blasius_next[i] - expected[i]) < 1.0e-14);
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

/**
 * @brief Проверяет профиль задачи Коши, некорректные входы и численную расходимость.
 * @details Сравнивает сетки 250/500/1000 шагов на [0,10], ожидая порядок (3.8,4.2).
 * Проверяет нулевое решение, начальные условия, монотонность и сохранение конечного префикса.
 * @return true, если все проверки выполнены.
 * @throws std::bad_alloc При недостатке памяти для проверочных профилей.
 */
bool check_blasius_integration()
{
    using namespace cfd::boundary_layer;
    const auto valid_profile = [](const IntegrationResult& result, std::size_t steps,
                                  double s, double eta_max) {
        if (result.status != IntegrationStatus::success || result.completed_steps != steps
            || result.profile.size() != steps + 1) {
            return check_condition(false, "Нарушены условия профиля: см. условие перед этой строкой");
        }
        const auto& first = result.profile.front();
        if (first.eta != 0.0 || first.f != 0.0 || first.df != 0.0 || first.ddf != s
            || result.profile.back().eta != eta_max) {
            return check_condition(false, "Нарушены условия профиля: см. условие перед этой строкой");
        }
        double previous_df = 0.0;
        double previous_eta = -1.0;
        for (const auto& point : result.profile) {
            if (!std::isfinite(point.eta) || !std::isfinite(point.f)
                || !std::isfinite(point.df) || !std::isfinite(point.ddf)
                || point.eta <= previous_eta || point.df < previous_df - 1.0e-12
                || point.ddf < -1.0e-12) {
                return check_condition(false, "Нарушены условия профиля: см. условие перед этой строкой");
            }
            previous_eta = point.eta;
            previous_df = point.df;
        }
        return true;
    };
    const auto zero = integrate_blasius(0.0, 10.0, 1000);
    bool zero_passed = CFD_CHECK(valid_profile(zero, 1000, 0.0, 10.0));
    for (const auto& point : zero.profile) {
        zero_passed = CFD_CHECK(zero_passed && point.f == 0.0 && point.df == 0.0 && point.ddf == 0.0);
    }

    constexpr double s = 0.469599988;
    const auto coarse = integrate_blasius(s, 10.0, 250);
    const auto medium = integrate_blasius(s, 10.0, 500);
    const auto fine = integrate_blasius(s, 10.0, 1000);
    bool reference_passed = CFD_CHECK(valid_profile(coarse, 250, s, 10.0)
                        && valid_profile(medium, 500, s, 10.0)
                        && valid_profile(fine, 1000, s, 10.0));
    bool refinement_passed = false;
    if (reference_passed) {
        for (const auto* result : {&coarse, &medium, &fine}) {
            const auto& last = result->profile.back();
            std::cout << "Blasius IVP steps=" << result->completed_steps
                      << " points=" << result->profile.size() << " f=" << last.f
                      << " df=" << last.df << " ddf=" << last.ddf
                      << " abs(df-1)=" << std::abs(last.df - 1.0) << "\n";
        }
        // На общих узлах сравниваем все компоненты, чтобы оценить сходимость всего решения.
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
        refinement_passed = CFD_CHECK(std::isfinite(order) && order > 3.8 && order < 4.2);
        reference_passed = CFD_CHECK(std::abs(fine.profile.back().df - 1.0) < 1.0e-7);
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
    const bool invalid_passed = CFD_CHECK(invalid(nan, 10.0, 10) && invalid(inf, 10.0, 10)
        && invalid(s, nan, 10) && invalid(s, inf, 10) && invalid(s, 0.0, 10)
        && invalid(s, -1.0, 10) && invalid(s, 10.0, 0)
        && invalid(s, 10.0, std::numeric_limits<std::size_t>::max())
        && invalid(s, 10.0, std::vector<SimilaritySample>{}.max_size())
        && invalid(s, std::numeric_limits<double>::denorm_min(), 2));
    const auto divergent = integrate_blasius(-1.0, 10.0, 1000);
    bool divergence_passed = CFD_CHECK(divergent.status == IntegrationStatus::numerical_error
                         && divergent.completed_steps > 0 && divergent.completed_steps < 1000
                         && divergent.profile.size() == divergent.completed_steps + 1);
    for (const auto& point : divergent.profile) {
        divergence_passed = CFD_CHECK(divergence_passed && std::isfinite(point.eta)
            && std::isfinite(point.f) && std::isfinite(point.df) && std::isfinite(point.ddf));
    }
    const auto overflow = integrate_blasius(std::numeric_limits<double>::max(), 10.0, 10);
    divergence_passed = CFD_CHECK(divergence_passed && overflow.status == IntegrationStatus::numerical_error
                    && overflow.completed_steps == 0 && overflow.profile.size() == 1);
    std::cout << "Blasius IVP zero: " << (zero_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP reference/profile: " << (reference_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP refinement: " << (refinement_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP invalid parameters: " << (invalid_passed ? "PASS" : "FAIL") << "\n"
              << "Blasius IVP divergence: " << (divergence_passed ? "PASS" : "FAIL")
              << " completed_steps=" << divergent.completed_steps
              << " retained_points=" << divergent.profile.size() << "\n";
    return zero_passed && reference_passed && refinement_passed && invalid_passed && divergence_passed;
}

/**
 * @brief Проверяет стрельбу, статусы отказов, сеточную зависимость и влияние конечной границы.
 * @details Допуск по эталонному s — 1e-7; невязка должна удовлетворять конфигурации.
 * Печатает таблицу R(s), проверяет граничные корни и остановку без ложной сходимости.
 * @return true, если все проверки выполнены.
 * @throws std::bad_alloc При недостатке памяти для профилей и истории.
 */
bool check_blasius_shooting()
{
    using namespace cfd::boundary_layer;
    const auto valid_solution = [](const ShootingResult& result, const ShootingConfig& config) {
        if (result.status != ShootingStatus::success || !result.residual
            || std::abs(*result.residual) > config.residual_tolerance
            || result.profile.size() != config.steps + 1) {
            return check_condition(false, "Нарушены условия профиля: см. условие перед этой строкой");
        }
        const auto& first = result.profile.front();
        const auto& last = result.profile.back();
        bool valid = CFD_CHECK(first.eta == 0.0 && first.f == 0.0 && first.df == 0.0
                  && first.ddf == result.s && last.eta == config.eta_max
                  && last.df - 1.0 == *result.residual
                  && result.history.size() == result.iterations
                  && result.integrations == result.iterations + 2);
        for (const auto& entry : result.history) {
            valid = CFD_CHECK(valid && entry.s_low < entry.s && entry.s < entry.s_high
                && std::isfinite(entry.residual));
        }
        return valid;
    };
    bool grids_passed = true;
    for (std::size_t steps : {250u, 500u, 1000u}) {
        ShootingConfig config;
        config.steps = steps;
        const auto result = solve_blasius_shooting(config);
        const bool valid = CFD_CHECK(valid_solution(result, config)
                        && std::abs(result.s - 0.469599988) <= 1.0e-7);
        grids_passed = CFD_CHECK(grids_passed && valid);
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
        config.steps = static_cast<std::size_t>(end) * 100; // Во всех областях h = 0.01.
        const auto result = solve_blasius_shooting(config);
        const bool valid = CFD_CHECK(valid_solution(result, config));
        domains_passed = CFD_CHECK(domains_passed && valid);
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
            table_passed = CFD_CHECK(false);
        } else {
            std::cout << "Residual table s=" << s << " R=" << result.profile.back().df - 1.0 << "\n";
        }
    }
    ShootingConfig config;
    config.s_high = 0.2;
    const auto no_root = solve_blasius_shooting(config);
    const bool bracket_passed = CFD_CHECK(no_root.status == ShootingStatus::no_sign_change
                            && no_root.integrations == 2 && no_root.iterations == 0);
    config = {};
    config.max_iterations = 1;
    const auto limited = solve_blasius_shooting(config);
    const bool limit_passed = CFD_CHECK(limited.status == ShootingStatus::no_convergence
                          && limited.iterations == 1 && limited.integrations == 3);
    config = {};
    config.s_tolerance = 2.0;
    const auto narrow = solve_blasius_shooting(config);
    const bool width_passed = CFD_CHECK(narrow.status == ShootingStatus::no_convergence && narrow.residual
                          && std::abs(*narrow.residual) > config.residual_tolerance);

    const auto reference = solve_blasius_shooting();
    config = {};
    config.s_low = reference.s;
    const auto low_root = solve_blasius_shooting(config);
    config = {};
    config.s_high = reference.s;
    const auto high_root = solve_blasius_shooting(config);
    const bool endpoints_passed = CFD_CHECK(low_root.status == ShootingStatus::success
        && high_root.status == ShootingStatus::success && low_root.iterations == 0
        && high_root.iterations == 0 && low_root.integrations == 1 && high_root.integrations == 2
        && low_root.residual && high_root.residual
        && std::abs(*low_root.residual) <= config.residual_tolerance
        && std::abs(*high_root.residual) <= config.residual_tolerance);

    const auto invalid = [](const ShootingConfig& bad) {
        const auto result = solve_blasius_shooting(bad);
        return result.status == ShootingStatus::invalid_parameters && result.integrations == 0
            && result.iterations == 0 && result.profile.empty() && !result.residual;
    };
    bool invalid_passed = true;
    for (double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        config = {}; config.eta_max = bad;
        invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
        config = {}; config.residual_tolerance = bad;
        invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
        config = {}; config.s_tolerance = bad;
        invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    }
    for (double bad : {std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        config = {}; config.s_low = bad;
        invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
        config = {}; config.s_high = bad;
        invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    }
    config = {}; config.s_low = config.s_high;
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    config = {}; config.s_low = 2.0;
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    config = {}; config.steps = 0;
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    config = {}; config.steps = std::numeric_limits<std::size_t>::max();
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    config = {}; config.eta_max = std::numeric_limits<double>::denorm_min();
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);
    config = {}; config.max_iterations = 0;
    invalid_passed = CFD_CHECK(invalid(config) && invalid_passed);

    config = {}; config.s_low = -1.0;
    const auto failed_low = solve_blasius_shooting(config);
    config = {}; config.s_high = std::numeric_limits<double>::max();
    const auto failed_high = solve_blasius_shooting(config);
    const bool numerical_passed = CFD_CHECK(failed_low.status == ShootingStatus::numerical_error
        && failed_low.integrations == 1 && !failed_low.residual && failed_low.profile.empty()
        && failed_high.status == ShootingStatus::numerical_error && failed_high.integrations == 2
        && failed_high.residual && !failed_high.profile.empty() && failed_high.s == config.s_low);
    std::cout << "Shooting checks: grids=" << grids_passed << " domains=" << domains_passed
              << " table=" << table_passed << " no_sign_change=" << bracket_passed
              << " iteration_limit=" << limit_passed << " width_not_success=" << width_passed
              << " endpoint_roots=" << endpoints_passed << " invalid=" << invalid_passed
              << " numerical_error=" << numerical_passed << " (1=PASS)\n";
    return grids_passed && domains_passed && table_passed && bracket_passed && limit_passed
        && width_passed && endpoints_passed && invalid_passed && numerical_passed;
}

/**
 * @brief Проверяет Тёпфера, масштабирование координаты и состояния, затухание и сгущение сетки.
 * @details Сравнивает s с эталоном с допуском 1e-7 и с результатом стрельбы.
 * Измерения производительности находятся в отдельной цели cfd_benchmarks.
 * @return true, если все численные и диагностические проверки выполнены.
 * @throws std::bad_alloc При недостатке памяти для расчётов.
 * @warning Методы имеют разные физические области; профили по индексам не сравниваются.
 */
bool check_blasius_topfer()
{
    using namespace cfd::boundary_layer;
    constexpr double reference = 0.469599988;
    const TopferConfig config;
    const auto result = solve_blasius_topfer(config);
    // Независимая задача Коши в проверке служит эталоном преобразования всех компонент.
    // Этот дополнительный расчёт не входит в решатель с одним интегрированием.
    const auto auxiliary = integrate_blasius(1.0, config.xi_max, config.steps);
    bool profile_passed = CFD_CHECK(result.status == TopferStatus::success && result.integrations == 1
        && result.profile.size() == config.steps + 1
        && auxiliary.status == IntegrationStatus::success);
    if (profile_passed) {
        const double A = auxiliary.profile.back().df;
        const double a = 1.0 / std::sqrt(A);
        const double a2 = a * a;
        const double a3 = a2 * a;
        profile_passed = CFD_CHECK(result.A == A && result.a == a && result.s == a3
            && result.eta_max == config.xi_max / a
            && result.auxiliary_ddf_end == auxiliary.profile.back().ddf);
        double previous_eta = -1.0;
        double previous_f = 0.0;
        double previous_df = 0.0;
        for (std::size_t i = 0; i < result.profile.size(); ++i) {
            const auto& actual = result.profile[i];
            const auto& source = auxiliary.profile[i];
            // Индексы связывают исходные и масштабированные точки одного профиля,
            // а не точки двух независимо рассчитанных физических сеток.
            profile_passed = CFD_CHECK(profile_passed && actual.eta == source.eta / a
                && actual.f == a * source.f && actual.df == a2 * source.df
                && actual.ddf == a3 * source.ddf
                && std::isfinite(actual.eta) && std::isfinite(actual.f)
                && std::isfinite(actual.df) && std::isfinite(actual.ddf)
                && actual.eta > previous_eta && actual.f >= previous_f - 1.0e-12
                && actual.df >= previous_df - 1.0e-12 && actual.ddf >= -1.0e-12);
            previous_eta = actual.eta;
            previous_f = actual.f;
            previous_df = actual.df;
        }
        const auto& first = result.profile.front();
        profile_passed = CFD_CHECK(profile_passed && first.eta == 0.0 && first.f == 0.0
            && first.df == 0.0 && first.ddf == result.s
            && std::abs(result.profile.back().df - 1.0) < 1.0e-14
            && std::abs(result.s - reference) <= 1.0e-7);
    }
    std::array<double, 3> grid_s{};
    bool grids_passed = true;
    std::size_t grid_index = 0;
    for (std::size_t steps : {250u, 500u, 1000u}) {
        TopferConfig grid;
        grid.steps = steps;
        const auto computed = solve_blasius_topfer(grid);
        grid_s[grid_index++] = computed.s;
        grids_passed = CFD_CHECK(grids_passed && computed.status == TopferStatus::success
            && computed.integrations == 1 && std::abs(computed.s - reference) <= 1.0e-7);
        std::cout << "Topfer grid steps=" << steps << " s=" << computed.s
                  << " error=" << std::abs(computed.s - reference)
                  << " A=" << computed.A << " a=" << computed.a
                  << " eta_max=" << computed.eta_max << "\n";
    }
    const double grid_order = std::log2(std::abs(grid_s[0] - grid_s[1])
                                    / std::abs(grid_s[1] - grid_s[2]));
    grids_passed = CFD_CHECK(grids_passed && std::isfinite(grid_order) && grid_order > 3.8 && grid_order < 4.2);
    std::cout << "Topfer grid order=" << grid_order << "\n";
    bool domains_passed = true;
    for (int end : {4, 6, 8, 10, 12}) {
        TopferConfig domain;
        domain.xi_max = static_cast<double>(end);
        domain.steps = static_cast<std::size_t>(end) * 100;
        const auto computed = solve_blasius_topfer(domain);
        const auto expected_status = std::abs(computed.auxiliary_ddf_end) <= domain.decay_tolerance
                                   ? TopferStatus::success : TopferStatus::insufficient_domain;
        domains_passed = CFD_CHECK(domains_passed && computed.status == expected_status
            && computed.integrations == 1 && computed.profile.size() == domain.steps + 1);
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
        invalid_passed = CFD_CHECK(invalid(bad_config) && invalid_passed);
        bad_config = {}; bad_config.decay_tolerance = bad;
        invalid_passed = CFD_CHECK(invalid(bad_config) && invalid_passed);
    }
    TopferConfig bad;
    bad.steps = 0;
    invalid_passed = CFD_CHECK(invalid(bad) && invalid_passed);
    bad = {}; bad.steps = std::numeric_limits<std::size_t>::max();
    invalid_passed = CFD_CHECK(invalid(bad) && invalid_passed);
    bad = {}; bad.xi_max = std::numeric_limits<double>::denorm_min();
    invalid_passed = CFD_CHECK(invalid(bad) && invalid_passed);
    bad = {}; bad.xi_max = 1.0;
    const auto short_domain = solve_blasius_topfer(bad);
    const bool short_passed = CFD_CHECK(short_domain.status == TopferStatus::insufficient_domain
        && short_domain.integrations == 1 && short_domain.profile.size() == bad.steps + 1
        && std::abs(short_domain.profile.back().df - 1.0) < 1.0e-14
        && std::abs(short_domain.auxiliary_ddf_end) > bad.decay_tolerance);
    bad = {}; bad.xi_max = 1.0e100; bad.steps = 1;
    const auto failed = solve_blasius_topfer(bad);
    const bool numerical_passed = CFD_CHECK(failed.status == TopferStatus::numerical_error
        && failed.integrations == 1 && failed.profile.empty());
    const auto shooting = solve_blasius_shooting();
    const bool comparison_passed = CFD_CHECK(shooting.status == ShootingStatus::success
        && result.status == TopferStatus::success && std::abs(shooting.s - result.s) < 1.0e-7);
    std::cout << "Shooting vs Topfer |delta_s|=" << std::abs(shooting.s - result.s) << "\n";
    std::cout << "Topfer checks: profile=" << profile_passed << " grids=" << grids_passed
              << " domains=" << domains_passed << " invalid=" << invalid_passed
              << " insufficient_domain=" << short_passed << " numerical=" << numerical_passed
              << " comparison=" << comparison_passed << " (1=PASS)\n";
    return profile_passed && grids_passed && domains_passed && invalid_passed && short_passed
        && numerical_passed && comparison_passed;
}

/** @brief Локаль с десятичной запятой для проверки независимости CSV от настроек потока. */
class CommaDecimal : public std::numpunct<char> {
protected:
    /** @brief Задаёт десятичную запятую. @return Символ запятой. */
    char do_decimal_point() const override { return ','; }
};

/** @brief Буфер, отклоняющий запись, для проверки ошибки ввода-вывода. */
class RejectingBuffer : public std::streambuf {
protected:
    /** @brief Имитирует отказ записи блока.
     * @param data Неиспользуемые данные. @param count Запрошенный размер.
     * @return Ноль записанных символов.
     */
    std::streamsize xsputn(const char* /* data */, std::streamsize /* count */) override { return 0; }
};

/** @brief Строковый буфер с ошибкой синхронизации для проверки отложенных ошибок. */
class FlushFailBuffer : public std::stringbuf {
protected:
    /** @brief Имитирует ошибку flush. @return -1, признак ошибки синхронизации. */
    int sync() override { return -1; }
};

/**
 * @brief Проверяет схему CSV и побитовое восстановление всех компонент профиля.
 * @param csv Содержимое таблицы с заголовком eta,f,df,ddf.
 * @param profile Эталонные точки в ожидаемом порядке.
 * @return true при точном восстановлении и отсутствии лишних строк и столбцов.
 */
bool check_csv_roundtrip(std::string_view csv,
                         std::span<const cfd::boundary_layer::SimilaritySample> profile)
{
    std::istringstream input{std::string(csv)};
    bool passed = true;
    std::string line;
    passed = CFD_CHECK(std::getline(input, line) && line == "eta,f,df,ddf") && passed;
    for (const auto& point : profile) {
        if (!CFD_CHECK(static_cast<bool>(std::getline(input, line)))) { return false; }
        std::istringstream row(line);
        for (double expected : {point.eta, point.f, point.df, point.ddf}) {
            std::string token;
            const bool has_token = static_cast<bool>(std::getline(row, token, ','));
            double actual = 0.0;
            const auto parsed = std::from_chars(token.data(), token.data() + token.size(), actual);
            passed = CFD_CHECK(has_token && parsed.ec == std::errc{}
                && parsed.ptr == token.data() + token.size()
                && std::bit_cast<std::uint64_t>(actual) == std::bit_cast<std::uint64_t>(expected)) && passed;
        }
        passed = CFD_CHECK(!std::getline(row, line, ',')) && passed;
    }
    passed = CFD_CHECK(!std::getline(input, line)) && passed;
    return passed;
}

/**
 * @brief Проверяет CSV: схему, порядок, обратное чтение double, локаль, неверные данные и ошибки потока.
 * @details Для конечных значений требуется побитовое восстановление, включая отрицательный ноль.
 * @return true, если выполнены все критерии; при ошибке выводится конкретное условие.
 * @throws std::bad_alloc При недостатке памяти для проверочных строк и профилей.
 */
bool check_csv_export()
{
    using cfd::boundary_layer::SimilaritySample;
    using cfd::io::export_profile_csv;
    const std::vector<SimilaritySample> profile{
        {1.25, std::nextafter(1.0, 2.0), -0.0, std::numeric_limits<double>::min()},
        {-2.5, std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest(),
            std::numeric_limits<double>::denorm_min()},
        {0.0, 1.0 / 3.0, 1.0e-200, 1.0e200}
    };
    std::ostringstream output;
    output.imbue(std::locale(std::locale::classic(), new CommaDecimal));
    output << std::fixed << std::showpos << std::setprecision(2);
    const auto flags = output.flags();
    const auto precision = output.precision();
    const auto locale = output.getloc();
    export_profile_csv(output, profile);
    bool passed = CFD_CHECK(output.flags() == flags && output.precision() == precision
                            && output.getloc() == locale);
    passed = CFD_CHECK(check_csv_roundtrip(output.str(), profile)) && passed;
    std::ostringstream classic;
    export_profile_csv(classic, profile);
    passed = CFD_CHECK(output.str() == classic.str()) && passed;
    std::ostringstream empty;
    export_profile_csv(empty, {});
    passed = CFD_CHECK(empty.str() == "eta,f,df,ddf\n") && passed;
    for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()}) {
        for (int component = 0; component < 4; ++component) {
            auto invalid = profile;
            auto& last = invalid.back();
            switch (component) {
            case 0: last.eta = bad; break;
            case 1: last.f = bad; break;
            case 2: last.df = bad; break;
            case 3: last.ddf = bad; break;
            }
            std::ostringstream destination;
            bool rejected = false;
            try { export_profile_csv(destination, invalid); }
            catch (const std::invalid_argument&) { rejected = true; }
            passed = CFD_CHECK(rejected && destination.str().empty()) && passed;
        }
    }
    const auto write_fails = [&](std::ostream& destination) {
        try { export_profile_csv(destination, profile); }
        catch (const std::ios_base::failure&) { return true; }
        return false;
    };
    RejectingBuffer rejected_buffer;
    std::ostream rejected(&rejected_buffer);
    passed = CFD_CHECK(write_fails(rejected)) && passed;
    RejectingBuffer throwing_buffer;
    std::ostream throwing(&throwing_buffer);
    throwing.exceptions(std::ios::badbit | std::ios::failbit);
    passed = CFD_CHECK(write_fails(throwing)) && passed;
    FlushFailBuffer flush_buffer;
    std::ostream flush_failed(&flush_buffer);
    passed = CFD_CHECK(write_fails(flush_failed)) && passed;
    std::ostringstream initially_bad;
    initially_bad.setstate(std::ios::badbit);
    passed = CFD_CHECK(write_fails(initially_bad)) && passed;
    const auto shooting = cfd::boundary_layer::solve_blasius_shooting();
    const auto topfer = cfd::boundary_layer::solve_blasius_topfer();
    passed = CFD_CHECK(shooting.status == cfd::boundary_layer::ShootingStatus::success
        && topfer.status == cfd::boundary_layer::TopferStatus::success) && passed;
    for (const auto* solved : {&shooting.profile, &topfer.profile}) {
        std::ostringstream destination;
        export_profile_csv(destination, *solved);
        passed = CFD_CHECK(check_csv_roundtrip(destination.str(), *solved)) && passed;
    }
    std::cout << "CSV header/order/columns/roundtrip/locale/empty/invalid/write/flush: "
              << (passed ? "PASS" : "FAIL") << '\n';
    return passed;
}

#undef CFD_CHECK

} // Анонимное пространство имён.

/**
 * @brief Запускает одну независимую группу численных тестов по имени из CTest.
 * @param argc Число аргументов; ожидаются имя программы и имя группы.
 * @param argv Имя одной из шести групп: rk4, blasius_rhs, blasius_ivp, blasius_shooting, blasius_topfer, csv_export.
 * @return 0 при успехе, 1 при ошибке проверки или исключении, 2 при неверном аргументе.
 */
int main(int argc, char* argv[])
{
    if (argc != 2) {
        std::cerr << "Expected one test group name.\n";
        return 2;
    }
    const std::string_view group = argv[1];
    std::cout << std::scientific << std::setprecision(12);
    try {
        bool passed = false;
        if (group == "rk4") { passed = check_rk4(); }
        else if (group == "blasius_rhs") { passed = check_blasius(); }
        else if (group == "blasius_ivp") { passed = check_blasius_integration(); }
        else if (group == "blasius_shooting") { passed = check_blasius_shooting(); }
        else if (group == "blasius_topfer") { passed = check_blasius_topfer(); }
        else if (group == "csv_export") { passed = check_csv_export(); }
        else {
            std::cerr << "Unknown test group: " << group << '\n';
            return 2;
        }
        std::cout << group << (passed ? ": PASS\n" : ": FAIL\n");
        return passed ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << group << ": exception: " << error.what() << '\n';
        return 1;
    }
}
