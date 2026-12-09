#include "boundary_layer/blasius.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>

/**
 * @brief Сравнивает Shooting и Topfer по медиане 31 запуска после прогрева.
 * @details Порядок методов чередуется. Замер включает построение результата,
 * но исключает вывод, подготовку таблиц и уничтожение результата.
 * @return 0 при успешных расчётах, 1 при ошибке решателя или исключении.
 * @warning Области и физические шаги различаются; время не является критерием CTest.
 */
int main()
{
    using namespace cfd::boundary_layer;
    constexpr double reference = 0.469599988;
    std::cout << std::scientific << std::setprecision(12);
    try {
        const auto shooting = solve_blasius_shooting();
        const auto result = solve_blasius_topfer();
        if (shooting.status != ShootingStatus::success || result.status != TopferStatus::success) {
            std::cerr << "Solver failed before timing.\n";
            return 1;
        }
        // Замер включает построение результата, но исключает вывод и уничтожение результата.
        // Прогрев и чередование порядка снижают влияние порядка запуска на сравнение методов.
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
        std::cout << "Benchmark (31 runs, microseconds; destruction excluded):\n";
        std::cout << "Method | f''(0) | reference_deviation | integrations | median_us | grid\n"
                  << "Shooting | " << shooting.s << " | " << std::abs(shooting.s - reference)
                  << " | " << shooting.integrations << " | " << shooting_times[15]
                  << " | eta_max=10, steps=1000, h_eta=0.01, residual_tolerance=1e-10\n"
                  << "Topfer | " << result.s << " | " << std::abs(result.s - reference)
                  << " | " << result.integrations << " | " << topfer_times[15]
                  << " | xi_max=10, steps=1000, h_xi=0.01, eta_max=" << result.eta_max
                  << ", h_eta=" << result.eta_max / 1000.0 << ", decay_tolerance=1e-10\n"
                  << "Shooting/Topfer median ratio=" << shooting_times[15] / topfer_times[15] << '\n';
#ifndef NDEBUG
        std::cout << "Debug build: use Release for performance comparisons.\n";
#endif
        return timing_passed ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "Benchmark exception: " << error.what() << '\n';
        return 1;
    }
}
