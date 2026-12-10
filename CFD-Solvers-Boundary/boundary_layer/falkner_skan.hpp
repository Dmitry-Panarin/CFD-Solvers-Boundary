#pragma once

#include "boundary_layer/blasius.hpp"

#include <string>

namespace cfd::boundary_layer {

inline constexpr double minimum_beta = -0.18; ///< Нижняя граница основной ветви прототипа.
inline constexpr double maximum_beta = 1.0; ///< Верхняя граница основной ветви прототипа.

/** @brief Параметры равномерной безразмерной сетки краевой задачи. */
struct FalknerSkanConfig {
    double beta = 0.0; ///< Параметр градиента давления.
    double eta_max = 10.0; ///< Первая конечная граница; проверка добавляет 4.
    std::size_t steps = 400; ///< Число интервалов первой сетки.
};

/** @brief Диагностика решения и две независимые оценки чувствительности. */
struct FalknerSkanResult {
    std::vector<SimilaritySample> profile; ///< Профиль на сгущённой расширенной сетке.
    std::string error; ///< Причина отказа; пусто при успехе.
    std::size_t iterations = 0; ///< Суммарное число поправок Ньютона.
    std::optional<double> residual; ///< Максимальная невязка дискретных уравнений.
    std::optional<double> mesh_change; ///< Изменение f' и f''(0) после сгущения.
    std::optional<double> domain_change; ///< Изменение f' и f''(0) после расширения.
};

/** @brief Решает задачу Фолкнера — Скэна на ветви с положительным трением.
 * @details Использует неявную схему средних точек и продолжение по beta от Блазиуса.
 * При beta=0 возвращает профиль Тёпфера. При отказе профиль пуст.
 */
[[nodiscard]] FalknerSkanResult solve_falkner_skan(const FalknerSkanConfig& config = {});

} // Пространство имён cfd::boundary_layer.
