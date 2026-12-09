#pragma once

#include <array>
#include <cstddef>
#include <utility>

namespace cfd::numerics {

/** @brief Вектор состояния с фиксированной размерностью и компонентами double.
 * @tparam N Число уравнений; единицы компонент задаются решаемой системой.
 */
template <std::size_t N>
using State = std::array<double, N>;

/**
 * @brief Выполняет один классический явный шаг Рунге — Кутты четвёртого порядка.
 * @details Для y'=F(t,y) использует четыре стадии при t, t+h/2, t+h/2, t+h.
 * Локальная погрешность O(h^5), глобальная O(h^4) для достаточно гладкой задачи.
 * @tparam N Размерность системы.
 * @tparam Derivative Тип вызываемого объекта F(double, const State<N>&), возвращающего State<N>.
 * @param derivative Правая часть системы, допускающая четыре последовательных вызова.
 * @param t Текущая независимая переменная.
 * @param state Исходный вектор состояния.
 * @param h Шаг в единицах t; может быть нулевым или отрицательным.
 * @return Новое состояние при t+h.
 * @throws Исключения из derivative передаются вызывающему коду.
 * @pre Правая часть определена на всех стадиях шага.
 * @post Исходное состояние не изменяется через переданную константную ссылку.
 * @note Хранилище стадий не выделяет динамическую память; поведение derivative задаёт вызывающий код.
 * @warning Контроль погрешности, конечности и адаптация шага отсутствуют; явная схема условно устойчива.
 */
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

} // Пространство имён cfd::numerics.
