#pragma once

#include "flow/flow.hpp"

#include <array>
#include <cstdint>
#include <random>

namespace cfd::simulation {

/** @brief Частица и кольцевая история положений в метрах. */
struct Particle {
    static constexpr std::size_t capacity = 12; ///< Максимальная длина следа.
    flow::Point position{};
    std::array<flow::Point, capacity> history{};
    std::size_t next = 0;
    std::size_t count = 0;
};

/** @brief Переносит точку одним шагом RK4, возвращая пустой результат при выходе. */
[[nodiscard]] std::optional<flow::Point> advect(const flow::StructuredGrid& grid,
                                                flow::Point point, double step);

/** @brief Строит стационарную линию тока вперёд и назад от заданного семени. */
[[nodiscard]] std::vector<flow::Point> trace(const flow::StructuredGrid& grid, flow::Point seed);

/** @brief Частицы с фиксированным шагом, аккумулятором времени и ограниченной историей. */
class ParticleSystem {
public:
    /** @brief Заново создаёт до 10000 частиц на входе и переустанавливает seed. */
    void reset(const flow::StructuredGrid& grid, std::size_t count, std::uint32_t seed);
    /** @brief Добавляет экранное время с множителем скорости; ограничивает догоняющие шаги. */
    void advance(const flow::StructuredGrid& grid, double elapsed, double speed);
    /** @brief Возвращает состояние частиц для чтения и визуализации. */
    [[nodiscard]] const auto& particles() const { return particles_; }
    /** @brief Возвращает вычисленное физическое время, с. */
    [[nodiscard]] double time() const { return time_; }
    /** @brief Возвращает фиксированный физический шаг текущего поля, с. */
    [[nodiscard]] double step() const { return step_; }

private:
    /** @brief Выпускает частицу с новой координатой y и очищает след. */
    void release(Particle& particle, const flow::StructuredGrid& grid);

    std::vector<Particle> particles_;
    std::mt19937 generator_;
    double step_ = 0.002, time_ = 0, accumulator_ = 0;
    std::size_t ticks_ = 0;
};

} // Пространство имён cfd::simulation.
