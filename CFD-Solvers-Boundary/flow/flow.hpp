#pragma once

#include "boundary_layer/falkner_skan.hpp"
#include "numerics/similarity_profile.hpp"

#include <optional>

namespace cfd::flow {

/** @brief Поддерживаемые сочетания модели и численного метода. */
enum class Method { topfer, shooting, falkner_skan };

/** @brief Конфигурация эксперимента; размерные параметры заданы в SI. */
struct FlowConfig {
    Method method = Method::topfer; ///< Метод и соответствующая модель.
    double beta = 0; ///< Параметр Фолкнера — Скэна, для Блазиуса равен нулю.
    double u_ref = 1; ///< Опорная скорость, м/с.
    double x_ref = 1; ///< Опорная координата, м.
    double nu = 1.5e-5; ///< Кинематическая вязкость, м²/с.
    double rho = 1.225; ///< Плотность, кг/м³.
    double x_min = 0.08; ///< Входная координата, м.
    double x_max = 1; ///< Выходная координата, м.
    double height = 0.036; ///< Высота области, м.
    std::size_t nx = 160; ///< Число узлов вдоль стенки.
    std::size_t ny = 100; ///< Число узлов поперёк стенки.
    std::size_t steps = 400; ///< Число интервалов начального профиля.
    double eta_max = 10; ///< Конечная eta или xi до масштабирования Тёпфера.
};

/** @brief Точка в физических координатах, м, ось y направлена от стенки. */
struct Point { double x; double y; };
/** @brief Компоненты скорости в физических координатах, м/с. */
struct Velocity { double u; double v; };
/** @brief Один узел равномерной сетки. */
struct Node { Point point; Velocity velocity; };

/** @brief Прямоугольная равномерная сетка, узлы хранятся рядами по y. */
class StructuredGrid {
public:
    /** @brief Создаёт сетку из скоростей, заданных рядами от стенки к внешней границе. */
    StructuredGrid(Point minimum, Point maximum, std::size_t nx, std::size_t ny,
                   std::vector<Velocity> velocities);

    /** @brief Возвращает узел с проверкой обоих индексов. */
    [[nodiscard]] const Node& at(std::size_t i, std::size_t j) const;
    /** @brief Билинейно интерполирует компоненты в замкнутой области. */
    [[nodiscard]] std::optional<Velocity> sample(Point point) const;
    /** @brief Проверяет принадлежность замкнутой области. */
    [[nodiscard]] bool contains(Point point) const;
    /** @brief Возвращает нижний левый угол, м. */
    [[nodiscard]] Point minimum() const { return minimum_; }
    /** @brief Возвращает верхний правый угол, м. */
    [[nodiscard]] Point maximum() const { return maximum_; }
    /** @brief Возвращает шаги сетки, м. */
    [[nodiscard]] Point spacing() const { return spacing_; }
    /** @brief Возвращает количество узлов по x. */
    [[nodiscard]] std::size_t nx() const { return nx_; }
    /** @brief Возвращает количество узлов по y. */
    [[nodiscard]] std::size_t ny() const { return ny_; }
    /** @brief Возвращает узлы в порядке хранения. */
    [[nodiscard]] const auto& nodes() const { return nodes_; }

private:
    Point minimum_, maximum_, spacing_;
    std::size_t nx_, ny_;
    std::vector<Node> nodes_;
};

/** @brief Безразмерные интегралы и толщина в координате подобия. */
struct SimilarityMetrics {
    double eta99, displacement, momentum;
};

/** @brief Параметры поперечного сечения: толщины в м, напряжение в Па. */
struct BoundaryLayerMetrics {
    double delta99, delta_star, theta, shape, tau_wall, cf, reynolds;
};

/** @brief Диагностика с полями, применимыми к выбранному методу. */
struct Diagnostics {
    std::optional<double> residual; ///< Невязка дискретной схемы или метода стрельбы.
    std::optional<double> boundary_residual; ///< Модуль отклонения f'(eta_max) от 1.
    std::optional<double> mesh_change, domain_change; ///< Проверки устойчивости профиля.
    std::optional<std::size_t> iterations, integrations;
};

/** @brief Успешно рассчитанное поле и ровно та конфигурация, которой оно соответствует. */
struct FlowSolution {
    FlowConfig config;
    numerics::SimilarityProfile profile;
    StructuredGrid grid;
    SimilarityMetrics similarity;
    Diagnostics diagnostics;

    /** @brief Вычисляет характеристики в сечении внутри расчётной области. */
    [[nodiscard]] BoundaryLayerMetrics metrics(double x) const;
};

/** @brief Возвращает показатель степенного закона внешнего потока. */
[[nodiscard]] double exponent(double beta);
/** @brief Возвращает внешнюю скорость Ue(x), м/с, при допустимой конфигурации. */
[[nodiscard]] double external_velocity(const FlowConfig& config, double x);
/** @brief Возвращает коэффициент перевода eta в метры при допустимой конфигурации. */
[[nodiscard]] double similarity_length(const FlowConfig& config, double x);
/** @brief Восстанавливает u=psi_y, v=-psi_x; за eta_max продолжает затухший профиль.
 * @pre Конфигурация допустима, конец профиля удовлетворяет критерию внешнего потока.
 */
[[nodiscard]] Velocity physical_velocity(const FlowConfig& config,
    const numerics::SimilarityProfile& profile, Point point);
/** @brief Вычисляет толщину по первому пересечению и интегралы методом Гаусса. */
[[nodiscard]] SimilarityMetrics integrate_metrics(const numerics::SimilarityProfile& profile);
/** @brief Проверяет параметры и строит согласованные профиль, метрики и поле.
 * @throws std::invalid_argument При недопустимой конфигурации.
 * @throws std::runtime_error Если метод не дал физически пригодного профиля.
 */
[[nodiscard]] FlowSolution solve(const FlowConfig& config);
/** @brief Возвращает стабильное имя метода для интерфейса и экспорта. */
[[nodiscard]] const char* method_name(Method method);

} // Пространство имён cfd::flow.
