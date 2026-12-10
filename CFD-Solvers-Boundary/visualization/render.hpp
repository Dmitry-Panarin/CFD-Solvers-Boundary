#pragma once

#include "simulation/advection.hpp"
#include <raylib.h>

namespace visual {

inline constexpr Color background{12, 18, 27, 255};
inline constexpr Color panel{20, 29, 42, 255};
inline constexpr Color input{28, 40, 56, 255};
inline constexpr Color border{49, 69, 89, 255};
inline constexpr Color muted{157, 181, 201, 255};
inline constexpr Color ink{227, 239, 249, 255};
inline constexpr Color accent{93, 222, 214, 255};
inline constexpr Color amber{255, 185, 112, 255};
inline constexpr std::array factors{1, 5, 10, 25, 50};
inline constexpr std::array maps{"u [m/s]", "u/Ue [1]", "v [m/s]", "|V| [m/s]"};
inline constexpr std::array charts{"f(eta)", "f'(eta)", "f''(eta)", "u(y) [m/s]",
                                  "v(y) [m/s]", "delta99(x) [m]", "Cf(x) [1]"};
namespace flow = cfd::flow;
namespace simulation = cfd::simulation;

/** @brief Формирует компактную строку для числа. */
std::string number(double value, int precision = 5);
/** @brief Владеет текстурой встроенного JetBrains Mono для всего интерфейса. */
class Text {
public:
    /** @brief Загружает шрифт после создания окна. */
    Text();
    /** @brief Освобождает шрифт до закрытия окна. */
    ~Text();
    /** @brief Запрещает копирование владельца. */
    Text(const Text&) = delete;
    /** @brief Запрещает копирующее присваивание. */
    Text& operator=(const Text&) = delete;
    /** @brief Измеряет ширину строки в пикселях. */
    [[nodiscard]] float width(const std::string& text, int size) const;
    /** @brief Рисует текст интерфейса. */
    void label(const std::string& text, int x, int y, int size = 15, Color color = ink) const;
    /** @brief Обрезает текст по ширине ячейки. */
    void clipped(std::string text, int x, int y, int width, Color color = ink) const;
    /** @brief Рисует кнопку и возвращает факт щелчка. */
    bool button(Rectangle rect, const std::string& text, bool active = false) const;

private:
    Font font_{};
};
/** @brief Рисует ползунок и обрабатывает перетаскивание. */
double slider(Rectangle rect, double value, double low, double high, bool& grabbed);

/** @brief Камера хранит параметры экранного представления. */
struct Camera {
    double zoom = 1, pan_x = 0, pan_y = 0;
    std::size_t factor = 2;
    /** @brief Сбрасывает приближение и смещение. */
    void fit() { zoom = 1; pan_x = pan_y = 0; }
};

/** @brief Преобразование из метров в пиксели с перевёрнутой осью y. */
struct Transform {
    double x0, y0, sx, sy, xmin;
    /** @brief Переводит физическую точку в экранную. */
    [[nodiscard]] Vector2 screen(flow::Point p) const;
    /** @brief Переводит экранную точку в физическую. */
    [[nodiscard]] flow::Point physical(Vector2 p) const;
};

/** @brief Подгоняет пропорции области под холст и применяет настройки камеры. */
Transform transform(Rectangle viewport, const flow::FlowConfig& config, const Camera& camera);

/** @brief Видимость визуальных слоёв и политика длины стрелок. */
struct Layers {
    bool map = true, grid = false, vectors = true, particles = true;
    bool trails = true, stream = true, boundary = true, normalized = true;
};

/** @brief Текстура и реальные пределы скалярного поля. */
class FieldTexture {
public:
    /** @brief Создаёт объект до загрузки пикселей. */
    FieldTexture() = default;
    /** @brief Освобождает видеопамять. */
    ~FieldTexture();
    /** @brief Запрещает копирование владельца. */
    FieldTexture(const FieldTexture&) = delete;
    /** @brief Запрещает копирующее присваивание. */
    FieldTexture& operator=(const FieldTexture&) = delete;
    /** @brief Перестраивает текстуру из узлов сетки. */
    void update(const flow::FlowSolution& solution, int mode);
    /** @brief Рисует цветовое поле в физическом прямоугольнике. */
    void draw(Rectangle destination) const;
    /** @brief Рисует шкалу и границы выбранной величины. */
    void legend(Rectangle view, const Text& ui) const;
    /** @brief Возвращает индекс величины в текстуре. */
    [[nodiscard]] int mode() const { return mode_; }

private:
    /** @brief Возвращает цвет по последовательной или расходящейся шкале. */
    [[nodiscard]] Color color(double value) const;
    Texture2D texture_{};
    int mode_ = -1;
    double minimum_ = 0, maximum_ = 0;
};

/** @brief Рисует физические слои в пределах обрезаемого холста. */
void draw_canvas(Rectangle view, const Camera& camera, const Layers& layers,
                 const flow::FlowSolution& solution, const FieldTexture& field,
                 const simulation::ParticleSystem& particles,
                 const std::vector<std::vector<flow::Point>>& lines, double section, const Text& ui);
/** @brief Отсчёты научного графика и номер выбранной величины. */
struct PlotSeries {
    std::array<flow::Point, 160> points{};
    int chart = -1;
};

/** @brief Вычисляет график из принятого решения для заданного сечения. */
[[nodiscard]] PlotSeries sample_plot(const flow::FlowSolution& solution, int chart, double section);
/** @brief Рисует готовые отсчёты в координатах и единицах выбранной величины. */
void plot(Rectangle rect, const PlotSeries& series, const Text& ui);

} // Пространство имён visual.
