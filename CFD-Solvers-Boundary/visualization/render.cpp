#include "visualization/render.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <stdexcept>

namespace visual {
namespace {

constexpr unsigned char font_data[]{
#include "jetbrains_mono.inc"
};

/** @brief Выполняет линейное смешивание каналов двух цветов. */
Color mix(Color a, Color b, double t)
{
    return {static_cast<unsigned char>(std::lerp(a.r, b.r, t)),
            static_cast<unsigned char>(std::lerp(a.g, b.g, t)),
            static_cast<unsigned char>(std::lerp(a.b, b.b, t)), 255};
}

/** @brief Рисует стрелку из экранных компонент вектора. */
void arrow(Vector2 a, double dx, double dy)
{
    const double length = std::hypot(dx, dy);
    if (length < 1) return;
    const Vector2 b{a.x + float(dx), a.y + float(dy)};
    const double tip = std::min(4.0, length * 0.4);
    const double ux = dx / length, uy = dy / length;
    const auto color = Fade(ink, 0.65f);
    DrawLineEx(a, b, 1, color);
    DrawLineV(b, {b.x - float(tip * (ux + 0.55 * uy)), b.y - float(tip * (uy - 0.55 * ux))}, color);
    DrawLineV(b, {b.x - float(tip * (ux - 0.55 * uy)), b.y - float(tip * (uy + 0.55 * ux))}, color);
}

} // Пространство имён без внешнего связывания.

std::string number(double value, int precision)
{
    std::array<char, 48> buffer{};
    const auto r = std::to_chars(buffer.data(), buffer.data() + buffer.size(),
                                 value, std::chars_format::general, precision);
    return r.ec == std::errc{} ? std::string(buffer.data(), r.ptr) : "?";
}

Text::Text()
{
    font_ = LoadFontFromMemory(".ttf", font_data, int(sizeof(font_data)), 30, nullptr, 95);
    if (!IsFontValid(font_) || font_.texture.id == GetFontDefault().texture.id) {
        throw std::runtime_error("Could not load JetBrains Mono");
    }
    SetTextureFilter(font_.texture, TEXTURE_FILTER_BILINEAR);
}

Text::~Text()
{
    UnloadFont(font_);
}

float Text::width(const std::string& text, int size) const
{
    return MeasureTextEx(font_, text.c_str(), float(size), 0).x;
}

void Text::label(const std::string& text, int x, int y, int size, Color color) const
{
    DrawTextEx(font_, text.c_str(), {float(x), float(y)}, float(size), 0, color);
}

void Text::clipped(std::string text, int x, int y, int max_width, Color color) const
{
    if (width(text, 14) > max_width) {
        while (!text.empty() && width(text + "...", 14) > max_width) text.pop_back();
        text += "...";
    }
    label(text, x, y, 14, color);
}

bool Text::button(Rectangle r, const std::string& text, bool active) const
{
    const bool hover = CheckCollisionPointRec(GetMousePosition(), r);
    DrawRectangleRec(r, active ? Color{35, 73, 77, 255} : hover ? border : input);
    DrawRectangleLinesEx(r, 1, active ? accent : border);
    clipped(text, int(r.x) + 7, int(r.y + (r.height - 14) / 2), int(r.width) - 12, active ? accent : ink);
    return hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
}

double slider(Rectangle r, double value, double low, double high, bool& grabbed)
{
    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) grabbed = CheckCollisionPointRec(GetMousePosition(), r);
    grabbed = grabbed && IsMouseButtonDown(MOUSE_BUTTON_LEFT);
    if (grabbed) value = std::lerp(low, high, std::clamp(double((GetMouseX() - r.x) / r.width), 0.0, 1.0));
    DrawRectangle(int(r.x), int(r.y + r.height / 2 - 2), int(r.width), 4, border);
    DrawCircleV({r.x + r.width * float((std::clamp(value, low, high) - low) / (high - low)),
                 r.y + r.height / 2}, 5, accent);
    return value;
}

Vector2 Transform::screen(flow::Point p) const
{
    return {float(x0 + (p.x - xmin) * sx), float(y0 - p.y * sy)};
}

flow::Point Transform::physical(Vector2 p) const
{
    return {xmin + (p.x - x0) / sx, (y0 - p.y) / sy};
}

Transform transform(Rectangle view, const flow::FlowConfig& c, const Camera& camera)
{
    const double width = c.x_max - c.x_min;
    const double factor = factors[camera.factor];
    const double sx = std::min((view.width - 65) / width,
        (view.height - 68) / (c.height * factor)) * camera.zoom;
    const double sy = sx * factor;
    return {view.x + (view.width - sx * width) / 2 + camera.pan_x,
            view.y + (view.height + sy * c.height) / 2 + camera.pan_y, sx, sy, c.x_min};
}

FieldTexture::~FieldTexture()
{
    if (texture_.id) UnloadTexture(texture_);
}

Color FieldTexture::color(double value) const
{
    if (mode_ == 2) {
        const double bound = std::max(std::abs(minimum_), std::abs(maximum_));
        const double t = bound > 0 ? std::clamp(value / bound, -1.0, 1.0) : 0;
        return mix(Color{34, 47, 67, 255}, t < 0 ? Color{114, 173, 255, 255} : amber, std::abs(t));
    }
    const double t = maximum_ > minimum_ ? (value - minimum_) / (maximum_ - minimum_) : 0;
    constexpr Color mid{23, 111, 151, 255};
    return t < 0.55 ? mix(Color{18, 28, 57, 255}, mid, t / 0.55)
                    : mix(mid, Color{125, 231, 193, 255}, (t - 0.55) / 0.45);
}

void FieldTexture::update(const flow::FlowSolution& solution, int mode)
{
    const auto& grid = solution.grid;
    mode_ = mode;
    std::vector<double> values;
    values.reserve(grid.nodes().size());
    for (const auto& node : grid.nodes()) {
        const auto [u, v] = node.velocity;
        switch (mode) {
        case 0: values.push_back(u); break;
        case 1: values.push_back(u / flow::external_velocity(solution.config, node.point.x)); break;
        case 2: values.push_back(v); break;
        default: values.push_back(std::hypot(u, v)); break;
        }
    }
    const auto [low, high] = std::minmax_element(values.begin(), values.end());
    minimum_ = *low;
    maximum_ = *high;
    std::vector<Color> pixels(values.size());
    for (std::size_t j = 0; j < grid.ny(); ++j) {
        for (std::size_t i = 0; i < grid.nx(); ++i) {
            pixels[(grid.ny() - 1 - j) * grid.nx() + i] = color(values[j * grid.nx() + i]);
        }
    }
    const Image image{pixels.data(), int(grid.nx()), int(grid.ny()), 1, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8};
    if (texture_.id) UnloadTexture(texture_);
    texture_ = LoadTextureFromImage(image);
    SetTextureFilter(texture_, TEXTURE_FILTER_BILINEAR);
}

void FieldTexture::draw(Rectangle rect) const
{
    if (texture_.id) {
        DrawTexturePro(texture_, {0.5f, 0.5f, float(texture_.width - 1), float(texture_.height - 1)},
                       rect, {}, 0, WHITE);
    }
}

void FieldTexture::legend(Rectangle view, const Text& ui) const
{
    const int x = int(view.x), y = int(view.y + view.height) + 10, w = int(view.width);
    for (int i = 0; i < w; ++i) {
        DrawRectangle(x + i, y, 1, 7, color(std::lerp(minimum_, maximum_, double(i) / (w - 1))));
    }
    ui.label(number(minimum_, 4), x, y + 11, 14, muted);
    const auto max_text = number(maximum_, 4);
    ui.label(max_text, x + w - int(ui.width(max_text, 14)), y + 11, 14, muted);
    if (mode_ == 2) {
        const double range = maximum_ - minimum_;
        const double zero = range > 0 ? std::clamp(-minimum_ / range, 0.0, 1.0) : 0.5;
        const int p = x + int(zero * (w - 1));
        DrawLine(p, y - 3, p, y + 8, ink);
        if (zero > 0.12 && zero < 0.88) ui.label("0", p - 3, y + 11, 14);
    }
    ui.label(maps[mode_], x + w / 2 - 28, y + 28, 14, muted);
}

void draw_canvas(Rectangle view, const Camera& camera, const Layers& layers,
                 const flow::FlowSolution& solution, const FieldTexture& field,
                 const simulation::ParticleSystem& particles,
                 const std::vector<std::vector<flow::Point>>& lines, double section, const Text& ui)
{
    DrawRectangleRec(view, Color{14, 24, 36, 255});
    DrawRectangleLinesEx(view, 1, border);
    const auto& c = solution.config;
    const auto& grid = solution.grid;
    const auto tr = transform(view, c, camera);
    const auto tl = tr.screen({c.x_min, c.height});
    const auto br = tr.screen({c.x_max, 0});
    const Rectangle rect{tl.x, tl.y, br.x - tl.x, br.y - tl.y};
    BeginScissorMode(int(view.x + 1), int(view.y + 1), int(view.width - 2), int(view.height - 2));
    DrawRectangleRec(rect, input);
    if (layers.map) field.draw(rect);
    DrawRectangleLinesEx(rect, 1, border);
    if (layers.grid) {
        for (std::size_t i = 0; i < grid.nx(); ++i) {
            const double x = grid.at(i, 0).point.x;
            DrawLineV(tr.screen({x, 0}), tr.screen({x, c.height}), Fade(muted, 0.18f));
        }
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            const double y = grid.at(0, j).point.y;
            DrawLineV(tr.screen({c.x_min, y}), tr.screen({c.x_max, y}), Fade(muted, 0.18f));
        }
    }
    if (layers.stream) {
        for (const auto& line : lines) {
            for (std::size_t i = 1; i < line.size(); ++i) {
                DrawLineV(tr.screen(line[i - 1]), tr.screen(line[i]), Fade(accent, 0.60f));
            }
        }
    }
    if (layers.vectors) {
        const double max_u = std::max(flow::external_velocity(c, c.x_min), flow::external_velocity(c, c.x_max));
        const double arrow_time = (c.x_max - c.x_min) / (46 * max_u);
        for (std::size_t j = 1; j < grid.ny(); j += std::max<std::size_t>(1, grid.ny() / 12)) {
            for (std::size_t i = 0; i < grid.nx(); i += std::max<std::size_t>(1, grid.nx() / 22)) {
                const auto& node = grid.at(i, j);
                const double dx = node.velocity.u * tr.sx, dy = -node.velocity.v * tr.sy;
                const double length = std::hypot(dx, dy);
                if (length > 0) {
                    const double factor = layers.normalized ? 12 / length : arrow_time;
                    arrow(tr.screen(node.point), dx * factor, dy * factor);
                }
            }
        }
    }
    if (layers.boundary) {
        for (std::size_t i = 1; i < grid.nx(); ++i) {
            const double a = grid.at(i - 1, 0).point.x, b = grid.at(i, 0).point.x;
            const double ya = solution.similarity.eta99 * flow::similarity_length(c, a);
            const double yb = solution.similarity.eta99 * flow::similarity_length(c, b);
            if (ya <= c.height || yb <= c.height) {
                const double f = ya == yb ? 0 : (c.height - ya) / (yb - ya);
                const double crossing = std::lerp(a, b, std::clamp(f, 0.0, 1.0));
                DrawLineEx(tr.screen(ya > c.height ? flow::Point{crossing, c.height} : flow::Point{a, ya}),
                           tr.screen(yb > c.height ? flow::Point{crossing, c.height} : flow::Point{b, yb}), 2, amber);
            }
        }
    }
    if (layers.trails) {
        for (const auto& p : particles.particles()) {
            const auto first = (p.next + p.capacity - p.count) % p.capacity;
            for (std::size_t i = 1; i < p.count; ++i) {
                DrawLineV(tr.screen(p.history[(first + i - 1) % p.capacity]),
                          tr.screen(p.history[(first + i) % p.capacity]),
                          Fade(ink, 0.28f * float(i) / float(p.capacity)));
            }
        }
    }
    if (layers.particles) {
        for (const auto& p : particles.particles()) {
            const auto marker = tr.screen(p.position);
            DrawRectangleV({marker.x - 1, marker.y - 1}, {2, 2}, Fade(ink, 0.8f));
        }
    }
    const double s = std::lerp(c.x_min, c.x_max, section);
    DrawLineV(tr.screen({s, 0}), tr.screen({s, c.height}), Fade(ink, 0.65f));
    DrawLineEx(tr.screen({c.x_min, 0}), tr.screen({c.x_max, 0}), 3, ink);
    for (int i = 0; i <= 4; ++i) {
        const double x = std::lerp(c.x_min, c.x_max, i / 4.0);
        const auto p = tr.screen({x, 0});
        DrawLineV(p, {p.x, p.y + 5}, muted);
        ui.label(number(x, 3), int(p.x) - 9, int(p.y) + 9, 13, muted);
    }
    for (int i = 1; i <= 4; ++i) {
        const double y = c.height * i / 4;
        const auto p = tr.screen({c.x_min, y});
        DrawLineV({p.x - 5, p.y}, p, muted);
        ui.label(number(y, 3), int(p.x) + 7, int(p.y) - 17, 13);
    }
    EndScissorMode();
    ui.label("y [m]", int(view.x) + 10, int(view.y) + 9, 14, muted);
    ui.label("x [m]", int(view.x + view.width) - 50, int(view.y + view.height) - 22, 14, muted);
}

PlotSeries sample_plot(const flow::FlowSolution& solution, int chart, double section)
{
    const auto& c = solution.config;
    const double section_x = std::lerp(c.x_min, c.x_max, section);
    PlotSeries series;
    series.chart = chart;
    auto& points = series.points;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double t = double(i) / (points.size() - 1);
        auto& p = points[i];
        if (chart < 3) {
            const auto s = solution.profile.sample(t * solution.profile.nodes().back().eta).value();
            p = {s.eta, std::array{s.f, s.df, s.ddf}[chart]};
        } else if (chart < 5) {
            const double y = c.height * t;
            const auto v = flow::physical_velocity(c, solution.profile, {section_x, y});
            p = {y, chart == 3 ? v.u : v.v};
        } else {
            const double x = std::lerp(c.x_min, c.x_max, t);
            const auto m = solution.metrics(x);
            p = {x, chart == 5 ? m.delta99 : m.cf};
        }
    }
    return series;
}

void plot(Rectangle r, const PlotSeries& series, const Text& ui)
{
    const auto& [points, chart] = series;
    double low = 0, high = 0;
    for (const auto& p : points) {
        low = std::min(low, p.y);
        high = std::max(high, p.y);
    }
    if (low == high) high = low + 1;
    DrawRectangleRec(r, background);
    for (int i = 0; i < 5; ++i) {
        const auto y = r.y + r.height * float(i) / 4;
        DrawLineV({r.x, y}, {r.x + r.width, y}, border);
        ui.label(number(std::lerp(high, low, i / 4.0), 2), int(r.x) - 45, int(y) - 5, 11, muted);
    }
    const auto screen = [&](flow::Point p) {
        return Vector2{r.x + r.width * float((p.x - points.front().x) / (points.back().x - points.front().x)),
                       r.y + r.height * float((high - p.y) / (high - low))};
    };
    for (std::size_t i = 1; i < points.size(); ++i) {
        DrawLineEx(screen(points[i - 1]), screen(points[i]), 2, accent);
    }
    ui.label(number(points.front().x, 3), int(r.x), int(r.y + r.height) + 6, 12, muted);
    ui.label(number(points.back().x, 3), int(r.x + r.width) - 36, int(r.y + r.height) + 6, 12, muted);
    ui.label(chart < 3 ? "eta [1]" : chart < 5 ? "y [m]" : "x [m]",
          int(r.x + r.width / 2) - 24, int(r.y + r.height) + 10, 12, muted);
}

} // Пространство имён visual.
