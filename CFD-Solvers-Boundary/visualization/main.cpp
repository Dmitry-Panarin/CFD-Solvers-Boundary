#include "visualization/render.hpp"
#include "io/experiment_export.hpp"

#include <rlgl.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {

using namespace visual;
constexpr int left = 282, right = 315, first_field = 185, field_step = 26;
constexpr std::array fields{"beta", "Uref [m/s]", "xref [m]", "nu [m^2/s]", "rho [kg/m^3]",
    "x min [m]", "x max [m]", "height [m]", "Nx", "Ny", "Profile steps", "Limit eta / xi",
    "Particles", "Seed"};

/** @brief Читает всю строку числового поля с проверкой диапазона. */
template <typename T>
T parse(const std::string& value)
{
    T result{};
    const auto first = value.data() + (!value.empty() && value.front() == '+');
    const auto last = value.data() + value.size();
    const auto parsed = std::from_chars(first, last, result);
    if (parsed.ec != std::errc{} || parsed.ptr != last) {
        throw std::invalid_argument("Invalid number: " + value);
    }
    return result;
}

/** @brief Хранит параметры ввода отдельно от принятого решения. */
struct Laboratory {
    flow::FlowSolution solution = flow::solve({});
    simulation::ParticleSystem particles;
    std::vector<std::vector<flow::Point>> lines;
    FieldTexture texture;
    PlotSeries graph;
    visual::Camera camera;
    Layers layers;
    std::array<std::string, fields.size()> edits{};
    flow::Method method = flow::Method::topfer;
    flow::Method blasius = flow::Method::topfer;
    int focus = -1, map = 1, chart = 1;
    double section = 0.65, graphed_section = -1, speed = 1;
    bool running = false, started = false, recalculate = false, reset = false, export_csv = false;
    bool beta_drag = false, speed_drag = false, section_drag = false, error = false;
    std::string status = "Initial field verified";

    /** @brief Загружает стандартные параметры в поля ввода. */
    void defaults()
    {
        const flow::FlowConfig c;
        edits = {number(c.beta), number(c.u_ref), number(c.x_ref), number(c.nu), number(c.rho),
                 number(c.x_min), number(c.x_max), number(c.height), std::to_string(c.nx),
                 std::to_string(c.ny), std::to_string(c.steps), number(c.eta_max), "1400", "12345"};
        method = blasius = flow::Method::topfer;
        focus = -1;
    }

    /** @brief Читает черновую конфигурацию с beta=0 для Блазиуса. */
    [[nodiscard]] flow::FlowConfig draft() const
    {
        return {method, method == flow::Method::falkner_skan ? parse<double>(edits[0]) : 0,
                parse<double>(edits[1]), parse<double>(edits[2]), parse<double>(edits[3]),
                parse<double>(edits[4]), parse<double>(edits[5]), parse<double>(edits[6]),
                parse<double>(edits[7]), parse<std::size_t>(edits[8]), parse<std::size_t>(edits[9]),
                parse<std::size_t>(edits[10]), parse<double>(edits[11])};
    }

    /** @brief Читает ограниченное число частиц и 32-битный seed. */
    [[nodiscard]] std::pair<std::size_t, std::uint32_t> particle_settings() const
    {
        const auto count = parse<std::size_t>(edits[12]);
        if (count < 100 || count > 10000) throw std::invalid_argument("Particle count must be 100 to 10000");
        return {count, parse<std::uint32_t>(edits[13])};
    }

    /** @brief Строит восемь линий тока с начальными точками на входе. */
    void seed_lines()
    {
        lines.clear();
        const auto& c = solution.config;
        for (const double f : {0.045, 0.11, 0.19, 0.28, 0.39, 0.53, 0.69, 0.85}) {
            lines.push_back(simulation::trace(solution.grid, {c.x_min, c.height * f}));
        }
    }

    /** @brief Выполняет действия; результат решателя применяется только после успеха. */
    void apply()
    {
        if (!(recalculate || reset || export_csv || map != texture.mode())) return;
        try {
            if (recalculate) {
                const auto [count, seed] = particle_settings();
                auto next = flow::solve(draft());
                solution = std::move(next);
                graph.chart = -1;
                particles.reset(solution.grid, count, seed);
                seed_lines();
                texture.update(solution, map);
                camera.fit();
                status = "New field verified";
            } else if (reset) {
                const auto [count, seed] = particle_settings();
                particles.reset(solution.grid, count, seed);
                status = "Particles reset";
            }
            if (map != texture.mode()) texture.update(solution, map);
            if (export_csv) {
                const auto directory = cfd::io::export_experiment("out/visualizer", solution);
                status = "Saved " + directory.generic_string();
            }
            if (recalculate || reset || export_csv) error = false;
        } catch (const std::exception& failure) {
            status = failure.what();
            error = true;
        }
        recalculate = reset = export_csv = false;
    }

    /** @brief Запускает, приостанавливает или продолжает физическое время. */
    void toggle_play()
    {
        running = !running;
        started = true;
    }
};

/** @brief Возвращает координаты числового поля в левой панели. */
Rectangle edit_rect(int index)
{
    return {128, float(first_field + index * field_step), 134, 22};
}

/** @brief Обрабатывает ввод текста с приоритетом над горячими клавишами. */
void keyboard(Laboratory& lab)
{
    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
        lab.focus = -1;
        for (int i = 0; i < int(lab.edits.size()); ++i) {
            if ((i || lab.method == flow::Method::falkner_skan) &&
                CheckCollisionPointRec(GetMousePosition(), edit_rect(i))) lab.focus = i;
        }
    }
    if (lab.focus >= 0) {
        auto& value = lab.edits[lab.focus];
        for (int c = GetCharPressed(); c != 0; c = GetCharPressed()) {
            if (c < 128 && std::string_view("0123456789.-+eE").find(char(c)) != std::string_view::npos &&
                value.size() < 19) value += char(c);
        }
        if ((IsKeyPressed(KEY_BACKSPACE) || IsKeyPressedRepeat(KEY_BACKSPACE)) && !value.empty()) value.pop_back();
        if (IsKeyPressed(KEY_DELETE) || (IsKeyDown(KEY_LEFT_CONTROL) && IsKeyPressed(KEY_A))) value.clear();
        if (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_ESCAPE)) lab.focus = -1;
        return;
    }
    if (IsKeyPressed(KEY_SPACE)) lab.toggle_play();
    if (IsKeyPressed(KEY_R)) lab.reset = true;
    if (IsKeyPressed(KEY_F)) lab.camera.fit();
    if (IsKeyPressed(KEY_G)) lab.layers.grid = !lab.layers.grid;
    if (IsKeyPressed(KEY_V)) lab.layers.vectors = !lab.layers.vectors;
    if (IsKeyPressed(KEY_P)) lab.layers.particles = !lab.layers.particles;
    if (IsKeyPressed(KEY_L)) lab.layers.stream = !lab.layers.stream;
    if (IsKeyPressed(KEY_B)) lab.layers.boundary = !lab.layers.boundary;
}

/** @brief Обрабатывает камеру, выбор сечения и пользовательские семена. */
void canvas_input(Laboratory& lab, Rectangle view)
{
    if (!CheckCollisionPointRec(GetMousePosition(), view)) return;
    const auto& c = lab.solution.config;
    const auto cursor = transform(view, c, lab.camera).physical(GetMousePosition());
    const double wheel = GetMouseWheelMove();
    if (wheel != 0) {
        lab.camera.zoom = std::clamp(lab.camera.zoom * std::pow(1.17, wheel), 0.2, 24.0);
        const auto anchor = transform(view, c, lab.camera).screen(cursor);
        lab.camera.pan_x += GetMouseX() - anchor.x;
        lab.camera.pan_y += GetMouseY() - anchor.y;
    }
    if (IsMouseButtonDown(MOUSE_BUTTON_RIGHT) || IsMouseButtonDown(MOUSE_BUTTON_MIDDLE)) {
        const auto delta = GetMouseDelta();
        lab.camera.pan_x += delta.x;
        lab.camera.pan_y += delta.y;
    }
    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT) && lab.solution.grid.contains(cursor)) {
        lab.section = (cursor.x - c.x_min) / (c.x_max - c.x_min);
        if ((IsKeyDown(KEY_LEFT_SHIFT) || IsKeyDown(KEY_RIGHT_SHIFT)) && lab.lines.size() < 24) {
            lab.lines.push_back(simulation::trace(lab.solution.grid, cursor));
            lab.layers.stream = true;
        }
    }
}

/** @brief Рисует конфигурацию расчёта, управление частицами и экспортом. */
void controls(Laboratory& lab, const Text& ui)
{
    DrawRectangle(12, 66, left - 12, GetScreenHeight() - 78, panel);
    ui.label("EXPERIMENT", 25, 80, 16, accent);
    if (ui.button({24, 104, 112, 25}, "Blasius", lab.method != flow::Method::falkner_skan)) lab.method = lab.blasius;
    if (ui.button({142, 104, 120, 25}, "Falkner-Skan", lab.method == flow::Method::falkner_skan)) {
        lab.method = flow::Method::falkner_skan;
    }
    const bool fs = lab.method == flow::Method::falkner_skan;
    if (ui.button({24, 134, 238, 24}, flow::method_name(lab.method)) && !fs) {
        lab.method = lab.blasius = lab.blasius == flow::Method::topfer ? flow::Method::shooting : flow::Method::topfer;
    }
    double beta = 0;
    bool beta_valid = true;
    if (fs) {
        try {
            beta = parse<double>(lab.edits[0]);
            beta_valid = std::isfinite(beta);
        } catch (const std::invalid_argument&) {
            beta_valid = false;
        }
        if (!beta_valid) beta = 0;
        const double changed = slider({28, 160, 230, 21}, beta,
            cfd::boundary_layer::minimum_beta, cfd::boundary_layer::maximum_beta, lab.beta_drag);
        if (lab.beta_drag) {
            lab.edits[0] = number(changed, 7);
            beta = changed;
            beta_valid = true;
        }
    } else {
        ui.label("beta fixed at 0 for Blasius", 25, 164, 14, muted);
    }
    for (int i = 0; i < int(fields.size()); ++i) {
        const auto r = edit_rect(i);
        ui.label(fields[i], 25, int(r.y) + 4, 14, muted);
        DrawRectangleRec(r, input);
        DrawRectangleLinesEx(r, 1, lab.focus == i ? accent : border);
        ui.clipped((i == 0 && !fs ? "0" : lab.edits[i]) + (lab.focus == i ? "|" : ""),
                int(r.x) + 6, int(r.y) + 4, 122);
    }
    const int y = first_field + int(fields.size()) * field_step;
    ui.label("m = " + (beta_valid && beta != 2 ? number(flow::exponent(beta)) : std::string("--")) +
          "   beta: [-0.18, 1.00]", 25, y + 4, 14, muted);
    if (ui.button({24, float(y + 25), 145, 28}, "Recalculate flow", true)) {
        lab.recalculate = true;
        lab.status = "Calculating flow...";
        lab.error = false;
    }
    if (ui.button({175, float(y + 25), 88, 28}, "Defaults")) lab.defaults();
    ui.label("PLAYBACK   " + number(lab.speed, 3) + "x", 25, y + 67, 15, accent);
    lab.speed = slider({28, float(y + 84), 230, 21}, lab.speed, 0.1, 4, lab.speed_drag);
    if (ui.button({24, float(y + 111), 91, 27}, lab.running ? "Pause" : lab.started ? "Resume" : "Start",
               lab.running)) lab.toggle_play();
    if (ui.button({121, float(y + 111), 142, 27}, "Reset particles")) lab.reset = true;
    if (ui.button({24, float(y + 143), 239, 28}, "Export CSV / active field")) lab.export_csv = true;
    ui.label("Delete clears the focused input", 25, y + 183, 13, muted);
}

/** @brief Рисует переключатели слоёв, цветовой шкалы и масштаба. */
void canvas_controls(Laboratory& lab, Rectangle view, const Text& ui)
{
    const float x = view.x, y = view.y - 66;
    const std::array names{"Map", "Grid", "Vectors", "Particles", "Trails", "Stream", "delta99"};
    auto& l = lab.layers;
    const std::array toggles{&l.map, &l.grid, &l.vectors, &l.particles, &l.trails, &l.stream, &l.boundary};
    const float w = (view.width - 24) / 7;
    for (std::size_t i = 0; i < names.size(); ++i) {
        if (ui.button({x + float(i) * (w + 4), y, w, 25}, names[i], *toggles[i])) *toggles[i] = !*toggles[i];
    }
    if (ui.button({x, y + 32, 108, 25}, maps[lab.map])) lab.map = (lab.map + 1) % int(maps.size());
    if (ui.button({x + 113, y + 32, 110, 25}, l.normalized ? "Unit arrows" : "Scaled arrows")) {
        l.normalized = !l.normalized;
    }
    if (ui.button({x + 228, y + 32, 80, 25}, "Y x" + std::to_string(factors[lab.camera.factor]))) {
        lab.camera.factor = (lab.camera.factor + 1) % factors.size();
        lab.camera.fit();
    }
    if (ui.button({x + 313, y + 32, 45, 25}, "Fit")) lab.camera.fit();
}

/** @brief Показывает графики, характеристики и параметры активного поля. */
void analysis_panel(Laboratory& lab, const Text& ui)
{
    const int x = GetScreenWidth() - right;
    DrawRectangle(x, 66, right - 12, GetScreenHeight() - 78, panel);
    ui.label("PROFILE & SECTION", x + 13, 80, 16, accent);
    if (ui.button({float(x + 12), 104, 33, 25}, "<")) lab.chart = (lab.chart + 6) % 7;
    if (ui.button({float(x + 51), 104, 200, 25}, charts[lab.chart], true)) lab.chart = (lab.chart + 1) % 7;
    if (ui.button({float(x + 257), 104, 33, 25}, ">")) lab.chart = (lab.chart + 1) % 7;
    plot({float(x + 59), 146, 225, 139}, lab.graph, ui);
    const auto& solution = lab.solution;
    const auto& c = solution.config;
    const double sx = std::lerp(c.x_min, c.x_max, lab.section);
    ui.label("Section x = " + number(sx) + " m", x + 13, 320, 15);
    lab.section = slider({float(x + 17), 339, 270, 20}, lab.section, 0, 1, lab.section_drag);
    const auto m = solution.metrics(sx);
    const std::array keys{"delta99 [m]", "delta* [m]", "theta [m]", "H [1]", "tau wall [Pa]", "Cf [1]", "Re_x [1]"};
    const std::array values{m.delta99, m.delta_star, m.theta, m.shape, m.tau_wall, m.cf, m.reynolds};
    for (int i = 0; i < int(keys.size()); ++i) {
        ui.label(keys[i], x + 13, 368 + i * 20, 14, muted);
        ui.label(number(values[i], 6), x + 161, 368 + i * 20, 14);
    }
    if (m.delta99 > c.height) ui.label("delta99 above visible domain", x + 13, 509, 13, amber);

    const auto& d = solution.diagnostics;
    const bool fs = c.method == flow::Method::falkner_skan;
    ui.label("ACTIVE FIELD  /  VERIFIED", x + 13, 533, 16, accent);
    ui.label(std::string(fs ? "Falkner-Skan / " : "Blasius / ") +
          (fs && c.beta == 0 ? "Topfer" : flow::method_name(c.method)), x + 13, 554, 14);
    ui.label("beta " + number(c.beta) + "     m " + number(flow::exponent(c.beta)), x + 13, 573, 14, muted);
    ui.clipped("Uref " + number(c.u_ref) + "   xref " + number(c.x_ref) + "   nu " + number(c.nu), x + 13, 592, 276, muted);
    ui.clipped("rho " + number(c.rho) + "   x [" + number(c.x_min) + ", " + number(c.x_max) +
            "]   y " + number(c.height), x + 13, 611, 276, muted);
    ui.label(std::to_string(c.nx) + " x " + std::to_string(c.ny) + "  /  " + std::to_string(c.steps) +
          " steps  /  eta " + number(solution.profile.nodes().back().eta), x + 13, 630, 14, muted);
    ui.label("f''(0) = " + number(solution.profile.nodes().front().ddf, 8), x + 13, 650, 14);
    int y = 671;
    const auto diagnostic = [&](const std::string& title, const auto& value) {
        if (value) {
            ui.label(title + number(static_cast<double>(*value), 4), x + 13, y, 13, muted);
            y += 17;
        }
    };
    diagnostic("Residual  ", d.residual);
    if (fs) diagnostic("Boundary residual  ", d.boundary_residual);
    diagnostic("Iterations  ", d.iterations);
    diagnostic("Integrations  ", d.integrations);
    diagnostic("Mesh change  ", d.mesh_change);
    diagnostic("Domain change  ", d.domain_change);
}

/** @brief Открывает окно, обновляет физику и отрисовывает графический интерфейс. */
int run(bool smoke)
{
    SetConfigFlags(FLAG_WINDOW_RESIZABLE);
    InitWindow(1600, 900, "CFD Boundary Layer Laboratory");
    if (!IsWindowReady()) return 1;
    SetWindowMinSize(1060, 815);
    SetExitKey(KEY_NULL);
    SetTargetFPS(60);
    try {
        const Text ui;
        Laboratory lab;
        lab.defaults();
        lab.texture.update(lab.solution, lab.map);
        const auto [count, seed] = lab.particle_settings();
        lab.particles.reset(lab.solution.grid, count, seed);
        lab.seed_lines();
        if (smoke) lab.toggle_play();
        int frames = 0;
        double elapsed = 0;
        bool captured = false;
        while (!WindowShouldClose()) {
            const Rectangle view{float(left + 12), 134,
                float(GetScreenWidth() - left - right - 24), float(GetScreenHeight() - 234)};
            keyboard(lab);
            canvas_input(lab, view);
            lab.apply();
            if (lab.running) lab.particles.advance(lab.solution.grid, GetFrameTime(), lab.speed);
            if (lab.graph.chart != lab.chart || lab.graphed_section != lab.section) {
                lab.graph = sample_plot(lab.solution, lab.chart, lab.section);
                lab.graphed_section = lab.section;
            }
            BeginDrawing();
            ClearBackground(background);
            ui.label("CFD Boundary Layer Laboratory", 22, 18, 28);
            ui.label("SIMILARITY FLOW", 24, 47, 12, accent);
            ui.label(number(lab.particles.time()) + " s   |   " + std::to_string(GetFPS()) + " FPS",
                  GetScreenWidth() - 268, 23, 18);
            controls(lab, ui);
            canvas_controls(lab, view, ui);
            draw_canvas(view, lab.camera, lab.layers, lab.solution, lab.texture, lab.particles, lab.lines, lab.section, ui);
            if (lab.layers.map) lab.texture.legend(view, ui);
            ui.clipped("Wheel zoom   Right drag pan   Click section   Shift-click streamline",
                    int(view.x), GetScreenHeight() - 36, int(view.width), muted);
            analysis_panel(lab, ui);
            ui.clipped(lab.status, left + 12, GetScreenHeight() - 17, int(view.width),
                    lab.error ? amber : accent);
            EndDrawing();
            if (!smoke) continue;
            ++frames;
            elapsed += GetFrameTime();
            if (frames == 120 || frames == 240) {
                const bool blasius = frames == 120;
                if (!blasius && (lab.error || lab.solution.config.beta != -0.18)) {
                    throw std::runtime_error("Smoke test did not activate the Falkner-Skan field");
                }
                std::filesystem::create_directories("out/visualizer");
                const int width = GetRenderWidth();
                const int height = GetRenderHeight();
                const Image image{rlReadScreenPixels(width, height), width, height, 1,
                                  PIXELFORMAT_UNCOMPRESSED_R8G8B8A8};
                captured = ExportImage(image, blasius ? "out/visualizer/laboratory.png"
                                                     : "out/visualizer/falkner-skan.png");
                UnloadImage(image);
                if (!captured) throw std::runtime_error("Could not save the smoke-test frame");
                std::cout << "beta=" << lab.solution.config.beta << " frames=120 mean_fps=" << 120 / elapsed
                          << " simulated_seconds=" << lab.particles.time() << '\n';
                if (!blasius) break;
                elapsed = 0;
                lab.edits[0] = "-0.18";
                lab.method = flow::Method::falkner_skan;
                lab.recalculate = true;
                lab.map = 2;
                lab.chart = 4;
                lab.layers.grid = true;
            }
        }
        if (smoke && (!captured || frames != 240)) {
            throw std::runtime_error("Smoke test stopped before both captures");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        CloseWindow();
        return 1;
    }
    CloseWindow();
    return 0;
}

} // Пространство имён без внешнего связывания.

/** @brief Запускает приложение; --smoke ограничивает запуск и сохраняет кадр. */
int main(int argc, char** argv)
{
    return run(argc == 2 && std::string_view(argv[1]) == "--smoke");
}
