#include "io/experiment_export.hpp"
#include "io/csv_export.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

namespace cfd::io {
namespace {

/** @brief Записывает таблицу с точностью round-trip, сохраняя настройки исходного потока. */
template <typename Writer>
void write(std::ostream& output, Writer writer)
{
    std::ostream formatted(output.rdbuf());
    formatted.imbue(std::locale::classic());
    formatted << std::setprecision(std::numeric_limits<double>::max_digits10);
    if (!output) {
        throw std::ios_base::failure("Output stream is unavailable");
    }
    writer(formatted);
    formatted.flush();
    if (!formatted) {
        throw std::ios_base::failure("Experiment export failed");
    }
}

/** @brief Открывает, записывает и проверяет закрытие одного файла. */
template <typename Writer>
void write_file(const std::filesystem::path& path, Writer writer)
{
    std::ofstream output(path, std::ios::binary);
    writer(output);
    output.close();
    if (!output) {
        throw std::ios_base::failure("Failed to close export file");
    }
}

} // Пространство имён без внешнего связывания.

void export_field_csv(std::ostream& output, const flow::StructuredGrid& grid)
{
    write(output, [&](std::ostream& file) {
        file << "x,y,u,v\n";
        for (const auto& [point, velocity] : grid.nodes()) {
            file << point.x << ',' << point.y << ',' << velocity.u << ',' << velocity.v << '\n';
        }
    });
}

void export_metrics_csv(std::ostream& output, const flow::FlowSolution& solution)
{
    write(output, [&](std::ostream& file) {
        file << "x,delta99,delta_star,theta,H,tau_w,Cf,Re_x\n";
        for (std::size_t i = 0; i < solution.grid.nx(); ++i) {
            const double x = solution.grid.at(i, 0).point.x;
            const auto [delta, star, theta, shape, tau, cf, re] = solution.metrics(x);
            file << x << ',' << delta << ',' << star << ',' << theta << ',' << shape
                 << ',' << tau << ',' << cf << ',' << re << '\n';
        }
    });
}

void export_config(std::ostream& output, const flow::FlowSolution& solution)
{
    write(output, [&](std::ostream& file) {
        const auto& c = solution.config;
        const auto& d = solution.diagnostics;
        file << "model=" << (c.method == flow::Method::falkner_skan ? "Falkner-Skan" : "Blasius")
             << "\nmethod=" << (c.method == flow::Method::falkner_skan && c.beta == 0
                                  ? "Topfer (beta=0)" : flow::method_name(c.method))
             << "\nstatus=success"
             << "\nbeta=" << c.beta << "\nm=" << flow::exponent(c.beta)
             << "\nUref_m_per_s=" << c.u_ref << "\nxref_m=" << c.x_ref
             << "\nnu_m2_per_s=" << c.nu << "\nrho_kg_per_m3=" << c.rho
             << "\nx_min_m=" << c.x_min << "\nx_max_m=" << c.x_max << "\nheight_m=" << c.height
             << "\nnx=" << c.nx << "\nny=" << c.ny << "\nprofile_steps=" << c.steps
             << "\nsolver_input_eta_or_xi_max=" << c.eta_max
             << "\nprofile_eta_max=" << solution.profile.nodes().back().eta
             << "\nprofile_nodes=" << solution.profile.nodes().size() << '\n';
        if (d.residual) file << "residual=" << *d.residual << '\n';
        if (d.boundary_residual) file << "boundary_residual=" << *d.boundary_residual << '\n';
        if (d.iterations) file << "iterations=" << *d.iterations << '\n';
        if (d.integrations) file << "integrations=" << *d.integrations << '\n';
        if (d.mesh_change) file << "mesh_change=" << *d.mesh_change << '\n';
        if (d.domain_change) file << "domain_change=" << *d.domain_change << '\n';
    });
}

std::filesystem::path export_experiment(const std::filesystem::path& parent,
                                        const flow::FlowSolution& solution)
{
    namespace fs = std::filesystem;
    fs::create_directories(parent);
    for (unsigned index = 1; index <= 10000; ++index) {
        const auto directory = parent / ("experiment-" + std::to_string(index));
        if (!fs::create_directory(directory)) {
            continue;
        }
        write_file(directory / "profile.csv", [&](auto& output) {
            export_profile_csv(output, solution.profile.nodes());
        });
        write_file(directory / "field.csv", [&](auto& output) { export_field_csv(output, solution.grid); });
        write_file(directory / "metrics.csv", [&](auto& output) { export_metrics_csv(output, solution); });
        write_file(directory / "config.txt", [&](auto& output) { export_config(output, solution); });
        return directory;
    }
    throw std::runtime_error("No free experiment directory");
}

} // Пространство имён cfd::io.
