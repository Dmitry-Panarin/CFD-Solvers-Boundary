#include "boundary_layer/blasius.hpp"
#include "io/csv_export.hpp"

#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>

namespace {

/** @brief Возвращает текстовый статус метода Тёпфера.
 * @param status Исход расчёта.
 * @return Англоязычное имя статуса для консольной диагностики.
 */
const char* status_name(cfd::boundary_layer::TopferStatus status)
{
    using cfd::boundary_layer::TopferStatus;
    switch (status) {
    case TopferStatus::success: return "success";
    case TopferStatus::invalid_parameters: return "invalid_parameters";
    case TopferStatus::numerical_error: return "numerical_error";
    case TopferStatus::insufficient_domain: return "insufficient_domain";
    }
    return "unknown";
}

/** @brief Возвращает текстовый статус метода стрельбы.
 * @param status Исход поиска начального условия.
 * @return Англоязычное имя статуса для консольной диагностики.
 */
const char* status_name(cfd::boundary_layer::ShootingStatus status)
{
    using cfd::boundary_layer::ShootingStatus;
    switch (status) {
    case ShootingStatus::success: return "success";
    case ShootingStatus::invalid_parameters: return "invalid_parameters";
    case ShootingStatus::no_sign_change: return "no_sign_change";
    case ShootingStatus::numerical_error: return "numerical_error";
    case ShootingStatus::no_convergence: return "no_convergence";
    }
    return "unknown";
}

} // Анонимное пространство имён.

/**
 * @brief Запускает выбранный решатель и при явном запросе экспортирует успешный профиль.
 * @param argc Число аргументов командной строки.
 * @param argv Аргументы --method shooting|topfer, --output путь и --help.
 * @return 0 при успехе или показе справки, 1 при ошибке расчёта или файла, 2 при ошибке аргументов.
 * @note Без аргументов сохраняется демонстрация Тёпфера без создания файла.
 */
int main(int argc, char* argv[])
{
    using namespace cfd::boundary_layer;
    try {
        std::string_view method = "topfer";
        std::string output_path;
        bool method_seen = false;
        bool output_seen = false;
        bool help = false;
        for (int i = 1; i < argc; ++i) {
            const std::string_view argument = argv[i];
            if (argument == "--help") { help = true; continue; }
            if (argument != "--method" && argument != "--output") {
                std::cerr << "Unknown argument: " << argument << " (use --help)\n";
                return 2;
            }
            if (i + 1 >= argc || std::string_view(argv[i + 1]).empty()
                || std::string_view(argv[i + 1]).starts_with("--")) {
                std::cerr << "Missing value for " << argument << '\n';
                return 2;
            }
            const std::string_view value = argv[++i];
            if (argument == "--method") {
                if (method_seen || (value != "shooting" && value != "topfer")) {
                    std::cerr << "Specify --method once with shooting or topfer.\n";
                    return 2;
                }
                method_seen = true;
                method = value;
            } else {
                if (output_seen) {
                    std::cerr << "Specify --output only once.\n";
                    return 2;
                }
                output_seen = true;
                output_path = value;
            }
        }
        if (help) {
            std::cout << "CFD-Solvers-Boundary " << CFD_VERSION << '\n'
                      << "Usage: CFD-Solvers-Boundary [--method shooting|topfer] [--output path.csv] [--help]\n"
                      << "Default: Topfer demonstration without export. Existing output files are overwritten.\n"
                      << "Quote paths containing spaces. Parent directories must already exist.\n";
            return 0;
        }
        std::vector<SimilaritySample> profile;
        double s = 0.0;
        std::size_t integrations = 0;
        const char* status = "unknown";
        bool success = false;
        if (method == "shooting") {
            auto result = solve_blasius_shooting();
            s = result.s;
            integrations = result.integrations;
            status = status_name(result.status);
            success = result.status == ShootingStatus::success;
            profile = std::move(result.profile);
        } else {
            auto result = solve_blasius_topfer();
            s = result.s;
            integrations = result.integrations;
            status = status_name(result.status);
            success = result.status == TopferStatus::success;
            profile = std::move(result.profile);
        }
        std::cout << std::scientific << std::setprecision(12)
                  << "Solver: " << (method == "shooting" ? "Shooting" : "Topfer")
                  << "\nStatus: " << status << "\nf''(0): " << s
                  << "\nIntegrations: " << integrations << "\nProfile points: " << profile.size()
                  << "\neta_max: " << (profile.empty() ? 0.0 : profile.back().eta) << '\n';
        if (!success) { return 1; }
        if (output_seen) {
            // Выходной файл открываем только после успешного расчёта, чтобы не затереть его при отказе решателя.
            std::ofstream output(std::filesystem::path(output_path), std::ios::binary | std::ios::trunc);
            if (!output) {
                std::cerr << "Cannot open output file: " << output_path << '\n';
                return 1;
            }
            try {
                cfd::io::export_profile_csv(output, profile);
                output.close();
                if (!output) { throw std::ios_base::failure("CSV close failed"); }
            } catch (const std::exception& error) {
                std::cerr << "Cannot write output file: " << output_path << ": " << error.what() << '\n';
                return 1;
            }
            std::cout << "CSV written: " << output_path << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Application error: " << error.what() << '\n';
        return 1;
    }
}
