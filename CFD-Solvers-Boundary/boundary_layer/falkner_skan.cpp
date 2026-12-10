#include "boundary_layer/falkner_skan.hpp"
#include "numerics/similarity_profile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace cfd::boundary_layer {
namespace {

using State = numerics::State<3>;
constexpr int lower = 4;
constexpr int upper = 7;
using Band = std::vector<std::array<double, lower + upper + 1>>;

/** @brief Обращается к элементу ленточной матрицы по глобальным индексам. */
double& entry(Band& matrix, int row, int column)
{
    return matrix[row][column - row + lower];
}

/** @brief Решает ленточную систему методом Гаусса с выбором ведущей строки. */
bool solve_band(Band& matrix, std::vector<double>& rhs)
{
    const int n = static_cast<int>(rhs.size());
    for (int k = 0; k < n; ++k) {
        const int last_row = std::min(n - 1, k + lower);
        const int last_column = std::min(n - 1, k + upper);
        int pivot = k;
        for (int row = k + 1; row <= last_row; ++row) {
            if (std::abs(entry(matrix, row, k)) > std::abs(entry(matrix, pivot, k))) {
                pivot = row;
            }
        }
        if (std::abs(entry(matrix, pivot, k)) < 1e-13) {
            return false;
        }
        if (pivot != k) {
            for (int col = k; col <= last_column; ++col) {
                std::swap(entry(matrix, k, col), entry(matrix, pivot, col));
            }
            std::swap(rhs[k], rhs[pivot]);
        }
        for (int row = k + 1; row <= last_row; ++row) {
            const double factor = entry(matrix, row, k) / entry(matrix, k, k);
            for (int col = k + 1; col <= last_column; ++col) {
                entry(matrix, row, col) -= factor * entry(matrix, k, col);
            }
            rhs[row] -= factor * rhs[k];
        }
    }
    for (int row = n - 1; row >= 0; --row) {
        for (int col = row + 1; col <= std::min(n - 1, row + upper); ++col) {
            rhs[row] -= entry(matrix, row, col) * rhs[col];
        }
        rhs[row] /= entry(matrix, row, row);
        if (!std::isfinite(rhs[row])) {
            return false;
        }
    }
    return true;
}

/** @brief Заполняет невязку и аналитический якобиан схемы средних точек. */
double assemble(const std::vector<State>& state, double h, double beta,
                Band& matrix, std::vector<double>& rhs)
{
    entry(matrix, 0, 0) = 1;
    entry(matrix, 1, 1) = 1;
    rhs[0] = -state.front()[0];
    rhs[1] = -state.front()[1];
    const int end = static_cast<int>(rhs.size()) - 1;
    entry(matrix, end, end - 1) = 1;
    rhs.back() = 1 - state.back()[1];
    double norm = std::max({std::abs(rhs[0]), std::abs(rhs[1]), std::abs(rhs.back())});
    for (int i = 0; i < static_cast<int>(state.size()) - 1; ++i) {
        const auto& a = state[i];
        const auto& b = state[i + 1];
        const double f = (a[0] + b[0]) / 2;
        const double u = (a[1] + b[1]) / 2;
        const double q = (a[2] + b[2]) / 2;
        const State derivative{u, q, -f * q - beta * (1 - u * u)};
        const std::array<State, 3> jacobian{{{0, 1, 0}, {0, 0, 1}, {-q, 2 * beta * u, -f}}};
        for (int j = 0; j < 3; ++j) {
            const int row = 3 * i + 2 + j;
            rhs[row] = a[j] - b[j] + h * derivative[j];
            if (!std::isfinite(rhs[row])) {
                return std::numeric_limits<double>::infinity();
            }
            norm = std::max(norm, std::abs(rhs[row]));
            for (int k = 0; k < 3; ++k) {
                const double term = -0.5 * h * jacobian[j][k];
                entry(matrix, row, 3 * i + k) = term - (j == k);
                entry(matrix, row, 3 * (i + 1) + k) = term + (j == k);
            }
        }
    }
    return norm;
}

/** @brief Уточняет профиль методом Ньютона с уменьшением шага при росте невязки. */
bool refine(std::vector<State>& state, double h, double beta, FalknerSkanResult& result)
{
    const auto size = 3 * state.size();
    Band matrix(size);
    std::vector<double> rhs(size);
    auto candidate = state;
    Band trial_matrix(size);
    std::vector<double> trial_rhs(size);
    for (int iteration = 0; iteration < 20; ++iteration) {
        std::fill(matrix.begin(), matrix.end(), Band::value_type{});
        const double residual = assemble(state, h, beta, matrix, rhs);
        if (residual < 1e-11) {
            result.residual = residual;
            return true;
        }
        if (!std::isfinite(residual) || !solve_band(matrix, rhs)) {
            return false;
        }
        bool improved = false;
        for (double scale = 1; scale >= 1.0 / 64; scale *= 0.5) {
            for (std::size_t i = 0; i < state.size(); ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    candidate[i][j] = state[i][j] + scale * rhs[3 * i + j];
                }
            }
            if (assemble(candidate, h, beta, trial_matrix, trial_rhs) < residual) {
                state.swap(candidate);
                ++result.iterations;
                improved = true;
                break;
            }
        }
        if (!improved) {
            return false;
        }
    }
    return false;
}

/** @brief Переносит начальное приближение на новую сетку и продолжает решение по beta. */
std::vector<SimilaritySample> compute(const numerics::SimilarityProfile& initial,
    double end, std::size_t steps, double from_beta, double beta, FalknerSkanResult& result)
{
    const double h = end / static_cast<double>(steps);
    std::vector<State> state(steps + 1);
    const auto& last = initial.nodes().back();
    for (std::size_t i = 0; i <= steps; ++i) {
        const double eta = h * static_cast<double>(i);
        const auto sample = initial.sample(eta);
        state[i] = sample ? State{sample->f, sample->df, sample->ddf}
                          : State{last.f + eta - last.eta, 1, 0};
    }
    const int stages = std::max(1, static_cast<int>(std::ceil(std::abs(beta - from_beta) / 0.04)));
    for (int stage = 1; stage <= stages; ++stage) {
        if (!refine(state, h, std::lerp(from_beta, beta, double(stage) / stages), result)) {
            return {};
        }
    }
    if (state.front()[2] <= 0 || std::abs(state.back()[2]) > 1e-6) {
        return {};
    }
    std::vector<SimilaritySample> profile;
    profile.reserve(steps + 1);
    for (std::size_t i = 0; i <= steps; ++i) {
        const auto& [f, u, q] = state[i];
        if (u < -1e-9 || u > 1 + 1e-7 || q < -1e-7) {
            return {};
        }
        profile.push_back({i == steps ? end : h * static_cast<double>(i), f, u, q});
    }
    return profile;
}

/** @brief Сравнивает скорость и трение после изменения сетки или области. */
double difference(const numerics::SimilarityProfile& a, const numerics::SimilarityProfile& b)
{
    double error = std::abs(a.nodes().front().ddf - b.nodes().front().ddf);
    for (const auto& node : a.nodes()) {
        error = std::max(error, std::abs(node.df - b.sample(node.eta)->df));
    }
    return error;
}

} // Пространство имён без внешнего связывания.

FalknerSkanResult solve_falkner_skan(const FalknerSkanConfig& config)
{
    FalknerSkanResult result;
    const auto [beta, end, steps] = config;
    if (!std::isfinite(beta) || beta < minimum_beta || beta > maximum_beta ||
        !std::isfinite(end) || end < 8 || end > 22 || steps < 100 || steps > 4000) {
        result.error = "Invalid Falkner-Skan parameters";
        return result;
    }
    auto blasius = solve_blasius_topfer({end, steps, 1e-10});
    if (blasius.status != TopferStatus::success) {
        result.error = "Blasius initialization failed";
        return result;
    }
    if (beta == 0) {
        result.profile = std::move(blasius.profile);
        return result;
    }

    auto coarse = compute(numerics::SimilarityProfile(std::move(blasius.profile)),
                          end, steps, 0, beta, result);
    if (coarse.empty()) {
        result.error = "Coarse solve failed the convergence or physical branch check";
        return result;
    }
    const numerics::SimilarityProfile base(std::move(coarse));
    auto fine = compute(base, end, 2 * steps, beta, beta, result);
    if (fine.empty()) {
        result.error = "Refined solve failed";
        return result;
    }
    const numerics::SimilarityProfile refined(std::move(fine));
    result.mesh_change = difference(base, refined);
    const auto extended_steps = static_cast<std::size_t>(std::ceil(2 * steps * (end + 4) / end));
    auto extended = compute(refined, end + 4, extended_steps, beta, beta, result);
    if (extended.empty()) {
        result.error = "Extended-domain solve failed";
        return result;
    }
    const numerics::SimilarityProfile expanded(extended);
    result.domain_change = difference(refined, expanded);
    if (*result.mesh_change > 8e-4 || *result.domain_change > 2e-5) {
        result.error = "Profile changed too much after mesh or domain refinement";
        return result;
    }
    result.profile = std::move(extended);
    return result;
}

} // Пространство имён cfd::boundary_layer.
