#pragma once

#include "flow/flow.hpp"

#include <filesystem>
#include <iosfwd>

namespace cfd::io {

/** @brief Записывает узлы сетки в SI в формате x,y,u,v. */
void export_field_csv(std::ostream& output, const flow::StructuredGrid& grid);
/** @brief Записывает характеристики в каждом продольном узле сетки. */
void export_metrics_csv(std::ostream& output, const flow::FlowSolution& solution);
/** @brief Записывает конфигурацию успешно рассчитанного поля и диагностику. */
void export_config(std::ostream& output, const flow::FlowSolution& solution);
/** @brief Записывает четыре файла в новый каталог внутри parent. */
[[nodiscard]] std::filesystem::path export_experiment(const std::filesystem::path& parent,
                                                      const flow::FlowSolution& solution);

} // Пространство имён cfd::io.
