#include "csv_export.hpp"

#include <charconv>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace cfd::io {
namespace {

/**
 * @brief Записывает конечное double без зависимости от локали и флагов потока.
 * @param output Выходной поток.
 * @param value Конечное число для записи.
 * @throws std::ios_base::failure Если преобразование числа не удалось.
 * @pre value проверено на конечность вызывающей функцией.
 */
void write_value(std::ostream& output, double value)
{
    // Для general и max_digits10 достаточно знака, мантиссы и десятичного порядка double.
    char buffer[128];
    const auto converted = std::to_chars(buffer, buffer + sizeof(buffer), value,
        std::chars_format::general, std::numeric_limits<double>::max_digits10);
    if (converted.ec != std::errc{}) {
        throw std::ios_base::failure("CSV number formatting failed");
    }
    output.write(buffer, static_cast<std::streamsize>(converted.ptr - buffer));
}

} // Анонимное пространство имён.

void export_profile_csv(std::ostream& output,
                        std::span<const boundary_layer::SimilaritySample> profile)
{
    for (const auto& point : profile) {
        if (!std::isfinite(point.eta) || !std::isfinite(point.f)
            || !std::isfinite(point.df) || !std::isfinite(point.ddf)) {
            throw std::invalid_argument("CSV profile contains a non-finite value");
        }
    }
    if (!output) {
        throw std::ios_base::failure("CSV output stream is not writable");
    }
    output.write("eta,f,df,ddf\n", 13);
    for (const auto& point : profile) {
        write_value(output, point.eta); output.put(',');
        write_value(output, point.f); output.put(',');
        write_value(output, point.df); output.put(',');
        write_value(output, point.ddf); output.put('\n');
        if (!output) {
            throw std::ios_base::failure("CSV write failed");
        }
    }
    output.flush();
    if (!output) {
        throw std::ios_base::failure("CSV flush failed");
    }
}

} // Пространство имён cfd::io.
