#pragma once

#include "boundary_layer/blasius.hpp"

namespace cfd::numerics {

/** @brief Проверенный профиль с интерполяцией f и её производных по eta. */
class SimilarityProfile {
public:
    /** @brief Принимает конечные отсчёты со строго возрастающими неотрицательными eta. */
    explicit SimilarityProfile(std::vector<boundary_layer::SimilaritySample> nodes);

    /** @brief Возвращает значение в пределах профиля, включая крайние узлы. */
    [[nodiscard]] std::optional<boundary_layer::SimilaritySample> sample(double eta) const;

    /** @brief Возвращает исходные отсчёты в порядке возрастания eta. */
    [[nodiscard]] const auto& nodes() const { return nodes_; }

private:
    std::vector<boundary_layer::SimilaritySample> nodes_;
};

} // Пространство имён cfd::numerics.
