#include "numerics/similarity_profile.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd::numerics {

SimilarityProfile::SimilarityProfile(std::vector<boundary_layer::SimilaritySample> nodes)
    : nodes_(std::move(nodes))
{
    if (nodes_.size() < 2) {
        throw std::invalid_argument("A profile needs at least two nodes");
    }
    double previous = -1.0;
    for (const auto& node : nodes_) {
        if (!std::isfinite(node.eta) || node.eta < 0 || node.eta <= previous ||
            !std::isfinite(node.f) || !std::isfinite(node.df) || !std::isfinite(node.ddf)) {
            throw std::invalid_argument("Invalid similarity profile");
        }
        previous = node.eta;
    }
}

std::optional<boundary_layer::SimilaritySample> SimilarityProfile::sample(double eta) const
{
    if (!std::isfinite(eta) || eta < nodes_.front().eta || eta > nodes_.back().eta) {
        return std::nullopt;
    }
    const auto right = std::lower_bound(nodes_.begin(), nodes_.end(), eta,
        [](const auto& node, double value) { return node.eta < value; });
    if (right->eta == eta) {
        return *right;
    }
    const auto& a = *(right - 1);
    const auto& b = *right;
    const double h = b.eta - a.eta;
    const double t = (eta - a.eta) / h;

    // Полином Эрмита пятой степени согласует f, f' и f'' с обеих сторон каждого узла.
    const double c1 = h * a.df;
    const double c2 = 0.5 * h * h * a.ddf;
    const double value = b.f - a.f - c1 - c2;
    const double slope = h * b.df - c1 - 2 * c2;
    const double curvature = h * h * b.ddf - 2 * c2;
    const double c3 = 10 * value - 4 * slope + 0.5 * curvature;
    const double c4 = -15 * value + 7 * slope - curvature;
    const double c5 = 6 * value - 3 * slope + 0.5 * curvature;
    return boundary_layer::SimilaritySample{
        eta,
        a.f + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * c5)))),
        (c1 + t * (2 * c2 + t * (3 * c3 + t * (4 * c4 + t * 5 * c5)))) / h,
        (2 * c2 + t * (6 * c3 + t * (12 * c4 + t * 20 * c5))) / (h * h)
    };
}

} // Пространство имён cfd::numerics.
