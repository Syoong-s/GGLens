#include "bcg_esd.hpp"
#include <numeric>

namespace bcg_esd {
std::vector<double> jackknife_contributions(double full, const std::vector<double> &replicas,
        const Result &bin, JackknifeWeight weight) {
    const auto k = replicas.size();
    if (!std::isfinite(full) || bin.count == 0) return {};
    const auto active = std::count_if(bin.removed_pairs.begin(), bin.removed_pairs.end(),
                                      [](auto n) { return n > 0; });
    if (active < 2) return {};
    std::vector<double> u(k);
    if (weight == JackknifeWeight::equal) {
        const double mean = std::accumulate(replicas.begin(), replicas.end(), 0.0) / k;
        if (!std::isfinite(mean)) return {};
        const double scale = std::sqrt((k-1.0)/k);
        for (std::size_t r = 0; r < k; ++r) u[r] = scale * (mean-replicas[r]);
        return u;
    }

    // Work with P_r - full. The common full value cancels when centering pseudovalues.
    long double center = 0;
    for (std::size_t r = 0; r < k; ++r) {
        const auto n = bin.removed_pairs[r];
        if (!n) continue;
        if (!std::isfinite(replicas[r])) return {};
        center += static_cast<long double>(bin.count-n)/bin.count * (full-replicas[r]);
    }
    for (std::size_t r = 0; r < k; ++r) {
        const auto n = bin.removed_pairs[r];
        if (!n) continue;
        const long double odds = static_cast<long double>(bin.count-n)/n;
        u[r] = static_cast<double>((odds*(full-replicas[r])-center) / std::sqrt(active*odds));
        if (!std::isfinite(u[r])) return {};
    }
    return u;
}
namespace {
double dot_product(const std::vector<double> &a, const std::vector<double> &b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}
} // namespace

Covariance jackknife_covariance(std::vector<Result> &results, int regions, JackknifeWeight weight,
                               bool diagonal_only) {
    const auto n = results.size();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    Covariance cov;
    cov.matrix.assign(n*n, nan);
    std::vector<std::vector<double>> contributions(n);
    for (std::size_t i = 0; i < n; ++i) {
        auto &r = results[i];
        const auto k = static_cast<std::size_t>(regions);
        if (r.tangential_replicas.size() != k || r.cross_replicas.size() != k || r.removed_pairs.size() != k)
            throw std::runtime_error("Inconsistent jackknife region count");
        contributions[i] = jackknife_contributions(r.measured, r.tangential_replicas, r, weight);
        const auto cross = jackknife_contributions(r.cross, r.cross_replicas, r, weight);
        r.cross_sigma = cross.empty() ? nan : std::sqrt(dot_product(cross, cross));
        r.sigma = nan;
        if (contributions[i].empty()) continue;
        const double variance = dot_product(contributions[i], contributions[i]);
        r.sigma = std::sqrt(variance);
        cov.matrix[i*n+i] = variance;
        if (!(variance > 0 && std::isfinite(variance))) continue;
        if (!diagonal_only) {
            for (int j : cov.fit_bins)
                cov.matrix[i*n+j] = cov.matrix[j*n+i] = dot_product(contributions[i], contributions[j]);
        }
        cov.fit_bins.push_back(static_cast<int>(i));
    }
    return cov;
}
} // namespace bcg_esd
