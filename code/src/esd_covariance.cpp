#include "bcg_esd.hpp"
#include <numeric>

namespace bcg_esd {
// ==========================================
// Function: jackknife_contributions
// Method: Center and rescale the valid replicas, leaving zero at excluded region indices.
// ==========================================
JackknifeContributions jackknife_contributions(double full, const std::vector<double> &replicas,
        const Result &bin, JackknifeWeight weight, int max_failed) {
    const auto k = replicas.size();
    const bool equal = weight == JackknifeWeight::equal;
    JackknifeContributions result;
    int active = 0, valid = 0;
    double sum = 0;
    std::int64_t valid_pairs = 0;
    for (std::size_t r = 0; r < k; ++r) {
        const auto removed = bin.removed_pairs[r];
        active += removed > 0;
        if (!equal && !removed) continue;
        if (!std::isfinite(replicas[r])) {
            result.failed_regions.push_back(static_cast<int>(r));
            continue;
        }
        ++valid;
        if (equal) sum += replicas[r];
        else valid_pairs += removed;
    }
    if (!std::isfinite(full) || bin.count == 0 || active < 2 || valid < 2 ||
            static_cast<int>(result.failed_regions.size()) > max_failed)
        return result;

    std::vector<double> u(k);
    if (equal) {
        const double mean = sum / valid;
        if (!std::isfinite(mean)) return result;
        const double scale = result.failed_regions.empty() ? std::sqrt((k-1.0)/k)
            : std::sqrt((k-1.0)*(k-1.0)/(k*(valid-1.0)));
        for (std::size_t r = 0; r < k; ++r)
            if (std::isfinite(replicas[r])) u[r] = scale * (mean-replicas[r]);
        result.values = std::move(u);
        return result;
    }

    // Center P_r - full over the valid active regions, weighted by removed pairs.
    long double center = 0;
    for (std::size_t r = 0; r < k; ++r) {
        const auto n = bin.removed_pairs[r];
        if (!n || !std::isfinite(replicas[r])) continue;
        center += static_cast<long double>(bin.count-n)/valid_pairs * (full-replicas[r]);
    }
    for (std::size_t r = 0; r < k; ++r) {
        const auto n = bin.removed_pairs[r];
        if (!n || !std::isfinite(replicas[r])) continue;
        const long double odds = static_cast<long double>(bin.count-n)/n;
        u[r] = static_cast<double>((odds*(full-replicas[r])-center) / std::sqrt(valid*odds));
        if (!std::isfinite(u[r])) return result;
    }
    result.values = std::move(u);
    return result;
}
namespace {
double dot_product(const std::vector<double> &a, const std::vector<double> &b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}
} // namespace

// ==========================================
// Function: jackknife_covariance
// Method: Form the covariance as a Gram matrix in shared sky-region coordinates.
// ==========================================
Covariance jackknife_covariance(std::vector<Result> &results, int regions, JackknifeWeight weight,
                               int max_failed, bool diagonal_only) {
    const auto n = results.size();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    Covariance cov;
    cov.matrix.assign(n*n, nan);
    cov.failed_regions.resize(n);
    std::vector<std::vector<double>> contributions(n);
    for (std::size_t i = 0; i < n; ++i) {
        auto &r = results[i];
        const auto k = static_cast<std::size_t>(regions);
        if (r.tangential_replicas.size() != k || r.cross_replicas.size() != k || r.removed_pairs.size() != k)
            throw std::runtime_error("Inconsistent jackknife region count");
        auto tangential = jackknife_contributions(r.measured, r.tangential_replicas, r, weight, max_failed);
        cov.failed_regions[i] = std::move(tangential.failed_regions);
        contributions[i] = std::move(tangential.values);
        const auto cross = jackknife_contributions(r.cross, r.cross_replicas, r, weight, max_failed).values;
        r.cross_sigma = cross.empty() ? nan : std::sqrt(dot_product(cross, cross));
        r.sigma = nan;
        if (contributions[i].empty()) continue;
        const double variance = dot_product(contributions[i], contributions[i]);
        r.sigma = std::sqrt(variance);
        cov.matrix[i*n+i] = variance;
        if (!(variance > 0 && std::isfinite(variance))) continue;
        // Zero-pair regions affect the Kish diagnostic but do not count as failed replicas.
        const int retained = regions - static_cast<int>(cov.failed_regions[i].size());
        cov.min_valid_regions = cov.fit_bins.empty() ? retained : std::min(cov.min_valid_regions, retained);
        if (!diagonal_only) {
            for (int j : cov.fit_bins)
                cov.matrix[i*n+j] = cov.matrix[j*n+i] = dot_product(contributions[i], contributions[j]);
        }
        cov.fit_bins.push_back(static_cast<int>(i));
    }
    return cov;
}
} // namespace bcg_esd
