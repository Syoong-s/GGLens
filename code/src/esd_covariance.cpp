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
// Each side uses its own deleted-pair fractions. An empty cell is a zero
// contribution, not a failed solve. Mask failed active cells on BOTH sides.
// ==========================================
namespace {
double kish(const Result &bin, const std::vector<bool> &skip, int &active) {
    double sum = 0, squares = 0;
    for (std::size_t r = 0; r < skip.size(); ++r) {
        if (skip[r]) continue;
        const double n = bin.removed_pairs[r];
        active += n > 0;
        sum += n;
        squares += n*n;
    }
    return squares > 0 ? sum*sum/squares : 0;
}

JackknifeContributions difference(const Result &lens, const Result *random, bool matched,
        bool separate, bool cross, JackknifeWeight weight, int max_failed, Coverage &counts,
        const CountBoost *boost) {
    const auto full = [cross](const Result &s) { return cross ? s.cross : s.measured; };
    const auto replicas = [cross](const Result &s) -> const auto & {
        return cross ? s.cross_replicas : s.tangential_replicas;
    };
    auto l = replicas(lens);
    const bool split = random && matched && separate && weight == JackknifeWeight::pair;
    const auto k = l.size();
    auto q = matched ? replicas(*random) : std::vector<double>{};
    std::vector<bool> skip(k);
    JackknifeContributions result;
    if (boost && !(std::isfinite(boost->full) && boost->full > 0)) return result;
    // For separate pair weights decompose B_r D_r = B D_r + (B_r - B) D_r.
    // The last term depends on BOTH parent catalogs, even for a region with
    // zero removed pairs. Use the same common deletions as the count diagnostic.
    std::vector<double> modulation(split && boost ? k : 0);
    for (std::size_t r = 0; r < k; ++r) {
        if (split) {
            skip[r] = (lens.removed_pairs[r] && !std::isfinite(l[r])) ||
                      (random->removed_pairs[r] && !std::isfinite(q[r]));
            if (boost) {
                modulation[r] = (boost->replicas[r]-boost->full)*(l[r]-q[r]);
                skip[r] = skip[r] || !std::isfinite(modulation[r]);
            }
            if (skip[r]) l[r] = q[r] = std::numeric_limits<double>::quiet_NaN();
        } else {
            if (random) l[r] -= matched ? q[r] : full(*random);
            if (boost) l[r] *= boost->replicas[r];
            skip[r] = (weight == JackknifeWeight::equal || lens.removed_pairs[r]) && !std::isfinite(l[r]);
        }
        if (skip[r]) result.failed_regions.push_back(static_cast<int>(r));
        else if (matched && lens.removed_pairs[r] && random->removed_pairs[r]) ++counts.shared;
    }
    counts.regions = static_cast<int>(k - result.failed_regions.size());
    counts.kish = kish(lens, skip, counts.active);
    if (matched) counts.random_kish = kish(*random, skip, counts.random_active);
    if (static_cast<int>(result.failed_regions.size()) > max_failed) return result;
    auto base = split || !random ? full(lens) : full(lens)-full(*random);
    if (boost && !split) base *= boost->full;
    auto u = jackknife_contributions(base, l, lens, weight, max_failed).values;
    if (split && !u.empty()) {
        const auto v = jackknife_contributions(full(*random), q, *random, weight, max_failed).values;
        if (v.empty()) return result;
        for (std::size_t r = 0; r < k; ++r) u[r] -= v[r];
        if (boost) {
            const auto w = jackknife_contributions(0, modulation, lens, JackknifeWeight::equal, max_failed).values;
            if (w.empty()) return result;
            // Combine before the outer product to retain signal-count covariance.
            for (std::size_t r = 0; r < k; ++r) u[r] = boost->full*u[r] + w[r];
        }
    }
    result.values = std::move(u);
    return result;
}
} // namespace

Covariance jackknife_covariance(std::vector<Result> &results, int regions, JackknifeWeight weight,
        int max_failed, const std::vector<Result> &random, bool matched, bool separate,
        const std::vector<CountBoost> *boost) {
    const auto n = results.size();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    if ((!random.empty() && random.size() != n) || (matched && random.empty()))
        throw std::runtime_error("Inconsistent random catalog dimensions");
    if (boost && (!matched || boost->size() != n))
        throw std::runtime_error("Inconsistent count boost dimensions");
    const auto check = [regions](const Result &bin) {
        const auto k = static_cast<std::size_t>(regions);
        if (bin.tangential_replicas.size()!=k || bin.cross_replicas.size()!=k || bin.removed_pairs.size()!=k)
            throw std::runtime_error("Inconsistent jackknife region count");
    };
    Covariance cov;
    cov.failed_regions.resize(n);
    for (int c = 0; c < 2; ++c) {
        auto &matrix = c ? cov.cross_matrix : cov.matrix;
        matrix.assign(n*n,nan);
        cov.coverage[c].resize(n);
        std::vector<std::vector<double>> rows(n);
        for (std::size_t i = 0; i < n; ++i) {
            auto &bin = results[i];
            check(bin);
            if (matched) check(random[i]);
            const auto *b = boost ? &(*boost)[i] : nullptr;
            if (b && b->replicas.size() != static_cast<std::size_t>(regions))
                throw std::runtime_error("Inconsistent count boost replica count");
            auto row = difference(bin, random.empty() ? nullptr : &random[i], matched, separate,
                                  c, weight, max_failed, cov.coverage[c][i], b);
            if (!c) cov.failed_regions[i] = std::move(row.failed_regions);
            auto &sigma = c ? bin.cross_sigma : bin.sigma;
            sigma = nan;
            if (row.values.empty()) continue;
            rows[i] = std::move(row.values);
            for (std::size_t j = 0; j <= i; ++j)
                if (!rows[j].empty()) matrix[i*n+j] = matrix[j*n+i] = dot_product(rows[i], rows[j]);
            sigma = std::sqrt(matrix[i*n+i]);
            if (!c && sigma > 0 && std::isfinite(sigma)) cov.fit_bins.push_back(static_cast<int>(i));
        }
    }
    return cov;
}
} // namespace bcg_esd
