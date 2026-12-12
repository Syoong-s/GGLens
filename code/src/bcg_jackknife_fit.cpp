#include "bcg_jackknife.hpp"
#include "bcg_pdf_sym.hpp"
#include <map>
#include <tuple>

namespace bcg {
namespace {
// ==========================================
// Function: replica_intervals
// Method: Derive a seed per component and replica from the full and removed moments.
// ==========================================
std::array<std::vector<PdfSearchInterval>, 2> replica_intervals(const PairStore &pairs,
    const std::vector<int> &labels, std::size_t size, double search_scale, MPI_Comm comm) {
    if (size > static_cast<std::size_t>(std::numeric_limits<int>::max()) / 6)
        throw std::runtime_error("PDF initial-moment MPI count overflow");
    // The full sample always contributes. A deletion slot exists only for a partitioned stack.
    const auto for_slots = [&](const PairRecord &p, auto add) {
        add(std::size_t{0});
        if (size > 1) add(static_cast<std::size_t>(labels[p.lens]) + 1);
    };
    std::vector<long double> sums(4 * size, 0);
    pairs.scan([&](const PairRecord &p) {
        const double value[] = {p.gt, p.gx}, response[] = {p.det, p.dex};
        for (int c = 0; c < 2; ++c) for_slots(p, [&](std::size_t s) {
            const auto at = 2 * (c * size + s);
            sums[at] += value[c];
            sums[at+1] += response[c];
        });
    });
    MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()), MPI_LONG_DOUBLE, MPI_SUM, comm);
    std::array<long double, 2> reference{};
    for (int c = 0; c < 2; ++c) {
        const auto at = 2 * c * size;
        for (std::size_t s = 0; s < size; ++s) {
            const auto omitted = at + 2 * s;
            const long double sum_g = sums[at] - (s ? sums[omitted] : 0);
            const long double sum_d = sums[at+1] - (s ? sums[omitted+1] : 0);
            if (!(std::isfinite(sum_g) && std::isfinite(sum_d) && sum_d != 0)) continue;
            const auto mean = sum_g / sum_d;
            if (std::isfinite(mean)) { reference[c] = mean; break; }
        }
        // Prefer the full mean, or a defined retained mean if the full sum(D)
        // vanishes. This is only the algebraic origin for A/B/C: every actual
        // search center still uses that sample's own sum(G)/sum(D), and an
        // undefined full mean remains invalid. If all means fail, no fit starts.
    }
    std::vector<long double> moments(6 * size, 0);
    pairs.scan([&](const PairRecord &p) {
        const double value[] = {p.gt, p.gx}, response[] = {p.det, p.dex};
        for (int c = 0; c < 2; ++c) {
            const long double d = response[c];
            const long double residual = std::fma(-reference[c], d, static_cast<long double>(value[c]));
            for_slots(p, [&](std::size_t s) {
                const auto at = 3 * (c * size + s);
                moments[at] += residual * residual;
                moments[at+1] += residual * d;
                moments[at+2] += d * d;
            });
        }
    });
    MPI_Allreduce(MPI_IN_PLACE, moments.data(), static_cast<int>(moments.size()), MPI_LONG_DOUBLE, MPI_SUM, comm);
    std::array<std::vector<PdfSearchInterval>, 2> intervals;
    for (int c = 0; c < 2; ++c) {
        intervals[c].resize(size);
        const auto base_sum = 2 * c * size, base_moment = 3 * c * size;
        for (std::size_t s = 0; s < size; ++s) {
            const auto omitted_sum = base_sum + 2 * s, omitted_moment = base_moment + 3 * s;
            const long double sum_g = sums[base_sum] - (s ? sums[omitted_sum] : 0);
            const long double sum_d = sums[base_sum+1] - (s ? sums[omitted_sum+1] : 0);
            if (!(std::isfinite(sum_g) && std::isfinite(sum_d) && sum_d != 0)) continue;
            const long double mean = sum_g / sum_d, delta = mean - reference[c];
            const long double a = moments[base_moment] - (s ? moments[omitted_moment] : 0);
            const long double b = moments[base_moment+1] - (s ? moments[omitted_moment+1] : 0);
            const long double d2 = moments[base_moment+2] - (s ? moments[omitted_moment+2] : 0);
            const long double residual_squares = std::fma(delta * delta, d2, std::fma(-2 * delta, b, a));
            intervals[c][s] = pdf_search_interval(mean, residual_squares, d2, search_scale);
        }
    }
    return intervals;
}

enum class Phase { bracket, shrink, fit, done };
struct Search {
    double lo = 0, hi = 0;
    Phase phase = Phase::done;
    ReplicaFit result;
    int expansions = 0, contractions = 0;

    void update(const std::vector<double> &grid, const std::vector<double> &cost) {
        if (phase == Phase::bracket) {
            const auto interior = *std::min_element(cost.begin()+1, cost.end()-1);
            // An interior minimum with both edges above it brackets the signal.
            if (cost.front() > interior && cost.back() > interior) {
                phase = Phase::shrink;
            } else if (++expansions <= 20) {
                const double width = hi - lo;
                if (cost.front() <= interior) lo -= width;
                if (cost.back() <= interior) hi += width;
            } else {
                result.status = PdfStatus::unbracketed;
                phase = Phase::done;
            }
        } else if (phase == Phase::shrink) {
            const bool left = cost[0] > cost[1]+20, right = cost[2] > cost[1]+20;
            if (!left && !right) {
                phase = Phase::fit;
            } else {
                if (left) lo = grid[0];
                if (right) hi = grid[2];
                const double middle = lo + 0.5*(hi-lo);
                if (++contractions > 160 || !(lo < middle && middle < hi)) {
                    result.status = PdfStatus::invalid_curve;
                    phase = Phase::done;
                }
            }
        } else {
            const auto a = solve_quadratic(grid, cost);
            result.status = PdfStatus::invalid_curve;
            if (a[0] > 0 && std::isfinite(a[0])) {
                const double vertex = a.vertex();
                if (std::isfinite(vertex) && vertex > lo && vertex < hi) result = {vertex, PdfStatus::valid};
            }
            phase = Phase::done;
        }
    }
};

std::vector<double> trials(Phase phase, double lo, double hi) {
    if (phase == Phase::shrink) {
        const double mid = lo + 0.5*(hi-lo);
        return {lo + 0.5*(mid-lo), mid, mid + 0.5*(hi-mid)};
    }
    const int n = phase == Phase::bracket ? 9 : fine_trial_points;
    std::vector<double> grid(n);
    for (int i = 0; i < n; ++i) grid[i] = lo + (hi-lo)*i/(n-1);
    return grid;
}
} // namespace

// ==========================================
// Function: fit_replica_pdf
// Method: Bracket, shrink, and fit a PDF-SYM curve for each seeded sample.
// ==========================================
std::array<std::vector<ReplicaFit>, 2> fit_replica_pdf(const PairStore &pairs,
    const std::vector<int> &labels, const ReplicaPdf &pdf, double search_scale, MPI_Comm comm) {
    const auto size = pdf.removed.size() + 1;
    const auto intervals = replica_intervals(pairs, labels, size, search_scale, comm);
    std::array<std::vector<Search>,2> states;
    for (int c = 0; c < 2; ++c) {
        states[c].resize(size);
        for (std::size_t s = 0; s < size; ++s) if (!pdf.edges[c][s].empty()) {
            const auto &interval = intervals[c][s];
            if (interval.valid) states[c][s] = {interval.lo, interval.hi, Phase::bracket, {}};
            else states[c][s].result.status = PdfStatus::invalid_curve;
        }
    }
    for (;;) {
        // Only the count scan is shared. Every sample chooses its own edges and trials.
        std::map<std::tuple<int,Phase,double,double>, std::vector<int>> groups;
        for (int c = 0; c < 2; ++c) {
            for (int s = 0; s < static_cast<int>(size); ++s) {
                auto &a = states[c][s];
                if (a.phase == Phase::done) continue;
                if (a.hi-a.lo > std::numeric_limits<double>::max()/fine_trial_points) {
                    a.result.status = PdfStatus::unbracketed;
                    a.phase = Phase::done;
                    continue;
                }
                groups[{c, a.phase, a.lo, a.hi}].push_back(s);
            }
        }
        if (groups.empty()) break;
        std::vector<PdfTrials> jobs;
        for (auto &[key,slots] : groups) {
            const auto [c,phase,lo,hi] = key;
            jobs.push_back({c, std::move(slots), trials(phase, lo, hi)});
        }
        const auto costs = replica_chi2(pairs, labels, pdf, jobs, comm);
        for (std::size_t j = 0; j < jobs.size(); ++j) {
            const auto &job = jobs[j];
            for (std::size_t row = 0; row < job.slots.size(); ++row)
                states[job.component][job.slots[row]].update(job.grid, costs[j][row]);
        }
    }
    std::array<std::vector<ReplicaFit>,2> fits;
    for (int c = 0; c < 2; ++c) {
        for (std::size_t s = 0; s < size; ++s) {
            const auto source = s && pdf.removed[s-1] == 0 ? 0 : s;
            fits[c].push_back(states[c][source].result);
        }
    }
    return fits;
}
} // namespace bcg
