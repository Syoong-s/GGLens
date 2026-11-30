#include "bcg_jackknife.hpp"
#include "bcg_pdf_sym.hpp"
#include <map>
#include <tuple>

namespace bcg {
namespace {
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
                const double vertex = -a[1] / (2*a[0]);
                if (vertex > lo && vertex < hi) result = {vertex, PdfStatus::valid};
            }
            phase = Phase::done;
        }
    }
};

std::vector<double> trials(Phase phase, double lo, double hi) {
    if (phase == Phase::shrink) {
        const double mid = 0.5*(lo+hi);
        return {0.5*(lo+mid), mid, 0.5*(mid+hi)};
    }
    const int n = phase == Phase::bracket ? 9 : fine_trial_points;
    std::vector<double> grid(n);
    for (int i = 0; i < n; ++i) grid[i] = lo + (hi-lo)*i/(n-1);
    return grid;
}
} // namespace

std::array<std::vector<ReplicaFit>, 2> fit_replica_pdf(const PairStore &pairs,
    const std::vector<int> &labels, const ReplicaPdf &pdf, double half_width, MPI_Comm comm) {
    const auto size = pdf.removed.size() + 1;
    std::array<std::vector<Search>,2> states;
    for (int c = 0; c < 2; ++c) {
        states[c].resize(size);
        for (std::size_t s = 0; s < size; ++s)
            if (!pdf.edges[c][s].empty()) states[c][s] = {-half_width, half_width, Phase::bracket, {}};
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
