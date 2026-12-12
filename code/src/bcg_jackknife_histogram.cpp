#include "bcg_jackknife.hpp"
#include <iterator>

namespace bcg {
namespace {
// ==========================================
// Function: add_trial_intervals
// Method: Add one residual to contiguous trial ranges with the same sign and magnitude bin.
// ==========================================
void add_trial_intervals(double value, double response, const std::vector<double> &trials,
                         const std::vector<double> &edges, std::int64_t *counts, std::size_t stride) {
    const auto residual = [&](std::size_t trial) { return value - trials[trial] * response; };
    const auto code = [&](std::size_t trial) {
        const double r = residual(trial);
        if (r == 0) return 0;
        const int bin = 1 + static_cast<int>(std::lower_bound(edges.begin(), edges.end(),
            std::abs(r)) - edges.begin());
        return r > 0 ? bin : -bin;
    };

    std::size_t begin = 0;
    int current = code(begin);
    const double last = residual(trials.size() - 1);
    while (begin < trials.size()) {
        const int bin = std::abs(current) - 1;
        const double lower = bin > 0 ? edges[bin - 1] : 0;
        const double upper = bin >= 0 && static_cast<std::size_t>(bin) < edges.size()
            ? edges[bin] : std::numeric_limits<double>::infinity();
        const auto in_bin = [&](double r) {
            if (current == 0) return r == 0;
            if (std::isnan(r)) return current == -1;
            const double signed_magnitude = current > 0 ? r : -r;
            return signed_magnitude > lower && signed_magnitude <= upper;
        };

        auto end = trials.size();
        if (!in_bin(last)) {
            // The signed bin is monotone along the grid. Testing its two
            // boundaries gives the same result as a fresh edge lookup.
            auto lo = begin + 1, hi = trials.size() - 1;
            while (lo < hi) {
                const auto mid = lo + (hi - lo) / 2;
                if (in_bin(residual(mid))) lo = mid + 1;
                else hi = mid;
            }
            end = lo;
        }
        // Store total and signed counts. A zero residual contributes only to the total.
        const auto cell = 2 * std::max(bin, 0);
        const int sign = (current > 0) - (current < 0);
        ++counts[begin*stride + cell];
        counts[begin*stride + cell+1] += sign;
        if (end < trials.size()) {
            --counts[end*stride + cell];
            counts[end*stride + cell+1] -= sign;
        }
        begin = end;
        if (begin < trials.size()) current = code(begin);
    }
}

class TrialAccumulator {
    const PdfEdges &edges;
    const std::vector<double> &trials;
    const std::vector<int> &slots;
    std::size_t bins, union_bins, stride;
    std::vector<double> union_edges;
    std::vector<std::vector<std::size_t>> cdf_index;
    std::vector<std::int64_t> counts;

public:
    TrialAccumulator(const PdfEdges &edges, const PdfTrials &job)
        : edges(edges), trials(job.grid), slots(job.slots), bins(edges[slots.front()].size() + 1) {
        for (int s : slots) union_edges.insert(union_edges.end(), edges[s].begin(), edges[s].end());
        std::sort(union_edges.begin(), union_edges.end());
        union_edges.erase(std::unique(union_edges.begin(), union_edges.end()), union_edges.end());
        union_bins = union_edges.size() + 1;
        cdf_index.resize(slots.size());
        for (std::size_t row = 0; row < slots.size(); ++row) {
            for (double edge : edges[slots[row]]) {
                auto at = std::lower_bound(union_edges.begin(), union_edges.end(), edge);
                cdf_index[row].push_back(at - union_edges.begin());
            }
            cdf_index[row].push_back(union_bins - 1);
        }
        stride = 2 * (union_bins + slots.size() * bins);
        if (stride > static_cast<std::size_t>(std::numeric_limits<int>::max()) / trials.size())
            throw std::runtime_error("Jackknife sign histogram exceeds MPI count limit");
        counts.resize(trials.size() * stride);
    }

    void add_total(double value, double response) {
        add_trial_intervals(value, response, trials, union_edges, counts.data(), stride);
    }
    void add_omitted(int row, double value, double response) {
        auto *offset = counts.data() + 2 * (union_bins + row * bins);
        add_trial_intervals(value, response, trials, edges[slots[row]], offset, stride);
    }

    ReplicaCosts finish(MPI_Comm comm) {
        MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(counts.size()), MPI_INT64_T, MPI_SUM, comm);
        for (std::size_t j = 1; j < trials.size(); ++j)
            for (std::size_t i = 0; i < stride; ++i) counts[j*stride+i] += counts[(j-1)*stride+i];
        ReplicaCosts chi2(slots.size(), std::vector<double>(trials.size()));
        for (std::size_t j = 0; j < trials.size(); ++j) {
            auto *at = counts.data() + j*stride;
            for (std::size_t b = 1; b < union_bins; ++b) {
                at[2*b] += at[2*(b-1)];
                at[2*b+1] += at[2*(b-1)+1];
            }
            for (std::size_t row = 0; row < slots.size(); ++row) {
                const auto *omit = at + 2*(union_bins + row*bins);
                std::int64_t prev_n = 0, prev_diff = 0;
                for (std::size_t b = 0; b < bins; ++b) {
                    const auto offset = 2*cdf_index[row][b];
                    const double n = at[offset] - prev_n - omit[2*b];
                    const double diff = at[offset+1] - prev_diff - omit[2*b+1];
                    if (n > 0) chi2[row][j] += diff*diff / (2*n);
                    prev_n = at[offset];
                    prev_diff = at[offset+1];
                }
            }
        }
        return chi2;
    }
};

// Batch independent searches with the same component and trial count.
// A pair may be counted once for all rows only when the extreme trials
// and extreme edges prove an identical signed bin for every row.
class TrialBatch {
    struct Row {
        std::size_t job, index;
        const std::vector<double> *grid, *edges;
    };
    struct Bounds {
        double lo = std::numeric_limits<double>::infinity(), hi = -std::numeric_limits<double>::infinity();
        void add(double x) { lo = std::min(lo, x); hi = std::max(hi, x); }
    };
    std::vector<Row> rows;
    std::vector<int> omitted;
    std::vector<Bounds> grid, edges;
    std::vector<std::int64_t> counts;
    std::size_t stride, row_size;

    // Signed bin numbers start at 1. Exact zeros go to bin 1 with sign 0.
    static int code(double r, const std::vector<double> &edges) {
        if (r == 0) return 0;
        const int bin = 1 + static_cast<int>(std::lower_bound(edges.begin(), edges.end(),
                                                             std::abs(r)) - edges.begin());
        return r > 0 ? bin : -bin;
    }
    bool shared_bin(double a, double b, int &result) const {
        if (a == 0 && b == 0) { result = 0; return true; }
        if (!((a > 0 && b > 0) || (a < 0 && b < 0))) return false;
        const double lo = std::min(std::abs(a), std::abs(b));
        const double hi = std::max(std::abs(a), std::abs(b));
        // Strictly above every preceding edge and at or below every next edge.
        int bin = 1;
        for (const auto &edge : edges) {
            if (lo > edge.hi) { ++bin; continue; }
            if (hi > edge.lo) return false;
            break;
        }
        result = a > 0 ? bin : -bin;
        return true;
    }
    void update(std::int64_t *at, int bin, int weight, bool single) const {
        const int sign = (bin > 0) - (bin < 0);
        at += 2 * std::max(std::abs(bin) - 1, 0);
        at[0] += weight;
        at[1] += weight * sign;
        if (single) {
            at[stride] -= weight;
            at[stride + 1] -= weight * sign;
        }
    }
    void shared(std::size_t offset, int bin, int skip, bool single) {
        auto *at = counts.data() + offset;
        update(at, bin, 1, single);
        if (skip >= 0) update(at + (skip + 1) * row_size, bin, -1, single);
    }
public:
    const int component;
    TrialBatch(int c, std::size_t points, std::size_t boundaries, std::size_t regions)
        : omitted(regions, -1), grid(points), edges(boundaries), stride(2 * (boundaries + 1)),
          row_size(stride * points), component(c) {}
    bool matches(const PdfTrials &job) const {
        return job.component == component && job.grid.size() == grid.size();
    }
    void include(const PdfTrials &job, std::size_t j, const PdfEdges &input) {
        for (std::size_t i = 0; i < grid.size(); ++i) grid[i].add(job.grid[i]);
        for (std::size_t k = 0; k < job.slots.size(); ++k) {
            const int s = job.slots[k];
            if (s) omitted[s-1] = static_cast<int>(rows.size());
            if (input[s].size() != edges.size()) throw std::logic_error("Inconsistent radial PDF boundaries");
            for (std::size_t i = 0; i < edges.size(); ++i) edges[i].add(input[s][i]);
            rows.push_back({j, k, &job.grid, &input[s]});
        }
    }
    void prepare() {
        if (rows.size()+1 > std::numeric_limits<int>::max() / row_size)
            throw std::runtime_error("Batched PDF histogram exceeds MPI count limit");
        // First row holds common contributions. Each private row contains its
        // deletion correction and all trials which could not be shared.
        counts.resize(row_size * (rows.size()+1));
    }
    void add(double value, double response, int region) {
        const int skip = omitted[region];
        const auto residual = [&](double trial) { return value - trial * response; };
        int bin;
        if (shared_bin(residual(grid.front().lo), residual(grid.back().hi), bin)) {
            shared(0, bin, skip, false);
            return;
        }
        // On a long final grid use the original interval search for exceptions.
        if (grid.size() > 9 || !std::isfinite(value) || !std::isfinite(response)) {
            for (std::size_t r = 0; r < rows.size(); ++r) {
                if (static_cast<int>(r) == skip) continue;
                add_trial_intervals(value, response, *rows[r].grid, *rows[r].edges,
                                    counts.data() + (r+1)*row_size, stride);
            }
            return;
        }
        for (std::size_t i = 0; i < grid.size(); ++i) {
            const bool single = i+1 < grid.size();
            if (shared_bin(residual(grid[i].lo), residual(grid[i].hi), bin)) {
                shared(i*stride, bin, skip, single);
            } else {
                for (std::size_t r = 0; r < rows.size(); ++r) {
                    if (static_cast<int>(r) == skip) continue;
                    const int own = code(residual((*rows[r].grid)[i]), *rows[r].edges);
                    update(counts.data() + (r+1)*row_size + i*stride, own, 1, single);
                }
            }
        }
    }
    void finish(std::vector<ReplicaCosts> &costs, MPI_Comm comm) {
        MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(counts.size()), MPI_INT64_T, MPI_SUM, comm);
        for (std::size_t r = 0; r < rows.size(); ++r) {
            auto &out = costs[rows[r].job][rows[r].index];
            auto *at = counts.data() + (r+1)*row_size;
            for (std::size_t i = 0; i < row_size; ++i)
                at[i] += counts[i] + (i >= stride ? at[i-stride] : 0);
            for (std::size_t i = 0; i < grid.size(); ++i) {
                for (std::size_t k = 0; k < stride; k += 2) {
                    const double n = at[i*stride+k], diff = at[i*stride+k+1];
                    if (n > 0) out[i] += diff*diff / (2*n);
                }
            }
        }
    }
};

std::vector<ReplicaCosts> batched_chi2(const PairStore &pairs, const std::vector<int> &labels,
                                      const ReplicaPdf &pdf, const std::vector<PdfTrials> &jobs,
                                      MPI_Comm comm) {
    std::vector<TrialBatch> batches;
    std::vector<ReplicaCosts> results;
    for (std::size_t j = 0; j < jobs.size(); ++j) {
        const auto &job = jobs[j];
        const auto &edges = pdf.edges[job.component];
        auto batch = std::find_if(batches.begin(), batches.end(),
            [&](const TrialBatch &b) { return b.matches(job); });
        if (batch == batches.end()) {
            batches.emplace_back(job.component, job.grid.size(), edges[job.slots.front()].size(), pdf.removed.size());
            batch = std::prev(batches.end());
        }
        batch->include(job, j, edges);
        results.emplace_back(job.slots.size(), std::vector<double>(job.grid.size()));
    }
    for (auto &batch : batches) batch.prepare();
    pairs.scan([&](const PairRecord &p) {
        for (auto &batch : batches)
            batch.add(batch.component ? p.gx : p.gt, batch.component ? p.dex : p.det, labels[p.lens]);
    });
    for (auto &batch : batches) batch.finish(results, comm);
    return results;
}
} // namespace

std::vector<ReplicaCosts> replica_chi2(const PairStore &pairs, const std::vector<int> &labels,
                                      const ReplicaPdf &pdf, const std::vector<PdfTrials> &jobs,
                                      MPI_Comm comm) {
    // Tiny batches and identical grids already share work in the original path.
    if (jobs.size() >= 16) return batched_chi2(pairs, labels, pdf, jobs, comm);
    std::vector<TrialAccumulator> histograms;
    std::array<std::vector<std::pair<int,int>>, 2> omitted;
    for (auto &v : omitted) v.resize(pdf.removed.size(), {-1,-1});
    for (int j = 0; j < static_cast<int>(jobs.size()); ++j) {
        const auto &job = jobs[j];
        histograms.emplace_back(pdf.edges[job.component], job);
        for (int row = 0; row < static_cast<int>(job.slots.size()); ++row) {
            const int s = job.slots[row];
            if (s) omitted[job.component][s-1] = {j, row};
        }
    }
    pairs.scan([&](const PairRecord &p) {
        const double value[] = {p.gt, p.gx}, response[] = {p.det, p.dex};
        for (std::size_t j = 0; j < jobs.size(); ++j) {
            const int c = jobs[j].component;
            histograms[j].add_total(value[c], response[c]);
        }
        if (pdf.removed.empty()) return;
        for (int c = 0; c < 2; ++c) {
            const auto [j,row] = omitted[c][labels[p.lens]];
            if (j >= 0) histograms[j].add_omitted(row, value[c], response[c]);
        }
    });
    std::vector<ReplicaCosts> results;
    for (auto &h : histograms) results.push_back(h.finish(comm));
    return results;
}
} // namespace bcg
