#include "bcg_jackknife.hpp"
#include <cstring>
#include <unordered_map>

namespace bcg {
namespace {
// Nonnegative IEEE doubles sort in the same order as their unsigned bit patterns.
// Select each retained sample's global order statistics, refining one byte per pass.
// Only prefixes containing a requested edge need histograms.
struct Quantile {
    int slot;
    int edge;
    std::int64_t rank; // Zero-based rank within the current prefix.
    std::uint64_t prefix = 0;
    int total_row = 0, omitted_row = -1;
};

class EdgeSelection {
    using Rows = std::unordered_map<std::uint64_t, int>;
    std::vector<Quantile> queries;
    Rows totals;
    std::vector<Rows> omissions;
    std::vector<std::int64_t> counts;
public:
    EdgeSelection(PdfEdges &edges, std::int64_t total, const std::vector<std::int64_t> &removed, int boundaries)
        : omissions(removed.size()) {
        const int bins = boundaries + 1;
        edges.resize(removed.size() + 1);
        for (int s = 0; s < static_cast<int>(edges.size()); ++s) {
            if (s && removed[s-1] == 0) continue; // Reuse the full fit for an identical sample.
            const auto kept = total - (s ? removed[s-1] : 0);
            if (kept < bins) continue;
            edges[s].resize(boundaries);
            for (int i = 1; i < bins; ++i) {
                // ShapeNoise initializes its equal-occupancy bins at these ranks.
                const auto rank = (kept / bins) * i - 1;
                queries.push_back({s, i-1, rank});
            }
        }
    }

    bool empty() const { return queries.empty(); }

    void prepare() {
        totals.clear();
        for (auto &rows : omissions) rows.clear();
        int rows = 0;
        const auto index = [&](Rows &map, std::uint64_t prefix) {
            auto [it, inserted] = map.emplace(prefix, rows);
            if (inserted) ++rows;
            return it->second;
        };
        for (auto &q : queries) {
            q.total_row = index(totals, q.prefix);
            if (q.slot) q.omitted_row = index(omissions[q.slot-1], q.prefix);
        }
        const auto size = static_cast<std::size_t>(rows) * 256;
        if (size > std::numeric_limits<int>::max()) throw std::runtime_error("PDF quantile MPI count overflow");
        counts.assign(size, 0);
    }

    void count(double x, int region, std::uint64_t mask, int shift) {
        const double magnitude = std::abs(x);
        std::uint64_t bits;
        static_assert(sizeof(bits) == sizeof(magnitude) && std::numeric_limits<double>::is_iec559);
        std::memcpy(&bits, &magnitude, sizeof(bits));
        const auto prefix = bits & mask;
        const auto total = totals.find(prefix);
        if (total == totals.end()) return;
        const auto byte = (bits >> shift) & 255;
        ++counts[256ULL * total->second + byte];
        if (region < 0) return;
        const auto &rows = omissions[region];
        const auto omitted = rows.find(prefix);
        if (omitted != rows.end()) ++counts[256ULL * omitted->second + byte];
    }

    void select(int shift, MPI_Comm comm) {
        MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(counts.size()), MPI_INT64_T, MPI_SUM, comm);
        for (auto &q : queries) {
            const auto *all = counts.data() + 256ULL * q.total_row;
            const auto *omit = q.slot ? counts.data() + 256ULL * q.omitted_row : nullptr;
            unsigned byte = 0;
            for (; byte < 256; ++byte) {
                const auto n = all[byte] - (omit ? omit[byte] : 0);
                if (q.rank < n) break;
                q.rank -= n;
            }
            if (byte == 256) throw std::logic_error("Invalid retained PDF quantile rank");
            q.prefix |= static_cast<std::uint64_t>(byte) << shift;
        }
    }

    void finish(PdfEdges &edges) const {
        for (const auto &q : queries)
            std::memcpy(&edges[q.slot][q.edge], &q.prefix, sizeof(double));
    }
};
} // namespace

// ==========================================
// Function: global_magnitude_edges
// Method: Select exact FD quantiles with the ESD radix histograms and no region deletions.
// ==========================================
std::vector<double> global_magnitude_edges(const PairStore &pairs, std::int64_t total,
                                           int boundaries, MPI_Comm comm) {
    PdfEdges edges;
    EdgeSelection selection(edges, total, {}, boundaries);
    if (selection.empty()) throw std::logic_error("Too few rows for global FD quantiles");
    std::uint64_t mask = 0;
    for (int shift = 56; shift >= 0; shift -= 8) {
        selection.prepare();
        pairs.scan([&](const PairRecord &p) { selection.count(p.gt, -1, mask, shift); });
        selection.select(shift, comm);
        mask |= std::uint64_t{255} << shift;
    }
    selection.finish(edges);
    return std::move(edges.front());
}

ReplicaPdf prepare_replica_pdf(const PairStore &pairs, const std::vector<int> &labels,
                               int regions, std::int64_t total, int boundaries, MPI_Comm comm) {
    ReplicaPdf pdf;
    if (regions > 0) {
        pdf.removed.resize(regions);
        pairs.scan([&](const PairRecord &p) { ++pdf.removed[labels[p.lens]]; });
        MPI_Allreduce(MPI_IN_PLACE, pdf.removed.data(), regions, MPI_INT64_T, MPI_SUM, comm);
    }
    std::array<EdgeSelection, 2> selection{EdgeSelection(pdf.edges[0], total, pdf.removed, boundaries),
                                          EdgeSelection(pdf.edges[1], total, pdf.removed, boundaries)};
    if (selection[0].empty()) return pdf;
    std::uint64_t mask = 0;
    for (int shift = 56; shift >= 0; shift -= 8) {
        for (auto &s : selection) s.prepare();
        pairs.scan([&](const PairRecord &p) {
            const auto region = regions ? labels[p.lens] : -1;
            selection[0].count(p.gt, region, mask, shift);
            selection[1].count(p.gx, region, mask, shift);
        });
        for (auto &s : selection) s.select(shift, comm);
        mask |= std::uint64_t{255} << shift;
    }
    for (int c = 0; c < 2; ++c) selection[c].finish(pdf.edges[c]);
    return pdf;
}
} // namespace bcg
