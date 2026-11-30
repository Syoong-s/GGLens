#include "bcg_esd.hpp"
#include "bcg_jackknife.hpp"
#include <iostream>

namespace bcg_esd {
// ==========================================
// Function: measure_bin
// Method: Measure full and delete-one tangential and cross PDF_SYM estimates in one radial bin.
// ==========================================
Result measure_bin(bcg::PairStore &pairs, double low, double high, const LensStack &stack,
                   const Config &cfg, MPI_Comm comm) {
    Result out;
    const int regions = stack.sample.regions;
    out.low = low;
    out.high = high;
    out.tangential_replicas.assign(regions, out.measured);
    out.cross_replicas.assign(regions, out.measured);
    MPI_Allreduce(&pairs.count, &out.count, 1, MPI_INT64_T, MPI_SUM, comm);
    if (out.count == 0) {
        out.removed_pairs.assign(regions, 0);
        for (auto &status : out.pdf_status) status.assign(regions+1, bcg::PdfStatus::too_few);
        return out;
    }

    double global_logr = 0;
    MPI_Allreduce(&pairs.log_radius_sum, &global_logr, 1, MPI_DOUBLE, MPI_SUM, comm);
    out.effective = std::exp(global_logr / out.count);

    // Both components share the histogram and cache allowance. The decoder
    // separately keeps only one source chunk and one read buffer.
    const auto budget = cfg.memory_bytes();
    const auto histogram_bytes = 2 * (static_cast<std::uint64_t>(regions) + 1) *
        bcg::pdf_histogram_bytes_per_slot(cfg.pdf_bins);
    if (histogram_bytes > budget / 2)
        throw std::runtime_error("Jackknife histograms exceed run.memory-mb budget");
    const auto cache_bytes = budget / 2 - static_cast<std::size_t>(histogram_bytes);
    pairs.prepare_scan(pairs.indexed() ? std::min(cache_bytes, budget / 8) : cache_bytes);
    auto pdf = bcg::prepare_replica_pdf(pairs, stack.labels, regions, cfg.pdf_bins, comm);
    const auto estimates = bcg::fit_replica_pdf(pairs, stack.labels, pdf, cfg.pdf_search_width, comm);
    out.removed_pairs = std::move(pdf.removed);
    out.measured = estimates[0][0].value;
    out.cross = estimates[1][0].value;
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    for (int c = 0; c < 2; ++c) {
        auto &replicas = c ? out.cross_replicas : out.tangential_replicas;
        auto &status = out.pdf_status[c];
        for (int s = 0; s <= regions; ++s) {
            status.push_back(estimates[c][s].status);
            if (s) replicas[s-1] = estimates[c][s].value;
        }
        const auto invalid = std::count_if(status.begin(), status.end(),
            [](auto code) { return code != bcg::PdfStatus::valid; });
        if (rank == 0 && invalid) std::cout << "  " << (c ? "Cross" : "Tangential")
            << " invalid PDF fits: " << invalid << '/' << status.size() << '\n';
    }
    if (!rank) {
        const auto limits = std::minmax_element(out.removed_pairs.begin(), out.removed_pairs.end());
        std::cout << "  Pairs removed per region: " << *limits.first << " to " << *limits.second << std::endl;
    }
    return out;
}
} // namespace bcg_esd
