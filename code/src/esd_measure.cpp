#include "bcg_esd.hpp"
#include "bcg_jackknife.hpp"
#include <iostream>

namespace bcg_esd {
namespace {
std::uint64_t response_work_bytes(int boundaries, int regions, int ranks, bool diagnostics) {
    const auto bins = static_cast<std::uint64_t>(boundaries)+1;
    const auto slots = static_cast<std::uint64_t>(regions)+1;
    if (bins > static_cast<std::uint64_t>(std::numeric_limits<int>::max())/13/slots)
        throw std::runtime_error("Reduced-shear response dimensions exceed MPI count limits");
    // Four bounded pilot arrays (indices/local/global/distances), response
    // moments, retained PDF edges, small per-bin/per-region arrays and MPI
    // layouts. Trial histograms have been destroyed before response starts.
    const auto response = 4ULL*65536*sizeof(double) + bins*slots*(13*sizeof(long double)+2*sizeof(double))
           + 128*bins + 64*slots + 16ULL*static_cast<std::uint64_t>(ranks) + 8192;
    // Export runs after the estimator has released its work arrays. Two bounded
    // six-column samples, global indices, MPI layouts and stream buffers fit in
    // this separate allowance; diagnostic samples are released for each bin.
    const auto diagnostic = diagnostics ? 16ULL*65536*sizeof(double)
           + 32ULL*static_cast<std::uint64_t>(ranks) + 128*bins + 8192 : 0;
    return std::max(response, diagnostic);
}
} // namespace
// ==========================================
// Function: measure_bin
// Method: Keep the full-annulus estimator fixed across components and deletions.
// ==========================================
Result measure_bin(Annulus &pairs, double low, double high, const LensStack &stack,
                   const Config &cfg, MPI_Comm comm, const std::string &response_diagnostic_path) {
    Result out;
    const int regions = stack.sample.regions;
    out.low = low;
    out.high = high;
    out.tangential_replicas.assign(regions, out.measured);
    out.cross_replicas.assign(regions, out.measured);
    out.count = pairs.total;
    if (out.count == 0) {
        out.removed_pairs.assign(regions, 0);
        for (auto &status : out.pdf_status) status.assign(regions+1, bcg::PdfStatus::too_few);
        return out;
    }

    double global_logr = 0;
    MPI_Allreduce(&pairs.log_radius_sum, &global_logr, 1, MPI_DOUBLE, MPI_SUM, comm);
    out.effective = std::exp(global_logr / out.count);
    if (pairs.use_mean) {
        pairs.measure_mean(out, stack, cfg, comm);
        return out;
    }
    const int boundaries = cfg.pdf_boundaries(out.count);
    const double rise = cfg.sparse_pdf(out.count) ? cfg.pdf_sparse_rise : 0.;
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (!rank) std::cout << "  [flag] estimator=" << (rise ? "local" : "ordinary")
                         << " PDF-SYM boundaries=" << boundaries << " rise="
                         << (rise ? rise : cfg.pdf_rise) << std::endl;

    // Both components share the histogram and cache allowance. The decoder
    // separately keeps only one source chunk and one read buffer.
    const auto budget = cfg.memory_bytes();
    const auto histogram_bytes = 2 * (static_cast<std::uint64_t>(regions) + 1) *
        bcg::pdf_histogram_bytes_per_slot(boundaries);
    int ranks = 0;
    MPI_Comm_size(comm,&ranks);
    const auto response_bytes = cfg.reduced_shear_response
        ? response_work_bytes(boundaries,regions,ranks,!response_diagnostic_path.empty()) : 0;
    const auto working_bytes = std::max(histogram_bytes,response_bytes);
    if (working_bytes > budget / 2)
        throw std::runtime_error("PDF/response work arrays exceed run.memory-mb budget");
    const auto cache_bytes = budget / 2 - static_cast<std::size_t>(working_bytes);
    pairs.prepare_scan(pairs.indexed() ? std::min(cache_bytes, budget / 8) : cache_bytes);
    auto pdf = bcg::prepare_replica_pdf(pairs, stack.labels, regions, out.count, boundaries, comm);
    const auto estimates = bcg::fit_replica_pdf(pairs, stack.labels, pdf, cfg.pdf_search_scale, comm, rise, cfg.pdf_rise);
    if (cfg.reduced_shear_response)
        out.reduced_shear = bcg::measure_reduced_shear_response(pairs,stack.labels,pdf.edges[0][0],
                                                              estimates[0][0],regions,comm);
    if (!response_diagnostic_path.empty() && cfg.reduced_shear_response &&
            out.reduced_shear.status != bcg::ReducedShearStatus::valid)
        bcg::write_reduced_shear_diagnostics(pairs,stack.labels,pdf.edges[0][0],estimates[0][0],
                                            out.reduced_shear,regions,comm,response_diagnostic_path);
    out.removed_pairs = std::move(pdf.removed);
    out.measured = estimates[0][0].value;
    out.cross = estimates[1][0].value;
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
    if (!rank && regions > 0) {
        const auto limits = std::minmax_element(out.removed_pairs.begin(), out.removed_pairs.end());
        std::cout << "  Pairs removed per region: " << *limits.first << " to " << *limits.second << std::endl;
        if (cfg.reduced_shear_response) {
            const auto &r = out.reduced_shear;
            std::cout << "  Reduced-shear response: "
                      << bcg::reduced_shear_status_name(r.status)
                      << (r.constant_beta ? " (constant geometry)" : "")
                      << ", L1=" << r.beta1 << ", L2=" << r.beta2 << ", beta_max=" << r.beta_max;
            if (!r.constant_beta)
                std::cout << ", pilot=" << r.pilot_count << ", H=" << r.information
                          << ", V=" << r.noise_information << ", dH=" << r.bandwidth_change
                          << ", dL=" << r.response_change;
            std::cout << std::endl;
            if (!response_diagnostic_path.empty() && r.status != bcg::ReducedShearStatus::valid)
                std::cout << "  Saved reduced-shear diagnostic sample: " << response_diagnostic_path
                          << " (" << std::min<std::int64_t>(out.count,65536) << '/' << out.count
                          << " pairs; " << (out.count <= 65536 ? "complete bin" : "stratified subsample")
                          << ')' << std::endl;
        }
    }
    return out;
}
} // namespace bcg_esd
