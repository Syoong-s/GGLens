#include "selfcalibration.hpp"
#include "bcg_pdf_sym.hpp"
#include "bcg_jackknife.hpp"

namespace bcg_esd {
namespace {
// ==========================================
// Function: fd_bin
// Method: Match cochko's last-edge overflow rule before scanning refined edges.
// ==========================================
int fd_bin(double value, const std::vector<double> &edges) {
    if (value > edges.back()) return static_cast<int>(edges.size());
    for (int k = 0; k < static_cast<int>(edges.size()); ++k)
        if (value <= edges[k]) return k;
    return static_cast<int>(edges.size());
}

// ==========================================
// Function: chi2_grid
// Method: Scan bounded records for all trials, counting zero residuals in FD occupancy.
// ==========================================
std::vector<double> chi2_grid(const bcg::PairStore &store, const std::vector<double> &centers,
                              const std::vector<double> &edges, MPI_Comm comm, bool weighted) {
    const std::size_t bins = edges.size() + 1, span = 2*bins;
    std::vector<double> local(centers.size()*span, 0), global(local.size());
    store.scan([&](const bcg::PairRecord &p) {
        const double w = weighted ? p.gx : 1.0;
        for (std::size_t t = 0; t < centers.size(); ++t) {
            const double residual = p.gt - centers[t]*p.det;
            const auto cell = t*span + 2*static_cast<std::size_t>(fd_bin(std::abs(residual), edges));
            local[cell] += w*w;
            if (residual > 0) local[cell+1] += w;
            else if (residual < 0) local[cell+1] -= w;
        }
    });
    MPI_Allreduce(local.data(), global.data(), static_cast<int>(local.size()), MPI_DOUBLE, MPI_SUM, comm);
    std::vector<double> result(centers.size(), 0);
    for (std::size_t t = 0; t < centers.size(); ++t) for (std::size_t b = 0; b < bins; ++b) {
        const auto cell = t*span + 2*b;
        if (global[cell] > 0) {
            const double diff = static_cast<double>(global[cell+1]);
            result[t] += diff*diff / (2.0*static_cast<double>(global[cell]));
        }
    }
    return result;
}
} // namespace

// ==========================================
// Function: selfcal_fd_pdf
// Method: Scale the seed interval for this bin before threshold-20 shrinking and 200-point fitting.
// ==========================================
FdPdfFit selfcal_fd_pdf(const bcg::PairStore &store, int magnitude_bins, int min_count,
                       double search_scale, MPI_Comm comm, bool weighted) {
    const std::int64_t local_n = store.count;
    std::int64_t total = 0;
    MPI_Allreduce(&local_n, &total, 1, MPI_INT64_T, MPI_SUM, comm);
    if (total < std::max(min_count, magnitude_bins+1)) return {};
    std::array<long double, 2> sums{};
    store.scan([&](const bcg::PairRecord &p) {
        const long double w = weighted ? p.gx : 1.0;
        sums[0] += w*p.gt;
        sums[1] += w*p.det;
    });
    MPI_Allreduce(MPI_IN_PLACE, sums.data(), 2, MPI_LONG_DOUBLE, MPI_SUM, comm);
    if (!(std::isfinite(sums[0]) && std::isfinite(sums[1]) && sums[1] != 0)) return {};
    const long double mean = sums[0] / sums[1];
    if (!std::isfinite(mean)) return {};
    std::array<long double, 2> squares{};
    store.scan([&](const bcg::PairRecord &p) {
        const long double d = p.det;
        const long double residual = std::fma(-mean, d, static_cast<long double>(p.gt));
        const long double w = weighted ? p.gx : 1.0;
        squares[0] += (w*residual) * (w*residual);
        squares[1] += (w*d) * (w*d);
    });
    MPI_Allreduce(MPI_IN_PLACE, squares.data(), 2, MPI_LONG_DOUBLE, MPI_SUM, comm);
    const auto interval = bcg::pdf_search_interval(mean, squares[0], squares[1], search_scale);
    if (!interval.valid) return {};
    const auto edges = bcg::global_magnitude_edges(store, total, magnitude_bins-1, comm);
    double left = interval.lo, right = interval.hi;
    bool converged = false;
    for (int iter = 0; iter < 200; ++iter) {
        const double mid = left + 0.5*(right-left);
        const double quarter_left = left + 0.5*(mid-left), quarter_right = mid + 0.5*(right-mid);
        const auto chi2 = chi2_grid(store, {quarter_left, quarter_right, mid}, edges, comm, weighted);
        bool changed = false;
        if (chi2[0] > chi2[2]+20.0) { left = quarter_left; changed = true; }
        if (chi2[1] > chi2[2]+20.0) { right = quarter_right; changed = true; }
        if (!changed) { converged = true; break; }
        if (!(right > left)) return {};
    }
    if (!converged) return {};
    std::vector<double> grid(200);
    for (int i = 0; i < 200; ++i) grid[i] = left+(right-left)*i/199;
    const auto values = chi2_grid(store, grid, edges, comm, weighted);
    const auto coeff = bcg::solve_quadratic(grid, values);
    if (!(coeff[0] > 0) || !std::isfinite(coeff[0])) return {};
    const double value = coeff.vertex();
    const double sigma = coeff.sigma();
    if (!std::isfinite(value) || !std::isfinite(sigma) || sigma <= 0 || value <= left || value >= right) return {};
    return {value, sigma, true};
}
} // namespace bcg_esd
