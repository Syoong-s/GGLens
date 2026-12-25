#pragma once
#include "bcg_pair_store.hpp"

namespace bcg {
using PdfEdges = std::vector<std::vector<double>>;
inline constexpr int fine_trial_points = 200;

// Per component, each quantile can need one total and one omitted byte histogram.
// A trial range needs two signed-count arrays for the union and the omitted region.
inline std::uint64_t pdf_histogram_bytes_per_slot(int boundaries) {
    const auto bins = static_cast<std::uint64_t>(boundaries) + 1;
    return std::max(2 * 256 * bins, 4 * fine_trial_points * bins) * sizeof(std::int64_t);
}

struct ReplicaPdf {
    std::array<PdfEdges, 2> edges;
    std::vector<std::int64_t> removed;
};

enum class PdfStatus : std::uint8_t { valid, too_few, unbracketed, invalid_curve };
struct ReplicaFit {
    double value = std::numeric_limits<double>::quiet_NaN();
    PdfStatus status = PdfStatus::too_few;
};

// Slots are 0 for the full sample and k+1 for deletion of sky region k.
struct PdfTrials {
    int component;
    std::vector<int> slots;
    std::vector<double> grid;
};
using ReplicaCosts = std::vector<std::vector<double>>;

// Global order statistics of |gt| only, for one Cartesian field-distortion cell.
std::vector<double> global_magnitude_edges(const PairStore &pairs, std::int64_t total,
                                           int boundaries, MPI_Comm comm);
// With zero regions, only slot 0 is evaluated. No pair labels are needed.
ReplicaPdf prepare_replica_pdf(const PairStore &pairs, const std::vector<int> &labels,
                               int regions, std::int64_t total, int boundaries, MPI_Comm comm);
std::vector<ReplicaCosts> replica_chi2(const PairStore &pairs, const std::vector<int> &labels,
                                      const ReplicaPdf &pdf, const std::vector<PdfTrials> &jobs,
                                      MPI_Comm comm);
std::array<std::vector<ReplicaFit>, 2> fit_replica_pdf(const PairStore &pairs,
    const std::vector<int> &labels, const ReplicaPdf &pdf, double search_scale, MPI_Comm comm,
    double sparse_rise = 0, double ordinary_rise = 20);
} // namespace bcg
