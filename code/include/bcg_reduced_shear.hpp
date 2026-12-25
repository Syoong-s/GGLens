#pragma once
#include "bcg_jackknife.hpp"

namespace bcg {
enum class ReducedShearStatus : std::uint8_t {
    valid, missing, invalid_pdf, invalid_input, too_few, bandwidth_failure,
    weak_response, unstable_response
};

inline const char *reduced_shear_status_name(ReducedShearStatus status) {
    switch (status) {
    case ReducedShearStatus::valid: return "valid";
    case ReducedShearStatus::missing: return "missing";
    case ReducedShearStatus::invalid_pdf: return "invalid_pdf";
    case ReducedShearStatus::invalid_input: return "invalid_input";
    case ReducedShearStatus::too_few: return "too_few";
    case ReducedShearStatus::bandwidth_failure: return "bandwidth_failure";
    case ReducedShearStatus::weak_response: return "weak_response";
    case ReducedShearStatus::unstable_response: return "unstable_response";
    }
    return "invalid_input";
}

// Local PDF-SYM response to G_i -> G_i + epsilon*D_i*beta_i^q.
// These are signed response coefficients, not positive-weight beta moments.
// Replica diagnostics keep the full fit, PDF edges, pilot, and bandwidths fixed;
// they do not replace the ESD jackknife covariance or trigger new PDF searches.
struct ReducedShearResponse {
    ReducedShearStatus status = ReducedShearStatus::missing;
    bool constant_beta = false;
    bool analytic_mean = false; // Exact weighted moments, no PDF kernel or pilot.
    double beta1 = std::numeric_limits<double>::quiet_NaN();
    double beta2 = beta1, beta_min = beta1, beta_max = beta1;
    // H=sum_b A0_b^2/N_b and its independent-pair kernel sampling-noise
    // estimate V=sum_i,b a0_i,b^2/N_b. Both neighbouring bandwidths require
    // H>9V. This diagnostic does not model repeated-source correlations.
    double information = beta1, noise_information = beta1;
    // H relative change (<=.25), and max Lq change normalized by
    // max(|Lq|, beta_max^q) (<=.05), between selected neighbouring widths.
    double bandwidth_change = beta1, response_change = beta1;
    std::int64_t pilot_count = 0;
    // Selected kernel widths at 0, positive PDF edges, then negative edges.
    std::vector<double> bandwidths;
    std::vector<double> beta1_replicas, beta2_replicas;
};

ReducedShearResponse measure_reduced_shear_response(const PairStore &pairs,
    const std::vector<int> &labels, const std::vector<double> &edges,
    const ReplicaFit &fit, int regions, MPI_Comm comm);

// Optional read-only diagnostic export. All ranks must call it together. One
// extra scan saves every pair when N<=65536, otherwise a fixed-seed stratified
// sample of 65536 global (rank-concatenated) indices. Only rank zero writes.
// This does not alter the response, fit, or pair values and is not a replacement
// for the full data when complete_sample=0. Indices are not stable source IDs.
// Explicit array storage on rank zero is bounded by 88*65536+16*ranks bytes
// (5,767,168+16*ranks), excluding existing PairStore/MPI and stream buffers.
void write_reduced_shear_diagnostics(const PairStore &pairs,
    const std::vector<int> &labels, const std::vector<double> &edges,
    const ReplicaFit &fit, const ReducedShearResponse &response,
    int regions, MPI_Comm comm, const std::string &path);
} // namespace bcg
