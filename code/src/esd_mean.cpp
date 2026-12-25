#include "bcg_esd.hpp"
#include "bcg_mpi_rows.hpp"
#include <iostream>

namespace bcg_esd {
// ==========================================
// Function: Annulus::discard_inputs
// Method: Release the auxiliary stream once either local or global counts rule out a mean.
// ==========================================
void Annulus::discard_inputs() {
    pdf_only_ = true;
    multiplicity_.clear();
    std::vector<MeanInput>().swap(inputs_);
    if (spill_) {
        spill_.reset();
        bcg::fs::remove(spill_path_);
    }
}

// ==========================================
// Function: Annulus::track
// Method: Follow the projected pair order. A local lower bound can rule out a mean,
//         but only the global counts can select it. Spill very long repeat sequences.
// ==========================================
void Annulus::track(const bcg::Source &s, const bcg::LensGeometry &lens, const Config &cfg) {
    if (pdf_only_) return;
    const Sky sky{s.ra, s.dec};
    ++multiplicity_[sky];
    if (count >= cfg.pdf_min_pairs && multiplicity_.size() >= static_cast<std::size_t>(cfg.pdf_min_sources)) {
        discard_inputs();
        return;
    }
    const std::size_t spools = cfg.n_r_bins * (cfg.random_catalog.enabled ? 2u : 1u);
    // Budget a map node conservatively. Even with 256 real and 256 random
    // annuli at 64 MiB this leaves room to reach the default pair threshold.
    const std::size_t map_bytes = cfg.memory_bytes() / 8 / spools;
    if (multiplicity_.size() > map_bytes / 96)
        throw std::runtime_error("Source identities exceed memory budget; increase run.memory-mb or lower PDF minima");
    const MeanInput row{sky, s.snrf, bcg::Cosmology::beta(lens.z, s.zp, lens.chi, s.chi), s.de};
    const auto buffer_rows = std::min<std::size_t>(256, map_bytes / 2 / sizeof(MeanInput));
    if (!spill_ && inputs_.size() >= buffer_rows) {
        spill_ = std::make_unique<bcg::BinaryWriter<MeanInput>>(spill_path_, 4096);
        for (const auto &input : inputs_) spill_->append(input);
        std::vector<MeanInput>().swap(inputs_);
    }
    if (spill_) spill_->append(row);
    else inputs_.push_back(row);
}

// ==========================================
// Function: Annulus::select
// Method: Count exact (RA, Dec) keys across files and ranks before assigning sky regions.
// ==========================================
void Annulus::select(const Config &cfg, MPI_Comm comm) {
    if (spill_) spill_->close();
    std::int64_t stats[] = {count, pdf_only_, static_cast<std::int64_t>(multiplicity_.size())};
    MPI_Allreduce(MPI_IN_PLACE, stats, 3, MPI_INT64_T, MPI_SUM, comm);
    total = stats[0];
    if (!total || stats[1] || (total >= cfg.pdf_min_pairs && !cfg.pdf_min_sources))
        return discard_inputs();

    struct Entry { Sky sky; std::int64_t count; };
    if (static_cast<std::uint64_t>(stats[2]) > cfg.memory_bytes() / 8 / sizeof(Entry))
        throw std::runtime_error("Mean source exchange exceeds run.memory-mb; lower PDF minima or increase memory");
    std::vector<Entry> local;
    local.reserve(multiplicity_.size());
    for (const auto &v : multiplicity_) local.push_back({v.first, v.second});
    multiplicity_.clear();
    for (const auto &v : bcg::allgather_rows(local, comm)) {
        multiplicity_[v.sky] += v.count;
        if (total >= cfg.pdf_min_pairs && multiplicity_.size() >= static_cast<std::size_t>(cfg.pdf_min_sources))
            return discard_inputs();
    }
    use_mean = true;
}

// ==========================================
// Function: Annulus::measure_mean
// Method: Use fixed full-annulus multiplicities and calibrated G with a common N
//         denominator. Reuse each region's sums for both shear components and responses.
// ==========================================
void Annulus::measure_mean(Result &out, const LensStack &stack, const Config &cfg, MPI_Comm comm) const {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    const int regions = stack.sample.regions;
    if (!rank) std::cout << "  [flag] estimator=SNR_F mean pairs=" << total
                         << " sources=" << multiplicity_.size() << " scale=" << cfg.mean_snrf_scale << std::endl;
    enum { tangential, cross, norm, first, second, fields };
    std::vector<long double> sums((regions+1)*fields);
    out.removed_pairs.assign(regions, 0);
    double low = std::numeric_limits<double>::infinity(), high = 0;
    std::unique_ptr<bcg::BinaryReader<MeanInput>> reader;
    if (spill_) reader = std::make_unique<bcg::BinaryReader<MeanInput>>(spill_path_, 65536);
    std::int64_t seen = 0;
    MeanInput row;
    scan([&](const bcg::PairRecord &p) {
        if (reader) {
            if (!reader->next(row)) throw std::runtime_error("Truncated mean input stream");
        } else row = inputs_.at(seen);
        ++seen;
        if (!std::isfinite(row.snrf))
            throw std::runtime_error("SNR_F mean requires [shear_columns] int-SNR_F. "
                                     "Set pdf-min-pairs and pdf-min-sources to 0 for PDF-only measurement.");
        const long double x = static_cast<long double>(row.snrf) / cfg.mean_snrf_scale;
        const long double x2 = x*x;
        const long double w = x2 == 0 ? 0 : 1 / (1/x2 + multiplicity_.at(row.sky)*x2);
        const long double b = row.beta, f = w*b, d = f*b*row.de;
        low = std::min(low, row.beta);
        high = std::max(high, row.beta);
        const int slot = regions ? stack.labels.at(p.lens)+1 : 0;
        if (regions) ++out.removed_pairs.at(slot-1);
        auto *a = sums.data()+slot*fields;
        a[tangential] += f*p.gt;
        a[cross] += f*p.gx;
        a[norm] += d;
        a[first] += d*b;
        a[second] += d*b*b;
    });
    if (seen != count || (reader && reader->next(row)))
        throw std::runtime_error("Mean inputs do not match the pair spool");
    MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()), MPI_LONG_DOUBLE, MPI_SUM, comm);
    if (regions) MPI_Allreduce(MPI_IN_PLACE, out.removed_pairs.data(), regions, MPI_INT64_T, MPI_SUM, comm);
    for (int j=1; j<=regions; ++j)
        for (int i=0; i<fields; ++i) sums[i] += sums[j*fields+i];

    auto &r = out.reduced_shear;
    r.analytic_mean = true;
    if (cfg.reduced_shear_response) {
        MPI_Allreduce(&low, &r.beta_min, 1, MPI_DOUBLE, MPI_MIN, comm);
        MPI_Allreduce(&high, &r.beta_max, 1, MPI_DOUBLE, MPI_MAX, comm);
        r.constant_beta = r.beta_min == r.beta_max;
        r.bandwidth_change = r.response_change = 0;
        r.beta1_replicas.assign(regions, r.beta1);
        r.beta2_replicas.assign(regions, r.beta2);
    }
    for (int j=0; j<=regions; ++j) {
        const auto kept = [&](int i) { return sums[i] - (j ? sums[j*fields+i] : 0.L); };
        const bool empty = j && out.removed_pairs[j-1] == total;
        const long double den = kept(norm);
        const bool valid = !empty && den > 0 && std::isfinite(den);
        for (int c=0; c<2; ++c) {
            auto &replicas = c ? out.cross_replicas : out.tangential_replicas;
            auto &value = j ? replicas[j-1] : (c ? out.cross : out.measured);
            const double estimate = valid ? static_cast<double>(kept(c ? cross : tangential)/den)
                                          : std::numeric_limits<double>::quiet_NaN();
            if (std::isfinite(estimate)) value = estimate;
            out.pdf_status[c].push_back(empty ? bcg::PdfStatus::too_few : std::isfinite(estimate)
                ? bcg::PdfStatus::valid : bcg::PdfStatus::invalid_curve);
        }
        if (cfg.reduced_shear_response && valid) {
            (j ? r.beta1_replicas[j-1] : r.beta1) = r.constant_beta ? r.beta_min : kept(first)/den;
            (j ? r.beta2_replicas[j-1] : r.beta2) = r.constant_beta ? r.beta_min*r.beta_min : kept(second)/den;
        }
    }
    if (cfg.reduced_shear_response)
        r.status = std::isfinite(r.beta1) && std::isfinite(r.beta2) && r.beta_min > 0 &&
                   r.beta_max >= r.beta_min && std::isfinite(r.beta_max)
            ? bcg::ReducedShearStatus::valid : bcg::ReducedShearStatus::invalid_input;
}
} // namespace bcg_esd
