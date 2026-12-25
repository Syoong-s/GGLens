#include "bcg_archive.hpp"
#include "bcg_esd.hpp"
#include <iostream>
#include <numeric>

namespace bcg_esd {
namespace {
constexpr char magic[] = "FQESDMEA";
constexpr std::uint32_t version = 3;
constexpr std::uint32_t parent_version = 6;
constexpr std::uint32_t fd_version = 7;
constexpr std::uint32_t photoz_version = 8;
constexpr std::uint32_t random_version = 4;
constexpr std::uint32_t fixed_random_version = 5; // Only full random values and their PDF statuses.

// ==========================================
// Function: write_random_bin
// Method: Append the separately measured random signal and its deletion statistics.
// ==========================================
void write_random_bin(bcg::archive::Writer &out, const Result &bin, std::size_t regions) {
    if (bin.tangential_replicas.size() != regions || bin.cross_replicas.size() != regions ||
        bin.removed_pairs.size() != regions || bin.pdf_status[0].size() != regions + 1 ||
        bin.pdf_status[1].size() != regions + 1)
        throw std::runtime_error("Inconsistent random jackknife dimensions");
    out.put(bin.effective);
    out.put(bin.count);
    out.put(bin.measured);
    out.put(bin.cross);
    out.write(bin.tangential_replicas.data(), regions);
    out.write(bin.cross_replicas.data(), regions);
    out.write(bin.removed_pairs.data(), regions);
    for (const auto &component : bin.pdf_status)
        for (const auto status : component) out.put(static_cast<std::uint8_t>(status));
}

// ==========================================
// Function: read_random_bin
// Method: Restore the random counterpart with the real bin's radial edges.
// ==========================================
Result read_random_bin(bcg::archive::Reader &in, const Result &real, int regions) {
    Result bin;
    bin.low = real.low;
    bin.high = real.high;
    bin.effective = in.get<double>();
    bin.count = in.get<std::int64_t>();
    bin.measured = in.get<double>();
    bin.cross = in.get<double>();
    bin.tangential_replicas.resize(regions);
    bin.cross_replicas.resize(regions);
    bin.removed_pairs.resize(regions);
    in.read(bin.tangential_replicas.data(), regions);
    in.read(bin.cross_replicas.data(), regions);
    in.read(bin.removed_pairs.data(), regions);
    for (auto &component : bin.pdf_status) {
        component.resize(regions+1);
        for (auto &status : component) status = static_cast<bcg::PdfStatus>(in.get<std::uint8_t>());
    }
    return bin;
}

// ==========================================
// Function: validate_replicas
// Method: Verify pair counts and PDF statuses against serialized estimates.
// ==========================================
void validate_replicas(const Result &bin, unsigned regions) {
    if (bin.count < 0) throw std::runtime_error("Invalid lens–source pair count");
    auto remaining = bin.count;
    for (auto removed : bin.removed_pairs) {
        if (removed < 0 || removed > remaining) throw std::runtime_error("Invalid removed pair count");
        remaining -= removed;
    }
    if (regions && remaining) throw std::runtime_error("Jackknife counts do not sum to the radial pair count");
    for (int c = 0; c < 2; ++c) {
        const auto &replicas = c ? bin.cross_replicas : bin.tangential_replicas;
        for (unsigned s = 0; s <= regions; ++s) {
            const auto status = bin.pdf_status[c][s];
            const auto value = s ? replicas[s-1] : (c ? bin.cross : bin.measured);
            if (status > bcg::PdfStatus::invalid_curve ||
                ((status == bcg::PdfStatus::valid) != std::isfinite(value)))
                throw std::runtime_error("Invalid PDF fit status");
        }
    }
}

void write_response(bcg::archive::Writer &out, const bcg::ReducedShearResponse &r, int regions) {
    out.put(static_cast<std::uint8_t>(r.status));
    // Bit 0 retains the historical constant-geometry flag. Bit 1 identifies
    // the analytic mean so that it never passes as a validated PDF kernel.
    out.put(static_cast<std::uint8_t>((r.constant_beta ? 1 : 0) | (r.analytic_mean ? 2 : 0)));
    out.put(r.pilot_count);
    const double values[] = {r.beta1, r.beta2, r.beta_min, r.beta_max, r.information,
        r.noise_information, r.bandwidth_change, r.response_change};
    out.write(values, std::size(values));
    out.put(static_cast<std::uint32_t>(r.bandwidths.size()));
    out.write(r.bandwidths.data(), r.bandwidths.size());
    for (const auto *replicas : {&r.beta1_replicas, &r.beta2_replicas}) {
        if (replicas->empty()) {
            for (int i = 0; i < regions; ++i) out.put(std::numeric_limits<double>::quiet_NaN());
        } else {
            if (replicas->size() != static_cast<std::size_t>(regions))
                throw std::runtime_error("Invalid reduced-shear response replica count");
            out.write(replicas->data(), replicas->size());
        }
    }
}

bcg::ReducedShearResponse read_response(bcg::archive::Reader &in, int regions) {
    bcg::ReducedShearResponse r;
    r.status = static_cast<bcg::ReducedShearStatus>(in.get<std::uint8_t>());
    const auto flags = in.get<std::uint8_t>();
    r.constant_beta = (flags & 1) != 0;
    r.analytic_mean = (flags & 2) != 0;
    r.pilot_count = in.get<std::int64_t>();
    double values[8];
    in.read(values, std::size(values));
    r.beta1 = values[0]; r.beta2 = values[1]; r.beta_min = values[2]; r.beta_max = values[3];
    r.information = values[4]; r.noise_information = values[5];
    r.bandwidth_change = values[6]; r.response_change = values[7];
    const auto widths = in.get<std::uint32_t>();
    if (r.status > bcg::ReducedShearStatus::unstable_response || flags > 3 ||
        r.pilot_count < 0 ||
        in.remaining() < 8ULL*(widths + 2ULL*regions + 1))
        throw std::runtime_error("Invalid reduced-shear response record");
    r.bandwidths.resize(widths);
    in.read(r.bandwidths.data(), widths);
    for (double h : r.bandwidths)
        if (!(h > 0 && std::isfinite(h))) throw std::runtime_error("Invalid response kernel width");
    r.beta1_replicas.resize(regions);
    r.beta2_replicas.resize(regions);
    in.read(r.beta1_replicas.data(), regions);
    in.read(r.beta2_replicas.data(), regions);
    if (r.status == bcg::ReducedShearStatus::valid &&
        !(std::isfinite(r.beta1) && std::isfinite(r.beta2) && r.beta_min > 0 &&
          r.beta_max >= r.beta_min && std::isfinite(r.beta_max)))
        throw std::runtime_error("Invalid reduced-shear response coefficients");
    if (r.status == bcg::ReducedShearStatus::valid) {
        if (r.constant_beta) {
            if (r.beta_min != r.beta_max || r.beta1 != r.beta_min ||
                r.beta2 != r.beta1*r.beta1 || widths ||
                r.bandwidth_change != 0 || r.response_change != 0)
                throw std::runtime_error("Invalid constant-geometry response identity");
        } else if (r.analytic_mean) {
            if (widths || r.pilot_count || r.beta_min == r.beta_max ||
                r.bandwidth_change != 0 || r.response_change != 0)
                throw std::runtime_error("Invalid SNR_F mean response diagnostics");
        } else if (widths < 3 || widths % 2 != 1 ||
                   !(r.pilot_count >= 512 && r.information > 9*r.noise_information &&
                     r.noise_information >= 0 && std::isfinite(r.information) &&
                     std::isfinite(r.noise_information) && r.bandwidth_change >= 0 &&
                     r.bandwidth_change <= 0.25 && r.response_change >= 0 && r.response_change <= 0.05)) {
            throw std::runtime_error("Invalid PDF-SYM response diagnostics");
        }
    }
    return r;
}

std::string calibration_summary(const Measurement &measurement) {
    std::ostringstream out;
    if (measurement.calibration_sources >= 0)
        out << "Self-calibration all-R unique rows=" << measurement.calibration_sources << "; ";
    out << measurement.calibration.description();
    return out.str();
}
} // namespace

// ==========================================
// Function: write_measurement
// Method: Keep the v3/v6 layout for manual calibration. Append both line summaries for self-calibration.
// ==========================================
void write_measurement(const bcg::fs::path &path, const Measurement &m) {
    const bool has_random = !m.random_bins.empty();
    if (has_random ? (m.random_lenses <= 0 || m.random_bins.size() != m.bins.size()) : m.random_lenses != 0)
        throw std::runtime_error("Inconsistent random measurement dimensions");
    bcg::archive::publish(path, [&](const auto &temporary) {
        bcg::archive::Writer out(temporary);
        const auto &[center, cosmology, sample, radial_bins] = m.metadata;
        const auto &cal = m.calibration;
        out.write(magic, sizeof(magic) - 1);
        const bool photoz = !m.photoz.bins.empty();
        const bool extended = photoz || has_random || m.pixel_scale > 0 || m.fd_fits.has_value();
        out.put(photoz ? photoz_version : m.fd_fits ? fd_version : extended ? parent_version : version);
        out.put(static_cast<std::uint32_t>(center));
        out.put(static_cast<std::uint32_t>(radial_bins));
        out.put(static_cast<std::uint32_t>(sample.regions));
        out.put(sample.redshift);
        out.put(sample.stellar_mass);
        const double cosmology_values[] = {cosmology.omega_m, cosmology.h, cosmology.sigma8,
            cosmology.omega_b_h2, cosmology.spectral_index, cosmology.neutrino_mass};
        out.write(cosmology_values, std::size(cosmology_values));
        out.put(m.sources_after_cuts);
        out.put(m.calibration_sources);
        out.put(m.photometry_selected);
        out.put(static_cast<std::uint32_t>(m.requested_regions));
        out.put(static_cast<std::uint32_t>(m.fd_restored));
        out.put(static_cast<std::uint32_t>(m.fd_bins));
        out.put(m.fd_limit);
        const double calibration_values[] = {cal.m1, cal.m2, cal.c1, cal.c2};
        out.write(calibration_values, std::size(calibration_values));

        out.put(static_cast<std::uint32_t>(m.weight));
        for (int groups : m.groups_per_region) out.put(static_cast<std::uint32_t>(groups));
        out.put(m.bins.front().low);
        for (const auto &bin : m.bins) out.put(bin.high);
        for (const auto &bin : m.bins) {
            out.put(bin.effective);
            out.put(bin.count);
            out.put(bin.measured);
            out.put(bin.cross);
        }
        for (const auto &bin : m.bins) out.write(bin.tangential_replicas.data(), sample.regions);
        for (const auto &bin : m.bins) out.write(bin.cross_replicas.data(), sample.regions);
        for (const auto &bin : m.bins) {
            out.write(bin.removed_pairs.data(), sample.regions);
            for (const auto &component : bin.pdf_status)
                for (auto status : component) out.put(static_cast<std::uint8_t>(status));
        }
        for (const auto &bin : m.bins) write_response(out, bin.reduced_shear, sample.regions);
        if (extended) {
            out.put(static_cast<std::uint32_t>((!has_random ? 0 : m.random_jackknife ? 1 : 2) | (m.beta_weighted ? 4 : 0)));
            out.put(m.pixel_scale);
        }
        if (m.fd_fits) {
            for (const auto &fit : *m.fd_fits) {
                // m and c already occupy the original calibration header.
                out.put(fit.sigma_m);
                out.put(fit.sigma_c);
                out.put(fit.covariance);
                out.put(fit.chi2);
                out.put(static_cast<std::uint32_t>(fit.count));
            }
        }
        if (has_random) {
            for (const auto *counts : {&m.parent_real, &m.parent_random}) {
                if (counts->size() != static_cast<std::size_t>(sample.regions))
                    throw std::runtime_error("Missing parent center counts");
                for (int value : *counts) out.put(static_cast<std::uint32_t>(value));
            }
            if (m.nz.size() != 22) throw std::runtime_error("Missing parent redshift histograms");
            out.write(m.nz.data(), m.nz.size());
            out.put(m.random_lenses);
            const int random_regions = m.random_jackknife ? sample.regions : 0;
            for (const auto &bin : m.random_bins) write_random_bin(out, bin, random_regions);
        }
        if (photoz) {
            if (m.photoz.bins.size()!=m.bins.size())
                throw std::runtime_error("Wrong number of photo-z response bins");
            out.put(std::uint32_t(m.photoz.verified));
            for (const auto &v:m.photoz.bins) {
                out.put(v.coverage);
                out.put(v.lens_neff);
                out.put(v.source_neff);
                out.write(v.scales.data(),photoz_nodes);
                out.write(v.weights.data(),photoz_nodes);
            }
        }
        out.seal();
    });
}

// ==========================================
// Function: read_measurement
// Method: Load legacy snapshots and verify the optional random measurements in newer snapshots.
// ==========================================
Measurement read_measurement(const bcg::fs::path &path) {
    try {
        bcg::archive::Reader in(path);
        char prefix[sizeof(magic) - 1];
        in.read(prefix, sizeof(prefix));
        if (std::string(prefix, sizeof(prefix)) != magic)
            throw std::runtime_error("Unsupported measurement snapshot format");
        const auto saved_version = in.get<std::uint32_t>();
        if (saved_version < 2 || saved_version > photoz_version)
            throw std::runtime_error("Unsupported measurement snapshot version " + std::to_string(saved_version) +
                " (expected 2–" + std::to_string(photoz_version) + "). Rerun the measure stage with this binary.");
        const auto center = in.get<std::uint32_t>();
        const auto n = in.get<std::uint32_t>();
        const auto regions = in.get<std::uint32_t>();
        if (center > static_cast<std::uint32_t>(bcg::Center::group) || n < 1 || n > max_radial_bins ||
            regions < 2 || regions >= std::numeric_limits<int>::max())
            throw std::runtime_error("Invalid measurement dimensions");

        Measurement m;
        auto &sample = m.metadata.sample;
        m.metadata.center = static_cast<bcg::Center>(center);
        m.metadata.radial_bins = static_cast<int>(n);
        sample.regions = static_cast<int>(regions);
        sample.redshift = in.get<double>();
        sample.stellar_mass = in.get<double>();
        double cosmology[6];
        in.read(cosmology, std::size(cosmology));
        m.metadata.cosmology = {cosmology[0], cosmology[1], cosmology[2], cosmology[3], cosmology[4], cosmology[5]};
        m.sources_after_cuts = in.get<std::int64_t>();
        m.calibration_sources = in.get<std::int64_t>();
        m.photometry_selected = in.get<std::int64_t>();
        const auto requested = in.get<std::uint32_t>();
        const auto restored = in.get<std::uint32_t>();
        const auto fd_bins = in.get<std::uint32_t>();
        m.fd_limit = in.get<double>();
        double calibration[4];
        in.read(calibration, std::size(calibration));
        m.calibration = {calibration[0], calibration[1], calibration[2], calibration[3]};
        if (requested < regions || requested > std::numeric_limits<int>::max() || restored > 1 ||
            fd_bins > 100 || m.sources_after_cuts <= 0 || m.calibration_sources < -1 ||
            m.calibration_sources > m.sources_after_cuts || m.photometry_selected < -1 ||
            (fd_bins == 0 ? m.calibration_sources != -1 || m.fd_limit != 0 :
             fd_bins < 2 || m.calibration_sources <= 0 || !(m.fd_limit > 0 && std::isfinite(m.fd_limit))))
            throw std::runtime_error("Invalid measurement statistics");
        m.requested_regions = static_cast<int>(requested);
        m.fd_restored = restored != 0;
        m.fd_bins = static_cast<int>(fd_bins);
        validate_cosmology(m.metadata.cosmology);
        m.calibration.validate();

        const auto weight = in.get<std::uint32_t>();
        if (weight > static_cast<unsigned>(JackknifeWeight::equal)) throw std::runtime_error("Invalid jackknife weighting");
        m.weight = static_cast<JackknifeWeight>(weight);
        const std::uint64_t expected = 4ULL*regions + 8ULL*(2 + 5ULL*n + 3ULL*n*regions)
                                     + 2ULL*n*(1ULL+regions);
        const auto minimum = expected + (saved_version >= 3 ? n*(78ULL + 16ULL*regions) : 0);
        if ((saved_version == 2 && in.remaining() != expected) || in.remaining() < minimum)
            throw std::runtime_error("Invalid measurement snapshot length");
        m.groups_per_region.resize(regions);
        for (auto &groups : m.groups_per_region) {
            const auto count = in.get<std::uint32_t>();
            if (!count || count > std::numeric_limits<int>::max())
                throw std::runtime_error("Invalid jackknife region group count");
            groups = static_cast<int>(count);
            sample.n_lenses += groups;
        }
        if (m.photometry_selected > sample.n_lenses ||
            (m.metadata.center != bcg::Center::bcg && m.photometry_selected != -1))
            throw std::runtime_error("Invalid photometry selection count");
        m.bins.resize(n);
        auto edge = in.get<double>();
        for (auto &bin : m.bins) {
            bin.low = edge;
            bin.high = edge = in.get<double>();
            if (!(bin.low > 0 && bin.high >= bin.low && std::isfinite(bin.high)))
                throw std::runtime_error("Invalid radial edges");
        }
        for (auto &bin : m.bins) {
            bin.effective = in.get<double>();
            bin.count = in.get<std::int64_t>();
            bin.measured = in.get<double>();
            bin.cross = in.get<double>();
            if (bin.count < 0) throw std::runtime_error("Invalid lens–source pair count");
        }
        for (auto &bin : m.bins) {
            bin.tangential_replicas.resize(regions);
            in.read(bin.tangential_replicas.data(), regions);
        }
        for (auto &bin : m.bins) {
            bin.cross_replicas.resize(regions);
            in.read(bin.cross_replicas.data(), regions);
        }
        for (auto &bin : m.bins) {
            bin.removed_pairs.resize(regions);
            in.read(bin.removed_pairs.data(), regions);
            for (auto &component : bin.pdf_status) {
                component.resize(regions+1);
                for (auto &code : component) code = static_cast<bcg::PdfStatus>(in.get<std::uint8_t>());
            }
        }
        if (saved_version >= 3)
            for (auto &bin : m.bins) bin.reduced_shear = read_response(in, sample.regions);
        unsigned mode = saved_version == random_version ? 1 : saved_version == fixed_random_version ? 2 : 0;
        if (saved_version >= parent_version) {
            mode = in.get<std::uint32_t>();
            m.beta_weighted = mode & 4;
            mode &= ~4u;
            if (m.beta_weighted && m.calibration_sources < 0)
                throw std::runtime_error("Missing beta-weighted calibration");
            m.pixel_scale = in.get<double>();
            if (mode > 2 || !std::isfinite(m.pixel_scale) || m.pixel_scale < 0)
                throw std::runtime_error("Invalid measurement extension");
            if (saved_version == fd_version || (saved_version >= photoz_version && m.calibration_sources >= 0)) {
                auto &fits = m.fd_fits.emplace();
                for (std::size_t i = 0; i < fits.size(); ++i) {
                    auto &fit = fits[i];
                    fit.m = calibration[i];
                    fit.c = calibration[i+2];
                    fit.sigma_m = in.get<double>();
                    fit.sigma_c = in.get<double>();
                    fit.covariance = in.get<double>();
                    fit.chi2 = in.get<double>();
                    const auto valid = in.get<std::uint32_t>();
                    if (valid < 2 || valid > fd_bins || !std::isfinite(fit.sigma_m) || fit.sigma_m <= 0 ||
                        !std::isfinite(fit.sigma_c) || fit.sigma_c <= 0 || !std::isfinite(fit.covariance) ||
                        std::abs(fit.covariance) > fit.sigma_m*fit.sigma_c*(1+1e-12) ||
                        !std::isfinite(fit.chi2) || fit.chi2 < 0)
                        throw std::runtime_error("Invalid FD regression summary");
                    fit.count = static_cast<int>(valid);
                }
            }
            if (mode) {
                for (auto *counts : {&m.parent_real, &m.parent_random}) {
                    counts->resize(regions);
                    for (auto &value : *counts) {
                        const auto number = in.get<std::uint32_t>();
                        if (number > std::numeric_limits<int>::max())
                            throw std::runtime_error("Invalid parent center count");
                        value = static_cast<int>(number);
                    }
                }
                m.nz.resize(22);
                in.read(m.nz.data(), m.nz.size());
                if (!std::isfinite(m.nz[0]) || !std::isfinite(m.nz[1]) || m.nz[1] <= m.nz[0] ||
                    std::any_of(m.nz.begin()+2, m.nz.end(), [](double x) {
                        return !std::isfinite(x) || x < 0 || x != std::floor(x);
                    })) throw std::runtime_error("Invalid redshift histograms");
            }
        }
        if (mode) {
            m.random_jackknife = mode == 1;
            const auto random_regions = m.random_jackknife ? regions : 0;
            const auto photoz_bytes = saved_version >= photoz_version ? 4 + 8ULL*n*(3+2*photoz_nodes) : 0;
            if (in.remaining() != 16 + n*(34 + 26ULL*random_regions) + photoz_bytes)
                throw std::runtime_error("Invalid random measurement snapshot length");
            m.random_lenses = in.get<std::int64_t>();
            if (m.random_lenses <= 0) throw std::runtime_error("Invalid random lens count");
            if (!m.nz.empty()) {
                const auto real_total = std::accumulate(m.parent_real.begin(), m.parent_real.end(), 0LL);
                if (real_total < sample.n_lenses ||
                    std::accumulate(m.parent_random.begin(), m.parent_random.end(), 0LL) != m.random_lenses ||
                    std::accumulate(m.nz.begin()+2,m.nz.begin()+12,0.) != real_total ||
                    std::accumulate(m.nz.begin()+12,m.nz.end(),0.) != m.random_lenses)
                    throw std::runtime_error("Mismatched parent center counts");
            }
            for (const auto &bin : m.bins) m.random_bins.push_back(read_random_bin(in, bin, random_regions));
        }
        if (saved_version >= photoz_version) {
            const auto verified=in.get<std::uint32_t>();
            if (verified>1) throw std::runtime_error("Invalid photo-z selection flag");
            m.photoz.verified=verified;
            m.photoz.bins.resize(n);
            for (auto &v:m.photoz.bins) {
                v.coverage=in.get<double>();
                v.lens_neff=in.get<double>();
                v.source_neff=in.get<double>();
                in.read(v.scales.data(),photoz_nodes);
                in.read(v.weights.data(),photoz_nodes);
                if (!(v.coverage>=0 && v.coverage<=1 && std::isfinite(v.lens_neff) && v.lens_neff>=0 &&
                      std::isfinite(v.source_neff) && v.source_neff>=0))
                    throw std::runtime_error("Invalid photo-z diagnostics");
                for (int j=0;j<photoz_nodes;++j)
                    if (!(std::isfinite(v.scales[j]) && v.scales[j]>0 &&
                          std::isfinite(v.weights[j]) && v.weights[j]>=0))
                        throw std::runtime_error("Invalid photo-z kernel");
            }
        }
        m.id = in.verify();
        for (const auto &bin : m.bins) validate_replicas(bin, regions);
        for (const auto &bin : m.random_bins) validate_replicas(bin, m.random_jackknife ? regions : 0);
        return m;
    } catch (const std::exception &error) {
        throw std::runtime_error("Invalid ESD measurement " + path.string() + ": " + error.what());
    }
}

// ==========================================
// Function: format_esd_table
// Method: Export corrected ESD columns with the independently measured random signal in comments.
// ==========================================
std::string format_esd_table(const Measurement &m, const std::string &source) {
    const auto &[center, cosmology, sample, radial_bins] = m.metadata;
    std::ostringstream out;
    out << std::scientific << std::setprecision(16)
        << "# R_low R_high R_eff n_pair ESD_meas ESD_sigma ESD_cross ESD_cross_sigma\n"
        << "# Comoving R [Mpc/h], ESD [h M_sun/pc^2]\n"
        << "# center=" << bcg::center_name(center) << " groups=" << sample.n_lenses << " z_eff=" << sample.redshift
        << " mean_Mstar_Msun_over_h=" << sample.stellar_mass << " n_jack=" << sample.regions << '\n'
        << "# jackknife_weight=" << weight_name(m.weight) << '\n'
        << "# measurement=" << source << '\n'
        << "# FD restored: " << m.fd_restored << ", calibration: " << m.calibration.description() << '\n'
        << "# sources_after_cuts=" << m.sources_after_cuts << '\n';
    if (m.photometry_selected >= 0) out << "# photometry_select_ge_1=" << m.photometry_selected << '\n';
    if (m.calibration_sources >= 0)
        out << "# Self-calibration: Cartesian unique all-R union, sources=" << m.calibration_sources
            << ", weight=" << (m.beta_weighted ? "beta-sum" : "row") << ", FD interval=[" << -m.fd_limit << ',' << m.fd_limit << "], bins=" << m.fd_bins << '\n';
    if (m.pixel_scale > 0) out << "# stellar_pixel_scale_arcsec=" << m.pixel_scale << '\n';
    if (m.random_lenses) {
        out << "# random_subtraction=true random_lenses=" << m.random_lenses << '\n'
            << "# random_jackknife=" << (m.random_jackknife ? "true" : "false") << '\n';
        for (std::size_t i = 0; i < m.random_bins.size(); ++i) {
            const auto &bin = m.random_bins[i];
            out << "# random bin=" << i+1 << " pairs=" << bin.count << " ESD=" << bin.measured
                << " cross=" << bin.cross << '\n';
        }
    }
    out << "# ESD_meas is the measured reduced-shear proxy. Model-side correction uses saved response moments.\n";
    out << "# reduced_shear_response_method=pdf-sym-boundary-knn-v1 or snrf-mean-v1 per bin\n";
    for (std::size_t i = 0; i < m.bins.size(); ++i) {
        const auto &r = m.bins[i].reduced_shear;
        out << "# reduced_shear bin=" << i+1 << " status=" << bcg::reduced_shear_status_name(r.status)
            << " L1=" << r.beta1 << " L2=" << r.beta2 << " beta_max=" << r.beta_max
            << " method=" << (r.analytic_mean ? "snrf-mean-v1" : "pdf-sym-boundary-knn-v1") << '\n';
    }
    for (const auto &bin : m.bins)
        out << bin.low << ' ' << bin.high << ' ' << bin.effective << ' ' << bin.count << ' '
            << bin.measured << ' ' << bin.sigma << ' ' << bin.cross << ' ' << bin.cross_sigma << '\n';
    return out.str();
}

void print_measurement_summary(const Measurement &m) {
    const auto &sample = m.metadata.sample;
    std::int64_t pairs = 0;
    for (const auto &bin : m.bins) {
        if (bin.count > std::numeric_limits<std::int64_t>::max() - pairs)
            throw std::runtime_error("Total lens–source pair count exceeds int64");
        pairs += bin.count;
    }
    std::cout << calibration_summary(m) << '\n'
              << "Sources after cuts: " << m.sources_after_cuts << '\n'
              << "Lens-source pairs: " << pairs << '\n'
              << "Combined " << bcg::center_name(m.metadata.center) << " stack: " << sample.n_lenses
              << " groups, mean z=" << sample.redshift;
    if (m.photometry_selected >= 0) std::cout << ", select>=1: " << m.photometry_selected;
    if (m.metadata.center == bcg::Center::bcg)
        std::cout << ", mean stellar mass [M_sun/h]=" << sample.stellar_mass;
    const auto range = std::minmax_element(m.groups_per_region.begin(), m.groups_per_region.end());
    std::cout << "\nJackknife regions: " << sample.regions << '/' << m.requested_regions
              << ", groups per region " << *range.first << " to " << *range.second << std::endl;
}
} // namespace bcg_esd
