#include "bcg_esd.hpp"
#include "bcg_mpi_rows.hpp"
#include "bcg_archive.hpp"
#include "bcg_physics.hpp"
#include <iostream>
#include <random>

namespace bcg_esd {
namespace {
using Point = std::array<double, 3>;

// ==========================================
// Function: dot
// Method: Compare spherical distances without computing an angle.
// ==========================================
double dot(const Point &a, const Point &b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

double separation_deg(const Point &a, const Point &b) {
    const double chord = std::hypot(a[0]-b[0], a[1]-b[1], a[2]-b[2]);
    return 2*std::asin(std::min(1.0, 0.5*chord))/bcg::deg;
}

// ==========================================
// Function: seed_centers
// Method: Initialize spherical k-means on a deterministic sample of the merged catalog.
// ==========================================
std::vector<Point> seed_centers(const std::vector<Point> &points, int regions) {
    std::mt19937 rng(1907);
    std::vector<Point> sample;
    const auto sample_size = std::min(points.size(), std::max<std::size_t>(8192, regions));
    std::sample(points.begin(), points.end(), std::back_inserter(sample), sample_size, rng);
    std::vector<double> distance(sample.size(), 2);
    std::vector<Point> centers;
    centers.push_back(sample[std::uniform_int_distribution<std::size_t>(0, sample.size() - 1)(rng)]);
    while (static_cast<int>(centers.size()) < regions) {
        double sum = 0;
        for (std::size_t i = 0; i < sample.size(); ++i) {
            distance[i] = std::min(distance[i], std::max(0.0, 1.0 - dot(sample[i], centers.back())));
            sum += distance[i];
        }
        if (!(sum > 0)) break;
        double step = std::uniform_real_distribution<double>(0.0, sum)(rng);
        auto pos = sample.size() - 1;
        for (std::size_t i = 0; i < sample.size(); ++i) {
            step -= distance[i];
            if (step < 0) { pos = i; break; }
        }
        centers.push_back(sample[pos]);
    }
    return centers;
}

int nearest_region(const Point &point, const std::vector<Point> &centers) {
    int best = 0;
    double similarity = dot(point, centers.front());
    for (std::size_t r = 1; r < centers.size(); ++r) {
        const double current = dot(point, centers[r]);
        if (current > similarity) { similarity = current; best = static_cast<int>(r); }
    }
    return best;
}

// ==========================================
// Function: spherical_regions
// Method: Assign rank-local sky positions, reduce centroid sums, and compact empty cells.
// ==========================================
std::vector<int> spherical_regions(const std::vector<Point> &points, int regions,
                                   std::vector<Point> &populated_centers, MPI_Comm comm) {
    int rank = 0, ranks = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    auto centers = rank == 0 ? seed_centers(points, regions) : std::vector<Point>{};
    regions = static_cast<int>(centers.size());
    MPI_Bcast(&regions, 1, MPI_INT, 0, comm);
    centers.resize(regions);
    MPI_Bcast(centers.data(), regions * sizeof(Point), MPI_BYTE, 0, comm);

    const auto [begin, end] = bcg::partition(points.size(), rank, ranks);
    std::vector<int> local(end - begin, -1);
    std::vector<double> sums(4 * regions);
    constexpr int max_iterations = 32;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        int changed = 0;
        std::fill(sums.begin(), sums.end(), 0);
        for (auto i = begin; i < end; ++i) {
            const Point &point = points[i];
            const int best = nearest_region(point, centers);
            changed |= local[i - begin] != best;
            local[i - begin] = best;
            for (int j = 0; j < 3; ++j) sums[4*best + j] += point[j];
            ++sums[4*best + 3];
        }
        MPI_Allreduce(MPI_IN_PLACE, sums.data(), 4 * regions, MPI_DOUBLE, MPI_SUM, comm);
        MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPI_INT, MPI_MAX, comm);
        // Keep the centers used for the accepted labels, including at the iteration limit.
        if (!changed || iteration + 1 == max_iterations) break;
        for (int r = 0; r < regions; ++r) {
            const auto *sum = sums.data() + 4*r;
            const double norm = std::hypot(sum[0], sum[1], sum[2]);
            if (norm > 0) centers[r] = {sum[0]/norm, sum[1]/norm, sum[2]/norm};
        }
    }
    std::vector<int> compact(regions, -1);
    for (int r = 0; r < regions; ++r) {
        if (sums[4*r + 3] == 0) continue;
        compact[r] = static_cast<int>(populated_centers.size());
        populated_centers.push_back(centers[r]);
    }
    for (auto &label : local) label = compact[label];
    return bcg::allgather_rows(local, comm);
}

// ==========================================
// Function: matched_group_stats
// Method: Accumulate population moments of linear halo mass over the global pair mask.
// ==========================================
MatchedGroupStats matched_group_stats(const std::vector<bcg::Lens> &lenses,
                                      const std::vector<std::uint64_t> &matched) {
    MatchedGroupStats result;
    long double squared_deviation = 0;
    for (std::size_t i = 0; i < lenses.size(); ++i) {
        if (!((matched[i / bcg::lenses_per_word] >> (i % bcg::lenses_per_word)) & 1)) continue;
        const long double mass = std::pow(10.0L, lenses[i].log_mh);
        const long double delta = mass - result.mean_halo_mass;
        ++result.count;
        result.mean_halo_mass += delta / result.count;
        squared_deviation += delta * (mass - result.mean_halo_mass);
    }
    result.std_halo_mass = std::sqrt(squared_deviation / result.count);
    return result;
}
} // namespace

void LensMoments::add(const bcg::Lens &lens, long double mass, std::int64_t count) {
    const long double w = count;
    sum[halo] += w*mass;
    sum[log_halo] += w*lens.log_mh;
    sum[stellar] += w*lens.stellar_mass;
    sum[z] += w*lens.z;
    sum[z2] += w*lens.z*lens.z;
}

// ==========================================
// Function: make_lens_stack
// Method: Build the model sample and collect mass statistics for all groups with pairs.
// ==========================================
LensStack make_lens_stack(const std::vector<bcg::Lens> &lenses, PairSpools &spools,
                          const Config &cfg, MPI_Comm comm) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<std::uint64_t> active(bcg::lens_mask_words(lenses.size()), 0);
    auto sparse = active;
    for (std::size_t j = 0; j < spools.real.size(); ++j) {
        auto &bin = spools.real[j];
        auto count = bin->count;
        MPI_Allreduce(MPI_IN_PLACE, &count, 1, MPI_INT64_T, MPI_SUM, comm);
        auto &mask = count >= cfg.pdf_bins + 1LL ? active : sparse;
        for (std::size_t i = 0; i < mask.size(); ++i) mask[i] |= bin->present[i];
        // Reduce the actual membership bits before releasing them, so a lens matched
        // on multiple ranks appears exactly once in the unweighted statistics.
        auto &stats = spools.lens_bins[j];
        auto *sums = stats.pairs.sum.data();
        MPI_Reduce(rank ? sums : MPI_IN_PLACE, rank ? nullptr : sums, LensMoments::size, MPI_LONG_DOUBLE, MPI_SUM, 0, comm);
        auto *bits = bin->present.data();
        MPI_Reduce(rank ? bits : MPI_IN_PLACE, rank ? nullptr : bits, static_cast<int>(mask.size()), MPI_UINT64_T, MPI_BOR, 0, comm);
        if (!rank) {
            for (std::size_t i = 0; i < lenses.size(); ++i) {
                if (!((bits[i / bcg::lenses_per_word] >> (i % bcg::lenses_per_word)) & 1)) continue;
                ++stats.count;
                stats.unique.add(lenses[i], std::pow(10.0L, lenses[i].log_mh), 1);
            }
        }
        std::vector<std::uint64_t>().swap(bin->present);
    }
    MPI_Allreduce(MPI_IN_PLACE, active.data(), static_cast<int>(active.size()),
                  MPI_UINT64_T, MPI_BOR, comm);
    const auto has_pairs = [&](std::size_t i) {
        return (active[i / bcg::lenses_per_word] >> (i % bcg::lenses_per_word)) & std::uint64_t{1};
    };
    LensStack stack;
    auto &sample = stack.sample;
    stack.labels.assign(lenses.size(), -1);
    std::vector<Point> points;
    std::size_t reliable = 0;
    const bool direct = cfg.group_entry == bcg::GroupEntry::file;
    const bool report_photometry = !direct && cfg.center == bcg::Center::bcg &&
                                   cfg.lens_columns.galaxy.photometry_select != 0;
    for (std::size_t i = 0; i < lenses.size(); ++i) {
        if (!has_pairs(i)) continue;
        const auto &lens = lenses[i];
        points.push_back(bcg::sky_xyz(lens.ra, lens.dec));
        sample.redshift += lens.z;
        if (cfg.center == bcg::Center::bcg) {
            sample.stellar_mass += lens.stellar_mass;
            if (report_photometry) reliable += lens.photometry_select >= 1;
        }
    }
    sample.n_lenses = points.size();
    if (sample.n_lenses < 2) throw std::runtime_error("Jackknife needs at least two groups with usable pairs");
    const auto mass_unit = direct ? cfg.group_file_columns.stellar_unit : cfg.lens_columns.galaxy.stellar_mass_unit;
    double mass_conversion = 1.0; // Convert the raw catalog masses to h^-1 M_sun.
    if (mass_unit == bcg::StellarMassUnit::h2_msun) mass_conversion = 1.0 / cfg.cosmology.h;
    if (mass_unit == bcg::StellarMassUnit::msun) mass_conversion = cfg.cosmology.h;
    sample.stellar_mass *= mass_conversion / sample.n_lenses;
    sample.redshift /= sample.n_lenses;

    const int requested = std::min(cfg.n_jack, static_cast<int>(sample.n_lenses));
    auto &centers = stack.region_centers;
    const auto labels = spherical_regions(points, requested, centers, comm);
    sample.regions = 1 + *std::max_element(labels.begin(), labels.end());
    if (sample.regions < 2) throw std::runtime_error("Lens sky positions cannot form jackknife regions");
    std::vector<int> counts(sample.regions);
    if (!rank) stack.region_sizes.resize(sample.regions);
    std::size_t pos = 0;
    for (std::size_t i = 0; i < lenses.size(); ++i) {
        if (!has_pairs(i)) {
            // Only this rank scans its stored pairs. Lenses seen solely in underpopulated
            // bins need local deletion labels, but do not enter the fitted lens sample.
            if ((sparse[i / bcg::lenses_per_word] >> (i % bcg::lenses_per_word)) & 1)
                stack.labels[i] = nearest_region(bcg::sky_xyz(lenses[i].ra, lenses[i].dec), centers);
            continue;
        }
        const int region = labels[pos];
        if (!rank) {
            auto &size = stack.region_sizes[region];
            const auto angle = separation_deg(points[pos], centers[region]);
            size.redshift += lenses[i].z;
            size.rms_deg += angle*angle;
            size.max_deg = std::max(size.max_deg, angle);
        }
        ++pos;
        stack.labels[i] = region;
        ++counts[region];
    }
    const auto bounds = std::minmax_element(counts.begin(), counts.end());
    if (!rank) {
        for (int r = 0; r < sample.regions; ++r) {
            auto &size = stack.region_sizes[r];
            size.redshift /= counts[r];
            size.rms_deg = std::sqrt(size.rms_deg/counts[r]);
        }
        for (auto &bin : spools.lens_bins) {
            bin.unique.sum[LensMoments::stellar] *= mass_conversion;
            bin.pairs.sum[LensMoments::stellar] *= mass_conversion;
        }
    }
    // Include groups found exclusively in sparse bins after assigning the deletion labels.
    for (std::size_t i = 0; i < active.size(); ++i) active[i] |= sparse[i];
    MPI_Reduce(rank == 0 ? MPI_IN_PLACE : active.data(), rank == 0 ? active.data() : nullptr,
               static_cast<int>(active.size()), MPI_UINT64_T, MPI_BOR, 0, comm);
    if (!rank) {
        stack.matched_groups = matched_group_stats(lenses, active);
        std::cout << "Combined " << bcg::center_name(cfg.center) << " stack: " << sample.n_lenses
                  << " groups, mean z=" << sample.redshift;
        if (report_photometry) std::cout << ", select>=1: " << reliable;
        if (cfg.center == bcg::Center::bcg)
            std::cout << ", stellar mass catalog unit=" << bcg::stellar_mass_unit_name(mass_unit)
                      << ", mean stellar mass [M_sun/h]=" << sample.stellar_mass;
        std::cout << "\nJackknife regions: " << sample.regions << '/' << cfg.n_jack
                  << ", groups per region " << *bounds.first << " to " << *bounds.second << std::endl;
    }
    stack.photometry_selected = report_photometry ? static_cast<std::int64_t>(reliable) : -1;
    stack.groups_per_region = std::move(counts);
    return stack;
}

// ==========================================
// Function: make_random_stack
// Method: Use the same spherical Voronoi cells and lens-index offset as the real stack.
// ==========================================
LensStack make_random_stack(const std::vector<bcg::Lens> &random_lenses, const LensStack &real_stack) {
    LensStack stack;
    stack.sample.regions = real_stack.sample.regions;
    stack.labels.resize(real_stack.labels.size(), -1);
    stack.labels.reserve(stack.labels.size() + random_lenses.size());
    for (const auto &lens : random_lenses)
        stack.labels.push_back(nearest_region(bcg::sky_xyz(lens.ra, lens.dec), real_stack.region_centers));
    return stack;
}
// Count centers before conditioning on a nonempty aperture. Only the normalization
// needs the nearest-cell labels for unmatched lenses. Do not change the FD union.
void record_parent_counts(Measurement &m, const std::vector<bcg::Lens> &lenses,
                          const std::vector<bcg::Lens> &random, const LensStack &stack, const Config &cfg) {
    m.nz.assign(22, 0);
    m.nz[0] = cfg.zmin;
    m.nz[1] = cfg.zmax;
    auto count = [&](const auto &catalog, auto &cells, int offset) {
        cells.assign(stack.sample.regions, 0);
        for (std::size_t i=0; i<catalog.size(); ++i) {
            const auto &lens = catalog[i];
            const int label = offset == 2 ? stack.labels[i] : -1;
            ++cells[label >= 0 ? label : nearest_region(bcg::sky_xyz(lens.ra, lens.dec), stack.region_centers)];
            const auto j = static_cast<int>(10*(lens.z-cfg.zmin)/(cfg.zmax-cfg.zmin));
            ++m.nz[offset + std::clamp(j, 0, 9)];
        }
    };
    count(lenses, m.parent_real, 2);
    count(random, m.parent_random, 12);
    double distance = 0;
    for (int j = 0; j < 10; ++j)
        distance += std::abs(m.nz[2+j]/lenses.size() - m.nz[12+j]/random.size());
    std::cout << "Parent centers real/random: " << lenses.size() << "/" << random.size()
              << ", redshift histogram total variation=" << 0.5*distance << std::endl;
}

namespace {
void write_lens_bins(std::ostream &out, const Measurement &m, const std::vector<LensBin> &stats) {
    out << "# bin r_low r_high r_eff n_lens n_pair mean_halo_mass mean_log10_halo_mass mean_stellar_mass"
           " mean_z std_z pair_mean_halo_mass pair_mean_log10_halo_mass pair_mean_stellar_mass"
           " pair_mean_z pair_std_z mean_cos2phi mean_sin2phi active_reg neff\n"
        << "# Real lenses. Comoving Mpc/h, linear masses in Msun/h, log10 of catalog halo mass in Msun/h.\n"
        << "# Unprefixed mass/z statistics count each contributing lens once. Angular moments use pairs.\n"
        << "# active_reg and neff use all measured pair counts before any PDF or fit-bin rejection.\n";
    const auto nan = std::numeric_limits<long double>::quiet_NaN();
    for (std::size_t i = 0; i < m.bins.size(); ++i) {
        const auto &bin = m.bins[i];
        const auto &data = stats[i];
        out << i+1 << ' ' << bin.low << ' ' << bin.high << ' ' << bin.effective
            << ' ' << data.count << ' ' << bin.count;
        const auto moments = [&](const LensMoments &v, std::int64_t n) {
            const auto mean = [&](int index) { return n ? v.sum[index]/n : nan; };
            const auto z = mean(LensMoments::z);
            const auto variance = mean(LensMoments::z2) - z*z;
            const auto stellar = m.metadata.center == bcg::Center::bcg ? mean(LensMoments::stellar) : nan;
            out << ' ' << mean(LensMoments::halo) << ' ' << mean(LensMoments::log_halo)
                << ' ' << stellar << ' ' << z << ' ' << (n ? std::sqrt(std::max(0.L, variance)) : nan);
        };
        moments(data.unique, data.count);
        moments(data.pairs, bin.count);
        for (int index : {LensMoments::cos2, LensMoments::sin2})
            out << ' ' << (bin.count ? data.pairs.sum[index]/bin.count : nan);
        int active = 0;
        long double squares = 0;
        for (const auto n : bin.removed_pairs) {
            active += n > 0;
            squares += static_cast<long double>(n)*n;
        }
        const auto kish = squares ? static_cast<long double>(bin.count)*bin.count/squares : 0;
        out << ' ' << active << ' ' << kish << '\n';
    }
}

void write_region_sizes(std::ostream &out, const Measurement &m, const LensStack &stack) {
    const auto &centers = stack.region_centers;
    const auto &cosmo = m.metadata.cosmology;
    const bcg::Cosmology distances(cosmo.omega_m, cosmo.h);
    out << "# region center_ra_deg center_dec_deg n_lens mean_z rms_radius_deg max_radius_deg"
           " nearest_region nearest_center_deg theta_rmax_deg rmax_over_spacing\n"
        << "# Radii measure lens offsets from each spherical k-means center. No footprint-area estimate.\n"
        << "# Nearest-center spacing is a proxy for cell width. theta_rmax uses each region's mean z."
        << " Measurement Rmax (comoving Mpc/h)=" << m.bins.back().high << '\n';
    for (std::size_t r = 0; r < centers.size(); ++r) {
        const auto &c = centers[r];
        const auto &info = stack.region_sizes[r];
        double ra = std::atan2(c[1], c[0])/bcg::deg;
        if (ra < 0) ra += 360;
        const double dec = std::atan2(c[2], std::hypot(c[0], c[1]))/bcg::deg;
        std::size_t nearest = r == 0 ? 1 : 0;
        for (std::size_t j = 0; j < centers.size(); ++j)
            if (j != r && dot(c, centers[j]) > dot(c, centers[nearest])) nearest = j;
        const double spacing = separation_deg(c, centers[nearest]);
        const double theta = m.bins.back().high / distances.chi(info.redshift) / bcg::deg;
        out << r+1 << ' ' << ra << ' ' << dec << ' ' << m.groups_per_region[r] << ' ' << info.redshift
            << ' ' << info.rms_deg << ' ' << info.max_deg << ' ' << nearest+1 << ' ' << spacing
            << ' ' << theta << ' ' << (spacing > 0 ? theta/spacing : std::numeric_limits<double>::quiet_NaN()) << '\n';
    }
}
} // namespace

void write_measurement_diagnostics(const Config &cfg, const Measurement &m, const LensStack &stack,
                                   const std::vector<LensBin> &stats) {
    const auto publish = [](const std::string &path, auto write) {
        bcg::archive::publish(path, [&](const auto &temporary) {
            std::ofstream out(temporary);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << std::setprecision(std::numeric_limits<double>::max_digits10);
            write(out);
            out.close();
        });
        std::cout << "Saved measurement diagnostics: " << path << std::endl;
    };
    publish(cfg.lens_bins_output, [&](auto &out) { write_lens_bins(out, m, stats); });
    publish(cfg.jackknife_regions_output, [&](auto &out) { write_region_sizes(out, m, stack); });
}
} // namespace bcg_esd
