#pragma once
#include "bcg_catalog.hpp"
#include "bcg_photoz.hpp"
#include "esd_defaults.hpp"
#include "bcg_jackknife.hpp"
#include "bcg_reduced_shear.hpp"
#include <map>

namespace bcg_esd {
enum class JackknifeWeight : std::uint32_t { pair, equal };
inline const char *weight_name(JackknifeWeight w) {
    return w == JackknifeWeight::pair ? "pair" : "equal";
}
enum class Stage { all, measure, fit, pull, diagnose };
inline constexpr int max_radial_bins = 256;

struct CosmologyParameters {
    double omega_m = defaults::omega_m, h = defaults::h, sigma8 = defaults::sigma8;
    double omega_b_h2 = defaults::omega_b_h2, spectral_index = defaults::spectral_index;
    double neutrino_mass = defaults::neutrino_mass;
};

// ==========================================
// Structure: FdLineFit
// Method: Describe the absolute-sigma weighted g=(1+m)*gf+c line.
// ==========================================
struct FdLineFit {
    double m = 0, c = 0, sigma_m = 0, sigma_c = 0, covariance = 0, chi2 = 0;
    int count = 0;
};

struct FitRange {
    std::optional<double> low, high;
};

struct RandomCatalog {
    bool enabled = false;
    bool jackknife = true;
    std::string path;
    int ra = 1, dec = 2, zp = 3;
};

// ==========================================
// Structure: Config
// Method: Start from compiled defaults and retain the runtime overrides and effective calibration.
// ==========================================
struct Config {
    Stage stage = Stage::all;
    bcg::GroupEntry group_entry = defaults::group_entry;
    std::string group_list = defaults::group_list, group_file = defaults::group_file, shear_list = defaults::shear_list;
    std::string output = defaults::output, output_dir = defaults::output_dir, cache = defaults::cache;
    std::string scratch_dir = defaults::scratch_dir;
    bcg::Center center = defaults::center;
    double zmin = defaults::zmin, zmax = defaults::zmax;
    double mmin = defaults::mmin, mmax = defaults::mmax;
    double rmin = defaults::rmin, rmax = defaults::rmax, dzmin = defaults::dzmin;
    double dz_err_k = defaults::dz_err_k;
    CosmologyParameters cosmology;
    int n_r_bins = defaults::n_r_bins, n_jack = defaults::n_jack, pdf_bins = defaults::pdf_bins;
    double pdf_search_scale = defaults::pdf_search_scale;
    int pdf_sparse_max_pairs = defaults::pdf_sparse_max_pairs;
    int pdf_sparse_bins = defaults::pdf_sparse_bins;
    int pdf_min_pairs = defaults::pdf_min_pairs, pdf_min_sources = defaults::pdf_min_sources;
    double mean_snrf_scale = defaults::mean_snrf_scale, pdf_rise = defaults::pdf_rise;
    double pdf_sparse_rise = defaults::pdf_sparse_rise;
    std::optional<JackknifeWeight> jackknife_weight;
    int jackknife_max_failed = defaults::jackknife_max_failed;
    int memory_mib = defaults::memory_mib;
    bool fd_corrected = defaults::fd_corrected, self_calibrate = defaults::self_calibrate;
    bool reduced_shear_response = defaults::reduced_shear_response;
    bool reduced_shear_diagnostics = false; // Save bounded pair samples for failed responses.
    std::string selfcal_weight = "row";
    int selfcal_fd_bins = defaults::selfcal_fd_bins, selfcal_pdf_bins = defaults::selfcal_pdf_bins;
    int selfcal_min_count = defaults::selfcal_min_count;
    double selfcal_search_scale = defaults::selfcal_search_scale;
    int fit_walkers = defaults::fit_walkers, fit_steps = defaults::fit_steps, fit_burn = defaults::fit_burn;
    int fit_ensembles = defaults::fit_ensembles, fit_seed = defaults::fit_seed;
    int fit_profile_draws = defaults::fit_profile_draws;
    bool hartlap_correction = defaults::hartlap_correction;
    FitRange fit_range;
    std::array<double, 5> prior_min = defaults::prior_min, prior_max = defaults::prior_max;
    std::string rsig_prior = defaults::rsig_prior;
    bool offset_truncated = defaults::offset_truncated;
    double offset_cutoff_sigma = defaults::offset_cutoff_sigma;
    std::string hartlap_count = "regions", random_covariance = "separate";
    std::string boost_mode = "off", boost_response_file;
    std::string concentration_prior = "off", halo_bias_prior = "off", halofit_version = "original";
    bool cross_null_test = defaults::cross_null_test;
    std::string concentration_json, bias_json, boost_json;
    int reduced_shear_order = defaults::reduced_shear_order; // 0: shear model, 1/2: convergence expansion.
    double reduced_shear_max_kappa = 0.2; // Explicit centered-reference weak-domain prior.
    double reduced_shear_max_tail = 0.001; // Offset-prior probability bound for kappa > 0.5.
    std::string fit_python_path = defaults::fit_python_path;
    std::string fit_input_path, measurement_output, fit_archive;
    std::string fd_points_output, group_info_output, lens_bins_output, jackknife_regions_output;
    std::string fit_plot = defaults::fit_plot, plot_title = defaults::plot_title;
    std::string posterior_plot, fd_plot;
    bcg::LensColumns lens_columns = defaults::lens_columns;
    bcg::GroupFileColumns group_file_columns{{bcg::CatalogDelimiter::whitespace, defaults::group_file_header},
        bcg::MassFormat::log10, {}, bcg::StellarMassUnit::h2_msun, {}, {}};
    RandomCatalog random_catalog;
    PhotozConfig photoz;
    bcg::ShearColumns shear_columns; // int-* and ext-* mappings in the combined catalog.
    bcg::Cuts cuts;
    bcg::ShearCalibration calibration = defaults::calibration;
    std::int64_t self_calibration_sources = 0;
    // ==========================================
    // Function: fd_limit
    // Method: Keep the self-calibration grid defined when the catalog FD cut is disabled.
    // ==========================================
    double fd_limit() const {
        return bcg::cut_enabled(cuts.gf_lim) ? cuts.gf_lim : defaults::selfcal_fd_limit;
    }
    bool uses_pair_redshift_error() const { return dz_err_k != 0.0 && dz_err_k != -9999.0; }
    bool sparse_pdf(std::int64_t pairs) const { return pairs > 0 && pairs <= pdf_sparse_max_pairs; }
    int pdf_boundaries(std::int64_t pairs) const { return sparse_pdf(pairs) ? pdf_sparse_bins : pdf_bins; }
    // ==========================================
    // Function: memory_bytes
    // Method: Convert the rank-local MiB budget to an unsigned byte count.
    // ==========================================
    std::size_t memory_bytes() const { return static_cast<std::size_t>(memory_mib) * 1024 * 1024; }
};
struct LensSummary {
    std::int64_t n_lenses = 0;
    int regions = 0;
    double stellar_mass = 0; // Mean in h^-1 M_sun.
    double redshift = 0;
};
struct MatchedGroupStats {
    std::int64_t count = 0;
    long double mean_halo_mass = 0, std_halo_mass = 0; // h^-1 M_sun.
};
struct RegionSize {
    double redshift = 0, rms_deg = 0, max_deg = 0;
};

struct LensStack {
    std::vector<RegionSize> region_sizes;
    std::vector<int> labels;
    std::vector<std::array<double, 3>> region_centers;
    LensSummary sample;
    MatchedGroupStats matched_groups;
    std::vector<int> groups_per_region;
    std::int64_t photometry_selected = -1;
};
struct Result {
    double low = 0, high = 0, effective = std::numeric_limits<double>::quiet_NaN();
    std::int64_t count = 0;
    double measured = std::numeric_limits<double>::quiet_NaN(), sigma = measured;
    double cross = measured, cross_sigma = measured;
    std::vector<double> tangential_replicas, cross_replicas;
    std::vector<std::int64_t> removed_pairs;
    std::array<std::vector<bcg::PdfStatus>, 2> pdf_status; // Full fit, then each sky deletion.
    bcg::ReducedShearResponse reduced_shear;
};
struct CountBoost {
    double full = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> replicas;
};
struct Coverage {
    int regions = 0, active = 0, random_active = 0, shared = 0;
    double kish = 0, random_kish = 0;
};
struct Covariance {
    std::vector<double> cross_matrix;
    std::array<std::vector<Coverage>, 2> coverage;
    std::vector<double> matrix; // Row-major in radial-bin order.
    std::vector<int> fit_bins;
    std::vector<std::vector<int>> failed_regions; // Zero-based tangential replica indices by radial bin.
};
struct JackknifeContributions {
    std::vector<double> values;
    std::vector<int> failed_regions;
};
struct FitInput {
    struct Metadata {
        bcg::Center center = defaults::center;
        CosmologyParameters cosmology;
        LensSummary sample;
        int radial_bins = 0;
    } metadata;
    FitRange fit_range;
    std::vector<int> bins; // Zero-based indices in the full measurement.
    std::vector<double> radius, measured, covariance; // Covariance in fitted-bin order.
    int reduced_shear_order = 0;
    double reduced_shear_max_kappa = 0.2;
    double reduced_shear_max_tail = 0.001;
    std::vector<double> reduced_shear_response; // Per fitted bin: L1, L2, beta_max.
    // Per fitted bin: Var(L1), Cov(L1,L2), Var(L2), conditional on full-fit edges/bandwidth.
    std::vector<double> reduced_shear_noise;
    std::vector<double> photoz_kernel;
    std::uint64_t measurement_id = 0;
    std::string measurement_path;
    JackknifeWeight weight = JackknifeWeight::equal;
    int jackknife_max_failed = defaults::jackknife_max_failed;
    std::string jackknife_failed_summary;
    bool hartlap_correction = defaults::hartlap_correction;
    double hartlap_regions = 0;
    std::array<double,3> count_minima{};
    std::array<int,3> limiting_bin{};
    std::vector<double> audit, cross_matrix, boost_replicas, signal_replicas, nz;
    std::vector<double> parent_counts, removed, pdf_status;
    std::string calibration_weight, random_mode;
    bool separate = false;
    double pixel_scale = 0;
    double hartlap_factor = 1.0;
    std::optional<double> pair_min_neff;
};
struct Measurement {
    PhotozResult photoz;
    FitInput::Metadata metadata;
    std::vector<Result> bins;
    std::vector<Result> random_bins;
    std::int64_t random_lenses = 0;
    // All eligible centers, including those with no accepted source, by common sky region.
    std::vector<int> parent_real, parent_random;
    std::vector<double> nz; // zmin, zmax, 10 real counts, 10 random counts
    double pixel_scale = 0;
    bool beta_weighted = false;
    bool random_jackknife = true;
    std::vector<int> groups_per_region;
    JackknifeWeight weight = JackknifeWeight::equal;
    bcg::ShearCalibration calibration;
    std::optional<std::array<FdLineFit, 2>> fd_fits;
    std::int64_t sources_after_cuts = 0, calibration_sources = -1, photometry_selected = -1;
    int requested_regions = 0, fd_bins = 0;
    double fd_limit = 0;
    bool fd_restored = false;
    std::uint64_t id = 0;
};
struct FdPlot {
    std::string output;
    std::array<FdLineFit, 2> fits;
    std::array<std::vector<double>, 2> points; // Mean FD, measured shear, and sigma for each valid bin.
    bcg::ShearCalibration calibration;
    double limit = 0;
};
struct PullInput {
    FitInput fit;
    std::string esd_table;
    FdPlot fd;
};
Stage parse_stage(const std::string &name);
Config load_config(const char *ini_path, MPI_Comm comm, const char *stage_override = nullptr);
void validate_cosmology(const CosmologyParameters &cosmology);
std::vector<bcg::Lens> load_lenses(const Config &cfg, MPI_Comm comm);
std::vector<bcg::Lens> load_random_lenses(const Config &cfg, MPI_Comm comm);
std::vector<double> radial_edges(const Config &cfg);

// A fixed-size accumulator per bin, independent of the number of matched pairs.
struct LensMoments {
    enum Index { halo, log_halo, stellar, z, z2, cos2, sin2, size };
    std::array<long double, size> sum{};
    void add(const bcg::Lens &lens, long double mass, std::int64_t count);
};
struct LensBin {
    std::int64_t count = 0;
    LensMoments unique, pairs;
};
// Retain source identities only while an annulus can still qualify for the mean.
// The main PDF spool and its 40-byte record layout stay unchanged.
class Annulus final : public bcg::PairStore {
    using Sky = std::array<double, 2>;
    struct MeanInput { Sky sky; double snrf, beta, de; };
    std::map<Sky, std::int64_t> multiplicity_;
    std::vector<MeanInput> inputs_;
    std::unique_ptr<bcg::BinaryWriter<MeanInput>> spill_;
    std::string spill_path_;
    bool pdf_only_ = false;
    void discard_inputs();
public:
    Annulus(const std::string &path, std::size_t read_bytes, std::size_t write_bytes,
            std::size_t lenses, std::shared_ptr<bcg::SourceMomentStore> sources)
        : PairStore(path, read_bytes, write_bytes, lenses, 1, false, std::move(sources)),
          spill_path_(path + ".mean") {}
    std::int64_t total = 0;
    bool use_mean = false;
    // Called immediately after append/append_link, in the same order as scan().
    void track(const bcg::Source &s, const bcg::LensGeometry &lens, const Config &cfg);
    void select(const Config &cfg, MPI_Comm comm);
    void measure_mean(Result &out, const LensStack &stack, const Config &cfg, MPI_Comm comm) const;
};
struct PairSpools {
    PhotozResult photoz;
    std::vector<std::unique_ptr<Annulus>> real, random;
    std::vector<LensBin> lens_bins;
    std::array<FdLineFit, 2> fd_fits{};
};
LensStack make_lens_stack(const std::vector<bcg::Lens> &lenses, PairSpools &spools,
                          const Config &cfg, MPI_Comm comm);
void write_measurement_diagnostics(const Config &, const Measurement &, const LensStack &,
                                   const std::vector<LensBin> &);
PairSpools build_pair_spools(
    const std::vector<bcg::Lens> &lenses, const std::vector<bcg::Lens> &random_lenses,
    const std::vector<std::string> &files,
    const bcg::ShearLayout &layout, Config &cfg,
    const bcg::ScratchSpace &scratch, std::int64_t &sources_after_cuts, MPI_Comm comm);
void record_parent_counts(Measurement &, const std::vector<bcg::Lens> &, const std::vector<bcg::Lens> &,
                          const LensStack &, const Config &);
LensStack make_random_stack(const std::vector<bcg::Lens> &random_lenses, const LensStack &real_stack);
Result measure_bin(Annulus &pairs, double low, double high, const LensStack &stack,
                   const Config &cfg, MPI_Comm comm, const std::string &response_diagnostic_path = {});
Covariance jackknife_covariance(std::vector<Result> &results, int regions, JackknifeWeight weight,
                                int max_failed, const std::vector<Result> &random, bool matched, bool separate,
                                const std::vector<CountBoost> *boost);
JackknifeContributions jackknife_contributions(double full, const std::vector<double> &replicas,
    const Result &bin, JackknifeWeight weight, int max_failed);
FitInput load_fit_input(const Config &cfg);
PullInput load_pull_input(const Config &cfg, const std::string &saved_measurement, std::uint64_t measurement_id,
                          JackknifeWeight weight, int max_failed, bool separate, const FitRange &range,
                          bool count_boost);
void validate_fit_input(const FitInput &input, bool diagonal_only = false);
Measurement read_measurement(const bcg::fs::path &path);
void write_measurement(const bcg::fs::path &path, const Measurement &measurement);
std::string format_esd_table(const Measurement &measurement, const std::string &source);
void print_measurement_summary(const Measurement &measurement);
} // namespace bcg_esd
