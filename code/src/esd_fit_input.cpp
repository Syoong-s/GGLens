#include "bcg_esd.hpp"
#include "selfcalibration.hpp"
#include <iostream>
#include <numeric>

namespace bcg_esd {
namespace {
using bcg::fs::path;

void expect_end(std::istream &in) {
    in >> std::ws;
    if (!in.eof() || in.bad()) throw std::runtime_error("Unexpected data after the last field");
}

void validate_bins(const std::vector<int> &bins, int radial_bins) {
    int previous = -1;
    for (const int bin : bins) {
        if (bin <= previous || bin >= radial_bins)
            throw std::runtime_error("Fit bins must be distinct, ordered indices within the measurement");
        previous = bin;
    }
}

// Saved tables use nan for unavailable values. Formatted double extraction does not read it.
double table_number(std::istream &in) {
    std::string token;
    if (!(in >> token)) throw std::runtime_error("Incomplete table row");
    char *end = nullptr;
    const double value = std::strtod(token.c_str(), &end);
    if (end != token.c_str() + token.size()) throw std::runtime_error("Invalid table value: " + token);
    return value;
}

// Report every unusable response before building a fit. A measurement snapshot
// stores coefficients, not the original G/D/beta records: changing a fit option
// cannot reconstruct coefficients that were never measured reliably.
void require_reduced_shear_responses(const Measurement &measurement, const std::vector<int> &fit_bins) {
    std::ostringstream details;
    std::size_t unavailable = 0, missing = 0;
    for (const int i : fit_bins) {
        const auto &bin = measurement.bins[i];
        const auto &response = bin.reduced_shear;
        if (response.status == bcg::ReducedShearStatus::valid) continue;
        ++unavailable;
        missing += response.status == bcg::ReducedShearStatus::missing;
        details << "\n  bin " << i+1 << ": R_eff=" << bin.effective
                << ", pairs=" << bin.count
                << ", status=" << bcg::reduced_shear_status_name(response.status)
                << ", pilot=" << response.pilot_count;
        if (std::isfinite(response.information) && std::isfinite(response.noise_information)
                && response.noise_information > 0)
            details << ", H/V=" << response.information/response.noise_information;
    }
    if (!unavailable) return;
    std::ostringstream message;
    message << "Reduced-shear responses are unavailable in " << unavailable << "/" << fit_bins.size()
            << " fitted radial bins:" << details.str()
            << "\nThe saved measurement contains response summaries, not the pair records needed to recompute them.";
    if (missing)
        message << "\nMissing responses: rerun stage=measure with measurement.reduced-shear-response=true using the current executable.";
    if (unavailable > missing)
        message << "\nResponse estimation was attempted but did not pass its checks."
                << " Enabling reduced-shear-response again or rerunning only stage=fit cannot repair these entries."
                << " Remeasure with measurement.reduced-shear-diagnostics=true to retain pair samples for investigation;"
                << " insufficient statistical information may require wider radial bins or a larger sample.";
    message << "\nThe corrected fit requires usable responses for its fitted bins;"
            << " finite coefficients with weak/unstable status are not validated calibrations."
            << " An explicitly requested historical, uncorrected diagnostic fit uses fit.reduced-shear-order=0.";
    throw std::runtime_error(message.str());
}

// ==========================================
// Function: from_measurement
// Method: Subtract matched or fixed random estimates before forming the covariance.
// ==========================================
FitInput from_measurement(Measurement &measurement, const path &source, JackknifeWeight weight,
                          int max_failed, bool diagonal_only) {
    measurement.weight = weight;
    auto &bins = measurement.bins;
    for (std::size_t i = 0; i < measurement.random_bins.size(); ++i) {
        const auto &random = measurement.random_bins[i];
        auto &real = bins[i];
        real.measured -= random.measured;
        real.cross -= random.cross;
        for (std::size_t r = 0; r < real.tangential_replicas.size(); ++r) {
            real.tangential_replicas[r] -= measurement.random_jackknife ? random.tangential_replicas[r] : random.measured;
            real.cross_replicas[r] -= measurement.random_jackknife ? random.cross_replicas[r] : random.cross;
        }
    }
    const auto covariance = jackknife_covariance(bins, measurement.metadata.sample.regions, weight,
                                                  max_failed, diagonal_only);
    FitInput input;
    input.metadata = measurement.metadata;
    input.bins = covariance.fit_bins;
    input.hartlap_regions = covariance.min_valid_regions;
    std::ostringstream failed;
    for (const int i : input.bins) {
        input.radius.push_back(bins[i].effective);
        input.measured.push_back(bins[i].measured);
        for (const int j : input.bins)
            input.covariance.push_back(covariance.matrix[i * bins.size() + j]);
        const auto &regions = covariance.failed_regions[i];
        if (!regions.empty()) {
            if (failed.tellp() > 0) failed << "; ";
            failed << "bin " << i+1 << " (" << regions.size() << " failed, regions " << regions.front()+1;
            for (std::size_t j = 1; j < regions.size(); ++j) failed << ',' << regions[j]+1;
            failed << ')';
        }
    }
    input.weight = weight;
    input.jackknife_max_failed = max_failed;
    input.jackknife_failed_summary = failed.str();
    input.measurement_id = measurement.id;
    input.measurement_path = source.string();
    return input;
}

// ==========================================
// Function: report_pair_neff
// Method: Compute the Kish effective count from each fitted bin's valid pair weights.
// ==========================================
double report_pair_neff(const FitInput &input, const std::vector<Result> &bins) {
    std::vector<double> effective_regions;
    for (const int i : input.bins) {
        const auto &bin = bins[i];
        double total = 0, squares = 0;
        for (std::size_t r = 0; r < bin.removed_pairs.size(); ++r) {
            if (!std::isfinite(bin.tangential_replicas[r])) continue;
            const double pairs = bin.removed_pairs[r];
            total += pairs;
            squares += pairs * pairs;
        }
        effective_regions.push_back(total * total / squares);
    }
    std::sort(effective_regions.begin(), effective_regions.end());
    const double minimum = effective_regions.front();
    const auto n = effective_regions.size();
    const double median = (effective_regions[(n-1)/2] + effective_regions[n/2]) / 2.0;
    const double required = n + 2.0;
    std::cout << "Pair-weighted Jackknife Kish N_eff (min/median)=" << minimum << '/' << median
              << ", reference Hartlap factor=";
    if (minimum > required) std::cout << (minimum - required) / (minimum - 1.0);
    else std::cout << "unavailable (min N_eff <= fitted bins + 2)";
    std::cout << std::endl;
    if (minimum < 0.7 * input.hartlap_regions)
        std::cout << "Warning: min Kish N_eff is below 70% of valid Jackknife regions. "
                     "Consider increasing measurement.n-jack." << std::endl;
    return minimum;
}

void protect_measurement_file(const path &source, const Config &cfg) {
    const auto protected_path = bcg::fs::weakly_canonical(source);
    for (const auto &destination : {cfg.output, cfg.fit_plot, cfg.posterior_plot}) {
        if (bcg::fs::weakly_canonical(bcg::fs::absolute(destination)) == protected_path)
            throw std::runtime_error("Pull output overlaps a measurement input: " + destination);
    }
}

std::array<std::vector<FdCalibrationPoint>, 2> read_fd_points(std::istream &in, const Measurement &measurement) {
    std::string line;
    if (!std::getline(in, line) || bcg::trim(line) != fd_points_header)
        throw std::runtime_error("Invalid FD point table header");
    const auto source_count = "# all_R_sources=" + std::to_string(measurement.calibration_sources);
    bool matched_count = false;
    std::array<std::vector<FdCalibrationPoint>, 2> components;
    while (std::getline(in, line)) {
        line = bcg::trim(line);
        if (line.empty()) continue;
        if (line.front() == '#') {
            matched_count |= line == source_count;
            continue;
        }
        std::istringstream row(line);
        int component = 0, bin = 0;
        if (!(row >> component >> bin) || component < 1 || component > 2 || bin < 1 || bin > measurement.fd_bins)
            throw std::runtime_error("Invalid FD component or bin number");
        auto &points = components[component - 1];
        const double low = table_number(row), high = table_number(row);
        FdCalibrationPoint point;
        point.field = table_number(row);
        point.value = table_number(row);
        point.sigma = table_number(row);
        if (!(row >> point.count >> point.status) || point.count < 0 || point.count > measurement.calibration_sources ||
            point.status < 0 || point.status > 2 || static_cast<std::size_t>(bin) != points.size() + 1 ||
            !(low >= -measurement.fd_limit && high <= measurement.fd_limit && low < high))
            throw std::runtime_error("Invalid FD point row");
        if (point.status == 0 && !(point.count > 0 && std::isfinite(point.field) &&
                std::isfinite(point.value) && std::isfinite(point.sigma) && point.sigma > 0))
            throw std::runtime_error("Invalid FD shear estimate or uncertainty");
        expect_end(row);
        points.push_back(point);
    }
    const auto count = static_cast<std::size_t>(measurement.fd_bins);
    if (!in.eof() || in.bad() || !matched_count || components[0].size() != count || components[1].size() != count)
        throw std::runtime_error("FD point table does not match the measurement source or bin counts");
    return components;
}

FdPlot load_fd_plot(const path &snapshot, const Measurement &measurement, const Config &cfg) {
    if (!measurement.fd_bins) return {};
    const std::string suffix = "_measurement";
    auto prefix = snapshot.stem().string();
    if (prefix.size() > suffix.size() && prefix.compare(prefix.size() - suffix.size(), suffix.size(), suffix) == 0)
        prefix.resize(prefix.size() - suffix.size());
    const auto source = snapshot.parent_path() / (prefix + "_fd_points.dat");
    if (!bcg::fs::is_regular_file(source)) {
        std::cout << "FD plot unavailable: missing point table " << source.string() << std::endl;
        return {};
    }
    protect_measurement_file(source, cfg);

    FdPlot result;
    result.calibration = measurement.calibration;
    result.limit = measurement.fd_limit;
    const auto &cal = result.calibration;
    try {
        std::ifstream in(source);
        if (!in) throw std::runtime_error("Cannot open FD point table");
        const auto points = read_fd_points(in, measurement);
        const std::array<double, 2> m{cal.m1, cal.m2}, c{cal.c1, cal.c2};
        for (std::size_t i = 0; i < points.size(); ++i) {
            // Check the companion table against the calibration used for this measurement.
            const auto fit = fit_selfcal_line(points[i]);
            if (std::abs(fit.m - m[i]) > 1e-10 * std::max(1.0, std::abs(m[i])) ||
                std::abs(fit.c - c[i]) > 1e-10 * std::max(result.limit, std::abs(c[i])))
                throw std::runtime_error("FD points do not reproduce the saved calibration");
            for (const auto &p : points[i])
                if (p.status == 0) result.points[i].insert(result.points[i].end(), {p.field, p.value, p.sigma});
        }
    } catch (const std::runtime_error &error) {
        std::cerr << "FD plot unavailable for " << source.string() << ": " << error.what() << std::endl;
        return {};
    }

    result.output = cfg.fd_plot;
    const auto destination = bcg::fs::weakly_canonical(bcg::fs::absolute(result.output));
    for (const auto &reserved : {cfg.output, cfg.fit_plot, cfg.posterior_plot, cfg.fit_archive,
                                 cfg.measurement_output, snapshot.string(), source.string()}) {
        if (bcg::fs::weakly_canonical(bcg::fs::absolute(reserved)) == destination)
            throw std::runtime_error("FD plot output must have a distinct path: " + result.output);
    }
    return result;
}
} // namespace

// ==========================================
// Function: load_fit_input
// Method: Read saved measurements and build the covariance and response diagnostics for fitting.
// ==========================================
FitInput load_fit_input(const Config &cfg) {
    const auto &requested = cfg.stage == Stage::fit && !cfg.fit_input_path.empty()
        ? cfg.fit_input_path : cfg.measurement_output;
    const auto source = bcg::fs::weakly_canonical(bcg::fs::absolute(requested));
    std::cout << "Reading ESD fit input: " << source.string() << std::endl;
    auto measurement = read_measurement(source);
    const auto weight = cfg.jackknife_weight.value_or(measurement.weight);
    std::cout << "Jackknife covariance weighting: " << weight_name(weight)
              << ", max failed replicas per bin=" << cfg.jackknife_max_failed << std::endl;
    auto input = from_measurement(measurement, source, weight, cfg.jackknife_max_failed, false);
    if (!input.jackknife_failed_summary.empty())
        std::cout << "Tolerated Jackknife failures: " << input.jackknife_failed_summary << std::endl;
    input.hartlap_correction = cfg.hartlap_correction;
    if (input.hartlap_correction && weight == JackknifeWeight::pair && !input.bins.empty())
        input.pair_min_neff = report_pair_neff(input, measurement.bins);
    input.reduced_shear_order = cfg.reduced_shear_order;
    input.reduced_shear_max_kappa = cfg.reduced_shear_max_kappa;
    input.reduced_shear_max_tail = cfg.reduced_shear_max_tail;
    if (input.reduced_shear_order) {
        require_reduced_shear_responses(measurement, input.bins);
        for (int i : input.bins) {
            const auto &bin = measurement.bins[i];
            const auto &r = bin.reduced_shear;
            input.reduced_shear_response.insert(input.reduced_shear_response.end(), {r.beta1, r.beta2, r.beta_max});
            const auto first = jackknife_contributions(r.beta1, r.beta1_replicas, bin, weight,
                                                       cfg.jackknife_max_failed).values;
            const auto second = jackknife_contributions(r.beta2, r.beta2_replicas, bin, weight,
                                                        cfg.jackknife_max_failed).values;
            const auto nan = std::numeric_limits<double>::quiet_NaN();
            if (first.empty() || second.empty()) {
                input.reduced_shear_noise.insert(input.reduced_shear_noise.end(), {nan, nan, nan});
            } else {
                input.reduced_shear_noise.insert(input.reduced_shear_noise.end(), {
                    std::inner_product(first.begin(), first.end(), first.begin(), 0.0),
                    std::inner_product(first.begin(), first.end(), second.begin(), 0.0),
                    std::inner_product(second.begin(), second.end(), second.begin(), 0.0)});
            }
        }
        std::cout << "Reduced shear: convergence order " << input.reduced_shear_order
                  << ", centered-reference |kappa| < " << input.reduced_shear_max_kappa
                  << ", high-kappa offset tail bound < " << input.reduced_shear_max_tail << std::endl;
    } else {
        std::cout << "Reduced shear: OFF (historical uncorrected model)" << std::endl;
    }
    return input;
}

// ==========================================
// Function: load_pull_input
// Method: Restore the fit's selection and diagonal errors for export.
// ==========================================
PullInput load_pull_input(const Config &cfg, const std::string &saved_measurement, std::uint64_t measurement_id,
                          JackknifeWeight weight, int max_failed) {
    const auto &requested = cfg.stage == Stage::pull && !cfg.fit_input_path.empty()
        ? cfg.fit_input_path : saved_measurement;
    const auto source = bcg::fs::weakly_canonical(bcg::fs::absolute(requested));
    std::cout << "Reading ESD measurement for pull: " << source.string() << std::endl;
    protect_measurement_file(source, cfg);
    auto measurement = read_measurement(source);
    if (measurement.id != measurement_id)
        throw std::runtime_error("Fit was made from a different measurement snapshot");
    auto fit = from_measurement(measurement, source, weight, max_failed, true);
    validate_fit_input(fit, true);
    if (cfg.stage == Stage::pull) print_measurement_summary(measurement);
    return {std::move(fit), format_esd_table(measurement, source.filename().string()),
            load_fd_plot(source, measurement, cfg)};
}

void validate_fit_input(const FitInput &input, bool diagonal_only) {
    const auto &[center, cosmology, sample, radial_bins] = input.metadata;
    validate_cosmology(cosmology);
    if (sample.regions < 2 || sample.n_lenses < sample.regions ||
        !(std::isfinite(sample.redshift) && sample.redshift > 0) || !std::isfinite(sample.stellar_mass) ||
        (center == bcg::Center::bcg ? sample.stellar_mass <= 0 : sample.stellar_mass != 0))
        throw std::runtime_error("Invalid lens sample in ESD fit input");
    const auto n = input.bins.size();
    if (radial_bins < 1 || radial_bins > max_radial_bins || n > static_cast<std::size_t>(radial_bins) ||
        input.radius.size() != n || input.measured.size() != n || input.covariance.size() != n * n)
        throw std::runtime_error("Invalid dimensions in ESD fit input");
    validate_bins(input.bins, radial_bins);
    if (input.reduced_shear_order && (input.reduced_shear_response.size() != 3*n ||
            input.reduced_shear_noise.size() != 3*n))
        throw std::runtime_error("Invalid reduced-shear fit input dimensions");
    for (std::size_t i = 0; i < n; ++i) {
        if (!(input.radius[i] > 0 && std::isfinite(input.radius[i]) && std::isfinite(input.measured[i])))
            throw std::runtime_error("Invalid fitted radius or ESD in measurement");
        for (std::size_t j = diagonal_only ? i : 0; j <= i; ++j) {
            const double value = input.covariance[i * n + j];
            if (!std::isfinite(value) || value != input.covariance[j * n + i])
                throw std::runtime_error("Fitted ESD covariance must be finite and symmetric");
        }
    }
}
} // namespace bcg_esd
