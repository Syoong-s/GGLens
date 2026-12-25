#include "bcg_esd.hpp"
#include "bcg_archive.hpp"
#include "esd_fit_backend.hpp"
#include <iostream>

namespace {
// A separate directory per measurement keeps old failed-bin samples from being
// mistaken for a later valid/disabled run with the same output prefix.
std::string begin_response_diagnostics(const bcg_esd::Config &cfg, MPI_Comm comm) {
    if (!cfg.reduced_shear_response || !cfg.reduced_shear_diagnostics) return {};
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<std::string> directories;
    if (!rank) {
        const auto snapshot = bcg::fs::absolute(cfg.measurement_output);
        bcg::fs::create_directories(snapshot.parent_path());
        auto directory = (snapshot.parent_path() /
            (snapshot.stem().string()+"_response_diagnostics.XXXXXX")).string();
        if (!mkdtemp(directory.data()))
            throw std::runtime_error("Cannot create reduced-shear diagnostic directory beside " + snapshot.string());
        bcg::archive::publish(bcg::fs::path(directory)/"run.txt", [&](const auto &temporary) {
            std::ofstream out(temporary);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out << "format=FQ_REDUCED_SHEAR_DIAGNOSTIC_RUN_V1\ncomplete=0\n";
            out.close();
        });
        std::cout << "Reduced-shear diagnostic directory: " << directory << std::endl;
        directories.push_back(std::move(directory));
    }
    bcg::broadcast_paths(directories, comm);
    return directories.front();
}

void finish_response_diagnostics(const std::string &directory, const bcg_esd::Config &cfg,
                                 const bcg_esd::Measurement &measurement) {
    if (directory.empty()) return;
    const bcg::fs::path destination(directory);
    // Serialize this run exactly once into its unique directory, then publish
    // the normal output from it. A concurrent writer to the normal output path
    // cannot substitute a different snapshot into this diagnostic directory.
    bcg_esd::write_measurement(destination/"measurement.bin",measurement);
    bcg::archive::publish(cfg.measurement_output, [&](const auto &temporary) {
        bcg::fs::copy_file(destination/"measurement.bin", temporary);
    });
    bcg::archive::publish(destination/"run.txt", [&](const auto &temporary) {
        std::ofstream out(temporary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "format=FQ_REDUCED_SHEAR_DIAGNOSTIC_RUN_V1\ncomplete=1\n"
            << "snapshot=measurement.bin\n"
            << "sample_limit=65536\n"
            << "bin\tpairs\tstatus\tsample_file\n";
        for (std::size_t i = 0; i < measurement.bins.size(); ++i) {
            const auto &bin = measurement.bins[i];
            const bool saved = bin.count > 0 && !bin.reduced_shear.analytic_mean &&
                               bin.reduced_shear.status != bcg::ReducedShearStatus::valid;
            out << i+1 << '\t' << bin.count << '\t'
                << bcg::reduced_shear_status_name(bin.reduced_shear.status) << '\t'
                << (saved ? "bin_"+std::to_string(i+1)+".tsv" : "-") << '\n';
        }
        out.close();
    });
    std::cout << "Completed reduced-shear diagnostic run: " << directory << std::endl;
}

// ==========================================
// Function: write_group_info
// Method: Publish the matched-group halo mass statistics as a single text record.
// ==========================================
void write_group_info(const bcg::fs::path &path, const bcg_esd::MatchedGroupStats &stats) {
    bcg::archive::publish(path, [&](const auto &temporary) {
        std::ofstream out(temporary);
        if (!out) throw std::runtime_error("Cannot write group information: " + path.string());
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "n_groups mean_halo_mass_msun_over_h std_halo_mass_msun_over_h\n"
            << stats.count << ' ' << std::setprecision(std::numeric_limits<long double>::max_digits10)
            << stats.mean_halo_mass << ' ' << stats.std_halo_mass << '\n';
        out.close();
    });
}

// ==========================================
// Function: measure
// Method: Measure the ESD and publish the snapshot and matched-group statistics.
// ==========================================
void measure(bcg_esd::Config &cfg, MPI_Comm comm) {
    int rank = 0, size = 1;
    MPI_Comm_rank(comm, &rank); MPI_Comm_size(comm, &size);
    if (!rank) {
        std::cout << "Lens center: " << bcg::center_name(cfg.center) << std::endl;
        if (cfg.self_calibrate) std::cout << "Self-calibration enabled: Cartesian all-R union, weight="
                                         << cfg.selfcal_weight << ", manual m/c will be overridden" << std::endl;
        else std::cout << "Shear calibration: " << cfg.calibration.description() << std::endl;
    }
    std::vector<std::string> files;
    if (!rank) files = bcg::read_shear_list(cfg.shear_list);
    bcg::broadcast_paths(files, comm);
    const auto layout = bcg::read_shear_layout(files.front(), cfg.shear_columns, cfg.cuts,
                                             cfg.uses_pair_redshift_error(), comm, cfg.photoz.enabled);
    if (!rank) std::cout << "First shear catalog columns: " << layout.columns.size() << '\n'
                         << "Restore catalog FD: " << cfg.fd_corrected << '\n'
                         << "Shear files: " << files.size() << ", ranks: " << size
                         << ", buffer budget per rank: " << cfg.memory_mib << " MiB\n"
                         << "Scratch root: " << cfg.scratch_dir << std::endl;
    const auto lenses = bcg_esd::load_lenses(cfg, comm);
    const auto random_lenses = bcg_esd::load_random_lenses(cfg, comm);
    bcg::ScratchSpace scratch(cfg.scratch_dir, comm);
    bcg_esd::Measurement measurement;
    auto spools = bcg_esd::build_pair_spools(lenses, random_lenses, files, layout, cfg, scratch,
                                            measurement.sources_after_cuts, comm);
    auto stack = bcg_esd::make_lens_stack(lenses, spools, cfg, comm);
    auto random_cfg = cfg;
    random_cfg.reduced_shear_response = false;
    measurement.random_lenses = random_lenses.size();
    measurement.beta_weighted = cfg.self_calibrate && cfg.selfcal_weight == "beta-sum";
    if (cfg.cuts.bar_enabled()) measurement.pixel_scale = cfg.cuts.pixel_scale;
    if (!rank && !random_lenses.empty())
        bcg_esd::record_parent_counts(measurement, lenses, random_lenses, stack, cfg);
    measurement.random_jackknife = cfg.random_catalog.jackknife;
    // An empty stack requests only the full estimate, without region labels.
    bcg_esd::LensStack random_stack;
    if (!random_lenses.empty()) {
        if (measurement.random_jackknife)
            random_stack = bcg_esd::make_random_stack(random_lenses, stack);
        if (!rank) std::cout << "Random jackknife: "
            << (measurement.random_jackknife ? "matched regions" : "fixed full random ESD") << std::endl;
    }
    const auto edges = bcg_esd::radial_edges(cfg);
    const auto response_diagnostic_directory = begin_response_diagnostics(cfg, comm);
    if (!rank) measurement.bins.reserve(cfg.n_r_bins);
    for (int i = 0; i < cfg.n_r_bins; ++i) {
        if (!rank) std::cout << "Measuring bin " << i + 1 << '/' << cfg.n_r_bins
                             << " R=[" << edges[i] << ',' << edges[i + 1] << ")" << std::endl;
        std::string response_diagnostic_path;
        if (!response_diagnostic_directory.empty())
            response_diagnostic_path = (bcg::fs::path(response_diagnostic_directory) /
                ("bin_"+std::to_string(i+1)+".tsv")).string();
        auto result = bcg_esd::measure_bin(*spools.real[i], edges[i], edges[i + 1], stack, cfg, comm,
                                          response_diagnostic_path);
        spools.real[i]->release(); spools.real[i].reset();
        if (!rank) {
            std::cout << "bin " << i + 1 << '/' << cfg.n_r_bins << " pairs=" << result.count
                      << " R_eff=" << result.effective << " ESD=" << result.measured << std::endl;
            measurement.bins.push_back(std::move(result));
        }
        if (!spools.random.empty()) {
            if (!rank) std::cout << "Measuring random bin " << i+1 << '/' << cfg.n_r_bins << std::endl;
            auto random = bcg_esd::measure_bin(*spools.random[i], edges[i], edges[i+1],
                                               random_stack, random_cfg, comm);
            spools.random[i]->release(); spools.random[i].reset();
            if (!rank) {
                std::cout << "Random bin " << i+1 << " pairs=" << random.count
                          << " ESD=" << random.measured << " cross=" << random.cross << std::endl;
                measurement.random_bins.push_back(std::move(random));
            }
        }
    }
    scratch.cleanup(comm);
    if (rank) return;
    measurement.metadata = {cfg.center, cfg.cosmology, stack.sample, cfg.n_r_bins};
    measurement.photoz = std::move(spools.photoz);
    measurement.groups_per_region = std::move(stack.groups_per_region);
    measurement.photometry_selected = stack.photometry_selected;
    measurement.requested_regions = cfg.n_jack;
    measurement.weight = cfg.jackknife_weight.value_or(bcg_esd::JackknifeWeight::equal);
    measurement.fd_restored = cfg.fd_corrected;
    measurement.calibration = cfg.calibration;
    if (cfg.self_calibrate) {
        measurement.calibration_sources = cfg.self_calibration_sources;
        measurement.fd_bins = cfg.selfcal_fd_bins;
        measurement.fd_limit = cfg.fd_limit();
        measurement.fd_fits = spools.fd_fits;
    }
    if (response_diagnostic_directory.empty())
        bcg_esd::write_measurement(cfg.measurement_output, measurement);
    else
        finish_response_diagnostics(response_diagnostic_directory,cfg,measurement);
    write_group_info(cfg.group_info_output, stack.matched_groups);
    bcg_esd::write_measurement_diagnostics(cfg, measurement, stack, spools.lens_bins);
    std::cout << "Saved ESD measurement: " << cfg.measurement_output << std::endl;
    std::cout << "Saved matched-group statistics: " << cfg.group_info_output << std::endl;
}

void run(bcg_esd::Config &cfg, MPI_Comm comm) {
    using bcg_esd::Stage;
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (cfg.stage == Stage::diagnose) {
        if (!rank) bcg_esd::FitBackend(cfg).diagnose(cfg, bcg_esd::load_fit_input(cfg));
        return;
    }
    if (cfg.stage == Stage::pull) {
        if (!rank) bcg_esd::FitBackend(cfg).pull(cfg);
        return;
    }
    if (cfg.stage == Stage::all || cfg.stage == Stage::measure) measure(cfg, comm);
    if (cfg.stage == Stage::measure) return;
    bcg_esd::FitInput input;
    if (!rank) input = bcg_esd::load_fit_input(cfg);
    auto backend = bcg_esd::fit_esd(std::move(input), cfg, comm);
    if (!rank && cfg.stage == Stage::all) backend->pull(cfg);
}
} // namespace

// ==========================================
// Function: main
// Method: Accept an INI path and optional stage override and abort all ranks on error.
// ==========================================
int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank = 0; MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    try {
        const std::string usage = std::string("Usage: ") + argv[0] + " [--stage all|measure|fit|diagnose|pull] [ini-path]";
        const char *ini_path = nullptr;
        const char *stage = nullptr;
        for (int i = 1; i < argc; ++i) {
            const std::string option(argv[i]);
            if (option == "--help" || option == "-h") {
                if (!rank) std::cout << usage << std::endl;
                MPI_Finalize();
                return 0;
            }
            if (option == "--stage" && !stage && i + 1 < argc) {
                stage = argv[++i];
            } else if (!ini_path && !option.empty() && option.front() != '-') {
                ini_path = argv[i];
            } else {
                throw std::runtime_error(usage);
            }
        }
        bcg_esd::Config cfg = bcg_esd::load_config(ini_path, MPI_COMM_WORLD, stage);
        run(cfg, MPI_COMM_WORLD);
        MPI_Finalize();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Rank " << rank << " error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
