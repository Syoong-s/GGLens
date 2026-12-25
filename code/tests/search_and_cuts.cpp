#include "bcg_esd.hpp"
#include "bcg_pdf_sym.hpp"
#include <iostream>
#include <string_view>

namespace {
// ==========================================
// Function: check_search_interval
// Method: Verify the half-width and the invalid interval cases directly.
// ==========================================
void check_search_interval() {
    for (const double scale : {5.0, 10.0, 20.0}) {
        const auto interval = bcg::pdf_search_interval(3, 16, 4, scale);
        if (!interval.valid || interval.lo != 3 - 2 * scale || interval.hi != 3 + 2 * scale)
            throw std::runtime_error("Unexpected PDF search interval");
    }
    const double inf = std::numeric_limits<double>::infinity();
    for (const double scale : {0.0, -1.0, inf, std::numeric_limits<double>::quiet_NaN()})
        if (bcg::pdf_search_interval(3, 16, 4, scale).valid)
            throw std::runtime_error("Invalid search scale accepted");
    if (bcg::pdf_search_interval(inf, 16, 4, 10).valid ||
        bcg::pdf_search_interval(3, 0, 4, 10).valid ||
        bcg::pdf_search_interval(3, 16, 0, 10).valid ||
        bcg::pdf_search_interval(3, 16, 4, 1e-30).valid ||
        bcg::pdf_search_interval(3, 1, 1, std::numeric_limits<double>::max()).valid)
        throw std::runtime_error("Invalid or unrepresentable seed accepted");
}

// ==========================================
// Function: count_sources
// Method: Observe row delivery and, for the malformed fixture, the first read error.
// ==========================================
std::array<int, 2> count_sources(const std::vector<std::string> &paths, const bcg_esd::Config &cfg) {
    const auto layout = bcg::read_shear_layout(paths.front(), cfg.shear_columns, cfg.cuts,
                                               cfg.uses_pair_redshift_error(), MPI_COMM_WORLD);
    std::array<int, 2> totals{};
    try {
        bcg::for_each_local_source(paths, cfg.cuts, layout, MPI_COMM_WORLD,
            [&](const bcg::Source &, const bcg::BarDatum &) { ++totals[0]; });
    } catch (const std::runtime_error &error) {
        if (std::string_view(error.what()).find("Invalid numeric shear value") != 0) throw;
        ++totals[1];
    }
    MPI_Allreduce(MPI_IN_PLACE, totals.data(), totals.size(), MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    return totals;
}
} // namespace

// ==========================================
// Function: main
// Method: Load settings through the production parser and exercise the real source reader.
// ==========================================
int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    try {
        if (argc < 3) throw std::runtime_error("Expected INI path, stage, and optional shear catalogs");
        check_search_interval();
        const auto cfg = bcg_esd::load_config(argv[1], MPI_COMM_WORLD, argv[2]);
        const auto &c = cfg.cuts;
        if (rank == 0) {
            std::cout << "defaults " << (cfg.group_entry == bcg::GroupEntry::file)
                      << ' ' << cfg.group_file << ' ' << cfg.output_dir << ' ' << cfg.group_file_columns.text.header
                      << ' ' << cfg.mmin << ' ' << cfg.mmax << ' ' << cfg.rmin << ' ' << cfg.rmax << ' ' << cfg.n_r_bins
                      << ' ' << cfg.pdf_sparse_max_pairs << ' ' << cfg.reduced_shear_response
                      << ' ' << cfg.offset_truncated << ' ' << cfg.rsig_prior << ' ' << cfg.prior_max[3]
                      << ' ' << cfg.cross_null_test << ' ' << cfg.reduced_shear_order << ' ' << cfg.fit_walkers
                      << ' ' << cfg.fit_steps << ' ' << cfg.fit_burn << ' ' << cfg.fit_ensembles << '\n';
            std::cout << "scales " << cfg.pdf_search_scale << ' ' << cfg.selfcal_search_scale
                      << "\nfd " << c.gf_lim << ' ' << cfg.fd_limit() << "\ncuts";
            for (const double value : {c.max_dup, c.star_bar_mltp, c.expo_bar_mltp})
                std::cout << ' ' << value;
            std::cout << "\nrules " << c.expressions.size();
            std::cout << "\nccds";
            for (int id : c.excluded_ccds) std::cout << ' ' << id;
            std::cout << '\n';
        }
        if (argc > 3) {
            const auto [rows, read_errors] = count_sources(std::vector<std::string>(argv + 3, argv + argc), cfg);
            if (rank == 0) std::cout << "rows " << rows << ' ' << read_errors << '\n';
        }
        MPI_Finalize();
    } catch (const std::exception &error) {
        std::cerr << "Rank " << rank << " error: " << error.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
