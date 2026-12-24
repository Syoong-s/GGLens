// Extract DES sources using the measurement's column mappings and all of its
// pre-pair cuts. A single record per distinct adjacent photometric solution
// suffices here. The matching stage handles repeats across files and ranks.
#include "bcg_esd.hpp"
#include <iostream>

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        if (argc != 4) throw std::runtime_error("Usage: des_source_sample MEASURE.ini ALLOWED_CATALOG_DIR OUT_DIR");
        const auto out = bcg::fs::canonical(argv[3]);
        const auto root = bcg::fs::canonical(argv[2]);
        auto cfg = bcg_esd::load_config(argv[1], MPI_COMM_WORLD, "measure");
        if (cfg.cuts.bar_enabled())
            throw std::runtime_error("Stellar-bar selection requires a fitted bar. This extractor cannot reproduce it.");
        // Allow a pre-calibration measurement INI without a color selector.
        auto &color = cfg.shear_columns["ext-color"];
        if (color.name.empty() && !color.position && color.expression.empty())
            color.expression = "`bdf_mag_r` - `bdf_mag_i`";
        std::vector<std::string> files;
        std::vector<std::string> headers;
        if (!rank) {
            files = bcg::read_shear_list(cfg.shear_list);
            for (const auto &path : files)
                if (bcg::fs::path(path).parent_path() != root)
                    throw std::runtime_error("Unexpected catalog directory: " + path);
            std::ifstream first(files.front());
            headers.resize(1);
            if (!std::getline(first, headers.front())) throw std::runtime_error("Missing shear header");
            std::cout << "Catalogs: " << files.size() << ", ranks: " << size << std::endl;
        }
        bcg::broadcast_paths(files, MPI_COMM_WORLD);
        bcg::broadcast_paths(headers, MPI_COMM_WORLD);
        const auto layout = bcg::read_shear_layout(files.front(),cfg.shear_columns,cfg.cuts,true,MPI_COMM_WORLD,true);
        const auto name = out / ("des_" + std::to_string(rank) + ".bin");
        std::ofstream data;
        data.exceptions(std::ios::failbit | std::ios::badbit);
        data.open(name.string()+".part", std::ios::binary);
        using Record = std::array<double,6>;
        Record previous{};
        long long totals[4] = {}; // files, selected exposures, bad photometry, records
        for (std::size_t i = rank; i < files.size(); i += size) {
            std::ifstream check(files[i]);
            std::string line;
            if (!std::getline(check,line) || bcg::trim(line) != bcg::trim(headers.at(0)))
                throw std::runtime_error("Shear header mismatch: " + files[i]);
            if (!rank) std::cout << "Reading " << i+1 << "/" << files.size() << std::endl;
            ++totals[0];
            bcg::for_each_local_source({files[i]}, cfg.cuts, layout, MPI_COMM_SELF,
                [&](const bcg::Source &s, const bcg::BarDatum &) {
                    ++totals[1];
                    if (!(s.zp > 0 && s.zp <= 5 && s.zp_err >= 0 && s.mag_i > 0 &&
                          s.mag_i < 50 && s.mag_i+s.color > 0 && s.mag_i+s.color < 50)) {
                        ++totals[2];
                        return;
                    }
                    Record record{s.ra,s.dec,s.zp,s.zp_err,s.mag_i,s.color};
                    if (record == previous) return;
                    data.write(reinterpret_cast<const char *>(record.data()), sizeof(record));
                    previous = record;
                    ++totals[3];
                });
        }
        data.close();
        bcg::fs::rename(name.string()+".part",name);
        long long all[4] = {};
        MPI_Reduce(totals,all,4,MPI_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD);
        if (!rank) {
            if (all[0] != static_cast<long long>(files.size()) || !all[3])
                throw std::runtime_error("Incomplete DES extraction");
            std::ofstream summary;
            summary.exceptions(std::ios::failbit | std::ios::badbit);
            summary.open(out / "sample.txt");
            summary << size;
            for (auto n : all) summary << ' ' << n;
            summary << '\n';
            summary.close();
            std::cout << "Selected rows: " << all[1] << ", invalid photometry: " << all[2]
                      << ", records: " << all[3] << std::endl;
        }
    } catch (const std::exception &e) {
        std::cerr << "Rank " << rank << ": " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD,1);
    }
    MPI_Finalize();
}
