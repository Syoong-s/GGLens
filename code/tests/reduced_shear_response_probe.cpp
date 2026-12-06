#include "bcg_reduced_shear.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int ranks = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    if ((argc != 3 && argc != 4) || ranks != 1 || !bcg::fs::path(argv[2]).is_absolute()) {
        std::cerr << "Usage: response_probe INPUT ABSOLUTE_SCRATCH_DIRECTORY [DIAGNOSTIC_TSV] (one MPI rank)\n";
        MPI_Finalize(); return 2;
    }
    int code = 0;
    bcg::ScratchSpace scratch(argv[2], MPI_COMM_WORLD);
    try {
        std::ifstream input(argv[1], std::ios::binary);
        const auto read = [&](auto &value) {
            input.read(reinterpret_cast<char *>(&value), sizeof(value));
            if (!input) throw std::runtime_error("Truncated response-probe fixture");
        };
        std::uint64_t count;
        std::uint32_t regions, pdf_status;
        double center;
        read(count); read(regions); read(pdf_status); read(center);
        std::vector<double> edges(4);
        for (double &edge : edges) read(edge);
        std::vector<int> labels(regions);
        std::iota(labels.begin(), labels.end(), 0);
        bcg::PairStore store(scratch.path("response.bin"), 1024*1024, 1024*1024, regions, regions);
        for (std::uint64_t i = 0; i < count; ++i) {
            std::array<double, 4> row;
            read(row);
            const auto lens = static_cast<std::int32_t>(row[3]);
            if (lens < 0 || lens >= static_cast<int>(regions)) throw std::runtime_error("Invalid lens in fixture");
            store.append({row[0], row[0]-center*row[1], row[1], row[1], lens,
                          static_cast<float>(row[2])}, 1., lens);
        }
        store.finish();
        store.prepare_scan(count*sizeof(bcg::PairRecord));
        const bcg::ReplicaFit fitted{center, static_cast<bcg::PdfStatus>(pdf_status)};
        const auto response = bcg::measure_reduced_shear_response(
            store, labels, edges, fitted, regions, MPI_COMM_WORLD);
        if (argc == 4)
            bcg::write_reduced_shear_diagnostics(store, labels, edges, fitted, response,
                                                regions, MPI_COMM_WORLD, argv[3]);
        std::cout << std::setprecision(17) << "MPI_RANKS=" << ranks << '\n'
                  << "RESULT status=" << static_cast<int>(response.status)
                  << " constant_beta=" << response.constant_beta
                  << " beta1=" << response.beta1 << " beta2=" << response.beta2
                  << " beta_min=" << response.beta_min << " beta_max=" << response.beta_max
                  << " information=" << response.information << " noise_information=" << response.noise_information
                  << " bandwidth_change=" << response.bandwidth_change
                  << " response_change=" << response.response_change
                  << " pilot_count=" << response.pilot_count << '\n';
        for (std::size_t i = 0; i < response.beta1_replicas.size(); ++i)
            std::cout << "REPLICA " << i << ' ' << response.beta1_replicas[i]
                      << ' ' << response.beta2_replicas[i] << '\n';
        store.release();
    } catch (const std::exception &error) {
        std::cerr << "ERROR " << error.what() << '\n'; code = 1;
    }
    scratch.cleanup(MPI_COMM_WORLD);
    MPI_Finalize();
    return code;
}
