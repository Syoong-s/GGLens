#include "bcg_mpi_rows.hpp"
#include "esd_fit_backend.hpp"
#include <iostream>

namespace bcg_esd {
namespace {
// ==========================================
// Function: broadcast_input
// Method: Send the compact fit data from the rank that measured or read it.
// ==========================================
void broadcast_input(FitInput &input, int rank, MPI_Comm comm) {
    static_assert(std::is_trivially_copyable_v<FitInput::Metadata>);
    MPI_Bcast(&input.metadata, sizeof(input.metadata), MPI_BYTE, 0, comm);
    int count = static_cast<int>(input.bins.size());
    MPI_Bcast(&count, 1, MPI_INT, 0, comm);
    if (rank) {
        input.bins.resize(count);
        input.radius.resize(count);
        input.measured.resize(count);
        input.covariance.resize(count * count);
    }
    MPI_Bcast(&input.measurement_id, 1, MPI_UINT64_T, 0, comm);
    MPI_Bcast(input.bins.data(), count, MPI_INT, 0, comm);
    MPI_Bcast(input.radius.data(), count, MPI_DOUBLE, 0, comm);
    MPI_Bcast(input.measured.data(), count, MPI_DOUBLE, 0, comm);
    MPI_Bcast(input.covariance.data(), count * count, MPI_DOUBLE, 0, comm);
    MPI_Bcast(&input.hartlap_regions, 1, MPI_DOUBLE, 0, comm);
    MPI_Bcast(&input.hartlap_factor, 1, MPI_DOUBLE, 0, comm);
    int kernel_size=static_cast<int>(input.photoz_kernel.size());
    MPI_Bcast(&kernel_size,1,MPI_INT,0,comm);
    if (kernel_size) {
        if (rank) input.photoz_kernel.resize(kernel_size);
        MPI_Bcast(input.photoz_kernel.data(),kernel_size,MPI_DOUBLE,0,comm);
    }
    MPI_Bcast(&input.reduced_shear_order, 1, MPI_INT, 0, comm);
    MPI_Bcast(&input.reduced_shear_max_kappa, 1, MPI_DOUBLE, 0, comm);
    MPI_Bcast(&input.reduced_shear_max_tail, 1, MPI_DOUBLE, 0, comm);
    if (input.reduced_shear_order) {
        if (rank) {
            input.reduced_shear_response.resize(3*count);
            input.reduced_shear_noise.resize(3*count);
        }
        MPI_Bcast(input.reduced_shear_response.data(), 3*count, MPI_DOUBLE, 0, comm);
        MPI_Bcast(input.reduced_shear_noise.data(), 3*count, MPI_DOUBLE, 0, comm);
    }
}

// ==========================================
// Function: gather_chain
// Method: Gather ordered ensemble blocks only to the rank writing final products.
// ==========================================
std::vector<double> gather_chain(const std::vector<double> &local, int ensembles,
                                 int stride, MPI_Comm comm) {
    int rank = 0, ranks = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    std::vector<int> counts(ranks), offsets(ranks);
    for (int r = 0; r < ranks; ++r) {
        const auto [begin, end] = bcg::partition(ensembles, r, ranks);
        offsets[r] = static_cast<int>(begin * stride);
        counts[r] = static_cast<int>((end - begin) * stride);
    }
    if (local.size() != static_cast<std::size_t>(counts[rank]))
        throw std::runtime_error("Invalid local emcee chain shape");
    std::vector<double> combined(rank == 0 ? static_cast<std::size_t>(ensembles) * stride : 0);
    MPI_Gatherv(local.data(), counts[rank], MPI_DOUBLE, combined.data(),
                counts.data(), offsets.data(), MPI_DOUBLE, 0, comm);
    return combined;
}
} // namespace

// ==========================================
// Function: fit_esd
// Method: Share one CAMB run, sample independent ensembles on MPI ranks, and combine retained draws.
// ==========================================
std::unique_ptr<FitBackend> fit_esd(FitInput input, const Config &cfg, MPI_Comm comm) {
    int rank = 0, ranks = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    if (!rank) {
        validate_fit_input(input);
        if (input.bins.size() <= 5)
            throw std::runtime_error("Five-parameter ESD fit needs at least six usable jackknife bins");
        if (input.hartlap_correction) {
            const int n_bins = static_cast<int>(input.bins.size());
            if (input.hartlap_regions <= n_bins + 2) {
                const int index = cfg.hartlap_count == "regions" ? 0 : cfg.hartlap_count == "active" ? 1 : 2;
                const int limiting = input.limiting_bin[index];
                throw std::runtime_error("Hartlap correction needs more valid jackknife regions than fitted radial bins + 2. "
                                         "Selected " + cfg.hartlap_count + " N=" + std::to_string(input.hartlap_regions)
                                         + ", bins=" + std::to_string(n_bins) + ", limiting bin=" + std::to_string(limiting));
            }
            input.hartlap_factor = static_cast<double>(input.hartlap_regions - n_bins - 2) /
                                   (input.hartlap_regions - 1);
        } else if (static_cast<std::size_t>(input.metadata.sample.regions) <= input.bins.size()) {
            throw std::runtime_error("A full-rank covariance needs more jackknife regions than fitted radial bins");
        }
        std::cout << "Hartlap correction " << (input.hartlap_correction ? "ON" : "OFF")
                  << ", factor=" << input.hartlap_factor << ", minimum valid regions=" << input.hartlap_regions
                  << ", fitted bins=" << input.bins.size() << std::endl;
    }
    broadcast_input(input, rank, comm);

    const auto [begin, end] = bcg::partition(cfg.fit_ensembles, rank, ranks);
    std::unique_ptr<FitBackend> backend;
    if (begin < end) backend = std::make_unique<FitBackend>(cfg);
    std::vector<double> corr;
    if (!rank) {
        std::cout << "Computing nonlinear CAMB/Halofit correlation at z=" << input.metadata.sample.redshift << std::endl;
        corr = backend->correlation(input.metadata);
    }
    int size = static_cast<int>(corr.size());
    MPI_Bcast(&size, 1, MPI_INT, 0, comm);
    corr.resize(size);
    MPI_Bcast(corr.data(), size, MPI_DOUBLE, 0, comm);

    FitChain local;
    const int stride = 6 * cfg.fit_walkers * (cfg.fit_steps - cfg.fit_burn);
    if (backend) {
        backend->setup(input, corr);
        local.samples.reserve((end - begin) * stride);
        local.diagnostics.reserve((end - begin) * 6);
        for (auto ensemble = begin; ensemble < end; ++ensemble) {
            auto chain = backend->sample(cfg, static_cast<int>(ensemble));
            local.samples.insert(local.samples.end(), chain.samples.begin(), chain.samples.end());
            local.diagnostics.insert(local.diagnostics.end(), chain.diagnostics.begin(), chain.diagnostics.end());
            std::cout << "Rank " << rank << " sampled ensemble " << ensemble + 1
                      << '/' << cfg.fit_ensembles << std::endl;
        }
    }
    FitChain combined{gather_chain(local.samples, cfg.fit_ensembles, stride, comm),
                      gather_chain(local.diagnostics, cfg.fit_ensembles, 6, comm)};
    if (rank) return {};
    backend->finish(combined, cfg, input);
    return backend;
}
} // namespace bcg_esd
