#include "bcg_dr9.hpp"
#include "bcg_esd.hpp"
#include "bcg_dr9_rows.hpp"
#include "bcg_mpi_rows.hpp"
#include <iostream>

namespace bcg_esd {
// ==========================================
// Function: load_lenses
// Method: Load the common lens layout and reuse a compatible cache or match on all ranks.
// ==========================================
std::vector<bcg::Lens> load_lenses(const Config &cfg, MPI_Comm comm) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<bcg::Lens> lenses;
    std::vector<bcg::CatalogTriple> triples;
    std::string key;
    int cache_hit = 0;
    const bool from_file = cfg.group_entry == bcg::GroupEntry::file;
    if (!rank) {
        if (!from_file) triples = bcg::read_group_manifest(cfg.group_list);
        else triples.push_back({1, bcg::canonical_catalog_file(cfg.group_file, "Group catalog"), {}, {}});
    }
    auto columns = cfg.lens_columns;
    if (from_file)
        columns.group = bcg::read_group_file_columns(triples, cfg.group_file_columns, cfg.center, comm);
    else
        columns = bcg::read_lens_columns(triples, columns, cfg.center, comm);
    // Legacy center caches do not carry richness.
    if (cfg.photoz.enabled && !columns.group.richness)
        throw std::runtime_error("Photo-z calibration requires grp-richness or group_columns.richness");
    if (!rank && !cfg.cache.empty() && !cfg.photoz.enabled) {
        key = bcg::catalog_fingerprint(triples, cfg.zmin, cfg.zmax, cfg.mmin, cfg.mmax, cfg.center, columns);
        cache_hit = bcg::read_lens_cache(cfg.cache, key, triples, cfg.center, lenses);
    }
    MPI_Bcast(&cache_hit, 1, MPI_INT, 0, comm);
    if (cache_hit) {
        lenses = bcg::allgather_rows(lenses, comm);
        if (!rank) std::cout << "Loaded " << lenses.size() << ' ' << bcg::center_name(cfg.center)
                             << " centers from cache " << cfg.cache << std::endl;
        return lenses;
    }
    std::vector<std::string> manifest;
    if (columns.group.direct) {
        if (!rank) manifest.push_back(triples.front().group);
        bcg::broadcast_paths(manifest, comm);
        if (rank) triples.push_back({1, manifest.at(0), {}, {}});
    } else {
        if (!rank) {
            for (const auto &triple : triples)
                manifest.insert(manifest.end(), {std::to_string(triple.id), triple.group,
                                                  triple.galaxy, triple.member});
        }
        bcg::broadcast_paths(manifest, comm);
        if (rank) {
            for (std::size_t i = 0; i < manifest.size(); i += 4)
                triples.push_back({std::stoi(manifest[i]), manifest[i + 1], manifest[i + 2], manifest[i + 3]});
        }
    }
    for (const auto &triple : triples) {
        auto selected = bcg::select_dr9_groups(triple, columns.group, cfg.zmin, cfg.zmax, cfg.mmin, cfg.mmax, comm);
        if (!columns.group.direct && cfg.center == bcg::Center::bcg)
            bcg::match_dr9_members(triple, columns.member, selected, comm);
        if (!rank) std::cout << "Group block " << triple.id << ": " << selected.size() << " selected groups\n";
        lenses.insert(lenses.end(), selected.begin(), selected.end());
    }
    if (lenses.empty())
        throw std::runtime_error(from_file ? "No groups survive mapped column validation and sample cuts" :
                                             "No groups pass the redshift and mass cuts");
    if (!columns.group.direct) {
        if (cfg.center == bcg::Center::bcg) bcg::resolve_dr9_galaxies(triples, columns.galaxy, lenses, comm);
        else bcg::resolve_dr9_centroids(triples, columns, lenses, comm);
    }
    if (!rank) {
        if (!cfg.photoz.enabled) bcg::write_lens_cache(cfg.cache, key, cfg.center, lenses);
        std::cout << "Resolved " << lenses.size() << ' ' << bcg::center_name(cfg.center)
                  << " centers" << std::endl;
    }
    return lenses;
}
// ==========================================
// Function: load_random_lenses
// Method: Read selected redshifts and sky positions without requiring Group or Member files.
// ==========================================
std::vector<bcg::Lens> load_random_lenses(const Config &cfg, MPI_Comm comm) {
    const auto &catalog = cfg.random_catalog;
    if (!catalog.enabled) return {};
    bcg::Dr9Rows rows(catalog.path, false, comm);
    bcg::Dr9Fields fields(catalog.path, bcg::CatalogDelimiter::whitespace);
    std::vector<bcg::Lens> local;
    for (std::string line; rows.next(line);) {
        fields.reset(line);
        bcg::Lens lens;
        lens.ra = fields.number<double>(catalog.ra);
        lens.dec = fields.number<double>(catalog.dec);
        lens.z = fields.number<double>(catalog.zp);
        if (!(lens.ra >= 0 && lens.ra <= 360 && lens.dec >= -90 && lens.dec <= 90 &&
                lens.z > 0 && std::isfinite(lens.z)))
            throw std::runtime_error("Invalid RA, Dec or redshift in [random_catalog] " + catalog.path);
        if (lens.z >= cfg.zmin && lens.z < cfg.zmax) local.push_back(lens);
    }
    auto lenses = bcg::allgather_rows(local, comm);
    if (lenses.empty()) throw std::runtime_error("No random lenses are inside the configured lens redshift range");
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (!rank) std::cout << "Random lenses within the measurement redshift range: "
                         << lenses.size() << " from " << catalog.path << std::endl;
    return lenses;
}
} // namespace bcg_esd
