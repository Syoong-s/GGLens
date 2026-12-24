#pragma once
#include "bcg_dr9.hpp"
#include <memory>

namespace bcg_esd {
struct Config;
struct PhotozCatalog {
    std::string path;
    bcg::CatalogTextFormat format;
    bcg::ColumnMappings columns;
    std::optional<double> min_z, max_z, min_mag, max_mag;
};
struct PhotozConfig {
    bool enabled = false;
    std::string mode = "diagnose", selection = "unknown", method = "rake";
    int passes = 10;
    bool save_support = false;
    double min_coverage = 0.95, min_lens = 1000, min_source = 3000;
    PhotozCatalog lens, source;
    std::string coverage_path, weights_path, kernel_path, support_path;
};
constexpr int photoz_nodes = 33;
struct PhotozBin {
    double coverage = 0, lens_neff = 0, source_neff = 0;
    // Sum of weights gives the response to a flat profile.
    std::array<double, photoz_nodes> scales{}, weights{};
    bool passes(const PhotozConfig &c) const;
};
struct PhotozResult {
    bool verified = false;
    std::vector<PhotozBin> bins;
};
struct PhotozIndex {
    std::array<int, 3> axis{};
    std::uint32_t slot = 0;
    bool covered = false;
    std::array<int,4> cell{};
};
class PhotozCollector {
    struct State;
    std::unique_ptr<State> state_;
public:
    PhotozCollector(const Config &, const std::vector<bcg::Lens> &, MPI_Comm);
    ~PhotozCollector();
    PhotozIndex source(const bcg::Source &);
    void pair(int bin, int lens, const PhotozIndex &, double response);
    PhotozResult finish(MPI_Comm);
};
} // namespace bcg_esd
