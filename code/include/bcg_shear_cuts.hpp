#pragma once
#include "bcg_shear_catalog.hpp"
#include <optional>

namespace bcg {
inline constexpr double cut_off = -9999.0;

// ==========================================
// Function: cut_enabled
// Method: Honor the disabled threshold for scalar catalog cuts.
// ==========================================
constexpr bool cut_enabled(double threshold) {
    return threshold >= -999.0;
}

struct ExternalColumn {
    int column;
    std::optional<double> low, high;
};

struct ExpressionCut {
    std::string key, expression;
    int line;
    std::optional<double> low, high;
};

// ==========================================
// Structure: Cuts
// Method: Keep the configured cuts and their shared column dependencies together.
// ==========================================
struct Cuts {
    double gf_lim = cut_off; // [calibration] FD cut. The FD grid has its own fallback.
    double star_bar_mltp = cut_off, expo_bar_mltp = cut_off, max_dup = cut_off;
    std::vector<int> excluded_ccds; // Sorted during configuration validation.
    std::unordered_map<std::string, ExternalColumn> external;
    std::vector<ExpressionCut> expressions;

    // ==========================================
    // Function: ccd_cut_enabled
    // Method: Require the CCD column only when at least one ID is excluded.
    // ==========================================
    bool ccd_cut_enabled() const { return !excluded_ccds.empty(); }

    // ==========================================
    // Function: exposure_bar_enabled / bar_enabled
    // Method: Use the common cut switch and keep per-exposure precedence.
    // ==========================================
    bool exposure_bar_enabled() const { return cut_enabled(expo_bar_mltp); }
    bool bar_enabled() const { return cut_enabled(star_bar_mltp) || exposure_bar_enabled(); }
};

void for_each_local_source(const std::vector<std::string> &paths, const Cuts &cuts,
                           const ShearLayout &layout, MPI_Comm comm,
                           const std::function<void(const Source &, const BarDatum &)> &visit);
LocalSources read_local_sources(const std::vector<std::string> &paths, const Cuts &cuts,
                                const ShearLayout &layout, MPI_Comm comm);
} // namespace bcg
