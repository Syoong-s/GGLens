#pragma once
#include "bcg_column_mapping.hpp"
#include "bcg_cut_expression.hpp"

namespace bcg {
struct Cuts;

using ShearColumns = ColumnMappings;

// ==========================================
// Structure: ShearRow
// Method: Give each consumed catalog field a stable slot for MPI column mapping.
// ==========================================
struct ShearRow {
    enum Field {
        ra, dec, zp, zp_err, mag_i, color, mag_stellar_locus, expo_num, ccd_num,
        g1, g2, de, h1, h2, gf1, gf2,
        half_light_flux, half_light_area, psf_fwhm, count
    };
    std::array<double, count> values{};
    double snrf = std::numeric_limits<double>::quiet_NaN();
    bool passes_column_cuts = true;
};

// ==========================================
// Structure: ShearLayout
// Method: Store input dependencies and compiled cut expressions.
// ==========================================
struct ShearLayout {
    struct Column {
        int destination = -1;
        bool copy_bar_magnitude = false;
        bool copy_snrf = false;
        bool mapped = false;
        bool expression_input = false;
    };
    std::vector<Column> columns;
    std::vector<CutInstruction> color;
    std::vector<CutRule> rules;
};

ShearLayout read_shear_layout(const std::string &first_path, const ShearColumns &shear_columns,
                              const Cuts &cuts, bool use_pair_redshift_error, MPI_Comm comm, bool photoz = false);
void for_each_shear_row(const std::string &path, const ShearLayout &layout,
                        const std::function<void(const ShearRow &)> &visit);
} // namespace bcg
