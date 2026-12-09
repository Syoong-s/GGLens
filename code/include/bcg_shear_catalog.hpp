#pragma once
#include "bcg_catalog.hpp"
#include "bcg_cut_expression.hpp"

namespace bcg {
struct Cuts;

using ShearColumns = std::unordered_map<std::string, std::string>;

// ==========================================
// Structure: ShearRow
// Method: Give each consumed catalog field a stable slot for MPI column mapping.
// ==========================================
struct ShearRow {
    enum Field {
        ra, dec, zp, zp_err, mag_stellar_locus, expo_num, ccd_num,
        g1, g2, de, h1, h2, gf1, gf2,
        half_light_flux, half_light_area, psf_fwhm, count
    };
    std::array<double, count> values{};
    bool passes_column_cuts = true;
};

// ==========================================
// Structure: ShearLayout
// Method: Store the destination and active limits of each input column.
// ==========================================
struct ShearLayout {
    struct Column {
        int destination = -1;
        bool bounded = false;
        bool expression_input = false;
        double low = -std::numeric_limits<double>::infinity();
        double high = std::numeric_limits<double>::infinity();

        bool used() const { return destination >= 0 || bounded || expression_input; }
    };
    struct Rule {
        std::vector<CutInstruction> code;
        double low, high;
    };
    std::vector<Column> columns;
    std::vector<Rule> rules;
};

ShearLayout read_shear_layout(const std::string &first_path, const ShearColumns &shear_columns,
                              const Cuts &cuts, bool use_pair_redshift_error, MPI_Comm comm);
void for_each_shear_row(const std::string &path, const ShearLayout &layout,
                        const std::function<void(const ShearRow &)> &visit);
} // namespace bcg
