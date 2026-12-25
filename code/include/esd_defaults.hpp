#pragma once
#include "bcg_calibration.hpp"
#include "bcg_dr9.hpp"
#include "bcg_shear_cuts.hpp"

namespace bcg_esd::defaults {
// INI discovery and paths
inline constexpr char ini_name[] = "esd.ini";
inline constexpr bcg::GroupEntry group_entry = bcg::GroupEntry::file;
inline constexpr char group_list[] = "group_catalogs.list";
inline constexpr char group_file[] = "group_catalogs.list";
inline constexpr char shear_list[] = "shear_catalogs.list";
inline constexpr char output_dir[] = "results";
inline constexpr char output[] = "ESD_results.dat";
inline constexpr char cache[] = "";
inline constexpr char scratch_dir[] = "";
inline constexpr int memory_mib = 512;

// Lens sample, radial bins, cosmology, and PDF_SYM
inline constexpr bcg::Center center = bcg::Center::bcg;
inline constexpr double zmin = 0.3, zmax = 0.4, mmin = 13.0, mmax = 13.2;
inline constexpr double rmin = 0.05, rmax = 50.0, dzmin = 0.2, dz_err_k = 0.0;
inline constexpr double omega_m = 0.315, h = 0.674, sigma8 = 0.811;
inline constexpr double omega_b_h2 = 0.02237, spectral_index = 0.965, neutrino_mass = 0.06;
inline constexpr int n_r_bins = 20, n_jack = 200, pdf_bins = 4;
inline constexpr int jackknife_max_failed = 0;
inline constexpr double pdf_search_scale = 10.0;
inline constexpr int pdf_min_pairs = 160, pdf_min_sources = 80;
inline constexpr double mean_snrf_scale = 7.0, pdf_rise = 20.0;
inline constexpr int pdf_sparse_max_pairs = 3000, pdf_sparse_bins = 1;
inline constexpr double pdf_sparse_rise = 5.0;
inline constexpr bool reduced_shear_response = false;

// DR9 positions are one-based for all three tables.
inline const bcg::LensColumns lens_columns{
    {1, 5, 6, {}},
    {1, 2, 3, 6, 10, 15, {}, bcg::MassFormat::log10, bcg::StellarMassUnit::h2_msun},
    {1, 2, 3, {}}
};

// Each layout is a complete fallback for a catalog without explicit selectors.
inline constexpr bool group_file_header = true;
inline const bcg::ColumnMappings group_file_mappings{
    {"grp-id", {"ID", 1}}, {"grp-ra", {"RA", 2}}, {"grp-dec", {"DEC", 3}},
    {"grp-zp", {"Zp", 4}}, {"grp-log-halo-mass", {"log-halo-mass", 5}},
    {"grp-bcg-ra", {"BCG_RA", 6}}, {"grp-bcg-dec", {"BCG_DEC", 7}},
    {"grp-log-stellar-mass", {"log-stellar-mass", 8}},
    {"grp-lwc-ra", {"LWC_RA", 9}}, {"grp-lwc-dec", {"LWC_DEC", 10}},
    {"grp-nwc-ra", {"NWC_RA", 11}}, {"grp-nwc-dec", {"NWC_DEC", 12}}
};
inline constexpr const char *shear_fields[] = {
    "poly_chi2", "xc", "yc", "sigma", "nstar", "imax", "jmax", "half_light_flux",
    "half_light_area", "flag", "psf_FWHM", "SNR_F", "ra", "dec", "gf1", "gf2",
    "g1", "g2", "de", "h1", "h2", "cos2", "sin2", "parity"
};
inline const bcg::ColumnMappings external_mappings{
    {"ext-ra", {"EXT_RA", {}}}, {"ext-dec", {"EXT_DEC", {}}},
    {"ext-zp", {"ZPHOT", {}}}, {"ext-expo-chi2", {"Chi2", {}}}
};
inline const bcg::ColumnMappings photoz_lens_mappings{
    {"ra", {"", 1}}, {"dec", {"", 2}}, {"z-phot", {"", 3}},
    {"z-spec", {"", 4}}, {"log-mh", {"", 5}}, {"richness", {"", 6}}
};
inline const bcg::ColumnMappings photoz_source_mappings{
    {"ra", {"", 1}}, {"dec", {"", 2}}, {"z-phot", {"", 3}}, {"z-spec", {"", 4}},
    {"z-phot-err", {"", 5}}, {"mag", {"", 6}}, {"color", {"", 7}}
};

// FD restoration and Cartesian calibration
inline constexpr bool fd_corrected = false, self_calibrate = true;
inline constexpr int selfcal_fd_bins = 21, selfcal_pdf_bins = 4, selfcal_min_count = 6;
inline constexpr double selfcal_search_scale = 10.0;
inline constexpr double selfcal_fd_limit = 0.0015; // When the source FD cut is disabled.
inline constexpr bcg::ShearCalibration calibration{0.0, 0.0, 0.0, 0.0}; // m1, m2, c1, c2

// Flat coordinates in order log10(M180m), c, f_cen, selected R_sig ratio and b_h.
inline constexpr std::array<double, 5> prior_min{12., 1., 0., 0., .3};
inline constexpr std::array<double, 5> prior_max{16., 20., 1., 3., 10.};
inline constexpr char rsig_prior[] = "r180m";
inline constexpr bool offset_truncated = true;
inline constexpr double offset_cutoff_sigma = 1.0;
inline constexpr bool cross_null_test = true;
inline constexpr int reduced_shear_order = 0;

// Independent emcee ensembles, with steps counted per walker.
inline constexpr int fit_walkers = 72, fit_steps = 50000, fit_burn = 10000;
inline constexpr int fit_ensembles = 40, fit_seed = 12771;
inline constexpr int fit_profile_draws = 4096;
inline constexpr bool hartlap_correction = true;
inline constexpr char fit_python_path[] = "";
inline constexpr char fit_plot[] = "";
inline constexpr char plot_title[] = ""; // Derived from the center when empty.

} // namespace bcg_esd::defaults
