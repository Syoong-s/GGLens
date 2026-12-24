#pragma once
#include "bcg_calibration.hpp"
#include "bcg_dr9.hpp"
#include "bcg_shear_cuts.hpp"

namespace bcg_esd::defaults {
// INI discovery and paths
inline constexpr char ini_name[] = "esd.ini";
inline constexpr bcg::GroupEntry group_entry = bcg::GroupEntry::list;
inline constexpr char group_list[] = "group_catalogs.list";
inline constexpr char shear_list[] = "shear_catalogs.list";
inline constexpr char output[] = "ESD_results.dat";
inline constexpr char cache[] = "";
inline constexpr char scratch_dir[] = "";
inline constexpr int memory_mib = 512;

// Lens sample, radial bins, cosmology, and PDF_SYM
inline constexpr bcg::Center center = bcg::Center::bcg;
inline constexpr double zmin = 0.3, zmax = 0.4, mmin = 13.0, mmax = 14.2;
inline constexpr double rmin = 0.1, rmax = 100.0, dzmin = 0.2, dz_err_k = 0.0;
inline constexpr double omega_m = 0.315, h = 0.674, sigma8 = 0.811;
inline constexpr double omega_b_h2 = 0.02237, spectral_index = 0.965, neutrino_mass = 0.06;
inline constexpr int n_r_bins = 12, n_jack = 400, pdf_bins = 4;
inline constexpr int jackknife_max_failed = 0;
inline constexpr double pdf_search_scale = 10.0;
inline constexpr int pdf_sparse_max_pairs = 1000;
inline constexpr double pdf_sparse_rise = 5.0;

// DR9 positions are one-based for all three tables.
inline const bcg::LensColumns lens_columns{
    {1, 5, 6, {}},
    {1, 2, 3, 6, 10, 15, {}, bcg::MassFormat::log10, bcg::StellarMassUnit::h2_msun},
    {1, 2, 3, {}}
};

// FD restoration and Cartesian calibration
inline constexpr bool fd_corrected = false, self_calibrate = true;
inline constexpr int selfcal_fd_bins = 21, selfcal_pdf_bins = 4, selfcal_min_count = 6;
inline constexpr double selfcal_search_scale = 10.0;
inline constexpr double selfcal_fd_limit = 0.0015; // When the source FD cut is disabled.
inline constexpr bcg::ShearCalibration calibration{0.0, 0.0, 0.0, 0.0}; // m1, m2, c1, c2

// Flat coordinates in order log10(M180m), c, f_cen, selected R_sig ratio and b_h.
inline constexpr std::array<double, 5> prior_min{12., 1., 0., 0., .3};
inline constexpr std::array<double, 5> prior_max{16., 20., 1., 1., 10.};
inline constexpr char rsig_prior[] = "r180m";
inline constexpr bool offset_truncated = false;
inline constexpr double offset_cutoff_sigma = 1.0;

// Independent emcee ensembles, with steps counted per walker.
inline constexpr int fit_walkers = 72, fit_steps = 10000, fit_burn = 1000;
inline constexpr int fit_ensembles = 4, fit_seed = 12771;
inline constexpr int fit_profile_draws = 4096;
inline constexpr bool hartlap_correction = true;
inline constexpr char fit_python_path[] = "";
inline constexpr char fit_plot[] = "";
inline constexpr char plot_title[] = ""; // Derived from the center when empty.

} // namespace bcg_esd::defaults
