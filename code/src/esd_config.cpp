#include "bcg_esd.hpp"
#include "bcg_jackknife.hpp"
#include <iostream>
#include <iterator>
#include <variant>

namespace bcg_esd {
Stage parse_stage(const std::string &name) {
    if (name == "all") return Stage::all;
    if (name == "measure") return Stage::measure;
    if (name == "fit") return Stage::fit;
    if (name == "pull") return Stage::pull;
    if (name == "diagnose") return Stage::diagnose;
    throw std::invalid_argument("stage must be all, measure, fit, diagnose or pull");
}

void validate_cosmology(const CosmologyParameters &c) {
    if (!(c.omega_m > 0 && c.omega_m < 1 && std::isfinite(c.h) && c.h > 0 &&
          std::isfinite(c.sigma8) && c.sigma8 > 0 && std::isfinite(c.spectral_index) && c.spectral_index > 0 &&
          c.omega_b_h2 > 0 && c.neutrino_mass >= 0 &&
          c.omega_m*c.h*c.h > c.omega_b_h2 + c.neutrino_mass/93.14))
        throw std::runtime_error("Invalid cosmology parameters");
}

namespace {
// ==========================================
// Function: parse_ini_value
// Method: Strip inline comments outside quoted strings and expression column names.
// ==========================================
std::string parse_ini_value(const std::string &input, bool strip_quotes) {
    const std::string value = bcg::trim(input);
    if (strip_quotes && !value.empty() && (value.front() == '"' || value.front() == '\'')) {
        // A closing quote is followed only by whitespace or an inline comment.
        for (auto end = value.find(value.front(), 1); end != std::string::npos;
             end = value.find(value.front(), end + 1)) {
            const auto tail = value.find_first_not_of(" \t\r\n", end + 1);
            if (tail == std::string::npos || value[tail] == '#')
                return value.substr(1, end - 1);
        }
    }
    bool quoted_column = false;
    for (std::size_t i = 0; i < value.size(); ++i) {
        if (value[i] == '`') quoted_column = !quoted_column;
        if (value[i] == '#' && !quoted_column) return bcg::trim(value.substr(0, i));
    }
    return value;
}

template <typename T>
T parse_number(const std::string &value) {
    std::size_t end = 0;
    T number;
    if constexpr (std::is_same_v<T, double>) number = std::stod(value, &end);
    else number = std::stoi(value, &end);
    if (end != value.size() || !std::isfinite(number))
        throw std::invalid_argument("expected a finite number");
    return number;
}

bool is_disabled_list_value(const std::string &value) {
    if (value.empty() || value == "null") return true;
    if (value.front() != '-') return false;
    char *end = nullptr;
    const double number = std::strtod(value.c_str(), &end);
    return number == -9999.0 && end == value.c_str() + value.size();
}

// ==========================================
// Function: list_entries
// Method: Keep commas inside functions and backtick references within their list item.
// ==========================================
std::vector<std::string> list_entries(const std::string &input) {
    const std::string value = bcg::trim(input);
    if (is_disabled_list_value(value)) return {};
    if (value.front() != '[' || value.back() != ']')
        throw std::invalid_argument("expected a square-bracketed list");
    const auto contents = bcg::trim(value.substr(1, value.size() - 2));
    if (contents.empty()) return {};

    std::vector<std::string> entries;
    std::size_t start = 0;
    int depth = 0;
    bool quoted_column = false;
    for (std::size_t i = 0; i < contents.size(); ++i) {
        if (contents[i] == '`') quoted_column = !quoted_column;
        if (quoted_column) continue;
        if (contents[i] == '(') ++depth;
        if (contents[i] == ')' && --depth < 0) throw std::invalid_argument("unmatched ')'");
        if (contents[i] == ',' && depth == 0) {
            entries.push_back(bcg::trim(contents.substr(start, i - start)));
            start = i + 1;
        }
    }
    if (quoted_column) throw std::invalid_argument("unclosed backtick-quoted column");
    if (depth) throw std::invalid_argument("unmatched '('");
    entries.push_back(bcg::trim(contents.substr(start)));
    return entries;
}

template <typename T>
std::optional<T> parse_optional_number(const std::string &value) {
    if (is_disabled_list_value(value)) return std::nullopt;
    return parse_number<T>(value);
}

std::vector<int> parse_ccd_cut(const std::string &value) {
    std::vector<int> ids;
    for (const auto &entry : list_entries(value)) {
        const auto id = parse_optional_number<int>(entry);
        if (!id) continue;
        if (*id < 0) throw std::invalid_argument("expected nonnegative integer CCD IDs");
        ids.push_back(*id);
    }
    return ids;
}

// ==========================================
// Function: parse_column_mapping
// Method: Decode a backtick-quoted name, a one-based position, or one of each.
// ==========================================
bcg::ColumnMapping parse_column_mapping(const std::string &value) {
    bcg::ColumnMapping mapping;
    if (value.empty()) return mapping;
    for (std::size_t start = 0;;) {
        start = value.find_first_not_of(" \t\r\n", start);
        if (start == std::string::npos) throw std::invalid_argument("missing column selector after comma");
        const bool named = value[start] == '`';
        std::size_t search_from = start;
        if (named) {
            const auto closing = value.find('`', start + 1);
            if (closing == std::string::npos) throw std::invalid_argument("unclosed backtick-quoted header name");
            search_from = closing + 1;
        }
        const auto comma = value.find(',', search_from);
        const auto item = bcg::trim(value.substr(start, comma - start));
        if (named) {
            if (item.size() < 3 || item.size() != search_from - start)
                throw std::invalid_argument("expected a nonempty backtick-quoted header name");
            if (!mapping.name.empty()) throw std::invalid_argument("repeated header name selector");
            mapping.name = item.substr(1, item.size() - 2);
            if (mapping.name.find_first_of(" \t\r\n") != std::string::npos)
                throw std::invalid_argument("header names cannot contain whitespace");
        } else {
            if (item.empty() || item.find_first_not_of("0123456789") != std::string::npos)
                throw std::invalid_argument("expected a backtick-quoted header name or one-based column number");
            if (mapping.position) throw std::invalid_argument("repeated column number selector");
            const auto position = parse_number<int>(item);
            if (position == 0) throw std::invalid_argument("column number must be at least 1");
            mapping.position = position;
        }
        if (comma == std::string::npos) return mapping;
        start = comma + 1;
    }
}

// ==========================================
// Function: parse_expression_cut
// Method: Keep only rules with a bound and save their INI location for compiler errors.
// ==========================================
std::optional<bcg::ExpressionCut> parse_expression_cut(const std::string &key, const std::string &value, int line) {
    const auto entries = list_entries(value);
    if (entries.empty() || (entries.size() == 1 && is_disabled_list_value(entries.front())))
        return std::nullopt;
    if (entries.size() != 3) throw std::invalid_argument("expected [expression, lower limit, upper limit]");
    const auto low = parse_optional_number<double>(entries[1]);
    const auto high = parse_optional_number<double>(entries[2]);
    if (low && high && *low > *high) throw std::invalid_argument("lower limit exceeds upper limit");
    if (!low && !high) return std::nullopt;
    if (entries[0].empty()) throw std::invalid_argument("expected a cut expression");
    return bcg::ExpressionCut{key, entries[0], line, low, high};
}

// ==========================================
// Function: apply_ini
// Method: Overlay typed INI keys on compiled defaults and report invalid keys at their line.
// ==========================================
void apply_ini(Config &c, const std::string &text) {
    using Setting = std::variant<std::string *, double *, std::optional<double> *, int *, bool *, Stage *, std::optional<JackknifeWeight> *, bcg::Center *,
                                 std::vector<int> *, bcg::CatalogDelimiter *, bcg::MassFormat *,
                                 std::optional<bcg::MassFormat> *, bcg::StellarMassUnit *, bcg::GroupEntry *>;
    auto &[group, galaxy, member] = c.lens_columns;
    auto &file = c.group_file_columns;
    auto &pz = c.photoz;
    const std::unordered_map<std::string, Setting> settings{
        {"run.stage", &c.stage},
        {"run.group-entry", &c.group_entry},
        {"run.group-list", &c.group_list},
        {"run.group-file", &c.group_file},
        {"run.shear-list", &c.shear_list},
        {"run.output", &c.output},
        {"run.output-dir", &c.output_dir},
        {"run.cache", &c.cache},
        {"run.scratch-dir", &c.scratch_dir},
        {"run.memory-mb", &c.memory_mib},
        {"measurement.center", &c.center},
        {"measurement.z-min", &c.zmin},
        {"measurement.z-max", &c.zmax},
        {"measurement.logm-min", &c.mmin},
        {"measurement.logm-max", &c.mmax},
        {"measurement.r-min", &c.rmin},
        {"measurement.r-max", &c.rmax},
        {"measurement.dz-min", &c.dzmin},
        {"measurement.dz-err-k", &c.dz_err_k},
        {"measurement.omega-m", &c.cosmology.omega_m},
        {"measurement.h", &c.cosmology.h},
        {"measurement.sigma8", &c.cosmology.sigma8},
        {"measurement.omega-b-h2", &c.cosmology.omega_b_h2},
        {"measurement.spectral-index", &c.cosmology.spectral_index},
        {"measurement.neutrino-mass", &c.cosmology.neutrino_mass},
        {"measurement.n-r-bins", &c.n_r_bins},
        {"measurement.n-jack", &c.n_jack},
        {"measurement.pdf-bins", &c.pdf_bins},
        {"measurement.pdf-sparse-bins", &c.pdf_sparse_bins},
        {"measurement.pdf-min-pairs", &c.pdf_min_pairs},
        {"measurement.pdf-min-sources", &c.pdf_min_sources},
        {"measurement.mean-snrf-scale", &c.mean_snrf_scale},
        {"measurement.pdf-rise", &c.pdf_rise},
        {"measurement.reduced-shear-response", &c.reduced_shear_response},
        {"measurement.reduced-shear-diagnostics", &c.reduced_shear_diagnostics},
        {"measurement.pdf-search-scale", &c.pdf_search_scale},
        {"measurement.pdf-sparse-max-pairs", &c.pdf_sparse_max_pairs},
        {"measurement.pdf-sparse-rise", &c.pdf_sparse_rise},
        {"measurement.jackknife-weight", &c.jackknife_weight},
        {"measurement.jackknife-max-failed", &c.jackknife_max_failed},
        {"random_catalog.enabled", &c.random_catalog.enabled},
        {"random_catalog.jackknife", &c.random_catalog.jackknife},
        {"random_catalog.path", &c.random_catalog.path},
        {"random_catalog.ra", &c.random_catalog.ra},
        {"random_catalog.dec", &c.random_catalog.dec},
        {"random_catalog.zp", &c.random_catalog.zp},
        {"photoz_calibration.enabled", &pz.enabled},
        {"photoz_calibration.mode", &pz.mode},
        {"photoz_calibration.method", &pz.method},
        {"photoz_calibration.selection", &pz.selection},
        {"photoz_calibration.passes", &pz.passes},
        {"photoz_calibration.save-support", &pz.save_support},
        {"photoz_calibration.min-pair-coverage", &pz.min_coverage},
        {"photoz_calibration.min-neff-lens", &pz.min_lens},
        {"photoz_calibration.min-neff-source", &pz.min_source},
        {"photoz_lens_columns.path", &pz.lens.path},
        {"photoz_lens_columns.fmt-header", &pz.lens.format.header},
        {"photoz_lens_columns.fmt-delimiter", &pz.lens.format.delimiter},
        {"photoz_lens_columns.z-phot-min", &pz.lens.min_z},
        {"photoz_lens_columns.z-phot-max", &pz.lens.max_z},
        {"photoz_source_columns.path", &pz.source.path},
        {"photoz_source_columns.fmt-header", &pz.source.format.header},
        {"photoz_source_columns.fmt-delimiter", &pz.source.format.delimiter},
        {"photoz_source_columns.z-phot-min", &pz.source.min_z},
        {"photoz_source_columns.z-phot-max", &pz.source.max_z},
        {"photoz_source_columns.mag-min", &pz.source.min_mag},
        {"photoz_source_columns.mag-max", &pz.source.max_mag},
        {"group_columns.richness", &group.richness},
        {"group_columns.id", &group.id},
        {"group_columns.redshift", &group.redshift},
        {"group_columns.log-halo-mass", &group.halo_mass},
        {"group_columns.delimiter", &group.text.delimiter},
        {"group_columns.header", &group.text.header},
        {"group_columns.mass-format", &group.mass_format},
        {"group_file_columns.fmt-delimiter", &file.text.delimiter},
        {"group_file_columns.fmt-header", &file.text.header},
        {"group_file_columns.fmt-mass-format", &file.mass_format},
        {"group_file_columns.fmt-stellar-mass-format", &file.stellar_format},
        {"group_file_columns.fmt-stellar-mass-unit", &file.stellar_unit},
        {"galaxy_columns.id", &galaxy.id},
        {"galaxy_columns.ra", &galaxy.ra},
        {"galaxy_columns.dec", &galaxy.dec},
        {"galaxy_columns.luminosity", &galaxy.luminosity},
        {"galaxy_columns.log-stellar-mass", &galaxy.stellar_mass},
        {"galaxy_columns.photometry-select", &galaxy.photometry_select},
        {"galaxy_columns.delimiter", &galaxy.text.delimiter},
        {"galaxy_columns.header", &galaxy.text.header},
        {"galaxy_columns.mass-format", &galaxy.mass_format},
        {"galaxy_columns.stellar-mass-unit", &galaxy.stellar_mass_unit},
        {"member_columns.galaxy-id", &member.galaxy_id},
        {"member_columns.group-id", &member.group_id},
        {"member_columns.brightest-flag", &member.brightest},
        {"member_columns.brightest-value", &member.brightest_value},
        {"member_columns.delimiter", &member.text.delimiter},
        {"member_columns.header", &member.text.header},
        {"calibration.fd-corrected", &c.fd_corrected},
        {"calibration.self-calibrate", &c.self_calibrate},
        {"calibration.m1", &c.calibration.m1},
        {"calibration.m2", &c.calibration.m2},
        {"calibration.c1", &c.calibration.c1},
        {"calibration.c2", &c.calibration.c2},
        {"calibration.gf-lim", &c.cuts.gf_lim},
        {"calibration.selfcal-weight", &c.selfcal_weight},
        {"calibration.selfcal-fd-bins", &c.selfcal_fd_bins},
        {"calibration.selfcal-pdf-bins", &c.selfcal_pdf_bins},
        {"calibration.selfcal-min-count", &c.selfcal_min_count},
        {"calibration.selfcal-search-scale", &c.selfcal_search_scale},
        {"cut.pixel-scale", &c.cuts.pixel_scale},
        {"cut.max-dup", &c.cuts.max_dup},
        {"cut.star-bar-mltp", &c.cuts.star_bar_mltp},
        {"cut.expo-bar-mltp", &c.cuts.expo_bar_mltp},
        {"cut.ccd-cut", &c.cuts.excluded_ccds},
        {"fit.input", &c.fit_input_path},
        {"fit.offset-truncated", &c.offset_truncated},
        {"fit.offset-cutoff-sigma", &c.offset_cutoff_sigma},
        {"fit.rsig-prior", &c.rsig_prior},
        {"fit.prior-logm-min", &c.prior_min[0]},
        {"fit.prior-logm-max", &c.prior_max[0]},
        {"fit.prior-c-min", &c.prior_min[1]},
        {"fit.prior-c-max", &c.prior_max[1]},
        {"fit.prior-fcen-min", &c.prior_min[2]},
        {"fit.prior-fcen-max", &c.prior_max[2]},
        {"fit.prior-rsig-min", &c.prior_min[3]},
        {"fit.prior-rsig-max", &c.prior_max[3]},
        {"fit.prior-bh-min", &c.prior_min[4]},
        {"fit.prior-bh-max", &c.prior_max[4]},
        {"fit.walkers", &c.fit_walkers},
        {"fit.steps", &c.fit_steps},
        {"fit.burn-in", &c.fit_burn},
        {"fit.ensembles", &c.fit_ensembles},
        {"fit.seed", &c.fit_seed},
        {"fit.profile-draws", &c.fit_profile_draws},
        {"fit.radius-min", &c.fit_range.low},
        {"fit.radius-max", &c.fit_range.high},
        {"fit.hartlap-count", &c.hartlap_count},
        {"fit.random-covariance", &c.random_covariance},
        {"fit.cross-null-test", &c.cross_null_test},
        {"fit.boost-mode", &c.boost_mode},
        {"fit.boost-response-file", &c.boost_response_file},
        {"fit.concentration-prior", &c.concentration_prior},
        {"fit.halo-bias-prior", &c.halo_bias_prior},
        {"fit.halofit-version", &c.halofit_version},
        {"fit.hartlap-correction", &c.hartlap_correction},
        {"fit.reduced-shear-order", &c.reduced_shear_order},
        {"fit.reduced-shear-max-kappa", &c.reduced_shear_max_kappa},
        {"fit.reduced-shear-max-tail", &c.reduced_shear_max_tail},
        {"fit.python-path", &c.fit_python_path},
        {"plots.esd-plot", &c.fit_plot},
        {"plots.title", &c.plot_title},
    };
    const std::unordered_set<std::string> sections{
        "run", "measurement", "group_columns", "group_file_columns", "galaxy_columns", "member_columns",
        "calibration", "shear_columns", "external_columns", "cut", "fit", "plots", "random_catalog",
        "photoz_calibration", "photoz_lens_columns", "photoz_source_columns"
    };
    std::unordered_set<std::string> seen;
    bool custom_shear = false, custom_external = false;
    std::istringstream input(text);
    std::string section, line;
    int lineno = 0;
    while (std::getline(input, line)) {
        ++lineno;
        line = bcg::trim(line);
        if (line.empty() || line.front() == '#' || line.front() == ';') continue;
        const auto error = [lineno](const std::string &message) {
            return std::runtime_error("INI line " + std::to_string(lineno) + ": " + message);
        };
        if (line.front() == '[' && line.back() == ']') {
            section = bcg::trim(line.substr(1, line.size() - 2));
            if (!sections.count(section)) throw error("Unknown section " + section);
            continue;
        }
        const auto equal = line.find('=');
        if (equal == std::string::npos) throw error("Expected key=value");
        const auto name = bcg::trim(line.substr(0, equal));
        const std::string key = section + "." + name;
        const auto found = settings.find(key);
        const bool shear = section == "shear_columns" && name.size() > 4 && name.compare(0, 4, "int-") == 0;
        const bool external = section == "external_columns" && name.size() > 4 && name.compare(0, 4, "ext-") == 0;
        const bool grp = section == "group_file_columns" && name.size() > 4 && name.compare(0, 4, "grp-") == 0;
        if (grp && (name.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789-") != std::string::npos ||
                    name.back() == '-' || name.find("--") != std::string::npos))
            throw error("Use lowercase letters, digits and single hyphens in " + key);
        const bool expression = section == "cut" && name.size() > 4 && name.compare(0, 4, "cut-") == 0;
        const bool spec_lens = section == "photoz_lens_columns";
        const bool spec_source = section == "photoz_source_columns";
        if ((spec_lens || spec_source) && found == settings.end()) {
            const bool common = name == "ra" || name == "dec" || name == "z-phot" || name == "z-spec" ||
                                name == "id" || name == "weight";
            if (!common && !(spec_lens ? (name == "log-mh" || name == "richness")
                                      : (name == "mag" || name == "color" || name == "z-phot-err")))
                throw error("Unknown setting " + key);
            if (!seen.insert(key).second) throw error("Repeated setting " + key);
            try {
                (spec_lens ? pz.lens : pz.source).columns.emplace(
                    name, parse_column_mapping(parse_ini_value(line.substr(equal + 1), false)));
            } catch (const std::exception &e) { throw error(key + ": " + e.what()); }
            continue;
        }
        if (found == settings.end() && !shear && !external && !grp && !expression) throw error("Unknown setting " + key);
        if (!seen.insert(key).second) throw error("Repeated setting " + key);
        const auto value = parse_ini_value(line.substr(equal + 1), !(shear || external || grp));
        try {
            if (shear || external || grp) {
                custom_shear |= shear;
                custom_external |= external;
                auto &mappings = grp ? file.mappings : c.shear_columns;
                try {
                    mappings.emplace(name, parse_column_mapping(value));
                } catch (const std::invalid_argument &) {
                    // Preserve simple selectors, including a name paired with a position.
                    if (!external || name != "ext-color" || value.find('`') == std::string::npos) throw;
                    bcg::compile_header_expression(value, [](const std::string &) { return 0; });
                    mappings[name].expression = value;
                }
                continue;
            }
            if (expression) {
                if (auto rule = parse_expression_cut(key, value, lineno)) {
                    // Group and source rows are evaluated independently, before pairing.
                    const bool group_cut = rule->expression.find("`grp-") != std::string::npos;
                    auto &rules = group_cut ? file.cuts : c.cuts.expressions;
                    rules.push_back(std::move(*rule));
                }
                continue;
            }
            std::visit([&](auto dest) {
                using T = std::remove_pointer_t<decltype(dest)>;
                if constexpr (std::is_same_v<T, std::string>) {
                    *dest = value;
                } else if constexpr (std::is_same_v<T, std::optional<double>>) {
                    if (!value.empty()) *dest = parse_number<double>(value);
                } else if constexpr (std::is_same_v<T, std::vector<int>>) {
                    *dest = parse_ccd_cut(value);
                } else if constexpr (std::is_same_v<T, std::optional<JackknifeWeight>>) {
                    if (value == "pair") *dest = JackknifeWeight::pair;
                    else if (value == "equal") *dest = JackknifeWeight::equal;
                    else throw std::invalid_argument("expected pair or equal");
                } else if constexpr (std::is_same_v<T, Stage>) {
                    *dest = parse_stage(value);
                } else if constexpr (std::is_same_v<T, bcg::Center>) {
                    *dest = bcg::parse_center(value);
                } else if constexpr (std::is_same_v<T, bcg::CatalogDelimiter>) {
                    if (value == "whitespace") *dest = bcg::CatalogDelimiter::whitespace;
                    else if (value == "comma") *dest = bcg::CatalogDelimiter::comma;
                    else if (value == "tab") *dest = bcg::CatalogDelimiter::tab;
                    else throw std::invalid_argument("expected whitespace, comma or tab");
                } else if constexpr (std::is_same_v<T, bcg::GroupEntry>) {
                    if (value == "list") *dest = bcg::GroupEntry::list;
                    else if (value == "file") *dest = bcg::GroupEntry::file;
                    else throw std::invalid_argument("expected list or file");
                } else if constexpr (std::is_same_v<T, bcg::MassFormat> ||
                                     std::is_same_v<T, std::optional<bcg::MassFormat>>) {
                    if constexpr (std::is_same_v<T, std::optional<bcg::MassFormat>>) {
                        if (value.empty()) { dest->reset(); return; }
                    }
                    if (value == "log10") *dest = bcg::MassFormat::log10;
                    else if (value == "linear") *dest = bcg::MassFormat::linear;
                    else throw std::invalid_argument("expected log10 or linear");
                } else if constexpr (std::is_same_v<T, bcg::StellarMassUnit>) {
                    if (value == "h2_msun") *dest = bcg::StellarMassUnit::h2_msun;
                    else if (value == "h1_msun") *dest = bcg::StellarMassUnit::h1_msun;
                    else if (value == "msun") *dest = bcg::StellarMassUnit::msun;
                    else throw std::invalid_argument("expected h2_msun, h1_msun or msun");
                } else if constexpr (std::is_same_v<T, bool>) {
                    if (value == "true" || value == "1") *dest = true;
                    else if (value == "false" || value == "0") *dest = false;
                    else throw std::invalid_argument("expected true/false or 1/0");
                } else {
                    *dest = parse_number<T>(value);
                }
            }, found->second);
        } catch (const std::logic_error &e) {
            throw error("Invalid value for " + key + ": " + value + " (" + e.what() + ")");
        }
    }

    // A custom layout can omit columns that do not exist in its catalog.
    // Only fill sections with no selectors, keeping blank selectors explicit.
    if (file.mappings.empty()) file.mappings = defaults::group_file_mappings;
    if (!custom_shear)
        for (const auto *name : defaults::shear_fields)
            c.shear_columns.emplace(std::string("int-") + name, bcg::ColumnMapping{name, {}});
    if (!custom_external)
        c.shear_columns.insert(defaults::external_mappings.begin(), defaults::external_mappings.end());
    if (pz.lens.columns.empty()) pz.lens.columns = defaults::photoz_lens_mappings;
    if (pz.source.columns.empty()) pz.source.columns = defaults::photoz_source_mappings;

    // An explicit output path already supplies the destination directory.
    if (!seen.count("run.output-dir") && bcg::fs::path(c.output).has_parent_path())
        c.output_dir.clear();
}

// ==========================================
// Function: validate_measurement_config
// Method: Check the settings used by catalog ingestion and measurement.
// ==========================================
void validate_measurement_config(Config &c) {
    if (!(std::isfinite(c.cuts.pixel_scale) && c.cuts.pixel_scale > 0))
        throw std::runtime_error("cut.pixel-scale must be finite and positive");
    const auto &random = c.random_catalog;
    if (random.enabled && (random.path.empty() || random.ra < 1 || random.dec < 1 || random.zp < 1 ||
            random.ra == random.dec || random.ra == random.zp || random.dec == random.zp))
        throw std::runtime_error("[random_catalog] requires a path and three distinct positive column indices (ra, dec, zp)");
    if (!c.self_calibrate) c.calibration.validate();
    if (c.reduced_shear_diagnostics && !c.reduced_shear_response)
        throw std::runtime_error("measurement.reduced-shear-diagnostics requires reduced-shear-response=true");
    const bool from_file = c.group_entry == bcg::GroupEntry::file;
    if (from_file ? c.group_file.empty() : c.group_list.empty())
        throw std::runtime_error(from_file ? "group-entry=file requires run.group-file" :
                                            "group-entry=list requires run.group-list");
    if (c.shear_list.empty()) throw std::runtime_error("Set run.shear-list for measurement");
    if (!from_file && c.center == bcg::Center::group)
        throw std::runtime_error("center=group requires group-entry=file");
    if (!from_file && !c.group_file_columns.cuts.empty())
        throw std::runtime_error("A grp-* cut requires group-entry=file");
    validate_cosmology(c.cosmology);
    if (!(c.zmin >= 0 && c.zmax > c.zmin && c.mmax > c.mmin && c.rmin > 0 && c.rmax > c.rmin &&
          c.dzmin >= 0 && c.n_r_bins >= 1 && c.n_jack >= 2 && c.pdf_bins > 0))
        throw std::runtime_error("Invalid measurement parameter range");
    if (c.jackknife_max_failed > c.n_jack - 2)
        throw std::runtime_error("measurement.jackknife-max-failed must be at most n-jack - 2");
    if (!(std::isfinite(c.pdf_search_scale) && c.pdf_search_scale > 0.0))
        throw std::runtime_error("measurement.pdf-search-scale must be finite and positive");
    if (c.pdf_sparse_max_pairs < 0 || c.pdf_sparse_bins < 1 ||
        !(std::isfinite(c.pdf_sparse_rise) && c.pdf_sparse_rise > 0))
        throw std::runtime_error("Require pdf-sparse-max-pairs >= 0, pdf-sparse-bins and pdf-sparse-rise > 0");
    if (c.pdf_min_pairs < 0 || c.pdf_min_sources < 0)
        throw std::runtime_error("Require pdf-min-pairs and pdf-min-sources >= 0");
    if (!(std::isfinite(c.mean_snrf_scale) && c.mean_snrf_scale > 0))
        throw std::runtime_error("measurement.mean-snrf-scale must be finite and positive");
    if (!(std::isfinite(c.pdf_rise) && c.pdf_rise > 0))
        throw std::runtime_error("measurement.pdf-rise must be finite and positive");
    if (c.selfcal_weight != "row" && c.selfcal_weight != "beta-sum")
        throw std::runtime_error("calibration.selfcal-weight must be row or beta-sum");
    if (!c.self_calibrate && c.selfcal_weight == "beta-sum")
        throw std::runtime_error("beta-sum requires self-calibrate=true");
    if (!(std::isfinite(c.selfcal_search_scale) && c.selfcal_search_scale > 0.0))
        throw std::runtime_error("calibration.selfcal-search-scale must be finite and positive");
    if (c.stage == Stage::all && (c.n_r_bins < 6 || c.n_jack < 7))
        throw std::runtime_error("A combined run needs at least six radial bins and seven requested jackknife regions");
    auto &excluded_ccds = c.cuts.excluded_ccds;
    std::sort(excluded_ccds.begin(), excluded_ccds.end());
    excluded_ccds.erase(std::unique(excluded_ccds.begin(), excluded_ccds.end()), excluded_ccds.end());
    if (!excluded_ccds.empty() && excluded_ccds.front() < 0)
        throw std::runtime_error("cut.ccd-cut requires nonnegative CCD IDs");
    const auto &cuts = c.cuts;
    using bcg::cut_enabled;
    const bool limit_duplicates = cut_enabled(cuts.max_dup);
    if (limit_duplicates && (!(cuts.max_dup >= 1 && cuts.max_dup <= std::numeric_limits<int>::max()) ||
                             cuts.max_dup != std::trunc(cuts.max_dup)))
        throw std::runtime_error("cut.max-dup must be a positive integer or below -999");
    if (cut_enabled(cuts.gf_lim) && cuts.gf_lim < 0)
        throw std::runtime_error("calibration.gf-lim must be nonnegative or below -999");
    const int boundaries = std::max(c.pdf_bins, c.pdf_sparse_bins);
    if (static_cast<std::uint64_t>(boundaries + 1LL) * 400 > static_cast<std::uint64_t>(std::numeric_limits<int>::max()) ||
        c.n_jack == std::numeric_limits<int>::max())
        throw std::runtime_error("PDF/replica dimensions exceed MPI count limits");
    if (c.memory_mib < 64) throw std::runtime_error("run.memory-mb must be at least 64 MiB");
    const auto budget = c.memory_bytes();
    if ((limit_duplicates && static_cast<std::uint64_t>(cuts.max_dup) * sizeof(bcg::ShearRow) > budget / 16) ||
        static_cast<std::uint64_t>(boundaries + 1LL) * 3200 > budget / 16 ||
        static_cast<std::uint64_t>(c.n_jack + 1) > budget / 4 / bcg::pdf_histogram_bytes_per_slot(boundaries) ||
        static_cast<std::uint64_t>(c.n_r_bins) * 16384 > budget / 8 || c.n_r_bins > max_radial_bins)
        throw std::runtime_error("Bin/replica/duplicate configuration exceeds memory or open-file budget");
    if (c.self_calibrate) {
        if (!(c.fd_limit() > 0 && c.selfcal_fd_bins >= 2 && c.selfcal_fd_bins <= 100 &&
              c.selfcal_pdf_bins >= 2 && c.selfcal_pdf_bins <= 200 &&
              c.selfcal_min_count > c.selfcal_pdf_bins))
            throw std::runtime_error("Invalid self-calibration FD settings");
    }
}

// ==========================================
// Function: validate_fit_config
// Method: Check the fit selection, physical parameter domain and sampling bounds.
// ==========================================
void validate_fit_config(const Config &c) {
    const auto &range = c.fit_range;
    if (range.low.value_or(0) < 0 || (range.high && *range.high <= range.low.value_or(0)))
        throw std::runtime_error("Require 0 <= fit.radius-min < fit.radius-max in comoving Mpc/h");
    if (c.hartlap_count != "regions" && c.hartlap_count != "active" && c.hartlap_count != "kish")
        throw std::runtime_error("fit.hartlap-count must be regions, active or kish");
    if (c.random_covariance != "legacy" && c.random_covariance != "separate")
        throw std::runtime_error("fit.random-covariance must be legacy or separate");
    if (c.boost_mode != "off" && c.boost_mode != "diagnostic" &&
            c.boost_mode != "count" && c.boost_mode != "external")
        throw std::runtime_error("fit.boost-mode must be off, diagnostic, count or external");
    if (c.stage == Stage::all && c.boost_mode != "off" && !c.random_catalog.enabled)
        throw std::runtime_error("Boost requires random_catalog.enabled=true");
    if (c.stage == Stage::all && (c.boost_mode == "count" || c.boost_mode == "external") &&
            !c.random_catalog.jackknife)
        throw std::runtime_error("Boost " + c.boost_mode + " requires random_catalog.jackknife=true");
    if (c.boost_mode == "external" && c.boost_response_file.empty())
        throw std::runtime_error("Boost external requires fit.boost-response-file");
    if (c.halofit_version != "original" && c.halofit_version != "takahashi" && c.halofit_version != "mead2020")
        throw std::runtime_error("fit.halofit-version must be original, takahashi or mead2020");
    if (c.stage == Stage::diagnose) return;
    if (c.rsig_prior != "rs" && c.rsig_prior != "r180m")
        throw std::runtime_error("fit.rsig-prior must be rs or r180m");
    if (!(c.offset_cutoff_sigma > 0))
        throw std::runtime_error("fit.offset-cutoff-sigma must be positive");
    constexpr const char *names[] = {"logm", "c", "fcen", "rsig", "bh"};
    for (std::size_t i = 0; i < c.prior_min.size(); ++i)
        if (!(c.prior_min[i] < c.prior_max[i]))
            throw std::runtime_error(std::string("fit.prior-") + names[i] + "-min must be below its maximum");
    if (c.prior_min[1] <= 0 || c.prior_min[2] < 0 || c.prior_max[2] > 1 ||
        c.prior_min[3] < 0 || c.prior_min[4] < 0)
        throw std::runtime_error("Require positive c bounds, fcen within [0,1] and nonnegative rsig and bh bounds");
    if (c.reduced_shear_order < 0 || c.reduced_shear_order > 2 ||
        !(c.reduced_shear_max_kappa > 0 && c.reduced_shear_max_kappa <= 0.3) ||
        !(c.reduced_shear_max_tail > 0 && c.reduced_shear_max_tail <= 0.01))
        throw std::runtime_error("Use reduced-shear-order=0, 1 or 2, 0 < reduced-shear-max-kappa <= 0.3 "
                                 "and 0 < reduced-shear-max-tail <= 0.01 in [fit]");
    if (c.fit_walkers < 10 || c.fit_walkers % 2 || c.fit_steps <= c.fit_burn ||
        c.fit_burn < 0 || c.fit_ensembles < 1 || c.fit_seed < 0)
        throw std::runtime_error("Invalid MCMC settings: use >=10 even walkers and steps > burn-in");
    if (c.fit_profile_draws < 1)
        throw std::runtime_error("fit.profile-draws must be positive");
    const auto chain_values = static_cast<long double>(c.fit_walkers) *
                              (c.fit_steps - c.fit_burn) * c.fit_ensembles * 6;
    if (chain_values > std::numeric_limits<int>::max())
        throw std::runtime_error("MCMC chain exceeds MPI count limits");
}

// ==========================================
// Function: resolve_outputs
// Method: Resolve stage outputs and reject collisions with other products.
// ==========================================
void resolve_outputs(Config &c, int rank) {
    using bcg::fs::path;
    const path output(c.output), directory(c.output_dir);
    if (output.filename().empty() || output.filename() == "." || output.filename() == "..")
        throw std::runtime_error("run.output must name an ESD file");
    if (!directory.empty() && output.has_parent_path())
        throw std::runtime_error("run.output must be a filename when run.output-dir is set");

    const path result_root = directory.empty() ? output.parent_path() : directory;
    const path measurement_dir = result_root / "measurement";
    const auto filename = output.filename();
    const auto stem = output.stem().string();
    if (filename == "measurement" || filename == "fit")
        throw std::runtime_error("run.output conflicts with a stage directory: " + filename.string());
    c.output = (result_root / filename).string();
    c.measurement_output = (measurement_dir / (stem + "_measurement.bin")).string();
    c.fit_archive = (result_root / "fit" / stem).string();

    const bool measures = c.stage == Stage::all || c.stage == Stage::measure;
    const bool renders = c.stage == Stage::all || c.stage == Stage::pull;
    if (measures) {
        if (c.photoz.enabled) {
            const auto base = (measurement_dir / (stem + "_photoz_")).string();
            c.photoz.coverage_path = base + "coverage.dat";
            c.photoz.weights_path = base + "weights.dat";
            c.photoz.kernel_path = base + "kernel.dat";
            if (c.photoz.save_support) c.photoz.support_path = base + "support.dat";
        }
        c.group_info_output = (measurement_dir / "group_info.dat").string();
        c.lens_bins_output = (measurement_dir / (stem + "_lens_bins.dat")).string();
        c.jackknife_regions_output = (measurement_dir / (stem + "_jackknife_regions.dat")).string();
        if (c.self_calibrate) c.fd_points_output = (measurement_dir / (stem + "_fd_points.dat")).string();
        if (!c.cache.empty() && c.center != bcg::Center::bcg) {
            const path cache(c.cache);
            c.cache = (cache.parent_path() / (cache.stem().string() + "_" +
                       bcg::center_name(c.center) + cache.extension().string())).string();
        }
        if (c.scratch_dir.empty())
            c.scratch_dir = bcg::fs::absolute(result_root / ".bcg_scratch").string();
    }
    if (renders) {
        const auto plot_base = (result_root / stem).string();
        c.fit_plot = c.fit_plot.empty() ? plot_base + "_fit.png" : (directory / c.fit_plot).string();
        c.posterior_plot = plot_base + "_posterior.png";
        c.fd_plot = plot_base + "_fd.png";
        if (path(c.fit_plot).extension() != ".png")
            throw std::runtime_error("Plot output must end in .png: " + c.fit_plot);
    }

    if (rank == 0) {
        const auto canonical = [](const std::string &file) {
            return bcg::fs::weakly_canonical(bcg::fs::absolute(file)).string();
        };
        std::unordered_set<std::string> paths{canonical(c.measurement_output), canonical(c.fit_archive)};
        const auto require_distinct = [&](const std::string &file) {
            if (!file.empty() && !paths.insert(canonical(file)).second)
                throw std::runtime_error("Each output must have a distinct path: " + file);
        };
        if (renders) {
            require_distinct(c.output);
            require_distinct(c.fit_plot);
            require_distinct(c.posterior_plot);
        }
        if (measures) {
            if (c.group_entry == bcg::GroupEntry::file) require_distinct(c.group_file);
            if (!renders) require_distinct(c.output);
            require_distinct(c.cache);
            if (c.photoz.enabled) {
                require_distinct(c.photoz.lens.path);
                require_distinct(c.photoz.source.path);
                require_distinct(c.photoz.coverage_path);
                require_distinct(c.photoz.weights_path);
                require_distinct(c.photoz.kernel_path);
                if (c.photoz.save_support) require_distinct(c.photoz.support_path);
            }
            require_distinct(c.fd_points_output);
            require_distinct(c.group_info_output);
            require_distinct(c.lens_bins_output);
            require_distinct(c.jackknife_regions_output);
        }
    }
}
} // namespace

// ==========================================
// Function: load_config
// Method: Read the supplied INI or the default file on rank zero and broadcast its text.
// ==========================================
Config load_config(const char *ini_path, MPI_Comm comm, const char *stage_override) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::string text;
    if (rank == 0) {
        const std::string path = ini_path ? ini_path : defaults::ini_name;
        if (!bcg::fs::is_regular_file(path))
            throw std::runtime_error("Missing or invalid INI: " + path);
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open INI: " + path);
        std::ostringstream contents;
        contents << in.rdbuf();
        if (in.bad() || contents.bad()) throw std::runtime_error("Cannot read INI: " + path);
        text = std::move(contents).str();
        std::cout << "INI overrides: " << path << std::endl;
        if (text.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("INI exceeds MPI broadcast limit");
    }
    int size = static_cast<int>(text.size());
    MPI_Bcast(&size, 1, MPI_INT, 0, comm);
    if (rank != 0) text.resize(static_cast<std::size_t>(size));
    MPI_Bcast(text.data(), size, MPI_CHAR, 0, comm);
    Config cfg;
    apply_ini(cfg, text);
    if (stage_override) cfg.stage = parse_stage(stage_override);
    const auto &pz = cfg.photoz;
    if (pz.enabled && cfg.stage != Stage::pull) {
        if ((pz.mode != "diagnose" && pz.mode != "apply") || pz.method != "rake" ||
            (pz.selection != "unknown" && pz.selection != "verified" && pz.selection != "biased") ||
            pz.passes < 1 || pz.passes > 100 || !(pz.min_coverage > 0 && pz.min_coverage <= 1) ||
            pz.min_lens < 1 || pz.min_source < 1)
            throw std::runtime_error("Invalid [photoz_calibration] mode, selection, method, passes or thresholds");
        if (cfg.stage == Stage::measure || cfg.stage == Stage::all) {
            for (auto table : {&pz.lens, &pz.source}) {
                if (table->path.empty() || (table->min_z && table->max_z && *table->min_z >= *table->max_z) ||
                    (table->min_mag && table->max_mag && *table->min_mag >= *table->max_mag))
                    throw std::runtime_error("Photo-z calibration requires two paths and valid selection bounds");
            }
        }
    }
    if (cfg.jackknife_max_failed < 0)
        throw std::runtime_error("measurement.jackknife-max-failed must be nonnegative");
    if (cfg.stage == Stage::measure || cfg.stage == Stage::all) validate_measurement_config(cfg);
    if (cfg.stage == Stage::fit || cfg.stage == Stage::all || cfg.stage == Stage::diagnose) validate_fit_config(cfg);
    resolve_outputs(cfg, rank);
    // Read each external calibration once. All ranks must evaluate the same posterior.
    if (cfg.stage == Stage::fit || cfg.stage == Stage::all || cfg.stage == Stage::diagnose) {
        auto share = [rank,comm](const std::string &file, std::string &data) {
            if (!rank) {
                std::ifstream in(file);
                if (!in) throw std::runtime_error("Cannot open calibration table: " + file);
                std::ostringstream stream;
                stream << in.rdbuf();
                data = stream.str();
                if (in.bad() || data.empty() || data.find(char(0)) != std::string::npos || data.size() > 8*1024*1024)
                    throw std::runtime_error("Invalid or oversized calibration table: " + file);
            }
            int n = static_cast<int>(data.size());
            MPI_Bcast(&n,1,MPI_INT,0,comm);
            data.resize(n);
            MPI_Bcast(data.data(),n,MPI_CHAR,0,comm);
        };
        if (cfg.stage != Stage::diagnose) {
            if (cfg.concentration_prior != "off") share(cfg.concentration_prior, cfg.concentration_json);
            if (cfg.halo_bias_prior != "off") share(cfg.halo_bias_prior, cfg.bias_json);
        }
        if (cfg.boost_mode == "external") share(cfg.boost_response_file, cfg.boost_json);
    }
    return cfg;
}
} // namespace bcg_esd
