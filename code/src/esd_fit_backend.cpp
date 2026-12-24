#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <cstring>

#include "esd_fit_backend.hpp"
#include "esd_nfw_source.inc"
#include "esd_reduced_shear_source.inc"
#include "esd_two_halo_source.inc"
#include "esd_plot_source.inc"
#include "esd_archive_source.inc"
#include "esd_systematics_source.inc"
#include "esd_profiles_source.inc"
#include "esd_sampler_source.inc"
#include "esd_fit_source.inc"

namespace bcg_esd {
namespace {
using Object = std::unique_ptr<PyObject, decltype(&Py_DecRef)>;

// ==========================================
// Function: checked
// Method: Adopt a Python result and print the traceback on failure.
// ==========================================
Object checked(PyObject *raw) {
    if (!raw) {
        PyErr_Print();
        throw std::runtime_error("Embedded ESD Python stage failed; see traceback");
    }
    return Object(raw, &Py_DecRef);
}

// ==========================================
// Function: load_module
// Method: Import a compiled-in Python module by name for normal intra-library imports.
// ==========================================
Object load_module(const char *name, const char *source) {
    auto module = checked(PyModule_New(name));
    if (PyDict_SetItemString(PyImport_GetModuleDict(), name, module.get()) != 0)
        checked(nullptr);
    auto code = checked(Py_CompileString(source, name, Py_file_input));
    auto *globals = PyModule_GetDict(module.get());
    if (PyDict_SetItemString(globals, "__builtins__", PyEval_GetBuiltins()) != 0)
        checked(nullptr);
    checked(PyEval_EvalCode(code.get(), globals, globals));
    return module;
}

// ==========================================
// Function: doubles
// Method: Unpack a contiguous native float64 buffer into MPI storage.
// ==========================================
std::vector<double> doubles(PyObject *bytes) {
    char *buffer = nullptr;
    Py_ssize_t size = 0;
    if (PyBytes_AsStringAndSize(bytes, &buffer, &size) != 0) checked(nullptr);
    if (size % sizeof(double)) throw std::runtime_error("Misaligned fitter float64 buffer");
    std::vector<double> values(size / sizeof(double));
    std::memcpy(values.data(), buffer, size);
    return values;
}

// ==========================================
// Function: packed
// Method: Give NumPy a byte buffer without building a separate object per sample.
// ==========================================
Object packed(const std::vector<double> &values) {
    return checked(PyBytes_FromStringAndSize(reinterpret_cast<const char *>(values.data()),
                                            values.size()*sizeof(double)));
}

// ==========================================
// Function: as_list
// Method: Transfer the small radial and covariance arrays as numeric sequences.
// ==========================================
Object as_list(const std::vector<double> &values) {
    auto list = checked(PyList_New(values.size()));
    for (std::size_t i = 0; i < values.size(); ++i)
        PyList_SET_ITEM(list.get(), i, checked(PyFloat_FromDouble(values[i])).release());
    return list;
}

Object radius_selection(const FitInput &input) {
    const auto &range = input.fit_range;
    auto low = checked(range.low ? PyFloat_FromDouble(*range.low) : Py_NewRef(Py_None));
    auto high = checked(range.high ? PyFloat_FromDouble(*range.high) : Py_NewRef(Py_None));
    return checked(Py_BuildValue("{s:O,s:O}", "requested_min", low.get(), "requested_max", high.get()));
}

// ==========================================
// Transfer selections by index. External calibration files are never reread by pull.
Object audit_data(const FitInput &input) {
    const auto rows = packed(input.audit), cross = packed(input.cross_matrix);
    const auto boost = packed(input.boost_replicas), signal = packed(input.signal_replicas);
    const auto nz = as_list(input.nz);
    const auto parents = packed(input.parent_counts), removed = packed(input.removed), status = packed(input.pdf_status);
    const auto range = radius_selection(input);
    return checked(Py_BuildValue("{s:O,s:O,s:O,s:O,s:O,s:K,s:d,s:s,s:s,s:i,s:O,s:O,s:O,s:s,s:s,s:i,s:O}",
        "rows",rows.get(), "cross",cross.get(), "boost",boost.get(), "signal",signal.get(), "nz",nz.get(),
        "measurement_id",static_cast<unsigned long long>(input.measurement_id), "pixel_scale",input.pixel_scale,
        "weight",weight_name(input.weight), "random_covariance",input.separate ? "separate" : "legacy",
        "max_failed",input.jackknife_max_failed, "parents",parents.get(), "removed",removed.get(),
        "status",status.get(), "random_mode",input.random_mode.c_str(),
        "selfcal_weight",input.calibration_weight.c_str(), "regions", input.metadata.sample.regions,
        "radius_selection",range.get()));
}

Object selected_bins(const FitInput &input) {
    auto bins = checked(PyList_New(input.bins.size()));
    for (std::size_t i = 0; i < input.bins.size(); ++i)
        PyList_SET_ITEM(bins.get(), i, checked(PyLong_FromLong(input.bins[i]+1)).release());
    return bins;
}

// ==========================================
// Class: Interpreter
// Method: Use the linked CPython installation and leave MPI signal handling in C++.
// ==========================================
class Interpreter {
public:
    Interpreter() {
        PyConfig config;
        PyConfig_InitIsolatedConfig(&config);
        config.install_signal_handlers = 0;
        config.write_bytecode = 0;
        auto status = PyConfig_SetBytesString(&config, &config.program_name, FQ_ESD_PYTHON);
        if (!PyStatus_Exception(status)) status = Py_InitializeFromConfig(&config);
        const bool failed = PyStatus_Exception(status);
        const std::string message = failed && status.err_msg ? status.err_msg : "unknown error";
        PyConfig_Clear(&config);
        if (failed) throw std::runtime_error("Cannot initialize embedded Python: " + message);
    }

    ~Interpreter() { Py_FinalizeEx(); }
};
} // namespace

struct FitBackend::Runtime {
    Interpreter python;
    Object module{nullptr, &Py_DecRef};
    Object problem{nullptr, &Py_DecRef};
    Object options{nullptr, &Py_DecRef};
    Object systematics{nullptr, &Py_DecRef};
    std::string halofit;
};

// ==========================================
// Function: FitBackend
// Method: Load the compiled-in model and use an optional isolated dependency path.
// ==========================================
FitBackend::FitBackend(const Config &cfg) : runtime_(std::make_unique<Runtime>()) {
    if (!cfg.fit_python_path.empty()) {
        auto path = checked(PyUnicode_DecodeFSDefault(cfg.fit_python_path.c_str()));
        if (PyList_Insert(PySys_GetObject("path"), 0, path.get()) != 0) checked(nullptr);
    }
    runtime_->systematics = load_module("esd_systematics", esd_systematics_source);
    runtime_->halofit = cfg.halofit_version;
    runtime_->options = checked(Py_BuildValue("{s:s,s:s,s:s,s:s,s:s,s:O,s:O,s:s}",
        "concentration",cfg.concentration_json.c_str(), "halo_bias",cfg.bias_json.c_str(),
        "boost_json",cfg.boost_json.c_str(), "boost_mode",cfg.boost_mode.c_str(),
        "hartlap_count",cfg.hartlap_count.c_str(), "hartlap_enabled",cfg.hartlap_correction ? Py_True : Py_False,
        "cross_null_test",cfg.cross_null_test ? Py_True : Py_False, "halofit_version",cfg.halofit_version.c_str()));
    if (cfg.stage == Stage::diagnose) return;
    load_module("esd_archive", esd_archive_source);
    load_module("esd_nfw", esd_nfw_source);
    load_module("esd_profiles", esd_profiles_source);
    if (cfg.stage != Stage::pull) {
        load_module("esd_two_halo", esd_two_halo_source);
        load_module("esd_reduced_shear", esd_reduced_shear_source);
        const auto lower = as_list({cfg.prior_min.begin(), cfg.prior_min.end()});
        const auto upper = as_list({cfg.prior_max.begin(), cfg.prior_max.end()});
        const auto fit = checked(Py_BuildValue("{s:O,s:O,s:s,s:O,s:d}",
            "prior_min", lower.get(), "prior_max", upper.get(), "rsig_prior", cfg.rsig_prior.c_str(),
            "offset_truncated", cfg.offset_truncated ? Py_True : Py_False,
            "offset_cutoff_sigma", cfg.offset_cutoff_sigma));
        if (PyDict_Update(runtime_->options.get(), fit.get()) != 0) checked(nullptr);
        load_module("esd_sampler", esd_sampler_source);
        runtime_->module = load_module("esd_fit", esd_fit_source);
    }
}

FitBackend::~FitBackend() = default;

// ==========================================
// Function: correlation
// Method: Generate the nonlinear matter correlation once for the whole stack.
// ==========================================
std::vector<double> FitBackend::correlation(const FitInput::Metadata &metadata) {
    const auto &c = metadata.cosmology;
    auto corr = checked(PyObject_CallMethod(runtime_->module.get(), "nonlinear_correlation", "ddddddds",
                                           c.omega_m, c.h, c.omega_b_h2, c.spectral_index,
                                           c.sigma8, c.neutrino_mass, metadata.sample.redshift, runtime_->halofit.c_str()));
    return doubles(corr.get());
}

// ==========================================
// Function: setup
// Method: Provide the measurement and covariance arrays directly to the likelihood.
// ==========================================
void FitBackend::setup(const FitInput &input, const std::vector<double> &corr) {
    const auto radius = as_list(input.radius);
    const auto measured = as_list(input.measured);
    const auto covariance = as_list(input.covariance);
    const auto data = packed(corr);
    const auto response = as_list(input.reduced_shear_response);
    const auto response_noise = as_list(input.reduced_shear_noise);
    const auto bins = selected_bins(input);
    if (!input.photoz_kernel.empty()) {
        const auto kernel = as_list(input.photoz_kernel);
        if (PyDict_SetItemString(runtime_->options.get(),"photoz_kernel",kernel.get()) != 0) checked(nullptr);
    }
    runtime_->problem = checked(PyObject_CallMethod(runtime_->module.get(), "FitProblem", "OOOddOOOidddOdKOdd",
                               radius.get(), measured.get(), covariance.get(),
                               input.metadata.sample.stellar_mass, input.metadata.cosmology.omega_m, data.get(),
                               response.get(), response_noise.get(), input.reduced_shear_order,
                               input.reduced_shear_max_kappa, input.reduced_shear_max_tail, input.hartlap_factor,
                               runtime_->options.get(), input.metadata.sample.redshift,
                               static_cast<unsigned long long>(input.measurement_id), bins.get(),
                               input.metadata.cosmology.h, input.metadata.cosmology.sigma8));
}

// ==========================================
// Function: sample
// Method: Run one independent ensemble on the current rank, retaining post-burn draws.
// ==========================================
FitChain FitBackend::sample(const Config &cfg, int ensemble) {
    auto result = checked(PyObject_CallMethod(runtime_->module.get(), "sample_ensemble", "Oiiiii",
                                              runtime_->problem.get(), cfg.fit_walkers, cfg.fit_steps,
                                              cfg.fit_burn, cfg.fit_seed, ensemble));
    return {doubles(PyTuple_GetItem(result.get(), 0)), doubles(PyTuple_GetItem(result.get(), 1))};
}

// ==========================================
// Function: finish
// Method: Publish the complete retained chain and curve draws for a later pull.
// ==========================================
void FitBackend::finish(const FitChain &chain, const Config &cfg, const FitInput &input) {
    const auto samples = packed(chain.samples);
    const auto stats = packed(chain.diagnostics);
    const auto shape = checked(Py_BuildValue("(iii)", cfg.fit_ensembles,
                                            cfg.fit_steps - cfg.fit_burn, cfg.fit_walkers));
    const auto source = checked(PyUnicode_DecodeFSDefault(input.measurement_path.c_str()));
    const auto archive = checked(PyUnicode_DecodeFSDefault(cfg.fit_archive.c_str()));
    const auto neff = input.pair_min_neff ? checked(PyFloat_FromDouble(*input.pair_min_neff))
                                         : Object(nullptr, &Py_DecRef);
    const auto hartlap = checked(Py_BuildValue("{s:O,s:d,s:d,s:i,s:O,s:s,s:(ddd)}",
        "enabled", input.hartlap_correction ? Py_True : Py_False, "factor", input.hartlap_factor,
        "regions_used", input.hartlap_regions, "n_bins", static_cast<int>(input.bins.size()),
        "pair_min_neff", neff ? neff.get() : Py_None, "count", cfg.hartlap_count.c_str(),
        "minima", input.count_minima[0], input.count_minima[1], input.count_minima[2]));
    const auto context = checked(Py_BuildValue("{s:K,s:O,s:i,s:i,s:i,s:s,s:i,s:i,s:O}",
        "measurement_id", static_cast<unsigned long long>(input.measurement_id),
        "measurement_path", source.get(), "burn_in", cfg.fit_burn,
        "profile_draws", cfg.fit_profile_draws, "seed", cfg.fit_seed, "title", cfg.plot_title.c_str(),
        "jackknife_weight", static_cast<int>(input.weight), "jackknife_max_failed", input.jackknife_max_failed,
        "hartlap", hartlap.get()));
    const auto range = radius_selection(input), bins = selected_bins(input);
    if (PyDict_SetItemString(range.get(), "bins", bins.get()) != 0 ||
        PyDict_SetItemString(context.get(), "radius_selection", range.get()) != 0 ||
        PyDict_SetItemString(context.get(),"separate",input.separate ? Py_True : Py_False) != 0)
        checked(nullptr);
    checked(PyObject_CallMethod(runtime_->module.get(), "finish_fit", "OOOOOO",
                               runtime_->problem.get(), samples.get(), stats.get(),
                               shape.get(), archive.get(), context.get()));
}

// ==========================================
// Function: diagnose
// Method: Rebuild both covariances without loading CAMB or starting a sampler.
// ==========================================
void FitBackend::diagnose(const Config &cfg, const FitInput &input) {
    const auto audit = audit_data(input);
    const auto cov = as_list(input.covariance);
    const auto bins = selected_bins(input);
    checked(PyObject_CallMethod(runtime_->systematics.get(), "diagnose", "ssOOOO",
        cfg.output.c_str(),input.measurement_path.c_str(),audit.get(),cov.get(),runtime_->options.get(),bins.get()));
}

// ==========================================
// Function: pull
// Method: Rebuild the archived fit's plot inputs and publish the final products.
// ==========================================
void FitBackend::pull(const Config &cfg) {
    const auto plot = load_module("esd_plot", esd_plot_source);
    const auto archive = checked(PyUnicode_DecodeFSDefault(cfg.fit_archive.c_str()));
    const auto opened = checked(PyObject_CallMethod(plot.get(), "open_saved_fit", "O", archive.get()));
    const auto source = checked(PyUnicode_EncodeFSDefault(PyTuple_GetItem(opened.get(), 1)));
    const auto measurement_id = PyLong_AsUnsignedLongLong(PyTuple_GetItem(opened.get(), 2));
    const auto weight = static_cast<JackknifeWeight>(PyLong_AsLong(PyTuple_GetItem(opened.get(), 3)));
    const auto max_failed = PyLong_AsLong(PyTuple_GetItem(opened.get(), 4));
    const bool separate = PyObject_IsTrue(PyTuple_GetItem(opened.get(), 5));
    FitRange range;
    auto *low = PyTuple_GetItem(opened.get(), 6), *high = PyTuple_GetItem(opened.get(), 7);
    if (low && low != Py_None) range.low = PyFloat_AsDouble(low);
    if (high && high != Py_None) range.high = PyFloat_AsDouble(high);
    const bool count_boost = PyObject_IsTrue(PyTuple_GetItem(opened.get(), 8));
    if (PyErr_Occurred()) checked(nullptr);
    if (max_failed < 0 || max_failed > std::numeric_limits<int>::max())
        throw std::runtime_error("Invalid fit archive jackknife_max_failed");
    const auto data = load_pull_input(cfg, PyBytes_AS_STRING(source.get()), measurement_id, weight,
                                      static_cast<int>(max_failed), separate, range, count_boost);
    const auto &input = data.fit;
    const auto radius = as_list(input.radius);
    const auto measured = as_list(input.measured);
    const auto covariance = as_list(input.covariance);
    const auto table = checked(PyBytes_FromStringAndSize(data.esd_table.data(), data.esd_table.size()));
    const auto export_table = checked(PyUnicode_DecodeFSDefault(cfg.output.c_str()));
    const auto export_esd = checked(PyUnicode_DecodeFSDefault(cfg.fit_plot.c_str()));
    const auto export_posterior = checked(PyUnicode_DecodeFSDefault(cfg.posterior_plot.c_str()));
    const auto paths = checked(Py_BuildValue("{s:O,s:O,s:O}", "table", export_table.get(),
                                           "esd", export_esd.get(), "posterior", export_posterior.get()));
    const auto context = checked(Py_BuildValue("{s:s,s:s,s:d,s:d,s:s}", "title", cfg.plot_title.c_str(),
        "center", bcg::center_name(input.metadata.center), "stellar_mass", input.metadata.sample.stellar_mass,
        "omega_m", input.metadata.cosmology.omega_m,
        "jackknife_failed_summary", input.jackknife_failed_summary.c_str()));
    auto audit = audit_data(input);
    const auto snapshot = checked(PyUnicode_DecodeFSDefault(input.measurement_path.c_str()));
    if (PyDict_SetItemString(context.get(), "audit", audit.get()) != 0 ||
        PyDict_SetItemString(context.get(), "snapshot", snapshot.get()) != 0) checked(nullptr);
    const auto &fd = data.fd;
    if (!fd.output.empty()) {
        const auto first = as_list(fd.points[0]), second = as_list(fd.points[1]);
        const auto output = checked(PyUnicode_DecodeFSDefault(fd.output.c_str()));
        const auto &cal = fd.calibration;
        const auto &a = fd.fits[0], &b = fd.fits[1];
        const auto settings = checked(Py_BuildValue("{s:(OO),s:((dd)(dd)),s:d,s:((dddi)(dddi))}",
            "points", first.get(), second.get(), "calibration", cal.m1, cal.c1, cal.m2, cal.c2, "limit", fd.limit,
            "statistics", a.sigma_m, a.sigma_c, a.chi2, a.count-2, b.sigma_m, b.sigma_c, b.chi2, b.count-2));
        if (PyDict_SetItemString(paths.get(), "fd", output.get()) != 0 ||
            PyDict_SetItemString(context.get(), "fd", settings.get()) != 0)
            checked(nullptr);
    }
    checked(PyObject_CallMethod(plot.get(), "publish_saved_fit", "OOOOOOO", PyTuple_GetItem(opened.get(), 0),
                               paths.get(), radius.get(), measured.get(), covariance.get(), context.get(), table.get()));
}
} // namespace bcg_esd
