# Quick start

## 1. Prepare the input lists

The default input is a [single group table](INPUTS.md#single-group-table) plus a list of shear catalogs. The example below selects `list` mode for a numbered list of Group, Galaxy, and Member catalogs. Use the same column order in all files of a given type. The lens column defaults match DR9. [Input formats](INPUTS.md)

## 2. Create the run configuration

Save a configuration file such as `esd.ini`. The example below uses the minimal shear header with `ra dec zphot` followed by the seven shear fields and `SNR_F`. Match the configured header names to your files. [Shear header example](INPUTS.md#shear-catalogs)

```ini
[run]
group-entry = list
group-list = group_catalogs.list
shear-list = shear_catalogs.list
output-dir = results
output = ESD_results.dat

[measurement]
center = bcg

[external_columns]
ext-ra = `ra`
ext-dec = `dec`
ext-zp = `zphot`

[shear_columns]
int-g1 = `g1`, 4
int-g2 = 5
int-de = `de`
int-h1 = `h1`
int-h2 = `h2`
int-gf1 = `gf1`
int-gf2 = `gf2`
int-SNR_F = `SNR_F`
```

Omitted settings use their defaults. For a different three-table layout, set positions in `[group_columns]`, `[galaxy_columns]`, and `[member_columns]`. The default group sample has redshifts from `0.3` up to but excluding `0.4` and catalog log masses from `13.0` up to but excluding `13.2`. Set `z-min`, `z-max`, `logm-min`, and `logm-max` in `[measurement]` to choose another sample. Set `[calibration] fd-corrected = true` if field distortion was already removed from the input shear values. [Lens column settings](CONFIGURATION.md#group-galaxy-and-member-columns)

The default measurement uses 20 radial bins from `0.05` to `50.0` comoving Mpc divided by `h`, with automatic calibration enabled. Source cuts default to disabled. The full INI example enables explicit quality thresholds. [Full INI example](../code/esd.example.ini) · [Configuration guide](CONFIGURATION.md)

## 3. Launch the program

If you need to build the program, activate the C++17, MPI, and Python environments provided for your system. The Python environment needs NumPy, SciPy 1.12 or later, Matplotlib, CAMB, and emcee. Build from the repository or extracted archive root.

```sh
make -C code
```

The build uses `mpicxx` and `python3-config` from `PATH`. On Linux, it can pin `libstdc++.so.6` from the selected Python environment. It looks for `patchelf` in `PATH`, that environment, and Conda base. [C++ runtime selection](../dev/README.md#build-and-runtime)

Launch from the run directory and pass the path to your INI file. Use your allocated task count and the path to your build. On Slurm, use `$SLURM_NTASKS` for the task count.

```sh
mpirun -np "$SLURM_NTASKS" /path/to/FQ_GGLens/code/esd_bcg_mpi "/path/to/esd.ini"
```

Omit the INI argument to use `esd.ini` in the launch directory. Relative paths inside the INI start from the launch directory.

With the example settings, the stage archives go in `results/measurement/` and `results/fit/`. The final ESD figure, ESD table and posterior figure go in `results/`. Use a distinct `output` name or `output-dir` for each sample or fit you want to keep. [Result files](RESULTS.md)

## 4. Run the stages separately

Use `--stage` to override `[run] stage` for a launch. The fit command reads the measurement snapshot. The pull command reads both archives and can be rerun when the catalogs are offline. It needs NumPy and Matplotlib.

```sh
mpirun -np "$SLURM_NTASKS" /path/to/FQ_GGLens/code/esd_bcg_mpi --stage measure "/path/to/esd.ini"
mpirun -np "$SLURM_NTASKS" /path/to/FQ_GGLens/code/esd_bcg_mpi --stage fit "/path/to/esd.ini"
mpirun -np 1 /path/to/FQ_GGLens/code/esd_bcg_mpi --stage pull "/path/to/esd.ini"
```

To reuse the measurement in another output directory, make a fit-only INI and launch it with the same executable.

```ini
[run]
stage = fit
output-dir = refits/bcg-equal

[measurement]
jackknife-weight = equal

[fit]
input = results/measurement/ESD_results_measurement.bin
```

This fit gives each jackknife sky region equal weight. To compare the pair-weighted covariance, set `jackknife-weight = pair` and `output-dir = refits/bcg-pair`, keeping the same `input`. Both fits use the same ESD and deleted-region estimates. Each fit records its weighting and snapshot location for `pull`. [Fit input settings](CONFIGURATION.md#fit-and-figure)
