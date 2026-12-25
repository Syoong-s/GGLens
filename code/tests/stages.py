"""Check independent stages, both jackknife covariances and exact archive recovery."""

import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "script"))

from esd_archive import CurveArchive, load_fit, save_fit
from esd_plot import posterior_percentiles
from esd_profiles import plot_profiles, restore_draws, split_one_halo, stellar_profile
from multi_esd import load_esd


COSMOLOGY = """\
omega-m = 0.28
h = 0.7
"""

CATALOG_SETTINGS = f"""\
group-entry = list
group-list = inputs/groups.list
shear-list = inputs/shear.list
memory-mb = 64
[measurement]
logm-max = 14.2
reduced-shear-response = true
r-min = 0.2
r-max = 25.6
n-r-bins = 7
n-jack = 12
{COSMOLOGY}[external_columns]
ext-ra = `ra`
ext-dec = `dec`
ext-zp = `zp`
[shear_columns]
int-g1 = `g1`
int-g2 = `g2`
int-de = `de`
int-h1 = `h1`
int-h2 = `h2`
int-gf1 = `gf1`
int-gf2 = `gf2`
[calibration]
self-calibrate = false
"""

FIT_SETTINGS = f"""\
[fit]
walkers = 12
steps = 12
burn-in = 4
ensembles = 2
profile-draws = 16
python-path = {os.environ.get('FQ_GGLENS_TEST_PYTHON_PATH', '')}
"""


def write_inputs(path):
    path.mkdir()
    (path / "groups.list").write_text("# group_cat galaxy_cat member_cat\n1\ngroups.dat\ngalaxies.dat\nmembers.dat\n")
    (path / "shear.list").write_text("sources0.dat\nsources1.dat\n")
    groups, galaxies, members = [], [], []
    header = "# ra dec zp g1 g2 de h1 h2 gf1 gf2"
    sources = [[header], [header]]
    rng = np.random.default_rng(2485)
    for identifier, ra in enumerate(np.arange(10, 360, 22.5), 1):
        groups.append(f"{identifier} 1 0 0 0.35 13.5")
        galaxies.append(f"{identifier} {ra} 0 0 0 1 0 0 0 11 0 0 0 0 1")
        members.append(f"{identifier} {identifier} 1")
        for radial_bin in (0, 1, 3, 4, 5, 6):
            radius = 0.2 * 2**(radial_bin + 0.5)
            offsets = rng.uniform(0.9, 1.1, 96)
            noise1, noise2 = rng.normal(0, 0.04, (2, 96))
            for offset, g1, g2 in zip(offsets, noise1, noise2):
                source_ra = (ra + np.rad2deg(offset * radius / 1000)) % 360
                sources[identifier % 2].append(f"{source_ra:.16g} 0 0.9 {g1:.16g} {g2:.16g} 1 0 0 0 0")
    for name, rows in zip(("groups", "galaxies", "members", "sources0", "sources1"),
                          (groups, galaxies, members, *sources)):
        (path / f"{name}.dat").write_text("\n".join(rows) + "\n")


def measurement_path(directory, name="sample"):
    return directory / "measurement" / f"{name}_measurement.bin"


# ==========================================
# Function: load_measurement
# Method: Decode test snapshot data and optional random measurements for independent comparison.
# ==========================================
def load_measurement(path, with_response=False, with_random=False):
    data = path.read_bytes()
    header = struct.Struct("<8s4I8d3q3I5d")
    (magic, version, center, n, regions, z, stellar_mass, *fields) = header.unpack_from(data)
    assert magic == b"FQESDMEA" and version in (3, 4, 5, 6, 7) and center == 0
    weight, = struct.unpack_from("<I", data, header.size)
    assert weight in (0, 1)
    groups = np.frombuffer(data, dtype="<u4", count=regions, offset=header.size + 4)
    offset = header.size + 4 + groups.nbytes
    edges = np.frombuffer(data, dtype="<f8", count=n + 1, offset=offset)
    offset += edges.nbytes
    row_type = np.dtype([("radius", "<f8"), ("count", "<i8"), ("tangential", "<f8"), ("cross", "<f8")])
    rows = np.frombuffer(data, dtype=row_type, count=n, offset=offset)
    replicas = np.frombuffer(data, dtype="<f8", count=2*n*regions, offset=offset + rows.nbytes)
    offset += rows.nbytes + replicas.nbytes
    record = np.dtype([("removed", "<i8", regions), ("status", "u1", (2, regions+1))])
    stats = np.frombuffer(data, dtype=record, count=n, offset=offset)
    offset += stats.nbytes
    response = []
    response_header = struct.Struct("<BBq8dI")
    names = ("beta1", "beta2", "beta_min", "beta_max", "information", "noise_information",
             "bandwidth_change", "response_change")
    for _ in range(n):
        status, flags, pilot_count, *values, bandwidth_count = response_header.unpack_from(data, offset)
        offset += response_header.size
        bandwidths = np.frombuffer(data, dtype="<f8", count=bandwidth_count, offset=offset)
        offset += bandwidths.nbytes
        coefficients = np.frombuffer(data, dtype="<f8", count=2*regions, offset=offset).reshape(2, regions)
        offset += coefficients.nbytes
        assert 0 <= status <= 7 and 0 <= flags <= 3 and pilot_count >= 0
        constant = flags & 1
        if status == 0:
            assert np.isfinite(values[:4]).all() and 0 < values[2] <= values[3]
            if constant:
                assert values[0] == values[2] == values[3]
                assert values[1] == values[0]**2
        response.append(dict(status=status, constant_beta=bool(constant), analytic_mean=bool(flags & 2),
                             pilot_count=pilot_count,
                             bandwidths=bandwidths, replicas=coefficients, **dict(zip(names, values))))
    if version >= 6:
        mode, pixel_scale = struct.unpack_from("<Id", data, offset)
        offset += 12
        if version == 7:
            offset += 2*struct.calcsize("<4dI")
        if mode & 3:
            offset += 8*regions + 22*8
        version = (3, 4, 5)[mode & 3]
    random_data = None
    if version in (4, 5):
        random_regions = regions if version == 4 else 0
        random_lenses, = struct.unpack_from("<q", data, offset)
        offset += 8
        random_type = np.dtype(row_type.descr + [("replicas", "<f8", (2, random_regions)),
                                                ("removed", "<i8", (random_regions,)),
                                                ("status", "u1", (2, random_regions+1))])
        random = np.frombuffer(data, dtype=random_type, count=n, offset=offset)
        offset += random.nbytes
        assert random_lenses > 0
        if random_regions:
            np.testing.assert_array_equal(random["removed"].sum(axis=1), random["count"])
        for c, name in enumerate(("tangential", "cross")):
            np.testing.assert_array_equal(random["status"][:, c, 0] == 0, np.isfinite(random[name]))
        np.testing.assert_array_equal(random["status"][:, :, 1:] == 0, np.isfinite(random["replicas"]))
        random_data = random_lenses, random
    assert len(data) == offset + 8
    np.testing.assert_array_equal(stats["removed"].sum(axis=1), rows["count"])
    replicas = replicas.reshape(2, n, regions)
    np.testing.assert_array_equal(stats["status"][:, :, 1:] == 0, np.isfinite(replicas.transpose(1, 0, 2)))
    result = groups, z, stellar_mass, fields, edges, rows, replicas, stats["removed"]
    if with_response:
        result += (response,)
    return (*result, random_data) if with_random else result


def repeat_lenses(inputs, prefix, copies, ra_step=0.0):
    lens_count = len((inputs / "groups.dat").read_text().splitlines())
    names = ("groups", "galaxies", "members")
    (inputs / f"{prefix}-groups.list").write_text(
        "# group_cat galaxy_cat member_cat\n1\n" + "".join(f"{prefix}-{name}.dat\n" for name in names)
    )
    for name in names:
        original = (inputs / f"{name}.dat").read_text()
        extra = []
        for copy in range(1, copies):
            for line in original.splitlines():
                row = line.split()
                row[0] = str(int(row[0]) + copy * lens_count)
                if name == "galaxies" and ra_step:
                    row[1] = str(float(row[1]) + copy * ra_step)
                elif name == "members":
                    row[1] = row[0]
                extra.append(" ".join(row) + "\n")
        (inputs / f"{prefix}-{name}.dat").write_text(original + "".join(extra))


def check_single_group(root, run):
    inputs = root / "inputs"
    ra = [row.split()[1] for row in (inputs / "galaxies.dat").read_text().splitlines()]
    (inputs / "one.dat").write_text("".join(
        f"{i} {a} 0 .35 13.5 {a} 0 11 {a} 0 {a} 0 5\n" for i, a in enumerate(ra, 1))
        + "99 10 0 .35 13.5 10 0 11 10 0 10 0 1\n")
    common = "[run]\noutput = sample.dat\noutput-dir = "
    # The single table does not carry the optional Galaxy photometry code.
    run("triple", common + "triple\n" + CATALOG_SETTINGS +
        "[galaxy_columns]\nphotometry-select = 0\n", "--stage", "measure")
    direct = CATALOG_SETTINGS.replace("group-entry = list", "group-entry = file\ngroup-file = inputs/one.dat")
    direct += """[group_file_columns]
fmt-header = false
grp-id = 1
grp-ra = 2
grp-dec = 3
grp-zp = 4
grp-log-halo-mass = 5
grp-bcg-ra = 6
grp-bcg-dec = 7
grp-log-stellar-mass = 8
grp-richness = 13
[cut]
cut-richness = [`grp-richness`, 5, null]
cut-source = [`ext-zp`, 0, 5]
"""
    run("single", common + "single\n" + direct, "--stage", "measure")
    assert measurement_path(root / "single").read_bytes() == measurement_path(root / "triple").read_bytes()
    catalog = direct.replace("[measurement]", "[measurement]\ncenter = group")
    run("group", common + "group\n" + catalog + FIT_SETTINGS)
    data = np.genfromtxt(root / "group/measurement/sample_lens_bins.dat", names=True)
    assert np.isnan(data["mean_stellar_mass"]).all() and np.isnan(data["pair_mean_stellar_mass"]).all()
    table = (root / "group/sample.dat").read_text()
    assert "# center=group " in table and "mean_Mstar_Msun_over_h=0.000" in table


def check_streamed_pairs(root, run):
    copies = 32
    repeat_lenses(root / "inputs", "streamed", copies)
    settings = CATALOG_SETTINGS.replace("inputs/groups.list", "inputs/streamed-groups.list").replace(
        "n-r-bins = 7", "n-r-bins = 1"
    )
    snapshots = []
    # The projected bin is just over 10 MiB, between the two cache limits.
    for memory in (64, 128):
        name = f"pairs-{memory}"
        config = settings.replace("memory-mb = 64", f"memory-mb = {memory}")
        run(name, f"[run]\nstage = measure\noutput-dir = {name}\noutput = sample.dat\n" + config)
        snapshots.append(measurement_path(root / name))
    assert snapshots[0].read_bytes() == snapshots[1].read_bytes()
    _, _, _, _, _, rows, replicas, _ = load_measurement(snapshots[0])
    assert rows["count"][0] == 16 * 6 * 96 * copies
    for snapshot in snapshots:
        data = np.genfromtxt(snapshot.with_name("sample_lens_bins.dat"), names=True)
        assert data["n_lens"] == 16 * copies and data["n_pair"] == rows["count"][0]
    assert np.isfinite(replicas).all()


# ==========================================
# Function: check_sparse_lens
# Method: Check sparse-bin labels and group statistics across ranks and bins.
# ==========================================
def check_sparse_lens(root, run):
    # Lens 1 has one pair in the third bin. Lens 17 passes group cuts but has no pairs.
    inputs = root / "inputs"
    groups = [line.split() for line in (inputs / "groups.dat").read_text().splitlines()]
    groups[0][-1], groups[1][-1] = "14.1", "13.2"
    log_masses = np.array([float(group[-1]) for group in groups])
    (inputs / "sparse-groups.dat").write_text(
        "".join(" ".join(group) + "\n" for group in groups) + "17 1 0 0 0.35 14.0\n"
    )
    (inputs / "sparse-galaxies.dat").write_text(
        (inputs / "galaxies.dat").read_text() + "17 10 60 0 0 1 0 0 0 11 0 0 0 0 1\n"
    )
    (inputs / "sparse-members.dat").write_text((inputs / "members.dat").read_text() + "17 17 1\n")
    (inputs / "sparse-groups.list").write_text(
        "# group_cat galaxy_cat member_cat\n1\nsparse-groups.dat\nsparse-galaxies.dat\nsparse-members.dat\n"
    )

    header, *rows = (inputs / "sources1.dat").read_text().splitlines()
    # Lens 2 has pairs in both source catalogs, which go to different workers.
    other_rank_pair = (inputs / "sources0.dat").read_text().splitlines()[1]
    sparse = ["10.065 0 0.9 0.01 0.02 1 0 0 0 0", *rows[6*96:], other_rank_pair]
    (inputs / "sparse.dat").write_text("\n".join([header, *sparse]) + "\n")
    (inputs / "sparse.list").write_text("sources0.dat\nsparse.dat\n")
    run("sparse", "[run]\nstage = measure\noutput-dir = sparse\noutput = sample.dat\n"
        + CATALOG_SETTINGS.replace("inputs/shear.list", "inputs/sparse.list")
        .replace("inputs/groups.list", "inputs/sparse-groups.list")
        + "[measurement]\npdf-min-pairs = 0\npdf-min-sources = 0\n", ranks=3)
    snapshot = measurement_path(root / "sparse")
    groups, _, _, _, _, bins, replicas, removed = load_measurement(snapshot)
    assert groups.sum() == 15 and bins["count"][2] == 1
    assert np.count_nonzero(removed[2]) == 1 and np.isnan(replicas[:, 2]).all()
    stats = np.genfromtxt(snapshot.with_name("group_info.dat"), names=True)
    masses = 10**log_masses
    data = np.genfromtxt(snapshot.with_name("sample_lens_bins.dat"), names=True)
    np.testing.assert_array_equal(data["n_pair"], bins["count"])
    assert data["n_lens"][0] == 15 and data["n_lens"][2] == 1
    assert data["active_reg"][2] == data["neff"][2] == 1
    np.testing.assert_allclose(data["mean_halo_mass"][[0,2]], [masses[1:].mean(), masses[0]])
    np.testing.assert_allclose(data["mean_log10_halo_mass"][0], log_masses[1:].mean())
    np.testing.assert_allclose(data["pair_mean_halo_mass"][0], (96*masses[1:].sum()+masses[1])/(96*15+1))
    assert stats["n_groups"] == len(masses)
    np.testing.assert_allclose(stats["mean_halo_mass_msun_over_h"], masses.mean(), rtol=1.e-14)
    np.testing.assert_allclose(stats["std_halo_mass_msun_over_h"], masses.std(), rtol=1.e-14)


# ==========================================
# Function: check_photometric_selection
# Method: Exercise named external columns, range rules, and optional photo-z error pairing.
# ==========================================
def check_photometric_selection(root, run):
    inputs = root / "inputs"
    # The two endpoints of each quality range pass. The lenses are at z=0.35.
    # At zp-err=0.125, dz-min=0.2 and k=2 give a strict pair threshold of 0.8.
    cases = (
        (18, 24, 0.01, 0.10, 0.025, 0.9),
        (21, 21, 0.05, 0.06, 0.25, 1.1),
        (17, 23, 0.03, 0.07, 0.125, 0.9),
        (22, 23, 0.03, 0.07, 0.125, 0.9),
        (20, 20, 0.03, 0.07, 0.125, 0.9),
        (20, 25, 0.03, 0.07, 0.125, 0.9),
        (20, 23, 0.009, 0.07, 0.125, 0.9),
        (20, 23, 0.051, 0.07, 0.125, 0.9),
        (20, 23, 0.03, 0.059, 0.125, 0.9),
        (20, 23, 0.03, 0.11, 0.125, 0.9),
        (20, 23, 0.03, 0.07, 0.02, 0.9),
        (20, 23, 0.03, 0.07, 0.26, 1.2),
        (20, 23, 0.03, 0.07, 0.125, 0.8),
        (20, 23, 0.03, 0.07, 0.125, 0.79),
        (20, 23, 0.03, 0.07, 0.125, 0.81),
        (20, 23, 0.03, 0.07, 0.125, 0.55),
    )
    repeats = 6
    for i in range(2):
        header, *sources = (inputs / f"sources{i}.dat").read_text().splitlines()
        header += " mag_g mag_r unused magerr_g magerr_r zp_err locus half_light_flux half_light_area psf_fwhm score mash SNR_F"
        rows = [header]
        for source, (mag_g, mag_r, err_g, err_r, zp_err, zp) in zip(sources, cases * repeats):
            values = source.split()
            values[2] = str(zp)
            score = -999 if zp == 0.79 else -1000
            mash = 2 if zp == 0.81 else 1
            rows.append(" ".join(values) +
                        f" {mag_g} {mag_r} unused {err_g} {err_r} {zp_err} 35 100 16 0.25 {score} {mash} 7")
        (inputs / f"photometry{i}.dat").write_text("\n".join(rows) + "\n")
    (inputs / "photometry.list").write_text("photometry0.dat\nphotometry1.dat\n")

    bare = CATALOG_SETTINGS.replace("n-r-bins = 7\nn-jack = 12", "n-r-bins = 1\nn-jack = 2")
    settings = bare.replace("inputs/shear.list", "inputs/photometry.list").replace(
        "ext-zp = `zp`\n", """\
ext-zp = `zp`
ext-mag-stellar-locus = `locus`
ext-mag-g = `mag_g`
ext-mag-r = `mag_r`
ext-mag-unused =
ext-mag-err-g = `magerr_g`
ext-mag-err-r = `magerr_r`
ext-zp-err = `zp_err`
ext-mash = `mash`
ext-de = `de`
ext-score = `score`
""").replace("[shear_columns]\n", """\
[shear_columns]
int-half_light_flux = `half_light_flux`
int-SNR_F = `SNR_F`
int-half_light_area = `half_light_area`
int-psf_FWHM = `psf_fwhm`
""") + """\
[cut]
cut-mag-g = [`ext-mag-g`, 18, 21]
cut-mag-r = [`ext-mag-r`, 21, 24]
cut-mag-err-g = [`ext-mag-err-g`, 0.01, 0.05]
cut-mag-err-r = [`ext-mag-err-r`, 0.06, 0.10]
cut-zp-err = [`ext-zp-err`, 0.025, 0.25]
"""

    def measure(name, settings, k, error=None):
        run(name, f"[run]\nstage = measure\noutput-dir = {name}\noutput = sample.dat\n" +
            settings.replace("[measurement]\n", f"[measurement]\ndz-err-k = {k}\n"), error=error)
        if error is None:
            _, _, _, fields, _, rows, _, _ = load_measurement(measurement_path(root / name))
            return fields[6], rows["count"].sum()

    assert measure("photometry", settings, 2) == (2 * repeats * 6, 2 * repeats * 3)
    measure("photometry-scale", settings + "pixel-scale = 0.168\n", 2)
    assert measurement_path(root / "photometry-scale").read_bytes() == measurement_path(root / "photometry").read_bytes()
    measure("photometry-scale-bad", settings + "pixel-scale = 0\n", 2, error="pixel-scale")
    measure("photometry-mapped-text", settings.replace("ext-mag-unused =", "ext-mag-unused = `unused`"), 2,
            error="Invalid numeric shear value")
    no_mag_errors = settings.replace("cut-mag-err-g = [`ext-mag-err-g`, 0.01, 0.05]", "cut-mag-err-g = null").replace(
        "cut-mag-err-r = [`ext-mag-err-r`, 0.06, 0.10]", "cut-mag-err-r = -9999.0"
    )
    assert measure("photometry-no-mag-errors", no_mag_errors, 2) == (2 * repeats * 10, 2 * repeats * 7)
    morphology = settings + "cut-mash = [`ext-mash`, 1, 1]\n"
    assert measure("photometry-morphology", morphology, 2) == (2 * repeats * 5, 2 * repeats * 2)
    assert measure("photometry-star-bar", settings + "star-bar-mltp = 1\n", 2) == (2 * repeats * 6, 2 * repeats * 3)
    assert measure("photometry-error-cut-only", settings, 0) == (2 * repeats * 6, 2 * repeats * 5)
    pair_only = settings.replace("cut-zp-err = [`ext-zp-err`, 0.025, 0.25]", "cut-zp-err = []")
    assert measure("photometry-pair-error-only", pair_only, 2) == (2 * repeats * 8, 2 * repeats * 5)
    assert measure("photometry-fixed-zp", settings + "cut-zp = [`ext-zp` > 0.79 && `ext-zp` < 1.1, 1, 1]\n", 2) == (
        2 * repeats * 3, 2 * repeats * 2
    )
    measure("photometry-old-cut-key", settings + "mag-low = [18, 21]\n", 2,
            error="Unknown setting cut.mag-low")

    # Intersect limits on zp and share the measured de column with an external alias.
    custom = settings + """\
cut-zp-low = [`ext-zp`, 0.79, null]
cut-zp-high = [`ext-zp`, -9999.0, 0.9]
cut-de = [`ext-de`, 1, 1]
cut-score = [`ext-score`, , -1000]
cut-unbounded = [`ext-mag-unused`, null, -9999.0]
cut-off-blank =
cut-off-null = null
cut-off-sentinel = -9999.0
cut-off-list = []
"""
    assert measure("external-column-cuts", custom, 2) == (2 * repeats * 3, 2 * repeats * 2)
    measure("external-column-bad-range", custom.replace("[`ext-zp`, 0.79, null]", "[`ext-zp`, 0.9, 0.79]"), 2,
            error="lower limit exceeds upper limit")
    measure("external-column-bad-name", custom.replace("ext-score = `score`", "ext-score = `absent`"), 2,
            error="Missing shear header 'absent' for external_columns.ext-score")

    # A blank optional mapping is available only after a real header is supplied.
    bare = bare.replace("ext-zp = `zp`\n", "ext-zp = `zp`\next-zp-err =\n")
    for k in (0, -9999.0):
        assert measure(f"no-photo-z-error-{k}", bare, k) == (16 * 6 * 96, 16 * 6 * 96)
    measure("missing-photo-z-error", bare, 2, error="Missing or empty column mapping external_columns.ext-zp-err")


# ==========================================
# Function: check_search_scale_routing
# Method: Collapse each solver's seed interval independently and verify the resulting fit status.
# ==========================================
def check_search_scale_routing(root, run, settings, snapshot, expected_counts):
    esd_settings = settings.replace("[measurement]\n", "[measurement]\npdf-search-scale = 1e-100\n")
    run("small-esd-scale", "[run]\nstage = measure\noutput-dir = small-esd-scale\noutput = sample.dat\n"
        + esd_settings)
    small = measurement_path(root / "small-esd-scale")
    points_name = "sample_fd_points.dat"
    assert small.with_name(points_name).read_bytes() == snapshot.with_name(points_name).read_bytes()
    *_, baseline_rows, baseline_replicas, _ = load_measurement(snapshot)
    *_, rows, replicas, _ = load_measurement(small)
    np.testing.assert_array_equal(rows["count"], baseline_rows["count"])
    assert np.isfinite(baseline_rows["tangential"]).any() and np.isfinite(baseline_rows["cross"]).any()
    assert np.isfinite(baseline_replicas).any(axis=(1, 2)).all()
    assert np.isnan(rows["tangential"]).all() and np.isnan(rows["cross"]).all()
    assert np.isnan(replicas).all()

    fd_settings = settings.replace("[calibration]\n", "[calibration]\nselfcal-search-scale = 1e-100\n")
    run("small-fd-scale", "[run]\nstage = measure\noutput-dir = small-fd-scale\noutput = sample.dat\n"
        + fd_settings, error="Self-calibration has no valid FD points")
    failed = measurement_path(root / "small-fd-scale").with_name(points_name)
    assert failed.read_text().count('status=failed reason="Self-calibration has no valid FD points"') == 2
    points = np.genfromtxt(failed, names=True)
    np.testing.assert_array_equal(points["n_sources"], expected_counts)
    np.testing.assert_array_equal(points["status"], np.where(expected_counts >= 6, 2, 1))


# ==========================================
# Function: check_fd_points
# Method: Exercise the FD grid, cut selection, calibration output, and search scale routing.
# ==========================================
def check_fd_points(root, run):
    inputs = root / "inputs"
    lens_ras = np.loadtxt(inputs / "galaxies.dat", usecols=1)
    # A nearby lens lets the same FD source enter ESD in different radial bins.
    repeat_lenses(inputs, "fd", 2, ra_step=-0.055)
    radial_bins = (0, 1, 3, 4, 5, 6)
    counts = np.array([2400, 0, 2400, 4, 2400])
    edges = np.linspace(-0.0015, 0.0015, len(counts) + 1)
    centers = (edges[:-1] + edges[1:]) / 2
    expected_counts = np.concatenate((counts, counts[::-1]))
    valid = expected_counts >= 6
    settings = CATALOG_SETTINGS.replace("inputs/groups.list", "inputs/fd-groups.list").replace(
        "inputs/shear.list", "inputs/fd.list"
    ).replace(
        "self-calibrate = false", f"self-calibrate = true\nselfcal-fd-bins = {len(counts)}"
    )
    for name, gain2 in (("fd-valid", 0.9), ("fd-rejected", -0.9)):
        (inputs / "fd.list").write_text(f"{name}.dat\n")
        rng = np.random.default_rng(3817)
        placement_rng = np.random.default_rng(19381)
        with (inputs / f"{name}.dat").open("w") as stream:
            stream.write("# ra dec zp g1 g2 de h1 h2 gf1 gf2\n")
            for bin_index, (field, count) in enumerate(zip(centers, counts)):
                noise = rng.normal(0, 0.025, (count // 2, 2))
                # Preserve each FD bin's exact noise multiset, but avoid assigning
                # every opposite-noise pair to the same two radial/lens subsets.
                # That artificial pairing can make the ESD covariance singular.
                paired_noise = np.concatenate((noise, -noise))
                paired_noise = paired_noise[placement_rng.permutation(count)]
                for row, (noise1, noise2) in enumerate(paired_noise):
                    radial_bin = radial_bins[(row // len(lens_ras)) % len(radial_bins)]
                    radius = 0.2 * 2**(radial_bin + 0.5)
                    offset = 0.91 + 0.015 * bin_index + 1e-5 * row
                    ra = lens_ras[row % len(lens_ras)] + np.rad2deg(offset * radius / 1000)
                    g1 = 1.1 * field + 0.0001 + noise1
                    g2 = -gain2 * field - 0.0002 + noise2
                    stream.write(f"{ra:.17g} 0 0.9 {g1:.17g} {g2:.17g} 1 0 0 {field:.17g} {-field:.17g}\n")
        snapshot = measurement_path(root / name)
        error = "m1,m2 > -1" if gain2 < 0 else None
        run(name, f"[run]\nstage = measure\noutput-dir = {name}\noutput = sample.dat\n" + settings, error=error)
        points = np.genfromtxt(snapshot.with_name("sample_fd_points.dat"), names=True)
        np.testing.assert_array_equal(points["component"], np.repeat([1, 2], len(counts)))
        np.testing.assert_array_equal(points["bin"], np.tile(np.arange(1, len(counts) + 1), 2))
        np.testing.assert_array_equal(points["n_sources"], expected_counts)
        np.testing.assert_array_equal(points["status"], ~valid)
        np.testing.assert_allclose(points["gf_mean"], np.where(expected_counts, np.tile(centers, 2), np.nan),
                                   atol=1e-15)
        assert np.all(np.isfinite(points["shear"][valid])) and np.all(points["sigma"][valid] > 0)
        assert np.all(np.isnan(points["shear"][~valid])) and np.all(np.isnan(points["sigma"][~valid]))
        assert snapshot.is_file() == (error is None)
        if error is None:
            groups, _, _, _, _, rows, _, _ = load_measurement(snapshot)
            assert groups.sum() == 2 * len(lens_ras)
            assert rows["count"].sum() == 2 * counts.sum() and rows["count"][2] > 0
            # Every source has the same two lenses and z. Constant weights must cancel.
            run("fd-beta", "[run]\nstage = measure\noutput-dir = fd-beta\noutput = sample.dat\n"
                + settings + "selfcal-weight = beta-sum\n")
            weighted = measurement_path(root / "fd-beta")
            assert struct.unpack_from("<I", weighted.read_bytes(), 8)[0] == 7
            beta = np.genfromtxt(weighted.with_name("sample_fd_points.dat"), names=True)
            for key in ("n_sources", "status", "gf_mean", "shear", "sigma"):
                np.testing.assert_allclose(points[key], beta[key], rtol=1e-8, atol=1e-12)
            check_search_scale_routing(root, run, settings, snapshot, expected_counts)


def check_fd_pull(root, run):
    source = measurement_path(root / "fd-valid")
    points = source.with_name("sample_fd_points.dat")
    original_points = points.read_bytes()
    settings = ("[run]\noutput-dir = fd refit\noutput = refitted.dat\n"
                "[calibration]\nself-calibrate = false\n" + FIT_SETTINGS)
    run("fd-fit", settings + f"input = {source}\nradius-min = .4\nradius-max =\n", "--stage", "fit")
    output = root / "fd refit" / "refitted_fd.png"
    assert not output.exists()
    run("fd-pull", settings + "radius-max = 1.6\n", "--stage", "pull")
    table = output.with_name("refitted.dat")
    assert np.loadtxt(table).shape == (7, 8)
    assert "bins=2,3,4,5,6,7\n" in table.read_text()
    chain, _ = load_fit(output.parent / "fit" / "refitted")
    assert chain.metadata["radius_selection"]["bins"] == list(range(2, 8))
    assert chain.metadata["hartlap"]["n_bins"] == 6
    assert output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert points.read_bytes() == original_points
    output.unlink()

    rejected = root / "fd-rejected" / "measurement" / points.name
    points.write_bytes(rejected.read_bytes())
    run("fd-pull-mismatched", settings, "--stage", "pull")
    assert not output.exists()
    points.unlink()
    log = run("fd-pull-missing", settings, "--stage", "pull")
    assert "missing point table" in log
    assert {p.name for p in output.parent.iterdir() if p.is_file()} == {
        "refitted.dat", "refitted_fit.png", "refitted_posterior.png",
        "refitted_diagnostics.tsv", "refitted_covariance.npz"
    }
    points.write_bytes(original_points)


def check_fit(reference, other):
    expected, expected_curves = load_fit(reference / "fit" / "sample")
    actual, curves = load_fit(other / "fit" / "sample")
    assert actual.fit_id == expected.fit_id
    assert actual.shape == expected.shape and actual.seed == expected.seed
    np.testing.assert_array_equal(actual.expand(), expected.expand())
    np.testing.assert_array_equal(actual.diagnostics, expected.diagnostics)
    np.testing.assert_array_equal(curves.extra_radii, expected_curves.extra_radii)
    np.testing.assert_array_equal(curves.chain_indices, expected_curves.chain_indices)
    np.testing.assert_array_equal(curves.rows, expected_curves.rows)
    np.testing.assert_array_equal(curves.components, expected_curves.components)
    assert curves.best_row == expected_curves.best_row


# ==========================================
# Function: check_fit_covariance
# Method: Rebuild the covariance independently and compare error bars and archived likelihoods.
# ==========================================
def check_fit_covariance(directory, measurement, mode, max_failed=0):
    groups, _, stellar_mass, _, _, rows, replicas, removed = measurement
    table = np.loadtxt(directory / "sample.dat")
    assert f"# jackknife_weight={mode}" in (directory / "sample.dat").read_text()
    chain, curves = load_fit(directory / "fit" / "sample")
    assert chain.jackknife_weight == {"pair": 0, "equal": 1}[mode]
    assert chain.metadata["jackknife_max_failed"] == max_failed
    hartlap = chain.metadata["hartlap"]
    assert hartlap["enabled"]

    for component, field, error_column in ((0, "tangential", 5), (1, "cross", 7)):
        retained = replicas[component]
        active = removed > 0
        included = np.ones_like(active) if mode == "equal" else active
        usable = included & np.isfinite(retained)
        used = usable.sum(axis=1)
        failures = included.sum(axis=1) - used
        valid = np.isfinite(rows[field]) & (active.sum(axis=1) >= 2) & (used >= 2) & (failures <= max_failed)
        keep = usable[valid]
        values = np.where(keep, retained[valid], 0)
        n_valid = used[valid, None]
        if mode == "equal":
            centered = np.where(keep, values - values.sum(axis=1, keepdims=True) / n_valid, 0)
            weighted = (len(groups) - 1) / np.sqrt(len(groups) * (n_valid - 1)) * centered
        else:
            counts = np.where(keep, removed[valid], 0)
            fraction = counts / rows["count"][valid, None]
            odds = np.divide(1 - fraction, fraction, out=np.ones_like(fraction), where=keep)
            shift = odds * (rows[field][valid, None] - values)
            center = (counts * shift).sum(axis=1, keepdims=True) / counts.sum(axis=1, keepdims=True)
            weighted = np.where(keep, (shift - center) / np.sqrt(n_valid * odds), 0)
        covariance = weighted @ weighted.T
        np.testing.assert_allclose(table[valid, error_column], np.sqrt(covariance.diagonal()))
        assert np.isnan(table[~valid, error_column]).all()

        if component == 0:
            fit_bins = np.flatnonzero(valid)[covariance.diagonal() > 0]
            assert fit_bins.tolist() == [0, 1, 3, 4, 5, 6]
            radius, draws, _ = restore_draws(curves, rows["radius"][fit_bins], stellar_mass)
            residual = rows[field][fit_bins] - draws[:, np.searchsorted(radius, rows["radius"][fit_bins]), -1]
            use = covariance.diagonal() > 0
            chi2 = np.sum(residual * np.linalg.solve(covariance[np.ix_(use, use)], residual.T).T, axis=1)
            log_prob = chain.expand().reshape(-1, 6)[curves.chain_indices, -1]
            minimum = len(groups) - failures[fit_bins].max()
            assert hartlap["regions_used"] == minimum and hartlap["n_bins"] == len(fit_bins)
            expected = (minimum - len(fit_bins) - 2) / (minimum - 1)
            assert hartlap["factor"] == expected
            np.testing.assert_allclose(expected * chi2, -2 * log_prob, rtol=1e-10, atol=1e-10)


# ==========================================
# Function: check_failed_replicas
# Method: Inject one failed replica per component into a verified measurement and rerun fit and pull.
# ==========================================
def check_failed_replicas(root, run, snapshot, measurement):
    groups, _, _, _, _, rows, _, removed = measurement
    n, k = len(rows), len(groups)
    region = int(np.flatnonzero(removed[0])[0])
    raw = bytearray(snapshot.read_bytes())
    header_size = struct.calcsize("<8s4I8d3q3I5d")
    replica_start = header_size + 4 + 4*k + 8*(n+1) + rows.nbytes
    status_start = replica_start + 8*2*n*k + 8*k
    for component in range(2):
        struct.pack_into("<d", raw, replica_start + 8*(component*n*k + region), np.nan)
        raw[status_start + component*(k+1) + 1 + region] = 1
    checksum = 14695981039346656037
    for byte in raw[:-8]:
        checksum = ((checksum ^ byte) * 1099511628211) & ((1 << 64) - 1)
    struct.pack_into("<Q", raw, len(raw)-8, checksum)
    failed_snapshot = root / "failed_measurement.bin"
    failed_snapshot.write_bytes(raw)
    failed_measurement = load_measurement(failed_snapshot)
    for mode in ("equal", "pair"):
        name = f"failed-{mode}"
        settings = f"[run]\noutput-dir = {name}\noutput = sample.dat\n[measurement]\njackknife-weight = {mode}\n"
        strict = settings + FIT_SETTINGS + f"input = {failed_snapshot}\n"
        run(name, strict, "--stage", "fit", error="at least six usable jackknife bins")
        tolerant = strict.replace("[fit]", "jackknife-max-failed = 1\n[fit]")
        output = run(name, tolerant, "--stage", "fit")
        summary = f"bin 1 (1 failed, regions {region+1})"
        assert summary in output
        run(name, strict, "--stage", "pull")
        table = root / name / "sample.dat"
        assert f"# jackknife_max_failed=1 tolerated_bins={summary}" in table.read_text()
        check_fit_covariance(root / name, failed_measurement, mode, max_failed=1)


# ==========================================
# Function: check_random_subtraction
# Method: Compare the full and delete-one subtraction, archived inputs, and offline export.
# ==========================================
def check_random_subtraction(root, run, measurement):
    galaxies = (root / "inputs" / "galaxies.dat").read_text().splitlines()
    random_path = root / "random.dat"
    random_path.write_text("# zp dec ra\n" + "".join(f".36 {row.split()[2]} {row.split()[1]}\n" for row in galaxies))
    run_settings = "[run]\noutput-dir = random\noutput = sample.dat\n"
    measure = run_settings + CATALOG_SETTINGS + f"[random_catalog]\nenabled = true\npath = {random_path}\nra = 3\ndec = 2\nzp = 1\n"
    run("random-bad", measure + "jackknife = sometimes\n", "--stage", "measure", error="expected true/false")
    run("random-measure", measure, "--stage", "measure")
    full_path = measurement_path(root / "random")
    default_snapshot = full_path.read_bytes()
    run("random-explicit", measure + "jackknife = true\n", "--stage", "measure")
    assert full_path.read_bytes() == default_snapshot
    assert struct.unpack_from("<I", default_snapshot, 8)[0] == 6
    fixed_settings = measure.replace("output-dir = random", "output-dir = fixed") + "jackknife = false\n"
    log = run("random-fixed", fixed_settings, "--stage", "measure")
    assert "Random jackknife: fixed full random ESD" in log
    fixed_path = measurement_path(root / "fixed")
    assert struct.unpack_from("<I", fixed_path.read_bytes(), 8)[0] == 6
    random_path.unlink()  # Fit and pull must recover the selected mode without a catalog or INI override.

    for name in ("random", "fixed"):
        directory = root / name
        measured = load_measurement(measurement_path(directory), with_random=True)
        groups, redshift, mass, fields, edges, rows, replicas, removed, random_data = measured
        random_lenses, random = random_data
        assert random_lenses == len(galaxies)
        for field in rows.dtype.names:
            np.testing.assert_array_equal(rows[field], measurement[5][field])
        np.testing.assert_array_equal(replicas, measurement[6])
        np.testing.assert_array_equal(removed, measurement[7])
        corrected = rows.copy()
        corrected["tangential"] -= random["tangential"]
        corrected["cross"] -= random["cross"]
        if name == "random":
            full_random = random
            corrected_replicas = replicas - random["replicas"].transpose(1, 0, 2)
        else:
            assert random["replicas"].size == random["removed"].size == 0
            for field in rows.dtype.names:
                np.testing.assert_array_equal(random[field], full_random[field])
            np.testing.assert_array_equal(random["status"], full_random["status"][:, :, :1])
            corrected_replicas = replicas - np.stack((random["tangential"], random["cross"]))[:, :, None]

        expected = (groups, redshift, mass, fields, edges, corrected, corrected_replicas, removed)
        settings = run_settings.replace("output-dir = random", f"output-dir = {name}")
        for mode in (("pair", "equal") if name == "fixed" else ("pair",)):
            fit = settings + f"[measurement]\njackknife-weight = {mode}\n" + FIT_SETTINGS
            run(f"{name}-{mode}-fit", fit + "random-covariance = legacy\n", "--stage", "fit")
            run(f"{name}-{mode}-pull", settings + FIT_SETTINGS, "--stage", "pull")
            table = np.loadtxt(directory / "sample.dat")
            np.testing.assert_array_equal(table[:, 4], corrected["tangential"])
            np.testing.assert_array_equal(table[:, 6], corrected["cross"])
            comments = (directory / "sample.dat").read_text()
            assert f"# random_subtraction=true random_lenses={random_lenses}" in comments
            assert f"# random_jackknife={'true' if name == 'random' else 'false'}" in comments
            check_fit_covariance(directory, expected, mode)
            if name == "fixed":
                raw = np.loadtxt(root / ("combined" if mode == "pair" else "equal") / "sample.dat")
                np.testing.assert_allclose(table[:, [5, 7]], raw[:, [5, 7]], rtol=1e-12, atol=1e-12)


def check_lossless_codec(root):
    chain = np.arange(144, dtype=np.float64).reshape((1, 4, 6, 6))
    chain[:, 1] = chain[:, 0]
    chain[:, 3, ::2] = chain[:, 2, ::2]
    chain[0, 1, 0, 0] = -0.0
    chain[0, 2, 0, -1] = 999.0
    chain[0, 1, 1, -1] = 999.0
    diagnostics = np.array([[.4, 1., 2., 3., 4., np.nan]])
    draws = CurveArchive(2, np.empty(0), np.array([1, 2, 3], dtype="<u4"),
                         np.array([0, 0, 1], dtype="<u4"), 2, np.arange(12., dtype="<f8").reshape(2, 2, 3))
    source = root / "measurement.bin"
    archive = root / "fit" / "codec"
    context = {"measurement_id": 123, "measurement_path": source, "title": "", "burn_in": 12,
               "seed": 42, "jackknife_weight": 0}
    save_fit(archive, chain, diagnostics, draws, context)
    saved, curves = load_fit(archive)
    np.testing.assert_array_equal(saved.expand().view(np.uint64), chain.view(np.uint64))
    np.testing.assert_array_equal(saved.diagnostics, diagnostics)
    assert saved.best() == (7, 999.0)
    index, parameters = saved.best_sample()
    assert index == 7
    np.testing.assert_array_equal(parameters, chain.reshape(-1, 6)[index])
    for i in range(5):
        np.testing.assert_array_equal(posterior_percentiles(saved.states[i], saved.weights),
                                      np.percentile(chain[..., i], [16, 50, 84]))
    radius, complete, best = restore_draws(curves, [1., 2.], 4.)
    np.testing.assert_array_equal(complete[0], complete[1])
    np.testing.assert_array_equal(complete[:, :, 0], np.broadcast_to(stellar_profile(radius, 4.), (3, 2)))
    np.testing.assert_array_equal(complete[:, :, 3], (complete[:, :, 0] + complete[:, :, 1]) + complete[:, :, 2])
    profiles = plot_profiles(curves, radius, 4.)
    np.testing.assert_array_equal(profiles.best, best)
    np.testing.assert_array_equal(profiles.quantiles[:, :, 0],
                                  np.percentile(complete[:, :, 3], [2.5, 16, 50, 84, 97.5], axis=0))
    parameters = [13.6, 6.5, 0.5, 0.18, 2.0]
    split = split_one_halo(profiles, parameters, 0.28)
    np.testing.assert_array_equal(split.best[:, [0, 3, 4]], best[:, [0, 2, 3]])
    np.testing.assert_allclose(split.best[:, 1] + split.best[:, 2], best[:, 1])
    np.testing.assert_array_equal(split.quantiles, profiles.quantiles)
    parameters[2] = 0.0
    split = split_one_halo(profiles, parameters, 0.28)
    np.testing.assert_array_equal(split.best[:, 1], np.zeros_like(radius))
    np.testing.assert_array_equal(split.best[:, 2], best[:, 1])
    previous = archive.resolve()
    save_fit(archive, chain, diagnostics, draws, context)
    assert not previous.exists()
    np.testing.assert_array_equal(saved.expand().view(np.uint64), chain.view(np.uint64))
    for name in ("codec_chain.bin", "codec_profile_draws.bin"):
        path = archive / name
        current = path.read_bytes()
        path.write_bytes(current[:8] + struct.pack("<I", 2) + current[12:])
        with np.testing.assert_raises_regex(ValueError, "Unsupported fit archive version 2"):
            load_fit(archive)
        path.write_bytes(current)
    curve_path = archive / "codec_profile_draws.bin"
    blob = curve_path.read_bytes()
    curve_path.write_bytes(blob[:-1] + bytes([blob[-1] ^ 1]))
    try:
        load_fit(archive)
    except ValueError as error:
        assert "checksum mismatch" in str(error)
    else:
        raise AssertionError("Corrupted curve archive was accepted")


def main():
    executable = Path(sys.argv[1]).resolve()
    launcher = sys.argv[2:]
    with tempfile.TemporaryDirectory(prefix="fq-esd-stages-") as tmp:
        root = Path(tmp)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   MPLCONFIGDIR=str(root / "matplotlib"))

        # Write the INI and check the requested stage outcome.
        def run(name, settings, *options, error=None, ranks=2):
            ini = root / f"{name}.ini"
            ini.write_text(settings)
            result = subprocess.run([*launcher, "-n", str(ranks), executable, *options, ini], cwd=root, env=env,
                                    capture_output=True, text=True, timeout=120)
            if error is not None:
                assert result.returncode != 0 and error in result.stderr, result.stdout + result.stderr
            else:
                assert result.returncode == 0, result.stdout + result.stderr
            return result.stdout

        check_lossless_codec(root)
        write_inputs(root / "inputs")
        check_photometric_selection(root, run)
        check_single_group(root, run)
        check_streamed_pairs(root, run)
        check_sparse_lens(root, run)
        check_fd_points(root, run)
        combined = root / "combined"
        run("combined", "[run]\noutput-dir = combined\noutput = sample.dat\ncache = combined/cache/lenses.dat\n"
            + CATALOG_SETTINGS + "[measurement]\njackknife-weight = pair\n" + FIT_SETTINGS)
        displays = {"sample.dat", "sample_fit.png", "sample_posterior.png",
                    "sample_diagnostics.tsv", "sample_covariance.npz"}
        assert {path.name for path in combined.iterdir() if path.is_file()} == displays
        assert {path.name for path in (combined / "fit" / "sample").iterdir()} == {
            "sample_chain.bin", "sample_profile_draws.bin"
        }

        measured = run("measurement", "[run]\nstage = measure\noutput-dir = measure only\noutput = sample.dat\n"
                       + CATALOG_SETTINGS + "[measurement]\njackknife-weight = pair\n"
                       + "[fit]\nwalkers = 1\n[plots]\nesd-plot = unused.svg\n")
        assert "Measuring bin" in measured and "CAMB" not in measured
        measure_dir = root / "measure only"
        snapshot = measurement_path(measure_dir)
        assert {p.name for p in snapshot.parent.iterdir()} == {
            "sample_measurement.bin", "group_info.dat", "sample_lens_bins.dat", "sample_jackknife_regions.dat"
        }
        assert not any(p.is_file() for p in measure_dir.iterdir())
        saved_snapshot = snapshot.read_bytes()
        assert saved_snapshot == measurement_path(combined).read_bytes()
        measurement = load_measurement(snapshot)
        groups, _, stellar_mass, fields, edges, rows, replicas, _ = measurement
        assert fields[1] == 0.7 and fields[6:9] == [16*6*96, -1, 16]
        assert sum(groups) == 16 and len(groups) == 12 and np.isnan(replicas[:, 2]).all()
        np.testing.assert_allclose(stellar_mass, 1.e11 / fields[1], rtol=1.e-14)
        for unit, scale in (("h1_msun", 1.0), ("msun", fields[1])):
            settings = (f"[run]\nstage = measure\noutput-dir = {unit}\noutput = sample.dat\n"
                        "cache = combined/cache/lenses.dat\n" + CATALOG_SETTINGS
                        + f"[galaxy_columns]\nstellar-mass-unit = {unit}\n")
            output = run(unit, settings)
            assert "centers from cache" in output and f"stellar mass catalog unit={unit}" in output
            actual = load_measurement(measurement_path(root / unit))[2]
            np.testing.assert_allclose(actual, 1.e11 * scale, rtol=1.e-14)
        table = np.loadtxt(combined / "sample.dat")
        np.testing.assert_array_equal(table[:, 0], edges[:-1])
        np.testing.assert_array_equal(table[:, 1], edges[1:])
        np.testing.assert_array_equal(table[:, 2], rows["radius"])
        np.testing.assert_array_equal(table[:, 3], rows["count"])
        np.testing.assert_array_equal(table[:, 4], rows["tangential"])
        np.testing.assert_array_equal(table[:, 6], rows["cross"])

        # Changing the deletion schedule must leave the full measurement bit-identical.
        run("repartition", "[run]\nstage = measure\noutput-dir = other-regions\noutput = sample.dat\n"
            + CATALOG_SETTINGS.replace("n-jack = 12", "n-jack = 8"))
        other_rows = load_measurement(measurement_path(root / "other-regions"))[5]
        for field in ("tangential", "cross"):
            np.testing.assert_array_equal(rows[field], other_rows[field])
        run("hartlap-boundary", "[run]\noutput-dir = hartlap-boundary\n" + FIT_SETTINGS
            + f"input = {measurement_path(root / 'other-regions')}\n", "--stage", "fit",
            error="Hartlap correction needs more valid jackknife regions")

        # With one lens per region, explicitly drop one lens and compare the
        # full remeasurement to the corresponding deletion at every radius.
        singleton = CATALOG_SETTINGS.replace("n-jack = 12", "n-jack = 16")
        run("singleton", "[run]\nstage = measure\noutput-dir = singleton\noutput = sample.dat\n" + singleton)
        by_lens = load_measurement(measurement_path(root / "singleton"))[6]
        inputs = root / "inputs"
        for name in ("groups", "galaxies", "members"):
            lines = (inputs / f"{name}.dat").read_text().splitlines()
            (inputs / f"omit-{name}.dat").write_text("\n".join(lines[1:]) + "\n")
        (inputs / "omit.list").write_text("# group_cat galaxy_cat member_cat\n1\nomit-groups.dat\nomit-galaxies.dat\nomit-members.dat\n")
        run("omit", "[run]\nstage = measure\noutput-dir = omit\noutput = sample.dat\n"
            + singleton.replace("inputs/groups.list", "inputs/omit.list"))
        kept = load_measurement(measurement_path(root / "omit"))[5]
        filtered = np.stack((kept["tangential"], kept["cross"]))
        assert any(np.array_equal(filtered, replica, equal_nan=True) for replica in by_lens.transpose(2, 0, 1))

        # The archive supplies both covariances. Pull must restore the fitted weighting.
        equal = root / "equal"
        eq_settings = "[run]\nstage = fit\noutput-dir = equal\noutput = sample.dat\n[measurement]\n"
        run("equal-fit", eq_settings + "jackknife-weight = equal\n" + FIT_SETTINGS + f"input = {snapshot}\n")
        run("equal-pull", eq_settings + "jackknife-weight = pair\n" + FIT_SETTINGS, "--stage", "pull")
        eq_table = np.loadtxt(equal / "sample.dat")
        np.testing.assert_array_equal(eq_table[:, 4], table[:, 4])
        assert np.nanmax(abs(eq_table[:, 5]-table[:, 5])) > 1.e-6
        check_fit_covariance(combined, measurement, "pair")
        check_fit_covariance(equal, measurement, "equal")
        check_failed_replicas(root, run, snapshot, measurement)
        check_random_subtraction(root, run, measurement)

        small_measurement = CATALOG_SETTINGS.replace("n-r-bins = 7\nn-jack = 12", "n-r-bins = 1\nn-jack = 2")
        run("small", "[run]\nstage = measure\noutput = small/ESD_results.dat\n" + small_measurement)
        small_snapshot = measurement_path(root / "small", "ESD_results")
        assert small_snapshot.is_file()
        (root / "inputs").rename(root / "offline inputs")
        check_fd_pull(root, run)

        refit = root / "refit"
        refit_run = "[run]\nstage = measure\noutput-dir = refit\noutput = sample.dat\n"
        unrelated = "group-list =\nshear-list =\n[measurement]\ncenter = nwc\nh = 0.5\nr-min = -1\n"
        resumed = run("fit", refit_run + unrelated + FIT_SETTINGS + f"input = {snapshot}\n", "--stage", "fit")
        assert "Reading ESD fit input" in resumed and "Measuring bin" not in resumed
        assert not (refit / "measurement").exists() and not any(p.is_file() for p in refit.iterdir())
        check_fit(combined, refit)
        assert snapshot.read_bytes() == saved_snapshot

        pull_settings = refit_run + unrelated + FIT_SETTINGS.replace("walkers = 12", "walkers = 1")
        pulled = run("pull", pull_settings, "--stage", "pull")
        assert "Sources after cuts: 9216" in pulled and "select>=1: 16" in pulled
        assert "Measuring bin" not in pulled and "CAMB" not in pulled
        assert {path.name for path in refit.iterdir() if path.is_file()} == displays
        for name in displays:
            assert (refit / name).read_bytes() == (combined / name).read_bytes()
        run("pull-mixed", pull_settings + f"input = {small_snapshot}\n", "--stage", "pull",
            error="different measurement snapshot")

        # Fit accepts the binary measurement only, even with old products at their usual paths.
        obsolete = root / "obsolete"
        obsolete.mkdir()
        (obsolete / "sample_fit_input.dat").write_text("FQ_GGLENS_FIT_INPUT 1\n")
        (obsolete / "sample.dat").write_bytes((combined / "sample.dat").read_bytes())
        (obsolete / "sample_cov.dat").write_text("1\n")
        (obsolete / "sample_fit.json").write_text("{}")
        np.testing.assert_array_equal(load_esd(combined / "sample.dat"), table)
        np.savetxt(obsolete / "eleven.dat", np.zeros((1, 11)))
        with np.testing.assert_raises_regex(ValueError, "8-column ESD table"):
            load_esd(obsolete / "eleven.dat")
        settings = "[run]\nstage = fit\noutput-dir = obsolete\noutput = sample.dat\n" + FIT_SETTINGS
        for name in ("sample_fit_input.dat", "sample.dat"):
            run("reject-" + name, settings + f"input = {obsolete / name}\n", error="Unsupported measurement snapshot format")
        run("missing-snapshot", settings, error="Cannot open archive")
        run("missing-fit", settings, "--stage", "pull", error="No completed fit archive")

        bad = root / "bad"
        bad_snapshot = measurement_path(bad, "ESD_results")
        bad_snapshot.parent.mkdir(parents=True)
        bad_snapshot.write_bytes(saved_snapshot[:-9] + bytes([saved_snapshot[-9] ^ 1]) + saved_snapshot[-8:])
        run("bad", "[run]\nstage = fit\noutput-dir = bad\n" + FIT_SETTINGS, error="archive checksum")

        bad_snapshot.write_bytes(saved_snapshot[:8] + struct.pack("<I", 1) + saved_snapshot[12:])
        run("old-measurement", "[run]\nstage = fit\noutput-dir = bad\n" + FIT_SETTINGS,
            error="Unsupported measurement snapshot version 1")
        run("bad-weight", "[run]\nstage = fit\n[measurement]\njackknife-weight = supplied\n",
            error="expected pair or equal")

    print("Source selection, FD plots, split stages, both full jackknife covariances and archive checks passed")


if __name__ == "__main__":
    main()
