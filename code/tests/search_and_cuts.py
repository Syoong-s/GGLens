"""Exercise INI coverage, expression cuts, and duplicate-cut dispatch."""

from configparser import ConfigParser
from pathlib import Path
import re
import subprocess
import sys
import tempfile


NAMES = ("poly_chi2 xc yc sigma nstar imax jmax half_light_flux half_light_area flag "
         "psf_FWHM SNR_F ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity").split()
COLUMNS = """\
[external_columns]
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
"""
SHEAR_HEADER = "# ra dec zp g1 g2 de h1 h2 gf1 gf2\n"


# ==========================================
# Function: check_example_coverage
# Method: Compare the active INI entries against the C++ setting mapping.
# ==========================================
def check_example_coverage(code):
    source = (code / "src/esd_config.cpp").read_text()
    supported = set(re.findall(r'^\s*\{"([\w.-]+)", &', source, re.MULTILINE))
    example = ConfigParser(interpolation=None, inline_comment_prefixes=("#",))
    example.optionxform = str
    example.read(code / "esd.example.ini")
    actual = {f"{section}.{key}" for section in example for key in example[section]}
    assert {f"ext-{key}" for key in ("ra", "dec", "zp", "zp-err", "mag-stellar-locus",
                                    "expo-num", "ccd-num", "expo-chi2")} <= set(example["external_columns"])
    assert list(example["shear_columns"].items()) == [(f"int-{name}", f"`{name}`") for name in NAMES]
    assert example["run"]["group-entry"] == "file"
    group_fields = "id ra dec zp log-halo-mass bcg-ra bcg-dec log-stellar-mass lwc-ra lwc-dec nwc-ra nwc-dec"
    assert {"grp-" + key for key in group_fields.split()} <= set(example["group_file_columns"])
    for section, columns in (("photoz_lens_columns", "log-mh richness"),
                             ("photoz_source_columns", "z-phot-err mag color")):
        for key in ("ra dec z-phot z-spec id weight " + columns).split():
            supported.add(f"{section}.{key}")
    assert example["photoz_calibration"]["enabled"] == "false"
    assert example["photoz_calibration"]["mode"] == "diagnose"
    fixed = {key for key in actual if not key.startswith(
        ("external_columns.ext-", "shear_columns.int-", "group_file_columns.grp-", "cut.cut-"))}
    assert fixed == supported, (supported - fixed, fixed - supported)


# ==========================================
# Function: main
# Method: Compare the parser and reader results with explicit and omitted settings.
# ==========================================
def main():
    executable = Path(sys.argv[1]).resolve()
    mpi = sys.argv[2:]
    code = Path(__file__).resolve().parents[1]
    check_example_coverage(code)
    with tempfile.TemporaryDirectory(prefix="fq-esd-search-cuts-") as tmp:
        root = Path(tmp)
        ini = root / "test.ini"

        # ==========================================
        # Function: run
        # Method: Capture the probe's effective settings or expected startup error.
        # ==========================================
        def run(settings, *paths, ranks=1, stage="measure", error=None):
            ini.write_text(settings)
            result = subprocess.run([*mpi, "-n", str(ranks), executable, ini, stage, *paths],
                                    cwd=root, capture_output=True, text=True, timeout=30)
            diagnostic = result.stdout + result.stderr
            if error is not None:
                assert result.returncode != 0 and error in result.stderr, diagnostic
                return
            assert result.returncode == 0, diagnostic
            values = {}
            for line in result.stdout.splitlines():
                key, _, numbers = line.partition(" ")
                if key == "defaults":
                    values[key] = numbers
                if key in {"scales", "fd", "cuts", "ccds", "rules", "rows"}:
                    values[key] = list(map(float, numbers.split()))
            return values

        defaults = run("")
        compiled = defaults.pop("defaults")
        assert defaults == {"scales": [10, 10], "fd": [-9999, 0.0015],
                            "cuts": [-9999] * 3, "rules": [0], "ccds": []}
        overrides = run("[cut]\nmax-dup = 12\nccd-cut = [31, null, 2, 2]\n")
        assert overrides["cuts"] == [12, -9999, -9999]
        assert overrides["ccds"] == [2, 31]
        assert run("[calibration]\ngf-lim = 0.002\n")["fd"] == [0.002, 0.002]
        run("[run]\nstage = fit\n", stage="fit")
        run("[cuts]\nmax-dup = 5\n", error="Unknown section cuts")
        run("[external_columns]\nra = 5\n", error="Unknown setting external_columns.ra")
        for bad in ("[1, , ]", "ra", "0", "-1", "1.0", "null", "`ra", "``",
                    "`ra`, `dec`", "1, 2", "`ra`,", ", 1", "`ra` 1", "`ra`, 1, 2", '"`ra`"'):
            run(f"[external_columns]\next-ra = {bad}\n",
                error="Invalid value for external_columns.ext-ra")

        example = (code / "esd.example.ini").read_text()
        for stage in ("all", "measure", "fit", "pull"):
            values = run(example, stage=stage)
            assert values["defaults"] == compiled, (compiled, values["defaults"])
            assert values["scales"] == [10, 10]
            assert values["cuts"] == [5, -9999, -9999]
            assert values["rules"] == [6]
            assert values["fd"] == [0.0015, 0.0015]
            assert values["ccds"] == []

        for section, prefix, scales in (("measurement", "pdf", [5, 10]),
                                        ("calibration", "selfcal", [10, 5])):
            run(f"[{section}]\n{prefix}-search-width = 10\n",
                error=f"Unknown setting {section}.{prefix}-search-width")
            key = f"{prefix}-search-scale"
            assert run(f"[{section}]\n{key} = 5\n")["scales"] == scales
            for value in ("0", "-1", "NaN", "Inf"):
                run(f"[{section}]\n{key} = {value}\n", error=f"{section}.{key}")

        catalog = root / "sources.dat"
        groups = [f"{ra} 0 0.9 0.01 0.02 1 0 0 0 0\n" * size
                  for ra, size in zip(range(1, 5), (1, 5, 6, 100))]
        catalog.write_text(SHEAR_HEADER + "".join(groups))
        # Mapping a column enables numeric validation even without a cut.
        unused = root / "unused.dat"
        unused.write_text(SHEAR_HEADER.rstrip() + " snr_f nstar imax jmax ccd\n"
                          "1 0 0.9 0.01 0.02 1 0 0 0 0 unused unused unused unused unused\n")
        assert run(COLUMNS + "int-nstar =\n", unused)["rows"] == [1, 0]
        assert run(COLUMNS + "int-nstar = `nstar`\n", unused)["rows"] == [0, 1]
        validation = root / "validation.dat"
        header = SHEAR_HEADER.rstrip() + " extra spare\n"
        tokens = ("NaN", "+Inf", "-inf", "1e301", "-1e301", "1e999", "1e300", "-1e300")
        validation.write_text(header + "".join(
            f"{i} 0 .9 .01 .02 1 0 0 0 0 {token} ignored\n" for i, token in enumerate(tokens)))
        assert run(COLUMNS, validation)["rows"] == [len(tokens), 0]
        internal = COLUMNS + "int-extra = `extra`\n[cut]\ncut-off = [`int-extra`, null, null]\n"
        external = COLUMNS.replace("[external_columns]", "[external_columns]\next-extra = 11")
        for config in (internal, external):
            assert run(config, validation, ranks=3)["rows"] == [2, 0]
        # Invalid rows never count as duplicate detections. A bad token still raises
        # an error even if an earlier field already disqualifies the row.
        validation.write_text(header + groups[0].rstrip() + " NaN x\n" + groups[0].rstrip() + " 1 x\n")
        assert run(internal + "max-dup = 1\n", validation)["rows"] == [1, 0]
        validation.write_text(header + "nan 0 .9 .01 .02 1 0 0 0 0 42bad x\n")
        assert run(external, validation)["rows"] == [0, 1]
        run(COLUMNS.replace("ext-ra = `ra`", "ext-ra = `missing_ra`"), unused,
            error="Missing shear header 'missing_ra' for external_columns.ext-ra")
        run(COLUMNS + "int-nstar = `nstar`\n", catalog, error="Missing shear header 'nstar' for shear_columns.int-nstar")
        run(COLUMNS + "int-nstar = null\n", catalog, error="Invalid value for shear_columns.int-nstar")
        missing = root / "missing.dat"
        missing.write_text(SHEAR_HEADER.replace(" gf2", ""))
        run(COLUMNS, missing, error="Missing shear header 'gf2'")
        duplicate = root / "duplicate.dat"
        duplicate.write_text(SHEAR_HEADER.rstrip() + " RA 123 tag,score unused UNUSED\n"
                             "2 0 0.9 0.01 0.02 1 0 0 0 0 1 12 13 a b\n")
        run(COLUMNS, duplicate, ranks=3, error="at columns 1, 11")
        assert run(COLUMNS, catalog, duplicate, ranks=3)["rows"] == [113, 0]
        extra = "ext-number-name = `123`\next-comma-name = `tag,score`, 13\n"
        select = """\
[cut]
cut-ra = [`ext-ra`, 1, 1]
cut-number = [`ext-number-name`, 12, 12]
cut-tag = [`ext-comma-name`, 13, 13]
"""
        for ra in ("11", "`ra`, 11", "11, `RA`"):
            settings = COLUMNS.replace("ext-ra = `ra`\n", f"ext-ra = {ra}\n" + extra)
            settings = settings.replace("int-g1 = `g1`\n", "int-g1 = 4\n")
            settings = settings.replace("int-g2 = `g2`\n", "int-g2 = `g2`, 5\n")
            assert run(settings + select, duplicate, ranks=3)["rows"] == [1, 0]
        # Repeated labels unreferenced by name do not affect a unique label lookup.
        assert run(COLUMNS.replace("ext-ra = `ra`", "ext-ra = 11"), duplicate)["rows"] == [1, 0]
        run(COLUMNS.replace("ext-ra = `ra`", "ext-ra = `ra`, 2"), duplicate,
            error="column 2 is 'dec', expected 'ra'")
        run(COLUMNS.replace("ext-ra = `ra`", "ext-ra = 16"), duplicate,
            error="header has 15 columns")

        # Exercise int-* selectors independently of external and group settings.
        for selector in ("`g1`", "4", "`G1`, 4", "4, `g1`"):
            config = COLUMNS.replace("int-g1 = `g1`", "int-g1 = " + selector)
            assert run(config, catalog, ranks=3)["rows"] == [112, 0]
        run(COLUMNS.replace("int-g1 = `g1`", "int-g1 = `g1`, 5"), catalog,
            error="Header mismatch for shear_columns.int-g1")
        run(COLUMNS.replace("int-g1 = `g1`", "int-g1 = "), catalog,
            error="Missing or empty column mapping shear_columns.int-g1")
        for selector in ("0", "-1", "`g1`, 4, 4", "`g1`, `g2`", "4,"):
            run(COLUMNS.replace("int-g1 = `g1`", "int-g1 = " + selector), catalog,
                error="Invalid value for shear_columns.int-g1")
        assert run(COLUMNS + "int-spare = \n", catalog)["rows"] == [112, 0]

        # A group reader buffers the first row until it can inspect the next row.
        # Delivery before a second-row parse error proves the direct reader ran.
        malformed = root / "malformed.dat"
        malformed.write_text(SHEAR_HEADER + groups[0] + "broken\n")
        for ranks in (1, 3):
            assert run(COLUMNS, catalog, ranks=ranks)["rows"] == [112, 0]
            for limit, expected in ((-9999, 112), (1, 1), (5, 6), (100, 112)):
                config = COLUMNS + f"[cut]\nmax-dup = {limit}\n"
                assert run(config, catalog, ranks=ranks)["rows"] == [expected, 0]
                assert run(config, malformed, ranks=ranks)["rows"] == [int(limit < 0), 1]
            assert run(COLUMNS, malformed, ranks=ranks)["rows"] == [1, 1]
        for bad in (0, 2.5, -1, 2147483648):
            run(COLUMNS + f"[cut]\nmax-dup = {bad}\n", error="cut.max-dup must be")
        run("[run]\nmemory-mb = 64\n[cut]\nmax-dup = 1000000\n", error="exceeds memory")
        run("[run]\nmemory-mb = 63\n", error="run.memory-mb must be")

        mapped = root / "mapped.dat"
        mapped.write_text(SHEAR_HEADER.replace(" g1 ", " FQ_G1 ").rstrip() + " Flux Area SNR\n" +
                          "".join(f"{i} 0 .9 .02 .03 1 0 0 .002 0 {flux} {area} {snr}\n"
                                  for i, (flux, area, snr) in enumerate(
                                      [(20, 4, 8), (40, 4, 7), (20, 0, 9), (18, 4, 8)], 1)))
        mapped_settings = (COLUMNS.replace("int-g1 = `g1`", "int-g1 = `FQ_G1`")
                           + "int-flux = `Flux`\nint-area = `Area`\nint-SNR_F = `SNR`\nint-absent =\n")
        assert run(mapped_settings, mapped)["rows"] == [4, 0]
        def color(expression):
            return mapped_settings.replace("[external_columns]", "[external_columns]\next-color = " + expression)
        select_color = "[cut]\ncut-color = [`ext-color`, 4, 5]\n"
        assert run(color("`Flux`/`Area`"), mapped, ranks=3)["rows"] == [3, 0]
        assert run(color("`Flux`/`Area`") + select_color, mapped, ranks=3)["rows"] == [2, 0]
        assert run(color("max(`SNR`, 0) - `area`") + select_color, mapped)["rows"] == [2, 0]
        assert run(color("`Area`, 12") + select_color, mapped)["rows"] == [3, 0]
        run(color("`Missing` - `Area`"), mapped, error="Missing shear header 'Missing'")
        run(color("`Flux` -"), mapped, error="expected an operand")
        run(COLUMNS.replace("ext-ra = `ra`", "ext-ra = 1\next-color = `RA` - `zp`"),
            duplicate, error="Ambiguous shear header 'RA'")
        assert run(mapped_settings + "[calibration]\ngf-lim = 0.0015\n", mapped)["rows"] == [0, 0]
        ccd = mapped_settings.replace("[external_columns]\n", "[external_columns]\next-ccd-num = `SNR`\n")
        assert run(ccd + "[cut]\nccd-cut = [8]\n", mapped)["rows"] == [2, 0]
        both = mapped_settings + """\
[cut]
cut-snr = [`int-flux` / sqrt(`int-area`), 10, {}]
cut-snrf = [min(`int-SNR_F`, max(`ext-zp`, 10)), 8, null] # Cross-column expression.
cut-domain = [`int-area` > 0 || 1 / 0, 1, 1]
cut-ops = [-2^2 + 2^3^2 + 7 % 4 + pow(2, 3) + exp(0) + log(1) + log10(100) + abs(-2) + min(2, 3), 526, 526]
cut-disabled = [`int-absent`, null, -9999.0]
"""
        for limit in ("", "null", "-9999.0"):
            assert run(both.format(limit), mapped, ranks=3)["rows"] == [1, 0]
        assert run(mapped_settings + "[cut]\ncut-short = [`int-area` == 0 || 1/`int-area` > 0, 1, 1]\n",
                   mapped)["rows"] == [4, 0]
        for expression, error in (("int-flux", "unquoted column"), ("`flux`", "full int-*, ext-* or grp-*"),
                                  ("`int-absent`", "Missing or empty column mapping"),
                                  ("`int-flux", "unclosed backtick"), ("sqrt(1, 2)", "expected ')'"),
                                  ("1e999", "expected a finite number")):
            run(mapped_settings + f"[cut]\ncut-bad = [{expression}, 0, null]\n", mapped, error=error)
        run(mapped_settings + "[cut]\ncut-bad = [`int-flux`, 11, 10]\n", mapped, error="lower limit exceeds upper")

        # The template preserves the thresholds with inclusive endpoints and reordered metadata.
        full = root / "example.dat"
        all_names = ["Chi2", "ZPHOT", "EXT_DEC"] + NAMES + ["EXT_RA"]
        base = {key: 0 for key in all_names}
        base.update(EXT_RA=10, ZPHOT=5, half_light_flux=20, half_light_area=4, nstar=16,
                    imax=64, jmax=64, de=1, Chi2=0.01)
        rows = [base] + [dict(base, EXT_RA=i, **change) for i, change in enumerate(
            ({"ZPHOT": 5.1}, {"imax": 65}, {"jmax": 65}, {"nstar": 15}, {"Chi2": 0.02},
             {"half_light_flux": 19}, {"gf2": 0.002}), 11)]
        full.write_text("# " + " ".join(all_names) + "\n" +
                        "".join(" ".join(str(row[key]) for key in all_names) + "\n" for row in rows))
        assert run("", full, ranks=3)["rows"] == [len(rows), 0]
        assert run(example, full, ranks=3)["rows"] == [1, 0]
    print("INI coverage, PDF search intervals, and source selection passed")


if __name__ == "__main__":
    main()
