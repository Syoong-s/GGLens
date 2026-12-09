"""Exercise INI coverage, independent search scales, and duplicate-cut dispatch."""

from configparser import ConfigParser
from pathlib import Path
import re
import subprocess
import sys
import tempfile


EXTERNAL = "[external_columns]\nra = 1\ndec = 2\nzp = 3\n"
SHEAR_HEADER = "# ra dec zp g1 g2 de h1 h2 gf1 gf2\n"


# ==========================================
# Function: check_example_coverage
# Method: Compare the active INI entries against the C++ setting mapping.
# ==========================================
def check_example_coverage(code):
    source = (code / "src/esd_config.cpp").read_text()
    supported = set(re.findall(r'^\s*\{"([\w.-]+)", &', source, re.MULTILINE))
    example = ConfigParser(interpolation=None, inline_comment_prefixes=("#",))
    example.read(code / "esd.example.ini")
    actual = {f"{section}.{key}" for section in example for key in example[section]}
    # ext-<name> is open-ended; ext-zp-err is additionally read by pair selection.
    assert "external_columns.ext-zp-err" in actual
    fixed = {key for key in actual if not key.startswith("external_columns.ext-")}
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
                if key in {"scales", "fd", "cuts", "ccds", "rows"}:
                    values[key] = list(map(float, numbers.split()))
            return values

        defaults = run("")
        assert defaults == {"scales": [10, 10], "fd": [0.0015, 0.0015],
                            "cuts": [-9999] * 15, "ccds": []}
        overrides = run("[cuts]\nstarcut = 12\nccd-cut = [31, null, 2, 2]\n")
        assert overrides["cuts"] == [-9999] * 3 + [12] + [-9999] * 11
        assert overrides["ccds"] == [2, 31]
        assert run("[calibration]\ngf-lim = -9999\n")["fd"] == [-9999, 0.0015]

        example = (code / "esd.example.ini").read_text()
        for stage in ("all", "measure", "fit", "pull"):
            values = run(example, stage=stage)
            assert values["scales"] == [10, 10]
            assert values["cuts"] == [-9999, 10, -9999, 16, 0.01, -9999, 0, 5,
                                      64, 64, -9999, -9999, 5, -9999, -9999]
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
        # Disabled cuts also skip numeric parsing of present but unused columns.
        unused = root / "unused.dat"
        unused.write_text(SHEAR_HEADER.rstrip() + " snr_f nstar imax jmax ccd\n"
                          "1 0 0.9 0.01 0.02 1 0 0 0 0 unused unused unused unused unused\n")
        assert run(EXTERNAL, unused)["rows"] == [1, 0]
        run(EXTERNAL + "[cuts]\nstarcut = 10\n", catalog, error="Missing shear.dat field nstar")
        missing = root / "missing.dat"
        missing.write_text(SHEAR_HEADER.replace(" gf2", ""))
        run(EXTERNAL, missing, error="Missing shear.dat field gf2")

        # A group reader buffers the first row until it can inspect the next row.
        # Delivery before a second-row parse error proves the direct reader ran.
        malformed = root / "malformed.dat"
        malformed.write_text(SHEAR_HEADER + groups[0] + "broken\n")
        for ranks in (1, 3):
            assert run(EXTERNAL, catalog, ranks=ranks)["rows"] == [112, 0]
            for limit, expected in ((-9999, 112), (1, 1), (5, 6), (100, 112)):
                config = EXTERNAL + f"[cuts]\nmax-dup = {limit}\n"
                assert run(config, catalog, ranks=ranks)["rows"] == [expected, 0]
                assert run(config, malformed, ranks=ranks)["rows"] == [int(limit < 0), 1]
            assert run(EXTERNAL, malformed, ranks=ranks)["rows"] == [1, 1]
        for bad in (0, 2.5, -1, 2147483648):
            run(EXTERNAL + f"[cuts]\nmax-dup = {bad}\n", error="cuts.max-dup must be")
        run("[run]\nmemory-mb = 64\n[cuts]\nmax-dup = 1000000\n", error="exceeds memory")
        run("[run]\nmemory-mb = 63\n", error="run.memory-mb must be")
    print("INI coverage, PDF search intervals, and source selection passed")


if __name__ == "__main__":
    main()
