"""Exercise the DR8 joins and the actual lens catalog writer on a tiny sky."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "script"))
from dr8_lenses import convert
from des_spectra import DR1_SHA256, SPECTRUM


def check(exe, work):
    for cap in ("NGC", "SGC"):
        (work/f"DESI_{cap}P_group").write_text("1 4 30 31 .32 13.4 99\n2 1 38 32 .37 13.5 85\n"
                                              "3 2 39 32 .35 13.1 83\n")
    merged = work/"DR8_merged.txt"
    merged.write_text("".join(
        f"1 30 31 0.32 13.4 {a} -2 11 30 31 30 31\n"
        f"2 38 32 0.37 13.5 {a+1} 3 11 32 33 34 35\n"
        f"3 39 32 0.35 13.1 {a+2} 3 nan 32 33 34 35\n" for a in (0, 20)))
    cmd = [exe, work, work, work]
    subprocess.run(cmd, check=True)
    science = np.loadtxt(work/"DR8_merged_richness.txt")
    np.testing.assert_equal(science[:, :12], np.loadtxt(merged))
    np.testing.assert_equal(science[:, -1], [4, 1, 2]*2)

    spectra = np.zeros(7, dtype=SPECTRUM)
    spectra["ra"] = [359.99999, 1, 1.00001, 20, 20.00002, 21, 22]
    spectra["dec"] = [-2, 3, 3, -2, -2, 3, 3]
    spectra["z"] = [.31, .99, .99001, .1, .31, .87, .37]
    spectra["survey"] = [1, 1, 2, 1, 2, 2, 2]
    spectra["row"] = np.arange(1, 8)
    spectra.tofile(work/"spectra.bin")
    (work/"spectra.json").write_text(json.dumps(dict(desi_sha256=DR1_SHA256, desi_kept=3, ozdes_kept=4)))
    with redirect_stdout(StringIO()):
        convert(work, work, work)
    np.testing.assert_allclose(np.loadtxt(work/"lens_spec.dat"), [
        [0, -2, .32, .31, 13.4, 4], [1, 3, .37, .99, 13.5, 1], [21, 3, .37, .87, 13.5, 1]])
    stats = json.loads((work/"lens_summary.json").read_text())["counts"]
    assert stats["redshift_conflict"] == 1 and stats["missing_stellar_mass"] == 1
    merged.write_text(merged.read_text().replace("0.32", "0.39", 1))
    bad = subprocess.run(cmd, capture_output=True, text=True)
    assert bad.returncode != 0 and "mismatch" in bad.stderr


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(), Path(tmp))
    print("DR8 lens reference checks passed")
