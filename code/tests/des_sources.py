"""Small DESI / OzDES source-catalog regression, including a FITS round trip."""
import contextlib
from io import StringIO
import json
from pathlib import Path
import sys
import tempfile
import unittest

from astropy.io import fits
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "script"))
from des_spectra import prepare
from des_match import match


def write_table(path, name, fields):
    cols = [fits.Column(name=key, format=fmt, array=v) for key, fmt, v in fields]
    fits.BinTableHDU.from_columns(cols, name=name).writeto(path, checksum=True)


class CatalogTest(unittest.TestCase):
    def test_match(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(StringIO()):
            work = Path(tmp)
            desi, oz = work / "d.fits", work / "o.fits"
            write_table(desi, "ZCATALOG", [
                ("ZCAT_PRIMARY", "L", [True]*6+[False]),
                ("TARGETID", "K", np.arange(7)+2**54),
                ("TARGET_RA", "D", [359.99999, 20, 30, 40, 50, 60, 70]),
                ("TARGET_DEC", "D", [-20]*7), ("Z", "D", [.7]*7),
                ("ZWARN", "K", [0]*5+[1, 0]), ("DELTACHI2", "D", [80]*4+[10, 80, 80]),
                ("OBJTYPE", "3A", ["TGT"]*7), ("SPECTYPE", "6A", ["GALAXY"]*7)])
            write_table(oz, "OzDES", [
                ("OzDES_ID", "12A", ["oz%d" % i for i in range(5)]),
                ("raJ2000", "D", [10, 20.00001, 30.00001, 50, 60]), ("dej2000", "D", [-20]*5),
                ("z", "E", [.21, .7002, .93, .8, .9]), ("qop", "J", [4, 4, 4, 3, 4]),
                ("object_types", "20A", ["Photo-z"]*4+["SN_host,AGN"])])
            prepare(desi, oz, work)
            shard = work / "shards"
            shard.mkdir()
            src = [[ra, -20., .88, .04, 22., .3] for ra in (.00001, 10, 20, 30, 40, 40.00001, 50, 60, 70)]
            np.array(src).tofile(shard / "des_0.bin")
            np.array(src[:2]).tofile(shard / "des_1.bin")
            (shard / "sample.txt").write_text("2 2 11 0 11\n")
            match(work, work, .5, .001, 1)
            data = np.loadtxt(work / "source_spec.dat")
            np.testing.assert_allclose(data[:, 0], [.00001, 10, 20])
            np.testing.assert_allclose(data[:, 3], [.7, .21, .7])
            self.assertEqual(data.shape, (3, 7))
            report = json.loads((work / "summary.json").read_text())
            counts = report["counts"]
            self.assertEqual(counts["ambiguous_positions"], 2)
            self.assertEqual(counts["redshift_conflicts"], 1)
            self.assertEqual(counts["repeat_matches"], 2)
            self.assertEqual(counts["kept_desi"], 2)
            self.assertEqual(counts["kept_ozdes"], 1)
            self.assertIn(str(2**54+1), (work / "matches.tsv").read_text())

            # A repeated DES position with different photometry cannot contribute.
            conflict = np.array([src[2]], dtype=float)
            conflict[0, 4] += .01
            conflict.tofile(shard / "des_2.bin")
            (shard / "sample.txt").write_text("3 3 12 0 12\n")
            match(work, work, .5, .001, 1)
            counts = json.loads((work / "summary.json").read_text())["counts"]
            self.assertEqual(counts["photometry_conflicts"], 1)
            self.assertEqual(counts["kept"], 2)

            # Treat r=37.5 as a photometric floor, even with a normal i magnitude.
            src[2][5] = 37.5-src[2][4]
            np.array(src).tofile(shard / "des_0.bin")
            (shard / "sample.txt").write_text("2 2 11 0 11\n")
            match(work, work, .5, .001, 1)
            counts = json.loads((work / "summary.json").read_text())["counts"]
            self.assertEqual(counts["magnitude_floor"], 1)
            self.assertEqual(counts["kept"], 2)

            # The corruption guard must also catch a correctly sized file.
            with fits.open(desi) as hdus:
                offset = hdus[1].fileinfo()["datLoc"]
            with desi.open("r+b") as f:
                f.seek(offset)
                f.write(b"X")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                prepare(desi, oz, work)


if __name__ == "__main__":
    unittest.main()
