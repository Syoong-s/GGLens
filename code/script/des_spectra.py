"""Read DESI DR1 and OzDES DR2 FITS in bounded chunks for DES matching."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from astropy.io import fits

# DESI DR1 Iron v1, zall-pix-iron.fits, July 2026 DESINAME revision.
# The release's internal FITS CHECKSUM is stale. Verify the entire file against
# https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/redux_iron_zcatalog_v1.sha256sum
DR1_SHA256 = "2d95ad99361039b556c402b49e0e7c84df5f00106dc5731d44476a58b128b49b"
DR1_BYTES = 22371272640

# Keep the source row (one based) as well as a survey-specific ID for audit.
SPECTRUM = np.dtype([("ra", "<f8"), ("dec", "<f8"), ("z", "<f8"), ("survey", "u1"),
                     ("row", "<i8"), ("id", "S32"), ("quality", "<f8")])


def valid(ra, dec, z):
    return (ra >= 0) & (ra < 360) & (dec >= -90) & (dec <= 90) & (z > 0) & (z <= 5)


def prepare(desi, ozdes, directory):
    out = directory / "spectra.bin"
    tmp = out.with_suffix(".part")
    report = {"desi": str(desi.resolve()), "ozdes": str(ozdes.resolve())}
    counts = Counter()
    with tmp.open("wb") as stream, fits.open(desi, memmap=True, character_as_bytes=True) as hdus:
        hdu = hdus["ZCATALOG"]
        print("Checking FITS integrity", hdu.header["NAXIS2"], flush=True)
        check = hdu.verify_checksum()
        report["desi_checksum"] = int(check)
        print("FITS checksum (1 valid, 0 failure, 2 absent):", check, flush=True)
        if desi.stat().st_size == DR1_BYTES:
            sha = hashlib.sha256()
            with desi.open("rb") as f:
                for block in iter(lambda: f.read(16*1024*1024), b""):
                    sha.update(block)
            report["desi_sha256"] = sha.hexdigest()
            if sha.hexdigest() != DR1_SHA256:
                raise ValueError("DESI DR1 release checksum mismatch")
            print("Verified published DR1 SHA-256:", sha.hexdigest(), flush=True)
        elif check != 1:
            raise ValueError("DESI checksum mismatch. Do not use this file for calibration.")
        # Read the raw logical byte. Astropy otherwise silently maps a null to False.
        raw = hdu.data.view(np.ndarray)
        primary = raw["ZCAT_PRIMARY"]
        if primary.dtype.itemsize != 1 or hdu.columns["ZCAT_PRIMARY"].format != "L":
            raise ValueError("Unexpected FITS logical format")
        counts["desi_rows"] = len(raw)
        for i in range(0, len(raw), 250000):
            a = raw[i:i+250000]
            flag = a["ZCAT_PRIMARY"].view("u1")
            bad = np.flatnonzero((flag != ord("T")) & (flag != ord("F")))
            counts["desi_undefined_primary"] += len(bad)
            if len(bad):
                raise ValueError(f"Invalid DESI primary flag at FITS table row {i+bad[0]+1}")
            ra, dec, z = a["TARGET_RA"], a["TARGET_DEC"], a["Z"]
            ok = ((flag == ord("T")) & (a["ZWARN"] == 0) & (a["OBJTYPE"] == b"TGT")
                  & (a["SPECTYPE"] == b"GALAXY") & valid(ra, dec, z))
            counts["desi_basic"] += int(ok.sum())
            ok &= np.isfinite(a["DELTACHI2"]) & (a["DELTACHI2"] >= 40)
            counts["desi_kept"] += int(ok.sum())
            s = np.empty(int(ok.sum()), dtype=SPECTRUM)
            s["ra"], s["dec"], s["z"] = ra[ok], dec[ok], z[ok]
            s["survey"], s["row"] = 1, i+np.flatnonzero(ok)+1
            s["id"], s["quality"] = a["TARGETID"][ok], a["DELTACHI2"][ok]
            s.tofile(stream)
        print(counts, flush=True)
        with fits.open(ozdes, memmap=True) as hdus2:
            tab = hdus2[1]
            report["ozdes_checksum"] = int(tab.verify_checksum())
            if not report["ozdes_checksum"]:
                raise ValueError("OzDES checksum mismatch")
            o = tab.data
            counts["ozdes_rows"] = len(o)
            galaxy = re.compile(r"^(photo-z|photoz|sn_host|sn_host_faint|sn_free_host|brightgalaxy|lrg|"
                                r"redmagic|elg|radiogalaxy_i{1,2}|clustergalaxy_i{1,2}|devils|sparcs|cooke_host)$", re.I)
            def target(types):
                keys = [v.strip() for v in types.split(",")]
                return (any(galaxy.fullmatch(v) for v in keys)
                        and not re.search(r"AGN|QSO|star|transient|VarObj", types, re.I))
            ok = ((o["qop"] == 4) & valid(o["raJ2000"], o["dej2000"], o["z"]))
            counts["ozdes_q4"] = int(ok.sum())
            ok &= np.array([target(t) for t in o["object_types"]])
            counts["ozdes_kept"] = int(ok.sum())
            s = np.empty(int(ok.sum()), dtype=SPECTRUM)
            s["ra"], s["dec"], s["z"] = o["raJ2000"][ok], o["dej2000"][ok], o["z"][ok]
            s["survey"], s["row"] = 2, np.flatnonzero(ok)+1
            s["id"], s["quality"] = o["OzDES_ID"][ok], o["qop"][ok]
            s.tofile(stream)
    if not counts["desi_kept"] or not counts["ozdes_kept"]:
        raise ValueError("Empty spectroscopic sample")
    tmp.replace(out)
    report.update(counts)
    (directory / "spectra.json").write_text(json.dumps(report, indent=2)+"\n")
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("desi", type=Path)
    parser.add_argument("ozdes", type=Path)
    parser.add_argument("directory", type=Path)
    prepare(**vars(parser.parse_args()))
