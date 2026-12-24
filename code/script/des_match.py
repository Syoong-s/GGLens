"""Cross-match selected DES sources to cleaned spectra on the sphere."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from des_spectra import SPECTRUM

SURVEY = {1: "desi", 2: "ozdes"}
ARCSEC = 180 * 3600 / np.pi
COLUMNS = ["ra", "dec", "z-phot", "z-spec", "z-phot-err", "mag", "color"]


def xyz(ra, dec):
    lon, lat = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))


def candidates(spectra, shards, radius, workers, counts):
    """Query all candidates, including second matches. Do not mask z outliers."""
    ranks, files, rows, bad, expected = map(int, (shards / "sample.txt").read_text().split())
    counts.update(dict(shear_files=files, selected_exposures=rows, bad_photometry=bad))
    tree = cKDTree(xyz(spectra["ra"], spectra["dec"]))
    limit = 2*np.sin(radius/(2*ARCSEC))
    pairs = []
    for i in range(ranks):
        path = shards / f"des_{i}.bin"
        if path.stat().st_size % 48:
            raise ValueError(f"Incomplete DES record in {path}")
        with path.open("rb") as stream:
            while True:
                src = np.fromfile(stream, dtype="<f8", count=6*500000).reshape(-1, 6)
                if not len(src):
                    break
                counts["des_records"] += len(src)
                pos = xyz(src[:, 0], src[:, 1])
                dist, _ = tree.query(pos, distance_upper_bound=limit, workers=workers)
                hit = np.flatnonzero(np.isfinite(dist))
                if not len(hit):
                    continue
                groups = tree.query_ball_point(pos[hit], limit, workers=workers)
                ix = np.repeat(hit, [len(x) for x in groups])
                j = np.fromiter((k for group in groups for k in group), dtype=np.int64)
                d = np.linalg.norm(pos[ix] - tree.data[j], axis=1)
                sep = 2 * ARCSEC * np.arcsin(d/2)
                pairs.append(np.column_stack((src[ix], j, sep)))
        if (i+1) % 20 == 0:
            print(f"Matched {i+1}/{ranks} shards", flush=True)
    if counts["des_records"] != expected or not pairs:
        raise ValueError("Incomplete DES extraction or no sky matches")
    return np.concatenate(pairs)


def resolve(pairs, spectra, tolerance, counts):
    """One entry per position, with one unambiguous, consistent spectrum."""
    # Sort and collapse exact repeats, including repeated exposures in other shards.
    p = np.unique(pairs, axis=0)
    counts["repeat_matches"] = len(pairs)-len(p)
    index = p[:, 6].astype(np.int64)
    s = spectra[index]
    start = np.r_[0, np.flatnonzero(np.any(p[1:, :2] != p[:-1, :2], axis=1))+1]
    size = np.diff(np.r_[start, len(p)])
    group = np.repeat(np.arange(len(start)), size)
    counts["matched_des_positions"] = len(start)

    lo = np.minimum.reduceat(s["z"], start)
    hi = np.maximum.reduceat(s["z"], start)
    inconsistent = hi-lo > tolerance*(1+lo)
    phot = np.any(p[:, 2:6] != p[start[group], 2:6], axis=1)
    bad_photometry = np.logical_or.reduceat(phot, start)
    # In this DES sample the repeated r=37.5 floor produces r-i > 17.
    # Mark that exact value in either band without imposing a general color cut.
    mags = np.column_stack((p[:, 4], p[:, 4]+p[:, 5]))
    floor = np.any(np.isclose(mags, 37.5, rtol=0, atol=1.e-8), axis=1)
    bad_magnitude = np.logical_or.reduceat(floor, start)
    # A spectrum within the radius of two DES objects is ambiguous for both.
    _, inv = np.unique(index, return_inverse=True)
    first = np.full(inv.max()+1, len(p), dtype=np.int64)
    np.minimum.at(first, inv, group)
    ambiguous = np.zeros(len(first), dtype=bool)
    np.logical_or.at(ambiguous, inv, first[inv] != group)
    bad_match = np.logical_or.reduceat(ambiguous[inv], start)
    counts["ambiguous_spectra"] = int(ambiguous.sum())
    counts["positions_with_multiple_candidates"] = int((size > 1).sum())
    counts["both_surveys"] = int(np.count_nonzero(
        np.minimum.reduceat(s["survey"], start) != np.maximum.reduceat(s["survey"], start)))

    # Prefer the closest position. Break exact ties by survey, quality, FITS row.
    order = np.lexsort((s["row"], -s["quality"], s["survey"], p[:, 7], group))
    status = np.full(len(p), "repeat_spectrum", dtype="U20")
    status[order[start]] = "keep"
    status[inconsistent[group]] = "redshift_conflict"
    status[bad_match[group]] = "ambiguous_position"
    status[bad_photometry[group]] = "photometry_conflict"
    status[bad_magnitude[group]] = "magnitude_floor"
    counts["redshift_conflicts"] = int(inconsistent.sum())
    counts["ambiguous_positions"] = int(bad_match.sum())
    counts["photometry_conflicts"] = int(bad_photometry.sum())
    counts["magnitude_floor"] = int(bad_magnitude.sum())
    counts["rejected_positions"] = int((inconsistent | bad_match | bad_photometry | bad_magnitude).sum())
    return p, s, status


def write_output(directory, p, s, status, counts, meta):
    keep = status == "keep"
    a = p[keep]
    data = np.column_stack((a[:, :3], s["z"][keep], a[:, 3:6]))
    counts["kept"] = len(a)
    if not len(a) or not np.isfinite(data).all() or len(a)+counts["rejected_positions"] != counts["matched_des_positions"]:
        raise ValueError("Failed final catalog checks")
    if len(np.unique(a[:, :2], axis=0)) != len(a) or len(np.unique(a[:, 6])) != len(a):
        raise ValueError("Duplicated position or spectrum")
    for key, name in SURVEY.items():
        mask = s["survey"][keep] == key
        counts["kept_"+name] = int(mask.sum())
        if not mask.any():
            raise ValueError(f"No clean matches for {name}")
        np.savetxt(directory / f"source_spec_{name}.dat", data[mask], fmt="%.17g")
    main = directory / "source_spec.dat"
    np.savetxt(main, data, fmt="%.17g")
    with (directory / "matches.tsv").open("w") as f:
        f.write("status\tsurvey\tfits_row\tid\tquality\tra_spec\tdec_spec\tz_spec\tra_des\tdec_des\tsep_arcsec\n")
        for row, spec, flag in zip(p, s, status):
            q = [flag, SURVEY[spec["survey"]], spec["row"], spec["id"].decode().strip(), spec["quality"],
                 spec["ra"], spec["dec"], spec["z"], row[0], row[1], row[7]]
            f.write("\t".join(map(str, q))+"\n")
    ini = ["[photoz_source_columns]", f"path = {main.resolve()}", "fmt-header = false",
           "fmt-delimiter = whitespace"] + [f"{col} = {i+1}" for i, col in enumerate(COLUMNS)]
    (directory / "photoz_source.ini").write_text("\n".join(ini)+"\n")
    meta["counts"] = dict(counts)
    meta["percentiles"] = [0, 5, 50, 95, 100]
    for name, values in [("sep_arcsec", a[:, 7]), ("z_phot", data[:, 2]), ("z_spec", data[:, 3]),
                         ("mag_i", data[:, 5]), ("r_minus_i", data[:, 6])]:
        meta[name] = np.percentile(values, meta["percentiles"]).tolist()
    (directory / "summary.json").write_text(json.dumps(meta, indent=2)+"\n")
    print(json.dumps(meta, indent=2), flush=True)


def match(work, directory, radius, tolerance, workers):
    if not (0 < radius <= 60 and 0 <= tolerance < 1 and workers > 0):
        raise ValueError("Check radius, tolerance or worker count")
    meta = dict(radius_arcsec=radius, dz_over_1plusz=tolerance,
                spectroscopy=json.loads((work / "spectra.json").read_text()))
    spectra = np.fromfile(work / "spectra.bin", dtype=SPECTRUM)
    if len(spectra) != sum(meta["spectroscopy"][key+"_kept"] for key in SURVEY.values()):
        raise ValueError("Truncated spectroscopic input")
    counts = Counter()
    pairs = candidates(spectra, work / "shards", radius, workers, counts)
    p, s, status = resolve(pairs, spectra, tolerance, counts)
    directory.mkdir(parents=True, exist_ok=True)
    write_output(directory, p, s, status, counts, meta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--radius", type=float, default=0.5, help="Search radius in arcseconds")
    parser.add_argument("--tolerance", type=float, default=0.001, help="Max duplicate dz/(1+z)")
    parser.add_argument("--workers", type=int, default=1)
    match(**vars(parser.parse_args()))
