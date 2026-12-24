"""Match DR8 brightest group galaxies to spectra. The group z stays the observed z."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from des_match import ARCSEC, xyz
from des_spectra import SPECTRUM, DR1_SHA256

BLOCK = 500_000
PAIR = np.dtype([("group", "<i8"), ("spec", "<i8"), ("sep", "<f8")])


def candidates(groups, spectra, radius, workers):
    # Chord length on the unit sphere handles the RA boundary and the poles.
    tree = cKDTree(xyz(spectra["ra"], spectra["dec"]))
    limit = 2*np.sin(radius/(2*ARCSEC))
    chunks = []
    for start in range(0, len(groups), BLOCK):
        g = groups[start:start+BLOCK]
        pos = xyz(g[:, 0], g[:, 1])
        d, j = tree.query(pos, k=2, distance_upper_bound=limit, workers=workers)
        one = np.flatnonzero(np.isfinite(d[:, 0]) & ~np.isfinite(d[:, 1]))
        many = np.flatnonzero(np.isfinite(d[:, 1]))
        # Expand only the multiple matches, retaining all possible associations.
        ix, ix_spec = one, j[one, 0]
        if len(many):
            hits = tree.query_ball_point(pos[many], limit, workers=workers)
            ix = np.r_[one, np.repeat(many, list(map(len, hits)))]
            ix_spec = np.r_[ix_spec, np.concatenate(hits).astype(np.int64)]
        a = np.empty(len(ix), dtype=PAIR)
        a["group"], a["spec"] = start+ix, ix_spec
        delta = np.linalg.norm(pos[ix]-tree.data[ix_spec], axis=1)
        a["sep"] = 2*ARCSEC*np.arcsin(delta/2)
        chunks.append(a)
        if start % 10000000 == 0:
            print("BCG positions processed", start+len(g), flush=True)
    pairs = np.concatenate(chunks)
    if not len(pairs):
        raise ValueError("No DR8 spectra within the search radius")
    return pairs


def resolve(pairs, groups, spectra, tolerance):
    # Sort by group, then separation. Use survey and quality only to break ties.
    s = spectra[pairs["spec"]]
    order = np.lexsort((s["row"], -s["quality"], s["survey"], pairs["sep"], pairs["group"]))
    p = pairs[order]
    group, spec = p["group"], p["spec"]
    first = np.r_[0, np.flatnonzero(group[1:] != group[:-1])+1]
    n = np.diff(np.r_[first, len(p)])
    z = spectra["z"][spec]
    low = np.minimum.reduceat(z, first)
    conflict = (np.maximum.reduceat(z, first)-low) > tolerance*(1+low)
    # Check across both caps, all chunks and even BCGs missing stellar mass.
    shared = np.bincount(spec)[spec] > 1
    ambiguous = np.logical_or.reduceat(shared, first)
    bad_mass = groups[group[first], 5] == 0
    status = np.ones(len(p), dtype=np.uint8)
    status[first] = 0
    for code, mask in [(2, conflict), (3, ambiguous), (4, bad_mass)]:
        status[np.repeat(mask, n)] = code
    counts = dict(candidates=len(p), matched_groups=len(first), multiple_spectra=int((n > 1).sum()),
                  redshift_conflict=int(conflict.sum()), ambiguous_group=int(ambiguous.sum()),
                  missing_stellar_mass=int(bad_mass.sum()), rejected=int((ambiguous | conflict | bad_mass).sum()))
    return p, status, counts


def convert(work, spec_dir, output, radius=0.5, tolerance=0.001, workers=1):
    if not (0 < radius <= 60 and 0 <= tolerance < 1 and workers > 0):
        raise ValueError("Invalid matching settings")
    cap = [line.split() for line in (work / "caps.txt").read_text().splitlines()]
    if [x[0] for x in cap] != ["NGC", "SGC"]:
        raise ValueError("Expected NGC then SGC")
    north, south = (int(x[1]) for x in cap)
    if (work / "bcg.bin").stat().st_size != (north+south)*48:
        raise ValueError("Incomplete DR8 extraction")
    g = np.memmap(work / "bcg.bin", mode="r", dtype="<f8", shape=(north+south, 6))
    meta = json.loads((spec_dir / "spectra.json").read_text())
    if meta["desi_sha256"] != DR1_SHA256:
        raise ValueError("Use the verified DR1 spectra from des_spectra.py")
    s = np.fromfile(spec_dir / "spectra.bin", dtype=SPECTRUM)
    if len(s) != meta["desi_kept"]+meta["ozdes_kept"]:
        raise ValueError("Incomplete spectroscopy")
    pairs = candidates(g, s, radius, workers)
    p, status, counts = resolve(pairs, g, s, tolerance)
    keep = p[status == 0]
    if not len(keep) or len(keep)+counts["rejected"] != counts["matched_groups"]:
        raise ValueError("Invalid or empty DR8 selection")
    ig, js = keep["group"], keep["spec"]
    counts.update(groups=len(g), kept=len(keep), ngc=int((ig<north).sum()), sgc=int((ig>=north).sum()),
                  desi=int((s["survey"][js]==1).sum()), ozdes=int((s["survey"][js]==2).sum()))
    print("After matching:", counts, flush=True)
    output.mkdir(exist_ok=True, parents=True)
    with (output / "lens_spec.dat.part").open("w") as f:
        for start in range(0, len(keep), BLOCK):
            a = keep[start:start+BLOCK]
            m = g[a["group"]]
            data = np.column_stack((m[:, :3], s["z"][a["spec"]], m[:, 3:5]))
            if not np.isfinite(data).all():
                raise ValueError("Non-finite DR8 lens")
            np.savetxt(f, data, fmt="%.6f %.6f %.4f %.17g %.4f %d")
    # All indices are one-based in the audit. The kept rows have lens_spec.dat order.
    with (output / "lens_matches.tsv.part").open("w") as f:
        f.write("merged_row\tcap\tgroup_id\tsurvey\tfits_row\tsep_arcsec\tstatus\n")
        for start in range(0, len(p), BLOCK):
            a = p[start:start+BLOCK]
            idx = a["group"]
            src = s[a["spec"]]
            audit = np.column_stack((idx+1, 1+(idx>=north), idx+1-north*(idx>=north), src["survey"],
                                     src["row"], a["sep"], status[start:start+len(a)]))
            np.savetxt(f, audit, fmt="%d\t%d\t%d\t%d\t%d\t%.10g\t%d")
    perc = [0, 5, 50, 95, 100]
    report = dict(counts=counts, radius_arcsec=radius, dz_over_1plusz=tolerance, percentiles=perc,
                  sep_arcsec=np.percentile(keep["sep"], perc).tolist(),
                  z_observed=np.percentile(g[ig, 2], perc).tolist(),
                  z_bcg_spec=np.percentile(s["z"][js], perc).tolist(),
                  cap={"1": "NGC", "2": "SGC"}, survey={"1": "DESI DR1", "2": "OzDES DR2"},
                  status={"0": "keep", "1": "repeat", "2": "redshift conflict",
                          "3": "spectrum near multiple BCGs", "4": "missing BCG stellar mass"})
    for name in ("lens_spec.dat", "lens_matches.tsv"):
        (output / (name+".part")).replace(output / name)
    (output / "lens_summary.json").write_text(json.dumps(report, indent=2)+"\n")
    (output / "photoz_lens.ini").write_text(
        "[photoz_lens_columns]\npath = "+str((output/"lens_spec.dat").resolve())+
        "\nfmt-header = false\nfmt-delimiter = whitespace\nra = 1\ndec = 2\n"
        "z-phot = 3\nz-spec = 4\nlog-mh = 5\nrichness = 6\n")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "spec_dir", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--radius", type=float, default=0.5)
    parser.add_argument("--tolerance", type=float, default=0.001)
    parser.add_argument("--workers", type=int, default=1)
    convert(**vars(parser.parse_args()))
