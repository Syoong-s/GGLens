"""Exercise the MPI lens loader with the same sample in several catalog layouts."""

import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile


GROUPS = (
    ((1, 0.2, 13.5), (2, 0.35, 13), (3, 0.37, 15)),
    ((1, 0.4, 13.5), (2, 0.375, 14), (3, 0.31, 12)),
)

# ID, RA, Dec, luminosity, log stellar mass, photometry code.
GALAXIES = (
    (0, 359, 0, 1, 10, 0),
    (2**53 + 1, 1, 0, 3, 11, 1),
    (17, 42, 0, 5, 10, 2),
    (2**53, 98, 0, 2, 9, 0),
    (37, 102, 0, 4, 12, 3),
)
MEMBERS = ((1, 2), (4, 5))  # One-based galaxy rows with the BCG listed last.

WIDE = """[group_columns]
id = 3
redshift = -1
log-halo-mass = 1
[galaxy_columns]
id = -2
ra = -1
dec = 1
luminosity = 5
log-stellar-mass = 3
photometry-select = -3
delimiter = comma
header = true
[member_columns]
galaxy-id = -1
group-id = 3
brightest-flag = 1
brightest-value = 7
delimiter = comma
header = true
"""

IMPLICIT_GROUP = """[group_columns]
id = 0
redshift = 1
log-halo-mass = 2
mass-format = linear
delimiter = comma
header = true
"""

IMPLICIT = IMPLICIT_GROUP + """[galaxy_columns]
id = 0
ra = -1
dec = 1
luminosity = 4
log-stellar-mass = 3
photometry-select = 0
mass-format = linear
delimiter = tab
header = true
[member_columns]
brightest-value = 7
"""

MINIMAL = IMPLICIT_GROUP + """[galaxy_columns]
id = 0
ra = 1
dec = 2
"""


def write_table(path, rows, separator=" ", header=False):
    preamble = ["   # comment preceding the first data row", ""]
    if header:
        preamble.insert(0, separator.join(f"header_{column}" for column in range(len(rows[0]))))
    # Comments, nonuniform line lengths, and no final newline exercise byte partition alignment.
    between_rows = "\n\t\n# " + "padding " * 23 + "\n"
    lines = []
    for row in rows:
        if separator == ",":
            out = io.StringIO()
            csv.writer(out, quoting=csv.QUOTE_ALL, lineterminator="").writerow(row)
            lines.append(out.getvalue())
        else:
            lines.append(separator.join(map(str, row)))
    path.write_text("\n".join(preamble) + "\n" + between_rows.join(lines))


def write_sample(root, layout):
    root.mkdir()
    implicit = layout in {"implicit", "minimal"}
    wide = layout == "wide"
    galaxy_rows = []
    for identifier, ra, dec, lum, log_mass, select in GALAXIES:
        if wide:
            row = (dec, 'spare, "quoted"', log_mass, ra + 5, lum) + ("",) * 16 + (select, identifier, ra)
        elif layout == "implicit":
            row = (dec, "", 10**log_mass, lum, ra)
        elif layout == "minimal":
            row = (ra, dec)
        else:
            row = (identifier, ra, dec, 0, 0, lum, 0, 0, 0, log_mass, 0, 0, 0, 0, select)
        galaxy_rows.append(row)
    galaxy_separator = "," if wide else "\t" if layout == "implicit" else " "
    write_table(root / "galaxies", galaxy_rows, galaxy_separator, wide or layout == "implicit")

    manifest = ["# group_cat galaxy_cat member_cat"]
    for block, (groups, members) in enumerate(zip(GROUPS, MEMBERS), 1):
        group_path = f"groups{block}"
        member_path = f"members{block}"
        manifest.extend((str(block), group_path, "galaxies", member_path))
        group_rows = []
        for identifier, z, mass in groups:
            if wide:
                group_rows.append((mass, "unused", identifier, z))
            elif implicit:
                group_rows.append((z, 10**mass))
            else:
                group_rows.append((identifier, len(members), 0, 0, z, mass, 0))
        write_table(root / group_path, group_rows, "," if implicit else " ", implicit)

        member_rows = []
        for index, row_number in enumerate(members):
            identifier = row_number if implicit else GALAXIES[row_number - 1][0]
            if wide:
                member_rows.append((7 if index else 2, "", 2, identifier))
            elif layout == "minimal":
                member_rows.append((identifier, 2))
            else:
                central_flag = 7 if implicit else 1
                member_rows.append((identifier, 2, central_flag if index else 2, 0))
        write_table(root / member_path, member_rows, "," if wide else " ", wide)
    (root / "catalogs.list").write_text("\n".join(manifest) + "\n")


def load(root, launcher, ranks, center, settings, cache=False, error=None):
    cache_line = "cache = 'lenses #1.dat' # Keep the hash in the filename\n" if cache else ""
    (root / "run.ini").write_text(
        f'[run]\ngroup-entry = list\ngroup-list = "catalogs.list" # Lens inputs\n{cache_line}'
        f"[measurement]\nlogm-max = 14.2\ncenter = {center} # Group center\nn-r-bins = 12 # Radial bins\n{settings}"
    )
    result = subprocess.run(launcher(ranks), cwd=root, capture_output=True, text=True, timeout=30)
    if error is not None:
        assert result.returncode != 0 and error in result.stderr, result.stdout + result.stderr
        return
    assert result.returncode == 0, result.stdout + result.stderr
    lenses = []
    for line in result.stdout.splitlines():
        if line.startswith("lens "):
            _, block, group, ra, dec, z, mass, galaxy, stellar, select = line.split()
            lenses.append((int(block), int(group), float(ra), float(dec), float(z),
                           float(mass), int(galaxy), float(stellar), int(select)))
    return lenses, result.stdout


def check_centers(lenses, center, implicit=False, ra_offset=0):
    assert len(lenses) == len(GROUPS), lenses
    for block, (lens, groups, members) in enumerate(zip(lenses, GROUPS, MEMBERS), 1):
        _, z, mass = groups[1]
        ra, galaxy_id, stellar, select = 0, -1, 0, 0
        if center == "bcg":
            galaxy_id, ra, _, _, log_stellar, select = GALAXIES[members[-1] - 1]
            ra += ra_offset
            stellar = 10**log_stellar
            if implicit:
                galaxy_id, select = members[-1], 0
        else:
            angles = [math.radians(GALAXIES[row - 1][1]) for row in members]
            weights = [GALAXIES[row - 1][3] if center == "lwc" else 1 for row in members]
            x = sum(w * math.cos(a) for w, a in zip(weights, angles))
            y = sum(w * math.sin(a) for w, a in zip(weights, angles))
            ra = math.degrees(math.atan2(y, x)) % 360
        assert lens[:2] == (block, 2), lens
        assert abs(math.remainder(lens[2] - ra, 360)) < 1e-11, lens
        assert lens[3:] == (0, z, mass, galaxy_id, stellar, select), lens


def check_single_table(root, launcher):
    root.mkdir()
    settings = """[run]
group-entry = file
group-list = ignored.list
group-file = direct.csv
cache = direct.bin
[measurement]
logm-max = 14.2
center = bcg
[group_file_columns]
fmt-delimiter = comma
fmt-header = true
fmt-mass-format = log10
fmt-stellar-mass-format = linear
fmt-stellar-mass-unit = msun
grp-id = `ID`, 1
grp-ra = 2
grp-dec = `dec`
grp-zp = 4, `Zp`
grp-log-halo-mass = 5
grp-bcg-ra = 6
grp-bcg-dec = 7
grp-log-stellar-mass = 8
grp-lwc-ra = 9
grp-lwc-dec = 10
grp-nwc-ra = 11
grp-nwc-dec = 12
grp-richness = `N,gal`, 13
grp-unused =
"""
    rows = [(12, 0, 0, .4, 13.4, 0, 0, 0, 0, 0, 0, 0, 3),
            (2**53+1, 3, -1, .3, 13, 5, -2, 1e11, 7, -3, 9, -4, 4),
            (21, 0, 0, .33, 14.2, 0, 0, 0, 0, 0, 0, 0, 5),
            (22, 4, 1, .32, 14, 6, 2, 1e10, 8, 3, 10, 4, 5)]
    path = root / "direct.csv"
    header = '# "ID",RA,DEC,Zp,log-halo-mass,BCG_RA,BCG_DEC,log-stellar-mass,LWC_RA,LWC_DEC,NWC_RA,NWC_DEC,"N,gal"'

    def write(rows, names=header):
        write_table(path, rows, ",")
        if names:
            path.write_text(names + "\n" + path.read_text())

    write(rows)

    def run(text, ranks=1, error=None):
        (root / "run.ini").write_text(text)
        result = subprocess.run(launcher(ranks), cwd=root, capture_output=True, text=True, timeout=30)
        log = result.stdout + result.stderr
        if error:
            assert result.returncode != 0 and error in log, log
            return
        assert result.returncode == 0, log
        return [line.split()[1:] for line in result.stdout.splitlines() if line.startswith("lens ")], log

    for name, col in (("group", 1), ("bcg", 5), ("lwc", 8), ("nwc", 10)):
        ini = settings.replace("center = bcg", "center = " + name)
        loaded, log = run(ini, 4)
        assert "from cache" not in log and len(loaded) == 2, log
        for actual, expected in zip(loaded, (rows[1], rows[3])):
            assert int(actual[1]) == expected[0]
            assert tuple(map(float, actual[2:6])) == (*expected[col:col+2], *expected[3:5])
            assert tuple(map(float, actual[6:])) == (-1, expected[7] if name == "bcg" else 0, 0)
        cached, log = run(ini)
        assert cached == loaded and "from cache" in log, log
    shifted, log = run(settings.replace("bcg-ra = 6", "bcg-ra = 9"))
    assert "from cache" not in log and float(shifted[0][2]) == 7, log
    implicit, _ = run(settings.replace("grp-id = `ID`, 1", "grp-id ="), 4)
    assert [int(row[1]) for row in implicit] == [2, 4]
    assert run(settings.replace("group-entry = file", ""))[0] == run(settings)[0]
    run(settings.replace("group-entry = file", "group-entry = list"), error="ignored.list")
    run(settings.replace("group-entry = file", "group-entry = auto"), error="expected list or file")
    run(settings.replace("group-file = direct.csv", "group-file ="), error="requires run.group-file")
    run("[run]\ngroup-entry = list\ngroup-list =\n", error="requires run.group-list")
    run(settings.replace("bcg-ra = 6", "bcg-ra = 7"), error="Group column assigned twice")
    run(settings.replace("grp-log-stellar-mass = 8", "grp-log-stellar-mass ="),
        error="Missing or empty column mapping group_file_columns.grp-log-stellar-mass")
    run(settings.replace("bcg-ra = 6", "bcg-ra = 90"), error="group_file_columns.grp-bcg-ra")
    run(settings.replace("grp-ra = 2", "grp-ra = `DEC`, 2"), error="Header mismatch")
    run(settings.replace("grp-ra = 2", "grp-ra = `absent`"), error="Missing group header")
    run(settings.replace("grp-zp = 4, `Zp`", "grp-zp ="), error="group_file_columns.grp-zp")
    run(settings.replace("grp-bcg-ra", "grp-BCG_RA"), error="lowercase")
    run("[run]\ngroup-entry = list\n[measurement]\ncenter = group\n", error="requires group-entry=file")
    run("[run]\ngroup-entry = list\n[cut]\ncut-id = [`grp-id`, 1, 1]\n", error="requires group-entry=file")
    no_star = settings.replace("center = bcg", "center = lwc").replace("grp-log-stellar-mass = 8", "")
    assert len(run(no_star + "[cut]\ncut-off = [`grp-unused`, null, null]\n")[0]) == 2
    run(no_star + "[cut]\ncut-star = [`grp-log-stellar-mass`, 10, null]\n", error="grp-log-stellar-mass")
    run(settings + "[cut]\ncut-test = [`grp-richness` + `ext-zp`, 0, null]\n", error="Cannot mix")
    run(settings + "[cut]\ncut-test = [`grp-unused`, 0, null]\n", error="group_file_columns.grp-unused")

    # Group cuts use raw catalog quantities, including inactive center columns.
    rule = "[cut]\ncut-sample = [`grp-richness`, 5, null]\n"
    filtered, log = run(settings + rule, 4)
    assert [row[1] for row in filtered] == ["22"] and "from cache" not in log, log
    assert "from cache" in run(settings + rule)[1]
    for config in (settings + rule.replace("5,", "4,"), settings.replace("`N,gal`, 13", "9") + rule):
        assert len(run(config)[0]) == 2
        assert run(settings + rule)[0] == filtered
    expression = """[cut]
cut-id = [`grp-id`, 22, 22]
cut-other = [abs(`grp-nwc-dec`) + `grp-richness`, 9, 9]
cut-mass = [log10(`grp-log-stellar-mass`), 10, 10]
"""
    assert run(settings + expression, 4)[0] == filtered
    run(settings.replace("`ID`, 1", "") + expression, error="group_file_columns.grp-id")
    write(rows, header.replace("NWC_RA", "RA"))
    run(settings.replace("grp-ra = 2", "grp-ra = `ra`"), error="Ambiguous group header")
    assert len(run(settings.replace("grp-ra = 2", "grp-ra = `ra`, 2"))[0]) == 2
    write(rows, None)
    numeric = settings.replace("fmt-header = true", "fmt-header = false").replace("`ID`, 1", "1").replace(
        "`dec`", "3").replace("4, `Zp`", "4").replace("`N,gal`, 13", "13")
    assert run(numeric + rule, 4)[0] == filtered
    for selector in ("`unused`", "`unused`, 2"):
        run(numeric.replace("grp-unused =", "grp-unused = " + selector), error="fmt-header=false")
    write([(*rows[1][:4], 1e13, *rows[1][5:])], None)
    linear = numeric.replace("fmt-mass-format = log10", "fmt-mass-format = linear").replace(
        "fmt-stellar-mass-format = linear", "fmt-stellar-mass-format =")
    assert tuple(map(float, run(linear)[0][0][5:8])) == (13, -1, 1e11)
    write(rows + [rows[1]])
    run(settings, 4, error="Duplicate group ID")
    write([(*rows[1][:5], 361, *rows[1][6:])])
    run(settings, error="Invalid group-file coordinates")
    write([(*rows[1][:7], 0, *rows[1][8:])])
    run(settings, error="Invalid BCG stellar mass")

    # Check all mapped positions, including the ID, inactive centers and custom fields.
    def changed(column, token):
        row = list(rows[1])
        row[column - 1] = token
        return row

    invalid = [(1, "NaN"), (1, "-Inf"), (1, "1e301"), (4, "nan"), (5, "Inf"),
               (6, "NaN"), (7, "+inf"), (8, "-1e301"), (9, "nan"), (3, "-inf"),
               (13, "1e301"), (13, "1e999")]
    write([changed(col, token) for col, token in invalid] +
          [changed(13, "1e300"), (*rows[3][:-1], "-1e300")])
    valid, _ = run(settings, 4)
    assert [int(row[1]) for row in valid] == [2**53 + 1, 22]
    assert run(settings)[0] == valid

    # The effective validation set must invalidate a cache even with no active cuts.
    write([changed(13, "NaN"), rows[3]])
    blank = settings.replace("grp-richness = `N,gal`, 13", "grp-richness =")
    assert len(run(blank)[0]) == 2
    disabled = settings + "[cut]\ncut-off = [`grp-richness`, null, null]\n"
    loaded, log = run(disabled, 4)
    assert "from cache" not in log and loaded == filtered, log
    assert "from cache" in run(disabled)[1]
    assert len(run(blank)[0]) == 2
    implicit, _ = run(settings.replace("grp-id = `ID`, 1", "grp-id ="), 4)
    assert [row[1] for row in implicit] == ["2"]

    # Unmapped text is harmless. Mapped text is an error even on rejected rows.
    write([changed(13, "12bad"), rows[3]])
    assert len(run(blank)[0]) == 2
    run(settings, error="column 13: 12bad")
    for z in ("NaN", 0.1):
        bad = changed(13, "bad")
        bad[3] = z
        write([bad, rows[3]])
        run(settings, error="column 13: bad")
    for token in ("bad", "1.5", "9223372036854775808"):
        write([changed(1, token), rows[3]])
        run(settings, error=f"column 1: {token}")
    write([(*changed(1, "1.5")[:-1], "NaN"), rows[3]])
    run(settings, error="column 1: 1.5")
    write([changed(13, ""), rows[3]])
    run(settings, error="column 13:")
    write([changed(13, "-inf")])
    run(settings, error="No groups survive mapped column validation")


def main():
    executable = Path(sys.argv[1]).resolve()

    def launcher(ranks):
        return [*sys.argv[2:], "-n", str(ranks), executable, "run.ini"]

    with tempfile.TemporaryDirectory(prefix="fq-catalogs-") as tmp:
        check_single_table(Path(tmp) / "direct", launcher)
        for layout, settings in (("dr9", ""), ("wide", WIDE), ("implicit", IMPLICIT)):
            root = Path(tmp) / layout
            write_sample(root, layout)
            for center in ("bcg", "lwc", "nwc"):
                for ranks in (1, 4):
                    lenses, _ = load(root, launcher, ranks, center, settings)
                    check_centers(lenses, center, implicit=layout == "implicit")

        root = Path(tmp) / "minimal"
        write_sample(root, "minimal")
        lenses, _ = load(root, launcher, 4, "nwc", MINIMAL)
        check_centers(lenses, "nwc", implicit=True)
        load(root, launcher, 4, "lwc", MINIMAL, error="galaxy_columns.luminosity")

        root = Path(tmp) / "wide"
        _, log = load(root, launcher, 1, "bcg", WIDE, cache=True)
        assert "from cache" not in log, log
        assert (root / "lenses #1.dat").is_file()
        lenses, log = load(root, launcher, 4, "bcg", WIDE, cache=True)
        assert "from cache" in log, log
        check_centers(lenses, "bcg")
        cache = root / "lenses #1.dat"
        binary = cache.read_bytes()
        key_size = int.from_bytes(binary[8:16], "little")
        key = binary[16:16+key_size].decode()
        cache.write_text(f"{key}\n{len(lenses)}\n" + "".join(" ".join(map(str, lens)) + "\n" for lens in lenses))
        lenses, log = load(root, launcher, 1, "bcg", WIDE, cache=True)
        assert "from cache" not in log and cache.read_bytes() == binary, log
        check_centers(lenses, "bcg")
        lenses, log = load(root, launcher, 4, "bcg", WIDE.replace("ra = -1", "ra = 4"), cache=True)
        assert "from cache" not in log, log
        check_centers(lenses, "bcg", ra_offset=5)
        load(root, launcher, 4, "bcg", WIDE.replace("ra = -1", "ra = -25"), error="galaxy_columns.ra")
    print("Catalog checks passed for DR9, reordered CSV, row IDs, minimal layouts, and cache changes.")


if __name__ == "__main__":
    main()
