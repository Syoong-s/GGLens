# Input catalogs

Set `shear-list` and `group-entry` in `[run]`. The compiled default `file` reads `group-file` as one table. Select `list` to read `group-list`. Both paths default to `group_catalogs.list`. Both paths may stay in one INI. The reader opens only the selected input. Use plain text with one record per line.

## Numeric validation

The shear reader checks every nonempty `int-*` and `ext-*` mapping. With `group-entry = file`, the single group table reader also checks every nonempty `grp-*` mapping, including the ID and coordinates of inactive centers. A name, a position, or both enable validation even when the corresponding cut is disabled. Within a custom layout, leave a mapping blank or omit it to ignore the column, provided no other mapping refers to it. A section without selectors uses its compiled layout.

Before selection, the reader skips the entire row if a mapped value is `NaN`, `+Inf`, `-Inf`, or has absolute value greater than `1e300`. Both `1e300` and `-1e300` pass this check. Missing or malformed mapped numbers stop the run, even if another field would exclude the row. The reader checks shear rows before counting duplicates. Single-table row IDs still count skipped data rows. The separate Group, Galaxy and Member files in list mode keep their own input rules.

## Single group table

Each row supplies one group. A CSV with an extra richness column can look like this.

```csv
ID,RA,DEC,Zp,log-halo-mass,BCG_RA,BCG_DEC,log-stellar-mass,LWC_RA,LWC_DEC,NWC_RA,NWC_DEC,Ngal
1,120,32,0.35,13.5,120.01,32.01,11.2,120.02,32,120.03,32,8
```

Keep your shear and calibration settings. The following example selects groups with at least five members.

```ini
[run]
group-entry = file
group-file = groups.csv

[measurement]
center = bcg

[group_file_columns]
fmt-delimiter = comma
fmt-header = true
fmt-mass-format = log10
fmt-stellar-mass-format =
fmt-stellar-mass-unit = h2_msun
grp-id = `ID`, 1
grp-ra = `RA`, 2
grp-dec = `DEC`, 3
grp-zp = `Zp`, 4
grp-log-halo-mass = `log-halo-mass`, 5
grp-bcg-ra = `BCG_RA`, 6
grp-bcg-dec = `BCG_DEC`, 7
grp-log-stellar-mass = `log-stellar-mass`, 8
grp-lwc-ra = `LWC_RA`, 9
grp-lwc-dec = `LWC_DEC`, 10
grp-nwc-ra = `NWC_RA`, 11
grp-nwc-dec = `NWC_DEC`, 12
grp-richness = `Ngal`, 13

[cut]
cut-richness = [`grp-richness`, 5, null]
```

Each run needs `grp-zp` and `grp-log-halo-mass`. The chosen center determines the extra required columns. Give coordinates in degrees.

| `center` | Required columns | Central point mass |
| --- | --- | --- |
| `group` | `grp-ra`, `grp-dec` | Zero |
| `bcg` | `grp-bcg-ra`, `grp-bcg-dec`, `grp-log-stellar-mass` | BCG stellar mass |
| `lwc` | `grp-lwc-ra`, `grp-lwc-dec` | Zero |
| `nwc` | `grp-nwc-ra`, `grp-nwc-dec` | Zero |

Leave unused columns blank or omit them. A blank `grp-id` uses one-based data row IDs before selection. Explicit IDs must be positive and unique among selected groups. A cut on `grp-id` requires a mapped column. All enabled group cuts use the original numeric values from the table, including masses before unit or logarithm conversions. The same double-precision expression evaluator runs group and source cuts. Avoid equality cuts on IDs above 2^53.

With `fmt-header = true` the first line contains the header, optionally beginning with `#`. Names alone match uniquely, ignoring case. A position with a name checks the header at that position. With `fmt-header = false`, remove all names and use positive column numbers starting at 1, for example `grp-zp = 4`. A name with a number also raises an error in this mode. [Format and unit settings](CONFIGURATION.md#single-group-table-columns)

Use separate output directories for distinct samples or centers to keep each `group_info.dat`. Older binaries cannot read snapshots with the new group center code.

## Group, Galaxy, and Member catalogs

The group list starts with the header shown below. Each block has four lines in order. Give it a unique positive number, followed by the Group, Galaxy, and Member paths. Resolve relative paths from the list's directory. Multiple blocks can use the same Galaxy file.

```text
# group_cat galaxy_cat member_cat
1
catalogs/DESIDR9_NGC_group
catalogs/DESIDR9_galaxy
catalogs/iDESIDR9_NGC_1
2
catalogs/DESIDR9_SGC_group
catalogs/DESIDR9_galaxy
catalogs/iDESIDR9_SGC_1
```

Set positions in `[group_columns]`, `[galaxy_columns]`, and `[member_columns]`. Each catalog type can have its own column count, order, and delimiter. Rank 0 reads the first data row of the first file of each type to establish the three widths. Every file and data row of a given type must use that layout. [Column settings and DR9 defaults](CONFIGURATION.md#group-galaxy-and-member-columns) · [Original DR9 layout](dr9.md)

With `delimiter = comma`, a field can be double-quoted and can contain commas and escaped double quotes on a single line. Comma and tab separators preserve empty fields, so unused empty columns keep their positions. A required numeric field must contain a number.

Group IDs are local to the block, and explicit Galaxy ID `0` is valid. With `id = 0` in a Group or Galaxy section, the first data record of each file has ID `1`. The configured header, comments, and blank lines do not receive IDs. Member records use the resulting numbers to reference those files.

Keep all member rows for LWC and NWC. For BCG, each selected group needs exactly one brightest-member row. Every required member must have a matching Galaxy ID.

For a BCG run with headered CSV files, the following settings map a Group file with `redshift,halo_mass` and a Galaxy file with `ra,dec,stellar_mass`. Both store linear masses. The Member file has `galaxy_id,group_id,central`, with `7` marking its brightest members.

```ini
[group_columns]
id = 0
redshift = 1
log-halo-mass = 2
mass-format = linear
delimiter = comma
header = true

[galaxy_columns]
id = 0
ra = 1
dec = 2
log-stellar-mass = 3
photometry-select = 0
mass-format = linear
delimiter = comma
header = true

[member_columns]
galaxy-id = 1
group-id = 2
brightest-flag = 3
brightest-value = 7
delimiter = comma
header = true
```

## Shear catalogs

The shear list contains each single shear catalog path per line. Relative paths are resolved from the list's directory. Blank lines and lines beginning with `#` can be used in the list.

```text
shear/tile_001.cat
shear/tile_002.cat
```

Each catalog starts with a whitespace-separated header, optionally beginning with `#`. Rank 0 resolves the layout from the first file. Use the same layout in all input files. When a name appears more than once, give the position explicitly for any mapping to one of those columns.

The standard shear block contains these columns.

```text
poly_chi2 xc yc sigma nstar imax jmax half_light_flux half_light_area flag psf_FWHM SNR_F ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity
```

Supply source RA, Dec, and photo-z through `ext-ra`, `ext-dec`, and `ext-zp`. RA and Dec are in degrees with ranges `[0, 360)` and `[-90, 90]`. A minimal header can use the layout below.

```text
# ra dec zphot g1 g2 de h1 h2 gf1 gf2 SNR_F
```

For that layout use ``ext-ra = `ra` ``, ``ext-dec = `dec` ``, and ``ext-zp = `zphot` `` under `[external_columns]`. Under `[shear_columns]`, map the seven shear and FD inputs and ``int-SNR_F = `SNR_F` `` for the weighted mean. For this header, ``int-g1 = `g1` ``, `int-g1 = 4` and ``int-g1 = `g1`, 4`` select the same column. In the DES layout with SNR_F in column 32, `int-SNR_F = 32` works as well. If the catalog lacks SNR_F, omit that mapping and set both PDF minima to zero. [Shear columns and cuts](CONFIGURATION.md#shear-columns)
