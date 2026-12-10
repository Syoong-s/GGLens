# Input catalogs

Set `group-list` and `shear-list` in the `[run]` section. Use plain-text lists and one record per line in the catalog files.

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

Each catalog starts with a whitespace-separated header, optionally beginning with `#`. Rank 0 resolves the layout from the first file. Names must be unique without regard to case, including the external columns in a combined catalog. Use the same layout in all input files. Rename duplicate names before combining catalogs.

The standard shear block contains these columns.

```text
poly_chi2 xc yc sigma nstar imax jmax half_light_flux half_light_area flag psf_FWHM SNR_F ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity
```

Supply source RA, Dec, and photo-z through `ext-ra`, `ext-dec`, and `ext-zp`. RA and Dec are in degrees with ranges `[0, 360)` and `[-90, 90]`. A minimal header can use the layout below.

```text
# ra dec zphot g1 g2 de h1 h2 gf1 gf2
```

For that layout use `ext-ra = ra`, `ext-dec = dec`, and `ext-zp = zphot` under `[external_columns]`. Under `[shear_columns]`, map the seven required `int-*` measurement keys to their header names. The full example uses `EXT_RA`, `EXT_DEC`, and `ZPHOT` for the external fields in a combined catalog. Set the mappings to your catalog's actual names, leave unused mappings blank, and configure the matching ranges under `[cut]`. [Shear columns and cuts](CONFIGURATION.md#shear-columns)
