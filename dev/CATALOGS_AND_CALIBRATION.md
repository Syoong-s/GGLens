# Catalogs and calibration

## Precomputed group centers

`group-entry = file` reads one table and bypasses member and galaxy joins. The group reader and the shear reader share [selector resolution](../code/src/bcg_column_mapping.cpp) and [numeric validation](../doc/INPUTS.md#numeric-validation). Single-table readers validate every mapped position before sample selection, then use the original token for exact 64-bit ID parsing. Cuts use raw values indexed by physical column. The `direct-v3` cache key includes the sorted set of mapped positions, center fields, compiled operations and bounds. [Configuration](../doc/INPUTS.md#single-group-table)

## Lens catalog joins

The manifest scopes selected groups by `(block ID, Group ID)`. Rank 0 resolves catalog paths against the manifest directory and broadcasts the widths from the first data row of the first Group, Galaxy, and Member files. Each rank resolves the active column positions once. The Group scan applies half-open redshift and catalog-mass limits. It retains Group ID, group redshift, and the selection mass. The selected groups are gathered before resolving coordinates. [Column resolution](../code/src/bcg_dr9_rows.cpp)

`Dr9Rows` assigns a row to the rank whose byte interval contains the row's start. It keeps the first row after a newline and skips a leading fragment when the boundary cuts through a row. A rank can finish a row beyond its upper boundary. The reader skips the configured header, blank lines, and comments and handles an unterminated final row. It finds and parses required fields on demand using the common layout. Explicit IDs use 64-bit integer parsing. Row-based Group IDs use an exclusive MPI prefix sum after the selection scan. Row-based Galaxy IDs use a count pass over the byte ranges preceding the last rank so that matches can use full-file row numbers during the Galaxy scan.

For BCG, each block matches exactly one Member row with the configured brightest value per selected group. Requests are merged by canonical Galaxy path, including paths shared by NGC and SGC. Ranks gather the matching positions, configured photometry codes, and stellar masses converted to linear physical solar masses.

For LWC and NWC, every selected Member row contributes a Galaxy ID and the index of its group in the common lens table. For each unique Galaxy path, an exact shared ID selection uses a dense bitmap for suitable ID spans or a sparse set for wide spans. Requests are distributed by `Galaxy ID % number_of_ranks`. During the scan, workers route only matching positions to these owners, using batches of up to 262,144 data rows per reader. Owners detect missing or repeated IDs and accumulate group sums. MPI reduces the sums and every rank resolves the same centers.

For a member at right ascension $a$ and declination $d$, the sky vector is $\hat{n}=(\cos d\cos a,\cos d\sin a,\sin d)$. LWC uses the configured Galaxy luminosity as the positive weight in $\sum_i w_i\hat{n}_i$. NWC uses unit weights. Convert the summed direction to RA with `atan2(y,x)` and to Dec with `atan2(z,hypot(x,y))`. Wrap RA to `[0, 360)`. A group with no well-defined direction raises an error.

The `DR9_LENSES_V3` cache key includes the resolved positions, text formats, and field conventions used by the selected center, along with the selection limits, block IDs, and input paths, sizes, and modification times. Rank 0 reads the binary lens cache, checks row counts and center-specific fields, and broadcasts a valid lens table. Cache misses write a complete replacement through a unique temporary directory on the same filesystem. [Manifest and cache](../code/src/bcg_dr9_manifest.cpp) · [Lens loading](../code/src/esd_lenses.cpp) · [Centroids](../code/src/bcg_dr9_centroids.cpp)

## Source schema and cuts

Rank 0 resolves nonempty `int-*` and `ext-*` mappings against the first shear header. It preserves all physical positions and reports ambiguous names only for name-only selectors. If a selector has both a name and a position, it checks the label at that position. The first file defines the column width and order for the run. Readers skip their headers and validate every mapped position in the broadcast layout before duplicate grouping, including columns without a measurement destination or enabled cut.

Each source file is assigned by list position modulo the number of source workers. Rank 0 joins the source read for a single-rank run. With `max-dup` enabled, the duplicate cut compares consecutive RA and Dec against the start of their current group to a tolerance of `1e-7` degree. Groups over the limit are dropped before per-row cuts. Duplicate grouping ends at each file boundary. By default the reader sends rows directly to selection without allocating a duplicate-group buffer.

The specialized scalar cuts use `threshold >= -999.0` as the enable condition. Range rules under `[cut]` use inclusive boundaries, with a blank, `null`, or `-9999.0` denoting an unbounded side. Rank 0 compiles expressions once and broadcasts instructions with physical column indices. Readers reuse row and evaluation buffers. Finite rows failing a cut expression still count in duplicate groups. Pair selection uses `ext-zp-err` and passes the error through the source scratch records when enabled.

The CCD cut uses a sorted, deduplicated vector of IDs. An active list requires `ext-ccd-num`. The selector rounds that value to the nearest integer, with ties away from zero as in Fortran's `NINT`, and drops listed IDs before star-bar fitting and pair collection. The same selected rows feed both the FD calibration and ESD measurement.

The source quantities defined by the selector are

$$
\mathrm{SNR}=\frac{\mathrm{half\_light\_flux}}{\sqrt{A}},\qquad
d_{1/2}=2s_{\rm pix}\sqrt{A/\pi},\qquad
s_{\rm rel}=\frac{d_{1/2}-\mathrm{PSF\ FWHM}}{\mathrm{PSF\ FWHM}},
$$

where $A$ is `half_light_area` and $s_{\rm pix}$ is `[cut] pixel-scale` in arcsec/pixel (default 0.2628). The PSF FWHM must be in arcseconds on the same scale. The relative size, magnitude from `ext-mag-stellar-locus`, and SNR enter the star-bar stage. The exposure variant also uses an `ext-expo-num` near-integer exposure ID between 1 and 10,000,000.

An enabled exposure star-bar cut needs the exposure ID header name in `ext-expo-num`. [Header mapping](../code/src/bcg_shear_catalog.cpp) · [Cut logic](../code/src/bcg_shear_cuts.cpp)

## Star-bar selection

Fit the star bar after duplicate and simple row cuts. The size histogram uses 100 bins of width 0.04 over `[-2, 2)`. The magnitude histogram uses 20 unit bins starting at 10, with the reference's truncation convention. In the global mode, choose the strongest three-bin concentration in the permitted size range among magnitude bins with at least 100 rows. Collect nearby peaks within 0.05 in size and concentration of at least 0.6. Estimate the center and sample scatter using rows within 0.1 of the initial peak. The cut is the mean plus the configured multiplier times the scatter, with the code's fallback threshold when the peak or scatter estimate is insufficient. Global rejection removes rows at or below the cutoff when SNR is positive.

Per-exposure fitting uses its own size window around `[-0.5, 0.2]` when selecting peaks. The peak and mean stages use SNR above 40. Three clipping passes update the means and scatter, with a width floor of 0.005 on the scatter. The scatter stage uses positive SNR. Exposure IDs are collected with a bitmap, and the fits are evaluated in bounded batches. Failed exposures use the mean and scatter averaged over successful exposure fits, or the fixed fallback of 0.5 and 0.05 if every fit fails. The per-exposure cut takes precedence when enabled. It removes rows at or below the threshold for their exposure. [Star-bar code](../code/src/bcg_star_bar.cpp)

## Field distortion

Define $B_1=de-h_1$ and $B_2=de+h_1$. If `fd-corrected` is enabled, restore the raw moments when reading each quality-selected source row.

$$
G_{1,\rm raw}=G_{1,\rm cat}+gf_1B_1-gf_2h_2,\qquad
G_{2,\rm raw}=G_{2,\rm cat}+gf_2B_2-gf_1h_2.
$$

With self-calibration enabled, collect the union of post-cut source rows that make at least one pair in the selected radial and redshift ranges. Multiple lens matches of one row contribute once to the union. Distinct exposures remain separate rows. Each Cartesian component uses equal-width bins over `[-gf-lim, +gf-lim)`, with `selfcal-fd-bins` intervals. When the source FD cut is disabled, the grid half-width is 0.0015. Representative FD values are component-wise means within the retained calibration bins.

Measure each valid bin with the corresponding raw Cartesian moment and response $D=B_1$ or $B_2$. The FD solver selects exact global order statistics of $|G|$ in each component and FD bin. With $N$ source rows and $B=$ `selfcal-pdf-bins`, internal edge $i$ uses one-based rank $i\lfloor N/B\rfloor$. Eight distributed byte-histogram passes select the values, including rows on sparsely populated ranks. Row weights still enter the FD statistic. The magnitude ranks count each row once. The sign cost counts zero residuals in occupancy without adding to the sign difference.

For each FD bin and component, compute $s_{\mathrm{mean}}=\sum_iG_i/\sum_iD_i$ and $w_{\mathrm{seed}}=[\sum_i(G_i-s_{\mathrm{mean}}D_i)^2/\sum_iD_i^2]^{1/2}$. Start at $s_{\mathrm{mean}}\pm k w_{\mathrm{seed}}$, with `[calibration] selfcal-search-scale` supplying $k$ (default $10$). An undefined mean, a nonpositive or nonfinite seed width, or an unrepresentable interval yields an invalid FD point.

Keep the existing cost-difference-20 contraction and 200-point quadratic fit. Solve the quadratic as $Q(u)=Au^2+Bu+C$ in $u=(s-c)/w$; return $s=c-wB/(2A)$ and $\sigma_s=w/\sqrt{2A}$. The original finite, positive-curvature and interior-vertex requirements remain. There is no additional evaluation of the returned point's cost or new acceptance gate.

Rank 0 fits $g_{\rm measured}=(1+m)gf+c$ with inverse-variance weights and broadcasts the coefficients. Each component needs at least two valid, distinct FD points, and each gain $1+m$ must be positive. With self-calibration off, the INI supplies the coefficients. Apply them before pair rotation.

$$
\begin{aligned}
G_{1,\rm final} &= \frac{G_{1,\rm raw}-c_1B_1}{1+m_1}-gf_1B_1+gf_2h_2,\\
G_{2,\rm final} &= \frac{G_{2,\rm raw}-c_2B_2}{1+m_2}-gf_2B_2+gf_1h_2.
\end{aligned}
$$

The reported ESD errors condition on these fixed coefficients. The ESD header gives the effective coefficients and, when enabled, the calibration range and union size. [Restoration and correction](../code/include/bcg_calibration.hpp) · [FD line fit](../code/src/selfcalibration.cpp) · [FD sign solver](../code/src/selfcal_pdf.cpp)

### Optional beta weighting

For `selfcal-weight = beta-sum` assign each raw source row $w_s=\sum_{l\ {\rm accepted}}\Sigma_{\rm crit}^{-1}(l,s)$, using real lenses only. For the seed interval use $w_sG_s,w_sD_s$ in the sums above. Use the weighted FD mean and keep the magnitude edges on unweighted raw moments. In each residual cell, form $(\sum_s w_s\,{\rm sign}(G_s-gD_s))^2/(2\sum_s w_s^2)$. The weight stays outside the residual. The FD line uses the resulting point errors and the ordinary inverse-variance fit. Repeated measurements of a galaxy may remain correlated. The weighted FD spool uses 40 bytes per row per component, versus 16 for equal rows.
