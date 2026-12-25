# ESD and covariance

## Pair geometry and units

`Cosmology` tabulates the flat matter-plus-Lambda comoving distance in `Mpc/h`. It uses 4,001 points through redshift 5, Simpson integration per interval, and cubic Hermite interpolation with exact end slopes. The integrand is $2998/E(z)$, where $E(z)^2=\Omega_m(1+z)^3+1-\Omega_m$.

For each source chunk, build a KD tree of source sky vectors. Query a chord distance of $2\sin(R_{\max}/(2\chi_l))$ around each lens. Retain pairs with $z_s>z_l+\mathrm{dz\_min}+k\sigma_{z_s}$ and a projected radius in $[R_{\min},R_{\max})$. When `dz-err-k` is `0` or `-9999.0`, the redshift condition reduces to $z_s>z_l+\mathrm{dz\_min}$. The radius uses the great-circle angle.

$$
R=\chi_l\,\operatorname{atan2}\left(\left\lVert\hat n_s\times\hat n_l\right\rVert,\;\hat n_s\cdot\hat n_l\right).
$$

For the source-local angle $\phi$ from east toward north, let $c_n=\cos(n\phi)$ and $s_n=\sin(n\phi)$. The stored moments and responses use these conventions.

$$
\begin{aligned}
G_t &= -(G_1c_2+G_2s_2), & G_\times &= G_1s_2-G_2c_2,\\
U_t &= -(h_1c_4+h_2s_4), & \beta &= \frac{10^{12}\chi_l(\chi_s-\chi_l)(1+z_l)}{1.661\times10^{18}\chi_s},\\
D_t &= \beta(de+U_t), & D_\times &= \beta(de-U_t).
\end{aligned}
$$

Here $\beta$ is inverse comoving critical density in `pc²/(h Msun)`. The source catalog photo-z supplies $z_s$. Distances and responses use the group redshift for all three center choices. The bin coordinates are logarithmically spaced and the effective radius is $\exp(\sum_i\log R_i/N_{\rm pair})$. [Distance and search code](../code/include/bcg_physics.hpp) · [Pair creation](../code/src/esd_pairs.cpp)

## Scratch and sky regions

The run creates a unique scratch subtree with one subdirectory per rank. The optional star-bar fit uses aligned source and metadata streams and deletes each source segment after reading it. The geometry pass records each matched catalog row once per rank. The shared table stores five double moments, three double sky-coordinate and redshift values, and one 32-bit source index (68 bytes). Self-calibration collects the raw FD source union during the same match. The shared table temporarily holds two additional FD values per source and compacts in place after applying the fitted coefficients.

Each radial bin tracks the pair count, summed log radius, and a lens participation bitmap. Within each source chunk and lens group, the indexed spool stores source indices in KD-tree traversal order. Dense groups of up to 64 indices use a bitmap and sparse groups use variable-length deltas. Scans reconstruct the bearing, response and rotated moments from the shared source table in the original pair order. With manual calibration and disjoint lens apertures, the matcher writes the projected pairs directly as four doubles, a 32-bit lens index and a float32 inverse critical density (40 bytes). The new geometry field supports the [reduced-shear response](REDUCED_SHEAR.md); the original double-precision ESD denominator is unchanged.

The two component histograms and the projected pair cache share up to half of `memory-mb`. An indexed bin can cache projected pairs up to one eighth of `memory-mb` within that allowance. Larger indexed bins keep their compressed layout on disk and stream the uncached pairs into the statistic. The program removes completed bin files and drops the shared source table when the last indexed bin releases it.

Build the region list from the union of lenses in nonempty mean bins and PDF bins with at least as many pairs as magnitude intervals for their solver. NGC and SGC contribute to one sky sample. Rank 0 seeds spherical k-means with a fixed-seed sample, up to the requested count or the number of eligible lenses. Worker ranks assign by maximum dot product and reduce the vector sums. Lloyd iterations stop when the labels stabilize or reach 32 iterations. Empty regions are removed and labels are compacted. Every radius uses the same sky regions. A lens seen only in bins with too few pairs contributes its deleted pair count to the nearest populated region. The fitted lens sample uses the lenses in eligible bins. The fixed fit inputs use the same lens sample and average over lenses with equal weight. [Scratch code](../code/src/bcg_stream.cpp) · [Pair store](../code/src/bcg_pair_store.cpp) · [Region assignment](../code/src/esd_regions.cpp)

## SNR_F mean

The full annulus selects the mean when $N_{\rm pair}<$ `pdf-min-pairs` (160) or $N_{\rm src}<$ `pdf-min-sources` (80). Each minimum may be zero. Empty annuli remain invalid. An exact pair of catalog coordinates (`ext-ra`, `ext-dec`) identifies a source across ranks, lenses and exposures within this annulus. The source count and method are independent of the measured shear.

For source $s$ with $n_s$ pairs in the **full** annulus and observation $i$, let $x_i=\mathrm{SNR}_{F,i}/q$, where `mean-snrf-scale` sets $q$ (default 7). Both components use the unrotated normalization $N_i=de_i$. Only the calibrated numerator is rotated into the selected component.

$$
w_i=\frac{x_i^2}{1+n_s x_i^4},\qquad
\widehat{\Delta\Sigma}_a=
\frac{\sum_i w_i\beta_i G_{a,i}}{\sum_i w_i\beta_i^2 N_i},
\quad a\in\{t,\times\}.
$$

The reducer keeps the pair weights fixed for delete-one samples and subtracts the contributions of the deleted sky region. A nonpositive denominator or a nonfinite ratio invalidates that estimate. An empty deletion sample gets the too-few status. Failed replicas remain available to the normal covariance checks, with no fallback solver.

Reaching both minima on a single rank already guarantees PDF-SYM globally. At that point the rank discards the mean inputs. Otherwise the code merges position multiplicities over MPI before constructing the sky partitions. Long runs of repeated positions use a bounded scratch stream aligned with the calibrated pair scan. Real and random stacks are evaluated separately. [Mean implementation](../code/src/esd_mean.cpp)

## PDF_SYM estimates

For each radial bin and component, use the residual $y=G-\Delta\Sigma D$. Select trial values of $\Delta\Sigma$ by minimizing the sign-count statistic

$$
\chi^2(\Delta\Sigma)=\sum_b
\frac{(N_{b,+}-N_{b,-})^2}{2N_{b,\mathrm{total}}}.
$$

Only populated bins contribute. The full sample and each retained sample select their own global order statistics in $|G|$. A distributed byte-wise selection counts only prefixes containing requested boundaries. Rank $i\lfloor N/B\rfloor$ gives internal boundary $i$ for $B=$ `pdf-bins + 1` ordinary or `pdf-sparse-bins + 1` local magnitude intervals. This agrees with the single-rank ShapeNoise initialization and is independent of MPI partitioning. Tied magnitudes can give repeated boundaries.

Each component of the full sample and every retained sample independently computes

$$
s_{\mathrm{mean}}=\frac{\sum_i G_i}{\sum_i D_i},\qquad
w_{\mathrm{seed}}=\sqrt{\frac{\sum_i(G_i-s_{\mathrm{mean}}D_i)^2}{\sum_iD_i^2}}.
$$

The initial interval is $[s_{\mathrm{mean}}-k w_{\mathrm{seed}},s_{\mathrm{mean}}+k w_{\mathrm{seed}}]$, with `[measurement] pdf-search-scale` supplying $k$ (default $10$). The sums use the actual retained pairs, including signed responses. An undefined mean, a nonpositive or nonfinite seed width, or an unrepresentable interval returns the invalid-curve status.

After the mean check, `pdf-sparse-max-pairs` applies to the full annulus count, including equality. A positive threshold selects the sparse search for both components and every deletion of a qualifying annulus. The default is 3000 and zero disables the sparse search. The sparse solver evaluates 193 equally spaced trials, smooths only the interior costs with weights $(1,2,1)/4$, and follows the connected interval around the lowest smoothed point out to `pdf-sparse-rise` on both sides (default 5). Disconnected minima are counted in the log. Missing crossings expand the affected sides by the current span up to four times. A bracket narrower than 24 grid intervals is padded and rescanned at higher resolution, with at most 12 localization passes. The final 200-point quadratic uses fresh raw costs between the crossings. Failed searches keep the existing failure statuses.

For other annuli the original solver expands an unbracketed interval and compares the two quarter-point costs to the midpoint. Each side whose cost exceeds the midpoint by `pdf-rise` (default 20) contracts to its quarter point. The final fit uses 200 uniformly spaced trials, with the quadratic solved in local scaled coordinates and its vertex mapped directly back to ESD units. The existing positive-curvature and finite interior-vertex requirements remain. The returned vertex is not evaluated with another sign-count scan and no additional cost or stability acceptance gate is applied.

Each bin stores one status per component for the full sample and each deletion. Codes 0, 1, 2 and 3 represent success, too few pairs, failure to bracket and an invalid seed, quadratic or contracted interval. Deleting a region with zero pairs returns the full fit exactly.

Samples requesting identical trials share the pair scan. The union of their magnitude edges gives full counts, and each sample subtracts its own region at its own boundaries. In each bin the cost is the squared signed count divided by twice the total count. A zero residual contributes to the total. [Quantile selection](../code/src/bcg_jackknife_edges.cpp) · [Trial histograms](../code/src/bcg_jackknife_histogram.cpp) · [Independent fits](../code/src/bcg_jackknife_fit.cpp)

## Full radial covariance

The default `jackknife-weight = equal` centers the deletion values across all sky regions. The option `jackknife-weight = pair` uses the deleted pair fraction $f_{ki}$ for sky region $k$ in radial bin $i$, with $m_i$ populated regions. For full ESD $d_i$ and retained ESD $d_{i,-k}$, the unequal-group pseudovalue and its center are

$$
p_{ki}=d_i+\frac{1-f_{ki}}{f_{ki}}(d_i-d_{i,-k}),\qquad
\bar p_i=\sum_{k:f_{ki}>0} f_{ki}p_{ki}.
$$

The radial covariance is the Gram matrix $C_{ij}=\sum_k u_{ki}u_{kj}$ with $u_{ki}=\sqrt{f_{ki}/[m_i(1-f_{ki})]}(p_{ki}-\bar p_i)$ for populated regions and zero for empty regions. Its diagonal reproduces the scalar ShapeNoise variance. The cross-radius terms pair contributions from the same sky region. The `equal` setting uses the usual $(K-1)/K$ covariance about the mean deletion. Both modes require at least two populated regions and valid fits for all populated deletions. The reported ESD is the full fit, with error $\sqrt{C_{ii}}$. The cross error uses the same prescription. The fit uses the positive-variance tangential bins and requires a positive-definite covariance submatrix. [Covariance](../code/src/esd_covariance.cpp) · [Fit inputs](../code/src/esd_fit_mpi.cpp)

With matched random catalogs and pair weighting, compute the above vectors independently for lenses and randoms. Use $u^L_{ki}-u^Q_{ki}$ in the same Gram matrix. Either side can contribute when the other is empty. Exclude the union of failed active deletions from both sides before renormalizing. The default failure tolerance is zero. The legacy mode instead forms the raw differences and uses lens fractions. For equal weights, center the difference replicas. A fixed random signal contributes no variance. See [covariance diagnostics](../doc/SYSTEMATICS.md).
