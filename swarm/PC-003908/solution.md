# What do localized-component counts measure in a 2D boson-peak mode?

**PC-003908 · Partial result.** We project individual eigenvectors onto a plane-wave basis, locate patches in the residual and fit part of that residual with vibrations of clamped disks. We use two 2D models, polydisperse inverse-power-law (PIPL) and binary Kob–Andersen (KA) glasses. **The resulting counts have no demonstrated one-to-one correspondence with participating quasilocalized vibrations (QLVs).** A single planted quadrupole takes about six dictionary atoms on average. Counts also grow with system size in modes with very little weight outside the plane-wave space. These tests leave the physical participation number and its mean-field scaling unresolved.

There are two distinct records. Sections 1–2 reanalyze the posted frequency averages and the original synthetic trials. Sections 3–5 describe a replacement simulation with the same eight ensemble labels. Its individual-mode data are supplied here. The posted materials did not include the original configuration files, generator header or real-mode tables. `posted/README.md` gives the file-list check and an example of the information lost in aggregation. **The main `freq_summary.csv` and `*_modes.csv` describe the rerun.** The historical real-mode means are in `posted/freq_summary.csv`. The original `synth_*_1024.csv` trial files are unchanged.

## 1. The prediction and the acoustic control

In the weak-coupling argument of [Moriel, Lerner & Bouchbinder, Sec. IV near Fig. 4c](https://arxiv.org/pdf/2304.03661#page=5), the normalized components $u_i$ of an eigenvector are amplitudes on the model's $N_{\rm osc}$ oscillators. Their effective number is $N_{\rm osc}e=1/\sum_i |u_i|^4$. The authors average $e$ over modes in a frequency bin to obtain $\bar e$ ([Eqs. S4–S5](https://arxiv.org/pdf/2304.03661#page=9)). The field $h$ represents internal stress and the interaction standard deviation is $J/\sqrt{N_{\rm osc}}$. Holding $h,J$ fixed in that regime, the scaling argument gives

$$
N_{\rm osc}\,\bar e(\omega_p)\ \sim\ \sqrt{N_{\rm osc}}\,h^{1/3}J.
$$

Thus **the reference exponent is $1/2$**. Figure 4c varies disorder parameters. The size dependence here is from the argument in the text. The model's $\omega_p$ is the peak of the nonphononic density of states. Its average participation ratio also peaks nearby (Fig. 2b). In these 2D simulations the operational boson peak is estimated from the reduced total density $D(\omega)/\omega$. The two frequencies need not coincide. A comparison to particle number $N$ would further require an oscillator population proportional to $N$ and a mapping from measured weights to oscillator amplitudes.

### Posted counts

These are averages from `posted/freq_summary.csv` for PIPL at $T_p=0.06$. The control and peak windows are respectively $[0.45,0.55]$ and $[0.90,1.10]$ times the posted $\omega_{\rm BP}$. $f_{\rm pw}$ is the squared norm in the plane-wave space. Orthogonal matching pursuit (OMP) selects dictionary atoms to fit the residual. $K_{\rm omp}$ counts those atoms. The table includes all four sizes, with the number of sampled modes in each window.

| $N$ | Modes, half / peak | $f_{\rm pw}$, half / peak | $K_{\rm omp}$, half | $K_{\rm omp}$, peak |
|---:|---:|---:|---:|---:|
| 512 | 84 / 268 | 0.948 / 0.823 | 5.905 | 6.728 |
| 1024 | 61 / 258 | 0.971 / 0.883 | 10.590 | 10.632 |
| 2048 | 35 / 180 | 0.969 / 0.876 | 19.029 | 18.100 |
| 4096 | 70 / 70 | 0.960 / 0.834 | 30.843 | 31.029 |

Multiplying each raw count mean in this comparison by its sample size gives an integer total to rounding precision (`posted_comparison.csv`). For example, the last row gives 2,159 selections across 70 control modes and 2,172 across 70 peak modes. These totals leave the allocation to individual modes undetermined.

Fit $\log \langle K\rangle = a+\gamma\log N$ by unweighted least squares on the four size means per window. The following slopes describe the **residual-normalized statistics**. CC counts connected components and WS counts separated peaks with assigned neighbors. Section 3 specifies both rules. `posted_scaling.csv` also gives the four input means, regression standard errors and $R^2$. Those errors describe scatter about a line with two residual degrees of freedom. They do not propagate configuration or peak-location uncertainty.

| Statistic | $\gamma$ at half frequency | $\gamma$ at the peak |
|---|---:|---:|
| $K_{\rm cc}$ | 0.760 | 0.837 |
| $K_{\rm ws}$ | 0.870 | 0.889 |
| $K_{\rm omp}$ | 0.800 | 0.738 |
| $K_{\rm eff,ws}$ | 0.765 | 0.722 |
| $K_{\rm eff,omp}$ | 0.686 | 0.576 |

All three raw peak slopes exceed 0.5. Comparable growth occurs in the mostly acoustic control. The 512-particle box has a different peak reference. Restricting the comparison to $N=1024,2048,4096$, all with $\omega_{\rm ref}=1.1079$, gives OMP slopes **0.771 at half frequency and 0.773 at the peak** (`slope_1024_up`). For three equally spaced log sizes this slope is just the log ratio of the endpoint means divided by $\log 4$.

At $N=4096$ even the $0.22\,\omega_{\rm BP}$ window has mean $f_{\rm pw}=0.987$ and $K_{\rm omp}=30.58$. Scaling the threshold with the residual lets a very weak pattern select many atoms. Weighting the selected atoms changes the slope, but their weights still depend on the basis. In particular, proximity of 0.576 to 0.5 supplies no calibration. These findings neither confirm nor rule out the proposed oscillator law.

## 2. What the planted trials establish

Each of the three archived trial files uses one $N=1024$ configuration, so the trials measure variation of planted signals on a fixed background. They are not independent glass samples. `audit_posted.py` computes `synth_summary.csv` and `eshelby_by_count.csv` directly from those files.

### Off-dictionary Eshelby-like fields

There are 150 `eshelby_plus_pw` trials per background, crossing $K_{\rm true}=1,2,4,8,12$ with plane-wave mixing parameters $p=0,0.5,0.8$ and ten realizations per cell. The implementation uses regularized, tapered quadrupoles with core radius $1.3a_0$, center separation at least $4.2a_0$ and random orientations. The weighted sum of quadrupoles is normalized, mixed with a wave packet and normalized again. This tests a shape outside the clamped-disk dictionary.

Spearman correlations use all 150 trials with midranks for ties. CR is the cage-relative clustering comparison. MAE is the mean of $|K_{\rm omp}-K_{\rm true}|$. The single-defect column averages all **30** trials with $K_{\rm true}=1$ in each glass. The last column is the arithmetic mean over trials of `f_qlv_omp / (1 - f_pw_est)`, using the **estimated** projection. The trial files call the input mixing parameter `f_pw_true`.

| Background | $\rho_{\rm cc}$ | $\rho_{\rm ws}$ | $\rho_{\rm omp}$ | $\rho_{\rm cr}$ | OMP MAE | OMP atoms for one defect | Residual fitted |
|---|---:|---:|---:|---:|---:|---:|---:|
| PIPL, $T_p=0.06$ | 0.833 | 0.780 | **0.478** | 0.965 | 4.893 | **6.40** | **42.10%** |
| PIPL, $T_p=0.50$ | 0.840 | 0.800 | **0.247** | 0.960 | 4.400 | **5.87** | **33.24%** |
| KA, $T_p=0.45$ | 0.888 | 0.848 | **0.102** | 0.950 | 4.567 | **6.07** | **33.65%** |

One defect can produce several local fits. Conversely, on the low-$T_p$ background the mean OMP count rises to 10.97 at four defects and falls to 9.40 at twelve. A single multiplicative correction would miss this change in direction. CC gives 1.00, 1.83, 3.80, 5.27 and 4.53 for the same five planted counts. WS proximity recall/precision are 0.922/0.804, 0.918/0.807 and 0.928/0.782 in table order. For recall we ask whether each planted center has an estimated center within distance $2.5a_0$. Precision uses the reverse test. Both allow multiple matches. It applies to WS in this test and does not establish accurate counting.

Even for $p=0$, the mean $f_{\rm pw,est}$ is 0.498, 0.497 and 0.549. A quadrupole has low-wavevector content. With normalized inputs $v_{\rm pw},v_{\rm loc}$ the signal is proportional to $\sqrt p\,v_{\rm pw}+\sqrt{1-p}\,v_{\rm loc}$. For an already normalized sum $\psi=a+d$ with wave component $Pa=a$ and defect field $d$,

$$
\|P\psi\|^2=\|a\|^2+2\langle a,Pd\rangle+\|Pd\|^2.
$$

Here $P$ is the joint projector defined below. A nonzero $Pd$ contributes even without a wave, while the cross term can have either sign. The trials supply no general upper or lower bound on a physical phonon fraction.

### Other controls and the old real-mode fraction

Across the three files, the 360 `dict_qlm_plus_pw` trials give zero OMP count MAE and $\rho=1$ for fields made from the fitting dictionary itself. This checks internal consistency. CC, WS and OMP returned zero on all 180 pure waves and wave packets drawn inside the projected space. On 90 isotropic Gaussian trials the fractions with a positive count were 0–3.3% for CC, 66.7–73.3% for WS and zero observed for OMP, across backgrounds. The top-5% cage-relative comparison ranks the planted mixtures well but gives positive counts on 90–100% of the pure-wave trials per test and glass. These are finite null tests. A positive CR count means the chosen clustering rule found a patch.

The previously quoted **53.2–58.4%** was reported for [real-glass peak modes in the original Section 4](https://github.com/Schuture/physics-commons-solutions/blob/f15a219a1e15b50afbf24ba0cb9a681bf030c235/swarm/PC-003908/solution.md?plain=1#L81). It was incorrectly attributed to the Eshelby trials in the original summary. The old real-mode means allow a different quantity, $\langle f_{\rm fit}\rangle/\langle f_{\rm res}\rangle=54.4$–$60.7\%$ across eight peak windows (`posted_comparison.csv`). Those averages do not determine the mean of individual ratios. We quote the historical range solely to correct its attribution. Section 4 computes both statistics from new mode rows.

## 3. Replacement data and decomposition

### Samples and frequencies

`glass2d.hpp` is a new implementation of the two zero-strain models in `gen_configs.cpp`. It uses unit masses, periodic squares of side $L$, number density $\rho=N/L^2$ and $a_0=L/\sqrt N$. The eight rows of `ensembles.csv` fix the choices for this run. Seeds follow the supplied generator. Preparation details that the old files did not fix for every ensemble, including the choice of 1,800 final sweeps throughout, are specified for reproducibility. This is a separate set of inherent structures. The $T_p$ labels denote finite preparation protocols. Equilibration and a thermodynamic limit are not assumed.

* **PIPL.** At density 1, take midpoint quantiles of $p(\sigma)\propto \sigma^{-3}$ with endpoint ratio 0.45 and rescale the discrete mean diameter to 1. Use $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$. With $x=r/\sigma_{ij}$ the bare potential is $x^{-12}$ and $x_c=1.25$. The $T_p=0.06$ protocol uses 25% swap proposals, with 360 sweeps at 0.40 and 450 at 0.23 before the final stage. At $T_p=0.50$ there are no swaps or preceding stages.
* **KA.** At density 1.2 the binary composition is 65:35 rounded to whole particles. For AA, AB and BB respectively, $\sigma=(1,0.8,0.88)$ and $\epsilon=(1,1.5,0.5)$. The bare potential is $4\epsilon(x^{-12}-x^{-6})$ and $x_c=2.5$. Use $T_p=0.45$ without swaps.

Below cutoff, add a polynomial in $1,x^2,x^4$ to each bare pair potential. Choose its coefficients for each pair type so the value and first two derivatives vanish at cutoff. Set the potential to zero beyond cutoff. Starting from random positions, use 400 soft-overlap steps, the stated Metropolis stages ($N$ trials per sweep) and FIRE minimization to maximum absolute Cartesian force component $\le 10^{-11}$. The force and stiffness checks are described in Section 6.

With $H$ the Hessian and $\Xi$ the gradient of the affine strain derivative at equilibrium, the relaxed modulus is the affine curvature per area minus $\Xi^T H^+\Xi/L^2$. Use simple shear for $G$ and fractional area change for the bulk modulus $B$ (`K` in the files). Fixing one particle removes translations in the solve. Set $c_T^2=G/\rho$, $c_L^2=(B+G)/\rho$ and $\omega_D^2=8\pi\rho/(c_T^{-2}+c_L^{-2})$.

For $N\le1024$ we diagonalize the full Hessian. Pool positive frequencies, use 79 equal bins from zero to the 99.5th percentile, divide the histogram density by bin-center frequency and convolve with $(1/4,1/2,1/4)$. The maximum between 0.04 and 0.65 times the ensemble mean $\omega_D$ gives the reduced-DOS peak estimate. Finite boxes have discrete acoustic shells, so this convention can shift the selected peak. Larger systems use overlapping shift-invert windows, starting below zero, with consistency checks at the joins. They inherit the corresponding $N=1024$ reference.

* The primary comparison holds the **posted** window centers fixed. For label $b$ we take $[0.9b,1.1b]\omega_{\rm ref}$, using the reference recovered as `om_mean / om_over_wBP_mean` from the old summary. Thus `om_over_wBP` in the main tables refers to this fixed frequency. `*_refit.csv` separately tests $b=0.5,1$ with the **new** peak estimates.
* After removing the two translations, sample up to 18 evenly spaced ordered indices in a window per configuration (14 at $N=4096$). `mode_idx` starts at zero. The lowest eight positive modes also have a separate tail tag. A vector may occur in two windows or the tail, only once in a given window. The analysis uses each actual mode frequency for the projection, eliminating the original rounding cache. Overlapping windows are dependent.

### Mode observables

For each normalized eigenvector $\psi$, construct real sine and cosine waves at the particle positions with both polarizations and $0<|\mathbf k|\le\max(1.5\omega/c_T,1.05\cdot 2\pi/L)$. If $Q$ spans these waves orthonormally, set

$$
P=QQ^T,\qquad r=(I-P)\psi,\qquad f_{\rm pw}=\|P\psi\|^2,\qquad f_{\rm res}=\|r\|^2=1-f_{\rm pw}.
$$

All fractions here are **squared displacement norms**. Separate transverse and longitudinal projections use spaces that need not be mutually orthogonal on disordered positions, so $f_T+f_L$ need not equal $f_{\rm pw}$. The segmentation and the dictionary fit **share** this projector.

1. **Spatial patches.** Use $s_i=N|r_i|^2/f_{\rm res}$, or $N|r_i|^2$ for `_abs`. CC counts connected groups of at least three particles with $s_i>\tau=5$. The neighbor cutoff uses the minimum of a radial pair histogram divided by radius after its principal near-neighbor peak, clipped to $[1.2,1.8]a_0$. WS scans particles in descending $s_i$, retaining seeds with $s_i\ge\tau$, a half-self/half-neighbor average $\ge0.55\tau$, a neighbor above $0.65\tau$ and separation $\ge2.5a_0$. Assign particles above $0.5\tau$ to the nearest seed within $3.5a_0$. Count groups of at least three. WS is a peak-based segmentation.
2. **Local dictionary.** Center disks of radius $3.2a_0$ on a square grid (spacing approximately $2.4a_0$). Skip disks with fewer than eight particles. Diagonalize the Hessian restricted to each disk with the exterior clamped. Keep up to the three softest positive modes per disk below $10\omega_{\rm ref}$, discarding the harder of near duplicates with centers within $3a_0$ and absolute overlap above 0.65. This constructs $M$ atoms without looking at the target displacements. Project each atom with $I-P$, omit projected norms $\le0.35$ and normalize the rest. Projection can add an extended part to an initially compact atom.
3. **Orthogonal matching pursuit (OMP).** Among atoms separated from previous centers by at least $2a_0$ with pairwise absolute projected overlaps $\le0.45$, choose the largest absolute correlation with the current unexplained vector. Orthogonalize against the active set, skipping near dependence (norm below 0.35). Stop if the squared gain is below $\theta f_{\rm res}$, where $\theta=3\ln M/N$, or at the iteration cap of 120. Refit the selected columns $A$ by least squares with a $10^{-12}$ diagonal regularizer. `K_omp` counts selected atoms. Define $f_{\rm fit}=f_{\rm res}-\|r-Ac\|^2$ (`f_qlv_omp`, a retained column name) and $f_{\rm unexpl}=\|r-Ac\|^2$. The fit is in sample. Its weight does not identify a QLV fraction.
4. **Weight conventions.** With $S=(A^TA+10^{-12}I)^{-1}$ use $w_j=c_j^2/S_{jj}$, the regularized version of the leave-one-out increase in squared error. Correlated columns have nonadditive weights. `K_omp_abs` and `K_omp_1pct` count selected atoms with $w_j\ge\theta$ and $w_j\ge0.01$ respectively. Only the latter cutoff is size independent. Both still depend on the initial selection. The effective statistic $(\sum_j w_j)^2/\sum_j w_j^2$ uses these drops for OMP and assigned squared norms for WS. Empty selections give zero.
5. **CR comparison.** Subtract the mean displacement of periodic Voronoi neighbors, keep the largest 5% of cage-relative squared amplitudes and count connected groups of size at least three. This implements a comparison inspired by [Mahajan et al.](https://arxiv.org/html/2409.13169v2), without identifying each group with a QLV.

Replacing $r$ by $\lambda r$ multiplies both the squared OMP gain at each iteration and the stopping threshold by $\lambda^2$. The correlation order and the relative spatial scores are unchanged for $\lambda\ne0$, apart from numerical floors. Consequently a large relative count carries little information about how much of the full mode has been fitted. The absolute checks restore amplitude information, but splitting fixed weight among several contributions can push them below a cutoff.

## 4. Mode-resolved results of the rerun

### One inspectable peak mode

Take the sampled mode closest to $\omega_{\rm ref}$ in configuration 0 of `pipl_lo_1024`. This selection uses frequency only. Mode 17 at $\omega=1.107564$ gives $f_{\rm pw}=0.92136$, $f_{\rm res}=0.07864$, $f_{\rm fit}=0.04767$ and $f_{\rm unexpl}=0.03097$. There are four CC groups, nine WS groups and thirteen OMP atoms. The largest leave-one-out drop is 0.00881. Neither absolute OMP cutoff is reached. Thirteen selected basis vectors here do not imply thirteen physical defects.

![Eigenmode 17, its plane-wave projection, residual and fit. Circles mark four patch maxima and thirteen selected disk centers.](mode_example.png)

`inspect_mode.py` reconstructs this example from particle coordinates. For every primary peak row, `*_components.jsonl.gz` records particle indices, disk centers, atom identifiers, signed coefficients and weights. The file key is `(cfg_id, mode_idx)` within a label. The vectors use a positive largest-magnitude coordinate to fix the global eigenvector sign and each unprojected atom's sign. The coefficients multiply normalized projected atoms.

### The eight peak windows

The 125 configurations contribute 11,829 mode-window rows, 10,422 distinct eigenvectors and **1,395 primary peak modes**. Within an ensemble we give each sampled mode equal weight. Counts at the peak are means of integer-valued statistics. In the table, $R_1=\langle f_{\rm fit}/f_{\rm res}\rangle$ averages the fraction fitted in each mode. $R_2=\langle f_{\rm fit}\rangle/\langle f_{\rm res}\rangle$ weights modes by residual norm squared. For example, at $N=1024$ in low-$T_p$ PIPL, OMP fits 5.85% of the **whole mode** on average and 53.21% of its **residual** by the first convention.

| Glass, $T_p$ | $N$ | Configs / modes | $f_{\rm pw}$ | $K_{\rm cc}$ | $K_{\rm ws}$ | $K_{\rm omp}$ | $f_{\rm fit}$ | $R_1$ | $R_2$ |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| PIPL, 0.06 | 512 | 24 / 267 | 0.818 | 2.11 | 5.29 | 6.73 | 0.109 | 58.56% | 60.06% |
| PIPL, 0.06 | 1024 | 20 / 264 | 0.893 | 3.71 | 9.55 | 10.83 | 0.058 | 53.21% | 54.75% |
| PIPL, 0.06 | 2048 | 10 / 180 | 0.857 | 6.70 | 18.06 | 18.23 | 0.082 | 55.76% | 56.99% |
| PIPL, 0.06 | 4096 | 5 / 70 | 0.825 | 11.70 | 33.96 | 30.74 | 0.103 | 58.09% | 58.87% |
| PIPL, 0.50 | 512 | 24 / 75 | 0.589 | 2.04 | 5.28 | 7.04 | 0.234 | 56.34% | 57.04% |
| PIPL, 0.50 | 1024 | 20 / 208 | 0.598 | 3.90 | 10.14 | 12.07 | 0.236 | 58.33% | 58.72% |
| PIPL, 0.50 | 2048 | 8 / 144 | 0.595 | 7.35 | 20.03 | 20.45 | 0.233 | 57.19% | 57.50% |
| KA, 0.45 | 1024 | 14 / 187 | 0.650 | 3.59 | 10.27 | 12.36 | 0.193 | 54.71% | 55.12% |

Thus the new mean per-mode fractions span **53.21–58.56%** (41.44–46.79% left over), while the ratios of means span **54.75–60.06%**. These results describe simulated glass eigenvectors. A *separate rerun of the synthetic trials* on configuration 0 of each new $N=1024$ ensemble gives Eshelby OMP rank correlations 0.464, 0.221, 0.162, means of 6.27, 6.37, 5.93 atoms for one defect and mean fractions fitted of 41.98%, 35.90%, 32.80% in the order of Section 2 (`new_synth_summary.csv`). The numerical variation across backgrounds matters for using this estimator.

### Size and frequency controls

For the new PIPL $T_p=0.06$ samples, pair each peak window with its own half-frequency window. The last column requires a leave-one-out drop of at least one percent of the *entire* mode norm squared. Each pair below is **half / peak**.

| $N$ | Modes | $f_{\rm pw}$ | $K_{\rm omp}$ | $K_{\rm omp,abs}$ | $K_{\rm omp,1pct}$ |
|---:|---:|---:|---:|---:|---:|
| 512 | 86 / 267 | 0.937 / 0.818 | 6.28 / 6.73 | 0.081 / 0.655 | 0.465 / 3.592 |
| 1024 | 65 / 264 | 0.973 / 0.893 | 10.43 / 10.83 | 0.015 / 0.299 | 0.046 / 0.955 |
| 2048 | 34 / 180 | 0.962 / 0.857 | 18.38 / 18.23 | 0.088 / 1.189 | 0.088 / 1.189 |
| 4096 | 70 / 70 | 0.962 / 0.825 | 30.53 / 30.74 | 0.171 / 3.257 | 0.086 / 1.229 |

The OMP counts at $N=4096$ overlap even in their interquartile ranges (28–33 at half frequency, 28–34 at the peak). Yet the mean fitted fraction **of the whole mode** rises from 0.0189 to 0.1028. The same relative counts can accompany substantially different displacement amplitudes. Within the peak, the Spearman correlations of $K_{\rm omp}$ with $K_{\rm cc}$ and $K_{\rm ws}$ at this size are 0.642 and 0.759. Both methods see the same residual, so agreement is not independent evidence for physical oscillator identities.

The next table repeats the four-size fits of Section 1. Brackets give 2.5th and 97.5th percentiles of 4,000 resamples of **configurations**, drawn independently at each size and shared between the two windows. Each resample pools the sampled modes of the drawn configurations with multiplicity and refits both slopes. The final column uses peak minus half within each draw. See `scaling.csv` and `scaling_bootstrap.csv`.

| Statistic | Half slope | Peak slope | Peak minus half |
|:--|:--|:--|:--|
| CC | 0.813 [0.750, 0.873] | 0.827 [0.777, 0.877] | 0.014 [−0.057, 0.085] |
| WS | 0.894 [0.848, 0.941] | 0.897 [0.864, 0.931] | 0.002 [−0.039, 0.045] |
| OMP | 0.766 [0.725, 0.807] | 0.733 [0.704, 0.763] | −0.0335 [−0.0698, 0.0005] |
| Effective WS | 0.772 [0.708, 0.831] | 0.761 [0.686, 0.832] | −0.011 [−0.083, 0.058] |
| Effective OMP | 0.646 [0.565, 0.724] | 0.571 [0.490, 0.650] | −0.075 [−0.137, −0.015] |

Only five independently prepared samples enter the largest size. These intervals are descriptive and conditional on the protocol, sizes, peak references, window sampling, basis and thresholds. The difference intervals for the three raw counts include zero. They do not establish equality of slopes. The change from 0.733 to 0.571 at the peak under OMP reweighting illustrates the dependence on the definition of participation. The latter interval includes $1/2$, but the components are still selected from a nonorthogonal fitting dictionary.

At $N=4096$, the centers $b=0.85,1,1.18,1.75$ give mean $K_{\rm omp}=29.50,30.74,32.87,37.51$ and $K_{\rm omp,abs}=2.79,3.26,3.63,5.77$, respectively. The peak window is not a local maximum of either sequence. The lowest eight per configuration have $f_{\rm pw}=0.981$ and $K_{\rm omp}=31.58$ but $K_{\rm omp,abs}=0.05$. This comparison samples predominantly wave-like motion. It does not isolate a low-frequency population of QLVs.

![Rerun size scaling and mode weights, archived quadrupole trial counts and the two distinct residual-fit comparisons.](bp_decomposition_v2.png)

**Figure.** A shows means in the rerun with configuration-bootstrap intervals and a square-root guide through the first peak point. B shows residual and fitted fractions of the whole mode versus nominal window center, with the same interval convention. C shows the original off-dictionary means by planted multiplicity, averaged over mixing settings. D compares the original synthetic and new real-mode mean ratios at $N=1024$. Their backgrounds differ.

### Sensitivity

* **Sampling limit.** We repeated the low-$T_p$ comparison with every mode in both windows. This adds 5 control and 105 peak modes to the 255 and 781 sampled in the primary analysis. With 260 control and 886 peak modes the OMP slopes become **0.767 at half frequency and 0.736 at the peak**, versus 0.766 and 0.733 with the sampling limit. At $N=4096$ the uncapped means are 30.61 and 30.98 atoms per mode (75 and 164 modes). See `uncapped_summary.csv` and `uncapped_scaling.csv`.
* **Peak location.** The five new reduced-DOS maxima are 1.50994 and 1.10996 for low-$T_p$ PIPL at 512 and 1024, 0.80887 and 1.03511 for high-$T_p$ PIPL at the same sizes and 2.32159 for KA. The corresponding fixed references are 1.50574, 1.10790, 0.81191, 1.04400 and 2.33080. Using the new estimates to reselect windows, keeping the original dictionary cutoff fixed, gives low-$T_p$ peak slopes 0.852, 0.907, 0.739 for CC, WS, OMP and half-frequency slopes 0.814, 0.894, 0.767 (`reference_scaling.csv`). This tests how reassigning modes influences the fit. Omitting the 512 system in the primary rerun gives OMP slopes 0.775 at half frequency and 0.753 at the peak (`scaling.csv`). No large-size peak was determined independently.
* **Longitudinal weight.** At $N=4096$ the cut $f_L<0.05$ leaves 25 half-frequency and 19 peak modes, with mean OMP counts 31.00 and 29.68 (`freq_summary_noL.csv`). This selects a smaller, different population.
* **Projection and spatial threshold.** For the 51 peak modes on the first four low-$T_p$ PIPL configurations at 1024, changing the wave cutoff multiplier from 1.25 to 2.50 changes mean $f_{\rm pw}$ from 0.864 to 0.937 and mean CC from 3.43 to 4.69 at $\tau=5$. At multiplier 1.5, changing $\tau$ from 4 to 6 changes CC from 4.86 to 3.22 and WS from 12.78 to 7.69 (`sens_summary.csv`). This is a sensitivity check on the spatial method.

## 5. What remains open

[Mahajan et al.](https://arxiv.org/html/2409.13169v2) locate clusters of motion in hybridized modes and leave their relation to quasilocalized modes open. [Mizuno and Minamitani](https://arxiv.org/abs/2601.19118) separate contributions to a transverse spectrum. The [hybridization examples of Lerner and Bouchbinder](https://arxiv.org/abs/2210.10326) motivate examining the displacements themselves. The observable here is a fitted decomposition of **one eigenvector at a time**, with its own patch centers and atom weights.

There are two unresolved identifications. First, projecting onto plane waves also removes part of a defect's elastic field. Second, the remaining pattern can be fitted by several atoms per defect, and distinct defects can overlap. A significant fraction of the residual remains unassigned. The present checks cannot tell how much is due to basis mismatch, other elastic responses or missing localized motion. No coupling between independently identified oscillators is measured. A calibrated mapping to physical QLVs, the dependence of their participation on frequency and size, a test in the rare low-frequency tail and extension to three dimensions remain open.

## 6. Reproduction and checks

Run these commands from the directory containing this file. `requirements.txt` gives the tested Python packages. Set the BLAS thread counts before running numerical code.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 audit_posted.py --outdir audit
python3 summarize_and_plot.py --outdir results
python3 verify.py --tables results
python3 verify_windows.py --tables_only
python3 inspect_mode.py --figure example.png --fields example.npz
```

The first command after setup uses the archived inputs alone. The second rebuilds the historical comparisons and the rerun tables and figure from the shipped data. `verify.py` checks the mode counts, window assignments, component records and norm identities, repeats the historical rank calculations with average ties and checks the slopes by fitting base-two logarithms. It verifies the paired bootstrap percentiles using the closed-form regression weights $(-3,-1,1,3)/10$ for the four equally spaced log sizes. The optional compatibility test in the README runs the posted aggregation script on the new per-mode files. `inspect_mode.py` reconstructs the example from particle coordinates with the all-pairs Python Hessian. It performs direct QR and OMP and checks the drop weights by deleting each selected column and refitting.

For the C++17 build, a one-configuration smoke test and a full replay from minimized positions, use separate new output directories.

```sh
g++ -O3 -std=c++17 -ffp-contract=off gen_configs.cpp -o gen_configs
g++ -O3 -std=c++17 -ffp-contract=off test_engine.cpp -o test_engine
./test_engine
python3 reproduce.py --work smoke --labels pipl_lo_512 --max_cfgs 1
python3 reproduce.py --work replay --run_synth
python3 verify.py --modes replay/analysis --tables replay/summary --compare_release
python3 verify_physics.py --outdir physics
python3 verify_windows.py --outdir all_windows
```

`reproduce.py` builds the generator itself. It reads `ensembles.csv` and `configurations.zip` and regenerates the Hessians, elastic responses and spectra before extracting modes. With `--source fresh` and a new work directory it starts from the seeds. The optional synthetic trials use configuration 0 at each $N=1024$ and seed 123. The new files are named `<label>_synth.csv`. The archived trials retain the opposite naming order, `synth_<label>.csv`.

We replayed all eight ensembles from the stored positions. The primary and reselected per-mode CSVs matched byte for byte. The decompressed records of all 1,395 sampled peak modes also matched, including atom IDs, patch centers, signed coefficients and weights. This checks reproducibility of the replacement simulation from its coordinates. It does not recover individual modes of the earlier experiment.

`test_engine.cpp` compares 256 trial moves and 256 exchanges per model with direct energy differences, including moves across a periodic boundary. The largest $|\Delta U_{\rm list}-\Delta U_{\rm direct}|/(1+|\Delta U_{\rm direct}|)$ was below $6\times10^{-14}$ (`engine_checks.csv`). For all 125 production Hessians, the translation checks and the positive-pivot test on the pinned matrix passed. The pinned LU factorization used identical row and column permutations and gave positive pivots in floating point. For the main sample, the largest $\|H\psi-\omega^2\psi\|_2/\max(1,\omega^2)$ was $5.13\times10^{-11}$ (`sample_summary.csv`).

As a separate check, `mechanics.py` reconstructs the interactions by searching all particle pairs, solves the three cutoff conditions directly and pins the last particle instead of the first. Across 125 samples the maximum absolute Hessian entry discrepancy was $3.41\times10^{-12}$, and relaxed shear and bulk moduli differed by at most $8.53\times10^{-13}$ (`physics_checks.csv`). On configuration 0 in each ensemble, centered differences of the gradient at step $10^{-6}$ tested a random displacement, simple shear and fractional area change. The largest relative vector error was $2.30\times10^{-9}$. The direct fit on the peak mode closest to the reference on each such sample reproduced the selected atoms, with maximum leave-one-out weight discrepancy $5.54\times10^{-14}$.

For the sampling check, `verify_windows.py` uses this all-pairs Hessian, one shift-invert interval starting below zero, explicit QR of the transverse and longitudinal waves and OMP on dense projected atoms. It shares the clamped-disk construction and spatial segmentation with the main analysis. All 1,036 overlapping rows agreed in their raw counts, with absolute differences below $3.2\times10^{-13}$ in both $f_{\rm pw}$ and $f_{\rm fit}$. All 781 sampled peak modes in these four ensembles also agreed in their selected atom indices and patch centers. The `--tables_only` command checks the saved rows and recomputes the uncapped summaries. These checks address numerical implementation. They leave the physical identification problem intact.

See [the file guide](README.md) for how to select another eigenvector, read the raw tables and repeat checks individually.
