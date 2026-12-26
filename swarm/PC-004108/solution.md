# PC-004108 · A path-integral structure search and a cell-relaxation test for rigid methane

**Partial result.** I withdraw the claim that at 50 K plastic FCC outranks three distinct search-derived phases by 21.56–32.11 K per molecule. The old procedure estimated a volume and then imposed the *input* shape on the free-energy calculation. Even with strain moves enabled, the sampled shape and shifts of the molecular sites were discarded when constructing the integration reference. A shape constraint can store elastic free energy. Comparing such cells with cubic FCC does not establish an ordering of relaxed phases.

The trial method samples translational and rotational paths in random cells and performs thermodynamic integration (TI) on selected starts. The comparison below uses the three original search records and a separately supplied FCC reference.

The three mean packings passed to TI are FCC-like with late drift (`q_r5`), mixed close-packed (`q_r0`) and HCP-like (`st_r0`). All have low orientational order. In this order, the new estimates relative to cubic FCC are **+5.80 ± 1.88, +4.40 ± 3.26 and +0.85 ± 1.65 K per molecule**. A second seed for `q_r5` gives **−0.32 ± 1.57 K**. These uncertainties describe TI sampling only. The labels identify starting configurations. The validation criterion in the question remains open.

## 1. What is being tested

The experimental target is solid methane phase I, with rotationally disordered molecules on a cubic close-packed lattice. See [Maynard-Casely, Hester and Brand, *IUCrJ* **7**, 844–851 (2020)](https://journals.iucr.org/m/issues/2020/05/00/zx5020/). A packing motif alone does not identify a plastic crystal. One must also check orientational sampling and whether competing starts retain different packings and localization when constraints are released.

The platform record distinguishes free-energy calculations on selected crystals from searches over extended nuclear distributions. Relevant points of comparison are [Kapil and Engel on molecular crystal free energies](https://arxiv.org/abs/2102.13598) and [Poletaev and Oganov on evolutionary searches with SSCHA](https://arxiv.org/abs/2512.24849). Here the screen uses non-Gaussian paths directly, with a separate TI step. There is no comparison with an optimized SSCHA calculation. Negative local curvatures at arbitrary orientations would not suffice to show that such an optimization fails.

**Provenance.** The three C++ programs included `ch4_pimc.hpp`, which was absent from the [posted materials](https://github.com/Schuture/physics-commons-solutions/tree/b51fb0e53bc0f27203f929589ed86ccab10f544e/swarm/PC-004108). This revision supplies a **replacement implementation** from the interfaces, equations, tests and Python model. The Monte Carlo move schedule and random trajectories need not match the old ones. The original two input files are unchanged. The C++ reader expects the deposited format, with one candidate per line. New searches go to different files. Earlier auxiliary output in `archive/` is retained only for provenance. The old BCC and larger-cell comparisons, low-temperature ordering, spin and convergence tables are not used as evidence for this revision.

## 2. Search and molecular model

### 2.1 Paths and the interaction

Use kelvin for energy divided by $k_B$, and Å for distance. The model is the submitted OPLS-AA-based rigid tetrahedron with C–H distance 1.09 Å. The carbon is at the center. Hydrogen directions before rotation are the four unit vectors proportional to $(\pm1,\pm1,\pm1)$ with positive sign product. The C and H site parameters $(\sigma,\epsilon,q)$ in Å, kcal/mol and elementary charges are $(3.50,0.066,-0.240)$ and $(2.50,0.030,+0.060)$. Both LJ parameters mix geometrically. All 25 intermolecular site pairs contribute 12–6 LJ and $167100.9558738398\,q_a q_b/r_{ab}$ K. There is no orientational averaging of the interaction in these simulations.

For each slice, include all periodic images with center separations below $r_c$, count each pair once and omit the zero self-image. If $h_i$ is the cell height perpendicular to the opposite face, first center the fractional differences and enumerate integer shifts through $\lfloor r_c/h_i+1/2\rfloor$ in both directions. This also works in small skew cells. A Verlet list uses the analogous bound with a 1.6 Å skin. The density-dependent tail per molecule is

$$
2\pi (N/V)\sum_{a,b}4\epsilon_{ab}
\left(\frac{\sigma_{ab}^{12}}{9r_c^9}-\frac{\sigma_{ab}^6}{3r_c^3}\right),
$$

where the sum includes the multiplicity of the five sites. This isotropic tail is an approximation with a molecular cutoff. The unshifted interaction is discontinuous. Cell proposals use the actual change of the truncated energy including the tail. The smooth virial in the logs omits cutoff impulses. Only the specified external pressure enters the pressure work in the acceptance rule.

Each molecule has $P$ center positions and unit quaternions. No intermolecular exchange, spatial winding or nuclear-spin projection is used in the reported runs (`--spin 0`). Set $D=\hbar^2/(M k_B)$ and $B=\hbar^2/(2I k_B)$, with $M=12+4m_H$, $m_H=1.007825032$ u and $I=(8/3)m_H r_{\rm CH}^2$. The code uses $\hbar^2/(2k_B)=24.253350089$ in u Å² K. For each link use a translational weight $\exp[-PT|\Delta r|^2/(2D)]$ and the spherical-top heat kernel with normalized Haar measure,

$$
\rho(\omega,t)=\sum_{J\ge0}(2J+1)
\frac{\sin[(J+1/2)\omega]}{\sin(\omega/2)}e^{-tJ(J+1)},\qquad t=B/(PT).
$$

Here $\omega$ is the relative angle on SO(3). `RotPropagator` evaluates the equivalent periodic Gaussian sum for $t\le0.35$ to reduce cancellation. The potential contributes $\exp[-\sum_k U_k/(PT)]$. This is a finite-$P$ primitive approximation to the interacting quantum system.

### 2.2 Search separate from TI

`global_csp.cpp` draws general triclinic cells, initially with 38–62 Å³ per molecule at zero pressure, and random Haar orientations. There are 8, 12, 16 and 12 starts for $Z=1,2,4,8$, respectively. Steric rejection uses a 2.9 Å center separation. The search pre-relaxes centroids using forces averaged over beads, anneals in eight stages with volume and shape moves, and makes 16 mutations from low-screening-energy parents. The mutations shear the cell, perturb fractional centers and change orientations. Rings are resampled in each trial. Moves include entire-ring translations and rotations, single-bead updates, conditional free-ring draws for centered translational fluctuations and rotations of bead segments. The distribution is summarized by a mean cell, unwrapped mean fractional centroids, translational spread and a per-site orientational moment. A representative quaternion is saved for initialization. The mutations use this orientation and the mean geometry. They do not inherit a full path ensemble. The short $P=4$ screen has 80 production sweeps for $Z \le 4$ and 55 for $Z=8$.

The screen uses $\langle U\rangle+p_{\rm ext}\langle V\rangle$ with $r_c=8.5$ Å. It omits entropy. The nominal static control uses $P=1$ and cools to 0.5 K. The two searches have the same RNG seed (2026) but consume random numbers differently. Their configurations are not paired.

<!-- search -->

| Fresh search | Beads | Top 30, FCC / HCP / BCC-like | Lowest screen, ID and motif | Mean U/N (K) |
|---|---:|---:|---:|---:|
| Quantum, 50 K | 4 | 10 / 20 / 0 | 48, HCP-like | −1335.91 |
| Quench to 0.5 K | 1 | 7 / 15 / 8 | 51, HCP-like | −1613.03 |

<!-- /search -->

These are the 64-candidate runs in `search/`. `analyze_csp.py` assigns a rough nearest motif from local $Q_4,Q_6$ and coordination within 4.8 Å. These labels can include strained cells. The quantum screen produces FCC-like motifs without a template but does not select one as its first candidate. Energies in different temperature rows do not rank phases against one another.

## 3. Corrected zero-pressure protocol

### 3.1 Which cells enter the calculation

To test exactly the starts named in review, use zero-based indices in **the deposited search files**, independently of the fresh ordering above. Tile the input to reach heights of at least 10.6 Å and at least 32 molecules. Each copy starts with the saved representative orientation, normalized, on all its beads.

| Label | Input | Index | Original ID | $Z$ | $N$ |
|---|---|---:|---:|---:|---:|
| `q_r5` | `csp_opls06_50K_q.json` | 5 | 14 | 2 | 36 |
| `q_r0` | `csp_opls06_50K_q.json` | 0 | 26 | 4 | 48 |
| `st_r0` | `csp_opls06_50K_st.json` | 0 | 50 | 4 | 72 |

All three are reheated or equilibrated at 50 K, $p_{\rm ext}=0$, $P=8$, $r_c=10.5$ Å. `--strain 1` is explicit in the driver and the default for a search JSON. In each NPT sweep the code proposes an isotropic change in $\ln V$ and one uniformly chosen shape move. Write the upper triangular matrix of **columns** $(a,b,c)$ as $U\,{\rm diag}(a_x,b_y,c_z)$ with $U$ unit upper triangular. At fixed volume add a symmetric increment to one of the three off-diagonal entries of $U$, or multiply one of the first two diagonal lengths by $\exp(d)$ while multiplying the third by $\exp(-d)$. Here $|d|\le0.045$. The measure is flat in volume, two log aspect ratios and three shears. The inverse shape step has increment $-d$.

Map molecular centroids affinely at fixed fractional coordinates, keeping internal bead vectors fixed in the laboratory frame. The log Metropolis ratio for the volume step is

$$
-\frac{\Delta \overline U+p_{\rm ext}\Delta V}{T}+(N+1)\Delta\ln V ,
$$

where $\overline U$ is the potential averaged over slices. The $N$ comes from scaling the centroids and the extra 1 from proposing in $\ln V$. Only the energy term enters the shape step. We study a condensed solid locally, restricting $20\le V/N\le90$ Å³ and minimum height to at least 1.6 Å. This is not an unrestricted solid–gas calculation at zero pressure.

### 3.2 Handoff to every TI replica

Let $H_s$ store the three direct vectors as **rows**, as in the JSON files. Using the continuous, unwrapped centroid of each molecule, form the fractional row $f_{is}=r_{is}^{\rm cent}H_s^{-1}$. Subtract the drift $N^{-1}\sum_j(f_{js}-f_{j0})$ from every molecule at that step. Write the result as $\tilde f_{is}$. The reference is

$$
H_*=\langle H\rangle
\left(\frac{\langle V\rangle}{\det\langle H\rangle}\right)^{1/3},
\qquad R_i^*=\langle\tilde f_i\rangle H_* .
$$

The scalar corrects the determinant of the **mean sampled matrix**. It does not restore the input shape. `free_energy.cpp` passes $H_*$ to every replica's `init` and $R_i^*$ to `set_reference` and the initial bead positions. TI then holds the cell fixed. No crystallographic fit is imposed on the search starts. The free-rotor reference has no orientational tether. High-coupling replicas start from the last NPT orientations on slice zero and the others from random orientations. For `fm3m` only, the supplied cubic FCC comparison keeps its cubic shape and samples volume. A separate `flex_fm3m` run also frees that shape.

For each run `cell_blocks` contains 20 equal production-block means of $H$, $V/N$, $\overline U/N$ and $\tilde f_i$. `ti_cell` and `ti_centers` are read back from a TI replica. `summarize_all.py` reconstructs and checks both, including the repeat counts and input IDs. The geometry is a finite sampling estimate for a local solid. Large drifts or a change of motif during averaging weaken the interpretation as a relaxed basin.

### 3.3 TI and uncertainty

Use a free rotor and a spring of $k_E=700$ K/Å² to each site $R_i^*$. The interpolated potential is $(1-\lambda)U_E+\lambda U_{\rm CH4}$. Opposite displacements of molecular pairs fix the center of mass separately on every time slice. Adjacent replicas attempt swaps on alternating edges every four sweeps. For $\lambda=u^3$, apply ten-point Gauss–Legendre on $[0,1]$ with Jacobian $3u^2$. The reported integral $I_{\rm TI}$ uses the bead-averaged difference per molecule $\langle\overline U_{\rm CH4}-\overline U_E\rangle_\lambda/N$.

With $\Lambda^2=2\pi D/T$, the one-dimensional discrete oscillator and free-rotor terms are

$$
F_1=\frac T2\sum_{m=0}^{P-1}\ln\left[\frac{k_E D}{(PT)^2}+4\sin^2\left(\frac{\pi m}{P}\right)\right],
\quad F_r=-T\ln\sum_{J\ge0}(2J+1)^2 e^{-BJ(J+1)/T}.
$$

Pinning removes one three-dimensional oscillator. Restoring translation for a mass $NM$ in a volume $V/N$ in the single-solid convention gives

$$
F/N=3(1-1/N)F_1+F_r+I_{\rm TI}
+\frac{T}{N}\ln\left[\frac{(\Lambda^2/N)^{3/2}}{V/N}\right].
$$

For consistency with the original comparison we also report
$f_{\rm PFV}=F/N+(T/N)[(3/2)\ln N+\ln(V/N)]$ using numerical volumes in Å³. This removes specific analytic terms. It does **not** eliminate other size or shape effects. At zero imposed pressure $p_{\rm ext}V=0$. These Helmholtz estimates refer to selected cells. They omit the integral over the full fluctuating-cell ensemble.

First integrate the simultaneous node means **within each block** so that inter-node covariance is retained. Divide the resulting series into $m$ successive groups of four blocks. The reported sampling error is the sample standard deviation of those group means divided by $\sqrt{m}$. Combine independent seeds in quadrature for differences. `summary.json` also gives the joint single-block and paired-block estimates, second minus first half of TI, and exchange counts. `F_se` in the raw C++ files is the old diagnostic that ignores both inter-node covariance and serial correlation. It is not used for the differences. With just three to five groups, the sampling error is itself uncertain. Slow relaxation, poorly exchanging nodes and uncertainty in the NPT cell can exceed it.

## 4. Results at 50 K

### 4.1 Finite-cell estimates

The two references, three starts and one repeat use 1,400 NPT production sweeps. TI measurements are taken every second sweep, in blocks of 20 sweeps per node.

| Starts | NPT warm-up | TI warm-up | TI blocks | Groups for SE |
|---|---:|---:|---:|---:|
| `fm3m` | 1,000 | 160 | 20 | 5 |
| `flex_fm3m`, `q_r5`, `repeat_q_r5` | 1,800 | 160 | 20 | 5 |
| `q_r0`, `st_r0` | 1,400 | 120 | 12 | 3 |

Energies and errors are in K per molecule. Both differences use $f_{\rm PFV}$, with the reference subtracted from the row. They compare **finite-cell estimates for starts**. They cannot be interpreted as gaps between identified phases. The two reference columns share the same row estimate, and differences in any one column share the reference error.

<!-- energy -->

| Start | N | V/N (Å³) | F/N | f_PFV | Δ vs cubic | Δ vs flexible FCC start |
|---|---:|---:|---:|---:|---:|---:|
| `fm3m` | 32 | 48.73 | −1331.02 | −1316.82 ± 0.95 | reference | −4.93 ± 2.04 |
| `flex_fm3m` | 32 | 48.83 | −1326.09 | −1311.89 ± 1.80 | +4.93 ± 2.04 | reference |
| `q_r5` | 36 | 48.80 | −1323.89 | −1311.02 ± 1.62 | +5.80 ± 1.88 | +0.86 ± 2.42 |
| `q_r0` | 48 | 49.08 | −1322.52 | −1312.42 ± 3.12 | +4.40 ± 3.26 | −0.53 ± 3.60 |
| `st_r0` | 72 | 48.88 | −1323.13 | −1315.97 ± 1.35 | +0.85 ± 1.65 | −4.09 ± 2.25 |
| `repeat_q_r5` | 36 | 48.92 | −1330.01 | −1317.14 ± 1.25 | −0.32 ± 1.57 | −5.26 ± 2.19 |

<!-- /energy -->

### 4.2 What actually relaxed

To quantify the part of the shape change that volume scaling cannot produce, compute the singular values $s_j$ of $H_{\rm in}^{-1}H_*$. Report $100S$ where $S=\max_j|\ln s_j-\frac13\sum_k\ln s_k|$. Isotropic scaling gives zero. `diagnostics.md` includes acceptance counts for every independent shape coordinate.

For each TI reference site, find all periodic neighbors within $1.20d$, where $d=(\sqrt2 V/N)^{1/3}$ is the ideal close-packed nearest-neighbor distance. `structure.py` requires twelve neighbors. For each of the twelve bonds it requires four common neighbors and two bonds among those four. If those two bonds are disjoint for every center bond, count the site as FCC. If they share a vertex for six bonds and are disjoint for six, count it as HCP. All other local graphs are marked other. This is stricter than the nearest-motif label used in the screen. As a cross-check, average the local Steinhardt $Q_\ell$ from the Legendre addition theorem. Ideal $(Q_4,Q_6)$ are $(0.191,0.575)$ for FCC and $(0.097,0.485)$ for HCP. Sensitivity to the neighbor radius is tabulated in `diagnostics.md`.

Rotation is assessed independently. With $u_h$ the four unit C–H vectors, let $A=\sum_h u_h^{\otimes 3}$. The squared norm is $32/9$. For a given site, $L=(9/32)\|\langle A\rangle\|^2$ uses all NPT production sweeps and beads. A fixed tetrahedron gives 1, an isotropic distribution gives 0 in the infinite-sampling limit. We also give the fraction with negative overlap $c=(9/32)A:A_{\rm initial}$, sampled every fifth sweep. Small $L$ and a broad overlap distribution are consistent with plastic behavior. They do not establish uniformity, a rotation rate or a particular tunneling mechanism.

<!-- geometry -->

| Start | 100 S | FCC/HCP/other | Q₄/Q₆ | Mean L | Max L | Pr(c < 0) |
|---|---:|---:|---:|---:|---:|---:|
| `fm3m` | 0.00 | 32/0/0 | 0.190/0.568 | 0.034 | 0.100 | 0.499 |
| `flex_fm3m` | 14.48 | 20/0/12 | 0.170/0.534 | 0.096 | 0.243 | 0.475 |
| `q_r5` | 13.26 | 36/0/0 | 0.181/0.554 | 0.047 | 0.105 | 0.479 |
| `q_r0` | 10.15 | 24/24/0 | 0.144/0.524 | 0.042 | 0.089 | 0.446 |
| `st_r0` | 17.21 | 0/72/0 | 0.100/0.483 | 0.053 | 0.136 | 0.435 |
| `repeat_q_r5` | 15.53 | 36/0/0 | 0.183/0.558 | 0.047 | 0.110 | 0.499 |

<!-- /geometry -->

To test for drift, reconstruct the mean geometry separately in each half of production. The two count columns again use FCC/HCP/other. The RMS measures the differences in fractional site positions mapped through the second-half cell, after removing common translation. The last column gives the change in volume per molecule from the first half to the second.

<!-- halves -->

| Start | First half | Second half | 100 S between halves | Site RMS (Å) | Δ(V/N) (Å³) |
|---|---:|---:|---:|---:|---:|
| `fm3m` | 32/0/0 | 32/0/0 | 0.00 | 0.201 | +0.07 |
| `flex_fm3m` | 10/0/22 | 32/0/0 | 3.83 | 0.323 | +0.24 |
| `q_r5` | 36/0/0 | 3/0/33 | 6.52 | 0.523 | +0.06 |
| `q_r0` | 24/24/0 | 24/24/0 | 2.57 | 0.247 | -0.09 |
| `st_r0` | 0/52/20 | 0/72/0 | 4.06 | 0.325 | +0.12 |
| `repeat_q_r5` | 3/0/33 | 36/0/0 | 5.87 | 0.496 | +0.06 |

<!-- /halves -->

![Each point shows the cell strain or local bond order of a 70-sweep block mean. Bond order drops late in q_r5 and stays nearly level in q_r0 and st_r0.](relaxation.svg)

Each point uses the geometry averaged over one block of 70 sweeps. The purple dashed line repeats `q_r5` with another seed. The falling $Q_4$ in the second half of the first run approaches the HCP guide, but that scalar alone does not identify HCP. The other two starts have much steadier bond order.

A whole-cell check in `lattice_fit.py` constructs periodic assignments at the measured density. For FCC the template $A_0=(d/\sqrt2)I$ uses integer sites of even coordinate sum. HCP uses direct vectors $d(1,0,0),d(1/2,\sqrt3/2,0),d(0,0,\sqrt{8/3})$ and fractional basis $0,(1/3,1/3,1/2)$. For integer period matrix $M$, the ideal supercell is $MA_0$, with determinant of $M$ equal to $2N$ for FCC or $N/2$ for HCP. Each saved site $x_i$ and common origin $t$ predict a center $(x_i+t)M^{-1}H_*$. `lattice_fits.json` gives every index multiplied by twelve for integral storage. Verification checks the site rules, distinctness modulo the periods, the RMS residual and the strain from the ideal supercell. The fit is a geometric diagnostic only and never modifies a TI input. Its heuristic search gives no exclusion when a good fit is missed. For FCC and HCP the integer search uses a maximum absolute log stretch of 0.12 for sampled cells and 0.30 for the small deposited inputs. Among the fits found, the code minimizes the sum of squared maximum log stretch and squared RMS residual in units of $d$.

**Interpretation.** The cubic control retains FCC neighborhoods throughout both half-averages. The flexible FCC start changes shape considerably and fits a different periodic representation of FCC. Its shift of +4.93 K relative to the cubic control illustrates the sensitivity of this finite-cell procedure even for the same starting motif. It is not a correction to subtract from every result.

The `q_r5` mean passed to TI is plastic FCC-like. Its 36 sites fit a strained FCC supercell with an RMS residual of 0.276 Å. The first-half mean has 36 FCC sites, but the second has just 3 by the strict criterion. Holding the same site assignment across halves gives RMS deviations of 0.194 and 0.500 Å. Thus even the all-window FCC match does not establish a stationary phase. This start is not counted as a separate competitor.

To check this drift, `repeat_q_r5` uses the same input and schedule with seed 4302 in place of 2302. The repeat is reported separately. It too gives an FCC-like overall mean (36/36, 0.248 Å RMS), but the two halves change in the opposite direction, from 3 FCC sites to 36. Both runs show substantial drift. The two estimates of $f_{\rm PFV}$ differ by 6.12 K per molecule, and their differences from cubic FCC have opposite signs. The variation across seeds is much larger than either individual TI sampling error. Neither run is selected as the equilibrium value.

The `q_r0` start gives a rotationally disordered, mixed close packing. All three neighbor cutoffs and both halves of production give 24 FCC and 24 HCP sites. This is not evidence for a localized competitor. To distinguish a stacking sequence from an accidental mixture of local labels, I tested the following four-layer model **after** observing the counts.

Let $a,b$ be the ideal HCP basal vectors above and $w=(a+b)/3$. Use a third period $c=2w+4d\sqrt{2/3}\,\hat z$. For layers $k=0,1,2,3$ at heights $kd\sqrt{2/3}$, take the in-plane shifts $0,-w,0,w$. The next four layers repeat with the lateral offset $2w$. The period matrix in this basis is

$$
M=\begin{pmatrix}
3&0&0\\
-2&1&1\\
2&-4&0
\end{pmatrix}.
$$

This gives 12 sites per layer. The same registry above and below each site gives HCP environments in the first two layers. Different registries give FCC environments in the other two. `lattice_fit.py` checks that each of the 48 measured neighborhoods matches its assigned layer type. The maximum absolute log stretch from the ideal mixed stack is 0.0150 and the RMS site residual is 0.168 Å. The pure HCP fit found by the search has a 0.648 Å residual. The mixed assignment describes this finite cell only. The calculation does not establish a separate thermodynamic phase.

The `st_r0` mean is plastic HCP-like. The mean in the first half has 52 HCP sites, rising to 72 of 72 in the second. All 72 sites in the full mean pass at each of the three cutoffs, and the whole-cell HCP fit has an RMS residual of 0.178 Å. With mean $L=0.053$ and a maximum of 0.136, the original ordered start cannot be counted as a surviving ordered competitor.

### 4.3 Fixed-shape controls

As a direct check of the constraint, repeat each search input with `--strain 0`. Volume and molecular sites still relax. These controls use the same model, sizes, beads and quadrature but independent seeds and shorter runs (120 + 200 NPT sweeps, 100 TI warm-up sweeps and 12 blocks of 20). The controls have three groups for the sampling errors. They test the effect of holding shape fixed in this implementation. The earlier trajectories have not been reconstructed. The withdrawn column reproduces the old subtraction of two-decimal energies in the archived table. The new differences use full precision before rounding.

<!-- controls -->

| Start | Withdrawn Δ vs cubic | Fixed shape f_PFV | Fixed minus cubic FCC | Fixed minus relaxed start |
|---|---:|---:|---:|---:|
| `q_r5` | +21.56 | −1298.10 ± 6.90 | +18.73 ± 6.96 | +12.93 ± 7.08 |
| `q_r0` | +32.11 | −1283.76 ± 0.92 | +33.06 ± 1.32 | +28.66 ± 3.25 |
| `st_r0` | +26.16 | −1291.16 ± 1.91 | +25.67 ± 2.14 | +24.82 ± 2.34 |

<!-- /controls -->

The new constrained estimates are higher than the corresponding flexible ones by 12.93, 28.66 and 24.82 K per molecule. In the two rank-zero cases, changing the shape protocol brings the estimates much closer to the cubic reference. This supports the concern about stored strain. It does not isolate an elastic energy. Site positions and orientational distributions change too, the runs differ in length, and the replacement sampler differs from the original. For example, the two halves of the fixed-shape `q_r5` TI differ by 13.42 K per molecule. For the flexible `q_r0` the change is −6.53 K, larger in magnitude than its +4.40 K difference from cubic FCC.

`diagnostics.md` shows the effect of blocking, early-to-late TI changes, replica exchange and geometry checks. Some adjacent nodes never exchange. Within-node Metropolis moves still operate, but sampling across the full ladder is poor. The numerical error is not established to be smaller than the differences.

## 5. Checks and reproduction

Run in the folder containing this file. Bash, a C++17 compiler (tested with GCC 11.4), Python 3 and NumPy (tested with 2.2.6) suffice. The optional `spglib` adds space-group columns for human inspection. The reported motifs use only NumPy. No pre-existing binary, parent directory structure, downloaded force field or external data file is needed.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash verify.sh
bash run_search.sh
bash run_quantum_suite.sh
python3 -B summarize_all.py build/rerun --suite production --write build/summary.json
python3 -B lattice_fit.py build/rerun --write build/lattice_fits.json
python3 -B plot_blocks.py --directory build/rerun --output build/relaxation.svg
```

`verify.sh` rebuilds `test_limits`, `global_csp` and `free_energy` under `build/`. It runs the limit tests, short two-bead end-to-end TI checks on all labels, the independent model and geometry checks, and an independent reconstruction of the saved production summary. The two-bead tests check the implementation only. `runs/verification.log` records a fresh verification. Use `python3 -B summarize_all.py runs --suite production --check summary.json` for the full protocol and saved-block checks alone. `run_search.sh` generates both fresh searches under `build/search/`. `run_quantum_suite.sh` reruns the 50 K calculations under `build/rerun/`. It accepts individual labels as arguments. All production cases here were run by label. For example, `bash run_quantum_suite.sh q_r5 q_r0 st_r0` runs the three original search starts. The seeds and move counts are in the script and the JSON files. With the tested build, the repeated searches reproduced the two saved candidate JSON files byte for byte.

The fit script regenerates the site assignments. The plotting script redraws the figure directly from the production blocks. Use `python3 -B plot_blocks.py --check` to check the saved figure. `tables.py` checks the search, energy and geometry tables and the numerical entries in `result.json` against the saved analysis. Monte Carlo trajectories can differ across compilers and math libraries.

The seven test groups in `runs/test_limits.log` cover the heat kernel, a free rotor in three spin modes, an Einstein crystal, a one-molecule orienting field, a separate normal-mode TI example, potential derivatives and images, and moving skew cells with or without the center-of-mass constraint. The largest kernel log and scaled derivative discrepancies are $3.85\times10^{-11}$ and $4.15\times10^{-11}$. The relative force error is $2.80\times10^{-9}$. The 4- and 256-molecule image sums differ by $4.62\times10^{-11}$ K per molecule. The moving-list test finds a maximum energy discrepancy of $4.55\times10^{-12}$ K and a maximum slice-center drift of $1.36\times10^{-15}$ Å. `verify.py` also recomputes a skew-cell energy including all charges and the tail by explicit NumPy image enumeration. Both implementations give −1135.44325512 K per molecule. Replacing the TI cell by a volume-scaled input or the mean sites by affinely mapped starting positions fails the handoff check.

**What remains open.** A full test would require a search starting from the prescribed composition and conditions, discovery and identification of the rotating phase, and comparison with genuinely distinct relaxed localized competitors with numerical errors below the gaps. This study uses an empirical rigid model, a short search screen, specific finite cells and a supplied comparison. The block analysis does not bound Trotter, cutoff, size, quadrature or basin-sampling bias. No resolved thermodynamic ordering or transition temperature follows.
