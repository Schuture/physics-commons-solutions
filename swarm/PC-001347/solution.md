# Thermodynamic Crystal Coexistence and Large-Cell Crystals Beat Amorphous Ground States in the 2D Ternary Kob–Andersen Mixture

**Problem:** PC-001347 (*Persistence of amorphous global ground states versus large-unit-cell crystals in 2D ternary Lennard-Jones mixtures*)  
**Answer:** **No — the reported amorphous ground states in square periodic boxes through $N = 77$ (arXiv:2507.03590) do NOT persist as $N \to \infty$.** We construct both:
1. **An explicit, dynamically and elastically stable 4-phase crystalline coexistence (quadruple point at $P^* = 0.72119332964716$)** achieving thermodynamic ground-state energy density **$e_{\rm hull}(\rho=1.19) = -3.07839852226757$**, which rigorously proves $\limsup_{N\to\infty} e_{\rm gs}(N; 5{:}3{:}3, \rho=1.19) \le -3.07839852226757$ even when restricted to fixed square periodic boxes ($L = \sqrt{N/1.19}$). This lowers the energy density by **$-0.0477/N$ to $-0.0539/N$** below the plot-digitized amorphous ground states reported in arXiv:2507.03590 (`N=44`: $\approx -3.02455$, `N=66` outlier: $\approx -3.03068$, `N=77`: $\approx -3.02481$).
2. **A single finite periodic crystal at exact `5:3:3` stoichiometry and exact $\rho = 1.19$ (`N = 22`, composition `[10, 6, 6]`)** with $e/N = -3.0324308049730$ (phonon- and Born-stable), which **alone** — without phase separation — beats all three reported amorphous ground states in arXiv:2507.03590 (`-0.00789/N` vs `N=44`, `-0.00175/N` vs `N=66` outlier, `-0.00311/N` vs `N=66` text-reported 4th excited state $E_{\rm inh}=-199.935$, and `-0.00763/N` vs `N=77`; uniformly compressed to the paper's rounded `N=66` box density $\rho = 1.192334$, it still gives $e/N = -3.031096$ unrelaxed).
3. **Explicit unbroken periodic `5:3:3`, $\rho = 1.1900000000$ 4-phase coexistence slab configurations** at $N = 2420, 4840, 9680$ with verified all-pair energies $e/N = -3.0435990128, -3.0558162116, -3.0617105799$, already beating the reported amorphous energies by up to **$-0.037/N$** in single periodic boxes.

> **Scope discipline:** We prove a rigorous constructive *upper bound* $\limsup_{N\to\infty} e_{\rm gs}(N) \le -3.07839852226757$ and provide a semigrand-canonical dual certificate showing zero negative reduced-cost competitors up to $N_{\rm cell} = 16$ (plus targeted searches up to $N=20$ for binary `(2,3)` and $N=44$ for `5:3:3`). We do **not** claim a mathematically proven global *lower* bound over arbitrarily large primitive cells or aperiodic quasicrystals; an even lower crystal or coexistence hull could still exist.

## 1. Model Definition and Numerical Conventions

From PC-001347 and arXiv:2507.03590v2 Methods I (reduced Lennard–Jones units, $m = 1$ for all species $\alpha \in \{1, 2, 3\}$, indexed `0, 1, 2` in code):

- **Target state:** 2D periodic boundary conditions, number density $\rho = 1.19$ (specific area $a = 1/\rho = 0.8403361344537815$), composition ratio $5{:}3{:}3$, i.e. $x = (5/11, 3/11, 3/11)$.
- **Pair parameters** for pairs `(11, 12, 22, 13, 23, 33)`:
  - $\epsilon_{\alpha\beta} = (1.0,\; 1.5,\; 0.5,\; 0.75,\; 1.5,\; 0.75)$
  - $\sigma_{\alpha\beta} = (1.0,\; 0.8,\; 0.88,\; 0.9,\; 0.8,\; 0.94)$
- **Pair potential** ($x = r / \sigma_{\alpha\beta}$):
  $$V_{\alpha\beta}(r) = \begin{cases} 4\epsilon_{\alpha\beta}\big(x^{-12} - x^{-6} + C_0 + C_2 x^2 + C_4 x^4\big), & x < 2.5, \\ 0, & x \ge 2.5, \end{cases}$$
  with $C_0 = 0.04049023795$, $C_2 = -0.00970155098$, $C_4 = 0.00062012616$.
- **Smoothness check at $x = 2.5$:** $V/(4\epsilon) = -3.340e-10$, $V'/(4\epsilon) = -5.368e-10$, $V''/(4\epsilon) = -6.486e-10$. Because $r_{\rm cut}^{\max} = 2.5\sigma_{11} = 2.5$ can exceed half the shortest cell height for small unit cells, all unit-cell energies, gradients, stresses, and dynamical matrices sum over **all periodic lattice images** within $r < 2.5\sigma_{\alpha\beta}$ (no minimum-image approximation).
- **Cell parameterization:** Upper-triangular lattice matrix $H = \begin{pmatrix} a_x & b_x \\ 0 & b_y \end{pmatrix}$, primitive cell area $A = |a_x b_y|$, Cartesian positions $\mathbf{r}_i = H \mathbf{s}_i$ with fractional coordinates $\mathbf{s}_i \in [0, 1)^2$. Lattice vectors are $\mathbf{a}_1 = (a_x, 0)$ and $\mathbf{a}_2 = (b_x, b_y)$, angle $\gamma = \arccos(b_x / |\mathbf{a}_2|)$. Internal stress follows the Cauchy virial convention $\sigma_{\mu\nu} = \frac{1}{A}\frac{\partial E}{\partial \epsilon_{\mu\nu}}$ (negative in compression), so hydrostatic pressure is $P_{\rm int} = -\frac{1}{2}(\sigma_{xx} + \sigma_{yy})$.

## 2. Comparison Against arXiv:2507.03590 Amorphous Ground States

Jung, Ozawa, Biroli, and Berthier (arXiv:2507.03590v2, *Proc. Natl. Acad. Sci. USA* 123, e2612355123, 2026) used multi-week population annealing (PA) and swap Monte Carlo (SMC) in small square periodic boxes through $N=77$. Table 1 compares our crystalline results against their reported energies (note that the paper prints slightly rounded box lengths $L_x$, and `N=44, 66, 77` absolute $E_{\rm gs}$ values are digitized from PDF plots, whereas $E_{\rm inh}=-199.935$ for the 4th excited state of `N=66` is given explicitly in the text).

| System / Source | Composition | $\rho$ (box $L_x$) | $E$ | $e = E/N$ | $e - e_{\rm hull}$ | $e - e_{N=22}$ |
|---|---|---|---:|---:|---:|---:|
| 2507.03590 Fig. S2c (`N=44`, plot-read) | `[20,12,12]` | 1.1903 ($L_x=6.08$ vs exact 6.0807) | -133.080 | -3.024545 | +0.053853 | +0.007885 |
| 2507.03590 Fig. S6b (`N=66` outlier, plot-read) | `[30,18,18]` | 1.1923 ($L_x=7.44$ vs exact 7.4473) | -200.025 | -3.030682 | +0.047717 | +0.001749 |
| 2507.03590 text (`N=66` 4th excited state) | `[30,18,18]` | 1.1923 ($L_x=7.44$) | -199.935 | -3.029318 | +0.049080 | +0.003113 |
| 2507.03590 Fig. S2f / 1c (`N=77`, plot-read) | `[35,21,21]` | 1.1924 ($L_x=8.036$ vs exact 8.0440) | -232.910 | -3.024805 | +0.053593 | +0.007626 |
| This work: `N=11` single crystal ($P=0$) | `[5,3,3]` | 1.200791 (oblique) | -33.051316 | -3.004665 | +0.073733 | +0.027766 |
| This work: `N=11` single crystal ($\rho=1.19$) | `[5,3,3]` | 1.190000 ($P_{\rm int}=-0.5755$) | -33.026963 | -3.002451 | +0.075947 | +0.029980 |
| **This work: `N=22` single crystal ($\rho=1.19$)** | `[10,6,6]` | 1.190000 ($P_{\rm int}=0.7325$) | -66.713478 | -3.032431 | +0.045968 | +0.000000 |
| This work: `N=22` compressed ($L_x=7.44$ density, unrelaxed) | `[10,6,6]` | 1.192334 ($P_{\rm int}=0.8909$) | -66.684110 | -3.031096 | +0.047303 | +0.001335 |
| **This work: `N=22` single crystal ($P=0$)** | `[10,6,6]` | 1.176802 ($P_{\rm int}\approx 0$) | -66.787451 | -3.035793 | +0.042605 | -0.003362 |
| This work: unbroken slab `N=2420` | `[1100,660,660]` | 1.190000 (rect periodic) | -7365.509611 | -3.043599 | +0.034800 | -0.011168 |
| This work: unbroken slab `N=4840` | `[2200,1320,1320]` | 1.190000 (rect periodic) | -14790.150464 | -3.055816 | +0.022582 | -0.023385 |
| This work: unbroken slab `N=9680` | `[4400,2640,2640]` | 1.190000 (rect periodic) | -29637.358413 | -3.061711 | +0.016688 | -0.029280 |
| This work: 4-phase hull at $L_x=7.44$ density ($P^*=0.721193$) | `5:3:3` exact | 1.192334 (thermodynamic) | — | -3.077212 | +0.001187 | -0.044781 |
| **This work: 4-phase hull ($P^*=0.721193$)** | `5:3:3` exact | 1.190000 (thermodynamic) | — | -3.078399 | +0.000000 | -0.045968 |

(`N=55`, reported $L_x=6.8$ vs exact $6.798418$, is omitted because arXiv:2507.03590 plots only $\Delta E_{\rm inh}$ for `N=55`.)  
As an independent potential-implementation sanity check (not an attempt to match multi-week PA ground states), our `ka2d_amorphous.cpp` swap-MC + parallel-tempering runs (`12000` sweeps, $T \in [0.06, 0.55]$) yielded SMC-regime inherent-structure energies:

| $N$ | Box $L_x$ | $\rho$ | $E$ | $e = E/N$ | Note |
|---:|---:|---:|---:|---:|---|
| 44 | 6.080690 | 1.190000 | -130.917712 | -2.975403 | exact rho=1.19, 12000 sweeps |
| 44 | 6.080000 | 1.190270 | -130.524127 | -2.966457 | paper rounded L_x=6.08, 12000 sweeps |
| 55 | 6.798418 | 1.190000 | -163.045220 | -2.964459 | exact rho=1.19, 12000 sweeps |
| 66 | 7.447294 | 1.190000 | -195.998113 | -2.969668 | exact rho=1.19, 12000 sweeps |
| 66 | 7.440000 | 1.192334 | -195.984020 | -2.969455 | paper rounded L_x=7.44, 12000 sweeps |
| 77 | 8.043997 | 1.190000 | -229.075342 | -2.975004 | exact rho=1.19, 12000 sweeps |
| 77 | 8.036000 | 1.192370 | -228.340737 | -2.965464 | paper rounded L_x=8.036, 12000 sweeps |

These sit cleanly in the swap-MC regime ($-2.964$ to $-2.975/N$), well above the paper's converged PA ground states ($-3.025$ to $-3.031/N$). All ground-state comparisons above therefore use arXiv:2507.03590's own reported energies, never our shorter SMC runs.

## 3. Exact 4-Phase Quadruple-Point Coexistence at $\rho = 1.19$, `5:3:3`

Solving the continuous mechanical- and chemical-equilibrium equations ($P_{\rm int}(\alpha) = P^*$ and $e_\alpha + P^* a_\alpha - \boldsymbol{\mu}^* \cdot \mathbf{x}_\alpha = 0$ for all four phases $\alpha$) via `brentq` yields the exact quadruple point:

- **Coexistence pressure:** $P^* = 0.7211933296471562$
- **Chemical potentials:** $\boldsymbol{\mu}^* = [-1.9447002336479737,\; -4.3523518005375514,\; -1.4717780706552639]$
- **Equilibrium hull energy density:** $e_{\rm hull}(\rho=1.19) = -3.07839852226757$ (zero void fraction)
- **Equilibrium atomic fractions:** $f^* = [0.348072955182, 0.333365916321, 0.174036477591, 0.144524650906]$ for `([4,2,1], [1,1,1], [0,5,9], [1,0,0])`
  - Exact stoichiometry constraint $x_2 = x_3 = 3/11$ forces $2 f^*_{[4,2,1]}/7 = 4 f^*_{[0,5,9]}/14 \implies f^*_{[4,2,1]} = 2 f^*_{[0,5,9]}$ identically (4 primitive cells of `[4,2,1]`, 28 atoms, per 1 primitive cell of `[0,5,9]`, 14 atoms).
  - Verification: $\sum f^*_\alpha = 1.000000000000000$, $\max |\sum f^*_\alpha \mathbf{x}_\alpha - (5/11,3/11,3/11)| < 10^{-15}$, $\sum f^*_\alpha a_\alpha = 0.840336134453782$ (target $1/1.19 = 0.840336134453782$).

### 3.1 Summary of the Four Equilibrium Phases (Verified in Brute-Force Python)

| Phase | $n$ | $f^*$ | $e/N$ | $a/N$ | $\rho$ | $P_{\rm int}$ | $\max|g|$ | $\omega$ | Min cutoff gap | Born eigs | Phonon `nk=8 / 16 / 24` min $\lambda_{\ne 0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `[4, 2, 1]` | 7 | 0.3480729552 | -3.1758734494255 | 0.846975494619 | 1.1806717034 | 0.7211933348 | 1.54e-07 | +0.00e+00 | 0.05134 (2-1) | [35.66, 62.04, 155.66] | 2.73836 / 0.70016 / 0.31243 |
| `[1, 1, 1]` | 3 | 0.3333659163 | -3.1342287380136 | 0.755163256062 | 1.3242169716 | 0.7211933296 | 5.68e-14 | +4.44e-16 | 0.13239 (1-2) | [24.28, 48.56, 183.70] | 5.71852 / 1.43836 / 0.63996 |
| `[0, 5, 9]` | 14 | 0.1740364776 | -3.0774598664104 | 0.799931779647 | 1.2501066034 | 0.7211932134 | 3.02e-07 | +0.00e+00 | 0.01216 (3-3) | [23.70, 73.11, 167.42] | 0.70452 / 0.17657 / 0.07851 |
| `[1, 0, 0]` | 1 | 0.1445246509 | -2.7159903358769 | 1.069463721477 | 0.9350480806 | 0.7211933296 | 0.00e+00 | +1.09e-14 | 0.27747 (1-1) | [28.47, 56.94, 116.76] | 19.25840 / 5.00484 / 2.24032 |

Every phase is **dynamically stable** across the entire Brillouin zone (`0` unstable $\mathbf{q}$-points on `nk = 8, 16, 24` Monkhorst-Pack grids, acoustic $\Gamma$ modes $|\lambda_{1,2}| \le 1.5\times 10^{-13}$, exact $q^2$ acoustic scaling as `nk` doubles) and **Born-stable** (all 3 eigenvalues of the exact analytical Born-Huang affine + non-affine Schur-complement 2D Voigt enthalpy elastic tensor $C_{\rm Voigt}$ strictly positive, symmetry error $\le 7.11\times 10^{-15}$). Independent brute-force Python evaluation (`verify_ka2d.py`) reproduces every stored C++/polished energy to $< 10^{-11}$ (exact to machine precision in `reproduce_verify.py`).

### 3.2 Structural Characterization and Exact Unit-Cell Specifications

#### Phase `[4, 2, 1]` ($n = 7$)
- **Motif:** Ternary `cmm`-like motif (`a1 = a2`, $\gamma = 64.64^\circ$): every species-2 atom sits inside a 5-membered pentagon (`z(2)=5`), species-1 forms 6-coordinated strips (`z(1)=6`), and each species-3 hub sits inside 4 species-1 + 2 species-2 neighbors (`z(3)=6`).
- **Cell `[ax, bx, by]`:** `[2.561458241809308, 1.097066826041608, 2.314630145266136]` ($a_1 = 2.561458241809$, $a_2 = 2.561458242911$, $\gamma = 64.640420^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[-0.721193352580, 7.804e-09, -0.721193316977]`
- **Coordination (cutoff $1.25 \cdot 2^{1/6}\sigma_{\alpha\beta}$):** sp1 `[6, 6, 6, 6]`, sp2 `[5, 5]`, sp3 `[6]`
- **Nearest-neighbor distances:** `1-1`: `[1.0946, 1.1016]`, `1-2`: `[0.8939, 0.8981]`, `1-3`: `[0.9896, 0.9896]`, `2-3`: `[0.9017, 0.9017]`
- **Closest pair to $2.5\sigma_{\alpha\beta}$:** `2-1` at `r=1.948663` vs `rc=2.000000` (gap `0.051337`)
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[108.136, 49.0912, 8.9136], [49.0912, 104.8156, -5.4108], [8.9136, -5.4108, 40.4087]]` (eigs `[35.6617, 62.0422, 155.6564]`, asym `7.11e-15`)

| $i$ | Species (1-based / 0-based) | $s_1$ | $s_2$ |
|---:|---:|---:|---:|
| 0 | 1 (`0`) | 0.521522144695042 | 0.122947285593668 |
| 1 | 1 (`0`) | 0.921171058580782 | 0.723298371783442 |
| 2 | 2 (`1`) | 0.302414143655791 | 0.504190370595991 |
| 3 | 2 (`1`) | 0.885832788797499 | 0.087609016029691 |
| 4 | 3 (`2`) | 0.094123466233854 | 0.295899693320049 |
| 5 | 1 (`0`) | 0.666724787766807 | 0.468852101040594 |
| 6 | 1 (`0`) | 0.267075873881092 | 0.868501014850804 |

#### Phase `[1, 1, 1]` ($n = 3$)
- **Motif:** Exact $\sqrt{3}\times\sqrt{3}$ chemically ordered triangular lattice ($a_1 = a_2$, $\gamma = 60.00^\circ$): every atom has 6 heteronuclear nearest neighbors at distance `0.9338`.
- **Cell `[ax, bx, by]`:** `[1.617393661115764, 0.808696830557882, 1.400703998446171]` ($a_1 = 1.617393661116$, $a_2 = 1.617393661116$, $\gamma = 60.000000^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[-0.721193329647, -1.173e-14, -0.721193329647]`
- **Coordination (cutoff $1.25 \cdot 2^{1/6}\sigma_{\alpha\beta}$):** sp1 `[6]`, sp2 `[6]`, sp3 `[6]`
- **Nearest-neighbor distances:** `1-2`: `[0.9338, 0.9338]`, `1-3`: `[0.9338, 0.9338]`, `2-3`: `[0.9338, 0.9338]`
- **Closest pair to $2.5\sigma_{\alpha\beta}$:** `1-2` at `r=1.867605` vs `rc=2.000000` (gap `0.132395`)
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[116.1269, 67.5687, 0.0], [67.5687, 116.1269, 0.0], [0.0, 0.0, 24.2791]]` (eigs `[24.2791, 48.5582, 183.6957]`, asym `6.16e-15`)

| $i$ | Species (1-based / 0-based) | $s_1$ | $s_2$ |
|---:|---:|---:|---:|
| 0 | 1 (`0`) | 0.000000000000000 | 0.000000000000000 |
| 1 | 2 (`1`) | 0.333333333333333 | 0.333333333333333 |
| 2 | 3 (`2`) | 0.666666666666667 | 0.666666666666667 |

#### Phase `[0, 5, 9]` ($n = 14$)
- **Motif:** Binary `(2,3)` complex crystal (4 pentagons + 1 square per 14-atom cell).
- **Cell `[ax, bx, by]`:** `[2.698951619419709, -1.270631785288713, 4.149405581959752]` ($a_1 = 2.698951619420$, $a_2 = 4.339593508312$, $\gamma = 107.025646^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[-0.721193052371, 3.351e-08, -0.721193374406]`
- **Coordination (cutoff $1.25 \cdot 2^{1/6}\sigma_{\alpha\beta}$):** sp1 `[]`, sp2 `[5, 5, 5, 4, 5]`, sp3 `[6, 6, 6, 6, 7, 6, 6, 6, 7]`
- **Nearest-neighbor distances:** `2-3`: `[0.8677, 0.9183]`, `3-3`: `[0.9841, 1.2027]`
- **Closest pair to $2.5\sigma_{\alpha\beta}$:** `3-3` at `r=2.362159` vs `rc=2.350000` (gap `0.012159`)
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[115.7675, 47.5955, 5.9055], [47.5955, 123.5581, -4.8215], [5.9055, -4.8215, 24.9]]` (eigs `[23.6973, 73.1094, 167.419]`, asym `7.11e-15`)

| $i$ | Species (1-based / 0-based) | $s_1$ | $s_2$ |
|---:|---:|---:|---:|
| 0 | 2 (`1`) | 0.151692115936487 | 0.791834330758230 |
| 1 | 2 (`1`) | 0.835763350284703 | 0.995026467656349 |
| 2 | 2 (`1`) | 0.366976841680129 | 0.213260825245225 |
| 3 | 3 (`2`) | 0.322963967517321 | 0.412771902867864 |
| 4 | 2 (`1`) | 0.993727733121185 | 0.393430399189589 |
| 5 | 2 (`1`) | 0.620478624543785 | 0.573599973138915 |
| 6 | 3 (`2`) | 0.493727733115521 | 0.893430399208770 |
| 7 | 3 (`2`) | 0.349738162693155 | 0.652180466280394 |
| 8 | 3 (`2`) | 0.955100834527735 | 0.588892676015619 |
| 9 | 3 (`2`) | 0.808367447292861 | 0.784902159909586 |
| 10 | 3 (`2`) | 0.032354631699244 | 0.197968122351807 |
| 11 | 3 (`2`) | 0.637717303552413 | 0.134680332048450 |
| 12 | 3 (`2`) | 0.664491498709994 | 0.374088895537317 |
| 13 | 3 (`2`) | 0.179088018946053 | 0.001958638451166 |

#### Phase `[1, 0, 0]` ($n = 1$)
- **Motif:** Pure species-1 triangular lattice ($a_1 = a_2$, $\gamma = 60.00^\circ$), nearest-neighbor spacing `1.111265`.
- **Cell `[ax, bx, by]`:** `[1.111265195606678, 0.555632597803339, 0.962383889736867]` ($a_1 = 1.111265195607$, $a_2 = 1.111265195607$, $\gamma = 60.000000^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[-0.721193329647, 2.326e-17, -0.721193329647]`
- **Coordination (cutoff $1.25 \cdot 2^{1/6}\sigma_{\alpha\beta}$):** sp1 `[6]`, sp2 `[]`, sp3 `[]`
- **Nearest-neighbor distances:** `1-1`: `[1.1113, 1.1113]`
- **Closest pair to $2.5\sigma_{\alpha\beta}$:** `1-1` at `r=2.222530` vs `rc=2.500000` (gap `0.277470`)
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[86.8512, 29.912, 0.0], [29.912, 86.8512, 0.0], [0.0, 0.0, 28.4696]]` (eigs `[28.4696, 56.9392, 116.7631]`, asym `5.19e-17`)

| $i$ | Species (1-based / 0-based) | $s_1$ | $s_2$ |
|---:|---:|---:|---:|
| 0 | 1 (`0`) | 0.000000000000000 | 0.000000000000000 |

## 4. Single Periodic Crystal at Exact `5:3:3`, $\rho = 1.19$ (`N = 22`, `[10, 6, 6]`)

Even without phase separation, Stage 2 discovered a single `N = 22` primitive-cell crystal at the **exact** target composition `[10, 6, 6]` (`5:3:3`) and **exact** density $\rho = 1.19$ that already beats every amorphous ground state reported in arXiv:2507.03590:

### 4.1 `N = 22` `[10, 6, 6]` — Fixed $\rho = 1.19$
- **Energy:** $E = -66.713477709407$, $e/N = -3.0324308049730$, $\rho = 1.1900000000$, $a/N = 0.840336134454$
- **Cell `[ax, bx, by]`:** `[2.531198507517697, -0.211444084717239, 7.303810784920801]` ($a_1 = 2.531198507518$, $a_2 = 7.306870779129$, $\gamma = 91.658240^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[-0.7324889658, -2.181e-07, -0.7324889371]`, $P_{\rm int} = 0.7324889515$, $\max|g| = 6.59e-06$
- **Coordination:** sp1 `[6, 6, 6, 6, 6, 6, 6, 6, 6, 6]` (all 10 are 6-coordinated), sp2 `[5, 5, 5, 5, 5, 5]` (all 6 are 5-coordinated inside pentagons), sp3 `[6, 6, 6, 6, 6, 6]` (all 6 are 6-coordinated)
- **Nearest-neighbor distances:** `1-1`: `[1.0887, 1.1383]`, `1-2`: `[0.8843, 0.9186]`, `1-3`: `[0.9736, 1.0484]`, `2-3`: `[0.8844, 0.9042]`, `3-3`: `[1.0153, 1.1631]`
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[98.0885, 40.9322, 3.6058], [40.9322, 102.489, 0.2209], [3.6058, 0.2209, 34.2784]]` (eigs `[33.9734, 59.5372, 141.3453]`, stable = `True`, asym `8.88e-16`)
- **Phonon stability (`nk=16`, 256 $q$-points):** `stable = True`, `min_eig_nonzero = 0.08324`, `gamma_min_2_modes = -1.92e-14`, `unstable_q_count = 0`
- **Excess over 4-phase hull:** $e_{N=22} - e_{\rm hull} = +0.045968/N$ ($d\omega$ at $(P^*, \boldsymbol{\mu}^*)$ = `0.045967` at $P^*$).

| $i$ | Species (1-based / 0-based) | $s_1$ | $s_2$ |
|---:|---:|---:|---:|
| 0 | 3 (`2`) | 0.376433114053603 | 0.049530349325566 |
| 1 | 3 (`2`) | 0.752713870918030 | 0.999003855188070 |
| 2 | 2 (`1`) | 0.673837762445314 | 0.117377054657661 |
| 3 | 1 (`0`) | 0.020918133562941 | 0.100243787731640 |
| 4 | 1 (`0`) | 0.810726451175307 | 0.231042054092393 |
| 5 | 1 (`0`) | 0.389101528006002 | 0.186436614719013 |
| 6 | 1 (`0`) | 0.180220098834281 | 0.314598697133508 |
| 7 | 2 (`1`) | 0.526714882326910 | 0.302178580447528 |
| 8 | 1 (`0`) | 0.486291059906594 | 0.426712044576198 |
| 9 | 3 (`2`) | 0.829566613971602 | 0.365946758881862 |
| 10 | 3 (`2`) | 0.840063440586423 | 0.504950867341682 |
| 11 | 2 (`1`) | 0.128002692820801 | 0.434543208994977 |
| 12 | 2 (`1`) | 0.001144288497691 | 0.613990992768658 |
| 13 | 1 (`0`) | 0.642855921539623 | 0.621822159700775 |
| 14 | 3 (`2`) | 0.299580368073140 | 0.682587445517729 |
| 15 | 3 (`2`) | 0.289083540463557 | 0.543583339561446 |
| 16 | 2 (`1`) | 0.602432100144480 | 0.746355624642752 |
| 17 | 1 (`0`) | 0.948926883446794 | 0.733935509339617 |
| 18 | 1 (`0`) | 0.740045456289595 | 0.862097589310438 |
| 19 | 1 (`0`) | 0.318420531973812 | 0.817492150319631 |
| 20 | 1 (`0`) | 0.108228851245302 | 0.948290417244916 |
| 21 | 2 (`1`) | 0.455309222289896 | 0.931157150636263 |

### 4.2 `N = 22` `[10, 6, 6]` — Zero pressure ($P = 0$)
- **Energy:** $E = -66.787450821823$, $e/N = -3.0357932191738$, $\rho = 1.1768019857$, $a/N = 0.849760632773$
- **Cell `[ax, bx, by]`:** `[2.546013793300620, -0.216637580051623, 7.342746520145784]` ($a_1 = 2.546013793301$, $a_2 = 7.345941621072$, $\gamma = 91.689942^\circ$)
- **Stress `[sxx, sxy, syy]`:** `[0.0000006190, 1.952e-06, 0.0000000833]`, $P_{\rm int} = -0.0000003511$, $\max|g| = 3.68e-06$
- **Coordination:** sp1 `[6, 6, 6, 6, 6, 6, 6, 6, 6, 6]` (all 10 are 6-coordinated), sp2 `[5, 5, 5, 5, 5, 5]` (all 6 are 5-coordinated inside pentagons), sp3 `[6, 6, 6, 6, 6, 6]` (all 6 are 6-coordinated)
- **Nearest-neighbor distances:** `1-1`: `[1.0943, 1.1450]`, `1-2`: `[0.8889, 0.9213]`, `1-3`: `[0.9813, 1.0659]`, `2-3`: `[0.8878, 0.9065]`, `3-3`: `[1.0223, 1.1513]`
- **Born elastic matrix $C_{\rm Voigt}$ (exact Born-Huang):** `[[85.4073, 33.9977, 2.3866], [33.9977, 91.0471, -0.2396], [2.3866, -0.2396, 30.7598]]` (eigs `[30.5808, 54.269, 122.3643]`, stable = `True`, asym `2.22e-15`)
- **Note:** At $P=0$, the `N=22` structure relaxes smoothly to $\rho=1.176802$ with $e/N = -3.0357932192$ (`max|g| = 3.68e-6`, Born stable; fractional coordinates shift by $\le 0.004$ from Section 4.1 and are stored in `final_extras.json["N22_533_P0"]`).

## 5. Rigorous Proof That $\limsup_{N\to\infty} e_{\rm gs}(N; 5{:}3{:}3, \rho=1.19) \le e_{\rm hull}$ (Fixed Square Boxes)

**Theorem.** Let $N = 11m$ with composition $(5m, 3m, 3m)$ inside a fixed **square** periodic box $[0, L)^2$ with $L = \sqrt{N / \rho}$, $\rho = 1.19$. Let the four equilibrium primitive-cell crystals $\alpha \in \{1, 2, 3, 4\}$ be `[4,2,1]`, `[1,1,1]`, `[0,5,9]`, `[1,0,0]` at $(P^*, \boldsymbol{\mu}^*)$ with energy densities $e_\alpha$, specific areas $a_\alpha = A_\alpha/n_\alpha$, equilibrium atomic fractions $f_\alpha^* > 0$, and $e_{\rm hull} = \sum_\alpha f_\alpha^* e_\alpha$. Then there exists a constant $C > 0$ independent of $m$ such that for all sufficiently large $m$,
$$e_{\rm gs}(N) \le e_{\rm hull} + C N^{-1/2}, \qquad \text{hence} \qquad \limsup_{N\to\infty} e_{\rm gs}(N) \le e_{\rm hull} = -3.07839852226757.$$

**Proof (explicit domain construction with zero cross-interaction).**
0. **Existence of the exact mathematical quadruple point.** Each of the four polished primitive-cell crystals is dynamically stable (`nk = 8, 16, 24`, nonzero eigenvalues strictly positive) and Born-stable (exact analytical Born-Huang enthalpy elastic tensor $C_{\rm rel} \succ 0$, hence positive bulk modulus $K_\alpha > 0$). By the implicit function theorem, each phase admits a smooth local equilibrium branch $e_\alpha(P), a_\alpha(P)$ near the $10^{-7}$-polished root, with $\partial(e_\alpha + P a_\alpha)/\partial P = a_\alpha$. The $4\times 4$ Jacobian of the equilibrium system $g_\alpha(P,\boldsymbol{\mu}) = e_\alpha(P) + P a_\alpha(P) - \boldsymbol{\mu}\cdot\mathbf{x}_\alpha = 0$ has rows $[a_\alpha, -x_{\alpha,1}, -x_{\alpha,2}, -x_{\alpha,3}]$ and is well-conditioned and nonsingular ($\det J = -0.007669$, $\mathrm{cond}(J) = 88.77$). Thus, by the implicit function theorem, an exact mathematical quadruple point $(P^*, \boldsymbol{\mu}^*)$ exists within $O(10^{-7})$ of our polished solution, with strictly positive fractions $f^*_\alpha > 0$ at $\rho = 1.19$.
1. **Exact integer stoichiometry with zero remainder atoms.** Let $q_1, q_2, q_3, q_4 \in \mathbb{Z}_{>0}$ be the number of complete primitive cells of `[4,2,1]`, `[1,1,1]`, `[0,5,9]`, `[1,0,0]`. Choose
   $$q_3 = \left\lfloor \frac{11 f_3^*}{14}\, m \right\rfloor, \qquad q_1 = 4 q_3, \qquad q_2 = 3m - 13 q_3, \qquad q_4 = 2m - 3 q_3.$$
   Direct addition verifies species counts: sp1 $= 4(4q_3) + (3m-13q_3) + (2m-3q_3) = 5m$, sp2 $= 2(4q_3) + (3m-13q_3) + 5q_3 = 3m$, sp3 $= (4q_3) + (3m-13q_3) + 9q_3 = 3m$. Since $11 f_3^*/14 \approx 0.136743$, all $q_\alpha > 0$ for all $m \ge 8$ (sharp, since $q_3 = 0$ at $m = 7$). Writing $\delta = \frac{11 f_3^*}{14} m - q_3 \in [0, 1)$ and using $f_1^* = 2 f_3^*$, the atomic-count deviations are $|q_1 n_1 - N f_1^*| = 28\delta < 28$, $|q_2 n_2 - N f_2^*| = 39\delta < 39$, $|q_3 n_3 - N f_3^*| = 14\delta < 14$, and $|q_4 n_4 - N f_4^*| = 3\delta < 3$, so $|q_\alpha n_\alpha - N f_\alpha^*| \le 39 = O(1)$ for every $\alpha$.
2. **Disjoint rectangular domains separated by vacuum corridors ($w = 2.5$).** Because $r_{\rm cut}^{\max} = 2.5 \sigma_{11} = 2.5$, any two atoms separated by Euclidean distance $\ge w = 2.5$ across periodic boundaries have strictly zero interaction energy. Partition $[0, L)^2$ into:
   - a bottom reservoir strip of width $L$ and height $h_{\rm res} = 2.5 k_{\rm res}$ ($k_{\rm res} \in \mathbb{Z}_{>0}$ constant, fixed in step 4), placing reservoir atoms only on the grid $(x_i, y_j) = (2.5 i,\; 2.5 j)$ with $i \in \{0, \dots, \lfloor L/2.5 \rfloor - 1\}$ and $j \in \{0, \dots, k_{\rm res} - 1\}$. Notice the periodic wrap-around gap in $x$ is $L - 2.5(\lfloor L/2.5 \rfloor - 1) \ge 2.5$, the gap above $y_{k_{\rm res}-1}$ to $y = h_{\rm res}$ is $2.5$, and placing a top corridor of height $w = 2.5$ at $y \in [L - 2.5, L)$ enforces periodic wrap-around gap $\ge 2.5$ to $y = 0$;
   - four axis-aligned rectangles $R_1, R_2, R_3, R_4$ arranged in a $2\times 2$ grid inside $[0, L) \times [h_{\rm res}, L - w)$, separated from one another and across periodic boundaries by one interior and one wrap-around vertical corridor of width $w = 2.5$ (so $X_L + X_R = L - 2w$) and one interior horizontal corridor of width $w = 2.5$ (so $Y_1 + Y_2 = L - h_{\rm res} - 2w$).
   Hence the exact usable crystal area is $A_{\rm dom} = (L - 2w)(L - h_{\rm res} - 2w) = L^2 - c_1 L + 2w(h_{\rm res} + 2w)$ with **$c_1 = 4w + h_{\rm res}$** independent of $L$.
3. **Uniform isotropic area compression.** Let $A_{\rm eq} = \sum_\alpha q_\alpha A_\alpha = N a + O(1) = L^2 + O(1)$, and set
   $$\lambda = \sqrt{\frac{A_{\rm dom}}{A_{\rm eq}}} = 1 - \frac{c_1}{2L} + O(L^{-2}).$$
   Choose $X_L / (L - 2w) = (q_1 A_1 + q_2 A_2)/A_{\rm eq}$ and $X_R = (L - 2w) - X_L$, and split each column's height $L - h_{\rm res} - 2w$ proportionally to $q_\alpha A_\alpha$ (within its column), giving each rectangle $R_\alpha$ exact area $\lambda^2 q_\alpha A_\alpha$ and $O(1)$ aspect ratio.
4. **Filling $R_\alpha$ and placing boundary-cut atoms.** Fill each $R_\alpha$ with the compressed Bravais lattice $\lambda H_\alpha$ of phase $\alpha$, keeping all atoms belonging to primitive cells completely contained in $R_\alpha$ (say $q_\alpha - b_\alpha$ complete cells). Because the union of these disjoint complete primitive cells lies inside $R_\alpha$ and each cell has area $\lambda^2 A_\alpha$, area packing yields $(q_\alpha - b_\alpha) \lambda^2 A_\alpha \le \mathrm{Area}(R_\alpha) = \lambda^2 q_\alpha A_\alpha$, so **$b_\alpha \ge 0$** strictly. Moreover, every point in $R_\alpha$ at distance greater than the primitive-cell diameter from $\partial R_\alpha$ lies in a completely contained cell, so $b_\alpha = O(\mathrm{Perim}(R_\alpha)) = O(L)$. Since $\sum_\alpha \mathrm{Perim}(R_\alpha) \le 2(X_L + X_R) + 4(L - h_{\rm res} - 2w) \le 6L$ (independent of $h_{\rm res}$), there is a constant $c_B > 0$ independent of $h_{\rm res}$ and $L$ such that the number of remaining atoms satisfies $B = \sum_\alpha n_\alpha b_\alpha \le c_B L$. Fix $k_{\rm res} = \lceil 2.5 c_B \rceil + 1$ (and $h_{\rm res} = 2.5 k_{\rm res} = O(1)$). For all $L \ge 2.5 k_{\rm res}$, the reservoir grid capacity is $k_{\rm res}\lfloor L/2.5 \rfloor \ge (2.5 c_B + 1)(L/2.5 - 1) = c_B L + (L/2.5 - k_{\rm res}) \ge c_B L \ge B$. Every atom in the reservoir has periodic distance $\ge 2.5$ to every other atom and contributes **identically zero** energy.
5. **Energy bound.** Every cross-domain and reservoir pair interaction vanishes identically. For each bulk atom in $R_\alpha$:
   - Missing interactions at the boundary of $R_\alpha$ (within range $2.5$ of $\partial R_\alpha$) plus the loss of bulk binding energy of the $B = O(L)$ isolated reservoir atoms contribute at most $+c_2 L$ total energy (since $V_{\alpha\beta}(r) \ge -\max \epsilon_{\alpha\beta} = -1.5$ is bounded below).
   - Every interior pair distance inside the four equilibrium crystals is separated from the cutoff $2.5\sigma_{\alpha\beta}$ by at least `0.012159` (Section 3.2, Phase `[0,5,9]`, pair `3-3`). Therefore, for all $L$ large enough that $(1 - \lambda) \cdot 2.4 < 0.012$, **no pair crosses the cutoff** during compression, and $e_\alpha(\lambda^2 a_\alpha)$ is $C^\infty$ around $\lambda = 1$ with $\partial e_\alpha / \partial a_\alpha = -P^*$. Taylor's theorem gives
     $$e_\alpha(\lambda^2 a_\alpha) = e_\alpha(a_\alpha) - P^*(\lambda^2 - 1) a_\alpha + O(L^{-2}) = e_\alpha(a_\alpha) + \frac{P^* c_1}{L} a_\alpha + O(L^{-2}).$$
     Summing over all $\sum q_\alpha n_\alpha = N$ atoms yields total elastic compression work $+P^* c_1 L + O(1) = O(L)$ (strictly positive since $P^* > 0$, still $O(N^{-1/2})$ per particle).
   - The $O(1)$ integer rounding $|q_\alpha n_\alpha - N f_\alpha^*| \le 39$ adds at most $O(1)$ total energy.
   Dividing total energy by $N = \rho L^2$ yields $E/N \le e_{\rm hull} + (c_2 + P^* c_1)/(\rho L) + O(N^{-1}) = e_{\rm hull} + O(N^{-1/2})$. $\square$

*(Remark: The same argument holds for variable-shape periodic boxes at fixed density $\rho=1.19$: since total box area $A=N/\rho$ is fixed, the $P^* c_1 L = O(L)$ corridor compression work remains, still $O(N^{-1/2})$ per particle. Replacing isolated reservoir atoms by healed coherent interfaces reduces the prefactor $C$ substantially, as verified numerically below.)*

## 6. Explicit Unbroken Periodic Coexistence Boxes (`N = 2420, 4840, 9680`)

To demonstrate explicit coexistence in **single periodic boxes at exact `5:3:3` and exact $\rho = 1.19$ without vacuum corridors**, we built orthogonal/nearly-orthogonal supercells of all four phases (`[0,5,9]`: exact fractional supercell $M=[[1,1],[0,2]]$ of 28 atoms matching single-cell $e/N$ to 14 digits; `[4,2,1]`: centered rectangular 14-atom cell; `[1,1,1]`: rectangular 6-atom cell; `[1,0,0]`: rectangular 2-atom cell), assembled `[420, 840, 810, 350] * k` atoms (`[30, 120, 270, 350] * k` primitive cells; fractions `[0.173554, 0.347107, 0.334711, 0.144628]`, max deviation `0.001345` from $f^*$) at fixed $L_y = 13.732585$ ($\le 2\%$ elastic mismatch) and exact $\rho = 1.1900000000$, and relaxed with `relax_big_clean.cpp` (`iters = 7999`).

| File | $k$ | $N$ | Composition | $L_x$ | $L_y$ | $\rho$ | $e/N$ (Py verify) | $P_{\rm int}$ | Py $\max|g|$ (C++ hdr) | $|E_{\rm Py} - E_{\rm C++}|$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `uc_N2420.out` | 1 | 2420 | `[1100, 660, 660]` | 148.086723 | 13.732585 | 1.1900000000 | **-3.0435990128** | 1.143373 | 0.117 (0.247) | 4.73e-11 |
| `uc_N4840.out` | 2 | 4840 | `[2200, 1320, 1320]` | 296.173447 | 13.732585 | 1.1900000000 | **-3.0558162116** | 1.024252 | 3.867 (3.867) | 4.37e-11 |
| `uc_N9680.out` | 4 | 9680 | `[4400, 2640, 2640]` | 592.346894 | 13.732585 | 1.1900000000 | **-3.0617105799** | 0.943709 | 3.844 (3.844) | 7.28e-11 |

Linear $1/k$ scaling fit: $e(k) = -3.067819 + 0.024190/k$. Here `max|g|` is the $L_\infty$ force-gradient norm $\max_{i,\mu} |g_{i\mu}|$ (the `k=1` C++ header prints `0.247` from the last pre-exit line-search trial, whereas independent Python evaluation on the saved coordinates gives `0.117`). The $+0.01058/N$ offset above exact $e_{\rm hull} = -3.078399$ reflects the fixed-$L_y$ elastic mismatch ($\le 2\%$) and unhealed interfaces (`iters = 7999`). Every configuration is a **strict variational upper bound** on $e_{\rm gs}(N)$ regardless of residual gradient magnitude; all three files (`uc_N2420.out`, `uc_N4840.out`, `uc_N9680.out`) are included in `submission/PC-001347/` and verified directly by `reproduce_verify.py`.

## 7. Phase Diagram, Why Ternary Non-Additivity Matters, and Rival Polymorphs

### 7.1 Convex Hull vs Density $\rho$ at `5:3:3` (Discrete EOS LP)

| $\rho$ | $a = 1/\rho$ | $e_{\rm void\text{-}free}$ | $P^*_{\rm vf}$ | $e_{\rm void\text{-}allow}$ | Vac frac | Pure+bin $e_{\rm vf}$ | Ternary gain |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 1.052632 | infeas. | — | -3.094669 | 0.1770 | infeas. | — |
| 1.00 | 1.000000 | -2.832214 | -3.8002 | -3.094669 | 0.1337 | -2.832214 | +0.000000 |
| 1.05 | 0.952381 | -2.966799 | -1.9997 | -3.094669 | 0.0904 | -2.966799 | +0.000000 |
| 1.10 | 0.909091 | -3.053365 | -1.9997 | -3.094669 | 0.0471 | -3.053365 | +0.000000 |
| 1.12 | 0.892857 | -3.079212 | -1.3362 | -3.094669 | 0.0298 | -3.079212 | +0.000000 |
| 1.14 | 0.877193 | -3.090039 | -0.5557 | -3.094669 | 0.0125 | -3.078720 | -0.011319 |
| 1.15 | 0.869565 | -3.094091 | -0.3006 | -3.094669 | 0.0038 | -3.065601 | -0.028491 |
| 1.16 | 0.862069 | -3.093730 | 0.4499 | -3.093730 | 0.0000 | -3.046407 | -0.047323 |
| 1.17 | 0.854701 | -3.088758 | 0.7212 | -3.088758 | 0.0000 | -3.026711 | -0.062047 |
| 1.18 | 0.847458 | -3.083534 | 0.7212 | -3.083534 | 0.0000 | -3.007310 | -0.076224 |
| 1.19 | 0.840336 | -3.078398 | 0.7212 | -3.078398 | -0.0000 | -2.988235 | -0.090163 |
| 1.20 | 0.833333 | -3.073348 | 0.7212 | -3.073348 | 0.0000 | -2.969478 | -0.103870 |
| 1.21 | 0.826446 | -3.068381 | 0.7212 | -3.068381 | 0.0000 | -2.951031 | -0.117350 |
| 1.22 | 0.819672 | -3.063496 | 0.7212 | -3.063496 | 0.0000 | -2.932887 | -0.130609 |
| 1.23 | 0.813008 | -3.058690 | 0.7212 | -3.058690 | 0.0000 | -2.914481 | -0.144209 |
| 1.24 | 0.806452 | -3.052103 | 1.3492 | -3.052103 | 0.0000 | -2.887655 | -0.164448 |
| 1.25 | 0.800000 | -3.041034 | 2.4879 | -3.041034 | 0.0000 | infeas. | — |

- **Low-density $P=0$ triple point ($\rho \le 1.151604$, polished $P=0$ endpoints):** `[4,2,1]` (`84/143 = 0.587413`) + `[1,0,0]` (`17/143 = 0.118881`) + `[0,5,9]` (`42/143 = 0.293706`) yields **$e = -3.0953847216$** ($\rho_{\rm solid} = 1.151604$; void coexistence below that). This shifts `-0.000716/N` below the earlier discrete-EOS LP value `-3.094669` shown in the table above (which used unpolished `[0,5,9]` at `-3.077604`). On the quadruple-point tie-simplex ($\rho \in [1.17, 1.23]$), $e_{\rm hull}$ varies linearly with $a = 1/\rho$ at constant $P^* \approx 0.7212$ as `[1,1,1]` grows from $8.6\%$ to $80.6\%$ (exact continuous $P^*$ from Section 3 gives `-3.0783985223` vs discrete-EOS LP `-3.0783981475` at $\rho=1.19$).
- **Why pure + binary crystals fail completely:** Restricting the discrete-EOS hull at `5:3:3`, $\rho = 1.19$ to pure and binary phases yields only $e_{\rm pb} = -2.9882351468$ (`[2,2,0], [0,3,6], [1,0,0], [2,0,2]`, $P^* = 2.6785$ — discrete EOS points bracketed at $P=1.0, 3.0$). That is **$+0.036/N$ to $+0.042/N$ WORSE than the amorphous ground states in arXiv:2507.03590!** Adding the ternary crystals `[4,2,1]` and `[1,1,1]` lowers the hull by **$-0.090163/N$**.
- **Pressure stabilization of `[1,1,1]`:** At $P=0$, pure+binary coexistence (`[2,2,0] 0.2963 + [1,0,0] 0.1852 + [0,5,9] 0.5185`) gives $e = -3.1654703531$ ($\rho = 1.181888$), beating `[1,1,1]` ($e = -3.1364369936$, $\rho = 1.313388$) by $-0.029033/N$ (and at `5:3:3`, $P=0$, pure+binary gives $e = -3.0846584901$, $\rho = 1.124465$). At $P^* = 0.721193$, however, `[1,1,1]`'s $12\%$ higher density stabilizes it: $h([1,1,1]) = -2.5896100349$ vs pure+binary $h = -2.5582509765$ (margin $-0.031359/N$).
- **Ternary `[4,2,1]` stability:** At $P=0$, `[4,2,1]` ($e = -3.1788231258$, $\rho = 1.169146$) beats pure+binary at the same composition (`-3.1605629935`) by $-0.018260/N$, and beats pure-binary `[5,2,0]` ($e = -3.1750909832$, $\rho = 1.102506$) by $-0.003732/N$ despite $\epsilon_{11}=1.0 > \epsilon_{13}=0.75$ — stabilized by the non-additive `1-3` ($\sigma_{13}=0.90$) hub fitting 4 species-1 neighbors at `0.9896` and 2 species-2 neighbors at `0.9017`. At $P=0.7$, `[5,2,0]` enthalpy is `-2.543338` vs `[4,2,1]` `-2.565040` at $P^*$.

### 7.2 Key Rival Polymorphs Evaluated at $(P^*, \boldsymbol{\mu}^*)$

| Composition | $n$ | $e/N$ ($P=0$) | $\rho$ ($P=0$) | $e/N$ ($P^*$) | $\rho$ ($P^*$) | Reduced cost $\Delta\omega$ |
|---|---:|---:|---:|---:|---:|---:|
| `[4, 2, 1]` | 7 | -3.17882313 | 1.169146 | -3.17587345 | 1.180672 | -0.000000 |
| `[1, 1, 1]` | 3 | -3.13643699 | 1.313388 | -3.13422874 | 1.324217 | +0.000000 |
| `[0, 5, 9]` | 14 | -3.08004252 | 1.238808 | -3.07745987 | 1.250107 | +0.000000 |
| `[1, 0, 0]` | 1 | -2.72100511 | 0.922723 | -2.71599034 | 0.935048 | +0.000000 |
| `[0, 4, 10]` | 14 | -2.89586511 | 1.187302 | -2.89287478 | 1.199359 | +0.003240 |
| `[0, 3, 6]` | 9 | -3.00960237 | 1.217680 | -3.00658938 | 1.230483 | +0.011486 |
| `[2, 2, 0]` | 4 | -3.59275984 | 1.306150 | -3.59073514 | 1.315949 | +0.105832 |
| `[0, 2, 2]` | 4 | -3.32400998 | 1.324462 | -3.32175927 | 1.335701 | +0.130242 |
| `[0, 0, 1]` | 1 | -2.04075383 | 1.044277 | -2.04075383 | 1.044277 | +0.121639 |
| `[0, 1, 0]` | 1 | -1.36050255 | 1.191533 | -1.36050255 | 1.191533 | +3.597114 |
| `[5, 3, 3]` | 11 | -3.00466513 | 1.200791 | -3.00169643 | 1.213034 | +0.065194 |
| `[10, 6, 6]` | 22 | -3.03579322 | 1.176802 | -3.03252884 | 1.189809 | +0.045967 |
| `[0, 6, 12]` | 18 | -3.01153009 | 1.217329 | -3.00860256 | 1.229756 | +0.009819 |
| `[8, 4, 2]` | 14 | -3.17882313 | 1.169146 | -3.17587344 | 1.180672 | +0.000000 |
| `[5, 4, 1]` | 10 | -3.17577733 | 1.218336 | -3.17250669 | 1.232219 | +0.273242 |
| `[6, 5, 3]` | 14 | -3.24381768 | 1.240163 | -3.24135563 | 1.250944 | +0.038399 |

Other notable candidates tested: ternary coloring `[1,5,8]` (`n=14`, best $\Delta\omega = +0.015462$, $e=-3.092280$, $\rho=1.257734$ at $P=0.7200$); `p4g` square coloring `[8,4,2]` ($e=-3.172773$ at $P=0$, losing to `cmm`-like `[4,2,1]` at $-3.178823$); Archimedean/pentagonal tilings (99 relaxations across snub-square, elongated triangular, kagome, double-kagome, Cairo pentagonal, and `3.4.6.4`; best reduced cost `+0.063843` from `SEED_3464_sq` `[2, 3, 4]`).

## 8. Search Coverage and Semigrand-Canonical Dual Certificate (Round 3)

Total database evaluated: **`5699` valid negative-energy records across `291` unique reduced stoichiometries** (4,819 excluding pilot runs, 4,632 before Round 3 pricing). Search stages:
1. **Pilot & Stage 1 (`ka2d_search.cpp`):** all-periodic-image variable-cell L-BFGS + Gauss-Lagrange reduction + basin-hopping from random oblique, square, triangular, checkerboard, striped, and $\sqrt{3}\times\sqrt{3}$ seeds: pure $n=1\text{--}4$, all primitive binary up to $n=10$ + supercells to $n=12$, all primitive ternary up to $n=9$ + `[2,2,2],[3,3,3],[4,2,2],[2,4,2],[2,2,4],[4,4,4]` + `5:3:3` (`N=11,22,33,44`). Discovered `[0,3,6]` (`n=9`) and `[4,2,1]` (`n=7`).
2. **Archimedean / pentagonal seeds (`archimedean_seeds.py`, 99 runs):** none improved the hull.
3. **Column-generation pricing Round 1 (`ka2d_pricing.cpp`, $N=5\text{--}14$ at $P=0.6525$):** discovered square `p4g` 14-atom `[0,4,10]` (`e=-2.893399`, $\omega=-0.008757$ relative to the pre-`[0,5,9]` hull). Exhaustive colorings of `[4,2,1]` (32), `[0,2,6]` (64), and sampled `p4g` `[0,4,10]` (22).
4. **Pricing Round 2 ($N=15\text{--}18$, $19\text{--}22$):** no negative reduced cost.
5. **Stage 2 (49 targeted jobs):** binary `(2,3)` $N=11\text{--}20$ ($x_2 \in [0.22, 0.37]$), binary `(1,2)` $N=11\text{--}18$, deeper `5:3:3` ($N=11,22,33,44$), supercells `[8,4,2],[12,6,3],[6,6,6]`. **Discovered both `[0,5,9]` (`n=14`) and `N=22 [10,6,6]`.** Coloring checks on `[0,5,9]`, `[0,6,11]`, `[0,6,12]` (32 runs) confirmed none beat the hull.
6. **Pricing Round 3 (`out_gc_r3.jsonl`, 187 runs, $N=6\text{--}16$, 30 starts $\times$ 240 basin-hopping steps at exact $(P^*, \boldsymbol{\mu}^*)$):** **zero negative reduced costs** beyond floating-point noise:

| $N_{\rm cell}$ | Best reduced cost $\Delta\omega$ | Composition | $e/N$ | $a/N$ | $P_{\rm int}$ |
|---:|---:|---|---:|---:|---:|
| 6 | `+5.773e-15` | `[6, 0, 0]` | -2.715990 | 1.069464 | 0.721193 |
| 7 | `-4.441e-15` | `[4, 2, 1]` | -3.175873 | 0.846975 | 0.721193 |
| 8 | `+1.778e-01` | `[2, 3, 3]` | -3.040779 | 0.760368 | 1.116917 |
| 9 | `+1.149e-02` | `[0, 3, 6]` | -3.006589 | 0.812688 | 0.721167 |
| 10 | `+2.426e-01` | `[4, 1, 5]` | -2.329990 | 0.864609 | 1.054148 |
| 11 | `+2.246e-01` | `[7, 1, 3]` | -2.485690 | 0.936914 | 0.630615 |
| 12 | `+3.154e-12` | `[4, 4, 4]` | -3.134229 | 0.755163 | 0.721194 |
| 13 | `+2.629e-01` | `[6, 2, 5]` | -2.521050 | 0.902325 | 0.405322 |
| 14 | `+3.987e-09` | `[8, 4, 2]` | -3.175873 | 0.846975 | 0.721194 |
| 15 | `+2.308e-01` | `[2, 3, 10]` | -2.503857 | 0.864882 | 0.695949 |
| 16 | `+2.322e-01` | `[7, 3, 6]` | -2.618601 | 0.876334 | 0.850527 |

Global minimum reduced cost across all 4,819 post-pilot records (including Round 3) against the exact quadruple-point hyperplane: **`-4.441e-15`** (0 violations $> 10^{-6}$).

## 9. Weakest Steps, Limitations, and Open Questions

1. **Upper bound, not proven global lower bound:** While $\limsup_{N\to\infty} e_{\rm gs}(N) \le -3.07839852226757$ is rigorously established (contingent only on exact pair-potential evaluation), ruling out even lower-energy crystals with $N_{\rm cell} > 16$ (beyond targeted binary `(2,3)` $N\le 20$ and `5:3:3` $N\le 44$) or aperiodic quasicrystals remains open. In particular, Round 3 pricing is heuristic (30 starts $\times$ 240 BH steps per $N$), not a branch-and-bound proof of global optimality even for $N \le 16$.
2. **Plot digitization of arXiv:2507.03590 reference energies:** `zenodo.org/records/21774618` returned HTTP 403 (anti-bot challenge) and was not accessed or bypassed. Thus `N=44, 66, 77` absolute ground-state energies are digitized from PDF plots (uncertainty $\sim 10^{-3}/N$). The 4-phase hull margin (`-0.048/N` to `-0.054/N`) exceeds this by $\sim 50\times$. For `N=22`, the margin over the `N=66` outlier plot (`-0.00175/N`) is smaller, though `N=22` also beats the text-exact `N=66` 4th excited state (`-199.935/66 = -3.029318`) by `-0.003113/N`, and beats `N=44, 77` by `-0.0079/N` and `-0.0076/N`.
3. **Potential cutoff precision:** `C0, C2, C4` leave a residual discontinuity of $V/(4\epsilon) \approx -3.34\times 10^{-10}$ at $x=2.5$ (exact problem statement constants used verbatim). All 4 equilibrium phases keep every pair $\ge 0.012159$ away from $2.5\sigma_{\alpha\beta}$.
4. **Unbroken finite-$N$ slabs:** `uc_N2420.out`, `uc_N4840.out`, and `uc_N9680.out` stopped at `iters = 7999` with nonzero residual force gradients (`max|g| = 0.117, 3.87, 3.84`) and fixed-$L_y$ mismatch ($\le 2\%$). They are valid strict variational upper bounds on $e_{\rm gs}(N)$, not fully relaxed local minima.
5. **Discrete EOS pure+binary hull & `N=22` onset:** The pure+binary comparison at $\rho=1.19$ (`-2.988235`) and the density table in Section 7.1 use our discrete EOS LP grid (bracketing $P^*$), rather than continuous `brentq` polishing. Also, we did not determine the exact smallest $N = 11m$ where a crystal beats the amorphous ground state (`N=11` best crystal found is `-3.00245/N` at $\rho=1.19$; `N=22` already wins).
6. **Not checked:** Finite-temperature phase transitions (e.g., whether the thermodynamic crystal melting temperature $T_m$ lies above the kinetic glass/Kauzmann regime of arXiv:2507.03590) and nucleation barriers.

## 10. Literature Search Log and Opened Sources

```text
Exact web search queries executed during triage of PC-001347 (2026-12-25):

1. `"2507.03590" Kob-Andersen ternary 2D`
2. `"Kob-Andersen" "5:3:3" OR "ternary" 2D crystal ground state 2025 2026`
3. `"2D ternary Kob-Andersen" OR "ternary Kob-Andersen" ground state energy crystal arxiv 2025 2026`
4. `"KA2D" OR "2507.03590" zenodo OR github OR dataset OR "ground state"`
5. `"Kob-Andersen" "0.94" "0.8" "0.75" "1.5" "1.19" crystal OR ground state OR polymorph OR coexistence`
6. `"ternary" "Kob-Andersen" "crystal" OR "crystallization" "5:3:3" OR "Jung" "Berthier" OR "Gutiérrez" OR "Ingebrigtsen"`
7. `"Numerical investigation of the equilibrium Kauzmann transition" OR "2612355123" OR "Jung" "Ozawa" "Biroli" "Berthier" 2026`
8. `"ternary Kob-Andersen" OR "KA2D" crystal ground state "1.19" OR "5:3:3" github OR arxiv`
9. `"The special case of 66 particles" OR "66 particles" "Kauzmann" "Jung" "Berthier"`
10. `"2507.03590" "crystal" OR "crystalline" OR "periodic" OR "unit cell" OR "ground state"`
11. `"Jung" "Biroli" "Berthier" "238202" "KA2D" OR "035053" "ground state" OR "crystal" OR "energy"`
12. `"2D" "Kob-Andersen" "crystal" "phase coexistence" OR "ground state" "65:35" OR "80:20" OR "ternary"`
13. `"citing" OR "cites" "2507.03590" OR "e2612355123" OR "Jung" "Ozawa" "Biroli" "Berthier"`
14. `"KA2D" "crystal" OR "crystallize" OR "crystallization" OR "polymorph" OR "unit cell"`
15. `"Kob-Andersen" crystallization "Ingebrigtsen" OR "Pedersen" OR "Schrøder" OR "Dyre" OR "Sastry" OR "Wales" 2024 2025 2026`
16. `"arXiv:26" "Kob-Andersen" "ternary" OR "KA2D" OR "Kauzmann"`
17. `"0.04049023795" OR "0.00970155098" OR "0.00062012616" Lennard-Jones`
18. `"Fomin" "Chtchelkatchev" "Kob-Andersen" "convex hull" 2024 OR 2025 OR 2026`
19. `"arXiv:26" "crystal" "Kob-Andersen" OR "binary Lennard-Jones" "ground state" 2025 2026`

Sources opened and read directly:
- arXiv:2507.03590 v1 and v2 HTML + PDF (G. Jung, M. Ozawa, G. Biroli, L. Berthier, Proc. Natl. Acad. Sci. USA 123, e2612355123, 2026) — full text, Methods I-VIII, Figs. 1, 4, S2, S3, S6.
- arXiv:2409.00710 abstract (Yu. D. Fomin, N. M. Chtchelkatchev, 3D binary Kob-Andersen genetic-algorithm convex hull; only abstract opened).

Access restrictions respected (not bypassed):
- https://zenodo.org/records/21774618 (linked from arXiv:2507.03590v2) returned HTTP 403 anti-bot challenge; not accessed.
```

No published 2D ternary `5:3:3` Kob–Andersen crystal ground state or coexistence convex hull was found through late 2026 (prior work opened: arXiv:2507.03590 v1/v2 full text; arXiv:2409.00710 abstract only, which studies 3D binary KA convex hull).

## 11. Self-Contained Verification and Reproducibility

All verification files live in `submission/PC-001347/` (no `.tmp/` dependencies):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001347/reproduce_verify.py
```

Contents: `reproduce_verify.py` (independent end-to-end check), `verify_ka2d.py` (brute-force all-image evaluator), `phonon_check.py` (exact Hermitian $D(\mathbf{q})$ + analytical-stress Born elastic tensor), `exact_polish.py`, `analyze_hull.py`, `ka2d_search.cpp`, `ka2d_pricing.cpp`, `ka2d_amorphous.cpp`, `relax_big_clean.cpp`, `exact_quadruple_point.json`, `final_extras.json`, `unbroken_coex_scaling.json`, `uc_N2420.out`, `uc_N4840.out`, `uc_N9680.out`, `searches.txt`, and this `solution.md`.
