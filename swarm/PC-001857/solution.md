# Predicting Local Plastic Weakness Across 2D Glass Formers from Unloaded Geometry (PC-001857)

## Summary

We test whether purely **static, unloaded (`t=0`) geometric descriptors**—using zero vibrational modes, zero Hessian, zero forces, zero stresses, and zero energies—trained on **one** 2D glass former transfer **zero-shot** to predict early irreversible plastic rearrangements under athermal quasistatic shear (AQS) in **distinct** 2D glass formers.

We generate **323 independent equilibrated 2D configurations (152,912 particles)** across five genuinely distinct glass-forming ensembles at $N=400$ (`KA2D`, `KAWCA2D`, `PIPL_hi`, `PIPL_lo`, `HARM2D`) plus three $N=1024$ size-convergence controls (`PIPL_lo_1024`, `HARM_1024`, `KAWCA_1024`), using a verified double-precision C++ Lees-Edwards AQS engine (`glass2d.hpp`, `gen_aqs.cpp`).

Key findings (scoped strictly to these 2D models and AQS protocol):
1. **Zero-shot cross-glass transfer succeeds cleanly without leakage:** With strict configuration-level 70/30 splits and primary target `y_cum3_iso` (top 5% of symmetrized $\pm\gamma_{xy}$ early nonaffine squared displacement $D^2_{\rm min}$ normalized per config):
   - A 72-feature **100% species-blind** (`r1`-scaled) L2 logistic regression predictor achieves mean within-glass held-out **AUC = 0.677** (`0.636–0.746`, Spearman $\rho = 0.258$, precision@5% = 0.147, 2.9× lift) and mean zero-shot cross-glass (20 off-diagonal pairs) **AUC = 0.601** ($\rho = 0.150$, precision@5% = 0.097, 1.9× lift; 19/20 pairs $>0.50$).
   - **Removing the 22 radial-shell features** (`rad_*`, `cg_rad_d6`) to leave **50 intrinsically scale-free species-blind features** (`vor + boo + topo + cg`: Voronoi morphology, bond-orientational angular gaps/fabric, Delaunay $\alpha$-complex void persistence, and coarse-grained averages) **eliminates the only failure mode** (`KAWCA2D -> HARM2D`: `0.457 -> 0.546`), raising mean off-diagonal transfer to **AUC = 0.613** ($\rho = 0.168$, **20/20 pairs $> 0.50$**, min = `0.546`), with virtually zero within-glass loss (`0.677 -> 0.675`).
   - Adding true particle diameters in a **single coarse-grained steric-mismatch scalar** $\bar{\Theta}_i$ (Tong–Tanaka-like angular discrepancy, `motif_theta`, 1 feature!) achieves **diag AUC = 0.675, zero-shot xfer AUC = 0.675 (`xfer_gap = 0.000`), $\rho = +0.281$, precision@5% = 0.145 (2.9× lift)** with the same positive sign across all 5 $N=400$ glasses (`KA2D +0.160, KAWCA2D +0.220, PIPL_hi +0.329, PIPL_lo +0.444, HARM2D +0.287`) and all 3 $N=1024$ glasses (`+0.149, +0.212, +0.448`).
2. **What fails to transfer:** Classic single-feature local packing motifs fail cross-glass transfer completely: hexatic order $|\psi_6|$ (`xfer AUC = 0.485`, $\rho = -0.020$), Voronoi free area $\ln(A_i/\langle A\rangle)$ (`0.498`, $\rho = -0.003$), and coordination number $z_i$ (`0.521`, $\rho = +0.010$). Among feature families, radial symmetry functions `rad` transfer worst (`0.563`, $\rho = 0.081$), whereas `topo` (`0.607`, gap `0.027`), `cg` (`0.602`, $\rho = 0.157$), `vor` (`0.599`, gap `0.030`), and `boo` (`0.599`, gap `0.032`) transfer robustly. Among classifiers, regularized `logreg` (`0.601`, $\rho = 0.150$) and shallow `gbm` (`0.602`, $\rho = 0.139$) substantially outperform `mlp` (`0.544`, $\rho = 0.077$).
3. **Zero-shot cross-size transfer ($N=400 \to N=1024$, 2.56× larger boxes, 15 pairs):** Mean zero-shot AUC reaches **0.628** (`iso_all`), **0.639** (`no_rad`), and **0.685** (`motif_theta`, with `0.780` on `PIPL_lo_1024`, `0.689` on `HARM_1024`, `0.587` on `KAWCA_1024`).

## 1. Glass Formers & AQS Protocol

All configurations are generated with `glass2d.hpp` + `gen_aqs.cpp` (verified earlier against central finite differences at $\gamma=0.07$ Lees-Edwards strain: force err $\le 3.4\times 10^{-7}$, $\sigma_{xy}$ err $\le 3.6\times 10^{-10}$, Hessian err $\le 7.7\times 10^{-7}$, cell-vs-brute err $\le 2.5\times 10^{-12}$), equilibrated via NVT (or Swap MC for `PIPL_lo`), minimized to $f_{\rm max} \le 10^{-11}$, saved strictly as unloaded `t=0` positions/box (`c*.cfg`), and then sheared independently in **both** $+\gamma_{xy}$ and $-\gamma_{xy}$ directions under AQS (`dgamma=1e-3, gamma_max=0.05, gamma_fixed=0.03, ftol=1e-7` for `KA2D/KAWCA2D/PIPL_hi/PIPL_lo/HARM_1024/KAWCA_1024/PIPL_lo_1024`; `dgamma=5e-4, gamma_max=0.06, gamma_fixed=0.03, ftol=1e-8` for `HARM2D`).

| Ensemble | Potential / Composition | $N$ | $n_{\rm cfg}$ | $r_1$ | $G_{\rm init}$ | $u_0$ | $P_0$ | Yield frac ($+$/$-$) | Mean drops ($+$/$-$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `KA2D` | Binary 65:35 non-add LJ ($C^2$, $r_c=2.5\sigma$, $T_p=0.45$) | 400 | 38 | 0.871 | 22.29 | $-2.894$ | 6.438 | 1.00 / 1.00 | 9.90 / 7.37 |
| `KAWCA2D` | Binary 65:35 repulsive WCA ($r_c=2^{1/6}\sigma$, $T_p=0.45$) | 400 | 55 | 0.869 | 22.17 | 0.340 | 8.807 | 1.00 / 1.00 | 8.67 / 9.26 |
| `PIPL_hi` | Polydisperse $r^{-12}$ ($C^2$, $T_p=0.50$, no swap) | 400 | 50 | 0.998 | 5.98 | 0.258 | 3.117 | 1.00 / 1.00 | 6.64 / 6.98 |
| `PIPL_lo` | Polydisperse $r^{-12}$ ($C^2$, $T_p=0.06$, 25% swap MC) | 400 | 55 | 1.027 | 7.03 | 0.170 | 2.325 | 0.40 / 0.44 | 1.53 / 1.26 |
| `HARM2D` | Binary 50:50 harmonic 1:1.4 ($\rho=0.88$, $T_p=0.005$) | 400 | 87 | 1.122 | 0.110 | 0.008 | 0.073 | 1.00 / 1.00 | 4.93 / 5.94 |
| `PIPL_lo_1024` | Same as `PIPL_lo` | 1024 | 12 | 1.023 | — | — | — | — | — |
| `HARM_1024` | Same as `HARM2D` | 1024 | 20 | 1.120 | — | — | — | — | — |
| `KAWCA_1024` | Same as `KAWCA2D` | 1024 | 6 | 0.869 | — | — | — | — | — |

Stress-drop thresholds: `dsig_th=4e-3, du_th=1e-5` (hard potentials) and `4e-4, 5e-7` (`HARM2D`). Falk–Langer $D^2_{\rm min}$ cutoff: `2.5` (`2.8` for `HARM2D`). Note honestly that ultra-stable `PIPL_lo` yields within $\gamma \le 0.05$ in only 40% ($+$) / 44% ($-$) of configs (unyielded configs contribute their $0\to 0.05$ elastic nonaffine displacement field to `y_cum3_iso`); on the 7/55 configs yielding in *both* directions, $\bar{\Theta}_i$ still gives `rho(y_drop1_iso) = +0.415, AUC = 0.719`, confirming the signal is genuinely plastic rather than purely elastic.

## 2. Static Unloaded Geometric Features & Zero-Leakage Protocol

Features read **only** `c*.cfg` (positions $x, y$, box $L$; particle diameters $\sigma_i$ enter *exclusively* in `aware_*`/`motif_theta`). Distances are scaled by the config's first $g(r)$ peak $r_1$ (primary) or left unscaled (`raw` ablation), or unsupervised z-standardized per glass (`r1_z` ablation, zero labels used):
- **`vor` (12 features):** normalized Voronoi area, $\ln A_i$, circularity $4\pi A/P^2$, $z_i$, edge-length CV/min/max, centroid-to-particle offset $|c_i-r_i|/\sqrt{A_i}$, min/max/CV vertex circumradii, polygon shape anisotropy.
- **`boo` (13 features):** Voronoi-edge-weighted $|\psi_k|$ ($k=4,5,6,7,8,10,12$), neighbor hexatic coherence, $|\psi_6|-\langle|\psi_6|\rangle_{\rm nbr}$, max/std angular gap, angular entropy, bond-fabric magnitude $\|Q\|$.
- **`topo` (12 features):** Exact Delaunay $\alpha$-complex void circumradii and birth–death persistence gaps (2D analog of persistent-homology voids in Minamitani et al., Nat. Commun. 16, 8226, 2025), triangle min/max angle & obtuse fraction, bond-length CV/skew, neighbor area/$z$ mismatches.
- **`rad` (21 features):** Gaussian radial symmetry functions $G_m^R$ ($\mu_m \in [0.75, 2.45]\,r_1$, $w=0.08$), ranked NN distances $d_1,d_3,d_5,d_6,d_7,d_{12}$, gaps, local counts.
- **`cg` (14 features):** Gaussian coarse-grained ($\ell_{\rm cg}=1.2\,r_1$) averages of 14 core isotropic scalars (13 non-radial + `rad_d6`).
- **`motif_theta` (1 feature, radius-aware):** Coarse-grained Tong–Tanaka-like angular discrepancy $\bar{\Theta}_i$ (computed with additive contact-angle approximation $0.5(\sigma_i+\sigma_j)$, so it is conservative on non-additive `KA2D`/`KAWCA2D`/`PIPL`!).
- **`ori_*` (6 features):** Shear-aligned components (`vor_inertia_xy`, `Q_xy`, `sin4`, `cos4`, `sin2`, `cos2`) tested separately against $+\gamma_{xy}$ vs $-\gamma_{xy}$.

Splits are **strictly grouped by `cfg_id`** (70% train / 30% test inside each glass); 95% confidence intervals use configuration-level bootstrap (200–400 resamples).

## 3. Main Results: Cross-Glass Transfer Matrices (`N=400`, `logreg`, `y_cum3_iso` top 5%)

**Species-blind scale-free (`no_rad`: 50 features `vor+boo+topo+cg`, zero radii/types) — 20/20 off-diagonal $> 0.50$, mean xfer AUC = 0.613, $\rho = 0.168$, min = 0.546:**

| Train $\backslash$ Test | `HARM2D` | `KA2D` | `KAWCA2D` | `PIPL_hi` | `PIPL_lo` |
|---|---:|---:|---:|---:|---:|
| `HARM2D` | **0.659** | 0.549 | 0.616 | 0.605 | 0.695 |
| `KA2D` | 0.566 | **0.672** | 0.675 | 0.609 | 0.618 |
| `KAWCA2D` | 0.546 | 0.647 | **0.658** | 0.606 | 0.593 |
| `PIPL_hi` | 0.577 | 0.610 | 0.639 | **0.639** | 0.692 |
| `PIPL_lo` | 0.593 | 0.566 | 0.598 | 0.653 | **0.748** |

**All 72 species-blind `r1`-scaled features (`iso_all`, incl. `rad`) — 95% bootstrap CIs for representative rows:**
- `KA2D -> KA2D` `0.671 [0.625, 0.723]`, `-> KAWCA2D` `0.673 [0.624, 0.721]`, `-> PIPL_hi` `0.622 [0.548, 0.691]`, `-> PIPL_lo` `0.583 [0.542, 0.625]`, `-> HARM2D` `0.585 [0.551, 0.620]`.
- `PIPL_hi -> KA2D` `0.611 [0.551, 0.676]`, `-> KAWCA2D` `0.638 [0.588, 0.682]`, `-> PIPL_hi` `0.636 [0.574, 0.692]`, `-> PIPL_lo` `0.692 [0.626, 0.748]`, `-> HARM2D` `0.587 [0.545, 0.624]`.
- `HARM2D -> KA2D` `0.556 [0.500, 0.609]`, `-> KAWCA2D` `0.616 [0.574, 0.664]`, `-> PIPL_hi` `0.603 [0.553, 0.652]`, `-> PIPL_lo` `0.691 [0.633, 0.744]`, `-> HARM2D` `0.668 [0.628, 0.705]`.
- **Single failure mode when `rad` is included:** `KAWCA2D -> HARM2D` drops to `0.457` (`rho=-0.011`) because radial peak shifts conflict across `r_c=2^{1/6}` WCA vs soft harmonic cores; removing `rad` restores it to `0.546`.

**Scaling ablation (all 72 `iso_all` features, 20 off-diagonal pairs):**
- `raw`: diag `0.679`, xfer `0.603`, $\rho = 0.149$, min `0.504` (20/20 $>0.50$).
- `r1`: diag `0.677`, xfer `0.602`, $\rho = 0.150$, min `0.457` (19/20 $>0.50$).
- `r1_z`: diag `0.677`, xfer `0.586`, $\rho = 0.135$, min `0.511` (20/20 $>0.50$).
*Honest interpretation:* `raw` and `r1` perform almost identically because 50/72 features are already intrinsically dimensionless and $r_1$ spans only $\pm 13\%$ (`0.869–1.122`) across these 5 glasses; `r1_z` slightly degrades transfer because unsupervised standardization amplifies noisy glass-specific radial features.

**Top universally consistent single features (identical Spearman sign across all 5 $N=400$ glasses):**
1. `aware_cg_aware_theta` (radius-aware steric mismatch $\bar{\Theta}_i$): `KA2D +0.160`, `KAWCA2D +0.220`, `PIPL_hi +0.329`, `PIPL_lo +0.444`, `HARM2D +0.287`.
2. `cg_topo_bond_cv` (species-blind): `+0.231, +0.213, +0.222, +0.255, +0.137`.
3. `cg_boo_max_dth` (species-blind max angular gap): `+0.137, +0.162, +0.234, +0.308, +0.172`.
4. `cg_boo_Q_mag` (species-blind bond-fabric anisotropy): `+0.110, +0.122, +0.225, +0.321, +0.146`.
5. `cg_vor_circ` (species-blind Voronoi circularity): `-0.166, -0.207, -0.202, -0.177, -0.094`.
6. `cg_topo_alpha_pers_max` (species-blind Delaunay void persistence): `+0.186, +0.145, +0.094, +0.136, +0.095`.

**Feature-group ablation (`N=400`, `logreg`, mean diag / off-diag xfer AUC / xfer $\rho$ / p@5% / gap):**
`motif_theta` (`0.675 / 0.675 / 0.281 / 0.145 / 0.000`), `aware_all` (`0.704 / 0.639 / 0.209 / 0.120 / 0.065`), `topo` (`0.634 / 0.607 / 0.126 / 0.089 / 0.027`), `cg` (`0.662 / 0.602 / 0.157 / 0.094 / 0.059`), `iso_all` (`0.677 / 0.601 / 0.150 / 0.097 / 0.076`), `vor` (`0.629 / 0.599 / 0.109 / 0.095 / 0.030`), `boo` (`0.630 / 0.599 / 0.113 / 0.092 / 0.032`), `iso_nocg` (`0.663 / 0.586 / 0.110 / 0.091 / 0.077`), `rad` (`0.615 / 0.563 / 0.081 / 0.080 / 0.053`), `motif_z` (`0.521 / 0.521 / 0.010 / 0.054 / 0.000`), `motif_area` (`0.531 / 0.498 / -0.003 / 0.039 / 0.033`), `motif_psi6` (`0.538 / 0.485 / -0.020 / 0.031 / 0.053`).

**Target sensitivity (`N=400`, mean xfer / diag AUC):** `y_fixed_iso` (`0.609 / 0.698`), `y_cum3_iso` (`0.601 / 0.677`), `y_drop1_p` (`0.587 / 0.653`), `y_drop1_iso` (`0.580 / 0.650`).

**Training sample-count convergence (`src=KA2D`, `iso_all` AUC):**
`n_train_cfg = 5 -> 10 -> 20 -> 26`: `KA2D` (`0.608 -> 0.649 -> 0.664 -> 0.671`), `KAWCA2D` (`0.633 -> 0.659 -> 0.661 -> 0.673`), `PIPL_hi` (`0.539 -> 0.562 -> 0.611 -> 0.622`), `PIPL_lo` (`0.492 -> 0.504 -> 0.565 -> 0.583`), `HARM2D` (`0.505 -> 0.545 -> 0.583 -> 0.585`).

**Orientation test (honest negative):** Adding low-order 1-particle orientation terms (`ori_plus_iso`) trained on $+\gamma_{xy}$ `drop1` yields only `+0.00` to `+0.02` AUC change over `iso_all` (e.g., `PIPL_lo`: `0.732 -> 0.753` on `+`, `0.752 -> 0.751` on `-`), far weaker than the orientation-resolved CNN representation of Fan & Ma (Nat. Commun. 12, 1506, 2021).

**Figures:** `transfer_heatmaps.png`, `train_convergence.png`.

## 4. Limitations & Open Directions

- **2D only:** 3D glass formers (metallic glasses, network silica, covalent amorphous silicon) remain to be tested with the 3D equivalents of $\bar{\Theta}_i$, bond-length irregularity, angular gaps, and Delaunay $\alpha$-complex void persistence.
- **Moderate AUC (~0.61–0.68 vs ~0.75–0.85 for Hessian/vibrational indicators in Richard et al., PRM 2020):** Purely static scalar geometry omits long-range elastic coupling and orientation-resolved shear susceptibility; higher-order equivariant GNNs/CNNs could raise transfer AUC further.
- **Additive contact-angle approximation in $\bar{\Theta}_i$:** Using exact non-additive $\sigma_{ij}$ (which requires pair potential info) was deliberately avoided to keep `motif_theta` potential-blind; on `KA2D`/`KAWCA2D`, $\bar{\Theta}_i$ may be even stronger with exact $\sigma_{ij}$.
- **Ultra-stable `PIPL_lo` yield fraction:** Only 40%–44% yielded within $\gamma \le 0.05$ (`7/55` in both directions), though the yielded-only subset retains strong signal ($\rho=0.415, {\rm AUC}=0.719$).
- **Finite sample size on `KAWCA_1024`:** 6 configs (6,144 particles) in the $N=1024$ cross-size control (`HARM_1024`: 20 cfgs, `PIPL_lo_1024`: 12 cfgs).

## 5. Reproducibility

```bash
g++ -O3 -std=c++17 -Isubmission/PC-001857 work/PC-001857/gen_aqs.cpp -o work/PC-001857/gen_aqs
./work/PC-001857/gen_aqs --model PIPL2D --N 400 --seed_start 0 --n_cfg 50 --Tp 0.50 --sweeps 500 --swap 0.0 --dgamma 1e-3 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 4e-3 --du_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir work/PC-001857/data/pipl_hi_400
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001857/extract_and_eval.py \
  --specs KA2D:work/PC-001857/data/ka_400 KAWCA2D:work/PC-001857/data/kawca_400 PIPL_hi:work/PC-001857/data/pipl_hi_400 PIPL_lo:work/PC-001857/data/pipl_lo_400 HARM2D:work/PC-001857/data/harm_400 \
  --outprefix work/PC-001857/results/n400 --tgt y_cum3_iso
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001857/summarize_and_plot.py --prefix work/PC-001857/results/n400 --outdir work/PC-001857/summary_n400
```
