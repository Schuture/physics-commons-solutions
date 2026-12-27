# PC-004845: Identifying Electron Diffusion Regions in Low-Shear (Strong-Guide-Field) Reconnection

**Claim:** `partial result` (reproducible 22-run 2D3V EM-PIC virtual-spacecraft ROC benchmark with a fixed, unperturbed, non-$E'$ ground-truth EDR mask and strictly same-$B_g$ non-reconnecting controls across $B_g/B_0 \in \{0.5, 1, 2, 4\}$, plus 5 verified analytical scaling laws and a 4-event real MMS1–4 burst-mode cross-check; partial because simulations are symmetric 2D3V at $m_i/m_e = 25$ without 3D/asymmetric turbulence and the MMS check covers 4 events rather than a large catalog).

---

## 1. Direct Answer

For symmetric 2D3V PIC crossings with $B_g/B_0 > 1$ evaluated using a **fixed, unperturbed, purely magnetic-topological EDR mask** (an electron-scale $8\times 3\,d_e$ box centered on the unperturbed magnetic-flux saddle, using zero $E'$, $J$, $P_e$, or MFT information) and **100% same-$B_g$ non-reconnecting control sheets** (`exhaust + eq + wave + shear + thin`), **no single signature wins across all regimes, and the advantage of non-nongyrotropic alternatives depends critically on equilibrium type, noise level, spacecraft separation, and $1/B_p^2$ regularization**:

1. **Nongyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$) declines monotonically with guide field in force-free sheets against same-$B_g$ controls, but not against exhaust alone and not in high-$E_R$ Harris sheets:**
   - Across the **strictly matched-$B_g$ force-free pool** (`exhaust + eq + wave + shear + thin`, all at the run's own $B_g/B_0$, $\sigma = 0.5\,d_e$, $m_i/m_e=25$), $\sqrt{Q}$ AUROC falls monotonically from **1.000** ($B_g/B_0=0.5$) $\to$ **0.809** ($1$) $\to$ **0.655** ($2$) $\to$ **0.592** ($4$), and $A\emptyset_e$ drops faster (**0.974 $\to$ 0.876 $\to$ 0.685 $\to$ 0.352**) because it omits parallel–perpendicular pressure shear ($P_{12}, P_{13}$).
   - **Control-type dependence:** Against **exhaust crossings alone**, $\sqrt{Q}$ shows no monotonic collapse (**1.000, 0.707, 0.814, 0.754** for $B_g/B_0=0.5, 1, 2, 4$), whereas $A\emptyset_e$ does (**0.998 $\to$ 0.980 $\to$ 0.848 $\to$ 0.341**). Against same-$B_g$ non-reconnecting sheets, $\sqrt{Q}$ degrades steadily against thick equilibrium sheets (**1.000 $\to$ 0.992 $\to$ 0.878 $\to$ 0.709**), wave sheets (**1.000 $\to$ 0.999 $\to$ 0.895 $\to$ 0.681**), and velocity-shear sheets (**1.000 $\to$ 0.934 $\to$ 0.420 $\to$ 0.389**), while thin non-reconnecting sheets ($\delta=2\,d_e$) defeat $\sqrt{Q}$ at every $B_g/B_0 \ge 1$ (**0.464, 0.187, 0.346** at $B_g/B_0=1, 2, 4$).
   - **Smoothing with a strictly fixed mask:** Keeping the unperturbed $24\,d_e^2$ mask invariant across $\sigma = 0 \to 0.25 \to 0.5 \to 1.0\,d_e$, $\sqrt{Q}$ on `ff_bg4` falls sharply (**0.878 $\to$ 0.811 $\to$ 0.557 $\to$ 0.322**; `ff_bg2`: **0.859 $\to$ 0.829 $\to$ 0.625 $\to$ 0.306**). The same decline holds under a frozen unperturbed $|E'_{e,M}|$ mask (`ff_bg4`: **0.762 $\to$ 0.698 $\to$ 0.549 $\to$ 0.333**).
   - **Harris sheet contrast (scope limit):** In strong-guide-field Harris runs (`ha_bg2`, `ha_bg4`, $n_b/n_0=0.2$, where $E_R = 0.116, 0.113$ is $\sim 2\times$ stronger and strong density gradients exist), $\sqrt{Q}$ remains high (**0.994** at $B_g=2$, **0.965** at $B_g=4$ against matched controls; **0.985, 1.000** vs exhaust).
   - **Real MMS burst cross-check:** Peak $\sqrt{Q}/D_{ng}/A\emptyset_e$ drops 3–5$\times$ from weak guide field (`2015-12-08`, $B_g/B_L=0.53$: **0.109 / 0.170 / 0.152**) to strong guide field (`2016-12-09`, $B_g/B_L=6.22$: **0.022 / 0.035 / 0.043**; `2015-09-08`, $B_g/B_L=2.25$: **0.036 / 0.053 / 0.074**).

2. **Electron-frame energy conversion ($D_e = \mathbf{J}\cdot\mathbf{E}'_e$) and reversing electron jets ($u_{eL}$):**
   - On clean low-noise PIC crossings with the non-$E'$ mask, $D_e$ is the highest-scoring single signature across all guide fields (force-free **1.000, 0.983, 0.973, 0.994** for $B_g/B_0 = 0.5, 1, 2, 4$; Harris **0.998, 0.997**), and stays insensitive to smoothing ($\sigma = 0 \to 1.0\,d_e$: **0.996 $\to$ 0.996**) and LMN tilt. However, under synthetic measurement noise (fixed mask, `ff_bg4`), $D_e$ collapses from **0.993** (`noise=0`) to **0.625** (`noise=0.5`) and **0.449** (`noise=1.0`).
   - Reversing $u_{eL}$ performs poorly on oblique crossings across force-free runs (**0.306, 0.226, 0.386, 0.618** matched; **0.143–0.556** vs exhaust alone).

3. **Do non-nongyrotropic MFT alternatives do better at $B_g/B_0 > 1$?** **Yes on clean low-noise force-free crossings (both raw and especially regularized); *no* under fixed Qi et al. (2022) thresholds, high electric-field noise, large spacecraft separation, or turbulent magnetosheath currents.**
   - **Clean low-noise matched-$B_g$ force-free comparison:** At $B_g/B_0 = 2$ and $4$, raw MFT ($\epsilon_B=0$) already outperforms $\sqrt{Q}$ cleanly on the matched pool:
     - `ff_bg2`: `mft_bidir` **0.915** ($\Delta = +0.261\,[+0.224, +0.295]$ vs $\sqrt{Q}$), `mft_div_ion_sc` **0.885** ($+0.230\,[+0.189, +0.266]$), `mft_quad_sc` **0.900** ($+0.245\,[+0.204, +0.279]$).
     - `ff_bg4`: `mft_bidir` **0.891** ($+0.299\,[+0.253, +0.342]$), `mft_div_ion_sc` **0.870** ($+0.278\,[+0.229, +0.316]$), `mft_quad_sc` **0.908** ($+0.315\,[+0.273, +0.356]$).
     - However, unregularized MFT divergence suffers high false-alarm rates at published Qi et al. (2022) thresholds ($|\nabla\cdot\mathbf{U}_\psi| \ge 0.05\,f_{ce}$: exact-grid `pubFPR = 0.74–0.77`, 4-sc `d_sc=4 d_e` `pubFPR = 0.47` at `ff_bg2` and `0.31` at `ff_bg4`, peaking at `0.97` on `ctrl_shear_bg2` and `0.81` on `ctrl_wave_bg4`, where `divI` AUROC drops to `0.627` and `0.573`), while $|\mathbf{U}_\psi| \ge 0.5\,v_{A0}$ misses 40–46% of EDRs (`pubTPR = 0.60, 0.54`).
   - **Targeted fixes from analytical scaling laws:**
     1. **Regularizing $B_p^2 \to B_p^2 + \epsilon_B^2$ ($\epsilon_B = 0.05\,B_0$):** Lifts `ff_bg2` AUROC to **0.974 / 0.996 / 0.992** (`mft_bidir / divI / quad`, `divI` `pubTPR=1.00 / pubFPR=0.06`, `TPR@5%FPR: 0.316 → 0.984`) and `ff_bg4` to **0.950 / 0.991 / 0.996** (`divI` `TPR@5%FPR: 0.192 → 0.992`, `pubFPR → 0.00`). **Threshold caveat:** at $B_g/B_0 = 4$ with $\epsilon_B = 0.05\,B_0$, positive medians drop below the fixed Qi+22 cutoffs (`med+ = 0.199 v_A0` and `0.043 f_ce`, driving `pubTPR` down to `0.01` and `0.15`), so thresholds must be recalibrated for $B_g$ and $\epsilon_B$.
     2. **Quadrupole sign-aligned divergence (`mft_quad_sc`)** outperforms unsigned `mft_div_ion_sc` at strong guide field when unregularized (`ff_bg2`: $+0.015\,[+0.002, +0.030]$; `ff_bg4`: $+0.038\,[+0.021, +0.055]$, lifting `ctrl_wave_bg4` from `0.573` to `0.703`).
     3. **Joint `MFT_div + D_e`** achieves **0.974–1.000** across all clean force-free and Harris runs.
   - **Operational failure modes confirmed with fixed mask and MMS:**
     - **Measurement noise (fixed mask):** Once the mask is held fixed on `ff_bg4`, **all** electric-field-based signatures collapse when `noise >= 0.5` (because $0.5 \times 0.2\,B_0 v_{A0} = 0.10\,B_0 v_{A0} > E_R = 0.056\,B_0 v_{A0}$): `De_pos` drops `0.993 → 0.625 → 0.449`, `mft_bidir` drops `0.893 → 0.495 → 0.464` (`0.941 → 0.550 → 0.505` with $\epsilon_B=0.05$), and `mft_div_ion_sc` drops `0.884 → 0.410 → 0.415` (`pubFPR = 0.99–1.00`).
     - **Finite spacecraft separation ($1/d_{\rm sc}$ attenuation):** On `ff_bg4` (`d_sc = 1 → 4 → 8 → 16 d_e`), `mft_div_ion_sc` `pubTPR` falls `1.00 → 0.97 → 0.53 → 0.03` (AUROC `0.863 → 0.671`). On MMS `2015-09-08` ($B_g/B_L=2.25$, $d_{\rm sc} = 120.8\,d_e$), 4-sc $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce} = \mathbf{0.0028}$ ($18\times$ below $0.05$).
     - **Turbulent non-EDR magnetosheath currents:** On MMS `2016-12-09` ($B_g/B_L=6.22$, $d_{\rm sc}=5.3\,d_e$), EDR $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce} = \mathbf{0.077}$, but **98% (`54/55`)** of non-selected 2 s windows also exceed `0.05` (median **0.178**, `p90` **0.469**).
     - **Full-3D $\mathbf{E}\times\mathbf{B}/B^2$ (`exb3d_bidir`)** fails against exhaust as $B_g$ rises (**0.848 $\to$ 0.711 $\to$ 0.287 $\to$ 0.331** for $B_g/B_0 = 0.5, 1, 2, 4$), confirming that the in-plane $B_p$ projection is essential.

---

## 2. Prior Work & Open Question

Verified primary sources:
- **Beedle et al. (2023)**, *JGR Space Physics* 128, e2023JA031661 ([arXiv:2306.09370](https://arxiv.org/abs/2306.09370), Sec. 2.2): Compares 26 dayside EDRs with 225 regular magnetopause crossings, noting that reliance on nongyrotropy *"can only include, at most, a moderate guide field as stronger guide fields tend to obscure this feature."*
- **Qi et al. (2022)**, *ApJL* 926, L34 ([arXiv:2203.06565](https://arxiv.org/abs/2203.06565), Secs. 3 & 6): Applies MFT ($|\mathbf{U}_\psi| \gtrsim 0.5\,V_A$, $|\nabla\cdot\mathbf{U}_\psi| \gtrsim 0.05\,f_{ce}$) to 37 previously reported EDR/X-line crossings (median $0.27\,f_{ce}$, occurrence 97% and 95%) without non-reconnecting controls or $B_g/B_0 > 1$ stratification.
- **Swisdak (2016)**, *GRL* 43, 43 ([arXiv:1509.00787](https://arxiv.org/abs/1509.00787), Eqs. 6–12): Exact formulas for $Q$, $D_{ng}$, and $A\emptyset_e$ (unit-tested to $<10^{-12}$ in `analyze_pic.py`).
- **Li et al. (2025)**, [arXiv:2507.10842](https://arxiv.org/abs/2507.10842): MMS case study of a non-coplanar strong-guide-field magnetotail EDR ($\sim 38^\circ$ tilt), motivating our LMN tilt-error test.
- Additional contextual references: Li, Liu & Qi (2025, *ApJ*, [10.3847/1538-4357/add882](https://doi.org/10.3847/1538-4357/add882)), Genestreti et al. (2025, *SSR*, [10.1007/s11214-025-01188-0](https://doi.org/10.1007/s11214-025-01188-0)), Fargette et al. (2024, *JGR*, [10.1029/2024ja032897](https://doi.org/10.1029/2024ja032897)), Genestreti et al. (2017, *JGR*, [10.1002/2017ja024247](https://doi.org/10.1002/2017ja024247)).

**What remains open:** 3D asymmetric turbulent kinetic PIC benchmarks at physical $m_i/m_e$ (and higher-$m_i/m_e$/higher-$\omega_{pe}/\omega_{ce}$ convergence at high particle count), plus population-level detection and false-alarm rates on a large ($\ge 50$-event) blind strong-guide-field spacecraft catalog with independent non-nongyrotropic ground truth.

---

## 3. Exact Methods & Numerical Verification

### 3.1 2D3V EM-PIC Suite (`pic2d.cpp`, `run_all_pic.sh`)
- Custom C++17/OpenMP 2D3V relativistic electromagnetic PIC (`c = m_e = e = \epsilon_0 = \mu_0 = n_0 = d_e = \omega_{pe0} = 1`), coordinates $(x, y, z) = (L, M, N)$ right-handed, Yee staggered grid, relativistic Boris pusher, Villasenor–Buneman exact charge-conserving current deposition (`smooth = 0`, exact discrete Gauss's law), periodic-$x$, conducting-wall-$z$.
- All 22 runs use $m_i/m_e = 25$, $\omega_{pe}/\omega_{ce} = 1.5$, $\beta_e = 0.4$ (force-free), $T_i/T_e = 1$, $L_x \times L_z = 16 \times 8\,d_i$, $\Delta x = 0.5\,d_e$ ($\Delta x/\lambda_D = 1.68$ force-free, $1.50$ Harris), `ppc = 64` per species, and 80-step in-situ time averaging (`SnapAccum`) before each regular snapshot. Un-averaged end-cap snapshots written $< 0.75\,\Omega_{ci}^{-1}$ after a regular snapshot are excluded by `load_peak_snapshot`. Reconnection snapshots are chosen at peak local X-point reconnection rate $E_R$ ($t_{ci} \ge 8$); control snapshots are evaluated uniformly at $t_{ci} = 8.99$ (`eq/wave/shear`) and $t_{ci} = 7.50$ (`thin`).

| Run | Mode / Eq | $B_g/B_0$ | $t_{\rm snap}$ [$\Omega_{ci}^{-1}$] | $\psi_{\max}$ | $\max|\Delta E/E_0|$ | $\max\|\nabla\cdot E\|$ | $\max\|\nabla\cdot B\|$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `ff_bg05` | recon / ff | 0.5 | 14.02 | 0.5997 | $1.42\times 10^{-2}$ | $3.24\times 10^{-14}$ | $3.41\times 10^{-14}$ |
| `ff_bg1` | recon / ff | 1.0 | 14.02 | 0.4357 | $9.28\times 10^{-3}$ | $3.56\times 10^{-14}$ | $3.29\times 10^{-14}$ |
| `ff_bg2` | recon / ff | 2.0 | 20.03 | 0.5588 | $6.97\times 10^{-3}$ | $4.18\times 10^{-14}$ | $3.39\times 10^{-14}$ |
| `ff_bg4` | recon / ff | 4.0 | 16.03 | 0.4794 | $2.67\times 10^{-3}$ | $4.08\times 10^{-14}$ | $3.99\times 10^{-14}$ |
| `ha_bg2` | recon / harris ($n_b=0.2$) | 2.0 | 20.00 | 0.6340 | $1.47\times 10^{-3}$ | $3.46\times 10^{-14}$ | $3.50\times 10^{-14}$ |
| `ha_bg4` | recon / harris ($n_b=0.2$) | 4.0 | 22.01 | 0.5909 | $4.98\times 10^{-4}$ | $2.63\times 10^{-14}$ | $3.70\times 10^{-14}$ |
| `ctrl_eq_bg{05,1,2,4}` | eq_ctrl / ff | 0.5–4.0 | 8.99 | 0.018–0.023 | $1.37\text{–}6.84\times 10^{-3}$ | $\le 2.62\times 10^{-14}$ | $\le 2.85\times 10^{-14}$ |
| `ctrl_wave_bg{05,1,2,4}` | wave_ctrl (`0.15`) / ff | 0.5–4.0 | 8.99 | 0.031–0.047 | $1.05\text{–}6.75\times 10^{-3}$ | $\le 3.19\times 10^{-14}$ | $\le 2.77\times 10^{-14}$ |
| `ctrl_shear_bg{05,1,2,4}` | shear_ctrl (`2.0`) / ff | 0.5–4.0 | 8.99 | 0.020–0.041 | $1.05\text{–}6.95\times 10^{-3}$ | $\le 2.56\times 10^{-14}$ | $\le 2.53\times 10^{-14}$ |
| `ctrl_thin_bg{05,1,2,4}` | thin_ctrl ($\delta=2\,d_e$) / ff | 0.5–4.0 | 7.50 | 0.019–0.029 | $0.90\text{–}5.85\times 10^{-3}$ | $\le 2.26\times 10^{-14}$ | $\le 2.40\times 10^{-14}$ |

(All 16 non-reconnecting control runs stay at $\psi_{\max} \le 0.047$ and conserve energy to $\le 0.70\%$ and $\nabla\cdot\mathbf{E}, \nabla\cdot\mathbf{B}$ to $\le 3.2\times 10^{-14}$.)

### 3.2 Fixed Non-$E'$ Ground-Truth EDR Mask & Diagnostics (`analyze_pic.py`, `run_benchmark.py`)
- **Fixed unperturbed ground-truth EDR mask (`build_edr_mask`):** Computed **once per snapshot from the unperturbed magnetic field** `(Bx, Bz)`: the midplane flux function $\psi_{\rm mid}(x) = \int_0^x B_z\,dx$ (averaged over the 3 central rows) locates the unique topological X-point minimum $x_X \in [0.2 L_x, 0.8 L_x]$ with parabolic sub-cell refinement, and $\psi_z(z) = -\int B_x(x_X, z')\,dz'$ locates the neutral-sheet maximum $z_X$. The primary ground-truth EDR mask (`geom_box`) is the fixed electron-scale box $|x - x_X| \le 4.0\,d_e, |z - z_X| \le 1.5\,d_e$ (area $24.0\,d_e^2$, 96 cells), using **zero $E'$, $J$, $P_e$, or MFT information**. This exact mask (and the exact trajectory set for a given seed) is held strictly invariant across all smoothing, noise, tilt, $d_{\rm sc}$, and $\epsilon_B$ sensitivities.
- **Mask cross-checks:** We also evaluate tighter (`2.5 x 1.0 d_e`, $10\,d_e^2$) and wider (`6.0 x 2.0 d_e`, $48\,d_e^2$) geometric boxes, a non-$E'$ electron current-layer mask (`j_e_sheet`: unperturbed $|n_e u_{e,M}| \ge 50\%$ peak excess), and a frozen unperturbed `fixed_EpM` mask ($|E'_{e,M}| \ge 0.2, 0.3, 0.5\max$ computed once from clean $\sigma_{\rm ref}=0.5\,d_e$ fields and never recomputed under noise or smoothing).
- **Diagnostics:** Agyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$, unit-tested against Swisdak 2016 Eqs. 7, 8, 10, 11 + rotation invariance to $<10^{-12}$); $D_e = \mathbf{J}\cdot\mathbf{E}'_e / (0.1 B_0^2 v_{A0}/d_e)$; reversing $u_{eL}$; $|\mathbf{u}_e - \mathbf{E}\times\mathbf{B}/B^2|/v_{A0}$ (`uediff`); MFT (`mft_bidir`, `mft_div_ion_sc` via 3-point triangle at $d_{\rm sc}=4\,d_e$, quadrupole sign-aligned `mft_quad_sc`, and joint `mft_div_and_De`).
- **Virtual crossings:** Main sweep uses `n_pos=250`, `n_neg_exh=180` ($|x-x_X|\ge 3\,d_i$), and `n_neg_ctrl=120` per same-$B_g$ control (`n_neg=660` total) with deterministic MD5-based seeds (`n_pos=150, n_neg_exh=100, n_neg_ctrl=75` in sensitivity sweeps).

---

## 4. Analytical Scaling Laws (`analytic_bounds.py`, `analytic_checks.json`)

All 5 exact closed-form checks pass on a 1D non-reconnecting force-free sheet $\mathbf{B}=(B_0\tanh(z/\delta), B_g, 0)$, $\mathbf{E}=(0,\delta E_M,0)$ and a 2D X-point:
1. **1D wave divergence blowup ($\epsilon_B = \eta B_0$):** $\max|\nabla\cdot\mathbf{U}_\psi|/f_{ce} = \frac{2\pi|\delta E_M|}{B_0\delta\,\eta^2\sqrt{1+b_g^2}}$ (16 points over $b_g\in\{0,1,2,4\}$, $\eta\in\{0.02,0.05,0.10,0.20\}$; **max rel err $= 2.50\times 10^{-5}$**).
2. **LMN-tilt guide-field leakage (rotation $\theta$ about $\hat L$):** $B_{N'} = B_g\sin\theta$, $\delta E_{M'} = \delta E_M\cos\theta$ give $|U_{\psi,L'}|_{\max} = \delta E_{M'}/B_{N'}$ and $|U_{\psi,N'}|_{\max} = \delta E_{M'}/(2B_{N'})$ ($B_{N'}\le B_0$) or $\delta E_{M'} B_0/(B_0^2+B_{N'}^2)$ ($B_{N'}>B_0$) (**max rel err $= 7.66\times 10^{-8}$**).
3. **Galilean non-invariance of Qi+22 Eq. (2):** Subtracting $\mathbf{v}_{ip}$ leaves residual $-(\mathbf{V}_{0p}\cdot\hat{\mathbf{b}}_p)\hat{\mathbf{b}}_p$ (`norm = 0.8433`), whereas ion-frame $\mathbf{E}_{\rm ion} = \mathbf{E}+\mathbf{u}_i\times\mathbf{B}$ gives **`0.0`**.
4. **2D X-point quadrupolar divergence:** $\nabla\cdot\mathbf{U}_\psi = E_M(b_L+b_N)(B_L^2-B_N^2)/(B_L^2+B_N^2)^2$ (**median rel err $= 1.95\times 10^{-4}$**).
5. **Finite $d_{\rm sc}$ attenuation:** Across a $\delta=1\,d_e$ sheet ($b_n=0.1$), 3-point $|\nabla\cdot\mathbf{U}_\psi|$ drops `1.498 → 0.0018` for $d_{\rm sc}/d_e = 0.5\text{–}120$ (ratio $20 \to 120\,d_e$ is `0.0721`).

---

## 5. Quantitative Benchmark Results (`benchmark_results.json`)

![EDR detection vs guide field](fig1_auroc_vs_bg.png)

### 5.1 Main Sweep AUROC (100% Same-$B_g$ Matched Pool: `exhaust + eq + wave + shear + thin`, Fixed `geom_box` $24\,d_e^2$, $\sigma=0.5\,d_e, d_{\rm sc}=4\,d_e, \epsilon_B=0$)

| Run ($E_R$) | $\sqrt{Q}$ | $D_{ng}$ | $A\emptyset_e$ | $D_e$ | $u_{eL}$ rev | MFT bi | MFT divI | MFT quad | Joint | $\|\Delta u_e\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg05` (0.088) | **1.000** | 1.000 | 0.974 | **1.000** | 0.306 | 0.961 | 0.990 | 0.989 | **1.000** | 0.554 |
| `ff_bg1` (0.094) | 0.809 | 0.801 | 0.876 | 0.983 | 0.226 | 0.904 | 0.944 | 0.928 | **0.984** | 0.319 |
| `ff_bg2` (0.061) | 0.655 | 0.650 | 0.685 | 0.973 | 0.386 | 0.915 | 0.885 | 0.900 | **0.974** | 0.652 |
| `ff_bg4` (0.056) | 0.592 | 0.590 | 0.352 | **0.994** | 0.618 | 0.891 | 0.870 | 0.908 | 0.990 | 0.992 |
| `ha_bg2` (0.116) | 0.994 | 0.993 | 0.759 | 0.998 | 0.861 | 0.982 | 0.979 | 0.980 | **0.999** | 1.000 |
| `ha_bg4` (0.113) | 0.965 | 0.964 | 0.839 | 0.997 | 0.812 | 0.965 | 0.959 | 0.965 | **0.998** | 1.000 |

### 5.2 Exhaust-Only vs Matched-Pool Paired Bootstrap 95% CIs (Raw $\epsilon_B=0$ and Regularized $\epsilon_B=0.05\,B_0$)

| Run | Exhaust only: $\sqrt{Q}$ / $A\emptyset_e$ / $D_e$ / divI | Matched raw: MFT bi $-\sqrt{Q}$ | Matched raw: MFT divI $-\sqrt{Q}$ | Matched raw: quad $-$ divI | Matched $\epsilon_B=0.05$: MFT divI $-\sqrt{Q}$ |
|---|---|---|---|---|---|
| `ff_bg05` | 1.000 / 0.998 / 1.000 / 1.000 | $-0.039\,[-0.058,-0.026]$ | $-0.009\,[-0.015,-0.005]$ | $-0.002\,[-0.006,+0.003]$ | $-0.000\,[-0.001,+0.000]$ |
| `ff_bg1` | 0.707 / 0.980 / 0.944 / 0.940 | $+0.095\,[+0.065,+0.130]$ | $+0.135\,[+0.101,+0.166]$ | $-0.016\,[-0.027,-0.006]$ | $+0.182\,[+0.155,+0.209]$ |
| `ff_bg2` | 0.814 / 0.848 / 0.996 / 0.999 | $+0.261\,[+0.224,+0.295]$ | $+0.230\,[+0.189,+0.266]$ | $+0.015\,[+0.002,+0.030]$ | $+0.341\,[+0.306,+0.376]$ |
| `ff_bg4` | 0.754 / 0.341 / 1.000 / 0.998 | $+0.299\,[+0.253,+0.342]$ | $+0.278\,[+0.229,+0.316]$ | $+0.038\,[+0.021,+0.055]$ | $+0.399\,[+0.358,+0.444]$ |
| `ha_bg2` | 0.985 / 0.372 / 0.997 / 1.000 | $-0.012\,[-0.020,-0.004]$ | $-0.015\,[-0.023,-0.007]$ | $+0.001\,[-0.005,+0.008]$ | $+0.006\,[+0.003,+0.010]$ |
| `ha_bg4` | 1.000 / 0.768 / 0.998 / 1.000 | $+0.000\,[-0.014,+0.015]$ | $-0.006\,[-0.021,+0.008]$ | $+0.006\,[-0.003,+0.015]$ | $+0.035\,[+0.025,+0.046]$ |

**Cross-$B_g$ control ablation on `ff_bg4`:** Replacing same-$B_g$ `ctrl_shear_bg4` and `ctrl_thin_bg4` with $B_g/B_0 = 2$ controls (`ctrl_shear_bg2`, `ctrl_thin_bg2`) artificially lowers `ff_bg4` $\sqrt{Q}$ AUROC from **0.592** to **0.504** (`0.389 → 0.177` against shear, `0.346 → 0.073` against thin), confirming that mismatched-$B_g$ controls exaggerate the agyrotropy penalty via lower magnetization in $B_g=2$ sheets, while the matched-$B_g$ force-free decline (`1.000 → 0.809 → 0.655 → 0.592`) remains real.

### 5.3 Regularization Fix ($\epsilon_B = 0.05\,B_0$) & Published Qi et al. (2022) Operating Points

| Run | Metric | Raw $\epsilon_B=0$: AUROC (`TPR@5%`) | Raw `pubTPR / pubFPR` (`med+`) | $\epsilon_B=0.05\,B_0$: AUROC (`TPR@5%`) | Reg. `pubTPR / pubFPR` (`med+`) |
|---|---|---|---|---|---|
| `ff_bg2` | `mft_bidir` ($\ge 0.5\,v_{A0}$) | 0.915 (0.392) | 0.60 / 0.08 (0.547) | **0.974** (0.924) | 0.00 / 0.00 (0.285) |
| `ff_bg2` | `mft_div_ion_sc` ($\ge 0.05\,f_{ce}$) | 0.885 (0.316) | 1.00 / 0.47 (0.227) | **0.996** (0.984) | **1.00 / 0.06** (0.086) |
| `ff_bg2` | `mft_div_exact` ($\ge 0.05\,f_{ce}$) | 0.867 (0.300) | 1.00 / 0.77 (0.736) | **0.973** (0.844) | 1.00 / 0.36 (0.227) |
| `ff_bg2` | `mft_quad_sc` | 0.900 (0.344) | — (0.157) | **0.992** (0.964) | — (0.075) |
| `ff_bg4` | `mft_bidir` ($\ge 0.5\,v_{A0}$) | 0.891 (0.284) | 0.54 / 0.09 (0.533) | **0.950** (0.700) | 0.01 / 0.00 (0.199) |
| `ff_bg4` | `mft_div_ion_sc` ($\ge 0.05\,f_{ce}$) | 0.870 (0.192) | 0.95 / 0.31 (0.121) | **0.991** (0.992) | 0.15 / 0.00 (0.043) |
| `ff_bg4` | `mft_div_exact` ($\ge 0.05\,f_{ce}$) | 0.834 (0.188) | 1.00 / 0.74 (0.347) | **0.986** (0.924) | 1.00 / 0.20 (0.132) |
| `ff_bg4` | `mft_quad_sc` | 0.908 (0.288) | — (0.094) | **0.996** (0.976) | — (0.038) |

### 5.4 Sensitivities with Fixed Unperturbed Mask & Negative Breakdown (`fig2`, `fig3`)

![Sensitivities at Bg=4](fig2_sensitivities_bg4.png)
![Negative breakdown heatmap](fig3_neg_breakdown.png)

- **Mask-definition robustness (`ff_bg4`, matched `bg4` pool, $\sigma=0.5\,d_e, \epsilon_B=0$):** Every non-$E'$ and frozen unperturbed mask preserves the full ranking (`De`, `Joint` $\approx 0.95\text{–}1.00$ $>$ `mft_quad_sc`, `mft_bidir`, `mft_div_ion_sc` $\approx 0.74\text{–}0.93$ $\gg$ $\sqrt{Q} \approx 0.46\text{–}0.60$, $A\emptyset_e \approx 0.36\text{–}0.54$):
  - `geom_box 2.5x1.0` ($10.0\,d_e^2$): $\sqrt{Q}=0.483$, $D_e=1.000$, `bi=0.902`, `divI=0.903`, `quad=0.930`, `Joint=0.997`.
  - `geom_box 4.0x1.5` ($24.0\,d_e^2$): $\sqrt{Q}=0.524$, $D_e=0.994$, `bi=0.896`, `divI=0.889`, `quad=0.902`, `Joint=0.993`.
  - `geom_box 6.0x2.0` ($48.0\,d_e^2$): $\sqrt{Q}=0.539$, $D_e=0.990$, `bi=0.861`, `divI=0.832`, `quad=0.832`, `Joint=0.978`.
  - `je_sheet 0.5` ($49.5\,d_e^2$, non-$E'$): $\sqrt{Q}=0.455$, $D_e=0.982$, `bi=0.852`, `divI=0.754`, `quad=0.741`, `Joint=0.946`.
  - `fixed_EpM 0.2 / 0.3 / 0.5` ($106.5 / 61.8 / 16.8\,d_e^2$, frozen unperturbed): $\sqrt{Q}=0.594 / 0.592 / 0.601$, $D_e=0.973 / 0.985 / 0.999$, `bi=0.879 / 0.900 / 0.904`, `divI=0.797 / 0.821 / 0.867`, `quad=0.832 / 0.869 / 0.903`.
- **Spatial smoothing (`ff_bg4`, strictly fixed mask, $\sigma = 0 \to 0.25 \to 0.5 \to 1.0\,d_e$):**
  - Fixed `geom_box` ($24.0\,d_e^2$): $\sqrt{Q}$ collapses **`0.878 → 0.811 → 0.557 → 0.322`** (`Aphi`: `0.449 → 0.359`), while $D_e$ (`0.996 → 0.996`), `mft_bidir` (`0.855 → 0.932`), `mft_div_ion_sc` (`0.828 → 0.907`), and `mft_quad_sc` (`0.882 → 0.927`) hold or improve.
  - Frozen `fixed_EpM` ($106.5\,d_e^2$): $\sqrt{Q}$ collapses **`0.762 → 0.698 → 0.549 → 0.333`**, confirming the smoothing collapse is genuine and independent of mask area.
- **Measurement noise (`ff_bg4`, strictly fixed $24.0\,d_e^2$ mask, `noise = 0.0 → 0.5 → 1.0 → 2.0`):**
  - Raw $\epsilon_B=0$: `De_pos` **`0.993 → 0.625 → 0.449 → 0.400`**, `mft_bidir` **`0.893 → 0.495 → 0.464 → 0.376`**, `mft_div_ion_sc` **`0.884 → 0.410 → 0.415 → 0.424`** (`pubFPR: 0.30 → 0.99 → 1.00`), `mft_quad_sc` **`0.914 → 0.417 → 0.377 → 0.364`**, `Joint` **`0.989 → 0.461 → 0.419 → 0.424`**, while $\sqrt{Q}$ stays near chance (**`0.572 → 0.589 → 0.604 → 0.595`**).
  - Regularized $\epsilon_B=0.05\,B_0$: slightly softens `mft_bidir` (`0.941 → 0.550 → 0.505 → 0.433`) and `divI` (`0.995 → 0.467 → 0.431 → 0.409`), but does not prevent noise collapse once synthetic $\sigma_E = 0.10\,B_0 v_{A0} > E_R$. On `ff_bg2` (`noise=0.5`), $\epsilon_B=0.05$ partially retains `mft_bidir = 0.669` and `mft_quad_sc = 0.593`.
- **LMN tilt (`ff_bg4`, $\sigma_\theta = 0 \to 2 \to 5 \to 10 \to 20^\circ$):** `mft_bidir` drops `0.920 → 0.864 → 0.802 → 0.759 → 0.780`, `mft_div_ion_sc` drops `0.901 → 0.874 → 0.832 → 0.761 → 0.703` (`pubTPR: 0.99 → 0.45 → 0.19 → 0.07 → 0.02`), while frame-invariant $\sqrt{Q}$ (`0.551`) and $D_e$ (`0.997`) are unaffected.
- **Separation $d_{\rm sc}$ (`ff_bg4`, `1 → 2 → 4 → 8 → 16 d_e`):** `mft_div_ion_sc` `pubTPR` drops **`1.00 → 1.00 → 0.97 → 0.53 → 0.03`** (AUROC `0.863 → 0.874 → 0.871 → 0.837 → 0.671`).
- **Snapshot time & crossing angle (`ff_bg4`):** Early (`t_ci=12.0`) and late (`t_ci=24.0`) snapshots preserve the ranking ($\sqrt{Q}=0.475, 0.548$; `bi=0.846, 0.862`; `divI=0.764, 0.791`; `De=0.976, 0.970`). Horizontal crossings keep `De=0.973`, `bi=0.851`, `divI=0.702`, $\sqrt{Q}=0.683$.

---

## 6. Real MMS1–4 Burst-Mode Cross-Check (`analyze_mms.py`, `mms_validation.json`)

Public L2 burst CDFs from LASP SDC (anti-aliased boxcar average of 8192 Hz EDP and FGM onto 30 ms DES cadence). Background windows are non-overlapping 2 s windows excluding $\pm 3.5$ s around the EDR peak in local bisection LMN.

![Real MMS burst-mode cross-check](fig4_mms_crosscheck.png)

| Event (UT peak) | Ref. | $B_g/B_L$ (bis / MVA) | $d_{\rm sc}$ [$d_e$] | $\sqrt{Q}$ | $D_{ng}$ | $A\emptyset_e$ | $D_e$ [pW/m³] | EDR $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce}$ (`ff=0.05` / `0.10`) | Bg windows ($n$) | Bg med / p90 (`FPR@0.05`) |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|
| `2016-12-09 09:03:54.3` | Phan+18 | **6.22 / 6.36** | 5.3 | **0.022** | **0.035** | **0.043** | 12,925 | **0.077** / 0.077 | 55 | 0.178 / 0.469 (**0.98**) |
| `2015-09-08 11:00:24.6` | Eriksson+16 | **2.25 / 1.15** | **120.8** | **0.036** | **0.053** | **0.074** | 2,447 | **0.0028** / 0.0016 | 55 | 0.0035 / 0.0088 (0.00) |
| `2015-12-08 11:20:43.4` | Burch & Phan 16 | 0.53 / 0.46 | — (1-sc EDP) | **0.109** | **0.170** | **0.152** | 4,549 | — | 94 | — |
| `2015-10-16 13:07:01.0` | Burch+16 | 2.16\* / **0.05** | 6.2 | 0.083 | 0.135 | 0.158 | 8,443 | **0.433** / 0.411 (MVA: 0.771) | 65 | 0.115 / 0.957 (**0.86**) |

*\*For `2015-10-16`, the $\pm 3.0$ s context did not straddle the full magnetopause reversal, giving `bisect Bg/BL = 2.16`; MVA gives `0.05`.*
- On `2016-12-09`, **50/55** background windows have $|J_{\rm curl}| \ge 400\text{ nA/m}^2$ (`high-J FPR@0.05 = 0.98`), and raising `ff = 0.05 → 0.10` reduces bg `p90` from **0.469 $\to$ 0.350** (`FPR@0.20: 0.42 → 0.25`) while keeping the EDR peak at **0.0771**.
- On `2015-10-16`, **60/65** background windows have $|J_{\rm curl}| < 400\text{ nA/m}^2$ (`low-J FPR@0.05 = 0.85`).

---

## 7. Scope Limits & Exact Reproduction

**Scope limits (disclosed explicitly):**
1. **2D symmetric geometry & reduced parameters:** All 22 PIC runs are symmetric 2D3V at $m_i/m_e = 25, \omega_{pe}/\omega_{ce} = 1.5, \text{ppc} = 64$, excluding 3D LHDI/oblique turbulence, knotted out-of-plane EDRs, magnetopause density/field asymmetry, and physical-mass-ratio scaling.
2. **Equilibrium sensitivity:** The strong-guide-field decline of $\sqrt{Q}$ is demonstrated for uniform-density force-free sheets with $\sigma = 0.5\,d_e$ smoothing and thin/shear controls; in higher-$E_R$ Harris sheets (`ha_bg2`, `ha_bg4`, $n_b/n_0=0.2$), $\sqrt{Q}$ remains `0.965–0.994`.
3. **Small 4-event MMS sample:** Confirms agyrotropy suppression, `120.8 d_e` attenuation, and turbulent background FPR on 4 benchmark intervals, but does not measure catalog-level TPR/FPR across a large strong-$B_g$ spacecraft sample.

**Exact reproduction commands (from inside this directory):**
```bash
# 1. Compile and run all 22 PIC simulations (writes snapshots to ./runs/)
bash run_all_pic.sh runs 2

# 2. Verify Swisdak (2016) unit tests and 5 exact analytical scaling laws
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analyze_pic.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analytic_bounds.py

# 3. Run full fixed-mask, same-Bg ROC benchmark (produces benchmark_results.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run_benchmark.py --base runs --out benchmark_results.json

# 4. Regenerate all 4 figures (fig1..fig4.png)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 make_figures.py
```
(Re-running `analyze_mms.py` additionally requires the public LASP MMS L2 burst CDFs for the 4 events and `cdflib`.)
