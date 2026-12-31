# PC-004845: Identifying Electron Diffusion Regions in Low-Shear (Strong-Guide-Field) Reconnection

**Claim:** `partial result` (reproducible 22-run 2D3V EM-PIC virtual-spacecraft ROC benchmark at $m_i/m_e = 25, \omega_{pe}/\omega_{ce} = 1.5$ with a fixed, unperturbed, non-$E'$ ground-truth EDR mask, strictly same-$B_g$ non-reconnecting controls across $B_g/B_0 \in \{0.5, 1, 2, 4\}$, full active-reconnection snapshot-time sweeps, and pre- vs. post-smoothing noise tests, plus 6 verified analytical scaling laws and a 4-event real MMS1–4 burst-mode cross-check; partial because simulations are symmetric 2D3V at reduced $m_i/m_e = 25$ without 3D/asymmetric turbulence and the MMS check covers 4 events rather than a large catalog).

---

## 1. Direct Answer

For symmetric 2D3V PIC crossings with $B_g/B_0 > 1$ evaluated using a **fixed, unperturbed, purely magnetic-topological EDR mask** (an electron-scale $8\times 3\,d_e$ box centered on the unperturbed magnetic-flux saddle, using zero $E'$, $J$, $P_e$, or MFT information) and **100% same-$B_g$ non-reconnecting control sheets** (`exhaust + eq + wave + shear + thin`), **no single signature wins across all regimes; the advantage of non-nongyrotropic alternatives depends critically on reconnection stage/snapshot time, equilibrium type, noise filtering, spacecraft separation, and $1/B_p^2$ regularization**:

1. **Nongyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$) declines with guide field on time-pooled and peak-$E_R$ force-free crossings, but varies strongly with snapshot time and does not decline monotonically across all individual snapshots, against exhaust alone, or in high-$E_R$ Harris sheets:**
   - **Time-pooled and peak-$E_R$ matched force-free trend ($\sigma = 0.5\,d_e$, $m_i/m_e = 25$):** Pooling all active-reconnection snapshots ($t\Omega_{ci} \ge 8$, $K = 7, 5, 8, 9$ snapshots for $B_g/B_0 = 0.5, 1, 2, 4$), $\sqrt{Q}$ AUROC declines monotonically from **0.972 $\to$ 0.835 $\to$ 0.753 $\to$ 0.562** ($A\emptyset_e$: **0.876 $\to$ 0.774 $\to$ 0.568 $\to$ 0.362**), and similarly at the peak-$E_R$ snapshot (**1.000 $\to$ 0.809 $\to$ 0.655 $\to$ 0.592**; $A\emptyset_e$: **0.974 $\to$ 0.876 $\to$ 0.685 $\to$ 0.352**). The end-to-end drop from weak ($B_g/B_0 = 0.5$) to strong ($B_g/B_0 = 4$) guide field holds at every active snapshot (`ff_bg05` range **0.883–1.000** vs. `ff_bg4` range **0.412–0.725**).
   - **Snapshot-time dependence (scope limit on monotonicity):** Within intermediate guide-field runs, $\sqrt{Q}$ AUROC varies substantially with reconnection stage as finite-box flux depletion weakens upstream $B_x$ and peak $|J_{e,M}|$: `ff_bg1` spans **0.971** ($t=12$) down to **0.809** ($t=14$) and **0.509** ($t=16$), while `ff_bg2` spans **0.953, 0.927** at early fast reconnection ($t=10, 12$; $E_R = 0.059, 0.052$) down to **0.655** ($t=20$; $E_R = 0.061$) and **0.473** ($t=22$). Consequently, **single-snapshot ordering between $B_g/B_0 = 1$ and $2$ is not strictly monotonic across all snapshot choices** (e.g., `ff_bg2` at $t=10, 12$ exceeds `ff_bg1` at $t=14, 16$, and matched-$t$ slices are monotonic at $t = 8, 10, 12$ but not at $t = 14, 16$).
   - **Control-type dependence:** Against **exhaust crossings alone**, $\sqrt{Q}$ shows no steady fall (peak-$E_R$: **1.000, 0.707, 0.814, 0.754**; time-pooled $t\ge 8$: **0.965, 0.837, 0.858, 0.808**), whereas $A\emptyset_e$ declines steadily (peak: **0.998 $\to$ 0.341**; time-pooled: **0.970 $\to$ 0.449**). Against same-$B_g$ non-reconnecting sheets at peak $E_R$, $\sqrt{Q}$ degrades against thick equilibrium (**1.000 $\to$ 0.709**), wave (**1.000 $\to$ 0.681**), and velocity-shear (**1.000 $\to$ 0.389**) sheets, while thin sheets ($\delta=2\,d_e$) defeat $\sqrt{Q}$ at $B_g/B_0 \ge 1$ (**0.464, 0.187, 0.346**).
   - **Smoothing with a strictly fixed mask:** Keeping the unperturbed $24\,d_e^2$ mask invariant across $\sigma = 0 \to 0.25 \to 0.5 \to 1.0\,d_e$, $\sqrt{Q}$ on `ff_bg4` falls sharply (**0.878 $\to$ 0.811 $\to$ 0.557 $\to$ 0.322**; `ff_bg2`: **0.859 $\to$ 0.829 $\to$ 0.625 $\to$ 0.306**; frozen unperturbed $|E'_{e,M}|$ mask on `ff_bg4`: **0.762 $\to$ 0.698 $\to$ 0.549 $\to$ 0.333**).
   - **Harris sheet contrast:** In higher-$E_R$ Harris runs (`ha_bg2`, `ha_bg4`, $n_b/n_0=0.2$, $E_R = 0.116, 0.113$), $\sqrt{Q}$ remains **0.994** ($B_g=2$) and **0.965** ($B_g=4$) against matched controls (**0.985, 1.000** vs. exhaust).
   - **Real MMS burst cross-check:** Peak $\sqrt{Q}/D_{ng}/A\emptyset_e$ drops 3–5$\times$ from weak guide field (`2015-12-08`, $B_g/B_L=0.53$: **0.109 / 0.170 / 0.152**) to strong guide field (`2016-12-09`, $B_g/B_L=6.22$: **0.022 / 0.035 / 0.043**; `2015-09-08`, $B_g/B_L=2.25$: **0.036 / 0.053 / 0.074**).

2. **Electron-frame energy conversion ($D_e = \mathbf{J}\cdot\mathbf{E}'_e$) and reversing electron jets ($u_{eL}$):**
   - On clean low-noise PIC crossings with the non-$E'$ mask, $D_e$ is the highest-scoring single signature across all guide fields and all active snapshots ($t\ge 8$: `ff_bg05` **0.987–1.000**, `ff_bg1` **0.948–1.000**, `ff_bg2` **0.920–0.997**, `ff_bg4` **0.945–0.994**; Harris **0.998, 0.997**), and stays insensitive to smoothing ($\sigma = 0 \to 1.0\,d_e$: **0.996 $\to$ 0.996**) and LMN tilt. Under **unfiltered** cell-scale noise (`ff_bg4`, `noise_order="after"`), $D_e$ collapses from **0.993** (`noise=0`) to **0.625** (`noise=0.5`) and **0.449** (`noise=1.0`), whereas pre-filtering the same `noise=0.5` before $\sigma=1.0\,d_e$ 2D smoothing restores $D_e$ to **0.953** (matched) and **0.964** (exhaust-only).
   - Reversing $u_{eL}$ performs poorly on oblique force-free crossings (**0.306, 0.226, 0.386, 0.618** matched at peak $E_R$; **0.143–0.556** vs. exhaust alone).

3. **Do non-nongyrotropic MFT alternatives do better at $B_g/B_0 > 1$?** **Conditionally yes on clean low-noise force-free crossings—uniformly at $B_g/B_0 = 4$ and uniformly when regularized ($\epsilon_B = 0.05\,B_0$) at both $B_g/B_0 = 2$ and $4$, but *not* at every individual snapshot for unregularized MFT at $B_g/B_0 = 2$, and *not* under fixed Qi et al. (2022) thresholds, unfiltered cell-scale electric-field noise, large spacecraft separation, or turbulent magnetosheath currents:**
   - **Clean low-noise force-free comparison across snapshot time:**
     - **At $B_g/B_0 = 2$ (`ff_bg2`):** Unregularized MFT ($\epsilon_B=0$) beats $\sqrt{Q}$ on the time-pooled active ensemble ($t\ge 8$: `mft_bidir` **0.890** [$+0.137$], `mft_div_ion_sc` **0.871** [$+0.118$], `mft_quad_sc` **0.886** [$+0.133$] vs. $\sqrt{Q}$ **0.753**) and at late/peak snapshots $t = 16\text{–}22$ (peak $t=20$: **0.915, 0.885, 0.900** vs. **0.655**, $\Delta = +0.230\text{ to }+0.261$), **but loses to $\sqrt{Q}$ at early fast-reconnection snapshots $t=10, 12$** ($\sqrt{Q} = \mathbf{0.953, 0.927}$ vs. raw MFT **0.844–0.901**, $\Delta = -0.109\text{ to }-0.026$) and is statistically tied at $t=8, 14$. In contrast, **regularized 4-sc MFT divergence ($\epsilon_B = 0.05\,B_0$)** beats $\sqrt{Q}$ at **all 8/8 active snapshots** of `ff_bg2` (**0.921–0.999**, $\Delta = +0.039\text{ to }+0.522$; time-pooled **0.986** [$+0.233$]).
     - **At $B_g/B_0 = 4$ (`ff_bg4`):** Unregularized MFT beats $\sqrt{Q}$ at **all 9/9 active snapshots** $t = 8\text{–}24$ (peak $t=16$: `bi` **0.891** [$+0.299$], `divI` **0.870** [$+0.278$], `quad` **0.908** [$+0.315$]; time-pooled: **0.853, 0.807, 0.837** vs. $\sqrt{Q}$ **0.562**, $\Delta = +0.245\text{ to }+0.290$), and regularized MFT ($\epsilon_B=0.05\,B_0$) lifts every snapshot further (`divI` **0.906–0.991**, time-pooled **0.958** [$+0.396$]).
     - **Fixed Qi et al. (2022) thresholds:** Unregularized MFT divergence suffers high false-alarm rates at $|\nabla\cdot\mathbf{U}_\psi| \ge 0.05\,f_{ce}$ (exact-grid `pubFPR = 0.74–0.77`, 4-sc $d_{\rm sc}=4\,d_e$ `pubFPR = 0.47` at `ff_bg2` and `0.31` at `ff_bg4`, peaking at `0.97` on `ctrl_shear_bg2` and `0.81` on `ctrl_wave_bg4`), while $|\mathbf{U}_\psi| \ge 0.5\,v_{A0}$ misses 40–46% of EDRs (`pubTPR = 0.60, 0.54`). Regularizing with $\epsilon_B = 0.05\,B_0$ eliminates false alarms (`pubFPR` $\to$ `0.06 / 0.00`), but lowers $B_g/B_0=4$ positive medians below the published cutoffs (`0.199 v_A0`, `0.043 f_ce`, `pubTPR = 0.01, 0.15`), requiring $B_g$- and $\epsilon_B$-recalibrated thresholds.
   - **Operational failure modes & filtering dependence:**
     - **Noise and filtering (fixed mask, `ff_bg4`):** The collapse of electric-field diagnostics at `noise >= 0.5` ($\sigma_{E,\rm raw} = 0.10\,B_0 v_{A0} = 1.79\,E_R$) occurs specifically for **unfiltered independent per-cell noise** added *after* smoothing (`De` **0.625**, `bi` **0.495**, `divI` **0.410**, `quad` **0.417** at $\sigma=0.5\,d_e$, and **0.647, 0.551, 0.448, 0.442** at $\sigma=1.0\,d_e$). When the same per-cell noise is added *before* 2D Gaussian smoothing (`noise_order="before"`), attenuation of white-noise RMS (`0.289x` at $\sigma=0.5\,d_e$, `0.150x` at $\sigma=1.0\,d_e$) leaves substantial matched-pool degradation at $\sigma=0.5\,d_e$ (`De` **0.804**, `bi` **0.606**, `divI` **0.558**, `quad` **0.583**; $\epsilon_B=0.05$: `0.694–0.719`), but produces **strong recovery at $\sigma=1.0\,d_e$** (matched raw: `De` **0.953**, `bi` **0.836**, `divI` **0.783**, `quad` **0.812**, `Joint` **0.956**; $\epsilon_B=0.05$: **0.943, 0.972, 0.962**; exhaust-only raw: `De` **0.964**, `bi` **0.979**, `divI` **0.991**), while $\sqrt{Q}$ is already collapsed by the $1.0\,d_e$ smoothing itself (**0.294** matched). Collapse recurs once post-filter $\sigma_{E,\rm eff} \sim E_R$ (`noise=2.0` at $\sigma=1.0\,d_e$: `De` **0.591**, raw MFT **0.457–0.482**).
     - **Finite spacecraft separation ($1/d_{\rm sc}$ attenuation):** On `ff_bg4` ($d_{\rm sc} = 1 \to 16\,d_e$), `mft_div_ion_sc` `pubTPR` falls **1.00 $\to$ 0.03** (AUROC **0.863 $\to$ 0.671**). On MMS `2015-09-08` ($B_g/B_L=2.25$, $d_{\rm sc} = 120.8\,d_e$), 4-sc $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce} = \mathbf{0.0028}$.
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

**What remains open:** 3D asymmetric turbulent kinetic PIC benchmarks at physical $m_i/m_e$ and larger open-boundary domains (avoiding finite-box flux depletion), 1D along-track vs. multi-spacecraft temporal filtering benchmarks, and population-level detection and false-alarm rates on a large ($\ge 50$-event) blind strong-guide-field spacecraft catalog with independent non-nongyrotropic ground truth.

---

## 3. Exact Methods & Numerical Verification

### 3.1 2D3V EM-PIC Suite (`pic2d.cpp`, `run_all_pic.sh`)
- Custom C++17/OpenMP 2D3V relativistic electromagnetic PIC (`c = m_e = e = \epsilon_0 = \mu_0 = n_0 = d_e = \omega_{pe0} = 1`), coordinates $(x, y, z) = (L, M, N)$ right-handed, Yee staggered grid, relativistic Boris pusher, Villasenor–Buneman exact charge-conserving current deposition (`smooth = 0`, exact discrete Gauss's law), periodic-$x$, conducting-wall-$z$.
- All 22 runs use $m_i/m_e = 25$, $\omega_{pe}/\omega_{ce} = 1.5$, $\beta_e = 0.4$ (force-free), $T_i/T_e = 1$, $L_x \times L_z = 16 \times 8\,d_i$, $\Delta x = 0.5\,d_e$ ($\Delta x/\lambda_D = 1.68$ force-free, $1.50$ Harris), `ppc = 64` per species, and 80-step in-situ time averaging (`SnapAccum`) before each regular snapshot. Un-averaged end-cap snapshots written $< 0.75\,\Omega_{ci}^{-1}$ after a regular snapshot are excluded by `load_peak_snapshot`. Primary reconnection snapshots are selected at peak local X-point reconnection rate $E_R$ ($t_{ci} \ge 8$), and **all** valid snapshots $t_{ci} \ge 6$ are evaluated in `time_sweep` across all four force-free guide fields. Control snapshots are evaluated uniformly at $t_{ci} = 8.99$ (`eq/wave/shear`) and $t_{ci} = 7.50$ (`thin`).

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

(All 16 non-reconnecting control runs stay at $\psi_{\max} \le 0.047$, conserve energy to $\le 0.70\%$, and satisfy $\nabla\cdot\mathbf{E}-\rho, \nabla\cdot\mathbf{B} \le 3.2\times 10^{-14}$. No $m_i/m_e=100$ or $\omega_{pe}/\omega_{ce}=2.5$ runs are included.)

### 3.2 Fixed Non-$E'$ Ground-Truth EDR Mask, Noise Model, & Diagnostics (`analyze_pic.py`, `run_benchmark.py`)
- **Fixed unperturbed ground-truth EDR mask (`build_edr_mask`):** Computed **once per snapshot from the unperturbed magnetic field** `(Bx, Bz)`: the midplane flux function $\psi_{\rm mid}(x) = \int_0^x B_z\,dx$ (averaged over the 3 central rows) locates the unique topological X-point minimum $x_X \in [0.2 L_x, 0.8 L_x]$ with parabolic sub-cell refinement, and $\psi_z(z) = -\int B_x(x_X, z')\,dz'$ locates the neutral-sheet maximum $z_X$. The primary ground-truth EDR mask (`geom_box`) is the fixed electron-scale box $|x - x_X| \le 4.0\,d_e, |z - z_X| \le 1.5\,d_e$ (area $24.0\,d_e^2$, 96 cells), using **zero $E'$, $J$, $P_e$, or MFT information**. This exact mask is held strictly invariant across all smoothing, noise, tilt, $d_{\rm sc}$, and $\epsilon_B$ sensitivities.
- **Mask cross-checks:** Tighter (`2.5 x 1.0 d_e`, $10\,d_e^2$) and wider (`6.0 x 2.0 d_e`, $48\,d_e^2$) boxes, a non-$E'$ electron current-layer mask (`j_e_sheet`), and frozen unperturbed `fixed_EpM` masks ($|E'_{e,M}| \ge 0.2, 0.3, 0.5\max$ computed once from clean $\sigma_{\rm ref}=0.5\,d_e$ fields).
- **Synthetic measurement noise (`prepare_fields`):** Independent zero-mean Gaussian noise is drawn per grid cell ($\Delta x = \Delta z = 0.5\,d_e$) with standard deviations scaled by `noise_frac` ($n_f$): $\sigma_E = 0.2\,n_f B_0 v_{A0}$, $\sigma_B = 0.02\,n_f B_0$, $\sigma_{u_e} = 0.5\,n_f v_{A0}$, $\sigma_{u_i} = 0.1\,n_f v_{A0}$, and $\sigma_{P_e} = 0.05\,n_f p_{\rm ref}$ (where $p_{\rm ref} = \text{median}(\text{Tr}\,\mathbf{P}_e/3)$). We evaluate both **`noise_order="after"`** (noise added *after* Gaussian smoothing of width $\sigma$, leaving unfiltered cell-scale noise) and **`noise_order="before"`** (noise added *before* 2D Gaussian smoothing of width $\sigma$, which attenuates white-noise RMS by `0.289x` at $\sigma=0.5\,d_e$ and `0.150x` at $\sigma=1.0\,d_e$).
- **Diagnostics & virtual crossings:** Agyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$, unit-tested against Swisdak 2016 Eqs. 7, 8, 10, 11 + rotation invariance to $<10^{-12}$); $D_e = \mathbf{J}\cdot\mathbf{E}'_e / (0.1 B_0^2 v_{A0}/d_e)$; reversing $u_{eL}$; $|\mathbf{u}_e - \mathbf{E}\times\mathbf{B}/B^2|/v_{A0}$ (`uediff`); MFT (`mft_bidir`, 4-sc/3-pt `mft_div_ion_sc` at $d_{\rm sc}=4\,d_e$, quadrupole `mft_quad_sc`, and joint `mft_div_and_De`). Main sweep and `time_sweep` use `n_pos=250`, `n_neg_exh=180` ($|x-x_X|\ge 3\,d_i$), and `n_neg_ctrl=120` per same-$B_g$ control (`n_neg=660`, seed `101`); `time_pooled` pools $K$ active snapshots with $120K$ non-duplicated control trajectories; sensitivity and `noise_filtering` sweeps use `n_pos=150, n_neg_exh=100, n_neg_ctrl=75`.

---

## 4. Analytical Scaling Laws (`analytic_bounds.py`, `analytic_checks.json`)

All 6 exact closed-form checks pass on a 1D non-reconnecting force-free sheet $\mathbf{B}=(B_0\tanh(z/\delta), B_g, 0)$, $\mathbf{E}=(0,\delta E_M,0)$, a 2D X-point, and discrete Gaussian filters:
1. **1D wave divergence blowup ($\epsilon_B = \eta B_0$):** $\max|\nabla\cdot\mathbf{U}_\psi|/f_{ce} = \frac{2\pi|\delta E_M|}{B_0\delta\,\eta^2\sqrt{1+b_g^2}}$ (16 points over $b_g\in\{0,1,2,4\}$, $\eta\in\{0.02,0.05,0.10,0.20\}$; **max rel err $= 2.50\times 10^{-5}$**).
2. **LMN-tilt guide-field leakage (rotation $\theta$ about $\hat L$):** $B_{N'} = B_g\sin\theta$, $\delta E_{M'} = \delta E_M\cos\theta$ give $|U_{\psi,L'}|_{\max} = \delta E_{M'}/B_{N'}$ and $|U_{\psi,N'}|_{\max} = \delta E_{M'}/(2B_{N'})$ ($B_{N'}\le B_0$) or $\delta E_{M'} B_0/(B_0^2+B_{N'}^2)$ ($B_{N'}>B_0$) (**max rel err $= 7.66\times 10^{-8}$**).
3. **Galilean non-invariance of Qi+22 Eq. (2):** Subtracting $\mathbf{v}_{ip}$ leaves residual $-(\mathbf{V}_{0p}\cdot\hat{\mathbf{b}}_p)\hat{\mathbf{b}}_p$ (`norm = 0.8433`), whereas ion-frame $\mathbf{E}_{\rm ion} = \mathbf{E}+\mathbf{u}_i\times\mathbf{B}$ gives **`0.0`**.
4. **2D X-point quadrupolar divergence:** $\nabla\cdot\mathbf{U}_\psi = E_M(b_L+b_N)(B_L^2-B_N^2)/(B_L^2+B_N^2)^2$ (**median rel err $= 1.95\times 10^{-4}$**).
5. **Finite $d_{\rm sc}$ attenuation:** Across a $\delta=1\,d_e$ sheet ($b_n=0.1$), 3-point $|\nabla\cdot\mathbf{U}_\psi|$ drops `1.498 → 0.0018` for $d_{\rm sc}/d_e = 0.5\text{–}120$ (ratio $20 \to 120\,d_e$ is `0.0721`).
6. **1D vs. 2D Gaussian white-noise RMS attenuation:** Exact discrete impulse-response norms verify $\alpha_{\rm 2D}(\sigma/\Delta x) = [\alpha_{\rm 1D}(\sigma/\Delta x)]^2$ to **max err $= 1.11\times 10^{-16}$** ($\Delta x = 0.5\,d_e$: $\alpha_{\rm 1D} = 0.5312, 0.3756$ vs. $\alpha_{\rm 2D} = 0.2821, 0.1411$ at $\sigma = 0.5, 1.0\,d_e$, matching the continuum limits $(4\pi)^{-d/4}(\Delta x/\sigma)^{d/2}$ and 2D/1D Monte Carlo checks).

---

## 5. Quantitative Benchmark Results (`benchmark_results.json`)

![EDR detection vs guide field](fig1_auroc_vs_bg.png)

### 5.1 Peak-$E_R$ Main Sweep AUROC (100% Same-$B_g$ Matched Pool, Fixed `geom_box` $24\,d_e^2$, $\sigma=0.5\,d_e, d_{\rm sc}=4\,d_e, \epsilon_B=0$)

| Run ($t_{\rm snap}$, $E_R$) | $\sqrt{Q}$ | $D_{ng}$ | $A\emptyset_e$ | $D_e$ | $u_{eL}$ rev | MFT bi | MFT divI | MFT quad | Joint | $\|\Delta u_e\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg05` (14.0, 0.088) | **1.000** | 1.000 | 0.974 | **1.000** | 0.306 | 0.961 | 0.990 | 0.989 | **1.000** | 0.554 |
| `ff_bg1` (14.0, 0.094) | 0.809 | 0.801 | 0.876 | 0.983 | 0.226 | 0.904 | 0.944 | 0.928 | **0.984** | 0.319 |
| `ff_bg2` (20.0, 0.061) | 0.655 | 0.650 | 0.685 | 0.973 | 0.386 | 0.915 | 0.885 | 0.900 | **0.974** | 0.652 |
| `ff_bg4` (16.0, 0.056) | 0.592 | 0.590 | 0.352 | **0.994** | 0.618 | 0.891 | 0.870 | 0.908 | 0.990 | 0.992 |
| `ha_bg2` (20.0, 0.116) | 0.994 | 0.993 | 0.759 | 0.998 | 0.861 | 0.982 | 0.979 | 0.980 | **0.999** | 1.000 |
| `ha_bg4` (22.0, 0.113) | 0.965 | 0.964 | 0.839 | 0.997 | 0.812 | 0.965 | 0.959 | 0.965 | **0.998** | 1.000 |

### 5.2 Exhaust-Only vs. Matched-Pool Paired Bootstrap 95% CIs (Peak-$E_R$ Snapshot, Raw $\epsilon_B=0$ & Regularized $\epsilon_B=0.05\,B_0$)

| Run | Exhaust only: $\sqrt{Q}$ / $A\emptyset_e$ / $D_e$ / divI | Matched raw: MFT bi $-\sqrt{Q}$ | Matched raw: MFT divI $-\sqrt{Q}$ | Matched raw: quad $-$ divI | Matched $\epsilon_B=0.05$: MFT divI $-\sqrt{Q}$ |
|---|---|---|---|---|---|
| `ff_bg05` | 1.000 / 0.998 / 1.000 / 1.000 | $-0.039\,[-0.058,-0.026]$ | $-0.009\,[-0.015,-0.005]$ | $-0.002\,[-0.006,+0.003]$ | $-0.000\,[-0.001,+0.000]$ |
| `ff_bg1` | 0.707 / 0.980 / 0.944 / 0.940 | $+0.095\,[+0.065,+0.130]$ | $+0.135\,[+0.101,+0.166]$ | $-0.016\,[-0.027,-0.006]$ | $+0.182\,[+0.155,+0.209]$ |
| `ff_bg2` | 0.814 / 0.848 / 0.996 / 0.999 | $+0.261\,[+0.224,+0.295]$ | $+0.230\,[+0.189,+0.266]$ | $+0.015\,[+0.002,+0.030]$ | $+0.341\,[+0.306,+0.376]$ |
| `ff_bg4` | 0.754 / 0.341 / 1.000 / 0.998 | $+0.299\,[+0.253,+0.342]$ | $+0.278\,[+0.229,+0.316]$ | $+0.038\,[+0.021,+0.055]$ | $+0.399\,[+0.358,+0.444]$ |
| `ha_bg2` | 0.985 / 0.372 / 0.997 / 1.000 | $-0.012\,[-0.020,-0.004]$ | $-0.015\,[-0.023,-0.007]$ | $+0.001\,[-0.005,+0.008]$ | $+0.006\,[+0.003,+0.010]$ |
| `ha_bg4` | 1.000 / 0.768 / 0.998 / 1.000 | $+0.000\,[-0.014,+0.015]$ | $-0.006\,[-0.021,+0.008]$ | $+0.006\,[-0.003,+0.015]$ | $+0.035\,[+0.025,+0.046]$ |

**Cross-$B_g$ control ablation on `ff_bg4`:** Replacing same-$B_g$ `ctrl_shear_bg4` and `ctrl_thin_bg4` with $B_g/B_0 = 2$ controls lowers `ff_bg4` $\sqrt{Q}$ AUROC from **0.592** to **0.504** (`0.389 → 0.177` vs. shear, `0.346 → 0.073` vs. thin), confirming that mismatched-$B_g$ controls exaggerate the agyrotropy penalty while the matched-$B_g$ force-free trend remains real.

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

### 5.4 Snapshot-Time Dependence Across All Four Force-Free Guide Fields (`fig5_time_sweep.png`)

![Snapshot-time dependence across all force-free guide fields](fig5_time_sweep.png)

Evaluating **every active-reconnection snapshot** ($t\Omega_{ci} \ge 8$, plus $t=6$ onset in `benchmark_results.json`) across all four force-free runs with identical fixed `geom_box` masks ($24\,d_e^2$) and strictly same-$B_g$ controls (`n_pos=250, n_neg=660`, seed `101`) reveals substantial temporal evolution driven by finite-box flux depletion: as reconnecting flux is consumed, upstream $B_{x,\rm up}/B_0$ drops (`0.79 → 0.54` in `ff_bg05`, `0.78 → 0.59` in `ff_bg1`, `0.78 → 0.59` in `ff_bg2`, `0.79 → 0.64` in `ff_bg4`), raising the local guide-field ratio $B_y/B_{x,\rm up}$ (`2.74 → 3.43` in `ff_bg2`) and weakening peak electron current $|J_{e,M}|$ (`0.48 → 0.31` in `ff_bg2`; `0.51 → 0.25` in `ff_bg1`), which reduces EDR $\sqrt{Q}$ even while $E_R$ remains near plateau.

**Time-pooled active-reconnection AUROC ($t\Omega_{ci} \ge 8$, non-duplicated control pool; `ER >= 0.025` subset agrees within $\le 0.019$):**

| Run ($K$ snaps) | $\sqrt{Q}$ (min–max) | $A\emptyset_e$ | $D_e$ | Raw MFT bi / divI / quad | Raw $\Delta(\text{divI}-\sqrt{Q})$ [95% CI] | Reg. $\epsilon_B=0.05$ bi / divI / quad | Reg. $\Delta(\text{divI}-\sqrt{Q})$ [95% CI] | Exhaust $\sqrt{Q}$ / $A\emptyset_e$ |
|---|---:|---:|---:|---:|---|---:|---|---:|
| `ff_bg05` ($K=7$) | **0.972** (`0.883–1.000`) | 0.876 | 0.997 | 0.954 / 0.972 / 0.972 | $+0.000\,[-0.005,+0.006]$ | 0.955 / 0.996 / 0.997 | $+0.024\,[+0.020,+0.030]$ | 0.965 / 0.970 |
| `ff_bg1` ($K=5$) | **0.835** (`0.509–0.971`) | 0.774 | 0.982 | 0.900 / 0.938 / 0.924 | $+0.102\,[+0.087,+0.118]$ | 0.931 / 0.983 / 0.984 | $+0.148\,[+0.134,+0.163]$ | 0.837 / 0.895 |
| `ff_bg2` ($K=8$) | **0.753** (`0.473–0.953`) | 0.568 | 0.976 | 0.890 / 0.871 / 0.886 | $+0.118\,[+0.105,+0.130]$ | 0.948 / 0.986 / 0.983 | $+0.233\,[+0.220,+0.244]$ | 0.858 / 0.787 |
| `ff_bg4` ($K=9$) | **0.562** (`0.412–0.725`) | 0.362 | 0.974 | 0.853 / 0.807 / 0.837 | $+0.245\,[+0.230,+0.261]$ | 0.896 / 0.958 / 0.954 | $+0.396\,[+0.384,+0.408]$ | 0.808 / 0.449 |

**Per-snapshot AUROC across all four force-free guide fields ($t\Omega_{ci} \ge 8$, matched same-$B_g$ pool; bold $t$ = peak-$E_R$ snapshot):**

| Run | $t\Omega_{ci}$ | $E_R$ | $B_{x,\rm up}/B_0$ | $B_y/B_{x,\rm up}$ | $|J_{e,M}|$ | $\sqrt{Q}$ | $A\emptyset_e$ | $D_e$ | Raw bi | Raw divI | Raw quad | Reg05 divI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg05` | 8.0 | 0.027 | 0.79 | 1.15 | 0.50 | 0.998 | 0.919 | 0.995 | 0.898 | 0.885 | 0.904 | 0.978 |
| `ff_bg05` | 10.0 | 0.050 | 0.77 | 1.14 | 0.45 | 0.999 | 0.969 | 1.000 | 0.940 | 0.973 | 0.968 | 1.000 |
| `ff_bg05` | 12.0 | 0.059 | 0.71 | 1.14 | 0.48 | 0.980 | 0.924 | 0.987 | 0.954 | 0.966 | 0.963 | 0.981 |
| `ff_bg05` | **14.0** | **0.088** | 0.69 | 1.12 | 0.40 | **1.000** | 0.974 | 1.000 | 0.961 | 0.990 | 0.989 | 1.000 |
| `ff_bg05` | 16.0 | 0.077 | 0.63 | 1.16 | 0.33 | 1.000 | 0.909 | 1.000 | 0.989 | 0.990 | 0.988 | 1.000 |
| `ff_bg05` | 18.0 | 0.080 | 0.59 | 1.21 | 0.31 | 0.996 | 0.819 | 1.000 | 0.952 | 0.992 | 0.987 | 1.000 |
| `ff_bg05` | 20.0 | 0.076 | 0.54 | 1.25 | 0.31 | 0.883 | 0.631 | 0.995 | 0.971 | 0.988 | 0.990 | 0.999 |
| `ff_bg1` | 8.0 | 0.045 | 0.78 | 1.62 | 0.47 | 0.966 | 0.718 | 1.000 | 0.877 | 0.963 | 0.953 | 0.999 |
| `ff_bg1` | 10.0 | 0.039 | 0.76 | 1.65 | 0.51 | 0.967 | 0.931 | 0.993 | 0.915 | 0.928 | 0.888 | 0.988 |
| `ff_bg1` | 12.0 | 0.068 | 0.72 | 1.68 | 0.43 | 0.971 | 0.945 | 0.992 | 0.926 | 0.931 | 0.931 | 0.984 |
| `ff_bg1` | **14.0** | **0.094** | 0.66 | 1.77 | 0.34 | **0.809** | 0.876 | 0.983 | 0.904 | 0.944 | 0.928 | 0.991 |
| `ff_bg1` | 16.0 | 0.068 | 0.59 | 1.91 | 0.25 | 0.509 | 0.466 | 0.948 | 0.871 | 0.922 | 0.899 | 0.983 |
| `ff_bg2` | 8.0 | 0.043 | 0.78 | 2.74 | 0.48 | 0.774 | 0.618 | 0.920 | 0.812 | 0.774 | 0.811 | 0.921 |
| `ff_bg2` | 10.0 | 0.059 | 0.76 | 2.81 | 0.44 | **0.953** | 0.600 | 0.996 | 0.885 | 0.844 | 0.872 | 0.992 |
| `ff_bg2` | 12.0 | 0.052 | 0.74 | 2.86 | 0.45 | **0.927** | 0.545 | 0.981 | 0.900 | 0.877 | 0.901 | 0.994 |
| `ff_bg2` | 14.0 | 0.049 | 0.72 | 2.94 | 0.40 | 0.864 | 0.688 | 0.981 | 0.880 | 0.844 | 0.882 | 0.985 |
| `ff_bg2` | 16.0 | 0.055 | 0.69 | 3.04 | 0.42 | 0.763 | 0.483 | 0.997 | 0.936 | 0.910 | 0.914 | 0.999 |
| `ff_bg2` | 18.0 | 0.054 | 0.66 | 3.11 | 0.39 | 0.785 | 0.419 | 0.994 | 0.922 | 0.907 | 0.919 | 0.997 |
| `ff_bg2` | **20.0** | **0.061** | 0.63 | 3.25 | 0.37 | **0.655** | 0.685 | 0.973 | 0.915 | 0.885 | 0.900 | 0.996 |
| `ff_bg2` | 22.0 | 0.055 | 0.59 | 3.43 | 0.31 | 0.473 | 0.497 | 0.968 | 0.912 | 0.874 | 0.886 | 0.995 |
| `ff_bg4` | 8.0 | 0.014 | 0.79 | 5.13 | 0.49 | 0.484 | 0.313 | 0.954 | 0.794 | 0.725 | 0.751 | 0.906 |
| `ff_bg4` | 10.0 | 0.031 | 0.78 | 5.22 | 0.52 | 0.446 | 0.389 | 0.986 | 0.839 | 0.789 | 0.825 | 0.961 |
| `ff_bg4` | 12.0 | 0.026 | 0.76 | 5.31 | 0.53 | 0.490 | 0.391 | 0.972 | 0.823 | 0.735 | 0.778 | 0.949 |
| `ff_bg4` | 14.0 | 0.022 | 0.75 | 5.37 | 0.49 | 0.668 | 0.339 | 0.945 | 0.821 | 0.710 | 0.762 | 0.923 |
| `ff_bg4` | **16.0** | **0.056** | 0.75 | 5.42 | 0.53 | **0.592** | 0.352 | 0.994 | 0.891 | 0.870 | 0.908 | 0.991 |
| `ff_bg4` | 18.0 | 0.052 | 0.74 | 5.48 | 0.50 | 0.725 | 0.356 | 0.991 | 0.863 | 0.855 | 0.904 | 0.988 |
| `ff_bg4` | 20.0 | 0.036 | 0.71 | 5.64 | 0.49 | 0.654 | 0.397 | 0.961 | 0.838 | 0.754 | 0.823 | 0.972 |
| `ff_bg4` | 22.0 | 0.038 | 0.69 | 5.86 | 0.47 | 0.412 | 0.299 | 0.992 | 0.840 | 0.834 | 0.886 | 0.983 |
| `ff_bg4` | 24.0 | 0.037 | 0.64 | 6.25 | 0.44 | 0.559 | 0.461 | 0.962 | 0.839 | 0.766 | 0.826 | 0.971 |

**Key conclusions from the full snapshot-time sweep:**
- **Monotonicity & flux-depletion control:** Monotonic decline holds on the time-pooled active ensemble (`0.972 → 0.835 → 0.753 → 0.562`), at peak-$E_R$ (`1.000 → 0.809 → 0.655 → 0.592`), at matched early times ($t = 8, 10, 12$), and when comparing runs at **matched upstream flux depletion** $B_{x,\rm up}/B_0$ (removing the faster reconnection clock at lower $B_g$: at $B_{x,\rm up}/B_0 \approx 0.77$: `0.999 → 0.966 → 0.953 → 0.490`; at $\approx 0.72$: `0.980 → 0.971 → 0.864 → 0.654`; at $\approx 0.65$: `1.000 → 0.809 → 0.785 → 0.559`), and the weak-to-strong drop (`ff_bg05` vs `ff_bg4`) holds at every snapshot (`min 0.883 > max 0.725`). However, across arbitrary single-snapshot choices or fixed late times ($t = 14, 16$), ordering between $B_g/B_0 = 1$ and $2$ is **not** strictly monotonic (`ff_bg2` at undepleted $t=10, 12$ gives `0.953, 0.927`, above depleted `ff_bg1` at $t=14, 16$: `0.809, 0.509`).
- **MFT vs. $\sqrt{Q}$:** Raw MFT ($\epsilon_B=0$) beats $\sqrt{Q}$ at **9/9** active snapshots of `ff_bg4` (all 95% CIs positive except a marginal raw `divI - sqQ = +0.042 [-0.003, +0.084]` at the low-$E_R=0.022$ dip $t=14$), but at `ff_bg2` raw MFT beats $\sqrt{Q}$ only at later snapshots $t=16\text{–}22$ (`+0.122 to +0.439`) and **loses** at $t=10, 12$ (`-0.109 to -0.026`). Regularized 4-sc MFT divergence ($\epsilon_B=0.05\,B_0$) and $D_e$ beat $\sqrt{Q}$ at **every** active snapshot ($t\ge 8$) at both $B_g/B_0 = 2$ (`8/8`) and $B_g/B_0 = 4$ (`9/9`).
- **Operational low-FPR separation (`TPR@5%FPR` on `time_pooled` $t\ge 8$):** Across $B_g/B_0 = 0.5, 1, 2, 4$, $\sqrt{Q}$ `TPR@5%FPR` falls **0.931 $\to$ 0.474 $\to$ 0.251 $\to$ 0.025** ($A\emptyset_e$: **0.416 $\to$ 0.001**) and raw MFT also drops sharply due to non-reconnecting control spikes (`raw_divI`: **0.844 $\to$ 0.585 $\to$ 0.267 $\to$ 0.107**; `raw_bi`: **0.793 $\to$ 0.167**), whereas $D_e$ (**0.991 $\to$ 0.943 $\to$ 0.865 $\to$ 0.864**) and regularized 4-sc MFT divergence (**0.999 $\to$ 0.983 $\to$ 0.932 $\to$ 0.719**) retain high detection rates at 5% FPR.

### 5.5 Filtered vs. Unfiltered Noise Sensitivity (`fig6_noise_filtering.png`)

![Filtered vs unfiltered noise sensitivity at Bg=4](fig6_noise_filtering.png)

In our baseline noise test (`noise_order="after"`), independent per-cell Gaussian noise is added **after** Gaussian smoothing of width $\sigma$, so cell-scale noise is never filtered. Adding the identical noise realization **before** 2D Gaussian smoothing (`noise_order="before"`) attenuates white-noise RMS on our $\Delta x = 0.5\,d_e$ grid by a measured factor **`0.289`** ($3.46\times$ reduction) at $\sigma = 0.5\,d_e$ and **`0.150`** ($6.68\times$ reduction) at $\sigma = 1.0\,d_e$. Thus, the governing parameter is the post-filtering electric-field RMS relative to the reconnection electric field, $\sigma_{E,\rm eff} / E_R$ (for `ff_bg4`, $E_R = 0.0558\,B_0 v_{A0}$, so `noise=0.5` has raw $\sigma_{E,\rm raw} = 0.10\,B_0 v_{A0} = 1.79\,E_R$, dropping to $0.52\,E_R$ at $\sigma=0.5\,d_e$ and $0.27\,E_R$ at $\sigma=1.0\,d_e$).

**`ff_bg4` ($t = 16.03$, fixed $24\,d_e^2$ mask, `n_pos=150, n_neg_exh=100, n_neg_ctrl=75`, seed `404`):**

| $\sigma$ [$d_e$] | Noise order | $\epsilon_B/B_0$ | `noise` | Matched: $\sqrt{Q}$ | Matched: $D_e$ | Matched: MFT bi | Matched: MFT divI | Matched: MFT quad | Matched: Joint | Exhaust: $D_e$ / bi / divI |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.5 | `after` (unfiltered) | 0.00 | 0.0 | 0.572 | 0.993 | 0.893 | 0.884 | 0.914 | 0.989 | 1.000 / 0.962 / 0.992 |
| 0.5 | `after` (unfiltered) | 0.00 | 0.5 | 0.589 | **0.625** | **0.495** | **0.410** | **0.417** | **0.461** | 0.643 / 0.498 / 0.667 |
| 0.5 | `after` (unfiltered) | 0.00 | 1.0 | 0.604 | 0.449 | 0.464 | 0.415 | 0.377 | 0.419 | 0.442 / 0.475 / 0.617 |
| 0.5 | `before` (2D filtered) | 0.00 | 0.5 | 0.559 | **0.804** | **0.606** | **0.558** | **0.583** | **0.747** | 0.764 / 0.633 / 0.861 |
| 0.5 | `before` (2D filtered) | 0.05 | 0.5 | 0.559 | 0.804 | 0.694 | 0.717 | 0.719 | 0.760 | 0.764 / 0.323 / 0.607 |
| 0.5 | `before` (2D filtered) | 0.00 | 1.0 | 0.582 | 0.637 | 0.391 | 0.306 | 0.314 | 0.404 | 0.584 / 0.341 / 0.537 |
| 1.0 | `after` (unfiltered) | 0.00 | 0.0 | 0.317 | 0.996 | 0.929 | 0.893 | 0.922 | 0.995 | 1.000 / 0.992 / 1.000 |
| 1.0 | `after` (unfiltered) | 0.00 | 0.5 | 0.392 | **0.647** | **0.551** | **0.448** | **0.442** | **0.523** | **0.676 / 0.619 / 0.747** |
| 1.0 | `before` (2D filtered) | 0.00 | 0.5 | **0.294** | **0.953** | **0.836** | **0.783** | **0.812** | **0.956** | **0.964 / 0.979 / 0.991** |
| 1.0 | `before` (2D filtered) | 0.05 | 0.5 | 0.294 | **0.953** | **0.943** | **0.972** | **0.962** | **0.978** | 0.964 / 0.870 / 0.997 |
| 1.0 | `before` (2D filtered) | 0.00 | 1.0 | 0.288 | 0.801 | 0.700 | 0.622 | 0.640 | 0.805 | 0.744 / 0.856 / 0.896 |
| 1.0 | `before` (2D filtered) | 0.05 | 1.0 | 0.288 | 0.801 | 0.777 | 0.801 | 0.795 | 0.851 | 0.744 / 0.503 / 0.785 |
| 1.0 | `before` (2D filtered) | 0.00 | 2.0 | 0.287 | 0.591 | 0.470 | 0.457 | 0.482 | 0.527 | 0.493 / 0.485 / 0.703 |

(`ff_bg2` shows the same behavior: at $\sigma=1.0\,d_e$, `noise=0.5` added `before` smoothing gives matched `De=0.946, bi=0.850, divI=0.809, quad=0.831`, rising to `0.940, 0.985, 0.968` with $\epsilon_B=0.05$, and exhaust-only `0.998, 0.967, 0.985`, vs. `0.585, 0.533, 0.381, 0.413` when added `after`. Critically, at operational **5% FPR** against matched `bg4` controls under `noise=0.5` and $\sigma=1.0\,d_e$ pre-filtering, **unregularized** MFT still achieves only `TPR@5%FPR = 0.113` (`bi`), `0.107` (`divI`), `0.167` (`quad`) and `pubFPR = 0.51` (`divI`), because $1/B_p^2$ amplifies residual filtered noise on wave/shear sheets; combining **both** $\sigma=1.0\,d_e$ pre-filtering **and** $\epsilon_B=0.05\,B_0$ regularization lifts matched `TPR@5%FPR` to **0.780 / 0.767 / 0.807** [above `De = 0.687`], with `pubFPR = 0.00` and `pubTPR = 0.30`.)

**Caveat on 2D vs. 1D filtering:** As verified in Analytic Check 6 (`analytic_bounds.py`), 2D spatial Gaussian smoothing over the simulation plane satisfies $\alpha_{\rm 2D} = \alpha_{\rm 1D}^2$ (`0.2821` and `0.1411` exact on periodic grids; `0.289` and `0.150` on our finite `nearest`-z grid at $\sigma=0.5, 1.0\,d_e$), whereas 1D temporal low-pass filtering along a single spacecraft trajectory achieves only $\alpha_{\rm 1D} = 0.5312$ (`1.88x`) and $0.3756$ (`2.66x`)—intermediate between our `after` and `before` cases. In all regimes, electric-field diagnostics survive when post-filtering $\sigma_{E,\rm eff} \ll E_R$ and collapse once $\sigma_{E,\rm eff} \gtrsim E_R$.

### 5.6 Other Sensitivities with Fixed Unperturbed Mask & Negative Breakdown (`fig2`, `fig3`)

![Sensitivities at Bg=4](fig2_sensitivities_bg4.png)
![Negative breakdown heatmap](fig3_neg_breakdown.png)

- **Mask-definition robustness (`ff_bg4`, matched `bg4` pool, $\sigma=0.5\,d_e, \epsilon_B=0$):** Every non-$E'$ and frozen unperturbed mask preserves the ranking (`De`, `Joint` $\approx 0.95\text{–}1.00$ $>$ `mft_quad_sc`, `mft_bidir`, `mft_div_ion_sc` $\approx 0.74\text{–}0.93$ $\gg$ $\sqrt{Q} \approx 0.46\text{–}0.60$, $A\emptyset_e \approx 0.36\text{–}0.54$):
  - `geom_box 2.5x1.0` ($10.0\,d_e^2$): $\sqrt{Q}=0.483$, $D_e=1.000$, `bi=0.902`, `divI=0.903`, `quad=0.930`, `Joint=0.997`.
  - `geom_box 4.0x1.5` ($24.0\,d_e^2$): $\sqrt{Q}=0.524$, $D_e=0.994$, `bi=0.896`, `divI=0.889`, `quad=0.902`, `Joint=0.993`.
  - `geom_box 6.0x2.0` ($48.0\,d_e^2$): $\sqrt{Q}=0.539$, $D_e=0.990$, `bi=0.861`, `divI=0.832`, `quad=0.832`, `Joint=0.978`.
  - `je_sheet 0.5` ($49.5\,d_e^2$, non-$E'$): $\sqrt{Q}=0.455$, $D_e=0.982$, `bi=0.852`, `divI=0.754`, `quad=0.741`, `Joint=0.946`.
  - `fixed_EpM 0.2 / 0.3 / 0.5` ($106.5 / 61.8 / 16.8\,d_e^2$, frozen unperturbed): $\sqrt{Q}=0.594 / 0.592 / 0.601$, $D_e=0.973 / 0.985 / 0.999$, `bi=0.879 / 0.900 / 0.904`, `divI=0.797 / 0.821 / 0.867`, `quad=0.832 / 0.869 / 0.903`.
- **Spatial smoothing (`ff_bg4`, strictly fixed mask, $\sigma = 0 \to 0.25 \to 0.5 \to 1.0\,d_e$):**
  - Fixed `geom_box` ($24.0\,d_e^2$): $\sqrt{Q}$ collapses **`0.878 → 0.811 → 0.557 → 0.322`** (`Aphi`: `0.449 → 0.359`), while $D_e$ (`0.996 → 0.996`), `mft_bidir` (`0.855 → 0.932`), `mft_div_ion_sc` (`0.828 → 0.907`), and `mft_quad_sc` (`0.882 → 0.927`) hold or improve.
  - Frozen `fixed_EpM` ($106.5\,d_e^2$): $\sqrt{Q}$ collapses **`0.762 → 0.698 → 0.549 → 0.333`**.
- **LMN tilt (`ff_bg4`, $\sigma_\theta = 0 \to 2 \to 5 \to 10 \to 20^\circ$):** `mft_bidir` drops `0.920 → 0.864 → 0.802 → 0.759 → 0.780`, `mft_div_ion_sc` drops `0.901 → 0.874 → 0.832 → 0.761 → 0.703` (`pubTPR: 0.99 → 0.45 → 0.19 → 0.07 → 0.02`), while frame-invariant $\sqrt{Q}$ (`0.551`) and $D_e$ (`0.997`) are unaffected.
- **Separation $d_{\rm sc}$ (`ff_bg4`, `1 → 2 → 4 → 8 → 16 d_e`):** `mft_div_ion_sc` `pubTPR` drops **`1.00 → 1.00 → 0.97 → 0.53 → 0.03`** (AUROC `0.863 → 0.874 → 0.871 → 0.837 → 0.671`).
- **Crossing angle (`ff_bg4`):** Horizontal crossings keep `De=0.973`, `bi=0.851`, `divI=0.702`, $\sqrt{Q}=0.683$.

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
2. **Finite-box flux depletion & equilibrium sensitivity:** Conducting-wall $L_z = 8\,d_i$ flux depletion drives temporal decline of $\sqrt{Q}$ within individual force-free runs (so single-snapshot monotonicity and raw-MFT advantage at $B_g/B_0 = 2$ depend on snapshot time), and in higher-$E_R$ Harris sheets (`ha_bg2`, `ha_bg4`, $n_b/n_0=0.2$) $\sqrt{Q}$ remains `0.965–0.994`.
3. **2D spatial vs. 1D spacecraft noise filtering:** Pre-smoothing noise in 2D (`noise_order="before"`) achieves stronger white-noise suppression (`6.7x` at $\sigma=1.0\,d_e$) than 1D along-track spacecraft filtering.
4. **Small 4-event MMS sample:** Confirms agyrotropy suppression, `120.8 d_e` attenuation, and turbulent background FPR on 4 benchmark intervals, but does not measure catalog-level TPR/FPR across a large strong-$B_g$ spacecraft sample.

**Exact reproduction commands (from inside this directory):**
```bash
# 1. Compile and run all 22 PIC simulations (writes snapshots to ./runs/)
bash run_all_pic.sh runs 2

# 2. Verify Swisdak (2016) unit tests and 5 exact analytical scaling laws
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analyze_pic.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analytic_bounds.py

# 3. Run full fixed-mask, same-Bg ROC benchmark (produces benchmark_results.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run_benchmark.py --base runs --out benchmark_results.json

# 4. Regenerate all 6 figures (fig1..fig6.png)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 make_figures.py
```
(Re-running `analyze_mms.py` additionally requires the public LASP MMS L2 burst CDFs for the 4 events and `cdflib`.)
