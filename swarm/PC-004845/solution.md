# PC-004845: Identifying Electron Diffusion Regions in Low-Shear (Strong-Guide-Field) Reconnection

**Recommended verdict (pending independent verification):** `partial` (complete, reproducible 2D3V EM-PIC virtual-spacecraft ROC benchmark + 5 verified analytical scaling laws + 4-event real MMS1–4 burst-mode cross-check; conservative `partial` because simulations are symmetric 2D3V at $m_i/m_e = 25$–$100$ without 3D/asymmetric turbulence and the MMS check covers 4 events rather than a large strong-guide-field catalog).

---

## 1. Direct Answer

For crossings with $B_g/B_0 > 1$, **no single unregularized signature wins universally across all negative-control types**, and **unregularized Magnetic Flux Transport (MFT) is *not* automatically superior to nongyrotropy**:

1. **Standard agyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$) collapses in strong guide field** as soon as either thin non-reconnecting sheets, finite spatial smoothing ($\sigma \gtrsim 0.5\,d_e$), or higher mass ratio ($m_i/m_e = 25 \to 100$) are present:
   - Against the combined force-free pool (`exhaust + eq + wave + shear* + thin*`, $m_i/m_e=25, \sigma=0.5\,d_e$), $\sqrt{Q}$ AUROC falls from **0.978** ($B_g/B_0=0.5$) $\to$ **0.862** ($1$) $\to$ **0.794** ($2$) $\to$ **0.578** ($4$), while $A\emptyset_e$ drops faster (**0.970 $\to$ 0.923 $\to$ 0.561 $\to$ 0.409**) because it omits parallel–perpendicular pressure shear ($P_{12}, P_{13}$).
   - **Matched-$B_g$ caveat (disclosed explicitly):** When cross-$B_g$ `ctrl_shear_bg2` and `ctrl_thin_bg2` are removed from `ff_bg4` (`strict_matched`: `exhaust + eq_bg4 + wave_bg4` only), $\sqrt{Q}$ remains **0.863** at $m_i/m_e=25, \sigma=0.5\,d_e$ — showing that *thick* equilibrium/wave sheets do not kill $\sqrt{Q}$ alone; rather, **thin non-reconnecting sheets** (`ctrl_thin_bg2`: $\sqrt{Q}$ AUROC **0.45** at $B_g=2$, **0.04** at $B_g=4$), **spatial smoothing** (`ff_bg4`, $\sigma = 0 \to 0.5 \to 1.0\,d_e$: **0.909 $\to$ 0.541 $\to$ 0.348**), and **mass ratio** (`ff_bg2` $\to$ `conv_mi100_bg2` at $m_i/m_e=100$: **0.794 $\to$ 0.224**, with a heating caveat noted in Sec. 6) drive the collapse.
   - Real MMS burst data confirm the suppression: peak $\sqrt{Q} / D_{ng} / A\emptyset_e$ drops 3–5× from weak guide field (`2015-12-08`, $B_g/B_L=0.53$: **0.109 / 0.170 / 0.152**) to strong guide field (`2016-12-09`, $B_g/B_L=6.22$: **0.022 / 0.035 / 0.043**; `2015-09-08`, $B_g/B_L=2.25$: **0.036 / 0.053 / 0.074**).

2. **Electron-frame energy conversion ($D_e = \mathbf{J}\cdot\mathbf{E}'_e$) and reversing electron jets ($u_{eL}$):**
   - $D_e$ is the most consistently strong single-signature discriminator on clean low-noise PIC force-free crossings at $B_g/B_0 = 2, 4$ (AUROC **0.923, 0.891** combined; **0.931** strict matched at $B_g/B_0=4$; **0.993** at $m_i/m_e=100$), and degrades moderately under `noise=1.0` (**0.612** on `ff_bg4`) and in Harris sheets (`ha_bg2`: **0.701**, `ha_bg4`: **0.735**).
   - Reversing $u_{eL}$ fails on oblique/off-center crossings against exhaust alone (**0.235–0.58** across force-free runs; **0.45** at `ff_bg4` vs exhaust, **0.538** combined, `TPR@5%FPR = 0.000`).

3. **Do non-nongyrotropy MFT alternatives do better?** **Yes against exhaust, thin sheets, smoothing, and higher $m_i/m_e$ — *provided* $1/B_p^2$ is regularized and thresholds are re-calibrated for $B_g$; *no* for raw unregularized $|\nabla\cdot\mathbf{U}_\psi|/f_{ce}$ in wave/shear/noisy or wide-separation regimes.**
   - **Unregularized MFT ($\epsilon_B = 0$) at published Qi et al. (2022) thresholds ($|\mathbf{U}_\psi|\ge 0.5\,v_A$, $|\nabla\cdot\mathbf{U}_\psi|\ge 0.05\,f_{ce}$):**
     - $|\mathbf{U}_\psi| \ge 0.5\,v_{A0}$ misses **74–80%** of strong-guide-field force-free EDRs (`pubTPR = 0.26` at $B_g=2$, `0.20` at $B_g=4$, because guide field slows $E_R = 0.055 \to 0.039$).
     - Exact-grid $|\nabla\cdot\mathbf{U}_\psi| \ge 0.05\,f_{ce}$ hits `pubTPR = 0.96–0.98` but triggers massive false alarms (`pubFPR = 0.85` at $B_g=2$, `0.76` at $B_g=4$; `0.99` on `ctrl_shear_bg2`; `0.88–0.93` on `ctrl_wave`). 4-spacecraft smoothing ($d_{\rm sc}=4\,d_e$) cuts exhaust FPR to `0.11` ($B_g=2$) and `0.03` ($B_g=4$) while preserving `pubTPR = 0.84, 0.76`, though `ctrl_shear_bg2` remains `pubFPR = 1.00`.
     - At `ff_bg4`, raw `mft_bidir` beats $\sqrt{Q}$ by **$\Delta$AUROC = $+0.212$ $[+0.169, +0.250]$** combined (but **$-0.018$ $[-0.055, +0.017]$** strict matched), while raw `mft_div_ion_sc` is **$+0.042$ $[-0.001, +0.081]$** combined and **$-0.131$ $[-0.165, -0.092]$** strict matched.
   - **Targeted fixes derived from exact 1D/2D scaling laws:**
     1. **Regularize $B_p^2 \to B_p^2 + \epsilon_B^2$ ($\epsilon_B = 0.05\,B_0$):** Boosts `ff_bg2` AUROC for `mft_bidir` (**0.837 $\to$ 0.959**), `mft_div_ion_sc` (**0.744 $\to$ 0.959**, `pubTPR=0.79 / pubFPR=0.06`), and `mft_quad_sc` (**0.772 $\to$ 0.920**); boosts `ff_bg4` `mft_bidir` (**0.790 $\to$ 0.922**, `TPR@5%FPR: 0.064 → 0.500`), `mft_div_ion_sc` (**0.620 $\to$ 0.794**), and `mft_quad_sc` (**0.675 $\to$ 0.817**). **Crucial caveat:** fixed Qi+22 thresholds must be lowered when $\epsilon_B$ and $B_g$ increase, because `ff_bg4` medians drop below `0.5 v_A0` and `0.05 f_ce` (`med+ = 0.189, 0.032`, driving `pubTPR → 0.00` at the old fixed thresholds).
     2. **Quadrupole sign-aligned divergence `mft_quad_sc`** ($\max[(\nabla\cdot\mathbf{U}_{\psi,\rm ion}/f_{ce})(B_L^2-B_N^2)/B_p^2]$) outperforms unsigned `mft_div_ion_sc` across strong-$B_g$ sweeps: **$\Delta$AUROC = $+0.028$ $[+0.008, +0.045]$** (`ff_bg2`), **$+0.054$ $[+0.038, +0.075]$** (`ff_bg4` combined), **$+0.040$ $[+0.024, +0.059]$** (`ff_bg4` strict matched), **$+0.104$ $[+0.085, +0.125]$** (`ha_bg4` combined), and **$+0.145$ $[+0.118, +0.173]$** (`ha_bg4` strict matched).
     3. **Joint `MFT_div + D_e`** combines the robustness of MFT against thin sheets and smoothing with $D_e$'s immunity to shear/wave sheets: **0.909** (`ff_bg2`), **0.854** (`ff_bg4` combined; **0.915** strict matched), **0.993** (`conv_mi100_bg2`), beating $\sqrt{Q}$ by **$+0.276$ $[+0.241, +0.308]$** (`ff_bg4` combined) and **$+0.052$ $[+0.028, +0.076]$** (strict matched).
   - **Operational failure modes confirmed in both PIC and MMS:**
     - **Finite spacecraft separation ($1/d_{\rm sc}$ attenuation):** On MMS `2015-09-08` ($B_g/B_L=2.25$, separation **$120.8\,d_e = 172.1$ km**), 4-sc $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce} = \mathbf{0.0028}$ (18× below `0.05`, complete miss), matching the simulated `dsc_16de` drop (`pubTPR: 0.71 → 0.01` on `ff_bg4`).
     - **Turbulent non-EDR magnetosheath currents:** On MMS `2016-12-09` ($B_g/B_L=6.22$, separation $5.3\,d_e$), EDR $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce} = \mathbf{0.077}$ exceeds `0.05`, but **98% (`54/55`)** of non-selected 2 s windows in the same turbulent interval also exceed `0.05` (median **0.178**, `p90` **0.469**; `50/55` have $|J_{\rm curl}| \ge 400\text{ nA/m}^2$).
     - **Measurement noise:** At `noise_0.5 → 1.0`, `ff_bg4` `mft_div_ion_sc` collapses (**0.629 $\to$ 0.371 $\to$ 0.338**, `pubFPR = 0.99–1.00`), while `mft_bidir` AUROC holds (**0.793 $\to$ 0.829 $\to$ 0.807**) even as unregularized `pubFPR` spikes (`0.12 → 0.60 → 0.83`).
     - **Full-3D $\mathbf{E}\times\mathbf{B}/B^2$ (`exb3d_bidir`)** fails against exhaust in strong guide field (**0.80 $\to$ 0.64 $\to$ 0.52** for $B_g/B_0 = 1, 2, 4$), confirming that the in-plane projection $B_p$ is essential.

---

## 2. Prior Work & Open Question

Opened full texts / PDFs verified in this run:
- **Beedle et al. (2023)**, *JGR Space Physics* 128, e2023JA031661 ([arXiv:2306.09370](https://arxiv.org/abs/2306.09370), Sec. 2.2): Compares 26 dayside EDRs (Webster et al. 2018) with 225 regular magnetopause crossings, noting verbatim that reliance on nongyrotropy *"can only include, at most, a moderate guide field as stronger guide fields tend to obscure this feature."*
- **Qi et al. (2022)**, *ApJL* 926, L34 ([arXiv:2203.06565](https://arxiv.org/abs/2203.06565), Secs. 3 & 6): Applies MFT ($\mathbf{U}_\psi \gtrsim 0.5\,V_A$ and $|\nabla\cdot\mathbf{U}_\psi| \gtrsim 0.05\,f_{ce}$, citing Li et al. 2021) to 37 *previously reported* EDR/X-line crossings, finding *"a median absolute value of 0.27 fce"* in Sec. 6 (*"0.3 fce"* rounded in Sec. 3) and occurrence rates of *"97% and 95%"*, with no non-reconnecting control sample and no $B_g/B_0 > 1$ stratification.
- **Swisdak (2016)**, *GRL* 43, 43 ([arXiv:1509.00787](https://arxiv.org/abs/1509.00787), Eqs. 6, 7, 8, 9, 10, 11, 12): Exact formulas for $Q$, $D_{ng}$, and $A\emptyset_e$ (unit-tested to $<10^{-12}$ in `analyze_pic.py`).
- **Li et al. (2025)**, [arXiv:2507.10842](https://arxiv.org/abs/2507.10842): Single MMS case study of a non-coplanar, "knotted" magnetotail EDR whose plane deviates $\sim 38^\circ$ from the IDR with a $2\times$ amplified guide field (motivates our LMN tilt-error test).
- Additional metadata/abstract-only references cited for context (not quoted for internal numerical claims): Li, Liu & Qi (2025, *ApJ*, [10.3847/1538-4357/add882](https://doi.org/10.3847/1538-4357/add882)), Genestreti et al. (2025, *SSR*, [10.1007/s11214-025-01188-0](https://doi.org/10.1007/s11214-025-01188-0)), Fargette et al. (2024, *JGR*, [10.1029/2024ja032897](https://doi.org/10.1029/2024ja032897)), Genestreti et al. (2017, *JGR*, [10.1002/2017ja024247](https://doi.org/10.1002/2017ja024247)).

**What remains open after this work:** A full 3D asymmetric turbulent kinetic PIC benchmark at physical $m_i/m_e$ (including LHDI/oblique modes and multi-X-line flux-rope evolution) paired with a large ($\ge 50$-event) blind strong-guide-field MMS catalog using independent non-nongyrotropic ground truth.

---

## 3. Exact Methods & Numerical Verification

### 3.1 2D3V EM-PIC Code (`pic2d.cpp`)
- Custom C++17/OpenMP 2D3V relativistic electromagnetic PIC (`c = m_e = e = \epsilon_0 = \mu_0 = n_0 = d_e = \omega_{pe0} = 1`), coordinates $(x, y, z) = (L, M, N)$ right-handed ($L\times M=N$).
- Yee staggered grid, relativistic Boris pusher, **Villasenor–Buneman exact charge-conserving current deposition** (with single-cell fast path), periodic-$x$, conducting-wall-$z$, specular particle reflection, `smooth = 0` (exact discrete Gauss's law).
- **In-situ time-averaging (`SnapAccum`):** instantaneous $E_y$ shot noise at `ppc=64` fluctuates by $\pm 0.25\,B_0 v_{A0}$, masking $E_R \approx 0.04$–$0.06$. Averaging fields every step and raw conserved moments every `avg_steps/20` steps over `avg_steps=80` ($\approx 0.64\,\Omega_{ci}^{-1}$; `120` for `wpe25`, `160` for `dx025`/`mi100`) before subtracting $m n u_i u_j$ cleanly resolves $E_R$ and lowers the $\sqrt{Q}$ noise floor by $\sim 4\times$.
- **All 17 runs completed cleanly** (exit code 0, stored locally in `.tmp/pc004845/runs/` — not copied into `submission/PC-004845/` to keep submission compact):

| Run | Mode / Eq | $B_g/B_0$ | $m_i/m_e$ | $\omega_{pe}/\omega_{ce}$ | $L_x\times L_z$ [$d_i$] | $\Delta x$ [$d_e$] | $\Delta x/\lambda_D$ | ppc/sp | $t_{\rm snap}$ [$\Omega_{ci}^{-1}$] | $\psi_{\max}$ | $\max|\Delta E/E_0|$ | $\max\|\nabla\cdot E\|$ | $\max\|\nabla\cdot B\|$ |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg05` | recon / ff | 0.5 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 18.03 | 0.6678 | $1.56\times 10^{-2}$ | $6.71\times 10^{-14}$ | $4.02\times 10^{-14}$ |
| `ff_bg1` | recon / ff | 1.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 14.02 | 0.6064 | $1.25\times 10^{-2}$ | $4.63\times 10^{-14}$ | $3.58\times 10^{-14}$ |
| `ff_bg2` | recon / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 12.02 | 0.5588 | $7.00\times 10^{-3}$ | $4.02\times 10^{-14}$ | $4.14\times 10^{-14}$ |
| `ff_bg4` | recon / ff | 4.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 18.03 | 0.4709 | $2.70\times 10^{-3}$ | $3.95\times 10^{-14}$ | $3.98\times 10^{-14}$ |
| `ha_bg0` | recon / harris ($n_b=0.2$) | 0.0 | 25 | 1.5 | $16\times 8$ | 0.5 | — | 64 | 16.03 | 0.9493 | $5.30\times 10^{-3}$ | $3.13\times 10^{-14}$ | $3.66\times 10^{-14}$ |
| `ha_bg2` | recon / harris ($n_b=0.2$) | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | — | 64 | 18.03 | 0.7466 | $1.57\times 10^{-3}$ | $2.99\times 10^{-14}$ | $4.01\times 10^{-14}$ |
| `ha_bg4` | recon / harris ($n_b=0.2$) | 4.0 | 25 | 1.5 | $16\times 8$ | 0.5 | — | 64 | 20.03 | 0.6767 | $5.57\times 10^{-4}$ | $2.98\times 10^{-14}$ | $4.15\times 10^{-14}$ |
| `ctrl_eq_bg2` | eq_ctrl / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 8.99 | 0.0211 | $3.94\times 10^{-3}$ | $2.26\times 10^{-14}$ | $2.82\times 10^{-14}$ |
| `ctrl_eq_bg4` | eq_ctrl / ff | 4.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 8.99 | 0.0195 | $1.38\times 10^{-3}$ | $2.70\times 10^{-14}$ | $2.81\times 10^{-14}$ |
| `ctrl_wave_bg2` | wave_ctrl (`0.15`) / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 8.99 | 0.0420 | $3.85\times 10^{-3}$ | $2.67\times 10^{-14}$ | $2.77\times 10^{-14}$ |
| `ctrl_wave_bg4` | wave_ctrl (`0.15`) / ff | 4.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 8.99 | 0.0362 | $1.38\times 10^{-3}$ | $2.83\times 10^{-14}$ | $3.18\times 10^{-14}$ |
| `ctrl_shear_bg2` | shear_ctrl (`2.0`) / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 8.99 | 0.0442 | $4.01\times 10^{-3}$ | $3.39\times 10^{-14}$ | $3.12\times 10^{-14}$ |
| `ctrl_thin_bg2` | thin_ctrl ($\delta=2\,d_e$) / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | 64 | 7.50 | 0.0322 | $3.30\times 10^{-3}$ | $2.46\times 10^{-14}$ | $2.51\times 10^{-14}$ |
| `conv_ppc160_bg2` | recon / ff | 2.0 | 25 | 1.5 | $16\times 8$ | 0.5 | 1.68 | **160** | 18.03 | 0.4939 | $2.58\times 10^{-3}$ | $2.14\times 10^{-14}$ | $3.60\times 10^{-14}$ |
| `conv_dx025_bg2` | recon / ff | 2.0 | 25 | 1.5 | $16\times 8$ | **0.25** | **0.84** | 32 | 19.99 | 0.4981 | $6.00\times 10^{-3}$ | $1.56\times 10^{-13}$ | $1.02\times 10^{-13}$ |
| `conv_wpe25_bg2` | recon / ff | 2.0 | 25 | **2.5** | $16\times 8$ | 0.5 | **2.80** | 64 | 12.00 | 0.5081 | **$3.08\times 10^{-2}$** | $4.00\times 10^{-14}$ | $2.61\times 10^{-14}$ |
| `conv_mi100_bg2` | recon / ff | 2.0 | **100** | 1.5 | $12.8\times 6.4$ | 0.5 | 1.68 | 32 | 16.00 | 0.4489 | **$4.34\times 10^{-2}$** | $9.48\times 10^{-14}$ | $7.52\times 10^{-14}$ |

(All `ff` runs use $\beta_e = 0.4$, $T_i/T_e=1$. All `ctrl_*` runs have zero reconnection perturbation and stay at $\psi_{\max} \le 0.044$.)

### 3.2 Diagnostic Definitions & Ground-Truth Crossings (`analyze_pic.py`)
- **Agyrotropy (unit-tested vs Swisdak 2016 Eqs. 7, 8, 10, 11 + rotation invariance to $<10^{-12}$):**
  - $\sqrt{Q} = \sqrt{1 - 4I_2/[(I_1-P_\parallel)(I_1+3P_\parallel)]}$ (Swisdak 2016 Eq. 6),
  - $D_{ng} = \sqrt{8(P_{12}^2+P_{13}^2+P_{23}^2)}/(P_\parallel+2P_\perp)$ (Aunai et al. 2013; Swisdak 2016 Eq. 9 & Eq. 12 identity),
  - $A\emptyset_e = 2|\lambda_1-\lambda_2|/(\lambda_1+\lambda_2)$ on the $2\times 2$ perpendicular pressure block (Scudder & Daughton 2008).
- **Energy conversion & jets:** $D_e = \mathbf{J}\cdot(\mathbf{E}+\mathbf{u}_e\times\mathbf{B})/(0.1 B_0^2 v_{A0}/d_e)$, reversing jet `ueL_rev` $= \max(0,\min(\max u_{eL,\rm rel}, -\min u_{eL,\rm rel}))/v_{A0}$, and $|\mathbf{u}_e - \mathbf{E}\times\mathbf{B}/B^2|/v_{A0}$ (`uediff`).
- **MFT (Qi et al. 2022 Eq. 2 & Galilean-invariant ion-frame variant):**
  - Raw: $\mathbf{U}_\psi = \frac{E_M}{B_p^2+\epsilon_B^2}(B_N\hat L - B_L\hat N) - \mathbf{u}_{i,p}$;
  - Ion-frame: $\mathbf{U}_{\psi,\rm ion} = \frac{E_M + (\mathbf{u}_i\times\mathbf{B})_M}{B_p^2+\epsilon_B^2}(B_N\hat L - B_L\hat N)$;
  - Bidirectional score: `mft_bidir` $= \min(\max|U_{\psi,L}|,\max|U_{\psi,N}|)/v_{A0}$;
  - 4-sc / 3-point triangle divergence (`d_sc = 4 d_e` baseline): `mft_div_ion_sc` $= \max|\nabla_{\Delta}\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce}$;
  - Quadrupole sign-aligned divergence: `mft_quad_sc` $= \max[(\nabla_{\Delta}\cdot\mathbf{U}_{\psi,\rm ion}/f_{ce})(B_L^2-B_N^2)/(B_p^2+\epsilon_B^2)]$;
  - Joint: `mft_div_and_De` $= \min(\text{mft\_div\_ion\_sc}/0.05,\ \max(D_e,0)/0.1)$.
- **Ground-truth EDR mask:** Topological saddle X-point where $B_z$ crosses $0$ upward ($dB_z/dx>0$) near $z=L_z/2$, contiguous region containing the X-point with $|E'_{e,M}| \ge 0.2\,\max|E'_{e,M}|$ (sensitivity scanned over `0.15, 0.2, 0.3, 0.5`). An independent leak-free purely geometric X-point box mask (`|x - x_X| <= 2.5 d_e, |z - z_X| <= 1.0 d_e`, IoU `0.114`, using zero $E'_e$ information) tested by `triage-accel` on `ff_bg4` preserves and strengthens all headline rankings (`sqQ=0.575/0.893`, `De_pos=0.934/0.965`, `mft_bidir=0.802/0.836`, `mft_quad_sc=0.759/0.867 > mft_div_ion_sc=0.693/0.813`, `Joint=0.907/0.959` for combined / strict-matched pools).
- **Virtual crossings:** `n_pos=250` oblique ($\theta\in[25^\circ,155^\circ]$) trajectories hitting the EDR mask; `n_neg_exh=180` exhaust/separatrix/O-point crossings ($|x-x_X|\ge 3\,d_i$) missing the mask; plus `n_neg_ctrl=120` per non-reconnecting control sheet (`n_neg=660` combined).

---

## 4. Analytical Scaling Laws (`analytic_bounds.py`, `analytic_checks.json`)

All 5 exact closed-form checks pass on a 1D non-reconnecting force-free sheet $\mathbf{B}=(B_0\tanh(z/\delta), B_g, 0)$, $\mathbf{E}=(0,\delta E_M,0)$ and a 2D X-point:

1. **1D wave divergence blowup ($\epsilon_B = \eta B_0$):** $\max|\nabla\cdot\mathbf{U}_\psi|/f_{ce} = \frac{2\pi|\delta E_M|}{B_0\delta\,\eta^2\sqrt{1+b_g^2}}$ (16 grid points over $b_g\in\{0,1,2,4\}$, $\eta\in\{0.02,0.05,0.10,0.20\}$; **max rel err $= 2.50\times 10^{-5}$**). Explains why unregularized fluctuations trigger false $|\nabla\cdot\mathbf{U}_\psi|$ spikes.
2. **LMN-tilt guide-field leakage (rotation $\theta$ about $\hat L$):** $B_{N'} = B_g\sin\theta$, $\delta E_{M'} = \delta E_M\cos\theta$ give $|U_{\psi,L'}|_{\max} = \delta E_{M'}/B_{N'}$ and $|U_{\psi,N'}|_{\max} = \delta E_{M'}/(2B_{N'})$ (for $B_{N'}\le B_0$) or $\delta E_{M'} B_0/(B_0^2+B_{N'}^2)$ (for $B_{N'}>B_0$) (**max rel err $= 7.66\times 10^{-8}$**). In strong $B_g$, small tilts act as an automatic floor $\epsilon_B = B_g\sin\theta$.
3. **Galilean non-invariance of Qi+22 Eq. (2):** Under ideal convection $\mathbf{E}=-\mathbf{V}_0\times\mathbf{B}$, subtracting $\mathbf{v}_{ip}$ leaves residual $-(\mathbf{V}_{0p}\cdot\hat{\mathbf{b}}_p)\hat{\mathbf{b}}_p$ (`norm = 0.8433` in test vector), whereas ion-frame $\mathbf{E}_{\rm ion} = \mathbf{E}+\mathbf{u}_i\times\mathbf{B}$ gives **`0.0`**.
4. **2D X-point quadrupolar divergence:** For $B_L = b_N z$, $B_N = b_L x$, uniform $E_M$: $\nabla\cdot\mathbf{U}_\psi = E_M(b_L+b_N)(B_L^2-B_N^2)/(B_L^2+B_N^2)^2$ (**median rel err $= 1.95\times 10^{-4}$**). Motivates `mft_quad_sc`.
5. **Finite $d_{\rm sc}$ attenuation:** Across a $\delta=1\,d_e$ sheet ($b_n=0.1$), 3-point $|\nabla\cdot\mathbf{U}_\psi|$ drops `1.498 → 0.637 → 0.302 → 0.120 → 0.060 → 0.025 → 0.0046 → 0.0018` for $d_{\rm sc}/d_e = 0.5\text{–}120$; ratio from $d_{\rm sc}=20\to 120\,d_e$ is `0.0721` (stronger than $1/d_{\rm sc}=0.167$ because the triangle spans past the peak).

---

## 5. Quantitative Benchmark Results (`benchmark_results.json`)

![EDR detection vs guide field](fig1_auroc_vs_bg.png)

### 5.1 Main Sweep AUROC (Combined Pool: `exhaust + 4 controls`, $\sigma=0.5\,d_e, d_{\rm sc}=4\,d_e, \epsilon_B=0$)

| Run ($E_R$, EDR area) | $\sqrt{Q}$ | $D_{ng}$ | $A\emptyset_e$ | $D_e$ | $u_{eL}$ rev | MFT bi | MFT divI | MFT quad | Joint | $\|\Delta u_e\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ff_bg05` (0.084, 127 $d_e^2$) | **0.978** | 0.976 | 0.970 | 0.738 | 0.663 | 0.767 | 0.814 | 0.753 | 0.750 | 0.199 |
| `ff_bg1` (0.087, 55 $d_e^2$) | 0.862 | 0.856 | **0.923** | 0.875 | 0.760 | 0.732 | 0.737 | 0.753 | 0.870 | 0.243 |
| `ff_bg2` (0.055, 112 $d_e^2$) | 0.794 | 0.790 | 0.561 | **0.923** | 0.781 | 0.837 | 0.744 | 0.772 | 0.909 | 0.829 |
| `ff_bg4` (0.039, 66 $d_e^2$)* | 0.578 | 0.577 | 0.409 | **0.891** | 0.538 | 0.790 | 0.620 | 0.675 | 0.854 | 0.940 |
| `ha_bg0` (0.151, 258 $d_e^2$)* | 0.700 | 0.700 | **0.792** | 0.673 | 0.317 | 0.553 | 0.706 | 0.690 | 0.685 | 0.296 |
| `ha_bg2` (0.116, 268 $d_e^2$) | 0.667 | 0.664 | **0.776** | 0.701 | **0.776** | 0.758 | 0.550 | 0.478 | 0.705 | 0.651 |
| `ha_bg4` (0.077, 267 $d_e^2$)* | 0.549 | 0.548 | 0.651 | **0.735** | 0.398 | 0.705 | 0.438 | 0.542 | 0.632 | 0.808 |

*\*`ff_bg05`, `ff_bg1`, `ha_bg0` use `bg=2` controls; `ff_bg4`, `ha_bg4` include `ctrl_shear_bg2` and `ctrl_thin_bg2` in addition to `ctrl_eq_bg4` and `ctrl_wave_bg4`. `uediff` reverses sign between weak and strong $B_g$ because low-$B_g$ controls have small $|\mathbf{B}|$ where $E\times B/B^2$ is large.*

### 5.2 Strictly Matched-$B_g$ Pool & Paired Bootstrap 95% CIs (`strict_matched`)

| Run (matched pool) | $\sqrt{Q}$ | $D_e$ | MFT bi | MFT divI | MFT quad | Joint | MFT bi $-\sqrt{Q}$ | MFT divI $-\sqrt{Q}$ | Joint $-\sqrt{Q}$ | quad $-$ divI |
|---|---:|---:|---:|---:|---:|---:|---|---|---|---|
| `ff_bg05` (exhaust only) | 0.964 | 0.737 | 0.878 | 0.922 | 0.815 | 0.777 | $-0.086\,[-0.124,-0.047]$ | $-0.042\,[-0.070,-0.015]$ | $-0.187\,[-0.240,-0.142]$ | $-0.107\,[-0.144,-0.073]$ |
| `ff_bg1` (exhaust only) | 0.689 | 0.864 | 0.785 | 0.775 | 0.795 | 0.862 | $+0.096\,[+0.042,+0.168]$ | $+0.086\,[+0.036,+0.149]$ | $+0.172\,[+0.126,+0.230]$ | $+0.020\,[+0.000,+0.038]$ |
| `ff_bg2` (all `bg2`) | 0.794 | 0.923 | 0.837 | 0.744 | 0.772 | 0.909 | $+0.043\,[+0.011,+0.075]$ | $-0.049\,[-0.085,-0.016]$ | $+0.115\,[+0.085,+0.143]$ | $+0.028\,[+0.008,+0.045]$ |
| `ff_bg4` (exh+eq4+wave4) | 0.863 | 0.931 | 0.845 | 0.732 | 0.773 | 0.915 | $-0.018\,[-0.055,+0.017]$ | $-0.131\,[-0.165,-0.092]$ | $+0.052\,[+0.028,+0.076]$ | $+0.040\,[+0.024,+0.059]$ |
| `ha_bg0` (exhaust only) | 0.169 | 0.792 | 0.475 | 0.339 | 0.374 | 0.791 | $+0.306\,[+0.253,+0.352]$ | $+0.171\,[+0.113,+0.225]$ | $+0.622\,[+0.573,+0.668]$ | $+0.034\,[-0.004,+0.070]$ |
| `ha_bg2` (all `bg2`) | 0.667 | 0.701 | 0.758 | 0.550 | 0.478 | 0.705 | $+0.091\,[+0.055,+0.124]$ | $-0.117\,[-0.154,-0.080]$ | $+0.038\,[-0.005,+0.085]$ | $-0.072\,[-0.102,-0.045]$ |
| `ha_bg4` (exh+eq4+wave4) | 0.766 | 0.761 | 0.737 | 0.502 | 0.647 | 0.678 | $-0.029\,[-0.075,+0.016]$ | $-0.264\,[-0.303,-0.225]$ | $-0.088\,[-0.131,-0.053]$ | $+0.145\,[+0.118,+0.173]$ |

In `ha_bg0` exhaust-only, meandering electron agyrotropy fills the antiparallel exhaust/O-point after $\sigma=0.5\,d_e$ smoothing, driving $\sqrt{Q}$ AUROC down to **0.169** (while $D_e=0.792$). On the combined pool with `ctrl_shear_bg2` + `ctrl_thin_bg2` (`paired_diffs`), `ff_bg4` yields `mft_bidir − sqQ = +0.212 [+0.169,+0.250]`, `mft_quad_sc − sqQ = +0.097 [+0.058,+0.133]`, `mft_div_and_De − sqQ = +0.276 [+0.241,+0.308]`, `De_pos − sqQ = +0.313 [+0.278,+0.349]`.

### 5.3 Regularization Fix ($\epsilon_B = 0.05\,B_0$) & Published Qi et al. (2022) Thresholds

| Run | Metric | Raw $\epsilon_B=0$: AUROC (`TPR@5%`) | Raw `pubTPR / pubFPR` | $\epsilon_B=0.05\,B_0$: AUROC (`TPR@5%`) | Reg. `pubTPR / pubFPR` |
|---|---|---|---|---|---|
| `ff_bg2` | `mft_bidir` ($\ge 0.5\,v_{A0}$) | 0.837 (0.176) | 0.26 / 0.08 | **0.959** (0.804) | 0.00 / 0.00 |
| `ff_bg2` | `mft_div_ion_sc` ($\ge 0.05\,f_{ce}$) | 0.744 (0.132) | 0.84 / 0.47 | **0.959** (0.784) | **0.79 / 0.06** |
| `ff_bg2` | `mft_quad_sc` | 0.772 (0.216) | — | **0.920** (0.756) | — |
| `ff_bg4` | `mft_bidir` ($\ge 0.5\,v_{A0}$) | 0.790 (0.064) | 0.20 / 0.12 | **0.922** (0.500) | 0.00 / 0.00 |
| `ff_bg4` | `mft_div_ion_sc` ($\ge 0.05\,f_{ce}$) | 0.620 (0.012) | 0.76 / 0.44 | **0.794** (0.000) | 0.00 / 0.06 |
| `ff_bg4` | `mft_quad_sc` | 0.675 (0.008) | — | **0.817** (0.056) | — |

### 5.4 Failure Modes by Negative Type & Sensitivities (`fig2`, `fig3`)

![Failure modes and regularization at Bg=4](fig2_sensitivities_bg4.png)
![Negative breakdown heatmap](fig3_neg_breakdown.png)

- **Hard control asymmetry (`ff_bg2` / `ff_bg4`):** `ctrl_thin_bg2` breaks agyrotropy ($\sqrt{Q}$: `0.45 / 0.04`) while MFT stays high (`mft_bidir`: `0.94 / 0.94`, `De`: `0.96 / 0.95`). Conversely, `ctrl_shear_bg2` breaks unregularized MFT divergence (`mft_div_ion_sc`: `0.34 / 0.10`, `pubFPR=1.00`) and $A\emptyset_e$ (`0.05 / 0.00`).
- **LMN tilt (`ff_bg2` / `ff_bg4`, $\sigma_\theta=0\to 2\to 5\to 10\to 20^\circ$):** Small tilts (`2°`) *raise* `ff_bg2` `mft_bidir` (`0.834 → 0.884`) and `mft_div_ion_sc` (`0.764 → 0.850`, `pubFPR: 0.43 → 0.26`) via $B_g\sin\theta$ self-regularization, before suppressing `ff_bg4` `mft_div_ion_sc` `pubTPR` (`0.69 → 0.34 → 0.17 → 0.06 → 0.01`).
- **Synthetic noise (`ff_bg4`, `0.0 → 0.5 → 1.0 → 2.0`):** `mft_div_ion_sc` collapses (`0.629 → 0.371 → 0.338 → 0.359`, `pubFPR=0.99–1.00`); `mft_bidir` AUROC holds (`0.793 → 0.829 → 0.807 → 0.642`), though raw `pubFPR` rises (`0.12 → 0.60 → 0.83 → 0.95`).
- **Spatial smoothing (`ff_bg4`, $\sigma=0\to 0.25\to 0.5\to 1.0\,d_e$):** $\sqrt{Q}$ collapses (`0.909 → 0.839 → 0.541 → 0.348`), whereas `mft_bidir` (`0.894 → 0.812 → 0.784 → 0.810`) and `mft_div_and_De` (`0.849 → 0.874 → 0.787 → 0.877`) hold steady.
- **Separation $d_{\rm sc}$ (`ff_bg4`, `1 → 2 → 4 → 8 → 16 d_e`):** `mft_div_ion_sc` `pubTPR` falls **`0.84 → 0.82 → 0.71 → 0.23 → 0.01`** (AUROC `0.584 → 0.510`).
- **Crossing angle (`ff_bg4`):** Horizontal crossings hurt all local peak detectors (`sqQ=0.335, De=0.466, mft_bidir=0.499`), except `ueL_rev` (`0.673`).
- **Ion-frame sign-flip metric (`mft_ion_sign_bidir`)** is inverted against exhaust (`0.14–0.15` on `ff_bg2/4`) because $E_{\rm ion,M}$ fluctuates around zero in the ideal exhaust, generating false sign flips.
- **Full-3D `exb3d_bidir`** falls against exhaust (`0.80 → 0.64 → 0.52` for $B_g/B_0=1,2,4$).

---

## 6. Numerical Convergence & Mass-Ratio / Frequency-Ratio Checks

| Run (`ff`, $B_g/B_0=2$, `bg2` pool) | $t_{\rm snap}$ | $E_R$ | $\max|\Delta E/E_0|$ | $\sqrt{Q}$ | $D_e$ | $u_{eL}$ rev | MFT bi | MFT divI | MFT quad | Joint | $\epsilon_B=0.05$: bi / divI / Q / J |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `ff_bg2` (baseline: `ppc=64, dx=0.5`) | 12.02 | 0.055 | $7.00\times 10^{-3}$ | 0.794 | 0.923 | 0.781 | 0.837 | 0.744 | 0.772 | 0.909 | 0.959 / 0.959 / 0.920 / 0.937 |
| `conv_ppc160_bg2` (`ppc=160`) | 18.03 | 0.067 | $2.58\times 10^{-3}$ | 0.710 | 0.944 | 0.594 | 0.919 | 0.844 | 0.813 | 0.949 | **0.990 / 0.990** / 0.956 / 0.969 |
| `conv_dx025_bg2` (`dx=0.25, ppc=32`) | 19.99 | 0.056 | $6.00\times 10^{-3}$ | 0.679 | 0.908 | 0.542 | 0.896 | 0.813 | 0.778 | 0.921 | **0.970 / 0.984** / 0.935 / 0.955 |
| `conv_wpe25_bg2` ($\omega_{pe}/\omega_{ce}=2.5$)* | 12.00 | 0.059 | **$3.08\times 10^{-2}$** | 0.420 | 0.808 | 0.758 | 0.607 | 0.528 | 0.605 | 0.708 | 0.817 / 0.782 / 0.806 / 0.768 |
| `conv_mi100_bg2` ($m_i/m_e=100$)* | 16.00 | 0.071 | **$4.34\times 10^{-2}$** | **0.224** | **0.993** | 0.774 | **0.975** | **0.883** | **0.892** | **0.993** | **0.973 / 0.979 / 0.981 / 0.985** |

- `conv_ppc160_bg2` vs `conv_dx025_bg2` agree to **$\le 0.036$** across all primary AUROCs (and $\le 0.021$ under $\epsilon_B=0.05$), confirming particle-count and spatial-grid convergence of the ranking. Reconnected flux at $t_{\rm ci}=19.23$ agrees closely (`ff_bg2`: 0.4805, `conv_ppc160`: 0.4685, `conv_dx025`: 0.4748).
- **Explicit energy-conservation caveats (`*`):**
  - `conv_wpe25_bg2` ($\Delta x/\lambda_D = 2.80 > 2$) experiences finite-grid self-heating (`dE/E0 = 3.08%`), inflating background pressure noise (`sqQ = 0.420`) and raw MFT noise (`divI = 0.528`), though $\epsilon_B=0.05$ recovers `0.782–0.817`.
  - `conv_mi100_bg2` (`ppc=32`, 8985 steps, $\Delta x/\lambda_D = 1.68$) experiences shot-noise heating (`dE/E0 = 4.34%`). Its extreme separation ($\sqrt{Q}=0.224$ vs $D_e=0.993$, `mft_bidir=0.975`, `reg05 divI=0.979`) is consistent with narrower $d_e$-scale EDR physics at higher $m_i/m_e$, **but should be re-verified at `ppc>=128` before quoting 0.224 quantitatively.**

---

## 7. Real MMS1–4 Burst-Mode Cross-Check (`analyze_mms.py`, `mms_validation.json`)

Public L2 burst CDFs fetched directly from LASP SDC (`https://lasp.colorado.edu/mms/sdc/public/files/api/v1/`, no authentication; anti-aliased boxcar average of 8192 Hz EDP and FGM onto 30 ms DES cadence; stored in `.tmp/pc004845/mms/`). Background windows are non-overlapping 2 s windows excluding $\pm 3.5$ s around the EDR peak, evaluated in local bisection LMN.

![Real MMS burst-mode cross-check](fig4_mms_crosscheck.png)

| Event (UT peak) | Ref. | $B_g/B_L$ (bis / MVA) | $d_{\rm sc}$ [$d_e$] | $\sqrt{Q}$ | $D_{ng}$ | $A\emptyset_e$ | $D_e$ [pW/m³] | EDR $|\nabla\cdot\mathbf{U}_{\psi,\rm ion}|/f_{ce}$ (`ff=0.05` / `0.10`) | Bg windows ($n$) | Bg med / p90 (`FPR@0.05`) |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|
| `2016-12-09 09:03:54.3` | Phan+18 | **6.22 / 6.36** | 5.3 | **0.022** | **0.035** | **0.043** | 12,925 | **0.077** / 0.077 | 55 | 0.178 / 0.469 (**0.98**) |
| `2015-09-08 11:00:24.6` | Eriksson+16 | **2.25 / 1.15** | **120.8** | **0.036** | **0.053** | **0.074** | 2,447 | **0.0028** / 0.0016 | 55 | 0.0035 / 0.0088 (0.00) |
| `2015-12-08 11:20:43.4` | Burch & Phan 16 | 0.53 / 0.46 | — (1-sc EDP) | **0.109** | **0.170** | **0.152** | 4,549 | — | 94 | — |
| `2015-10-16 13:07:01.0` | Burch+16 | 2.16\* / **0.05** | 6.2 | 0.083 | 0.135 | 0.158 | 8,443 | **0.433** / 0.411 (MVA: 0.771) | 65 | 0.115 / 0.957 (**0.86**) |

*\*For `2015-10-16`, the $\pm 3.0$ s context did not straddle the full magnetopause reversal, giving `bisect Bg/BL = 2.16`; MVA correctly gives `0.05`.*
- On `2016-12-09` (electron-only turbulent magnetosheath), **50/55** background windows have $|J_{\rm curl}| \ge 400\text{ nA/m}^2$ (`high-J FPR@0.05 = 0.98`), and raising the regularization floor `ff = 0.05 → 0.10` drops bg `p90` from **0.469 $\to$ 0.350** (`FPR@0.20: 0.42 → 0.25`) while keeping the EDR peak unchanged (**0.0771 $\to$ 0.0771**).
- On `2015-10-16`, **60/65** background windows have $|J_{\rm curl}| < 400\text{ nA/m}^2$ (`low-J FPR@0.05 = 0.85`), confirming unregularized background false alarms even outside strong current sheets.
- Note that raw single-spacecraft `mft_bidir_vAL` and `ueL_rev_vAL` produce `FPR@0.5 = 0.96–1.00` on all 4 real burst intervals (because small $B_L$ fluctuations and low $v_{A,L}$ amplify drift/wave ratios over 2 s windows).

---

## 8. Weakest Steps & Reproduction

**Weakest steps (disclosed explicitly):**
1. **2D symmetric geometry:** Excludes 3D LHDI/oblique turbulence, knotted out-of-plane structures, and magnetopause density/field asymmetry.
2. **Reduced mass/frequency ratios & heating in 2 convergence runs:** Main sweep uses $m_i/m_e=25, \omega_{pe}/\omega_{ce}=1.5$; `conv_wpe25_bg2` (`dE=3.08%`) and `conv_mi100_bg2` (`dE=4.34%`) suffer elevated self-/shot-noise heating and warrant higher-ppc re-runs before treating their absolute AUROCs as converged.
3. **Cross-$B_g$ shear/thin controls in `main_sweep`:** `ctrl_shear_bg2` and `ctrl_thin_bg2` were only run at $B_g/B_0=2$ (disclosed in Table 5.1, separated cleanly via `strict_matched` in Table 5.2, and tagged `*` in Figs. 1 & 3).
4. **Small 4-event MMS sample:** Confirms agyrotropy suppression, `120.8 d_e` attenuation, and turbulent background FPR qualitatively, but does not estimate population-level TPR/FPR over a large catalog of strong-$B_g$ EDRs.

**Exact reproduction commands (from repo root; keep BLAS/OMP caps):**
```bash
# 1. Compile 2D3V EM-PIC code
g++ -O3 -std=c++17 -fopenmp -march=native submission/PC-004845/pic2d.cpp -o .tmp/pc004845/pic2d

# 2. Run all 17 PIC simulations (takes ~60–75 min on 4 cores; writes .tmp/pc004845/runs/*)
bash .tmp/pc004845/run_all.sh

# 3. Verify exact analytical scaling laws & Swisdak (2016) unit tests
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004845/analytic_bounds.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004845/analyze_pic.py

# 4. Run full ROC benchmark (produces submission/PC-004845/benchmark_results.json; set PYTHONHASHSEED=0 for bit-exact hash(cname) seeds across processes)
PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004845/run_benchmark.py --base .tmp/pc004845/runs --out submission/PC-004845/benchmark_results.json

# 5. Re-run MMS burst analysis (requires CDFs in .tmp/pc004845/mms/ and cdflib in .tmp/pc004845/pylib/)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004845/analyze_mms.py

# 6. Regenerate figures (fig1..fig4.png)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004845/make_figures.py
```

**Submission inventory (`submission/PC-004845/`):** `solution.md`, `pic2d.cpp`, `analyze_pic.py`, `run_benchmark.py`, `analyze_mms.py`, `analytic_bounds.py`, `make_figures.py`, `analytic_checks.json`, `mms_validation.json`, `benchmark_results.json`, `fig1_auroc_vs_bg.png`, `fig2_sensitivities_bg4.png`, `fig3_neg_breakdown.png`, `fig4_mms_crosscheck.png`. (`result.json` intentionally omitted pending independent verification.)
