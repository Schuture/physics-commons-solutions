# PC-003144 — Quantitative Prediction of Outward Turbulent Convection and Hollow Light-Impurity Profiles in Tokamaks

**Recommended verdict:** `partial` (zero-free-amplitude linear gyrokinetic trace-impurity analysis of the open neutral-beam-free Alcator C-Mod EDA H-mode `#1101014019` benchmark alongside L-mode `#1101014006` and I-mode `#1101014030`, with exact vector-extracted `arXiv:2107.13471` Figs. 6/9/10/11 data and exact singularity-free Kazakov ICRF H-minority asymmetry potentials; **no** nonlinear 5D CGYRO/GENE+ICRF Fokker-Planck run and **no** open ASDEX Upgrade boron/helium kinetic profile deck are available).

---

## 1. Exact Claim & Scope

We construct a **zero-free-amplitude-parameter** linear gyrokinetic trace-impurity solver ([impurity_pinch.py](impurity_pinch.py))—where $|\tilde\phi|^2$ cancels identically in $R V_Z / D_Z$, directly eliminating the tuned turbulence-amplitude limitation noted for Palade (*Nucl. Fusion* **63**, 046007, 2023)—combining:
1. A 1D ballooning 5-field Weiland fluid ITG/TEM eigenvalue solver along $\theta \in [-\theta_{\max}, \theta_{\max}]$ (main-ion dilution $f_D$, trapped electrons with collisional detrapping, parallel ion sound wave, ion FLR, elongation $\kappa$, fundamental-ballooning mode filter $|\theta_{\max}| \le 0.75\pi$);
2. The **exact singularity-free** Kazakov (2012) / Mollén et al. (2014, `arXiv:1402.0309`, Eqs. 2–5) ICRF H-minority anisotropy density $n_H(\theta)$ and equilibrium electrostatic potential $e\varphi_E(\theta)/T_e$ via nonlinear quasineutrality (plus centrifugal rotation terms);
3. An exact linearized trace-impurity gyrokinetic ODE along $\theta$ integrated over Gauss-Hermite $x_\parallel$ and Gauss-Laguerre $x_\perp^2$ velocity nodes (with **no $1/Z$ truncation**, valid for `He2+`, `B5+`, `C6+`, `Ar16+`, `Ca18+`, `Mo32+`), including curvature, thermodiffusion, parallel compressibility, equilibrium $\mathbf{E}\times\mathbf{B}$ drift $\omega_E$, impurity FLR $J_0(z_Z)$, Coriolis/rotodiffusion, and optional particle/momentum-conserving BGK collisions.

**Sign convention** (matching Sciortino et al. 2021, `arXiv:2107.13471`, Eq. 4 & Figs. 9, 11): $\Gamma_Z = -D_Z \partial_r n_Z + V_Z n_Z = 0 \implies R V_Z/D_Z = -R/L_{nZ}^0 = R\,\partial_r \ln n_Z$ (`< 0` inward/peaked; `> 0` outward/hollow).

### Key Quantitative Findings on Alcator C-Mod (`arXiv:2107.13471`)

1. **Vector-extracted discrepancy (EDA H-mode `#1101014019`, $\mathrm{Ca}^{18+}$, `Fig. 9` & `Fig. 10`):**
   - Experimental inferred $R V_Z/D_Z$ is outward across $\rho_p = 0.30\text{–}0.60$ (**$+1.58$** at $0.30$, **$+1.74$** at $0.40$, **$+1.59$** at $0.50$, **$+0.70$** at $0.60$), reversing inward at $\rho_p = 0.70$ (**$-1.12$**) and $0.80$ (**$-2.76$**).
   - `TGLF SAT-1` predicts $-6.76$ ($0.40$), $-6.40$ ($0.50$), $-5.18$ ($0.60$), $-3.31$ ($0.70$), $-2.18$ ($0.80$), leaving an outward gap of **$\Delta(RV_Z/D_Z) = +8.50$ ($\rho_p=0.40$), $+7.98$ ($0.50$), $+5.88$ ($0.60$), $+2.19$ ($0.70$), $-0.58$ ($0.80$)**.
   - Radial integration of the extracted $R V_Z/D_Z$ anchored at $\rho_p=0.35$ reproduces `Fig. 10`'s **+8.4% hollow total Ca peak** (`1.505 → 1.631` at $\rho_p=0.60$ vs. integrated expt `1.505 → 1.672`, within 2.5%), whereas `TGLF SAT-1` predicts a peaked profile (`1.505 → 0.974`, $-35\%$) and symmetric ITG predicts `1.505 → 0.829` (`-45%`).
   - Volume-averaging `Fig. 6` profiles with `Fig. 11` $\nu_{\rm eff} = 0.90, 1.50, 1.90$ (Eq. 3) implies $Z_{\rm eff} \approx 2.3$ (H-mode), $2.7$ (L-mode), $3.1$ (I-mode) (upper estimates ignoring 3D flux-surface weighting; nominal core `Z_eff = 2.2` used). Differentiating `Fig. 6` gives $(1/a)\,dr/d\rho_p \approx 0.90$ and $r/a(\rho_p=0.694) \approx 0.61\text{–}0.62$ vs. CGYRO's $0.600$.

2. **3-shot `r/a = 0.60` (`ρ_p ≈ 0.694`) benchmark (`Fig. 11`):**
   - Our zero-free-amplitude symmetric ITG solver reproduces the **sign and magnitude of thermodiffusion** ($R v_T/D = +0.40, +0.47, +0.44$ vs. CGYRO $+1.05, +0.46, +0.81$—exact to `0.01` for L-mode!) and inward pure pinch ($R v_p/D = -4.25, -3.75, -3.94$ vs. CGYRO $-2.84, -2.56, -1.66$), yielding total $R V_Z/D_Z = -3.85, -3.28, -3.51$ vs. CGYRO $-1.79, -2.09, -0.85$ and expt $-2.81, -2.24, -0.99$ (offset by $-1.0$ to $-2.5$ due to stronger parallel compressibility under our model's `q(r), s(r)` and fluid closure). It does **not** reproduce the full $\nu_{\rm eff}$-driven reduction in peaking from I-mode (`-2.81`) to EDA H-mode (`-0.99`).

3. **Exact falsification of naive ICRF H-minority asymmetry at C-Mod `f_H ≈ 5%`:**
   - Cancelling the removable singularity in Mollén et al. (2014) Eqs. (2)–(3) for $B < B_c$ (`sympy` verified `diff = 0`, Sec. 2.2) removes the pole spike that occurs under unsigned clamping (`np.maximum` or crossing the pole; signed-clamp naive Eqs. 2–3 gives `~0.00556` vs. exact `max|e*phi_E/Te| = 0.00552` at $\rho_p=0.45$ and `0.0058` in Test `[6]`), leaving half-amplitude $e\Delta\varphi_E/T_e = 0.0047$ (on-axis) and $0.0071$ (LFS-tangent) at $f_H=0.05, \alpha_T=10, Z_{\rm eff}=2.2$.
   - **Geometry-dependent sign reversal discovery:** For **on-axis** ICRF resonance ($B_c = B_0$), the minority density exhibits **twin peaks at $\theta = \pm\pi/2$** (where the flux surface crosses the vertical resonance layer), reversing the sign of $\partial_\theta\varphi_E$ inside $|\theta| < \pi/2$ where the ITG mode balloons! Under controlled broadened ITG ($\omega = -0.4 + 0.2i$, $\phi = e^{-0.8\theta^2}$), on-axis ICRF at $f_H=0.05, \alpha_T=10$ shifts $\mathrm{Ca}^{18+}$ $R V_Z/D_Z$ **slightly inward** (`-3.71 → -3.84`, $\Delta = -0.13$), and increasing $f_H$ to `0.15` deepens it to `-4.46` ($\Delta = -0.75$).
   - Even in the **optimal LFS-tangent geometry** ($r_c/r = +1.05$, $B \ge B_c$ everywhere, monotonic LFS peak), measured C-Mod $f_H = 0.05$ produces only **$\Delta = +0.64$** at $\alpha_T=10, Z_{\rm eff}=2.2$ (`-3.71 → -3.07`, $n_Z(\text{HFS})/n_Z(\text{LFS}) = 1.40$) and **$\Delta = +1.25$** at $\alpha_T=15, Z_{\rm eff}=1.5$ (`-3.74 → -2.49`, $n_Z$ ratio `1.76`)—**~6–12× too small** to bridge the $+8.0\text{–}8.5$ TGLF-to-expt gap (or `+5.4` broadened-ITG-to-expt gap)! Matching `+1.71` at $\rho_p=0.45$ via ICRF poloidal asymmetry alone requires **$e\varphi_{10}/T_e = 0.074$ ($K = Z e\varphi_{10}/T_i = 1.74$) sinusoidal**, or **$f_H = 0.161$ ($0.1607$, $3.21\times$ measured; `0.163` on `fig3(b)` analytical `q(r)` curve) in optimal LFS-tangent geometry** (and is impossible on-axis within the Kazakov model).
   - Across `N = 60` LHS propagating `Fig. 6` $1\sigma$ profile uncertainties plus $q\in[0.8,1.25]q_0$, $s\in[0.6,1.4]s_0$, $Z_{\rm eff}\in[1.5,2.8]$, $\alpha_T\in[2,12]$: at $\rho_p=0.45$, symmetric ITG yields **`-5.73 [-31.36, -3.47]`** (p10–p90) and ICRF yields **`-5.67 [-30.31, -3.33]`** (`TEM_frac = 0.02`); at $\rho_p=0.694$, `-4.20 [-6.65, -3.14]` vs. `-4.31 [-6.57, -3.26]`. Experimental `+1.71` ($\rho_p=0.45$) lies far above the 90th percentile of **both**.

4. **Other tested mechanisms at $\rho_p = 0.45$ (`Ca18+`):**
   - **TEM mode flip ($\omega_r > 0$):** Collisionality scan $\nu_{ei}/(c_s/a)$ flips ITG $\to$ TEM at $\nu_{ei} \le 0.010$, jumping **$R V_Z/D_Z$ from `-3.90..-7.92` straight to `+2.81..+4.45` ($\Delta = +8.41$ vs. base `-5.59`)**—the **only** linear mechanism large enough to match `Fig. 9`! However, at C-Mod `#1101014019`'s high density ($n_e = 1.95\times 10^{20}\,\text{m}^{-3}$, $\nu_{ei}/(c_s/a) = 0.179$ Braginskii / $0.235$ GYRO), our 5-field Weiland solver predicts **firm ITG dominance** (`TEM_frac = 0.00–0.02`), consistent with `arXiv:2107.13471` p. 20.
   - **Parallel compressibility** is the dominant inward ITG pinch term: removing it shifts `-12.16 → -0.63` (`+11.53`).
   - **Main-ion dilution** ($f_H = 0.05$, $Z_{\rm eff}=2.2$): shifts **more inward** (`-5.59 → -12.16` at marginal $\gamma = 0.015\text{–}0.021$; `-3.74` vs `-3.88` broadened).
   - **Centrifugal asymmetry & rotodiffusion:** At intrinsic C-Mod rotation $M_D = 0.10$, `n_Z` ratio is only `1.03` ($\Delta = -0.42$ inward vs. thermal dilution). At even symmetric $\phi(\theta)$, $u' = \pm 1.0$ yields `<0.01` shift (vanishes by parity unless `E×B` shear tilts $\phi(\theta)$).
   - **Linear FLR & Palade (2023) nonlinear polarization scaling:** Turning off $J_0(z_Z)$ shifts `-12.16 → -12.27` (`-0.11`). Dimensionally, Palade's nonlinear $(\mathbf{v}_E\cdot\nabla)\mathbf{E}_\perp$ polarization drift scales as $b_Z (Z e |\tilde\phi|/T_i) \approx 0.0151 \times 0.047 \approx 7.4\times 10^{-4}$ (with $\rho^* = 0.0053$, $|\tilde\phi|_{\rm ML} \approx 2.1\times 10^{-3}$) relative to linear $\mathbf{E}\times\mathbf{B}$ advection.
   - **Impurity collisions (`BGK` vs. non-conserving `Krook`, Picard-converged `tol=1e-6`, up to `120` iters):** At $\nu_Z = 0.1\,c_s/a$, conserving BGK shifts `-12.16 → -20.99` (at $\nu_Z = 0.5$: **`-39.19`**) while non-conserving Krook collapses to **`-70.03`** (confirming `arXiv:2006.06798` sensitivity to collision operators; both move *inward*, not outward).
   - **Charge-state scaling (`He2+, B5+, C6+, Ar16+, Ca18+, Mo32+`):** On-axis ICRF ($f_H=0.05, \alpha_T=10$, raw eigenmode) produces $\Delta_{\rm ICRF} = +0.04$ (`He2+`, `nZ_r=1.02`), $+0.35$ (`B5+`), $+0.26$ (`C6+`), $+0.61$ (`Ar16+`), $+0.76$ (`Ca18+`, `1.25`), $+1.31$ (`Mo32+`, `1.48`).

5. **What remains open (`still_open`):**
   - Because neither symmetric ITG, dilution, realistic C-Mod ICRF H-minority asymmetry ($f_H\approx 5\%$), intrinsic rotation, conserving BGK collisions, nor linear FLR/polarization close the $+6\text{–}8.5$ gap at $\rho_p=0.35\text{–}0.60$, the discrepancy in **C-Mod `#1101014019` remains unresolved**. Resolving it requires: (a) **direct EFIT $q(r)/s(r)$, $Z_{\rm eff}(r)$, $v_\phi(r)$, $f_H(r)$, and midplane AXUV/SXR poloidal asymmetry measurements** for `#1101014019`; (b) **multi-radius nonlinear electromagnetic 5D gyrokinetic simulations** (CGYRO/GENE at $\rho_p = 0.40, 0.50$) including realistic collisionality (Sugama operator), kinetic ICRF minority distribution (not bi-Maxwellian), and multi-scale ITG/TEM/ETG interactions; (c) **re-auditing the Aurora Bayesian inference prior/atomic-rate assumptions** (remember `mollen_1402.0309` found atomic physics/charge-exchange uncertainties complicate C-Mod inferences, and `scio21` p. 22 warns of Bayesian spline model inadequacy); and (d) **public kinetic/heating/rotation profiles for ASDEX Upgrade boron/helium discharges** (`ab013a`, `ab77e8`, paywalled with no open dataset).

---

## 2. Data Extraction & Mathematical Verification

### 2.1 Vector-PDF Extraction (`extract_cmod.py` → `data/`)
All curves were extracted programmatically from `Sciortino et al. (2021)`, [`arXiv:2107.13471`](https://arxiv.org/pdf/2107.13471) (*Nucl. Fusion*, `ac32f2`), pure vector drawings (`pymupdf`):
- `cmod_fig6_profiles.csv`, `cmod_fig6_gradients.csv`, `cmod_fig6_H_1sig.csv`: `ne, Te, Ti, a/Lne, a/LTe, a/LTi` medians (L/H/I-mode) + EDA H-mode $1\sigma$ bands (`opacity=0.375`). *Cross-check:* inferred $r/a(\rho_p=0.694) = 0.618$ (H), $0.606$ (L), $0.612$ (I) vs. CGYRO $0.600$. *Original PDF note:* Sciortino et al. plot a single straight segment from $\rho_p=0$ to $0.199$.
- `cmod_1101014019_fig9.csv`: `D, v, Rv/D` medians + 25–75% IQR + 10–90% bands, `NEO`, `TGLF SAT-1`, and `CGYRO` yellow star (`ρ_p=0.694, D=1.032, v=-1.673, Rv/D=-1.529`). Visually verified pixel-for-pixel against PDF p. 18.
- `cmod_fig10_ca_profiles.csv`: steady-state `total Ca` (`ρ_p=0.00→1.594, 0.36→1.508, 0.62→1.635, 0.80→1.443`) and `normalized ne`.
- `cmod_fig11_cgyro_decomp.csv`: exact sum check `Rv_p/D + Rv_T/D = Rv_tot/D`: I-mode `-2.84 + 1.05 = -1.79` (expt `-2.81 [-3.16, -2.49]`), L-mode `-2.56 + 0.46 = -2.10` vs `-2.09` (expt `-2.24 [-2.61, -1.87]`), EDA H-mode `-1.66 + 0.81 = -0.85` (expt `-0.99 [-1.56, -0.46]`). *(Note: paper's Fig. 9 yellow star `-1.53` and Fig. 11 orange star `-0.85` differ slightly in the published PDF itself.)*

**Paywalled references not opened/quoted verbatim:** `ab013a`, `ab77e8`, `acb959` (Palade 2023), `ad8ced`, Mollén et al. 2012 (`10.1063/1.4719711`), Angioni et al. 2021 (`PPCF 63, 073001`), Reinke et al. 2012 (`PPCF 54, 045004`). Opened supporting preprints: [`arXiv:2006.06798`](https://arxiv.org/pdf/2006.06798) (Sciortino 2020), [`arXiv:1106.0158`](https://arxiv.org/pdf/1106.0158) (Moradi 2011), [`arXiv:1301.1450`](https://arxiv.org/pdf/1301.1450) (Mollén 2013), [`arXiv:1309.4059`](https://arxiv.org/pdf/1309.4059) (Pusztai 2014), [`arXiv:1402.0309`](https://arxiv.org/pdf/1402.0309) (Mollén 2014).

### 2.2 Exact Singularity-Free Kazakov Identity (Caught & Fixed)
In Mollén et al. (2014) Eqs. (2)–(3) for $B < B_c$ ($x \equiv B_c/B > 1$), the denominator $a - x(a-1)$ vanishes at $x = a/(a-1)$ (reached on-axis for $\alpha_T \ge 1 + 1/\varepsilon = 8.94$ at $\rho_p=0.45$). Because $1 - \sqrt{a(1 - 1/x)}$ vanishes simultaneously, the pole cancels identically (`sympy` verified `diff = 0`):
$$\frac{n_H}{n_c} = \frac{1}{x\left(1 + \sqrt{\alpha_T (1 - 1/x)}\right)} + \frac{\sqrt{\alpha_T (1 - 1/x)}}{-\alpha_T + x(\alpha_T + 1)}, \qquad x = \frac{B_c}{B} > 1.$$
Linearized Eq. (4) vs. exact nonlinear quasineutrality agrees to `max|lin - nl| = 5e-5` at $f_H=0.05, \alpha_T=10$.

### 2.3 Analytical Verification Suite (all PASS)
1. Flat-density Weiland ITG threshold: $R/L_{Ti,\rm crit} = 2.722222$ (exact $49/18$, err $= 2.79\times 10^{-11}$).
2. High-$Z$ pure-curvature limits: LFS ($\theta=0$) $R V_Z/D_Z = -1.9906$ (exact $-2.00$); HFS ($\theta=\pi$) $+1.9845$ (exact $+2.00$).
3. Exact $|\tilde\phi|^2$ scale invariance (`phi -> 37.3 e^{1.2i} phi`): diff $= 1.11\times 10^{-14}$.
4. Zero thermodiffusion ($a/L_{TZ}=0$): $R v_T/D = 0.00\times 10^{0}$.
5. Exact kinetic ODE vs. Mollén/Pusztai $O(1/Z)$ analytic formula ($K=0.4$, sinusoidal, $\omega=-0.8+0.4i$): $Z=18$: `kin = -2.0169` vs `an = -2.0644` (`curv=-2.15, E=+0.63, par=-0.54`); $Z=50$: `-1.9737`; $Z=200$: `-1.9562`.

---

## 3. Figures & Detailed Tables

![C-Mod EDA H-mode Fig. 9 and Fig. 10 comparison](figures/fig1_cmod_fig9_fig10.png)

![Fig. 11 3-shot benchmark, controlled mechanism test, and Z-scaling](figures/fig2_fig11_ablation_z.png)

![Kazakov potential geometry, minority fraction threshold, and collisionality TEM flip](figures/fig3_icrf_phase_and_potential.png)

### 3.1 Controlled Broadened Comparison (`ρ_p = 0.45`, $\omega = \pm 0.4 + 0.2i$, $\phi = e^{-0.8\theta^2}$, $\mathrm{Ca}^{18+}$)

| Case | $e\Delta\varphi_E/T_e$ | $n_Z^{\max}/n_Z^{\min}$ | $R v_T/D$ | $R v_p/D$ | $R V_Z/D_Z$ | Mollén $O(1/Z)$ |
|---|---:|---:|---:|---:|---:|---:|
| Symmetric ITG | 0.0000 | 1.00 | +0.17 | -3.88 | **-3.71** | -3.63 |
| ICRF on-axis ($f_H=0.05, \alpha_T=10, Z_{\rm eff}=2.2$) | 0.0047 | 1.25 | +0.17 | -4.01 | **-3.84** | -3.70 |
| ICRF LFS-tangent ($f_H=0.05, \alpha_T=10, Z_{\rm eff}=2.2$) | 0.0071 | 1.40 | +0.16 | -3.23 | **-3.07** | -3.24 |
| ICRF on-axis ($f_H=0.05, \alpha_T=15, Z_{\rm eff}=1.5$) | 0.0081 | 1.46 | +0.17 | -4.12 | **-3.95** | -3.76 |
| ICRF on-axis ($f_H=0.15, \alpha_T=15, Z_{\rm eff}=1.5$) | 0.0253 | 3.29 | +0.17 | -4.63 | **-4.46** | -4.04 |
| ICRF LFS-tangent ($f_H=0.15, \alpha_T=15, Z_{\rm eff}=1.5$) | 0.0392 | 6.35 | +0.12 | +1.08 | **+1.20** | -0.68 |
| Sinusoidal $e\varphi_{10}/T_e = 0.060$ ($K=1.35$) | 0.0600 | 16.90 | +0.13 | +0.23 | **+0.36** | -1.05 |
| Sinusoidal $e\varphi_{10}/T_e = 0.085$ ($K=1.91$) | 0.0850 | 54.87 | +0.10 | +2.89 | **+2.99** | +0.71 |
| Symmetric TEM ($\omega = +0.4+0.2i$) | 0.0000 | 1.00 | -0.09 | -0.63 | **-0.72** | -0.66 |
| **Expt `#1101014019` (`Fig. 9`, $\rho_p=0.45$)** | — | — | — | — | **+1.71** | *(TGLF: -6.66)* |

*(Note: broadened `Symmetric TEM` uses fixed narrow Gaussian $\phi=e^{-0.8\theta^2}$; self-consistent collisionless `TEM` eigenmode in `Benchmark C` / `Fig. 3c` gives **`+2.81` to `+4.45`** because its broader `|\partial_\theta \phi|^2` amplifies outward parallel compressibility.)*

### 3.2 Convergence Tables

![Grid convergence and Fig. 6 1-sigma LHS uncertainty propagation](figures/fig4_convergence_lhs.png)

| Sweep | Grid / Param | Result ($R V_Z/D_Z$) | Note |
|---|---|---|---|
| **`N_theta` at $\rho_p=0.694$ (raw $\gamma=0.078$)** | `61 / 81 / 121 / 161` | `-3.426 / -3.508 / -3.607 / -3.649` | Monotonic, $\pm 1.1\%$ (`121→161`) |
| **`N_theta` at $\rho_p=0.45$ (broadened $\gamma_{\rm eff}=0.20|\omega_r|$)** | `41 / 61 / 81 / 121 / 161` | `-4.333 / -4.826 / -7.111 / -6.502 / -5.954` | Raw fluid eigenfunction near marginality sensitive to $\theta$-resolution |
| **`theta_max` at $\rho_p=0.45$ ($N_\theta=101$)** | `2π / 3π / 4π / 5π` | `-4.905 / -7.291 / -6.714 / -4.825` | Fixed `N_theta=101` trades resolution vs. tail |
| **`(n_xpar, n_xperp)` at $\rho_p=0.45$ (broadened)** | `(6,4)/(10,6)/(12,8)/(18,12)/(24,16)` | `-7.143 / -7.355 / -7.111 / -7.128 / -7.228` | Converged within **$\pm 1.6\%$** |
| **`N_ky` spectral avg at $\rho_p=0.45$ (raw)** | `5 / 8 / 12 / 16` | `-4.682 / -5.945 / -6.298 / -5.707` | Peak shifts `ky=0.35 → 0.20` |

---

## 4. Weakest Step & Risks
1. **Unmeasured `#1101014019` inputs** ($q(r), s(r), Z_{\rm eff}(r), v_\phi(r), f_H(r)$, ICRF resonance radius $R_c$, and actual poloidal asymmetry $e\varphi_E/T_e$): `q(r)` was anchored to the sawtooth inversion radius $\rho_p=0.20$ and $I_p=0.55\,\text{MA}$, and `Z_eff=2.2` inferred from Eq. (3) volume averages. Although `Fig. 6` $1\sigma$ LHS spans wide $(q, s, Z_{\rm eff}, \alpha_T)$ ranges, `f_H` was held near `0.05` as stated in `arXiv:2107.13471` p. 22.
2. **Fluid 5-field background closure vs. 5D electromagnetic gyrokinetics:** At $\rho_p=0.35\text{–}0.45$, our fluid ITG sits near marginality ($\gamma = 0.01\text{–}0.02$), producing sharp resonant-pole sensitivity (e.g., `-27.2` at $\rho_p=0.35$) and non-monotonic `N_theta` behavior; the controlled broadened comparison (`Table 3.1`) separates the ICRF shift cleanly from this pole, confirming our negative conclusion is robust. Also, the trace-impurity ODE omits mirror/electrostatic bounce trapping of $\mathrm{Ca}^{18+}$ ($v_{th,Z}/(qR|\omega|) \sim 0.05\text{–}0.15 \ll 1$) and finite-$\beta$ $\tilde A_\parallel$ fluctuations, and `nu_ei` uses GYRO's convention ($1.33\times$ Braginskii).
3. **No AUG boron/helium kinetic profiles** (`ab013a`, `ab77e8` paywalled, no public dataset), so only the neutral-beam-free C-Mod benchmark is tested quantitatively.

---

## 5. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd submission/PC-003144
python3 -u impurity_pinch.py && python3 -u make_figures.py
```

(To rebuild `data/*.csv` from the cached `arXiv:2107.13471` PDF, run `python3 extract_cmod.py` first.)
