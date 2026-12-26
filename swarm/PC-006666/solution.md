# Cross-Helicity Scaling of the Inertial-to-Transition-Range Spectral Break Wavenumber Under the Helicity Barrier (PC-006666)

**Recommended verdict:** `partial` (decisive observational refutation of a rigid $k_{\perp,1}\rho_i \propto (1-|\sigma_c|)^{1/4}$ shift across PSP Encounters E01–E23, exact FLR-MHD theoretical comparison, and synthetic-spectrum bias/EIV calibration; full mechanistic isolation of why solar-wind expansion/inhomogeneity/kinetic damping suppresses the simulation scaling requires 3D expanding hybrid/FLR-MHD turbulence simulations beyond a 2-core CPU budget, and single-window $\sigma_c$ noise leaves open a weak sub-$1/4$ effect $\gamma \in [0, 0.08]$ or pre-break shoulder broadening).

---

## 1. Executive Summary

Using NASA Parker Solar Probe (PSP) full-cadence (`292.97 Sa/s`) three-axis FIELDS fluxgate magnetometer data (`PSP_FLD_L2_MAG_RTN`), SWEAP SPAN-i/SPC Level-3 proton moments (`PSP_SWP_SPI_SF00_L3_MOM`, `PSP_SWP_SPC_L3I`), and RFS quasi-thermal noise (`PSP_FLD_L3_SQTN_RFS_V1V2`) streamed directly from CDAWeb HAPI, we analyze **1,619 stratified 6-minute intervals** across **22 PSP encounters (E01–E10, E12–E23; `2018-11-02` to `2025-03-26`, $r = 11.7\text{–}45.9\,R_\odot$)** — more than doubling the 10-encounter span of McIntyre et al. (2024/2025, `arXiv:2407.10815`, *Phys. Rev. X* 15, 031008). E11 had no public RFS QTN data, and E24 returned HAPI status 1201 in our `no-DQF` query.

**Core findings:**
1. **Positive controls reproduce *PRX* 2025 exactly:** Transition-range spectral index $\alpha_T$ steepens monotonically with $|\sigma_c|$ above $\simeq 0.4$ (median $3.40 \to 3.43 \to 3.59 \to 3.93 \to 4.18$ across $|\sigma_c|$ quintiles; at $\beta_i \le 0.5$, $3.47 \to 4.35$) and drops monotonically with $\beta_i$ ($4.48$ at $\beta_i\in[0.01,0.1]$ to $3.36$ at $\beta_i\in[1,10]$). Multivariate regression confirms $\partial\alpha_T/\partial|\sigma_c| = +0.376 \pm 0.168$, $\partial\alpha_T/\partial\log_{10}\beta_i = -0.346 \pm 0.089$, and $\partial\alpha_T/\partial\sigma_p^{\rm LH} = +1.735 \pm 0.208$ ($n=790$, $G=22$ encounters).
2. **A rigid $k_{\perp,1}\rho_i \propto (1-|\sigma_c|)^{1/4}$ scaling is decisively rejected across all 3PL/2PL/stacked estimators:**
   - Unconditional (`M0`, $n=768$, $\sigma_p^{\rm LH} < 0.5$): $\hat\gamma = -0.099 \pm 0.058$ (95% encounter-cluster bootstrap CI $[-0.215, +0.004]$).
   - McIntyre fixed-$2\pi\rho_i/V_{\rm rel}$ binning (`M1`, 8 bins, $n=768$): $\hat\gamma = -0.136 \pm 0.030$ (`-0.117` to `-0.149` across 4–16 bins; $12.9\sigma$ below $+0.25$).
   - Core-environment multivariate (`M2`, controlling $r, \beta_i, \sin\theta_{BV}, V_{\rm rel}$; $R^2=0.730$): $\hat\gamma = -0.084 \pm 0.030$ (CI $[-0.143, -0.028]$; $11.0\sigma$ below $+0.25$).
   - Encounter fixed effects (`M6`): $\hat\gamma = -0.083 \pm 0.031$ (CI $[-0.143, -0.028]$).
   - Active helicity-barrier subset (`M7`, $\beta_i \le 0.5$ and $|\sigma_c|\ge 0.4$, $n=389$): $\hat\gamma = -0.116 \pm 0.031$ (CI $[-0.172, -0.049]$).
   - Controlling transition steepness $\alpha_T$ (`M4`, $R^2=0.804$): $\hat\gamma = -0.015 \pm 0.028$ (CI $[-0.071, +0.037]$; $9.4\sigma$ below $+0.25$).
   - Full plasma controls (`M3`, adding $\tau=T_p/T_e, \sigma_r, \delta B/B_0, \sigma_p^{\rm LH}, f_{\rm ICW,rem}$; $R^2=0.807$): $\hat\gamma = +0.029 \pm 0.019$ (CI $[-0.010, +0.068]$; $11.9\sigma$ below $+0.25$).
   - Full plasma + $\alpha_T$ (`M4+M3`, $R^2=0.837$): $\hat\gamma = +0.065 \pm 0.023$ ($8.2\sigma$ below $+0.25$).
   - Non-parametric local-slope crossing at $-\mathrm{d}\log P/\mathrm{d}\log f = 2.3$ ($\beta_i\le 0.5$, $n=898$): $\hat\gamma = +0.056 \pm 0.025$ (CI $[+0.007, +0.106]$; $7.7\sigma$ below $+0.25$).
   - Unsmeared stacked spectra in $k_{\rm tot}\rho_i = 2\pi f_{\rm sc}\rho_i/V_{\rm rel}$ ($\beta_i\le 0.5, \sigma_p^{\rm LH}<0.5$, $n=904$): WLS sharp-3PL $\hat\gamma = -0.141 \pm 0.032$ ($12.4\sigma$ below $+0.25$), WLS slope-$2.5$ pivot $\hat\gamma = -0.054 \pm 0.030$ ($10.3\sigma$ below $+0.25$, OLS $-0.011$); narrow-angle $k_\perp\rho_i$ ($\theta_{BV}\in[25^\circ,55^\circ]$, $n=370$): WLS sharp-3PL $\hat\gamma = -0.112 \pm 0.058$, slope-$2.5$ pivot $\hat\gamma = -0.042 \pm 0.052$.
3. **Physical discovery — spectral-shape steepening & shoulder peel-off, not rigid break translation:** Unsmeared stacked spectra (`fig5_stacked_spectra.png`, `fig6_theory_vs_data.png`) reveal that increasing $|\sigma_c|$ from $0.22$ to $0.95$ causes **both** the inertial slope $\alpha_I$ ($1.69 \to 1.96$) and the transition slope $\alpha_T$ ($3.00 \to 4.03$; peak local slope $3.28 \to 4.42$) to steepen. Consequently, the high-$|\sigma_c|$ spectrum peels gently below the low-$|\sigma_c|$ curve near $k_{\rm tot}\rho_i \approx 0.10\text{–}0.20$ (shifting a low threshold `sl22` downward: $0.212 \to 0.131$, slope $+0.211$), pivots rigidly at $-\mathrm{d}\log P/\mathrm{d}\log k = 2.5$ ($k_{\rm tot}\rho_i \approx 0.24\text{–}0.28$, slope $-0.011$; $k_\perp\rho_i \approx 0.14$ for $\theta_{BV}\in[25^\circ,55^\circ]$), and pushes the piecewise sharp-3PL corner *upward* ($0.207 \to 0.311$, slope $-0.123$). Exact Frisch–Waugh accounting confirms $\Delta\gamma_{M2\to M4} = -0.0835 - (-0.0150) = -0.0685 = (+0.1290)\times(-0.5311)$ from $\partial\log k_1/\partial\alpha_T = +0.129 \pm 0.010$ and $\partial\alpha_T/\partial\log_{10}(1-|\sigma_c|) = -0.531 \pm 0.081$.
4. **Taylor projection & plasma-scale decomposition (falsifying naive $k_{\perp,1}\rho_i$ and apparent $\tau$ correlations):** Direct regression of raw spacecraft break frequency gives
   $$f_1 \propto B_0^{+0.725\pm 0.069}\,n_e^{+0.077\pm 0.036}\,T_{p,\perp}^{+0.119\pm 0.065}\,T_e^{-0.098\pm 0.215}\,V_{\rm rel}^{+0.593\pm 0.141}\,(\sin\theta_{BV})^{+0.094\pm 0.033}\,r^{+0.041\pm 0.267}$$
   ($n=752, R^2=0.487$). Pure quasi-perpendicular Taylor-advected $k_{\perp,1}\rho_i = \text{const}$ would require $(+1, 0, -0.5, 0, +1, -1)$; instead, $\partial\log(k_{\perp,1}\rho_i)/\partial\log\sin\theta_{BV} = +1.086 \pm 0.041$ (`+0.999 ± 0.106` at $\theta_{BV}\ge 30^\circ$, bending to $+0.355 \pm 0.248$ at $\theta_{BV}\ge 45^\circ, n=128$), showing $f_1$ is nearly independent of $\theta_{BV}$ below $\sim 45^\circ$ (consistent with parallel/cyclotron/isotropic onset or critical-balance projection breakdown). Moreover, an *apparent* match to the theoretical FLR electron-dispersion factor $c(\tau)=3/16+1/(4\tau)$ (`log_ctau = -0.820 ± 0.131`, `log_tau = +0.298 ± 0.065`) is **falsified** when $T_{p,\perp}$ and $T_e$ are separated: $T_e$ shows zero effect ($-0.098 \pm 0.215$), proving the $\tau=T_p/T_e$ slope is pure $T_p$ self-correlation ($\rho_i \propto T_p^{1/2}$ while $f_1 \propto T_p^{+0.12}$).
5. **Synthetic-spectrum calibration (incl. smooth breaks, residual ICWs, and $\sigma_c$ EIV dilution):** Using real PSP parameter tuples (`synthetic_calibration.py`, $N_{\rm sim}=1,000$ and large convergence check $N_{\rm sim}=3,000$), a true sharp-break $\gamma=0.25$ is recovered at $+0.241\pm 0.006$ (`M1`), $+0.190\pm 0.012$ (`M2`), and $+0.219$ (`M4`). Under a smooth $n=2$ break with $\alpha_T(|\sigma_c|)$ steepening, $\gamma=0.25$ drops to $+0.142\pm 0.008$ (`M2`), $+0.149\pm 0.009$ (`M1`), $+0.142\pm 0.008$ (`M4`) — still $5.4\sigma\text{–}9.1\sigma$ above observed PSP! Even adding extreme errors-in-variables noise $\sigma(\sigma_c)=0.15$ yields $+0.081\pm 0.011$ (`M2`), $+0.086\pm 0.013$ (`M1`), $+0.084\pm 0.011$ (`M4`) — still rejecting $\gamma=0.25$ at $5.1\sigma$ (`M2`), $6.8\sigma$ (`M1`), and $3.3\sigma$ (`M4`), while single-interval `sl23` drops to $+0.069\pm 0.017$ (consistent with observed $+0.056\pm 0.025$, $z=-0.44$). Conversely, smooth $n=2$ with $\gamma_{\rm true}=0.00$ yields `M2 = -0.028 ± 0.006`, `M1 = -0.044 ± 0.010`, `M4 = -0.017 ± 0.006`, matching observed PSP (`M2: z=-1.78`, `M4: z=+0.07`)!
6. **FLR-MHD theoretical result (`theory_flrmhd.py`):** Exact third-order flux laws of Sasmal & Banerjee (2026, `arXiv:2604.28165`, Eqs. 36–41) prove global stationarity fails under strong imbalance and fix the barrier heating rate $\varepsilon_1-\varepsilon_2$, but contain no scale-dependent transfer timescale and **do not** constrain $k_{\perp,1}\rho_i$ or $\gamma=1/4$. From the exact FLR-MHD linear dispersion relation (verified via SymPy from `2604.28165` Eqs. 1–3),
   $$\frac{\omega}{k_z v_A} = \sqrt{\alpha\!\left(\frac{1}{1-\Gamma_0(\alpha)} + \frac{Z}{\tau}\right)} = 1 + \underbrace{\left(\frac{3}{16} + \frac{Z}{4\tau}\right)}_{c(\tau,Z)} (k_\perp\rho_i)^2 + \mathcal{O}\big((k_\perp\rho_i)^4\big), \qquad \alpha = \tfrac{1}{2}k_\perp^2\rho_i^2,$$
   we contrast two candidate mechanisms using the exact identity $z_{\rm rms}^-/z_{\rm rms}^+ = \sqrt{(1-|\sigma_c|)/(1+|\sigma_c|)}$ (verified symbolically for arbitrary residual energy $\sigma_r$):
   - **H2 (LGS07 critical-balance dispersive decoupling $\omega/(k_z v_A) - 1 = z^-/z^+$):** asymptotes to $k_{\perp,1}\rho_i \sim c(\tau,Z)^{-1/2}((1-|\sigma_c|)/(1+|\sigma_c|))^{1/4}$ as $|\sigma_c|\to 1$ with finite $|\sigma_c|\to 0$ limit $1.768$ ($\tau=Z=1$). Non-perturbative Bessel roots give $\gamma_{\rm eff} = 0.328$ ($|\sigma_c|\in[0.4,0.9]$), $0.300$ ($[0.6,0.95]$), $0.273$ ($[0.8,0.99]$), $0.265$ ($[0.9,0.995]$), and $k_{\perp,1}\rho_i(0.9)=0.756$ (between Meyrand+2021 prefactor 1: $0.562$ and Squire+2023 prefactor 2: $1.125$), with $\eta = \partial\log k_1/\partial\log c(\tau) = -0.472$ (asymptote $-0.500$).
   - **H3 (Kinematic generalized-helicity bound $v_A/v_{\rm ph}=|\sigma_c|$):** asymptotes to $\gamma=1/2$ as $|\sigma_c|\to 1$ (Bessel $\gamma_{\rm eff}=0.816$ over $[0.4,0.9]$, $0.547$ over $[0.8,0.99]$), and unphysically diverges as $1/|\sigma_c|$ as $|\sigma_c|\to 0$.
   - Both H2 and H3 (and empirical H1, $\gamma=1/4$) are strongly rejected in PSP E01–E23 (`MA_LGS07_ctau`: $b=-0.050\pm 0.027$; `MA_LGS07_barrier`: $b=-0.081\pm 0.025$; `MB_kin_helicity`: $b=-0.072\pm 0.020$).

---

## 2. Literature Grounding (Opened Primary Sources Only)

| Paper | Venue / ID | Exact Result Used |
|---|---|---|
| Meyrand, Squire, Schekochihin & Dorland (2021) | *J. Plasma Phys.* 87 (`arXiv:2009.02828`) | Introduces helicity barrier in FLR-MHD; Eq. (13) empirically fits $k_\perp^*\rho_i \simeq (1-\sigma_c)^{1/4}$ across $\sigma_\varepsilon$ runs with $\alpha\simeq 4$ transition slope. |
| Squire, Meyrand, Kunz et al. (2022) | *Nat. Astron.* 6, 715 (`arXiv:2109.03255`) | Hybrid-kinetic simulations producing double-kinked spectrum ($-5/3 \to -4 \to -2.8$) and ICW emission under the helicity barrier. |
| Squire, Meyrand & Kunz (2023) | *ApJL* 957, L30 (`arXiv:2308.13048`) | Smooth broken-power-law fit (fn. 1) in decaying-imbalance hybrid run gives $k_\perp^*\rho_i \approx 2(1-\sigma_c)^{1/4}$ for $\sigma_c\gtrsim 0.8$; notes explicitly *"Although this scaling remains unexplained theoretically."* |
| McIntyre, Chen, Squire, Meyrand & Simon (2024/2025) | *Phys. Rev. X* 15, 031008 (`arXiv:2407.10815`) | PSP E01–E10 (12,334 6-min intervals, SCaM 2-axis from E02, Woodham bi-Maxwellian fits, $|\sigma_p|>0.7$ wavelet ICW mask, 3-power-law Eq. 2, $\alpha_K\le\alpha_T+0.1$). Finds $\beta_i\lesssim 0.5$ & $|\sigma_c|\gtrsim 0.4$ for $\alpha_T$; Sec. III.3.2 finds apparent $k_{\perp,1}\rho_i$ shift with $|\sigma_c|$ vanishes at fixed $2\pi\rho_i/V$. |
| Sasmal & Banerjee (2026) | `arXiv:2604.28165` | Derives exact FLR-MHD third-order laws (Eqs. 36–41) proving absence of global stationarity (double cascade $\varepsilon_1, \varepsilon_2$, ion heating rate $\varepsilon_1-\varepsilon_2$). Does not derive or test $\gamma=1/4$. |
| Li, Shi & Ding (2026) | *ApJ* 1011, 126 (`arXiv:2607.10516`) | Table 1 provides the exact E01–E24 PSP perihelion UTC windows reused here (and notes missing QTN in E08/E11). |

---

## 3. Data, Methods & Validation

### 3.1 PSP Dataset & Quality Control
- **Low-rate context (`fetch_context.py`):** Central 8 days around each E01–E24 Table 1 midpoint (`43,925` 6-min windows): `PSP_HELIO1HR_POSITION`, `PSP_FLD_L2_MAG_RTN_1MIN`, `PSP_FLD_L3_SQTN_RFS_V1V2` (with `V3V4` fallback), `PSP_SWP_SPI_SF00_L3_MOM` (E02–E24; `SC_VEL_RTN_SUN`, `VEL_RTN_SUN`, `T_TENSOR_INST` rotated along `MAGF_INST` for exact $T_{p,\perp}, T_{p,\parallel}$), and `PSP_SWP_SPC_L3I` (E01). Note: CDAWeb HAPI returned status 1201 when `density_quality_flag` was requested on pre-2023 `SQTN_RFS_V1V2`; omitting that column yielded `40,445` valid QTN+FOV$>0.1$ windows (`26,463` with $\beta_i\le 0.5$) across 22 encounters (`E01`–`E10`, `E12`–`E23`).
- **High-rate streaming (`stream_spectra.py`):** Stratified random sample of `1,800` candidate intervals across all 22 encounters (`1,129` with $\beta_i\le 0.5$, $r\in[11.4,46.5]\,R_\odot$, $f_{\rho,\perp}\in[0.04,12]\,$Hz). Full-cadence `PSP_FLD_L2_MAG_RTN` (`292.97 Sa/s`, 3 axes, `<1%` missing B) streamed through RAM via HAPI `format=binary`, matched to `SPI`/`SPC` velocity for exact inertial-range $\sigma_c, \sigma_r, \delta B/B_0$, anti-alias decimated $4\times$ to `73.24 Hz` (Nyquist `36.6 Hz`), and transformed via Morlet CWT ($\omega_0=6.0$, 64 log-spaced frequencies $0.012\text{–}24\,$Hz, COI-masked). High-frequency MAG noise floor is measured on raw `293 Hz` FFT in `50–120 Hz` (median $\sim 2.5\times 10^{-4}\,\mathrm{nT}^2/\mathrm{Hz}$).
- **Circular polarization sign validation:** Empirical check in `[0.15, 2.5] f_rho_tot` for $|\sigma_c|\ge 0.6, \beta_i\le 0.5$ confirmed that physical left-handed (LH) ICW waves have the **same** sign in our local field-aligned triad $(\hat e_1, \hat e_2, \hat b_0)$ for both $B_{R0}>0$ and $B_{R0}<0$ (no `sign(B_R)` flip needed): setting $\sigma_p^{\rm LH} = -\sigma_p$ gives mean `+0.185` ($B_{R0}>0, n=335$) and `+0.146` ($B_{R0}<0, n=546$).
- **Reaction-wheel tone masking & offline refit (`refit_from_npz.py`):** Initial raw-rFFT spike detection suffered false positives from $\chi^2_2$ noise in steep $f^{-4}$ spectra (truncating `f_max_snr` to `3.09 Hz`). Re-running offline on the saved Morlet-smoothed unmasked PSDs `psd_10` flagged genuine spacecraft tones cleanly (`11.6–18.9 Hz`, top bin `13.13 Hz` in `385/1619` spectra), restoring `f_max_snr` median to **`14.81 Hz`** and yielding `811` intervals passing $\alpha_K \le \alpha_T + 0.1$ (`790` with `rmse < 0.25`, interior breaks; `768` with $\sigma_p^{\rm LH}<0.5$; medians: $\alpha_I=1.685, \alpha_T=3.922, \alpha_K=2.555, f_1=1.981\,$Hz, $f_2=7.182\,$Hz, $k_{\perp,1}\rho_i=0.132, k_{\perp,2}\rho_i=0.469$).

### 3.2 `MAG_RTN` vs `SCaM` Cross-Check & Convergence Tables (`data/crosschecks.json`)

| Check | Result |
|---|---|
| `MAG_RTN` vs 3-axis `SCaM` (E01, 3 windows) | Median PSD ratio `0.1–5 Hz`: `0.99997` (0.67% rel. std), `0.99988` (1.26%), `1.00042` (2.09%); $|\sigma_p|\le 0.7$ $f_1$: `0.64312 vs 0.64312 Hz`, `1.759 vs 1.766 Hz`, `0.03963 vs 0.03963 Hz`. |
| `MAG_RTN` vs 2-axis `SCaM` (`v,w`; E06/E10/E13, 5 windows) | Median PSD ratio `0.675–0.819` ($\approx 2/3$ expected); $f_1$: `0.979 vs 1.020`, `0.798 vs 0.801`, `0.228 vs 0.229`, `0.124 vs 0.122`, `0.143 vs 0.119 Hz`. |
| Morlet frequency-grid convergence (`nf = 48 / 64 / 96`, sharp 3PL $f_1$) | E06: `0.965 / 1.024 / 1.004 Hz`; E10: `0.232 / 0.224 / 0.231 Hz`; E13: `0.115 / 0.119 / 0.122 Hz`; E21: `0.088 / 0.086 / 0.088 Hz` ($\le 3\%$ variation). |
| Minimum transition width (`refit`: `0.22` vs `0.30` dex) | `M2` $\hat\gamma$: `-0.0835 ± 0.0304` ($n=768$) vs `-0.0845 ± 0.0317` ($n=272$, CI `[-0.1602, -0.0234]`). |
| Encounter-cluster bootstrap convergence (`M2`, `B = 500 / 2000 / 6000`) | `se_boot = 0.0310 / 0.0297 / 0.0296`; 95% CI `[-0.1463, -0.0277]` vs `[-0.1430, -0.0280]` vs `[-0.1426, -0.0264]`. |
| Synthetic calibration convergence ($N_{\rm sim}=1000 \to 3000$, smooth $n=2$) | $\gamma=0.25$: `M2 +0.150±0.013 -> +0.142±0.008`, `M1 +0.164±0.015 -> +0.149±0.009`, break bias `+0.066 -> +0.064 dex`. $\gamma=0.00$: `M2 -0.050±0.011 -> -0.028±0.006`, `M1 -0.053±0.017 -> -0.044±0.010`, bias `+0.019 -> +0.014 dex`. |

---

## 4. Main Results

### 4.1 Model Ladder & Causal/DAG Decomposition (`analysis_results.json`, $G=22$ encounters)

| Model | $n$ | $R^2$ | $\hat\gamma$ (`log(1-|σ_c|)`) | Cluster SE | 95% Enc. Boot CI | Huber | $z$ vs $0.25$ |
|---|---|---|---|---|---|---|---|
| `M0` Unconditional | 768 | 0.012 | `-0.0987` | 0.0581 | `[-0.2150, +0.0041]` | `-0.0863` | `-6.00` |
| `M1` Fixed $2\pi\rho_i/V_{\rm rel}$ (8 bins, McIntyre) | 768 | — | `-0.1355` | 0.0300 | `[-0.194, -0.077]`* | — | `-12.87` |
| `M2` Core env ($r,\beta_i,\sin\theta_{BV},V_{\rm rel}$) | 768 | 0.730 | `-0.0835` | 0.0304 | `[-0.1430, -0.0280]` | `-0.0955` | `-10.97` |
| `M3` Full plasma ($+\tau,\sigma_r,\delta B/B_0,\sigma_p^{\rm LH},f_{\rm ICW}$) | 686 | 0.807 | `+0.0291` | 0.0186 | `[-0.0099, +0.0681]` | `+0.0025` | `-11.90` |
| `M4` Core env $+\alpha_T$ | 768 | 0.804 | `-0.0150` | 0.0283 | `[-0.0713, +0.0374]` | `-0.0351` | `-9.37` |
| `M4+M3` Full plasma $+\alpha_T$ | 686 | 0.837 | `+0.0652` | 0.0227 | `[+0.0149, +0.1116]` | — | `-8.16` |
| `M5` Core env $+2\pi\rho_i/V_{\rm rel}$ (`VIF=4.25`) | 768 | 0.708 | `-0.0531` | 0.0276 | `[-0.1062, -0.0007]` | `-0.0597` | `-10.98` |
| `M6` Within-encounter FE | 768 | 0.733 | `-0.0833` | 0.0305 | `[-0.1433, -0.0282]` | `-0.0987` | `-10.93` |
| `M7` $\beta_i \le 0.5$ | 422 | 0.709 | `-0.1077` | 0.0359 | `[-0.1761, -0.0357]` | `-0.1290` | `-9.96` |
| `M7` $\beta_i \le 0.5$ & $|\sigma_c|\ge 0.4$ | 389 | 0.680 | `-0.1157` | 0.0308 | `[-0.1717, -0.0490]` | `-0.1380` | `-11.87` |
| `M7` $\beta_i > 0.5$ | 346 | 0.730 | `-0.0453` | 0.0411 | `[-0.1262, +0.0292]` | `-0.0394` | `-7.18` |
| `MA` LGS07 $(1-|\sigma_c|)/(1+|\sigma_c|) + c(\tau)$ | 752 | 0.767 | `-0.0502` | 0.0265 | `[-0.1003, -0.0008]` | `-0.0661` | `-11.33` |
| `MB` Kinematic $(1-|\sigma_c|)/|\sigma_c|$ ($|\sigma_c|\ge 0.4$) | 662 | 0.761 | `-0.0720` | 0.0197 | `[-0.1080, -0.0327]` | `-0.0755` | `-16.35` (vs 0.5: `-29.0`) |
| `MC` $k_{\perp,1}d_i$ norm | 768 | 0.729 | `-0.0492` | 0.0263 | `[-0.1019, -0.0017]` | `-0.0578` | `-11.38` |

*(`M1` uses pooled inverse-variance Wald 95% CI $\pm 1.96\,\mathrm{SE}$.)*

### 4.2 Key Sensitivity Checks (`analysis_results.json`)
- **Break fitters:** `sh07` `-0.084±0.030`, `sm2` `-0.080±0.031`, `sm4` `-0.070±0.026`, `pl2` `-0.100±0.026`, `pl2s` `-0.091±0.024`, `sl21` `+0.062±0.031`, `sl23` (`β_i≤0.5`) `+0.056±0.025`, `sl25` `+0.049±0.043`.
- **ICW polarization masks:** $|\sigma_p|\le 0.5$: `-0.075±0.027`; $|\sigma_p|\le 0.3$: `-0.059±0.023`; unmasked: `-0.076±0.027`; strict `sp_coh_max < 0.35`: `-0.032±0.030`; strict `sp_lh_eff < 0.2`: `-0.053±0.030`.
- **Oblique angles:** $\theta_{BV}\ge 30^\circ$ ($n=329$): `-0.018±0.031` (`log_sinth = +0.999±0.106`); $\theta_{BV}\ge 45^\circ$ ($n=128$): `+0.050±0.042` (`log_sinth = +0.355±0.248`).
- **Epoch split:** E01–E10 (McIntyre epoch, $n=373$): `-0.043±0.044`; E12–E23 (new encounters, $n=395$): `-0.129±0.027`.
- **Definitions:** $\rho_{i,\rm iso}$: `-0.049±0.026`; $V_{\rm SW}$ (no $V_{\rm PSP}$): `+0.029±0.026`; $|\sigma_{c,\perp}|$: `-0.053±0.030`; `perp`-only `B`: `-0.012±0.023`.

### 4.3 Unsmeared Stacked Spectra (`stacked_results.json`)
Stacking in $k_{\rm tot}\rho_i = 2\pi f_{\rm sc}\rho_i/V_{\rm rel}$ (eliminating the $\sim 8\times$ $\sin\theta_{BV}$ smearing caused by $f_1$'s near-flatness in $\theta_{BV}$) for $\beta_i\le 0.5, \sigma_p^{\rm LH}<0.5$ ($n=904$):
- $|\sigma_c|$ bins (`0.22, 0.46, 0.66, 0.79, 0.88, 0.95`):
  - `sh_k1`: `0.207, 0.260, 0.208, 0.241, 0.262, 0.311` (WLS $\hat\gamma=-0.141\pm 0.032$, $z=-12.37$ vs $0.25$)
  - `sl22`: `0.212, 0.224, 0.167, 0.138, 0.133, 0.131` (slope $+0.211$, driven by $\alpha_I: 1.69\to 1.96$!)
  - `sl25`: `0.275, 0.257, 0.236, 0.238, 0.259, 0.276` (WLS $\hat\gamma=-0.054\pm 0.030$, $z=-10.27$ vs $0.25$)
  - $\alpha_I$: `1.69, 1.68, 1.76, 1.84, 1.90, 1.96`; $\alpha_T$: `3.00, 3.84, 3.36, 3.66, 3.67, 4.03`; peak local slope: `3.28, 4.11, 3.67, 3.97, 3.99, 4.42`.
- Fixed `2πρ_i/V_rel` tertile `T2` (`[0.089, 0.137]` s): `sl25 = 0.261, 0.242, 0.239, 0.265` (slope `-0.013`); `sh_k1 = 0.254, 0.239, 0.228, 0.287` (slope `-0.056`).
- Narrow-angle $k_\perp\rho_i$ ($\theta_{BV}\in[25^\circ,55^\circ]$, $n=370$): `sl25 = 0.141, 0.135, 0.147` (WLS $\hat\gamma=-0.042\pm 0.052$, $z=-5.64$ vs $0.25$); `sh_k1 = 0.115, 0.126, 0.142` (WLS $\hat\gamma=-0.112\pm 0.058$).

### 4.4 Synthetic Forward-Model Calibration (`synthetic_calibration.json`)
See `fig4_synthetic_calibration.png`. All simulations draw empirically from the 674 clean low-ICW PSP tuples with realistic $\alpha_T(|\sigma_c|,\beta_i)$ steepening, window-DOF variance, and MAG noise floor:
- **Sharp break, no ICW:** $\gamma_{\rm true}=0.25 \to$ `M2 = +0.190±0.012`, `M1 = +0.241±0.006`, `M4 = +0.219`; $\gamma_{\rm true}=0.00 \to$ `M2 = -0.022±0.011`, `M1 = -0.001±0.007`, `M4 = +0.017`.
- **Smooth break ($n=2$), no ICW ($N_{\rm sim}=3000$ LARGE):** $\gamma_{\rm true}=0.25 \to$ `M2 = +0.142±0.008` ($z=-7.19$ vs obs), `M1 = +0.149±0.009` ($z=-9.14$), `M4 = +0.142±0.008` ($z=-5.37$), `sl23 = +0.157±0.013` ($z=-3.58$); $\gamma_{\rm true}=0.00 \to$ `M2 = -0.028±0.006` ($z=-1.78$), `M1 = -0.044±0.010` ($z=-2.90$), `M4 = -0.017±0.006` ($z=+0.07$).
- **Smooth ($n=2$) + ICW bump (`0.3`):** $\gamma_{\rm true}=0.25 \to$ `M2 = +0.150±0.013` ($z=-7.04$), `M1 = +0.157±0.014` ($z=-8.80$), `M4 = +0.153±0.013` ($z=-5.40$).
- **Smooth ($n=2$) + $\sigma_c$ EIV noise (`0.08` / `0.15`):** $\gamma_{\rm true}=0.25 \to$ `M2 = +0.114±0.012` / `+0.081±0.011` ($z=-6.07$ / `-5.11`), `M1 = +0.131±0.013` / `+0.086±0.013` ($z=-8.19$ / `-6.82`), `M4 = +0.117` / `+0.084` ($z=-4.32$ / `-3.28`), `sl23 = +0.106±0.015` / `+0.069±0.017` ($z=-1.72$ / `-0.44`).

---

## 5. Figures
- `figures/fig1_controls_and_conv_bins.png`: $\alpha_T$ vs $\beta_i$, $\alpha_T$ vs $|\sigma_c|$, and $k_{\perp,1}\rho_i$ across fixed $2\pi\rho_i/V_{\rm rel}$ quantile bins.
- `figures/fig2_scaling_and_partial_residual.png`: Raw break wavenumber vs $1-|\sigma_c|$ (sharp, smooth $n=2$, 2PL) and Frisch–Waugh partial-residual plot for `M2`.
- `figures/fig3_forest_plot.png`: Forest plot of $\hat\gamma$ and 95% encounter-cluster bootstrap CIs across 23 specifications.
- `figures/fig4_synthetic_calibration.png`: Synthetic calibration recovery and bias across break shapes, ICWs, and $\sigma_c$ EIV dilution.
- `figures/fig5_stacked_spectra.png`: Unsmeared stacked compensated spectra in $k_{\rm tot}\rho_i$ showing the $\alpha_I/\alpha_T$ peel-off and rigid `sl=2.5` pivot vs $(1-|\sigma_c|)^{1/4}$.
- `figures/fig6_theory_vs_data.png`: FLR-MHD H1/H2/H3 theory curves vs observed stacked $k_{{\rm tot},1}\rho_i$ and narrow-angle $k_{\perp,1}\rho_i$, plus stacked $\alpha_I, \alpha_T, \max\text{-slope}, \alpha_K$ vs $|\sigma_c|$.

---

## 6. Limitations & Weakest Step
1. **No 3D expanding hybrid/FLR-MHD DNS:** We establish observationally that solar-wind turbulence in E01–E23 does not obey rigid $k_{\perp,1}\rho_i \propto (1-|\sigma_c|)^{1/4}$, and theoretically that `2604.28165` does not fix $\gamma$, while LGS07 dispersion gives H2 ($\gamma\to 1/4$). We cannot prove from PSP data alone whether the suppression relative to homogeneous simulations is caused primarily by plasma expansion, switchbacks/inhomogeneity, Landau/cyclotron damping, or the broad smooth transition shoulder.
2. **Level-3 partial moments & missing encounters:** Public CDAWeb HAPI lacks Woodham's private SPAN-i bi-Maxwellian fits; we rely on `SPI_SF00_L3_MOM` (`n_SPI/n_QTN > 0.1`, `T_TENSOR_INST` rotated along `MAGF_INST`) and `SPC` for E01. E11 lacks public QTN data; E24 returned HAPI 1201 under our `no-DQF` query.
3. **Single-window $\sigma_c$ EIV noise (weakest step):** $\sigma_c$ is evaluated on each 6-min window (not 1-hr background-referenced), so extreme measurement error $\sigma(\sigma_c)\gtrsim 0.15$ attenuates a true $\gamma=0.25$ down to $+0.07\text{–}+0.09$ on single-interval fits (rendering single-interval `sl23` consistent with $0.25$ at $z=-0.44$, though `M1`/`M2`/`M4` and unsmeared stacked `sl25` remain $3.3\sigma\text{–}10.3\sigma$ below $0.25$). The `M4+M3` residual $\hat\gamma=+0.065\pm 0.023$ and `sl22` shoulder shift ($+0.211$) also leave open a weak sub-$1/4$ broadening effect.
4. **Angle-projection caveat:** Below $\theta_{BV}\sim 45^\circ$, $f_1$ is nearly independent of $\theta_{BV}$ (`log_sinth = +1.09`), limiting pure-$k_\perp$ inference to the smaller oblique subset ($\theta_{BV}\ge 45^\circ, n=128$, and narrow-angle stack $n=370$).

---

## 7. Reproduction Command

Offline reproduction from compact saved data in `submission/PC-006666/data/` (regenerates `theory_flrmhd.json`, `analysis_results.json`, `stacked_results.json`, `figures/fig1–fig3,fig5`, ~90 s on 1 core; add `synthetic_calibration.py` ~15 min):
```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd submission/PC-006666 && \
python3 theory_flrmhd.py && \
python3 analyze_pc006666.py --data data/psp_spectra_E01_E23_refit.csv.gz --psd data/psp_spectra_E01_E23_refit_psd.npz --out-json analysis_results.json --boot-B 2000 && \
python3 stack_ktot.py && \
python3 synthetic_calibration.py --data data/psp_spectra_E01_E23_refit.csv.gz --n-sim 1000 --n-sim-large 3000 --out-json synthetic_calibration.json
```
*(Full raw NASA CDAWeb HAPI re-download: `fetch_context.py` [~3 min] $\to$ `stream_spectra.py --n-target 1800 --seed 2026 --tag E01_E23_n1800 --io-workers 6` [~24 min] $\to$ `refit_from_npz.py` [~5 min]; MAG-vs-SCaM & grid/window convergence: `check_scam_and_window_conv.py` [~2 min]. Note: `stack_analysis.py` is an earlier `k_perp*rho_i` stacker superseded by `stack_ktot.py`, which removes `sin(theta_BV)` projection smearing.)*
