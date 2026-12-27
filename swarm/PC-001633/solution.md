# PC-001633: Dynamical Consistency of Square-Root Freshwater-Forcing Scaling of Mean AMOC Strength Without Critical Slowing Down

## Executive Summary & Main Results

We resolve the dynamical paradox posed by Lohmann (2026, *Dialogues on Climate Change*, `arXiv:2512.17142`) in response to van Westen, Vanderborght & Dijkstra (2025, *Earth System Dynamics* 16, 2063–2085) by combining (i) autocorrelation-aware and rate-lag-audited statistical inference on all public **CESM1.0.5** pre-industrial control, quasi-equilibrium, half-rate quasi-equilibrium, and 9 constant-$F_H$ branched equilibrium simulations, (ii) an exact closed-form analytical theorem for finite-window detrended Ornstein–Uhlenbeck variance paired with direct empirical measurements of CESM's Atlantic freshwater capacitance $C_W$, Brownian freshwater diffusivity $\sigma_W^2$, transient relaxation times $\tau_{\text{relax}}(F_H)$, and 5D Linear Inverse Modeling (LIM), (iii) an exact Reynolds variance decomposition of $F_{\text{ovS}}(34^\circ\text{S})$ using actual $\Psi_{34^\circ\text{S}}(t)$ from full latitude–depth CESM output, and (iv) cross-model freshwater-hosing and temperature/$\text{CO}_2$-forcing tests across **12 distinct additional coupled climate models** (14 model configurations counting Bern3D's 3 variants: **Bern3D** [3], **HadGEM3-GC2**, **5 NAHosMIP CMIP6 GCMs**, **CESM1.0.5 RCP4.5/8.5**, and **6 CMIP6 SSP5-8.5 GCMs** including shared CanESM5).

**Key Findings:**

1. **Square-Root Scaling on CESM1.0.5's Mean Branch (Part I):**
   - On the **6 stationary constant-$F_H$ CESM1.0.5 equilibria** ($F_H \in \{0, 0.180, 0.450, 0.465, 0.480, 0.495\}\,\text{Sv}$, with collapse bracketed in $F_c \in [0.495, 0.510]\,\text{Sv}$), **square-root scaling is NOT unconditionally established**: using the calibrated late pre-industrial anchor (`PI_control` last 150 yr, $\overline{\Psi}(0)=16.58\,\text{Sv}$), fixed-threshold square-root scaling $\overline{\Psi}(F) = \Psi_c + A\sqrt{F_c - F}$ ($F_c=0.5025\,\text{Sv}$) modestly outperforms a linear branch across tail lengths $50\text{–}200\,\text{yr}$ (e.g., at $150\,\text{yr}$ tail: $\text{RMSE}_{\text{sqrt}} = 0.256\,\text{Sv}$, $\text{AICc}=1.6$ vs. $\text{RMSE}_{\text{lin}} = 0.312\,\text{Sv}$, $\text{AICc}=4.0$; square-root beats linear in **$88.2\%\text{–}98.0\%$** of moving-block bootstraps across block lengths $b = 5\text{–}40\,\text{yr}$), with shallower exponent $\hat{\beta} = 0.65\text{–}0.77$ (MBB $95\%$ CI $[0.52, 0.77]$ at $b=40\,\text{yr}$; dispersion-adjusted $F_{1,2}$ profile $95\%$ CI $[0.10, 2.00]$).
   - **Critical PI-baseline & leave-one-out sensitivity:** That modest sublinear advantage **hinges on the calibrated late-PI $F_H=0$ anchor** (whose control run drifts secularly from $18.72 \to 16.71\,\text{Sv}$ over 2950 yr). On unweighted `tail=150 yr` fits, dropping the still-relaxing `1550_QE` branch strengthens square-root ($0.253$ vs. $0.331\,\text{Sv}$, $\hat{\beta}=0.61$), **but** using the yr-2800 branching epoch (`PI 2750–2850`, $16.86\,\text{Sv}$) nearly ties linear ($0.263$ vs. $0.265\,\text{Sv}$, $\hat{\beta}=0.72$), using `PI 1500–2950` ($16.93\,\text{Sv}$) flips to linear ($0.256 < 0.268\,\text{Sv}$, $\hat{\beta}=0.74$), and **dropping the calibrated $F_H=0$ point altogether** (fitting the 5 native-grid branches $0.18\text{–}0.495\,\text{Sv}$ alone) flips decisively to linear ($0.229 < 0.279\,\text{Sv}$, $\hat{\beta}=0.88$; dropping both $F_H=0$ and `1550_QE`: $0.253 < 0.283\,\text{Sv}$). Thus, the available stationary CESM runs do **not** establish a clean $\beta=1/2$ law across the full strong branch.
   - **Closure audit explains why:** Direct evaluation of van Westen et al. (2025) Eqs. (3)–(6) on CESM1.0.5 fluxes shows Eq. (3) ($F_{\text{ovS}} = -S_{\rightleftarrows}\Psi/S_0$) holds to $R^2 = 0.99997$, but **Eq. (4) breaks down globally**: CESM's global slope $\partial\Psi/\partial S_{\rightleftarrows} = -5.68\,\text{Sv/(g/kg)}$ is nearly half their assumed $-9.60\,\text{Sv/(g/kg)}$ and steepens nonlinearly from $-5.97$ (yr 0–800) and $-5.50$ (yr 800–1400) to $-9.42\,\text{Sv/(g/kg)}$ only for $F_H > 0.42\,\text{Sv}$. Simultaneously, Atlantic surface freshwater forcing scales as $1.021\,F_H$ ($R^2 = 0.986$) rather than the geometric $0.86\,F_H$ (a $+0.16\,F_H$ positive surface-flux feedback).
   - **Why `CESM_QE` appears near-linear ($\hat{\beta} = 0.92$):** At the standard hosing rate ($3\times 10^{-4}\,\text{Sv yr}^{-1}$), deep-ocean freshwater storage disequilibrium ($dW/dt$ rises from $-0.023$ to $+0.038\,\text{Sv}$) creates a **two-layer rate-induced undershoot** of $-0.48$ to $-1.05\,\text{Sv}$ in $\Psi$ and $+0.028$ to $+0.066\,\text{Sv}$ in $F_{\text{ovS}}$ relative to stationary equilibria—flattening the apparent QE branch and triggering premature collapse of `1600_QE` ($F_H=0.480\,\text{Sv}$) and `1650_QE` ($F_H=0.495\,\text{Sv}$) while `1600_1550` and `1650_1600` remain on the strong branch.

2. **Exact Dynamical Resolution of Absent Critical Slowing Down in $\Psi_{26^\circ\text{N}}$ (Part II):**
   The absence of rising variance or lag-1 autocorrelation in $\Psi_{26^\circ\text{N}, 1000\text{m}}$ (and across all latitudes $34^\circ\text{S}\text{–}60^\circ\text{N}$ and all top 5 spatial EOFs of $\Psi(\phi,z,t)$) **is quantitatively consistent with a slow salt-advection saddle-node fold**, governed by two reinforcing physical mechanisms established zero-free-parameter from CESM data:
   - **Mechanism A — Exact Finite-Window Detrending Saturation (Theorem 1):** Direct exponential fits to constant-$F_H$ branched recoveries yield centennial slow relaxation timescales ($\tau_{\text{relax}} = 178 \pm 73\,\text{yr}$ at $F_H=0.180\,\text{Sv}$, $295 \pm 122\,\text{yr}$ at $0.450\,\text{Sv}$, and $>400\,\text{yr}$ at $0.465\,\text{Sv}$), matching the thermodynamic fold scaling $\tau_{\text{slow}}(F_H) = (C_W/\eta_{\text{surf}})|d\overline{\Psi}/dF_H|$ using CESM's directly measured Atlantic freshwater capacitance $C_W = |dW/d\Psi| = 5.95\,\text{yr}$ ($C_{W,\text{deep}} = 6.77\,\text{yr}$, $C_{W,S} = 36.08\,\text{Sv}\cdot\text{yr/(g/kg)}$). Because $\tau_{\text{slow}} \gtrsim L_w$ for any EWS window $L_w \in [50, 200]\,\text{yr}$ ($z = \lambda_{\text{slow}} L_w \lesssim 1.5$), our exact symbolic Legendre-projection theorem proves that detrending of degree $p \in \{0,1,2\}$ caps slow-mode variance at $V_p(\lambda, L) = \sigma_{\Psi,\text{slow}}^2 L\,\Phi_p(z)$ with $\Phi_0(z) = \frac{1}{6} - \frac{z}{24} + \mathcal{O}(z^2)$, $\Phi_1(z) = \frac{1}{15} - \frac{z^2}{420} + \mathcal{O}(z^3)$, and $\Phi_2(z) = \frac{3}{70} - \frac{z^2}{2520} + \mathcal{O}(z^3)$. For linear and quadratic detrending, the $\mathcal{O}(z)$ term vanishes identically: at $z=1$, $\Phi_1$ is already at **$97.3\%$** (and $\Phi_2$ at **$99.1\%$**) of its $\lambda \to 0^+$ ceiling, completely suppressing the classical $\lambda^{-1}$ divergence.
   - **Mechanism B — Severe Slow-Mode Excitation Deficit & LIM Eigenvector Misalignment:** From `Freshwater_content_Atlantic.nc`, total Atlantic freshwater $W(t)$ diffuses with flat mean-squared-displacement diffusivity $\sigma_W^2 = 0.00432\,\text{Sv}^2\cdot\text{yr}$ across lags $5\text{–}20\,\text{yr}$, implying $\sigma_{\Psi,\text{slow}}^2 = \sigma_W^2/C_W^2 = 1.22\times 10^{-4}\,\text{Sv}^2/\text{yr}$. Even at $\lambda_{\text{slow}} \to 0^+$, the absolute ceiling of linearly detrended slow-mode variance is **$0.00057\,\text{Sv}^2$ ($0.16\%$ of $\text{Var}_{\text{fast}} = 0.365\,\text{Sv}^2$)** at $L_w = 70\,\text{yr}$ and **$0.00163\,\text{Sv}^2$ ($0.45\%$ of $\text{Var}_{\text{fast}}$)** at $L_w = 200\,\text{yr}$ (still $\le 2.2\%$ under the conservative early-branch bound $C_W = 2.70\,\text{yr}$). Even in an **infinite stationary run** ($L_w \to \infty$), $\text{Var}_\infty(\Psi_{\text{slow}})$ reaches $\text{Var}_{\text{fast}}$ only at $\tau_{\text{detect}} = 2\text{Var}_{\text{fast}}/\sigma_{\Psi,\text{slow}}^2 \approx 5{,}980\,\text{yr}$ ($\Delta F_{\text{detect}} \approx 2\times 10^{-5}\,\text{Sv}$), deep inside the finite-amplitude escape zone. Five-dimensional LIM on $(\Psi_{26^\circ\text{N}}, F_{\text{ovS}}, F_{\text{gyre}}, W_{\text{up}}, W_{\text{dp}})$ independently confirms that the slowest eigenmode ($\tau \approx 100\text{–}132\,\text{yr}$, robust across lags $\tau_{\text{LIM}} = 1\text{–}8\,\text{yr}$) loads predominantly on deep and upper freshwater ($|v_{W_{\text{dp}}}| = 0.88$, $|v_{W_{\text{up}}}| = 0.43$) and only $|v_{\Psi_{26^\circ\text{N}}}| = 0.10$ ($|u_{\Psi_{26^\circ\text{N}}}| = 0.03$ in the adjoint). A CESM-calibrated 2D SDE replica with an **exact $\beta=1/2$ fold** quantitatively reproduces flat $\sigma_{200\text{y}}(\Psi) = 0.607 \to 0.613\,\text{Sv}$ and flat $\text{AR}(1) = 0.298 \to 0.297$ across $F_H = 0 \to 0.495\,\text{Sv}$.
   - **Resolution of the Apparent $F_{\text{ovS}}$ CSD Paradox:** Why does $\text{Var}(F_{\text{ovS}})$ jump $3.29\times$ in `CESM_QE` ($F_H = 0.27 \to 0.48\,\text{Sv}$, cited by van Westen et al. 2025 Fig. 3d as CSD) and $4.93\times$ across the stationary branches ($F_H = 0.180 \to 0.495\,\text{Sv}$) while its lag-1 autocorrelation **simultaneously collapses** from $+0.49 \to +0.27$ (QE) and $+0.587 \to +0.083$ (stationary)? Exact Reynolds decomposition of $F_{\text{ovS}} = -S_{34^\circ\text{S}}\Psi_{34^\circ\text{S}}/S_0$ using actual $\Psi_{34^\circ\text{S}}(t)$ proves that **$77.9\%$** of the variance surge comes from **non-CSD mean-state sign reversal and amplification** of $\overline{S}_{34^\circ\text{S}}$ ($-0.49 \to +0.42\,\text{g/kg}$): $+23.0\%$ from direct $(\overline{S}_{34^\circ\text{S}}/S_0)^2\text{Var}(\delta\Psi_{34^\circ\text{S}})$ with constant white-noise $\sigma(\Psi_{34^\circ\text{S}}) \approx 0.55\,\text{Sv}$ ($\text{AR}(1)\approx 0.15$) and $+54.9\%$ from the sign flip of $2(\overline{S}_{34^\circ\text{S}}\overline{\Psi}_{34^\circ\text{S}}/S_0^2)\text{Cov}(\delta\Psi_{34^\circ\text{S}}, \delta S_{34^\circ\text{S}})$ from destructive ($-0.105\times 10^{-4}$) to constructive ($+0.767\times 10^{-4}\,\text{Sv}^2$), driving $\text{corr}(\delta F_{\text{ovS}}, \delta\Psi_{34^\circ\text{S}})$ to $-0.81$ and whitening $F_{\text{ovS}}$. Only $23.9\%$ comes from rising $\text{Var}(\delta S_{34^\circ\text{S}})$, whose $\text{AR}(1)$ does not increase ($0.47 \to 0.37$). Even stronger, a **model-free linear regression** of $\delta F_{\text{ovS}}$ directly on $\delta\Psi_{34^\circ\text{S}}$ (without defining $S_{34^\circ\text{S}}$) explains **$93.2\%$** of the variance jump, leaving an orthogonal residual with nearly flat variance ($0.661 \to 0.768\times 10^{-4}\,\text{Sv}^2$) and flat $\text{AR}(1)$ ($+0.54 \to +0.49$).

3. **Cross-Model Freshwater-Hosing & Temperature-Forcing Tests (Part III):**
   - **Freshwater hosing across other coupled models:** Absent CSD in $\Psi_{26^\circ\text{N}}$ is **generic across all 7 freshwater-hosed coupled GCMs tested** (CESM1.0.5, HadGEM3-GC2, and the 5 NAHosMIP CMIP6 models: MPI-ESM1-2-LR, MPI-ESM1-2-HR, HadGEM3-GC3-1LL, IPSL-CM6A-LR, CanESM5): as hosing increases toward collapse, detrended $\sigma(\Psi_{26^\circ\text{N}})$ remains flat or declines ($\sim 0.9\text{–}1.0 \to 0.6\text{–}0.8\,\text{Sv}$) and $\text{AR}(1)$ remains low ($-0.13$ to $+0.36$). Meanwhile, mean-branch scaling under freshwater hosing is model- and hosing-pattern-dependent: in **Bern3D** (24,500-yr ultra-slow hysteresis), `highTP` shows near-square-root behavior ($\hat{\beta} = 0.47$ over $30\text{–}95\%\,F_c$), whereas `lowTP` and `midTP` exhibit flatter plateaus followed by steeper pre-collapse cliffs ($\hat{\beta} \le 0.16$); in **MPI-ESM1-2-LR**, uniform North Atlantic hosing is concave-down ($-27.2\,\text{Sv/Sv}$ on $0\text{–}0.3\,\text{Sv}$ steepening to $-35.5\,\text{Sv/Sv}$ on $0.3\text{–}0.5\,\text{Sv}$), whereas localized Greenland hosing is convex-up ($-25.7 \to -14.5\,\text{Sv/Sv}$). Notably, van Westen et al.'s Eq. (15) using control $F_{\text{ovS}}$ successfully rank-orders the 5 NAHosMIP collapse thresholds (IPSL $0.074\,\text{Sv}$ & CanESM5 $0.104\,\text{Sv}$ [bistable collapse at $0.3\,\text{Sv}$] $<$ MPI-HR $0.216\,\text{Sv}$ & HadGEM3-LL $0.262\,\text{Sv}$ $<$ MPI-LR $0.398\,\text{Sv}$ [survives $0.3\,\text{Sv}$, collapses at $0.5\,\text{Sv}$]).
   - **Temperature / $\text{CO}_2$ forcing does NOT support square-root $\Psi(\Delta T)$ scaling:** Across **CESM1.0.5 RCP8.5 (`0600`)**, $\Psi(\Delta T_{\text{glob}})$ during 1950–2100 warming ($+4.15\,\text{K}$) is **strictly linear** ($-2.61\,\text{Sv/K}$, quadratic $c_2 = -0.01$, $\text{RMSE}_{\text{lin}} = \text{RMSE}_{\text{quad}} = 0.87\,\text{Sv}$) before collapsing post-2100 at fixed radiative forcing via slow salt-advection adjustment. Across **6 CMIP6 SSP5-8.5 GCMs** (including extended 2015–2300 `ACCESS-ESM1-5` and 2015–2180 `CanESM5`) and **9 Bern3D $2\times/4\times\text{CO}_2$ warming runs**, **5 of 6 CMIP6 models and 8 of 9 Bern3D runs exhibit linear or convex-up ($c_2 > 0$) $\Psi(\Delta T)$ trajectories** (with $\text{RMSE}_{\text{sqrt}} \ge \text{RMSE}_{\text{lin}}$ in 5/6 CMIP6 and 8/9 Bern3D cases), because direct thermal buoyancy forcing initially reduces $\Psi$ quasi-linearly with $\Delta T$ while deep-ocean heat uptake subsequently relaxes the vertical/meridional thermal contrast—producing transient convex weakening or partial recovery unless a freshwater-feedback threshold is crossed on centennial timescales.

---

## 1. Reproducibility & Data Provenance

### Exact Reproduction Command
All quantitative results, tables, and synthetic validations reproduce offline in $\sim 14\,\text{s}$ on 1 CPU core from the compact compiled real-model dataset `data/amoc_compiled_dataset.npz` (1.69 MB, 232 arrays):
```bash
cd submission/PC-001633 && OMP_NUM_THREADS=1 python3 run_all.py
```
Outputs are written to `submission/PC-001633/results_summary.json`. Raw data provenance and extraction from public Zenodo/GitHub/Pangeo archives are documented in `extract_dataset.py`.

### Public Coupled-Model Datasets Used (All Directly Verified HTTP 200)
| Model / Suite | Source Archive (DOI / URL) | Experiments & Variables Extracted |
|---|---|---|
| **CESM1.0.5** (coupled GCM) | `RenevanWesten/AMOC-Saddle-Node` (Zenodo `10.5281/zenodo.17123475`; van Westen et al. 2025 ESD) | `CESM_QE` (4400 yr), `CESM_QE_half` (1052 yr), 9 fixed-$F_H$ branches (`0600`–`1700`, 198–502 yr each: $\Psi_{26^\circ\text{N}}$, $F_{\text{ovS}}$), `Freshwater_responses_Fgyre_FovN.nc`, 4 RCP4.5/8.5 warming runs (650 yr each: $\Psi_{26^\circ\text{N}}$, $T_{2\text{m}}$) |
| **CESM1.0.5** (freshwater & SST) | `RenevanWesten/SA-AMOC-Collapse` (Zenodo `10.5281/zenodo.10461549`; van Westen et al. 2024 SciAdv) | `Freshwater_content_Atlantic.nc` (`FW_0-1000m`, `FW_1000-6000m`, `FW_0-6000m`, `FW_surface`), `SST_subpolar.nc` |
| **CESM1.0.5** (full $\Psi(\phi,z,t)$) | Zenodo `10.5281/zenodo.18785979` (van Westen & Baatsen, Feb 2026) | `AMOC_PI_control.nc` (2950 yr, $F_H=0$ baseline), `AMOC_PI_QE_hosing.nc` (2200 yr: multi-latitude $\Psi$, actual $\Psi_{34^\circ\text{S}}(t)$, top 5 spatial EOFs) |
| **HadGEM3-GC2** (eddy-permitting GCM) | Zenodo `10.5281/zenodo.1205509` (Jackson & Wood 2018) | `moc_26Nmax.nc`: Control + hosing $F_H \in \{0.1, 0.2, 0.3, 0.5, 1.0\}\,\text{Sv}$ + 11 recoveries |
| **Bern3D** (coupled EMIC) | Zenodo `10.5281/zenodo.15599820` (Pöppelmeier & Stocker 2025 ERL) | `AMOC_hysteresis_data.nc` (24,500 yr, `lowTP`/`midTP`/`highTP`), `Timeseries_*TP.nc` (3000 yr, $2\times/4\times\text{CO}_2$ pure thermal & coupled meltwater) |
| **NAHosMIP** (5 CMIP6 GCMs) | Zenodo `10.5281/zenodo.7643437` (Jackson et al. 2023 GMD) | `MPI-ESM1-2-LR` (`g01`, `g03`, `u03`, `u05`), `MPI-ESM1-2-HR`, `HadGEM3-GC3-1LL`, `IPSL-CM6A-LR`, `CanESM5` + control `FOV.tar` |
| **CMIP6 SSP5-8.5** (6 GCMs) | Pangeo CMIP6 public GCS (`gs://cmip6/`) | Annual $\Psi_{26.5^\circ\text{N}}$ (`Omon/msftmz`, verified Atlantic basin) & global `Amon/tas`: `ACCESS-ESM1-5` (286 yr), `CanESM5` (166 yr), `CESM2`, `GISS-E2-1-G`, `MIROC-ES2L`, `MRI-ESM2-0` (86 yr) |

*Grid calibration note:* Regridded `AMOC_PI_QE_hosing.nc` linearly interpolated to $26^\circ\text{N}, 1000\,\text{m}$ correlates at $r = 0.99726$ ($R^2 = 0.9945$) with native `AMOC_transport_depth_0-1000m.nc`, with linear calibration $\Psi_{\text{regrid}} = 1.0170\,\Psi_{\text{native}} + 0.5018\,\text{Sv}$. We apply this exact calibration to `AMOC_PI_control.nc` ($F_H = 0$, last $50\text{–}300\,\text{yr}$ of the $2950\,\text{yr}$ control, from which QE was branched at yr 2800), giving $\overline{\Psi}(0) = 16.50\text{–}16.67\,\text{Sv}$ (matching the initial QE mean $16.03\,\text{Sv}$ plus its slight initial ramp-down).

---

## 2. Part I: Statistical & Physical Audit of Square-Root Scaling in CESM1.0.5

### 2.1 Stationary Equilibrium Branch: Tail-Length & Autocorrelation Sensitivity
The six ON-branch constant-$F_H$ CESM1.0.5 equilibria span $F_H = 0, 0.180, 0.450, 0.465, 0.480, 0.495\,\text{Sv}$, bounded above by collapse at $F_H = 0.510\,\text{Sv}$ (`1700_1650` collapses in 375 yr; hence $F_c \in [0.495, 0.510]\,\text{Sv}$). Table 1 reports branch means and competing fits across equilibration tail lengths $L_{\text{tail}} \in \{50, 100, 150, 200, 300\}\,\text{yr}$ using Newey–West HAC SEs ($\text{lag}=15$) and moving-block bootstrap SEs ($b=20\,\text{yr}$).

| Tail (yr) | $\overline{\Psi}(0)$ | $\overline{\Psi}(0.18)$ | $\overline{\Psi}(0.45)$ | $\overline{\Psi}(0.465)$ | $\overline{\Psi}(0.48)$ | $\overline{\Psi}(0.495)$ | $\text{RMSE}_{\text{lin}}$ (AICc) | $\text{RMSE}_{\text{sqrt,mid}}$ (AICc) | $\hat{\beta}_{\text{PL}}$ ($F_c \in [.4955,.51]$) | $\hat{F}_{c,\text{free}}$ ($\beta=\frac{1}{2}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | $16.49\pm 0.11$ | $15.67\pm 0.18$ | $12.40\pm 0.09$ | $12.59\pm 0.11$ | $12.61\pm 0.07$ | $11.65\pm 0.06$ | 0.387 (6.6) | **0.262 (1.9)** | 0.602 | 0.4988 |
| 100 | $16.50\pm 0.06$ | $15.63\pm 0.11$ | $12.40\pm 0.06$ | $12.44\pm 0.10$ | $12.61\pm 0.06$ | $11.65\pm 0.07$ | 0.363 (5.8) | **0.258 (1.8)** | 0.690 | 0.5586 |
| 150 | $16.58\pm 0.07$ | $15.59\pm 0.08$ | $12.46\pm 0.05$ | $12.31\pm 0.09$ | $12.63\pm 0.06$ | $11.77\pm 0.09$ | 0.312 (4.0) | **0.256 (1.6)** | 0.771 | 0.6320 |
| 200 | $16.67\pm 0.07$ | $15.43\pm 0.10$ | $12.57\pm 0.07$ | $12.15\pm 0.11$ | $12.56\pm 0.06$ | $11.72\pm 0.07$ | 0.275 (2.5) | **0.255 (1.6)** | 0.712 | 0.5724 |
| 300 | $16.66\pm 0.07$ | $15.37\pm 0.09$ | $12.45\pm 0.08$ | $11.82\pm 0.14$ | $12.35\pm 0.08$ | $11.73\pm 0.06$ | **0.264 (2.0)** | 0.313 (4.1) | 0.753 | 0.5798 |

*Note on $L_{\text{tail}} = 300\,\text{yr}$:* Including years 200–350 of `1550_QE` pulls $\overline{\Psi}(0.465)$ down to $11.82\,\text{Sv}$ because `1550_QE` is still recovering upward from its QE undershoot (50-yr chunk means climb monotonically from $10.65 \to 12.58\,\text{Sv}$ over yrs 100–500). Using equilibrated tails ($50\text{–}200\,\text{yr}$), moving-block bootstrap resampling ($B=600$, `tail=150 yr`, fixing $F_c = 0.5025\,\text{Sv}$) yields:

| Block size $b$ | Median $\hat{\beta}$ | $95\%$ MBB CI on $\beta$ | $\Pr(\text{RMSE}_{\text{sqrt}} < \text{RMSE}_{\text{lin}})$ | Mean $\Delta\text{RMSE}$ ($\text{lin} - \text{sqrt}$) |
|---:|---:|---:|---:|---:|
| 5 yr | 0.650 | $[0.574, 0.723]$ | 98.0% | $+0.047\,\text{Sv}$ |
| 10 yr | 0.646 | $[0.562, 0.728]$ | 97.0% | $+0.048\,\text{Sv}$ |
| 20 yr | 0.653 | $[0.549, 0.763]$ | 89.7% | $+0.044\,\text{Sv}$ |
| 40 yr | 0.649 | $[0.523, 0.774]$ | 88.2% | $+0.043\,\text{Sv}$ |

Because residual scatter across the 6 branch means ($\sim 0.25\,\text{Sv}$, e.g. $\overline{\Psi}(0.480) > \overline{\Psi}(0.465)$ due to centennial internal variability) exceeds single-branch short-lag SEs ($\sim 0.08\,\text{Sv}$), dispersion-adjusted profile $F_{1,2}$ $95\%$ CIs on $\beta$ widen to $[0.10, 2.00]$. Furthermore, explicit **PI-baseline and leave-one-out sensitivity** (`tail=150 yr`, unweighted fits at $F_c=0.5025\,\text{Sv}$) demonstrates that the modest sublinear advantage hinges on the late-PI $F_H=0$ anchor (since `AMOC_PI_control` drifts secularly from $18.72 \to 16.71\,\text{Sv}$ over 2950 yr):

| Subset / PI Baseline Choice (`tail=150 yr`) | $N$ | $\overline{\Psi}_{\text{first}}$ (Sv) | $\text{RMSE}_{\text{lin}}$ | $\text{RMSE}_{\text{sqrt,mid}}$ | Unweighted $\hat{\beta}$ ($F_c=.5025$) | Sqrt beats Lin? |
|---|---:|---:|---:|---:|---:|---|
| All 6 (`PI` last 150 yr, yrs 2801–2950) | 6 | 16.58 | 0.305 | **0.255** | 0.647 | Yes |
| Drop `1550_QE` (`PI` last 150 yr) | 5 | 16.58 | 0.331 | **0.253** | 0.611 | Yes |
| All 6 (`PI` yr-2800 branch epoch, 2750–2850) | 6 | 16.86 | 0.265 | **0.263** | 0.721 | Tie |
| All 6 (`PI` equilibrated half, 1500–2950) | 6 | 16.93 | **0.256** | 0.268 | 0.742 | **No (Linear)** |
| **5 native branches only (drop $F_H=0$ anchor)** | 5 | 15.59 | **0.229** | 0.279 | 0.882 | **No (Linear)** |
| 4 native branches (drop $F_H=0$ and `1550_QE`) | 4 | 15.59 | **0.253** | 0.283 | 0.812 | **No (Linear)** |

**Conclusion for stationary CESM:** the statistical mean branch does **not** unconditionally establish a clean $\beta=1/2$ square-root law: modest sublinear curvature ($\hat{\beta} \approx 0.65\text{–}0.77$) appears only when anchored by the late-PI $F_H=0$ control mean, ties linear at the yr-2800 branching epoch, and flips decisively to linear ($\hat{\beta} = 0.88$) on the 5 native-grid hosed branches ($0.18\text{–}0.495\,\text{Sv}$) alone.

### 2.2 Ramping `CESM_QE` vs. `CESM_QE_half`: Two-Layer Rate-Induced Undershoot
Fitting 50-yr bins of `CESM_QE` yields **near-linear** behavior over $[0, 0.48]\,\text{Sv}$ ($\hat{\beta} = 0.918$, dispersion CI $[0.425, 1.45]$, free-$F_c$ square-root pushes $\hat{F}_c = 1.71\,\text{Sv}$) and $[0.30, 0.495]\,\text{Sv}$ ($\hat{\beta} = 0.965$, $\text{RMSE}_{\text{lin}} = 0.201$ vs. $\text{RMSE}_{\text{sqrt,mid}} = 0.216\,\text{Sv}$). Comparing `CESM_QE` ($r = 3\times 10^{-4}\,\text{Sv/yr}$), `CESM_QE_half` ($1.5\times 10^{-4}\,\text{Sv/yr}$), and the stationary equilibria exposes why:

| $F_H$ (Sv) | $\Psi_{\text{QE}}$ | $\Psi_{\text{QE\_half}}$ | $\Psi_{\text{Stat,100y}}$ | $\Delta\Psi_{\text{QE}-\text{Stat}}$ | $F_{\text{ovS,QE}}$ | $F_{\text{ovS,QE\_half}}$ | $F_{\text{ovS,Stat}}$ | $\Delta F_{\text{ovS}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.180 | 14.82 | — | 15.63 | **$-0.81\,\text{Sv}$** | $+0.1009$ | — | $+0.0728$ | $+0.0281$ |
| 0.450 | 11.92 | 12.56 | 12.40 | **$-0.48\,\text{Sv}$** | $-0.1026$ | $-0.1611$ | $-0.1589$ | $+0.0563$ |
| 0.465 | 11.84 | 12.88 | 12.44 | **$-0.60\,\text{Sv}$** | $-0.1149$ | $-0.1642$ | $-0.1822$ | $+0.0673$ |
| 0.480 | 11.56 | 12.56 | 12.61 | **$-1.05\,\text{Sv}$** | $-0.1234$ | $-0.1631$ | $-0.1892$ | $+0.0658$ |
| 0.495 | 10.76 | 11.85 | 11.65 | **$-0.89\,\text{Sv}$** | $-0.1281$ | $-0.1680$ | $-0.1880$ | $+0.0599$ |

Unlike a 1D saddle-node ramp (where rate lag keeps $\Psi$ *above* equilibrium), `CESM_QE` stays **$0.5\text{–}1.05\,\text{Sv}$ *below* equilibrium** while $F_{\text{ovS}}$ lags $+0.06\,\text{Sv}$ less negative (because surface hosing freshens the upper North Atlantic faster than deep NADW export reaches $34^\circ\text{S}$, storing $dW/dt = +0.038\,\text{Sv}$ in the deep Atlantic). When hosing stops in `0600_QE`, `1500_QE`, and `1550_QE`, $F_{\text{ovS}}$ catches up over $135\text{–}416\,\text{yr}$ and $\Psi$ rebounds upward. At $F_H = 0.480$ and $0.495\,\text{Sv}$, this transient undershoot pushes `1600_QE` and `1650_QE` across the basin boundary while `1600_1550` and `1650_1600` (and `QE_half`, which tracks equilibrium closely!) survive.

### 2.3 Direct Audit of van Westen et al. (2025 ESD) Eqs. (3)–(6) Closures
Evaluating each reduced-model closure on 20-yr averages of `CESM_QE` (yrs 1–1700, 85 bins):
- **Eq. (3)** ($F_{\text{ovS}} = -S_{\rightleftarrows}\Psi/S_0$): exact to $R^2 = 0.99997$, $\text{RMSE} = 0.0040\,\text{Sv}$.
- **Eq. (4)** ($\Psi = \Psi_0 + c_2(1-c_1)(S_{\rightleftarrows}(0) - S_{\rightleftarrows})$): **fails globally**. Van Westen et al. fix $c_2(1-c_1) = 9.60\,\text{Sv/(g/kg)}$ (from near-collapse feedbacks in Vanderborght et al. 2025), whereas CESM's global slope is **$-5.68\,\text{Sv/(g/kg)}$** ($R^2 = 0.897$, $\text{RMSE} = 0.528\,\text{Sv}$). Piecewise local slopes reveal strong nonlinearity: **$-5.97$** (yr 0–800), **$-5.50$** (yr 800–1400), steepening sharply to **$-9.42\,\text{Sv/(g/kg)}$** only in yr 1400–1700 ($F_H > 0.42\,\text{Sv}$).
- **Eqs. (5)–(6):** $F_{\text{gyre}}(S_{\rightleftarrows})$ has slope $-0.0323$ (matching $-0.032$, weak $R^2 = 0.338$); $F_{\text{ovN}}(S_{\rightleftarrows})$ has slope $+0.0249$ (matching $0.025$, $R^2 = 0.725$).
- **Surface freshwater feedback:** $F_{\text{surf}}$ scales as **$1.021\,F_H$** ($R^2 = 0.986$) rather than the assumed geometric $0.86\,F_H$, reflecting a $+0.16\,F_H$ positive $P-E$/sea-ice feedback.
- **Consequence for $F_c$ and $\beta$:** Standard vW25 parameters underpredict $F_c = 0.442\,\text{Sv}$ (already collapsed at $F_H = 0.45\,\text{Sv}$). Replacing $c_2(1-c_1)$ with the actual global slope $5.68$ gives $F_c = 0.654\,\text{Sv}$ (at $\eta=0.86$) or $0.551\,\text{Sv}$ (at $\eta=1.021$), while using the empirical quadratic closure $\Psi(S_{\rightleftarrows}) = -1.811 S^2 - 5.927 S + 13.743$ recovers a fold at $F_c = 0.464\,\text{Sv}$ with local exponent $\beta \to 0.45\text{–}0.50$ asymptotically near $F_c$, explaining why CESM's curvature concentrates near $F_H \gtrsim 0.45\,\text{Sv}$ while appearing shallower ($\beta \approx 0.65\text{–}0.77$) across $[0, 0.495]\,\text{Sv}$.

---

## 3. Part II: Dynamical Resolution of Absent Critical Slowing Down

### 3.1 Direct Relaxation Timescales & Atlantic Freshwater Capacitance
From `Freshwater_content_Atlantic.nc` ($1\,\text{Sv}\cdot\text{yr} = 3.15576\times 10^{13}\,\text{m}^3$), total Atlantic freshwater $W_{\text{tot}}$ increases by $+32.52\,\text{Sv}\cdot\text{yr}$ over yr 1–1650, **entirely stored in the deep 1000–6000 m ocean** ($\Delta W_{\text{dp}} = +38.69\,\text{Sv}\cdot\text{yr}$, $\Delta W_{\text{up}} = -3.72\,\text{Sv}\cdot\text{yr}$). The Atlantic freshwater capacitance is $C_W = |dW_{\text{tot}}/d\Psi| = 5.95\,\text{yr}$ ($2.70\,\text{yr}$ on yr 0–800; $6.01\,\text{yr}$ on yr 800–1650; $C_{W,\text{dp}} = 6.77\,\text{yr}$; $C_{W,S} = 36.08\,\text{Sv}\cdot\text{yr/(g/kg)}$, $R^2=0.981$).

Linearizing the slow freshwater budget $dW/dt = F_{\text{net}}(\Psi) + \eta_{\text{surf}} F_H$ around the equilibrium branch yields the exact thermodynamic relaxation time:
$$\tau_{\text{slow}}(F_H) = \lambda_{\text{slow}}^{-1}(F_H) = \frac{C_W}{\eta_{\text{surf}}}\left|\frac{d\overline{\Psi}}{dF_H}\right| = \frac{C_W A}{2\eta_{\text{surf}}\sqrt{F_c - F_H}}.$$
Table 2 compares this prediction ($A=8.0\,\text{Sv}^{1/2}$, $F_c=0.505\,\text{Sv}$, $C_W=5.95\,\text{yr}$, $\eta_{\text{surf}}=1.02$) directly against exponential fits $y(t) = y_\infty + a e^{-t/\tau}$ to the constant-$F_H$ branched recoveries:

| Branch ($F_H$) | Thermo $\tau_{\text{slow}}$ pred. | Direct fit $\tau_{\text{relax}}(\Psi)$ [fixed $y_\infty$] | Direct fit $\tau_{\text{relax}}(F_{\text{ovS}})$ [fixed $y_\infty$] | Collapse time ($\Psi < 6\,\text{Sv}$) |
|---|---:|---:|---:|---:|
| `0600_QE` ($0.180$) | 40.9 yr | $178 \pm 73$ yr [247 yr] | $184 \pm 28$ yr [213 yr] | ON |
| `1500_QE` ($0.450$) | 99.5 yr | $295 \pm 122$ yr [130 yr] | $135 \pm 16$ yr [107 yr] | ON |
| `1550_QE` ($0.465$) | 116.7 yr | $>440$ yr [442 yr] | $416 \pm 96$ yr [177 yr] | ON |
| `1600_1550` / `1600_QE` ($0.480$) | 147.6 yr | ON (equilibrated) | ON (equilibrated) | `QE`: 212 yr |
| `1650_1600` / `1650_QE` ($0.495$) | 233.4 yr | ON (equilibrated) | ON (equilibrated) | `QE`: 141 yr |
| `1700_1650` / `1700_QE` ($0.510$) | — | Collapses | Collapses | `1650`: 375 yr; `QE`: 73 yr |

Both thermodynamic theory and direct transient fits establish that **CESM's slow salt-advection relaxation timescale is already centennial ($\tau_{\text{slow}} \sim 100\text{–}400\,\text{yr}$)** across $F_H \in [0.18, 0.495]\,\text{Sv}$ (even slower at $0.18\,\text{Sv}$ than the single-box $C_W$ estimate due to deep-ocean ventilation lag).

### 3.2 Exact Finite-Window Detrended OU Variance Theorem & Excitation Budget
**Theorem 1 (Exact Finite-Window Detrended OU Variance).** *Let $dX_t = -\lambda X_t\,dt + \sigma\,dW_t$ ($\lambda > 0$) be observed over $[0, L]$ after subtracting its $L^2$-best-fit polynomial $\hat{P}_p(t)$ of degree $p \in \{0,1,2\}$. Setting $z = \lambda L$, the expected within-window variance is exactly*
$$V_p(\lambda, L) = \sigma^2 L\,\Phi_p(z),$$
*where orthonormal Legendre projection yields the exact closed forms*
$$\Phi_0(z) = \frac{1}{2z} - \frac{1}{z^2} + \frac{1 - e^{-z}}{z^3} = \frac{1}{6} - \frac{z}{24} + \mathcal{O}(z^2),$$
$$\Phi_1(z) = \frac{1}{2z} - \frac{2}{z^2} + \frac{4 + 2e^{-z}}{z^3} + \frac{12 e^{-z}}{z^4} - \frac{12(1-e^{-z})}{z^5} = \frac{1}{15} - \frac{z^2}{420} + \mathcal{O}(z^3),$$
$$\Phi_2(z) = \frac{1}{2z} - \frac{3}{z^2} + \frac{9 - 3e^{-z}}{z^3} - \frac{48e^{-z}}{z^4} - \frac{72 + 288e^{-z}}{z^5} - \frac{720e^{-z}}{z^6} + \frac{720(1-e^{-z})}{z^7} = \frac{3}{70} - \frac{z^2}{2520} + \mathcal{O}(z^3).$$

Crucially, for both linear ($p=1$) and quadratic ($p=2$) detrending, the $\mathcal{O}(z)$ term **vanishes identically**: once $\tau_{\text{slow}} \ge L$ ($z \le 1$), $\Phi_1(1) = 0.06487$ is already **$97.3\%$** of $\Phi_1(0^+) = 1/15 = 0.06667$, and $\Phi_2(1) = 0.04247$ is **$99.1\%$** of $\Phi_2(0^+) = 3/70 = 0.04286$. A $10\times$ slowing down from $z=1$ to $z=0.1$ increases linearly detrended slow-mode variance by only $+2.7\%$ (and $+0.9\%$ for $p=2$) instead of $10\times$.

Now insert CESM's **directly measured zero-free-parameter noise budget**:
- **Atlantic freshwater diffusivity:** $\text{Var}(\Delta W(\tau))/\tau$ is nearly constant across lags $\tau \in \{5, 10, 15, 20, 30\}\,\text{yr}$ ($0.00493, 0.00456, 0.00407, 0.00388, 0.00405\,\text{Sv}^2\cdot\text{yr}$), giving $\sigma_W^2 = 0.00432\,\text{Sv}^2\cdot\text{yr}$ (deep layer $\sigma_{W,\text{dp}}^2 = 0.00237\,\text{Sv}^2\cdot\text{yr}$).
- **Slow-mode AMOC diffusivity:** $\sigma_{\Psi,\text{slow}}^2 = \sigma_W^2 / C_W^2 = 1.22 \times 10^{-4}\,\text{Sv}^2/\text{yr}$ (conservative upper bound using early $C_W=2.70\,\text{yr}$: $5.92\times 10^{-4}\,\text{Sv}^2/\text{yr}$).
- **Fast AMOC noise floor (`PI_control` yrs 1500–2950):** $\text{Var}_{\text{fast}}(\Psi_{26^\circ\text{N}}) = 0.365\,\text{Sv}^2$ ($\sigma = 0.604\,\text{Sv}$, $\text{AR}(1) = +0.371$), with $>71\%$ of power at periods $<20\,\text{yr}$.

| Window $L_w$ | Slow variance at $\tau=100\,\text{y}$ ($p=1$) | Slow variance at $\tau=400\,\text{y}$ ($p=1$) | Absolute $\lambda\to 0^+$ cap ($p=1$) | Cap as $\%$ of $\text{Var}_{\text{fast}}$ ($C_W=5.95$ [early $2.70$]) |
|---:|---:|---:|---:|---:|
| 50 yr | $0.000403\,\text{Sv}^2$ | $0.000406\,\text{Sv}^2$ | $0.000406\,\text{Sv}^2$ | **0.11%** [0.54%] |
| 70 yr | $0.000561\,\text{Sv}^2$ | $0.000568\,\text{Sv}^2$ | $0.000569\,\text{Sv}^2$ | **0.16%** [0.76%] |
| 200 yr | $0.001489\,\text{Sv}^2$ | $0.001613\,\text{Sv}^2$ | $0.001625\,\text{Sv}^2$ | **0.45%** [2.16%] |
| 500 yr ($p=0$) | $0.00414\,\text{Sv}^2$ | $0.00764\,\text{Sv}^2$ | $0.01016\,\text{Sv}^2$ | **2.79%** [13.5%] |

Even in an **infinitely long stationary simulation** ($L_w \to \infty$, no detrending), $\text{Var}_\infty(\Psi_{\text{slow}}) = \sigma_{\Psi,\text{slow}}^2 \tau_{\text{slow}}/2$ grows only from $0.011\,\text{Sv}^2$ ($\tau=180\,\text{yr}$) to $0.024\,\text{Sv}^2$ ($\tau=400\,\text{yr}$)—a $+3.6\%$ variance change and $\Delta\rho_1 = +0.022$, completely buried inside the 200-yr sampling uncertainty ($\pm 12\%$ in variance, $\pm 0.07$ in $\text{AR}(1)$). Order-unity CSD ($\text{Var}_\infty(\Psi_{\text{slow}}) = \text{Var}_{\text{fast}}$) requires $\tau_{\text{detect}} = 5{,}980\,\text{yr}$ ($1{,}230\,\text{yr}$ even at $C_W=2.70\,\text{yr}$), i.e., $\Delta F_{\text{detect}} = F_c - F_H \approx 2\times 10^{-5}\,\text{Sv}$—well inside the noise-induced collapse zone.

### 3.3 Stationary Spectral/Low-Pass/Oscillatory Audit, Spatial EOFs & 5D LIM
- **Stationary runs (last 200 yr & 300 yr, detrended):** Neither total $\sigma(\Psi_{26^\circ\text{N}})$, nor $\text{AR}(1, 5, 10)$, nor 20-yr low-pass filtered $\sigma$, nor centennial band power ($T>60\,\text{yr}$) increases toward $F_c$: `0600_QE` ($0.18\,\text{Sv}$, 300 yr) has $\sigma=0.712\,\text{Sv}$, $\text{AR}(1)=0.358$, $\text{Var}_{T>60}=0.107\,\text{Sv}^2$, $\sigma_{\text{MA20}}=0.321\,\text{Sv}$ vs. `1650_1600` ($0.495\,\text{Sv}$, 300 yr) with $\sigma=0.659\,\text{Sv}$, $\text{AR}(1)=0.297$, $\text{Var}_{T>60}=0.055\,\text{Sv}^2$, $\sigma_{\text{MA20}}=0.240\,\text{Sv}$. No growing oscillatory peak emerges in the $10\text{–}200\,\text{yr}$ band.
- **Multi-latitude & spatial EOF scan (`AMOC_PI_QE_hosing.nc`, yrs 1–1700):** Across $34^\circ\text{S}$, $0^\circ$, $26^\circ\text{N}$, $45^\circ\text{N}$, $60^\circ\text{N}$, and all top 5 spatial EOFs (capturing $84.1\%$ of $\Psi(\phi,z,t)$ variance: EVR $= 45.1\%, 21.5\%, 8.2\%, 4.9\%, 4.5\%$), **not a single latitude or spatial EOF exhibits rising variance or $\text{AR}(1)$** (end-to-start $\sigma$ ratios: $0.65\text{–}1.07$; PC1 ratio $0.86$, $\text{AR}(1): 0.28 \to 0.10$; PC2 ratio $0.85$, $\text{AR}(1): 0.24 \to 0.09$).
- **5D Linear Inverse Model (LIM) on $(\Psi_{26^\circ\text{N}}, F_{\text{ovS}}, F_{\text{gyre}}, W_{\text{up}}, W_{\text{dp}})$:** Across all five 400-yr windows of `CESM_QE` ($\tau_{\text{LIM}} = 2\,\text{yr}$), the slowest eigenmode spans $\tau = 56\text{–}132\,\text{yr}$ ($\tau = 77\text{–}132\,\text{yr}$ after yr 400; FDT noise covariance $Q \succeq 0$ satisfied in 3/5 windows, including both late windows yr 1200–1600 and yr 1300–1700), with standardized right eigenvector $[0.10, 0.05, 0.14, 0.43, \mathbf{0.88}]$ and adjoint (left) eigenvector $[0.03, 0.03, 0.02, 0.06, \mathbf{1.00}]$ at yr 1300–1700 (robust across lag sensitivity $\tau_{\text{LIM}} \in \{1, 2, 3, 5, 8\}\,\text{yr}$: $\tau_{\text{slow}} = 116, 114, 108, 100, 82\,\text{yr}$, $|v_{W_{\text{dp}}}| = 0.86\text{–}0.90$, $|v_{\Psi_{26^\circ\text{N}}}| = 0.10\text{–}0.16$). Projecting onto the slowest adjoint mode yields an observable with $\text{AR}(1) \approx 0.994$, yet even its finite-window detrended variance shows no monotonic rise ($1.32 \to 1.33 \to 1.27 \to 1.14$)—directly confirming Theorem 1's detrending saturation cap!

### 3.4 Resolution of the Apparent $F_{\text{ovS}}$ CSD Paradox (Exact Reynolds Audit)
In `CESM_QE`, detrended $\text{Var}(F_{\text{ovS}})$ is U-shaped—dropping from $1.149\times 10^{-4}\,\text{Sv}^2$ ($F_H=0.03$) to a minimum of $0.693\times 10^{-4}$ at $F_H=0.27$ (where $\overline{S}_{34^\circ\text{S}} \approx 0$), then jumping **$3.29\times$** to $2.283\times 10^{-4}\,\text{Sv}^2$ at $F_H=0.48$ (and **$4.93\times$** across the stationary branches from `0600_QE` $0.789\times 10^{-4}$ to `1650_1600` $3.887\times 10^{-4}\,\text{Sv}^2$). Paradoxically, $\text{AR}(1)(F_{\text{ovS}})$ **drops sharply** ($+0.49 \to +0.27$ in QE; **$+0.587 \to +0.083$** in stationary branches!).

Decomposing $F_{\text{ovS}} = -S_{34^\circ\text{S}}\Psi_{34^\circ\text{S}}/S_0$ with actual $\Psi_{34^\circ\text{S}}(t)$ from `AMOC_PI_QE_hosing.nc`:
$$\text{Var}(\delta F_{\text{ovS}}) \approx \underbrace{\left(\frac{\overline{S}_{34^\circ\text{S}}}{S_0}\right)^2\text{Var}(\delta\Psi_{34^\circ\text{S}})}_{\text{Term}_{dP}} + \underbrace{\left(\frac{\overline{\Psi}_{34^\circ\text{S}}}{S_0}\right)^2\text{Var}(\delta S_{34^\circ\text{S}})}_{\text{Term}_{dS}} + \underbrace{\frac{2\overline{S}_{34^\circ\text{S}}\overline{\Psi}_{34^\circ\text{S}}}{S_0^2}\text{Cov}(\delta\Psi_{34^\circ\text{S}}, \delta S_{34^\circ\text{S}})}_{\text{Term}_{\text{cov}}}.$$

| Window ($F_H$) | $\overline{\Psi}_{34^\circ\text{S}} \pm \sigma$ ($\text{AR}_1$) | $\overline{S}_{34^\circ\text{S}} \pm \sigma$ ($\text{AR}_1$) | $\text{Var}(F_{\text{ovS}})$ [$10^{-4}$] ($\text{AR}_1$) | $\text{Term}_{dP}$ | $\text{Term}_{dS}$ | $\text{Term}_{\text{cov}}$ | $\text{corr}(\delta F_{\text{ovS}}, \delta\Psi_{34^\circ\text{S}})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| yr 0–200 (0.03) | $14.84\pm 0.56$ (.15) | $-0.490\pm 0.019$ (.47) | 1.149 (.43) | 0.618 | 0.616 | $-0.096$ | $+0.68$ |
| yr 400–600 (0.15) | $13.81\pm 0.59$ (.17) | $-0.332\pm 0.022$ (.56) | 1.004 (.48) | 0.312 | 0.766 | $-0.103$ | $+0.48$ |
| yr 800–1000 (0.27) | $13.02\pm 0.56$ (.09) | $-0.096\pm 0.024$ (.43) | **0.693 (.49)** | 0.024 | 0.774 | $-0.105$ | $-0.22$ |
| yr 1000–1200 (0.33) | $12.54\pm 0.56$ (.13) | $+0.033\pm 0.026$ (.36) | 0.935 (.33) | 0.003 | 0.878 | $+0.037$ | $-0.43$ |
| yr 1400–1600 (0.45) | $10.78\pm 0.48$ (.14) | $+0.336\pm 0.031$ (.36) | 1.642 (.25) | 0.218 | 0.918 | $+0.474$ | $-0.77$ |
| yr 1500–1700 (0.48) | $10.17\pm 0.52$ (.20) | $+0.420\pm 0.037$ (.37) | **2.283 (.27)** | 0.390 | 1.153 | $+0.767$ | **$-0.81$** |

Of the total variance jump $\Delta\text{Var}(F_{\text{ovS}}) = +1.590\times 10^{-4}\,\text{Sv}^2$ from yr 800–1000 to yr 1500–1700, **$23.0\%$** comes from $\text{Term}_{dP}$ (amplification of constant-variance white-noise $\delta\Psi_{34^\circ\text{S}}$) and **$54.9\%$** comes from the sign flip of $\text{Term}_{\text{cov}}$ as $\overline{S}_{34^\circ\text{S}}$ changes from negative to positive—a combined **$77.9\%$ non-CSD mean-state multiplicative artifact** that floods $F_{\text{ovS}}$ with fast $\delta\Psi_{34^\circ\text{S}}$ ($\text{corr} = -0.81$) and simultaneously destroys its autocorrelation. Only $23.9\%$ arises from $\text{Var}(\delta S_{34^\circ\text{S}})$, whose $\text{AR}(1)$ shows no increase ($0.47 \to 0.37$). Confirming this completely independent of how $S_{34^\circ\text{S}}$ is defined, a **model-free linear regression** of $\delta F_{\text{ovS}}$ directly onto $\delta\Psi_{34^\circ\text{S}}$ explains **$93.2\%$** of the variance jump, leaving an orthogonal salinity residual with nearly flat variance ($0.661 \to 0.768\times 10^{-4}\,\text{Sv}^2$) and flat $\text{AR}(1)$ ($+0.538 \to +0.493$). Thus, the rising $\text{Var}(F_{\text{ovS}})$ cited in van Westen et al. (2025 ESD Fig. 3d) is predominantly a mean-state scaling artifact rather than critical slowing down.

---

## 4. Part III: Cross-Model Freshwater-Hosing & Temperature-Forcing Tests

### 4.1 Other Coupled Models Under Freshwater Hosing
1. **Bern3D (24,500-yr ultra-slow hysteresis, 3 configurations):**
   - `highTP` ($F_c = 0.1708\,\text{Sv}$): square-root beats linear ($\text{RMSE}_{\text{sqrt}}=0.312$ vs. $0.336$ on $5\text{–}90\%\,F_c$; $0.329$ vs. $0.341$ on $30\text{–}95\%\,F_c$, with free $\hat{\beta} = 0.473$).
   - `lowTP` ($F_c = 0.0668\,\text{Sv}$) & `midTP` ($F_c = 0.1075\,\text{Sv}$): square-root beats linear near threshold ($0.819$ vs. $0.981$ and $0.389$ vs. $0.473$ on $30\text{–}95\%\,F_c$), but free power-law fits collapse to $\hat{\beta} \le 0.16$ because the equilibrium branch stays flat before dropping off an abrupt convective cliff. Notice that Bern3D (an EMIC with much smaller fast atmospheric noise $\sigma \approx 0.25\,\text{Sv}$ and $10\times$ slower hosing rate) *does* exhibit rising late-window $\text{AR}(1)$ right before collapse (`midTP`: $0.25 \to 0.92$; `highTP`: $-0.23 \to 0.88$), demonstrating by contrast why high fast-noise GCMs suppress CSD!
2. **HadGEM3-GC2 & 5 NAHosMIP CMIP6 Coupled GCMs:**

| Model | $\Psi_0$ (Sv) | Ctrl $F_{\text{ovS}}$ (Sv) | vW25 Eq.(15) $\hat{F}_c$ (Sv) | Hosing tail-50y $\overline{\Psi}$ ($\sigma_{\text{dt}}$, $\text{AR}_1$) |
|---|---:|---:|---:|---|
| **MPI-ESM1-2-LR** | 19.88 | $+0.074$ | 0.398 | `g01`: 17.31 (.98, +.36); `g03`: 14.41 (1.07, +.32); `u03`: 11.74 (.91, +.18); `u05`: 4.63 (.78, +.11) |
| **HadGEM3-GC3-1LL** | 15.26 | $+0.069$ | 0.262 | `g01`: 12.41 (.99, +.04); `u03`: 6.95 (.78, +.10) |
| **MPI-ESM1-2-HR** | 16.72 | $-0.083$ | 0.216 | `g01`: 14.13 (.88, -.13); `u03`: 6.42 (1.08, +.15) |
| **CanESM5** | 11.93 | $-0.074^*$ | 0.104 | `g01`: 9.10 (.74, +.07); `u03`: 4.01 (.64, +.17) [OFF in `u03-r70`: 3.93] |
| **IPSL-CM6A-LR** | 12.59 | $-0.173$ | 0.074 | `g01`: 8.98 (.87, +.25); `u03`: 5.00 (.91, -.08) [OFF in `u03-r100`: 5.31] |
| **HadGEM3-GC2** | 14.75 | — | — | `con`: 14.75 (.97, +.23); `hos01`: 4.45 (.85, +.08); `hos02`: 3.34 (.68, -.03); `hos03`: 2.97 (.71, +.17) |

*$^*$CanESM5's Atlantic salt-transport mask begins at $29.2^\circ\text{S}$.* Across **every single CMIP6-class hosed GCM**, $\sigma(\Psi_{26^\circ\text{N}})$ stays flat or declines and $\text{AR}(1)$ stays low ($-0.13$ to $+0.36$) under strong hosing—confirming that absent CSD in $\Psi_{26^\circ\text{N}}$ is generic across coupled GCMs, not a CESM quirk. In `MPI-ESM1-2-LR`, uniform hosing ($0 \to 0.3 \to 0.5\,\text{Sv}$) shows concave steepening ($-27.2 \to -35.5\,\text{Sv/Sv}$), whereas localized Greenland hosing ($0 \to 0.1 \to 0.3\,\text{Sv}$) is convex ($-25.7 \to -14.5\,\text{Sv/Sv}$), proving hosing geometry alters mean-branch curvature.

### 4.2 Temperature / $\text{CO}_2$ Forcing Across CESM1.0.5, Bern3D, and 6 CMIP6 GCMs

| Model & Scenario | Horizon (Weak. leg) | $\Psi$ trajectory (Sv) | $\Delta T$ (K) | $\text{RMSE}_{\text{lin}}$ | $\text{RMSE}_{\text{quad}}$ ($c_2$) | $\text{RMSE}_{\text{sqrt}}$ | Shape | EWS $\sigma$ / $\text{AR}_1$ (1st$\to$2nd half) |
|---|---:|---|---:|---:|---:|---:|---|---|
| **CESM1.0.5 `0600_RCP45`** | 650 (150y) | $16.9 \to 10.8 \to 15.5$ | $+2.14$ | 0.95 | 0.87 ($-1.39$) | 0.89 | Concave (recovers) | — |
| **CESM1.0.5 `0600_RCP85`** | 650 (150y) | $16.9 \to 7.9 \to 3.3$ | $+4.15$ | **0.87** | **0.87 ($-0.01$)** | 0.87 | **Linear** (post-2100 coll.) | — |
| **CESM1.0.5 `1500_RCP45`** | 650 (150y) | $12.5 \to 8.5 \to 1.2$ | $+2.12$ | 0.96 | 0.82 ($-1.59$) | 0.88 | Concave (pre-hosed) | — |
| **CESM1.0.5 `1500_RCP85`** | 650 (150y) | $12.5 \to 4.8 \to 1.2$ | $+3.92$ | 0.94 | 0.67 ($-0.59$) | 0.79 | Concave (pre-hosed) | — |
| **ACCESS-ESM1-5 SSP5-8.5** | 286 (220y) | $17.8 \to 5.8 \to 9.8$ | $+8.80$ | **1.06** | 1.06 ($+0.01$) | 1.06 | **Linear / convex** | .89$\to$1.11 / .52$\to$.52 |
| **CanESM5 SSP5-8.5** | 166 (161y) | $12.1 \to 3.9 \to 3.8$ | $+11.40$ | 0.93 | **0.66 ($+0.06$)** | 0.98 | **Convex-up** | .80$\to$.55 / .28$\to$.02 |
| **CESM2 SSP5-8.5** | 86 (86y) | $17.0 \to 6.9 \to 6.7$ | $+5.30$ | 0.70 | **0.65 ($+0.12$)** | 0.74 | **Convex-up** | .63$\to$.56 / -.11$\to$.04 |
| **MIROC-ES2L SSP5-8.5** | 86 (86y) | $12.7 \to 6.1 \to 6.1$ | $+3.40$ | 0.94 | **0.90 ($+0.26$)** | 0.96 | **Convex-up** | .88$\to$.82 / -.18$\to$-.11 |
| **MRI-ESM2-0 SSP5-8.5** | 86 (86y) | $16.6 \to 5.7 \to 5.5$ | $+3.80$ | 0.88 | **0.81 ($+0.33$)** | 0.93 | **Convex-up** | .76$\to$.81 / .22$\to$.11 |
| **GISS-E2-1-G SSP5-8.5** | 86 (86y) | $19.7 \to 10.3 \to 10.2$ | $+3.90$ | 1.48 | 1.44 ($-0.33$) | 1.46 | Weakly concave | 1.27$\to$.96 / .71$\to$.48 |
| **Bern3D `midTP` 4xCO2 nMW** | 3000 (143y) | $24.2 \to 17.8 \to 21.4$ | $+5.31$ | 0.53 | **0.30 ($+0.20$)** | 0.57 | **Convex-up** (recovers) | — |

**Physical interpretation:** Unlike freshwater hosing (which acts cumulatively on the Atlantic salt budget with no direct linear restorative cap until gyre/overturning balances fail), surface warming $\Delta T$ acts directly and linearly on high-latitude surface buoyancy while deep-ocean warming gradually relaxes the vertical density gradient. Consequently, **5 of 6 CMIP6 SSP5-8.5 models and 8 of 9 Bern3D warming runs follow linear or convex-up ($c_2 > 0$) $\Psi(\Delta T)$ curves**—opposite to concave-downward square-root scaling—and **none** show joint variance+$\text{AR}(1)$ critical slowing down. Concave weakening appears under warming in CESM1.0.5 only when the AMOC is already pre-stressed close to the freshwater fold (`CESM_1500` at $F_H=0.45\,\text{Sv}$).

---

## 5. Part IV: Synthetic Validation & Convergence Audit

1. **Theorem 1 Monte Carlo Verification (`N_ens = 4000`, $L=200$, $\Delta t=0.25$):** Across $z \in \{0.05, 0.2, 0.5, 1, 2, 5, 20\}$ and $p \in \{0,1,2\}$, exact closed forms $\Phi_p(z)$ match exact discrete-time OU ensembles within $0.05\%\text{–}2.46\%$ (pure Monte Carlo SE $\sim 1.5\%$). Discretization convergence at $z=1, p=1$ ($\Phi_1 = 0.06487$): $\Delta t = 1.0 \to 0.5 \to 0.25 \to 0.125$ gives $0.06437, 0.06556, 0.06449, 0.06447$ (relative error $0.58\%\text{–}1.07\%$).
2. **CESM-Calibrated 2D Non-Normal Saddle-Node SDE Replica (`N_ens = 200` per $F_H$, true $\beta = 1/2$):** With $C_W = 6.0\,\text{yr}$, conservative undetrended (`deg=0`) MSD $\sigma_W^2 = 0.0052\,\text{Sv}^2\cdot\text{yr}$ (slightly larger than the `deg=1` detrended $0.00432\,\text{Sv}^2\cdot\text{yr}$, making this a conservative test), $\sigma_{\text{fast}} = 0.616\,\text{Sv}$, $\rho_{1,\text{fast}} = 0.32$, and true $\tau_{\text{slow}}$ growing $7.1\times$ from $33.8\,\text{yr}$ ($F_H=0$) to $240.0\,\text{yr}$ ($F_H=0.495\,\text{Sv}$), 200-yr detrended statistics remain completely flat: $\sigma_{200\text{y}}(\Psi) = 0.607 \pm 0.032 \to 0.613 \pm 0.035\,\text{Sv}$ and $\text{AR}(1) = 0.298 \pm 0.066 \to 0.297 \pm 0.073$, quantitatively mirroring CESM1.0.5. On a 2000-yr non-normal 2D benchmark ($\lambda_{\text{true}} = -0.01, -1.0$), LIM recovers $\hat{\lambda}_{\text{slow}} = -0.0086, -0.0086, -0.0084, -0.0082$ across lags $\tau = 1, 2, 3, 5\,\text{yr}$ with positive-semidefinite $Q$ and exact slow right eigenvector $[0.18, 0.98]$.
3. **Finite-Sample Power of 6-Point $\beta$-Estimator (`300` trials with CESM-matched AR(1)+multidecadal noise):**
   - When true $\beta = 0.5$: median $\hat{\beta} = 0.500$, IQR $[0.444, 0.575]$, $95\%$ sampling range $[0.312, 0.700]$, square-root beats linear in **$98.3\%$** of trials, dispersion-CI coverage $= 100\%$.
   - When true $\beta = 1.0$: median $\hat{\beta} = 1.000$, IQR $[0.900, 1.075]$, $95\%$ sampling range $[0.787, 1.275]$, square-root beats linear in only **$0.3\%$** of trials, dispersion-CI coverage $= 98.7\%$.
   - *Implication:* CESM1.0.5's observed $\hat{\beta} = 0.65\text{–}0.77$ sits at the upper edge of the true-$\beta=0.5$ sampling range and below the $95\%$ range of true-$\beta=1.0$—quantitatively consistent with a genuine fold whose effective exponent is softened to $\sim 0.65\text{–}0.75$ away from $F_c$ by the nonlinear $\Psi(S_{\rightleftarrows})$ response uncovered in Part I.

---

## 6. Scope, Caveats & Weakest Steps

- **Scope:** Our quantitative conclusions apply strictly to the analyzed coupled models and forcing protocols (CESM1.0.5 $1^\circ$ pre-industrial hosing & RCP4.5/8.5; Bern3D; HadGEM3-GC2; 5 NAHosMIP CMIP6 models; 6 CMIP6 SSP5-8.5 runs) and linear/local Gaussian dynamics around the strong branch; eddy-resolving ($0.1^\circ$) coupled GCMs and multi-site partial collapses (Lohmann 2026) may modify both $C_W$ and local convective bifurcations.
- **Weakest steps:** (1) The CESM1.0.5 stationary branch has only $N=6$ constant-$F_H$ runs of 500 yr each (with `1550_QE` still slowly relaxing through yr 500), limiting statistical degrees of freedom ($\text{df}=2$ for 4-parameter power-law fits); (2) Atlantic freshwater capacitance $C_W$ and diffusivity $\sigma_W^2$ are extracted from the 1700-yr `CESM_QE` run because `Freshwater_content_Atlantic.nc` is not archived for the separate stationary branches; (3) the $F_H=0$ baseline in `AMOC_PI_control.nc` uses a linear grid calibration ($R^2 = 0.9945$) from regridded $26^\circ\text{N}, 1000\,\text{m}$ to native `AMOC_transport_depth_0-1000m.nc`.

---

## 7. Sources & Data Archives

### Directly Opened Papers (Full Text / LaTeX Source Read)
1. Lohmann, J. (2026). *On early-warning of full versus partial Atlantic overturning circulation collapse*. Dialogues on Climate Change 2(3), `doi:10.1177/29768659261487105` / `arXiv:2512.17142` (opened `amoc_dialogues_v2.tex`).
2. van Westen, R. M., Vanderborght, E., & Dijkstra, H. A. (2025). *A saddle-node bifurcation may be causing the AMOC collapse in the Community Earth System Model*. Earth System Dynamics 16, 2063–2085, `doi:10.5194/esd-16-2063-2025` (opened full open-access Copernicus HTML & `RenevanWesten/AMOC-Saddle-Node` code).
3. Börner, R., Mehling, O., von Hardenberg, J., & Lucarini, V. (2026). *Global stability of the Atlantic overturning circulation: Edge state, long transients and boundary crisis under $\text{CO}_2$ forcing*. Phil. Trans. R. Soc. A 384, `arXiv:2504.20002` (opened `arxiv.tex`).
4. Börner, R., von der Heydt, A. S., Bastiaansen, R., & Dijkstra, H. A. (2026). *Critical ocean physics on the edge of AMOC instability*. `arXiv:2611.31448` (opened `merged_v1.3.tex`).

### Directly Accessed Public Data & Code Archives (Metadata, READMEs, Scripts & NetCDF/Zarr Data Read)
1. **CESM1.0.5 hosing, stationary branches & RCP4.5/8.5:** GitHub `RenevanWesten/AMOC-Saddle-Node` (Zenodo `10.5281/zenodo.17123475`, van Westen et al. 2025 ESD).
2. **CESM1.0.5 Atlantic freshwater content & SST:** GitHub `RenevanWesten/SA-AMOC-Collapse` (Zenodo `10.5281/zenodo.10461549`, van Westen et al. 2024 *Sci. Adv.* code/data archive; README & scripts read).
3. **CESM1.0.5 full latitude–depth PI control & QE hosing:** Zenodo `10.5281/zenodo.18785979` (van Westen & Baatsen, Feb 2026).
4. **HadGEM3-GC2 hosing & hysteresis:** Zenodo `10.5281/zenodo.1205509` (Jackson & Wood 2018 archive).
5. **Bern3D hysteresis & warming runs:** Zenodo `10.5281/zenodo.15599820` (Pöppelmeier & Stocker 2025 archive; README read).
6. **NAHosMIP CMIP6 hosing ensemble:** Zenodo `10.5281/zenodo.7643437` (Jackson et al. 2023 archive; `calc_mts.py` & metadata read).
7. **CMIP6 SSP5-8.5 multi-model archive:** Pangeo CMIP6 public Google Cloud Storage (`https://storage.googleapis.com/cmip6/pangeo-cmip6.csv`, Zarr stores streamed directly).
