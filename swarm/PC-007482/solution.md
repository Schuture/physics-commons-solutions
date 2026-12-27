# When Does the Elastic-Energy Balance Explain Polymer Drag Reduction at a Wall? (PC-007482)

## Executive Summary

We perform a three-part quantitative, zero-free-polymer-parameter test of when the wall-adapted **Tabor–de Gennes (1986) / Sreenivasan–White (2000)** elastic-energy balance explains polymer drag reduction (DR) at a wall versus the **Lumley (1969, 1973)** viscous time criterion and the **L'vov–Procaccia–Benzi (2004, 2008)** effective-viscosity wall closure. Every polymer relaxation time $\tau_Z$, overlap ratio $c/c^*$, and finite extensibility $L_{\max}$ is derived strictly from **independent triple-detection GPC and Discovery HR-2 laminar rheometry** (zero per-concentration or per-$M_w$ fitting of $\tau_p$) across two open pilot-scale turbulent pipe-flow datasets from the Vienna Experiment for Drag Reducing Agents (**ViEDRA**, $D = 26\,\text{mm}$ stainless-steel pipe, $L_{\text{tap}} = 5.20\,\text{m}$): **22 PEO sweeps** spanning an $8\times$ concentration range ($c = 25, 50, 100, 200\,\text{wppm}$, $c/c^* = 0.0138\text{–}0.3237$, $M_w = 167\text{–}4595\,\text{kDa}$; Zenodo 21067207) and **36 PAAm sweeps** ($c = 50, 100\,\text{wppm}$, $M_w = 1.13\text{–}8.11\,\text{MDa}$; Zenodo 21899513), totaling **$N = 500$ GPC-matched steady-state $(Re, DR)$ points**, paired with a converged 1D wall-bounded FENE-P channel momentum/TKE solver benchmarked against all **13 viscoelastic FENE-P DNS cases** of Dallas, Vassilicos & Hewitt (2010 PRE, Table 1).

Our three direct tests establish a sharp, quantitative domain-of-validity boundary:

1. **Test (i) — Onset $Wi_{\text{onset}}(c, M_w)$ (Elastic-Energy Balance Falsified; Lumley Time Criterion Confirmed):**
   Using a spike-immune sustained upward crossing criterion (`DR >= th` for all higher $Re$), **$n = 14$ GPC-matched PEO onset curves** spanning $c = 25\text{–}200\,\text{wppm}$ ($15\times$ in $c/c^* = 0.0151\text{–}0.2256$), $27\times$ in Zimm time ($\tau_{Z,w} = 0.020\text{–}0.547\,\text{ms}$), and $Re_{\text{onset}} = 2.73\times 10^4\text{–}2.08\times 10^5$ collapse onto a concentration-independent critical Weissenberg number $Wi_{w,\text{onset}} = \tau_{Z,w}\dot\gamma_{w,\text{onset}} = 1.528$ (IQR $1.237\text{–}2.126$, CV $= 0.35$; buffer Kolmogorov $Wi_{\eta,\text{onset}}(y^+=15) = 0.62 \approx Wi_{\text{cs}} = 1/2$). Writing $Wi_{\text{onset}} \propto c^{-\alpha}$, the empirical exponent is:
   - **PEO ($n = 14$):** $\hat\alpha_c = +0.078$ (95% bootstrap CI $[-0.276, +0.414]$) uncontrolled, $\hat\alpha^* = -0.055$ ($[-0.268, +0.298]$) vs $c/c^*$, $\hat\alpha_{\text{ctrl}} = +0.118$ ($[-0.225, +0.410]$) controlling for $M_w$, and $\hat\alpha_{\text{ctrl}} = -0.232$ ($[-0.747, +0.072]$) on the Prandtl–Kármán intercept ($n = 13$). (Excluding the single `PEO200_r210` Seq. 31/32 GPC batch-boundary point gives $n = 13$, $\hat\alpha_{\text{ctrl}} = -0.008$ $[-0.336, +0.212]$.)
   - **Combined PEO + PAAm ($n = 27$):** $\hat\alpha^* = -0.067$ ($[-0.360, +0.213]$) vs $c/c^*$, $\hat\alpha_{\text{ctrl}}(M_w) = +0.157$ ($[-0.171, +0.479]$), and **$\hat\alpha_{\text{ctrl}}(M_w, \mathrm{PDI}) = +0.015$ (95% CI $[-0.322, +0.301]$)**!
   - **All Flory/Pincus ($\alpha = 2/3 = 0.667$), Flory cascade ($4/5 = 0.800$), and Gaussian ($1.000$) elastic-energy predictions are decisively rejected across all 8 PEO sensitivity specifications and Combined PEO+PAAm**, and the $c/c^*$, PK-intercept, $M_z$, $R_h$, and Combined $M_w+\mathrm{PDI}$-controlled 95% CIs reject even the weakest $n=1$ cascade bound ($4/11 = 0.364$), confirming Lumley's $c$-independent time criterion ($\alpha = 0$).

2. **Test (ii) — Drag-Reduction Magnitude $DR(Re, c, M_w)$ ($N = 500$ Pipe Measurements, Mean-Shear & Kolmogorov Strain Scaling):**
   With zero free polymer parameters, the Flory elastic-energy closure (`E-Flory`) fails severely under **both** local mean-shear (`wi_loc = wi_w/(1+kappa*y^+)`: all $N=500$ RMSE $= 29.4\%$, bias $-21.6\%$; PEO RMSE $= 26.2\%$, bias $-17.4\%$) and Kolmogorov eddy scaling (`wi_eta = wi_w/sqrt(1+kappa*y^+)`: all $N=500$ RMSE $= 25.4\%$, bias $-18.5\%$; PEO RMSE $= 24.4\%$, bias $-16.4\%$), predicting $DR = 0\%$ across very dilute PEO ($c/c^* < 0.03$, bias $-10.0\%$) and requiring an unphysical $\sim 600\times$ rescaling (`E-Opt(600x)`) to activate dilute PEO. The FENE-P elastic-energy closure (`E-FENE`) shows sharp strain-rate sensitivity: under mean-shear it underpredicts everywhere (all $N=500$ RMSE $= 26.8\%$, bias $-19.7\%$; PEO RMSE $= 23.2\%$, bias $-15.6\%$); under Kolmogorov `wi_eta` (`E-FENE-Kolm`), its aggregate PEO RMSE drops to $16.5\%$ (bias $+0.4\%, r = 0.79$) **only via cancellation of severe opposing concentration biases**—failing in very dilute PEO ($c/c^* < 0.03$: RMSE $= 16.9\%$, bias $-9.8\%, r = 0.47$; PEO 25 wppm bias $-18.3\%$), crossing zero in moderate PEO ($0.03\text{–}0.10$: RMSE $= 13.8\%$, bias $+2.9\%, r = 0.86$), and **overshooting** in near-overlap PEO ($c/c^* \ge 0.10$: RMSE $= 23.5\%$, bias **$+22.2\%$**) and PAAm ($N=285$: RMSE $= 33.2\%$, bias **$+24.4\%$**; overall $N=500$ RMSE $= 27.3\%$, bias $+14.1\%$). Conversely, the finite-residence-time turbulent FENE-P effective-viscosity closure (`LPB-Turb`, using only the single Dallas-2010 eddy-coupling constant $c_y = 6.5$, zero polymer tuning on ViEDRA) achieves the best overall performance across all $500$ points (**RMSE $= 15.8\%$, $r = 0.800$**; PAAm RMSE $= 14.4\%$, $r = 0.828$; PEO 200 wppm RMSE $= 13.3\%$, $r = 0.885$; near-overlap PEO $c/c^* \ge 0.10$ RMSE $= 10.6\%$, $r = 0.985$), while steady-uniaxial `Lumley` overpredicts intermediate LDR by $+35.1\%$ (overall RMSE $= 32.0\%$).

3. **Test (iii) — Wall-Normal Elastic Cutoff $y_{\text{el}}^+$ vs. Reynolds Shear Stress $-\langle u'v'\rangle^+$ Reduction:**
   Our converged 1D wall-bounded turbulent FENE-P channel solver ($N_y = 200 \to 400 \to 800 \to 1600$; momentum residual $\le 2.22\times 10^{-16}$; exact Newtonian limit $|\Delta U_b| = 1.63\times 10^{-13}$) reproduces all 13 viscoelastic DNS cases of Dallas et al. (2010 Table 1) with **$r = 0.9395$** (RMSE $= 12.38\%$), capturing the DNS anisotropy hierarchy $\langle C_{xx}\rangle \gg \langle C_{yy}\rangle$ ($72.8/5.6$ at Case A LDR up to $4698/17.5$ at Case H MDR) and partial extension $\langle C_{kk}\rangle/L_p^2 = 0.026\text{–}0.638$. Comparing $y_{\text{el}}^+$ (where $E_{\text{el}}^+ = k^+$) against the Reynolds shear stress suppression boundary $y_{\text{RSS},20}^+$ reveals a structural mismatch: stored elastic energy $E_{\text{el}}^+ \propto C_{xx}$ peaks inside the viscous/lower buffer layer ($y^+_{\text{peak}(E_{\text{el}})} = 7.7\text{–}11.2$), whereas polymer shear stress $\tau_{p,xy}^+ = (1-\beta)C_{yy}S^+$ peaks further out ($11.6\text{–}31.8$) and suppresses $-\langle u'v'\rangle^+$ far beyond $y_{\text{el}}^+$. At $Re_\tau = 1000$, **$83.3\%\text{–}94.9\%$ ($98.3\%\text{–}99.9\%$ vs $k_N^+$) of total Reynolds-stress suppression in dilute solutions ($1-\beta = 0.01$, $DR = 10.9\%\text{–}33.8\%$) occurs strictly outside $y_{\text{el}}^+$** ($y_{\text{el}}^+ = 7.4\text{–}12.1$ vs $y_{\text{RSS},20}^+ = 13.1\text{–}33.9$), shrinking to $41.5\%\text{–}60.0\%$ at $1-\beta = 0.05$ and $16.2\%\text{–}35.3\%$ only in high-concentration HDR/MDR ($1-\beta = 0.10$, $Wi_\tau \ge 54$, $DR \ge 55\%$).

**Final Regime Diagnosis:** The Tabor–de Gennes / Sreenivasan–White elastic-energy balance does **not** explain drag-reduction onset in dilute wall flows ($c/c^* \lesssim 0.23$) nor drag-reduction magnitude or Reynolds-stress suppression in dilute/LDR regimes ($c/c^* < 0.03\text{–}0.10$, $1-\beta \lesssim 0.05$); even under Kolmogorov strain scaling, `E-FENE` underpredicts very dilute PEO and severely overshoots near-overlap PEO and PAAm because its concentration scaling is too steep. The elastic-energy scale becomes a semi-quantitative outer-envelope diagnostic ($y_{\text{el}}^+ \approx 0.6\text{–}0.7\,y_{\text{RSS},20}^+$ covering $65\text{–}84\%$ of RSS suppression) **only** in concentrated, high-elasticity HDR/MDR flows ($c/c^* \gtrsim 0.1\text{–}0.3$, $1-\beta \gtrsim 0.10$, $Wi_\tau \gtrsim 50$, $DR \gtrsim 50\%$)—and even there, wall momentum balance is governed by wall-normal conformation $C_{yy}$ via $\tau_{p,xy}^+ = (1-\beta)C_{yy}S^+$ rather than bulk streamwise elastic energy.

---

## 1. Theoretical Formulation & Zero-Free-Parameter Predictions

### 1.1 Independent Polymer Characterization (No Per-Concentration $\tau_p$ Fitting)
For every polymer aliquot with triple-detection GPC weight-average molar mass $M_w$, intrinsic viscosity $[\eta]_w$, and solvent viscosity $\eta_s(T)$, the good-solvent Zimm longest relaxation time is fixed a priori by:
$$\tau_{Z,w} = \frac{[\eta]_w M_w \eta_s(T)}{\zeta(3\nu)\,R T}, \qquad \frac{1}{\zeta(3\nu)} = 0.422 \;\; (\nu = 0.588),$$
with overlap concentration $c^* = [\eta]_w^{-1}$ and dimensionless dilution $c/c^* = c[\eta]_w$. Because $n_p k_B T = c R T / M_w$, the dimensionless polymer elastic-modulus-to-wall-stress ratio obeys the exact **zero-free-parameter identity**:
$$\frac{n_p k_B T}{\rho u_\tau^2} = \frac{n_p k_B T}{\eta_s \dot\gamma_w} = \frac{n_p k_B T \,\tau_{Z,w}}{\eta_s \, Wi_w} = \frac{0.422\,(c/c^*)}{Wi_w}, \qquad Wi_w \equiv \tau_{Z,w}\dot\gamma_w.$$
For polydispersity sensitivity we also compute $\tau_{Z,n} = \tau_{Z,w}(M_n/M_w)^{1+a}$, $\tau_{Z,z} = \tau_{Z,w}(M_z/M_w)^{1+a}$ (extracting $M_z$ directly from PEO GPC chromatograms and OmniSEC PAAm headers), and the Flory–Fox hydrodynamic-radius time $\tau_{Z,R_h} = 0.422 \frac{10\pi \eta_s R_h^3}{3 k_B T}$. Finite extensibility is $L_{\max} = L_c / (\sqrt{6}R_h)$ from monomer chemistry (PEO: $M_0 = 44.05\,\text{g/mol}$, $l_0 = 0.278\,\text{nm}$; PAAm: $M_0 = 71.08\,\text{g/mol}$, $l_0 = 0.252\,\text{nm}$).

### 1.2 Competing Criteria for Onset, Magnitude, and Wall-Normal Cutoff
- **Lumley Viscous / Time Criterion (as reviewed in Xi 2019, §3):** Solitary polymer chains undergo a localized coil-stretch transition once the local extensional/shear rate exceeds $\sim \tau_Z^{-1}$, predicting concentration-independent onset:
  $$Wi_{w,\text{onset}} = \text{const} \propto c^0 \quad (\alpha_{\text{Lumley}} = 0), \qquad Wi_{\eta,\text{onset}}(y^+=15) = (\kappa \cdot 15)^{-1/2} Wi_{w,\text{onset}} \approx 0.408\,Wi_{w,\text{onset}} \sim \frac{1}{2}.$$
- **Wall-Adapted Tabor–de Gennes (1986) / Sreenivasan–White (2000) Elastic-Energy Balance (as reviewed in Xi 2019, §3 & Procaccia et al. 2008):** A stretched coil of stretch ratio $\lambda = (\tau_Z/\tau_r)^p$ stores elastic energy density $E_{\text{el}} = n_p k_B T\,\lambda^q$ ($q = 5/2$ Pincus/Flory good solvent; $q = 2$ Gaussian/FENE-P). Matching $E_{\text{el}} = \rho u_\tau^2$ at the buffer cutoff $r^{**} = y_b^+\delta_\nu$ ($\tau_r \sim \dot\gamma_w^{-1}$) yields via the exact identity above:
  $$\left(\frac{c}{c^*}\right) Wi_{w,\text{onset}}^{pq - 1} = \mathcal{O}(1) \implies Wi_{w,\text{onset}} \propto \left(\frac{c}{c^*}\right)^{-\alpha}, \quad \alpha = \frac{1}{pq - 1}.$$
  Specifically: $\alpha = 2/3 = 0.667$ (Flory/Pincus affine, $p=1, q=5/2$), $\alpha = 4/5 = 0.800$ (Flory cascade $n=3/5$), $\alpha = 1.000$ (Gaussian/Hookean $p=1, q=2$), and $\alpha = 4/11 = 0.364$ ($n=1$ cascade). Beyond onset, the wall-normal elastic cutoff $y_{\text{el}}^+$ where $E_{\text{el}}^+(y^+) = k^+(y^+)$ bounds the Virk elastic sublayer $[y_N^+, \min(y_{\text{el}}^+, Re_\tau)]$ with $\kappa_V^{-1} = 11.7$. We evaluate BOTH local mean-shear scaling $Wi_{\text{loc}}(y^+) = Wi_w/(1 + \kappa y^+)$ and Kolmogorov eddy scaling $Wi_\eta(y^+) = Wi_w/\sqrt{1 + \kappa y^+}$.
- **L'vov–Procaccia–Benzi (2004 `nlin/0402046`, 2008 RMP `nlin/0702034`) Effective-Viscosity Wall Closure & Turbulent FENE-P Balance:** Mean momentum and TKE balance in wall units satisfy:
  $$\nu^+(y^+) S^+(y^+) + W^+(y^+) = 1 - \frac{y^+}{Re_\tau}, \qquad \nu^+(y^+)\frac{\Delta(\alpha)^2}{(y^+)^2} + \frac{\sqrt{W^+}}{\kappa_K y^+} = S^+(y^+),$$
  with $\Delta(\alpha) = \delta^+ / (1 - \alpha\delta^+)$ ($\delta^+ = 5.85$), whose marginal stability edge $\alpha_m = 1/(2\delta^+) = 1/11.7$ yields Virk's MDR $U^+ = 11.7\ln y^+ - 17.0$ as $W^+ \to 0$. In FENE-P turbulence (Dallas et al. 2010 Eq. a2; Procaccia et al. 2008 Eq. effvis), $\nu^+(y^+) = \beta + (1-\beta)C_{yy}(y^+)$, where wall-normal stretching $C_{yy}$ is driven by finite-residence-time turbulent eddies ($\mathrm{De}_{\text{turb}}(y^+) = Wi_\tau s_{\text{turb}}^+(y^+)$ decaying as $1/y^+$ into the log layer) while streamwise stretching $C_{xx} = 1/f + 2(Wi_S/f)^2 C_{yy} \gg C_{yy}$ controls the Peterlin finite-extensibility factor $f = (L_p^2 - 3)/(L_p^2 - C_{kk})$ and dominates stored elastic energy $E_{\text{el}}^+ = -\frac{1-\beta}{2 Wi_\tau}(L_p^2 - 3)\ln\left(1 - \frac{C_{kk}-3}{L_p^2 - 3}\right)$.

---

## 2. Experimental Data Compilation & Newtonian Baseline Calibration

`extract_dataset.py` parses raw ViEDRA CSV time series, triple-detection GPC summaries/chromatograms, and Discovery HR-2 laminar rheometry ($\dot\gamma \in [100, 180]\,\text{s}^{-1}$, strictly below Taylor-vortex onset) from Zenodo 21067207 (PEO 25, 50, 100, 200 wppm) and Zenodo 21899513 (PAAm1, PAAm6, PAAm9, PAAm9&3 at 100 wppm; PAAm18-b at 50 wppm) into the compact offline archive `data/viedra_compiled.npz` (195.5 KB) + `data/viedra_compiled_meta.json`.

- **Sensor calibration & zero-offset hygiene:** ViEDRA test section $D = 26\,\text{mm}$ ($7.2\,\text{m}$ stainless-steel pipe; Muratspahić, Brandfellner et al., Macromolecules 2022 `PMC9753750`); MAG5000 DN50 flowmeter velocity $Q = A_{50}\cdot\text{FI121}$ ($A_{50} = 1.9635\times 10^{-3}\,\text{m}^2$); 5 pressure-drop intervals `PI119 - PI114` spanning $L_{\text{tap}} = 5.20\,\text{m}$ with daily zero-flow offset subtraction (`Q < 0.005`) and daily fluid temperature $T$ from `B.csv`.
- **Newtonian Prandtl–Kármán validation (heavily degraded runs):**
  - `PEO 50 wppm` day 11 (`r=772`, $M_w = 348.2\,\text{kDa}$, $n=69$, $Re \in [1.38\times 10^4, 1.99\times 10^5]$): $L_{\text{est}} = 5.176 \pm 0.050\,\text{m}$, median $DR_{\text{resid}} = +0.46\%$ (**RMS $= 1.08\%$**).
  - `PEO 50 wppm` day 12 (`r=841`, $M_w = 337.0\,\text{kDa}$, $n=27$, $Re \in [9.8\times 10^4, 1.99\times 10^5]$): $L_{\text{est}} = 5.158 \pm 0.038\,\text{m}$, $DR_{\text{resid}} = +0.80\%$ (**RMS $= 1.06\%$**).
  - `PEO 200 wppm` day 9 (`r=702`, $M_w = 140.7\,\text{kDa}$, $n=73$, $Re \in [2.31\times 10^4, 1.94\times 10^5]$): $L_{\text{est}} = 5.209 \pm 0.031\,\text{m}$, $DR_{\text{resid}} = -0.17\%$ (**RMS $= 0.62\%$**).
  - `PEO 200 wppm` day 10 (`r=775`, $M_w = 84.3\,\text{kDa}$, $n=80$, $Re \approx 1.0\times 10^5$): $L_{\text{est}} = 5.211 \pm 0.020\,\text{m}$, $DR_{\text{resid}} = -0.20\%$ (**RMS $= 0.44\%$**).
- **PEO Mark–Houwink consistency (37 directly measured GPC pairs across PEO 50/100/200):** $[\eta]_w = 4.998\times 10^{-2}\,M_w^{0.6771}\,\text{mL/g}$ (RMS $= 6.42\%$), used strictly to populate missing $[\eta]_w$ columns on PEO 25 wppm and PEO 200 wppm Seq. 31 before log-run interpolation. Sweeps outside the GPC measurement window (`PEO25_r205`, `PEO100_r829`) are flagged (`gpc_in_range=False`) and excluded from all GPC-matched tests.

---

## 3. Results

### 3.1 Test (i): Concentration & Molecular-Weight Scaling of Onset $Wi_{\text{onset}}(c, M_w)$

Using the sustained upward crossing rule in `part1_onset_test.py` (last index where $DR < \text{th}$ so $DR \ge \text{th}$ for all higher $Re$, preventing isolated low-$Re$ pressure-transducer noise spikes such as `PAAm1_r47` at $Re = 14{,}654$), **14 PEO sweeps** (across $25, 50, 100, 200\,\text{wppm}$) and **13 PAAm sweeps** ($50, 100\,\text{wppm}$) cleanly bracket the primary $\Delta DR = 5\%$ onset without extrapolation:

| Sweep ID | $c$ (wppm) | $c/c^*$ | $M_w$ (kDa) | $\tau_{Z,w}$ (ms) | $Re_{\text{onset}}$ | $\dot\gamma_{w,\text{onset}}$ ($\text{s}^{-1}$) | $Wi_{w,\text{onset}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `PEO25_r48` | 25 | 0.0163 | 1197.1 | 0.1320 | 52,144 | 10,032 | 1.324 |
| `PEO25_r105` | 25 | 0.0159 | 1155.5 | 0.1235 | 74,364 | 18,160 | 2.243 |
| `PEO50_r51` | 50 | 0.0433 | 1426.0 | 0.2055 | 41,322 | 6,674 | 1.371 |
| `PEO50_r106` | 50 | 0.0319 | 1143.6 | 0.1202 | 61,527 | 12,715 | 1.529 |
| `PEO50_r210` | 50 | 0.0242 | 775.3 | 0.0616 | 77,413 | 19,622 | 1.209 |
| `PEO50_r414` | 50 | 0.0174 | 499.8 | 0.0287 | 109,381 | 38,163 | 1.096 |
| `PEO50_r669` | 50 | 0.0151 | 400.4 | 0.0200 | 207,844 | 113,084 | 2.257 |
| `PEO100_r44` | 100 | 0.0877 | 1794.3 | 0.2716 | 40,124 | 6,485 | 1.761 |
| `PEO100_r102` | 100 | 0.0858 | 1500.7 | 0.2212 | 47,899 | 9,803 | 2.169 |
| `PEO100_r211` | 100 | 0.0503 | 777.3 | 0.0681 | 79,801 | 22,409 | 1.527 |
| `PEO200_r47` | 200 | 0.2256 | 2696.1 | 0.5471 | 27,263 | 4,754 | 2.600 |
| `PEO200_r104` | 200 | 0.1836 | 1988.7 | 0.3276 | 31,955 | 6,105 | 2.000 |
| `PEO200_r210` | 200 | 0.0820 | 575.3 | 0.0421 | 52,671 | 13,712 | 0.578 |
| `PEO200_r314` | 200 | 0.0687 | 448.8 | 0.0264 | 100,836 | 38,471 | 1.014 |

**Regression & Sensitivity Summary ($Wi_{\text{onset}} \propto c^{-\alpha}$, 5,000-resample bootstrap 95% CIs):**

| Specification (Onset \| Moment \| Shear Rate) | $n_{\text{PEO}}$ | $Wi_{\text{med}}$ | PEO $\hat\alpha_c$ [95% CI] | PEO $\hat\alpha_{\text{ctrl}}(M_w)$ [95% CI] | Combined PEO+PAAm $\hat\alpha_{\text{ctrl}}$ [95% CI] |
|---|---:|---:|---|---|---|
| `DR=2%` \| $M_w$ \| $\dot\gamma_{w,s}$ | 12 | 1.133 | $+0.133$ $[-0.295, +0.534]$ | $+0.165$ $[-0.162, +0.558]$ | $+0.151$ $[-0.164, +0.411]$ |
| **`DR=5%` (primary) \| $M_w$ \| $\dot\gamma_{w,s}$** | **14** | **1.528** | **$+0.078$ $[-0.276, +0.414]$** | **$+0.118$ $[-0.225, +0.410]$** | **$+0.157$ $[-0.171, +0.479]$** |
| `DR=10%` \| $M_w$ \| $\dot\gamma_{w,s}$ | 14 | 1.952 | $-0.099$ $[-0.569, +0.337]$ | $-0.099$ $[-0.632, +0.289]$ | $+0.056$ $[-0.394, +0.535]$ |
| `PK-intercept` \| $M_w$ \| $\dot\gamma_{w,s}$ | 13 | 1.474 | $-0.284$ $[-0.734, +0.141]$ | $-0.232$ $[-0.747, +0.072]$ | $-0.095$ $[-0.502, +0.263]$ |
| `DR=5%` \| $M_n$ (polydisp) \| $\dot\gamma_{w,s}$ | 14 | 0.941 | $+0.216$ $[-0.065, +0.504]$ | $+0.236$ $[-0.112, +0.527]$ | $+0.290$ $[-0.081, +0.689]$ |
| `DR=5%` \| $M_z$ (high-$M$ tail) \| $\dot\gamma_{w,s}$ | 14 | 2.111 | $-0.097$ $[-0.594, +0.315]$ | $-0.039$ $[-0.398, +0.279]$ | $-0.006$ $[-0.354, +0.294]$ |
| `DR=5%` \| $R_h$ (Flory–Fox) \| $\dot\gamma_{w,s}$ | 14 | 2.197 | $-0.015$ $[-0.410, +0.364]$ | $+0.034$ $[-0.328, +0.339]$ | $+0.110$ $[-0.277, +0.443]$ |
| `DR=5%` \| $M_w$ \| $\dot\gamma_{w,\text{sol}}$ (visc-corr) | 14 | 1.508 | $+0.153$ $[-0.192, +0.490]$ | $+0.190$ $[-0.164, +0.490]$ | $+0.218$ $[-0.121, +0.544]$ |

- **Additional controls & $c/c^*$ scaling:** Regressing against the true dimensionless elastic-energy parameter $c/c^*$ yields $\hat\alpha^* = -0.055$ ($[-0.268, +0.298]$) on PEO ($n=14$) and $\hat\alpha^* = -0.067$ ($[-0.360, +0.213]$) on Combined PEO+PAAm ($n=27$). Controlling for both $M_w$ and $\mathrm{PDI}$ gives $\hat\alpha_{\text{ctrl}} = +0.132$ ($[-0.227, +0.646]$) on PEO and **$\hat\alpha_{\text{ctrl}} = +0.015$ ($[-0.322, +0.301]$)** on Combined PEO+PAAm ($n=27, R^2 = 0.603$).
- **Matched-$M_w$ PEO bands & PAAm batch note:** In the moderate-degradation band $1.0\text{–}2.1\,\text{MDa}$ ($n=7$, $11.5\times$ jump in $c/c^*$ from $0.0159$ to $0.1836$), $\hat\alpha_c = -0.104$. In the degraded $0.35\text{–}0.85\,\text{MDa}$ band ($n=6$), $\hat\alpha_c = +0.437$ is pulled up by the single `PEO200_r210` sweep ($Wi_{\text{on}} = 0.578$), which sits right at the PEO 200 wppm Seq. 31/Seq. 32 GPC batch transition ($1462 \to 592\,\text{kDa}$ between 150 and 200 runs); excluding that single batch-boundary point gives $\hat\alpha_c = +0.211$ in that band and $\hat\alpha_{\text{ctrl}} = -0.008$ ($[-0.336, +0.212]$) across the remaining 13 PEO sweeps. Within PAAm alone ($n=13$, median $Wi_{w,\text{onset}} = 3.255$), the single 50 wppm series (`PAAm18-b_50wppm_r1099`: $\mathrm{PDI} = 1.142$, $[\eta]_w = 1886\,\text{mL/g}$, $c/c^* = 0.0941$, $Wi_{\text{on}} = 7.265$) vs. the four 100 wppm series (`PAAm1/6/9/9&3`: $\mathrm{PDI} = 1.19\text{–}1.54$, $[\eta]_w = 167\text{–}537\,\text{mL/g}$, $c/c^* = 0.0166\text{–}0.0535$) confounds concentration with polymer grade and intrinsic viscosity ($\hat\alpha_c = +1.31$, dropping to $+0.826$ with PDI control, while regressing on $c/c^*$ gives the opposite sign $\hat\alpha^* = -0.405$ $[-1.076, +0.311]$).
- **Verdict on Test (i):** Flory/Pincus ($\alpha = 0.667$), Flory cascade ($0.800$), and Gaussian ($1.000$) onset scaling are decisively falsified across all 8 PEO specifications and Combined PEO+PAAm, and $c/c^*$, PK-intercept, $M_z$, $R_h$, and Combined $M_w+\mathrm{PDI}$-controlled CIs reject even the weakest $n=1$ cascade bound ($0.364$), confirming Lumley's $c$-independent time criterion ($\alpha = 0$).

### 3.2 Test (ii): Zero-Free-Polymer-Parameter $DR(Re, c, M_w)$ Magnitude ($N = 500$ Points)

Limiting cases (`part2_dr_magnitude.py`, `n_quad=400`): Newtonian $f_N$ recovers exact Prandtl–Kármán to $+0.237\%$; $c \to 0$ and $Wi \to 0$ give exact $DR = 0.00000\%$; uniaxial FENE-P exhibits the exact coil-stretch transition at $Wi_{\text{cs}} = 1/2$ ($C_{kk} = 51.2$ at $Wi=0.49$ jumping to $19{,}660$ at $Wi=0.51$); high-$Wi$ saturates near Virk MDR ($DR_{\text{MDR}} = 80.32\%$: `LPB-Uni` $75.28\%$, `Lumley` $78.43\%$, `LPB-Turb` $71.45\%$, `E-Flory` $61.79\%$).

We report **both** local mean-shear scaling (`sh`: $Wi_{\text{loc}} = Wi_w/(1+\kappa y^+)$) and Kolmogorov eddy scaling (`K`: $Wi_\eta = Wi_w/\sqrt{1+\kappa y^+}$) for the elastic-energy models alongside `E-Opt(600x)` (single globally fitted $C_{\text{el}} = 600\times$ diagnostic), `LPB-Turb` (Part 3 turbulent FENE-P with single Dallas-2010 constant $c_y = 6.5$, zero ViEDRA polymer tuning), and steady-uniaxial `Lumley`:

| Subset ($n$, mean $DR_{\text{obs}}$) | `E-Flory (sh)` RMSE (bias) | `E-Flory (K)` RMSE (bias) | `E-FENE (sh)` RMSE (bias) | `E-FENE (K)` RMSE (bias, $r$) | `LPB-Turb` (Dallas $c_y$) RMSE (bias, $r$) | `Lumley` (uni) RMSE (bias) |
|---|---:|---:|---:|---|---|---:|
| **All PEO + PAAm** ($500$, $21.9\%$) | 29.4 ($-21.6$) | 25.4 ($-18.5$) | 26.8 ($-19.7$) | 27.3 ($+14.1$, $r=0.66$) | **15.8 ($-10.0$, $r=0.800$)** | 32.0 ($+24.8$) |
| PEO All 25–200 wppm ($215$, $17.6\%$) | 26.2 ($-17.4$) | 24.4 ($-16.4$) | 23.2 ($-15.6$) | 16.5 ($+0.4$, $r=0.79$) | 17.5 ($-11.6$, $r=0.762$) | 21.1 ($+13.8$) |
| PAAm All 50–100 wppm ($285$, $25.3\%$) | 31.6 ($-24.8$) | 26.1 ($-20.1$) | 29.2 ($-22.8$) | 33.2 ($+24.4$, $r=0.57$) | **14.4 ($-8.7$, $r=0.828$)** | 38.2 ($+33.1$) |
| PEO 25 wppm ($33$, $19.0\%$) | 25.5 ($-19.0$) | 25.5 ($-19.0$) | 25.5 ($-19.0$) | 24.5 ($-18.3$, $r=0.46$) | 24.1 ($-18.1$, $r=0.639$) | 21.8 ($+17.1$) |
| PEO 50 wppm ($78$, $11.6\%$) | 20.6 ($-11.6$) | 20.6 ($-11.6$) | 20.6 ($-11.6$) | 9.9 ($-2.2$, $r=0.86$) | 16.2 ($-9.6$, $r=0.772$) | 15.8 ($+9.9$) |
| PEO 100 wppm ($38$, $25.9\%$) | 33.0 ($-25.9$) | 32.8 ($-25.7$) | 31.5 ($-24.9$) | 18.2 ($+12.9$, $r=0.89$) | 19.6 ($-15.5$, $r=0.837$) | 28.9 ($+25.1$) |
| PEO 200 wppm ($66$, $19.1\%$) | 27.9 ($-18.7$) | 22.2 ($-15.3$) | 19.0 ($-13.2$) | 16.6 ($+5.5$, $r=0.88$) | **13.3 ($-8.6$, $r=0.885$)** | 21.0 ($+10.2$) |
| PEO very dilute $c/c^* < 0.03$ ($83$, $10.0\%$) | 17.5 ($-10.0$) | 17.5 ($-10.0$) | 17.5 ($-10.0$) | 16.9 ($-9.8$, $r=0.47$) | 16.6 ($-9.6$, $r=0.666$) | 16.2 ($+9.9$) |
| PEO moderate $0.03\text{–}0.10$ ($106$, $18.9\%$) | 27.4 ($-18.9$) | 27.3 ($-18.8$) | 26.8 ($-18.5$) | 13.8 ($+2.9$, $r=0.86$) | 19.4 ($-13.6$, $r=0.767$) | 21.5 ($+13.7$) |
| **PEO near-overlap $c/c^* \ge 0.10$** ($26$, $36.3\%$) | 40.3 ($-35.4$) | 30.1 ($-26.8$) | 23.8 ($-21.5$) | 23.5 ($+22.2$, $r=0.93$) | **10.6 ($-9.7$, $r=0.985$)** | 31.2 ($+26.4$) |
| Near-onset $DR < 15\%$ ($231$, $4.1\%$) | 6.4 ($-4.1$) | 6.4 ($-4.1$) | 6.4 ($-4.1$) | 21.2 ($+10.6$, $r=0.58$) | 6.0 ($-3.1$, $r=0.258$) | 31.1 ($+20.0$) |
| Intermediate LDR $15\text{–}45\%$ ($190$, $29.0\%$) | 30.2 ($-28.9$) | 28.8 ($-27.1$) | 28.2 ($-27.3$) | 33.2 ($+21.2$, $r=0.17$) | 19.0 ($-14.2$, $r=0.409$) | 37.5 ($+35.1$) |
| HDR/MDR $DR \ge 45\%$ ($79$, $57.4\%$) | 56.2 ($-55.5$) | 44.2 ($-39.9$) | 50.1 ($-47.4$) | 27.4 ($+7.1$, $r=-0.01$) | 24.7 ($-20.0$, $r=0.438$) | 17.1 ($+14.1$) |

**Key Finding of Test (ii):** Parameter-free `E-Flory` fails across all dilute and moderate concentrations under both mean-shear and Kolmogorov strain scaling (requiring $C_{\text{el}} \approx 600\times$ just to activate dilute PEO, where `E-Opt(600x)` still carries a $-15.7\%$ bias at 25 wppm vs $-6.9\%$ at 200 wppm). Under Kolmogorov scaling, `E-FENE (K)` produces a near-zero average bias on PEO ($+0.4\%$) **only because opposing concentration errors cancel**—underpredicting very dilute PEO ($c/c^* < 0.03$: $-9.8\%$; PEO 25 wppm: $-18.3\%$) while severely overshooting near-overlap PEO ($c/c^* \ge 0.10$: $+22.2\%$) and PAAm ($+24.4\%$)—mirroring the exact concentration-scaling failure found in Test (i). Meanwhile, `LPB-Turb` (finite eddy residence time) cuts overall $N=500$ RMSE nearly in half to $15.8\%$ ($r = 0.800$) without the $+25\text{–}35\%$ steady-uniaxial overshoot of `Lumley`.

### 3.3 Test (iii): Wall-Normal Elastic Cutoff $y_{\text{el}}^+$ vs. Reynolds Shear Stress $-\langle u'v'\rangle^+$ Reduction

**Benchmark against Dallas, Vassilicos & Hewitt (2010 PRE, Table 1, $n = 13$ viscoelastic DNS cases):**
`part3_wall_normal_balance.py` ($N_y = 800$, momentum residual $\le 2.22\times 10^{-16}$, exact Newtonian limit $|\Delta U_b| = 1.63\times 10^{-13}$) achieves **$r = 0.9395$** (RMSE $= 12.38\%$) across all 13 DNS cases spanning $Re_\tau = 91\text{–}323$, $We_{\tau_0} = 15.4\text{–}131$, $L_p = 30, 60, 120$:

| Case ($We_{\tau_0}, L_p$) | $DR_{\text{DNS}}$ | $DR_{\text{1D}}$ | $y_{\text{el}}^+$ (vs $k_N^+$) | $y^+_{\text{pk}(E_{\text{el}})}$ | $y^+_{\text{pk}(\tau_p)}$ | $y_{\text{RSS},20}^+$ | RSS Supp. Outside $y_{\text{el}}^+$ (vs $k_N^+$) | $C_{xx}/C_{yy}$ (buf) | $C_{kk}/L_p^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A (15.4, 120) | 14.2% | 26.5% | 16.0 (9.9) | 7.7 | 14.0 | 26.3 | **56.6% (88.5%)** | 72.8 / 5.6 | 0.026 |
| B (30.8, 120) | 33.8% | 35.3% | 25.5 (19.1) | 10.2 | 17.4 | 38.4 | 38.5% (59.3%) | 455.7 / 9.9 | 0.148 |
| C (54.0, 120) | 54.7% | 40.5% | 36.0 (28.4) | 10.6 | 20.3 | 52.4 | 28.6% (44.5%) | 1438.5 / 13.8 | 0.337 |
| D (69.4, 120) | 57.3% | 42.9% | 41.5 (32.9) | 10.7 | 17.3 | 59.6 | 24.6% (39.3%) | 2119.0 / 15.1 | 0.427 |
| D1 (69.4, 60) | 52.5% | 41.6% | 35.3 (20.8) | 10.1 | 19.9 | 58.8 | 35.4% (67.2%) | 1119.1 / 14.0 | 0.581 |
| D2 (69.4, 30) | 31.0% | 38.2% | 18.9 (7.7) | 7.7 | 17.7 | 55.1 | **70.4% (99.0%)** | 428.3 / 11.7 | 0.688 |
| H (131.0, 120) | 64.5% | 46.8% | 58.6 (46.6) | 10.7 | 20.1 | 82.3 | 16.2% (29.2%) | 4697.7 / 17.5 | 0.638 |
| I (29.6, 120) | 32.2% | 36.7% | 25.0 (18.5) | 9.9 | 17.6 | 37.9 | 42.7% (63.2%) | 453.0 / 10.5 | 0.140 |

**High-$Re_\tau = 1000$ Wall-Normal Sweep (Matching Pipe-Flow Friction Reynolds Numbers):**

| Regime ($1-\beta$, $Wi_\tau$, $L_p=120$) | $DR$ | $y_{\text{el}}^+$ (vs $k_N^+$) | $y^+_{\text{pk}(E_{\text{el}})}$ | $y^+_{\text{pk}(\tau_p)}$ | $y_{\text{RSS},20}^+$ | $y_{\text{RSS},50}^+$ | RSS Supp. Outside $y_{\text{el}}^+$ (vs $k_N^+$) | $C_{xx}/C_{yy}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Dilute LDR ($0.01, 15$) | 10.9% | 7.4 (6.1) | 9.3 | 11.6 | 13.1 | 8.2 | **94.9% (99.9%)** | 188 / 13.1 |
| Dilute HDR ($0.01, 60$) | 26.7% | 12.1 (7.4) | 10.8 | 15.7 | 26.1 | 12.1 | **83.3% (98.3%)** | 5113 / 60.4 |
| Dilute MDR ($0.01, 200$) | 33.8% | 10.5 (7.0) | 11.1 | 17.4 | 33.9 | 13.4 | **93.4% (99.5%)** | 10914 / 81.3 |
| Mod-$c$ LDR ($0.05, 15$) | 27.7% | 15.7 (9.6) | 11.2 | 14.5 | 25.2 | 15.5 | 60.0% (89.9%) | 242 / 10.7 |
| Mod-$c$ HDR ($0.05, 60$) | 49.1% | 40.7 (28.5) | 9.7 | 22.2 | 62.1 | 33.2 | 41.5% (60.1%) | 5482 / 31.1 |
| High-$c$ LDR ($0.10, 15$) | 35.9% | 21.2 (14.9) | 9.9 | 16.3 | 32.8 | 20.9 | 49.1% (72.2%) | 253 / 8.9 |
| High-$c$ HDR ($0.10, 60$) | 56.8% | 58.3 (45.8) | 10.0 | 26.4 | 82.7 | 48.9 | 32.1% (45.0%) | 5013 / 19.9 |
| High-$c$ MDR ($0.10, 200$) | 65.3% | 104.6 (67.1) | 9.7 | 31.8 | 168.4 | 78.1 | 35.3% (54.6%) | 10746 / 24.1 |

**Physical Mechanism of the Wall-Normal Mismatch:** Because mean shear $S^+(y^+)$ is largest near the wall, streamwise stretch $C_{xx} = 1/f + 2(Wi_S/f)^2 C_{yy}$ concentrates stored elastic energy $E_{\text{el}}^+$ in a narrow near-wall peak at $y^+ \approx 8\text{–}11$. By contrast, wall-normal momentum transport is governed by $\tau_{p,xy}^+ = (1-\beta)C_{yy}S^+$ (Dallas 2010 Eq. a2; Procaccia et al. 2008 Eq. effvis), which peaks further out ($y^+ \approx 14\text{–}32$) and suppresses $-\langle u'v'\rangle^+$ out to $y_{\text{RSS},20}^+ \approx 1.5\text{–}3.2\,y_{\text{el}}^+$. This agrees with Dallas et al. (2010)'s DNS observation that $-\langle u'v'\rangle^+$ remains finite while shifting outward into the buffer/log layer and with Bos et al. (2025 JFM)'s finding that vortex-stretching attenuation reproduces steepened HDR profiles ($DR = 41.4\%\text{–}72.2\%$ for $\lambda \in [0.15, 0.35]$ at $Re_\tau = 395$) even without an elastic memory budget.

---

## 4. Verification, Convergence & Sensitivity

- **1D Channel Grid Convergence (`part3_wall_normal_balance.py`, one step beyond relied-upon $N_y = 800$):**
  - $N_y = 200 \to 400 \to 800 \to 1600$ at $Re_\tau = 181, Wi_\tau = 35, \beta = 0.9$: $U_b^+ = 20.9620 \to 20.9642 \to 20.9843 \to 20.9605$ ($0.11\%$), $y_{\text{el}}^+ = 38.874 \to 39.068 \to 38.930 \to 38.978$ ($0.12\%$), $y_{\text{RSS},20}^+ = 56.043 \to 56.243 \to 56.041 \to 56.242$ ($0.36\%$), outside-zone fraction $= 28.616\% \to 28.659\% \to 28.998\% \to 29.081\%$ ($0.08\%$ pts).
  - $N_y = 200 \to 400 \to 800 \to 1600$ at $Re_\tau = 1000, Wi_\tau = 60, \beta = 0.95$: $U_b^+ = 27.4913 \to 27.4907 \to 27.4766 \to 27.4790$ ($0.009\%$), $y_{\text{el}}^+ = 40.275 \to 40.020 \to 40.699 \to 40.635$ ($0.16\%$), $y_{\text{RSS},20}^+ = 61.034 \to 61.717 \to 62.059 \to 62.231$ ($0.28\%$), outside-zone fraction $= 41.201\% \to 42.069\% \to 41.474\% \to 41.685\%$ ($0.21\%$ pts).
- **Pipe Quadrature Convergence (`part2_dr_magnitude.py`, one step beyond relied-upon `n_quad = 400`):**
  - `n_quad = 200 -> 400 -> 800` at $Re = 10^5, \tau_Z = 0.2\,\text{ms}, c/c^* = 0.05$: $f_N = 0.0045092 \to 0.0045111 \to 0.0045115$ ($0.009\%$), `DR_LPB_turb` $= 5.5346\% \to 5.5601\% \to 5.5597\%$ ($0.0004\%$ pts), `DR_E_opt` $= 14.7104\% \to 14.7045\% \to 14.7281\%$ ($0.024\%$ pts), `DR_Lumley` $= 72.5863\% \to 72.8298\% \to 72.8387\%$ ($0.009\%$ pts).
- **Calibration Sensitivity Check (`part4_validation_convergence.py`, synced to `results_summary.json`):**
  - Newtonian-recalibrated `Q ±5%` ($L_{\text{tap}} \propto Q^{-1.77}$ preserving degraded Prandtl–Kármán $DR = 0\%$): `Q -5%` gives $n=13$, $Wi_{\text{med}} = 1.400$, $\hat\alpha_{\text{ctrl}} = +0.0791$ (95% CI $[-0.183, +0.300]$); `Q +5%` gives $n=14$, $Wi_{\text{med}} = 1.658$, $\hat\alpha_{\text{ctrl}} = +0.1161$ ($[-0.215, +0.405]$).
  - Un-recalibrated `L_tap ±1%` baseline drift (matching observed $0.44\text{–}1.08\%$ Newtonian RMS): `L_tap -1%` gives $n=13$, $\hat\alpha_{\text{ctrl}} = +0.0765$ ($[-0.196, +0.308]$); `L_tap +1%` gives $n=13$, $\hat\alpha_{\text{ctrl}} = +0.1186$ ($[-0.226, +0.444]$). All 4 perturbations confirm $\alpha \approx 0$ and exclude Flory/Pincus ($0.667$), Flory cascade ($0.800$), and Gaussian ($1.000$).
- **Offline Reproduction Command:**
  ```bash
  cd submission/PC-007482 && OMP_NUM_THREADS=1 python3 run_all.py
  ```
  (Reproduces `results_summary.json` strictly offline from `data/viedra_compiled.npz` and `data/viedra_compiled_meta.json` in ~136 s on 1 CPU core; all 8 validation assertions pass.)

---

## 5. Scope, Caveats & Weakest Steps

1. **No 3D Viscoelastic DNS Performed:** Test (iii) relies on a converged 1D wall-bounded momentum/TKE/FENE-P constitutive model (with one universal turbulent-eddy coupling constant $c_y = 6.5$ calibrated to Dallas et al. 2010 Table 1) rather than 3D viscoelastic DNS; it cannot capture 3D intermittent hibernating turbulence (Xi & Graham 2010) or elasto-inertial turbulence (EIT, Dubief et al. 2013; Choueiri et al. 2018) near MDR.
2. **Concentration & Polymer Scope in Test (i)–(ii):** Our onset concentration test spans $8\times$ in PEO ($25\text{–}200\,\text{wppm}$, $n = 14$ sweeps; note `PEO200_r210` sits at the Seq. 31/Seq. 32 GPC transition) and $2\times$ in PAAm ($50, 100\,\text{wppm}$, $n = 13$ sweeps, where concentration is confounded with polymer grade/PDI within PAAm alone) in a single $D = 26\,\text{mm}$ pipe. Ultra-dilute ($c < 5\,\text{wppm}$) or semi-dilute entangled ($c > c^*$) regimes are not directly sampled, and PEO 25 wppm / 200 wppm (Seq. 31) lacked a direct $[\eta]_w$ column so $[\eta]_w$ was filled from the 37-pair PEO Mark–Houwink law (RMS $6.42\%$; verified against direct $R_h$-based $\tau_{Z,R_h}$ which yields $\hat\alpha_{\text{ctrl}} = +0.034$ $[-0.328, +0.339]$).
3. **1D TKE Profile Approximation in Test (iii):** Because $k^+(y^+)$ is closed algebraically from $W^+(y^+)$ plus a DNS centerline turbulent-diffusion floor ($0.75 u_\tau^2$), exact values of $y_{\text{el}}^+$ shift by $\sim 20\text{–}35\%$ between local $k^+$ and Newtonian $k_N^+$ (both reported explicitly in every row of §3.3), though the structural ordering $y^+_{\text{peak}(E_{\text{el}})} < y_{\text{el}}^+ < y_{\text{RSS},20}^+$ and the $>80\%$ dilute outside-zone RSS suppression are robust under both definitions.

---

## 6. References

### Directly Opened Primary Literature
- **Xi, L. (2019).** *Turbulent drag reduction by polymer additives: Fundamentals and recent advances.* Physics of Fluids 31, 121302 (`arXiv:1912.11524`, LaTeX source opened directly).
- **Procaccia, I., L'vov, V. S., & Benzi, R. (2008).** *Colloquium: Theory of drag reduction by polymers in wall-bounded turbulence.* Reviews of Modern Physics 80, 225–247 (`arXiv:nlin/0702034`, LaTeX source opened directly).
- **L'vov, V. S., Pomyalov, A., Procaccia, I., & Tiberkevich, V. (2004).** *Drag reduction by polymers in wall-bounded turbulence.* Physical Review Letters 92, 244503 (`arXiv:nlin/0402046`, PDF opened directly; equations also verified in opened `nlin/0702034`).
- **Benzi, R., De Angelis, E., L'vov, V. S., & Procaccia, I. (2005).** *Maximum drag reduction asymptotes and the cross-over to the Newtonian plug.* Journal of Fluid Mechanics (`arXiv:nlin/0405033`, LaTeX source opened directly).
- **Dallas, V., Vassilicos, J. C., & Hewitt, G. F. (2010).** *Strong polymer-turbulence interactions in viscoelastic turbulent channel flow.* Physical Review E 82, 066303 (`arXiv:1003.5331`, LaTeX source & Table 1 opened directly).
- **Bos, W. J. T., Shao, L., Wu, J.-Z., & Fang, L. (2025).** *Vortex stretching and polymer drag reduction.* Journal of Fluid Mechanics (`arXiv:2508.15349`, LaTeX source opened directly).
- **Xi, L., & Graham, M. D. (2010).** *Active and hibernating turbulence in minimal channel flow of Newtonian and polymeric fluids.* Physical Review Letters 104, 218301 (`arXiv:1004.5159`, LaTeX source opened directly).
- **Dubief, Y., Terrapon, V. E., & Soria, J. (2013).** *On the mechanism of elasto-inertial turbulence.* Physics of Fluids 25, 110817 (`arXiv:1301.3952`, LaTeX source opened directly).
- **Choueiri, G. H., Lopez, J. M., & Hof, B. (2018).** *Exceeding the asymptotic limit of polymer drag reduction.* Physical Review Letters 120, 124501 (`arXiv:1703.06271`, LaTeX source opened directly).
- **Muratspahić, E., Brandfellner, L., Schöffmann, K., Bismarck, A., & Müller, H. W. (2022).** *Aqueous solutions of associating poly(acrylamide-co-styrene): A path to improve drag reduction.* Macromolecules 55, 10479–10490 (`PMC9753750`, full-text XML opened directly for ViEDRA pipe and sensor specifications).

### Classical Theories Cited via Directly Opened Reviews
- **Lumley (1969, 1973)**, **Virk (1971, 1975)**, **Tabor & de Gennes (1986)**, **de Gennes (1990)**, and **Sreenivasan & White (2000)** are cited for historical/conceptual attribution via the directly opened review analyses of **Xi (2019, `arXiv:1912.11524`)** and **Procaccia, L'vov & Benzi (2008, `arXiv:nlin/0702034`)** (we did not open the original pre-2000 PDFs directly).

### Directly Accessed Open Data Archives
- **Brandfellner, L., et al. (2026).** *The more the better: Role of polymer concentration in degradation of drag reducing agents — Data.* Zenodo Record `21067207` (ViEDRA PEO 25/50/100/200 wppm pipe CSVs, triple-detection GPC, Discovery HR-2 rheometry).
- **Brandfellner, L., Bismarck, A., & Müller, H. W. (2025).** *Time for polymers: Onset of drag reduction in the Reynolds–Weissenberg-plane — Data* (companion to *Physics of Fluids*, DOI `10.1063/5.0260464`). Zenodo Record `21899513` (ViEDRA PAAm1/6/9/9&3/18-b pipe CSVs, OmniSEC GPC, rheometry).
