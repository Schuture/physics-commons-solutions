# PC-001173: Conditional CO₂ Threshold Bounds for Initiating Cryogenian Snowball Deglaciation

## 1. Summary of Main Quantitative Findings

Using a seasonally resolved, conservative finite-volume 1D latitudinal Snowball Earth energy balance model (`snowball_model.py`) coupled to an open MIT-licensed 1D radiative-convective lookup table with pressure broadening and CO₂–CO₂ / H₂O continuum/CIA absorption (`data/radiation_N2_CO2_Sun.h5`, CLIMA/Kopparapu–Haqq-Misra lineage, 1 bar N₂ background + variable $p_{\mathrm{CO}_2} \in [10^{-4}, 10]$ bar), calibrated against six Hu et al. (2011) CAM3 points, the Hu et al. (2011) Kasting RCM, Pierrehumbert (2005) FOAM, Minsky et al. (2026) PCM, and Wu & Liu (2024) orbital experiments, we obtain the following **conditional** deglaciation thresholds $p_{\mathrm{CO}_2}^*$ (bar) for Sturtian termination (661 Ma, $S = 1287.02\text{ W m}^{-2} = 0.9456\,S_0$) and Marinoan termination (635 Ma, $S = 1289.78\text{ W m}^{-2} = 0.9477\,S_0$; Gough 1981 with $S_0 = 1361.0\text{ W m}^{-2}$):

1. **Constraint-tightening ladder (5–95% scrambled-Sobol intervals, $n=128$ per tier; `table_conditional_bounds.csv`):**
   - **T0 — Unconstrained Snowball prior** (tropical albedo $0.20$–$0.75$, extratropical snow $0.65$–$0.82$, belt half-width $8^\circ$–$25^\circ$, cloud/subsaturation net forcing $F_{\mathrm{net}} \in [-20, +10]\text{ W m}^{-2}$, diffusivity $0.25$–$0.55\text{ W m}^{-2}\text{ K}^{-1}$, $C_{\mathrm{eff}} \in [0.8, 2.5]\times 10^7\text{ J m}^{-2}\text{ K}^{-1}$, $e \in [0, 0.06]$, $\varepsilon \in [22^\circ, 24.5^\circ]$, criteria C1–C2 mixed):
     - **Sturtian (661 Ma):** median `0.146` bar, 5–95% **`[0.0024, 0.571]` bar** (`2.37 dex`, `236×`; min–max `[0.00010, 1.062]`, 3/128 censored at `1e-4` floor).
     - **Marinoan (635 Ma):** median `0.143` bar, 5–95% **`[0.0022, 0.565]` bar** (`2.40 dex`, `254×`; min–max `[0.00010, 1.051]`, 3/128 censored at floor).
   - **T2 — Fix clouds to CAM3/SAM-calibrated band** ($F_{\mathrm{net}} \in [-10, 0]\text{ W m}^{-2}$) and seasonal-onset criterion **C2**:
     - Sturtian **`[0.0027, 0.475]` bar** (`2.25 dex`), Marinoan **`[0.0025, 0.470]` bar** (`2.28 dex`). Fixing cloud forcing alone shrinks the width by only `0.12 dex` relative to T0 (`0.42 dex` relative to T1).
   - **T3a — Clean sea-glacier + snow (`R1`: $\alpha_{\mathrm{bare}} \in [0.50, 0.63]$, $\alpha_{\mathrm{snow}} \in [0.70, 0.80]$, $\phi_{\mathrm{sub}} \in [10^\circ, 20^\circ]$, C2, $F_{\mathrm{net}} \in [-10, 0]$):**
     - Sturtian median `0.241` bar **`[0.124, 0.421]` bar** (`0.53 dex`, `3.4×`); Marinoan median `0.238` bar **`[0.122, 0.416]` bar** (`0.53 dex`, `3.4×`).
   - **T3b — Yan et al. (2025) distributed continental dust (`R3`: $\alpha_{\mathrm{base}} \in [0.65, 0.75]$, global mean $\Delta\alpha_{\mathrm{glob}} \in [0.04, 0.08]$, C2, $F_{\mathrm{net}} \in [-10, 0]$):**
     - Sturtian median `0.133` bar **`[0.043, 0.273]` bar** (`0.80 dex`, `6.3×`); Marinoan median `0.131` bar **`[0.042, 0.269]` bar** (`0.81 dex`, `6.5×`).
   - **T3c — Moderate sea-glacier tropical dust belt (`R2`: $\alpha_{\mathrm{dust}} \in [0.30, 0.45]$, $\phi_{\mathrm{dust}} \in [12^\circ, 18^\circ]$, C2, $F_{\mathrm{net}} \in [-10, 0]$):**
     - Sturtian median `0.087` bar **`[0.026, 0.188]` bar** (`0.86 dex`, `7.2×`); Marinoan median `0.085` bar **`[0.025, 0.185]` bar** (`0.87 dex`, `7.4×`).
   - **T3d — Heavy "mudball" dust belt (`R2`: $\alpha_{\mathrm{dust}} \in [0.20, 0.30]$, $\phi_{\mathrm{dust}} \in [15^\circ, 22^\circ]$, C2, $F_{\mathrm{net}} \in [-10, 0]$):**
     - Sturtian median `0.0080` bar **`[0.00015, 0.052]` bar** (`2.55 dex`, 4/128 censored at `1e-4` floor); Marinoan median `0.0075` bar **`[0.00013, 0.051]` bar** (`2.58 dex`, 4/128 censored).
   - **T4 / T4b — Atmosphere, transport, and orbit completely fixed** ($F_{\mathrm{net}}=-5$, $D=0.35$, $C_{\mathrm{eff}}=1.5\times10^7$, modern orbit), isolating surface albedo/dust uncertainty alone:
     - Moderate dust (`T4`): **`0.74 dex`** (`5.4×`, Marinoan `[0.032, 0.177]` bar) vs **`0.87 dex`** in `T3c` — albedo/dust geometry accounts for **~85% of the log-width** once the regime is specified.
     - Clean ice (`T4b`): **`0.44 dex`** (`2.8×`, Marinoan `[0.139, 0.385]` bar) vs **`0.53 dex`** in `T3a`.

2. **Global Sobol variance decomposition ($Y = \log_{10} p_{\mathrm{CO}_2}^*$, Marinoan 635 Ma, $N=512$ base / 5,120 runs, 6/1024 censored at `1e-4` floor; 500-bootstrap 95% CIs):**
   - Dominant control is **surface albedo + dust belt geometry**: `alpha_trop` ($S_T = 0.671\,[0.554, 0.820]$, $S_1 = 0.450\,[0.268, 0.643]$), `phi_dust` ($S_T = 0.248\,[0.188, 0.321]$, $S_1 = 0.115\,[-0.002, 0.230]$), and `alpha_snow` ($S_T = 0.121\,[0.097, 0.150]$, $S_1 = 0.112\,[0.035, 0.200]$), far outweighing `F_net` ($S_T = 0.072$), `D` ($S_T = 0.048$), `ecc` ($S_T = 0.018$), `C_eff` ($S_T = 0.009$), and `obl_deg` ($S_T < 0.001$). Interactions contribute $\sim 19\%$ ($\sum S_1 = 0.812$, $\sum S_T = 1.187$). Sturtian (661 Ma, $N=256$) gives nearly identical indices (`alpha_trop` $S_T = 0.594$ vs `0.593`, `phi_dust` $S_T = 0.249$ vs `0.250`).

3. **Sturtian vs Marinoan comparison:**
   - Pure solar-luminosity evolution (661 vs 635 Ma, $\Delta S = 2.76\text{ W m}^{-2}$) shifts $p_{\mathrm{CO}_2}^*$ by only **`1.1%–4.2%`** (`St/Ma = 1.011–1.042` across R0–R4; Sturtian onset 717 Ma vs Marinoan end 635 Ma gives `3.4%–13.4%`).
   - Explaining the `56 Myr / 4 Myr = 14×` duration contrast under constant outgassing and no seafloor weathering requires a Marinoan uniform-albedo reduction of **`Δα = 0.087–0.182`** relative to Sturtian (`α_St = 0.60–0.75`) — roughly `1.5–3×` larger than Yan et al. (2025)'s global continental-dust signal (`Δα_glob ≈ 0.06`), quantitatively supporting either stronger tropical dust/ash concentration (Abbot & Pierrehumbert 2010) or carbon-cycle differences (seafloor weathering, Thomas et al. 2025; outgassing, Tasistro-Hart et al. 2025; or Sturtian cyclic hypotheses debated in Minsky et al. 2026 / Tasistro-Hart et al. 2026).

4. **Physical mechanisms quantified:**
   - **Pressure broadening + CIA (PB+CIA) vs fixed-1-bar RT:** Fixed-1-bar Byrne & Goldblatt (2014) + **corrected** Koll & Cronin (2018; *PNAS* 116(30):15308, 2019 corrigendum `10.1073/pnas.1910995116`, $a_{\mathrm{kc}}=-369.647\text{ W m}^{-2}$) at matched $F_{\mathrm{net}}=-5\text{ W m}^{-2}$ (algebraically identical to `BG14_Fnet+25` using the uncorrected `-339.647` typo since $-339.647-25=-369.647-(-5)=-364.647$) overestimates $p_{\mathrm{CO}_2}^*$ relative to CLIMA-LUT ($F_{\mathrm{net}}=-5$) by **`16×`** at $\alpha=0.50$ (`0.056` vs `0.0034` bar) and **`109×`** at $\alpha=0.60$ (`8.4` vs `0.077` bar). (Note BG14 is formally valid only for $p_{\mathrm{CO}_2} \le 0.01$ bar; values above are extrapolations shown strictly to isolate PB+CIA. Also note `BG14_Fnet+14` in `results_summary.json` retains the `+30 W m⁻²` typo offset.)
   - **PB+CIA compression of clean/dusty threshold ratio (consistent with Yan et al. 2025 Pt 2):** Adding a continental ice-sheet lapse-rate elevation cooling ($\Gamma = 6.5\text{ K km}^{-1}$, $h = 0 \to 3\text{ km}$) shifts both clean and dusty cases into the steeper PB+CIA radiative regime ($\beta_{\mathrm{CO}_2}$ rises from `14.9` to `29.0 W m⁻²` per e-fold between `0.046` and `0.205` bar), compressing the clean/dusty ratio from **`2.20×` → `1.66×`** (`R3`, global $\Delta\alpha=0.06$, $\alpha_{\mathrm{base}}=0.70$) and from **`7.15×` → `4.28×`** (`R3`, local peak $\Delta\alpha=0.25$, $\alpha_{\mathrm{base}}=0.75$).
   - **Initiation vs global runaway reopening (`extra_checks.json`):** With dynamic melt-albedo feedback ($\alpha_{\mathrm{melt}}=0.22$, sharp $T_{\mathrm{melt}}=273.15\text{ K}$ width `0.5 K` / smooth `271.35 K` width `1.5 K`), uniform ice (`R0`, $\alpha=0.60$) runs away at `0.95×` / `0.77×` of fixed-surface C2; an equatorial dust belt (`R2`, $\alpha_d=0.30, \phi_d=15^\circ$) runs away at **`1.18×` / `0.98×`** of C2; whereas mid-latitude melt initiation (`R4`, $\alpha_{\mathrm{trop}}=0.75, \alpha_{\mathrm{mid}}=0.35$, de Vrese et al. 2021) requires **`1.81×` / `1.44×`** of C2 (`0.027` / `0.021` bar vs `0.015` bar) to breach the bright tropical ITCZ snow barrier.
   - **Differential two-stream cloud-SW shielding over dark dust:** Relative to the $\alpha_{\mathrm{ref}}=0.60$ calibration point ($f_c=0.5$), increasing Snowball cloud albedo $r_c$ from `0` to `0.30` *raises* $p_{\mathrm{CO}_2}^*$ for heavy tropical dust (`R2`, $\alpha_d=0.25$: `0.027 → 0.048` bar, `+78%`) while *lowering* it for bright clean snow (`R0`, $\alpha=0.75$: `0.493 → 0.390` bar, `-21%`).
   - **Optical-layer dust-loading threshold (Yan et al. 2025 Pt 1 → Abbot & Pierrehumbert 2010):** Under steady-state advection into $|\phi|<15^\circ$ with $\alpha(\chi_d)=0.22+(0.58-0.22)e^{-\chi_d/0.05}$, emissions of `494–3,051 Tg yr⁻¹` already lower $\alpha_{\mathrm{dust}}$ to `0.39–0.22` at effective exposed residence time $f_{\mathrm{ret}}\tau_{\mathrm{sg}} = 10\text{ yr}$ (and saturate at `0.22` for $f_{\mathrm{ret}}\tau_{\mathrm{sg}} \ge 100\text{ yr}$). Thus even limited continental dust emission suffices to darken the tropical belt *unless* wind scour or cryoconite burial keeps $f_{\mathrm{ret}}\tau_{\mathrm{sg}} \lesssim 1\text{–}10\text{ yr}$.

---

## 2. Governing Model and Mathematical Formulation

On $x = \sin\phi \in [-1, 1]$ with zero-flux polar boundaries $(1-x^2)\partial_x T = 0$:
$$C_{\mathrm{eff}}(p_{\mathrm{CO}_2})\frac{\partial T}{\partial t} - \frac{\partial}{\partial x}\!\left[D(1-x^2)\frac{\partial T}{\partial x}\right] + \mathrm{OLR}(T+\Delta T_{\mathrm{elev}}, p_{\mathrm{CO}_2}) - F_{\mathrm{net}} = Q(x,t)\bigl[1 - \alpha_p(T+\Delta T_{\mathrm{elev}}, p_{\mathrm{CO}_2}, \mu(x,t), a_{\mathrm{eff}}) - \Delta\alpha_{\mathrm{cld}}^{\mathrm{SW}}(a_{\mathrm{eff}})\bigr]$$
- **Effective heat capacity:** $C_{\mathrm{eff}}(p_{\mathrm{CO}_2}) = C_0 + c_{p,\mathrm{CO}_2} p_{\mathrm{CO}_2}/g$, with $C_0 = 1.5\times10^7\text{ J m}^{-2}\text{ K}^{-1}$ (1 bar N₂ column $\approx 10^7$ + solid ice thermal skin $\approx 4.4\times10^6\text{ J m}^{-2}\text{ K}^{-1}$).
- **Exact Keplerian insolation and insolation-weighted zenith cosine:** Solved via Newton–Raphson on Kepler's equation ($e, \varepsilon, \varpi$) with analytical hour-angle integration for $\bar{\mu}(\phi,t) = \int_{-H_0}^{H_0}\cos^2 z\,dH / \int_{-H_0}^{H_0}\cos z\,dH$. Verified against 64-point Gauss–Legendre quadrature on $[-H_0, H_0]$: max $|Q-Q_{\mathrm{GL}}| = 5.68\times10^{-14}\text{ W m}^{-2}$, max $|\bar{\mu}-\bar{\mu}_{\mathrm{GL}}| = 5.83\times10^{-16}$.
- **Radiative transfer (`data/radiation_N2_CO2_Sun.h5`):** MIT-licensed `BlueMarbleSpace/hextor` commit `aec7252ed90f4f96ae86b43fba41aaa1b989aad8` (SHA-256 `ec85833df1bc1cdecab52e78c73900bb9eacafe039458efdbf7171a81425e623`), 1D radiative-convective table (CLIMA/Kopparapu–Haqq-Misra lineage) with $p_{\mathrm{dry}} = 1.0\text{ bar N}_2 + p_{\mathrm{CO}_2}$, 91 $p_{\mathrm{CO}_2}$ levels ($9.995\times10^{-5}$ to $10.0$ bar), $T_s \in [190, 370]$ K, $z \in \{0^\circ, 30^\circ, 60^\circ, 90^\circ\}$, $a_s \in \{0.2, 0.4, 0.6, 0.8, 1.0\}$. Assumes a **saturated moist adiabat (RH = 1.0, no surface inversion)**; missing `-1` sentinels in the CO₂-condensing corner ($p_{\mathrm{CO}_2}\ge 0.70$ bar, $T\le 230$ K; 65/1748 OLR cells) are filled by downward power-law extrapolation per `radiation.f90`.
- **Net cloud minus subsaturation/inversion forcing ($F_{\mathrm{net}}$):** Because the RH = 1.0 table already contains `+10 to +27 W m⁻²` stronger clear-sky greenhouse than dry, inversion-capped Snowball GCMs (plus lower H₂O NIR planetary albedo, e.g., `0.530` vs `0.60` at $T=260$ K, $p=0.1$ bar, $a_s=0.60$), adding full LWCF on top would double-count warming. We define $F_{\mathrm{net}} \equiv F_{\mathrm{cld}}^{\mathrm{LW}} - \Delta\mathrm{OLR}_{\mathrm{subsat/inv}}$ and calibrate it directly against Hu et al. (2011) CAM3 (`Fig. 1b`): $F_{\mathrm{net}} = -5\text{ W m}^{-2}$ (global-mean LWCF $\sim 14\text{ W m}^{-2}$ minus $\sim 19\text{ W m}^{-2}$ subsaturation/inversion offset) achieves **`RMSE = 1.95 K`** on global-mean $T$ and `2.60 K` on equatorial $T$ across `100–12,800 ppmv` (where $p_s\approx 1$ bar), then diverges upward by `+4.7 K` at `0.1 bar` and `+17.4 K` at `0.2 bar` — matching Hu et al. (2011)'s PB+CIA onset (`+10` to `+18 K` in Kasting RCM / `+11 K` in CAM3 without the `271.35 K` sea-ice cap). We span `[-10, 0] W m⁻²` for the CAM3/SAM cluster and `[-20, +10] W m⁻²` for the full FOAM-to-LMDz envelope.
- **Two-stream differential cloud SW term:** For a non-absorbing cloud of fractional cover $f_c$ and spherical albedo $r_c$ over surface $a_s$, multiple reflection gives exact $\Delta\alpha_{\mathrm{cld}}(a_s) = f_c r_c (1-a_s)^2 / (1-r_c a_s)$. Evaluating $\Delta\alpha_{\mathrm{cld}}(a_s) - \Delta\alpha_{\mathrm{cld}}(0.60)$ preserves calibration at $a_s=0.60$ while isolating differential SW shielding over dark dust vs bright snow.
- **Five surface-albedo regimes (`surface_albedo_profile`):**
  - `R0`: Uniform $\alpha_0$.
  - `R1`: Clean sea-glacier ($\alpha_{\mathrm{bare}}$ for $|\phi|<\phi_{\mathrm{sub}}$, $\alpha_{\mathrm{snow}}$ outside; $\tanh$ smoothing $\Delta\phi=2^\circ$).
  - `R2`: Tropical dust belt ("Mudball", Abbot & Pierrehumbert 2010; $\alpha_{\mathrm{dust}}$ for $|\phi|<\phi_{\mathrm{dust}}$, $\alpha_{\mathrm{snow}}$ outside).
  - `R3`: Distributed continental dust (Yan et al. 2025; Gaussian drop centered at $22^\circ$, $\sigma=14^\circ$, matching global-mean $\Delta\alpha_{\mathrm{glob}}$ or local peak $\Delta\alpha_{\mathrm{peak}}$).
  - `R4`: Mid-latitude snowfall-albedo asymmetry (de Vrese et al. 2021; bright ITCZ $|\phi|<15^\circ$ at $\alpha_{\mathrm{trop}}$, aged/dusty $15^\circ$–$45^\circ$ at $\alpha_{\mathrm{mid}}$, polar snow $\alpha_{\mathrm{pole}}=0.78$).
- **Initiation criteria:** **C1** ($\max_\phi \overline{T}^{\mathrm{yr}} \ge 273.15$ K), **C2** ($\max_{\phi,t} T \ge 273.15$ K; default), **C2m** (monthly-mean max $\ge 273.15$ K), **C3** ($\max_\phi \overline{T}^{\mathrm{yr}} \ge 265.45$ K = $-7.7^\circ$C, Wu et al. 2021 proxy). Root-finding uses Brent's method in $\log_{10} p_{\mathrm{CO}_2}$ (`xtol = 1e-4` dex).
- **Exact implicit-function sensitivity:** At the 0D melting threshold $Q_{\mathrm{eff}}[1-\alpha_p(p^*,T_m,\mu,a_s)] - \mathrm{OLR}(p^*,T_m) + F_{\mathrm{net}} = 0$, letting $\beta_{\mathrm{CO}_2} \equiv -\partial\mathrm{OLR}/\partial\ln p - Q_{\mathrm{eff}}\,\partial\alpha_p/\partial\ln p > 0$:
  $$\frac{\partial\ln p^*}{\partial a_s} = \frac{Q_{\mathrm{eff}}}{\beta_{\mathrm{CO}_2}}\frac{\partial\alpha_p}{\partial a_s}, \qquad \frac{\partial\ln p^*}{\partial F_{\mathrm{net}}} = -\frac{1}{\beta_{\mathrm{CO}_2}}, \qquad \frac{\partial\ln p^*}{\partial \ln S} = -\frac{Q_{\mathrm{eff}}(1-\alpha_p)}{\beta_{\mathrm{CO}_2}}.$$
  In 0D (`a=0.60`, `p*=0.2051` bar, $\beta_{\mathrm{CO}_2}=29.02\text{ W m}^{-2}\text{ e-fold}^{-1}$), analytical derivatives match finite differences to `3.2×10⁻¹⁰%` (`dF`), `0.73%` (`dlnS`), and `2.68%` (`da`, finite $\Delta a=0.005$ curvature). In the 1D seasonal EBM (`R2`, $\alpha_d=0.30, \phi_d=15^\circ$), meridional diffusion exports heat from the dark equatorial belt, raising $|d\ln p^*/dF_{\mathrm{net}}|$ by `17%` (`0.0787` vs `0.0672` local 0D, effective doubling forcing `8.8 W m⁻²` vs `10.3 W m⁻²` local 0D) and tempering $|d\ln p^*/d\ln S|$ (`13.95` vs `19.01` local 0D, because global snow has lower $1-\alpha_p$).
- **Numerical integration & parity:** Implicit Backward Euler (`be`) and Crank–Nicolson (`cn`) with Newton inner iterations and a Numba-compiled Thomas tridiagonal solver. Numba vs pure-NumPy parity agrees to `5.68×10⁻¹³ K` in $T$ and `2.84×10⁻¹⁴ W m⁻²` in energy residual.

---

## 3. Verification, Limiting Cases, and Convergence

![Benchmarks and convergence](fig1_benchmarks_convergence.png)

### Convergence Table (Marinoan 635 Ma, $F_{\mathrm{net}}=-5$, $D=0.35$, $C_{\mathrm{eff}}=1.5\times10^7$; relative error vs `288×288 CN`)

| Grid `(N_lat, N_time, scheme)` | `R0 (α=0.60) C1` [bar] | err [%] | `R0 (α=0.60) C2` [bar] | err [%] | `R2 (α_d=0.30, φ=15°) C2` [bar] | err [%] | `lat*` [deg] | `R2` E-res [W m⁻²] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(36, 48, be)` | 0.119528 | 0.199 | 0.071944 | 3.193 | 0.046011 | 0.089 | +4.8 | +3.4e-3 |
| `(72, 72, be)` | 0.119571 | 0.162 | 0.071197 | 2.123 | 0.046165 | 0.424 | +4.0 | +1.6e-3 |
| `(144, 144, be)` *(prod.)* | 0.119661 | 0.088 | 0.070435 | 1.029 | 0.046091 | 0.264 | +3.6 | +4.1e-4 |
| `(288, 288, be)` *(+1 ref.)* | 0.119711 | 0.045 | 0.070090 | 0.535 | 0.046035 | 0.141 | +3.8 | +1.0e-4 |
| `(144, 365, be)` | 0.119722 | 0.037 | 0.070020 | 0.434 | 0.046016 | 0.100 | +3.6 | +6.5e-5 |
| `(144, 730, be)` | 0.119743 | 0.019 | 0.069867 | 0.215 | 0.045990 | 0.043 | +3.6 | +1.6e-5 |
| `(144, 144, cn)` | 0.119767 | 0.0014 | 0.069713 | 0.0069 | 0.045962 | 0.0174 | +3.6 | +1.9e-4 *(midpt)* |
| `(288, 288, cn)` *(ref.)* | 0.119766 | 0.000 | 0.069717 | 0.000 | 0.045970 | 0.000 | +3.8 | +5.0e-5 *(midpt)* |

*(Endpoint post-hoc CN residuals were `0.037`/`0.018 W m⁻²` due to evaluating fluxes at $T_{n+1}$ rather than the CN midpoint; exact midpoint residuals in `extra_checks.json` are `7.5e-4` (`72²`), `1.9e-4` (`144²`), and `5.0e-5 W m⁻²` (`288²`), demonstrating clean $O(\Delta t^2)$ convergence. Independent verifier check at `576×288 CN` gave `R2 = 0.045971` bar, within `0.002%` of `288×288 CN` `0.045970` bar.)*

Additional checks (`results_summary.json`, `extra_checks.json`):
- **0D analytical limit** ($D=0$, $Q=S/4$, $z=60^\circ$, $\alpha=0.663$, $F_{\mathrm{net}}=0$): `0.294774` vs exact root `0.294768` bar (rel err `1.95×10⁻⁵`).
- **Discretization/interpolation sensitivity:** smoothing width $\Delta\phi \in \{0.5^\circ, 1^\circ, 2^\circ, 4^\circ\}$ gives `R2` = `0.04589, 0.04594, 0.04609, 0.04721` bar (`+2.4%` only at $4^\circ$); zenith interpolation `z`-linear vs `cos z`-linear gives `0.07044` vs `0.06939` (`R0`) and `0.04609` vs `0.04517` (`R2`, `<2%`); cold extrapolation `power` vs `clamp` agrees to `3×10⁻¹⁰` bar (`R0`); `tol_K` `1e-4` vs `1e-5` agrees to `1×10⁻⁸` bar; omitting $C_{\mathrm{CO}_2}$ shifts `R0` from `0.07044` to `0.06768` bar (`-3.9%`).
- **$C_{\mathrm{eff}}$ limits (`R0`, $\alpha=0.60$):** Monotonic transition from polar-summer melt (`C=2e6`: `0.00185` bar, `lat*=+80.4°`) through Snowball regime (`C=1.5e7`: `0.0684` bar, `lat*=+30.9°`, `T_eq=262.2 K`) to annual-mean limit (`C=5e8`: `0.1224` bar, `lat*=+0.8°`; `annual_mean_only`: `0.1190` bar — `3%` Jensen difference from nonlinear `palb(T, μ(t), a_s)` averaging).
- **CO₂ frost-point check:** `co2_condenses = False` across **all** `T0–T4` ladder samples. In the coldest extreme check (`D=0.25, F_net=-20, S=0.9413 S0`), CO₂ remains above frost up to $\alpha=0.75$ (`0.893` bar, `T_min=203.3 K > 193.2 K`), but **condenses at $\alpha=0.80$** (`1.403` bar, `T_min=187.2 K < 198.6 K`). Note that the apparent drop in `T_min` from `203.26 K` ($\alpha=0.75$, `0.893` bar) to `187.16 K` ($\alpha=0.80$, `1.403` bar) is a cold-corner LUT extrapolation artifact: once $p_{\mathrm{CO}_2}\ge 0.70$ bar removes the `190 K` table row ($T_{\min,\mathrm{valid}}=200$ K), the fitted lower-end slope flattens ($n_{\mathrm{lo}}=1.994$ at `0.893` bar $\to 1.450$ at `1.403` bar), causing extrapolated $\mathrm{OLR}(180\text{ K})$ to *rise* from `47.38` (`0.75` bar) / `48.03` (`0.893` bar) to `50.90 W m⁻²` (`1.403` bar). All `T0–T4` ladder runs stay clear of this artifact (`frac_co2_cond = 0.0`).

### Benchmarks Against Published GCMs/RCMs (`table_benchmarks.csv`)

| Benchmark | Model Configuration | This Work | Literature Value | Note |
|---|---|---:|---:|---|
| Hu et al. (2011) Kasting RCM (0D, $z=60^\circ$) | `CLIMA-LUT`, $\alpha=0.663, F_{\mathrm{net}}=0$ | `0.295` bar | `0.33` bar | RH=1.0 vs RH=0.8 in Hu 2011 |
| Hu et al. (2011) Kasting RCM (1D eq, C1) | `CLIMA-LUT`, $\alpha=0.663, F_{\mathrm{net}}=0$ | `0.2135` bar | `0.21` bar | Matches within `1.7%` |
| Hu et al. (2011) CAM3 (6 pts, `100 ppm–0.2 bar`) | `CLIMA-LUT`, $F_{\mathrm{net}}=-5$ | RMSE `1.95 K` (≤12.8k) | Fig. 1b curve | `+4.7 K` @ 0.1, `+17.4 K` @ 0.2 bar (PB+CIA) |
| Pierrehumbert (2005) FOAM ($\alpha=0.664$) | `CLIMA-LUT`, $F_{\mathrm{net}}=-20$ | `-28.6 K` @ 0.2 bar (`C1=0.438`) | `~-30 K` @ 0.2 bar (`>0.2`) | Outlier cloud-poor GCM |
| Minsky et al. (2026) PCM LBL (`288 K, 9138 ppm`) | `CLIMA-LUT`, $S=1279$ | PALB `0.2631` | Implied `0.2627` | Exact to `4×10⁻⁴` |
| Abbot & Pierrehumbert (2010) Mudball (`R2`) | $\phi_d=10$–$20^\circ, \alpha_d=0.25$–$0.45$ | `0.0026–0.218` bar | `0.01–0.1` bar | Centered at $\phi_d=15^\circ$: `0.027–0.133` |
| Wu, Liu & Zhao (2021) melt-pond ratio | $\alpha=0.60, C_{\mathrm{eff}}=0.8$–$1.5\times10^7$ | `C1/C2 = 1.65–3.94×` | `~4×` (`T_eq = -7.7°C`) | `T_eq@C2 = 252.2–262.7 K` (`-21` to `-10°C`) |
| Wu & Liu (2024) orbital envelope (`R0, α=0.60`) | $e\in[0,0.06], \varepsilon\in[22^\circ,24.5^\circ]$ | **`0.050–0.090` bar** | **`0.06–0.10` bar** | High $e$, high $\varepsilon$ minimizes threshold |
| Yan et al. (2025) Pt 2 clean/dusty ratio | `R3` ($\Delta\alpha_{\mathrm{glob}}=0.06$), $h=0\to 3$ km | `2.20× → 1.66×` | `~4–7×` → `~1.5–2.0×` | Local peak `0.25`: `7.15× → 4.28×` |
| Chaverot et al. (2024) extra forcing (`S0, α=0.60`) | `BG14`, $F_{\mathrm{cld}}=14, \varepsilon=0^\circ$ (SI typo `-339.647`) | `97.8 W m⁻²` *(corr. `67.8`)* | `~90 W m⁻²` | Matches Chaverot SI `-339.647`; KC18 2019 corrigendum `-369.647` gives `67.84 W m⁻²` |

*(Note on Wu & Liu 2024: our 1D EBM predicts minimum $p_{\mathrm{CO}_2}^*$ at high eccentricity $e=0.06$ and high obliquity $\varepsilon=24.5^\circ$ because peak melting occurs at subtropical latitude $+32^\circ$, whereas Wu & Liu 2024 report low obliquity favors **equatorial** maximum monthly insolation; this difference arises because their land-ice melt-pond model triggers at the equator while uniform-albedo `R0` triggers at $30^\circ$.)*

---

## 4. Regime Maps, Mid-Latitude Transition, and Sturtian–Marinoan Bounds

![Dust and albedo regimes](fig2_dust_albedo_regimes.png)
![Mid-latitude initiation and runaway](fig3_midlat_orbital_runaway.png)
![Sturtian vs Marinoan bounds and Sobol](fig4_sturtian_marinoan_bounds_sobol.png)

Key takeaways from the full parameter grids (`table_regimes_r0_r2.csv`, `results_summary.json`):
- **Clean bare ice vs snow (`R1`, $\phi_{\mathrm{sub}}=15^\circ, \alpha_{\mathrm{snow}}=0.75$):** `α_bare = 0.63 → 0.316` bar; `0.55 → 0.224` bar; `0.45 → 0.133` bar; extreme cracked bubble-free marine ice end-member `0.27 → 0.034` bar *(note: Hoffman et al. 2017 quotes `0.27` as **spectral** albedo and `0.63` as **broadband** albedo)*.
- **Tropical dust belt (`R2`, Marinoan 635 Ma, C2, $F_{\mathrm{net}}=-5$):** For $\phi_{\mathrm{dust}}=15^\circ$, dropping $\alpha_{\mathrm{dust}}$ from `0.55 → 0.20` lowers $p_{\mathrm{CO}_2}^*$ by `17×` (`0.224 → 0.013` bar); widening $\phi_{\mathrm{dust}}$ from `10° → 20°` at $\alpha_{\mathrm{dust}}=0.30$ lowers it by `12×` (`0.125 → 0.010` bar).
- **Mid-latitude initiation jump (`R4`, Fig. 3A):** Whenever $\alpha_{\mathrm{mid}} \le 0.60$ and $\alpha_{\mathrm{trop}} \ge 0.65$, melting starts at $|\phi^*| \approx 25^\circ\text{–}32^\circ$ rather than the equator, reaching `0.0008–0.010` bar for $\alpha_{\mathrm{mid}}=0.30\text{–}0.40$ ($\alpha_{\mathrm{trop}}=0.75$), though full global reopening requires `1.44–1.81×` higher $p_{\mathrm{CO}_2}$ (Fig. 3B).
- **Zero-sink outgassing timescales (`p*/V`, lower bound ignoring seafloor weathering):** At $V = 5.7\text{–}47\text{ bar Gyr}^{-1}$ (Fischer 2020 arc to Catling & Kasting 2017 modern): clean `R1` (`0.224–0.227` bar) takes `4.8–39.8 Myr`; Yan-2025 `R3` (`0.129–0.131` bar) takes `2.7–23.0 Myr`; heavy dust `R2` ($\alpha_d=0.25, \phi_d=15^\circ$: `0.027–0.028` bar) takes `0.6–4.9 Myr`. This leaves room for both the ~4 Myr Marinoan (under moderate-to-high dust or high outgassing) and the ~56 Myr Sturtian (requiring either low outgassing + clean snow `R0 a=0.75` or substantial seafloor weathering per Thomas et al. 2025).

---

## 5. Scope, Assumptions, Limitations, and Weakest Step

**Scope / non-claims:** All bounds are **conditional** on (i) a hard-Snowball pre-melt ice cover without dynamic 3D clouds, ocean/sea-glacier flow, or interactive continental ice sheets; (ii) a fixed `1.0 bar N2` background (Neoproterozoic $p_{\mathrm{O}_2}$ may have been `0.05–0.15 bar` lower, Hu 2011; nonradiative downward tropospheric expansion from added CO₂ mass, Edkins & Davies 2021, is not independently parameterized beyond CLIMA's `p_dry = 1 + pCO2` radiative column); (iii) non-CH₄/non-N₂O atmospheres and no stratospheric volcanic/dust aerosols; (iv) constant-in-time albedo during each fixed-surface threshold solve (dynamic feedback tested separately in `R0, R2, R4` only); and (v) no Bayesian likelihood weighting over priors — intervals are uniform-box 5–95% scrambled-Sobol quantiles, **not** posterior probabilities of Earth's true Cryogenian $p_{\mathrm{CO}_2}$.

**Weakest step:** Representing 3D cloud radiative feedbacks, subsaturation ($\mathrm{RH}<1$), cold surface temperature inversions, and dynamic water-vapor NIR absorption inside a saturated (`RH = 1.0`) 1D radiative-convective lookup table via a single spatially and $p_{\mathrm{CO}_2}$-independent scalar offset $F_{\mathrm{net}} \equiv F_{\mathrm{cld}}^{\mathrm{LW}} - \Delta\mathrm{OLR}_{\mathrm{subsat/inv}}$. While calibrated against Hu et al. (2011) CAM3 (`RMSE = 1.95 K` for $\le 12{,}800$ ppmv) and bounded across `[-20, +10] W m⁻²`, real Snowball clouds vary with latitude, season, optical depth, and $p_{\mathrm{CO}_2}$ (e.g., CAM3 tropical peak shifts from `45°S` to `12°S`, Fig. 2b of Hu et al. 2011), and dry-air inversion errors grow nonlinearly at high $p_{\mathrm{CO}_2}$. Secondary weaknesses: `elev_penalty_K` shifts surface $T$ by $\Gamma h$ while retaining full sea-level column opacity (omitting the lower `1–3 km` CO₂/H₂O column thinning) rather than explicit continental ice-sheet topography/fraction, and the dust-flux mass balance adopts a single illustrative optical darkening parameter $\chi_* = 0.05\text{ kg m}^{-2}$.

---

## 6. Sources Consulted (Opened vs Abstract-Only)

**Full text / source / data opened:**
- Hoffman et al. (2017), *Sci. Adv.* 3, e1600983 (`PMC5677351` full XML): 6-GCM intercomparison, sea-glacier sublimation zone, bare ice/cryoconite albedos (`0.27` spectral for cracked bubble-free marine ice, `0.63` broadband for cold sublimating meteoric ice), Sturtian vs Marinoan rift/topography contrast.
- Tasistro-Hart et al. (2025), *PNAS* 122, e2418281122 (`PMC12067226` full XML): 4 Myr Marinoan duration, 0D albedo/outgassing sensitivity.
- Minsky, Wordsworth, Johnston & Knoll (2026), *PNAS* 123, e2525919123 (`PMC13167782` full XML): PCM LBL check point (`288 K, 9138 ppm, S=1279 W m⁻²`), Sturtian limit-cycle hypothesis (and title reference to comment Tasistro-Hart et al. 2026, *PNAS* 123, e2634414123).
- Hu, Yang, Ding & Peltier (2011), *Clim. Past* 7, 17–25 (full 9 pp PDF + visual read of Figs. 1–2): CAM3, FOAM, LMDz, Kasting RCM, PB+CIA effects.
- Chaverot et al. (2024), *GRL* (`arXiv:2407.10679` full TeX + SI pp. 1–8): Koll & Cronin (2018) linear OLR coefficients (SI p. X-3 prints `-339.647`, inheriting the typo corrected to `-369.647 W m⁻²` in *PNAS* 116(30):15308, 2019, `10.1073/pnas.1910995116`, Crossref verified) and extra-forcing benchmark (`~90 W m⁻²` beyond `14 W m⁻²` clouds).
- Haqq-Misra et al. (2016), *ApJ* 827, 120 (`arXiv:1605.07130` TeX Appendix A): CLIMA radiative parameterization conventions.
- `arXiv:2611.00357` (2026 preprint, full TeX): salinity/ice-albedo 1D Snowball sensitivity context.
- `BlueMarbleSpace/hextor` (`radiation_N2_CO2_Sun.h5`, `radiation.f90`, `README.md`, `notes/subsaturated_rce_tables.md`, MIT License, commit `aec7252ed90f4f96ae86b43fba41aaa1b989aad8`).

**Full abstract read via Crossref/OpenAlex (publisher PDFs gated; not bypassed):**
- Wu, Liu & Zhao (2021), *JGR Atmos.*, `10.1029/2020JD033833` (melt-pond onset `-7.7°C`, `~4×` ratio).
- Yan, Yang, Li, Ji & Yuan (2025), *JGR Atmos.* 130, `10.1029/2024JD042495` (Part 1: dust emission `494–3,051 Tg yr⁻¹`).
- Yan, Yang & Li (2025), *JGR Atmos.* 130, `10.1029/2025JD043536` (Part 2: surface-dust `Δα≈0.06` global / `0.2–0.3` local; `4–7×` without vs `1.5–2.0×` with ice sheets; omits sea-glacier transport).
- Thomas, Macdonald & Catling (2025/2026), *Geology* 54, 158–162, `10.1130/G53722.1` (seafloor weathering `25–53×` Sturtian vs `<15×` Marinoan).
- Abbot & Pierrehumbert (2010), *JGR Atmos.* 115, D03104, `10.1029/2009JD012007` ("Mudball" `0.01–0.1` bar).
- Abbot et al. (2012), *GRL*, `10.1029/2012GL052861` (6-GCM cloud warming reduces $p_{\mathrm{CO}_2}^*$ by `10–100×`).
- de Vrese et al. (2021), *Commun. Earth Environ.*, `10.1038/s43247-021-00160-4` (mid-latitude snowfall-albedo + dust initiation).
- Edkins & Davies (2021), *JGR Atmos.*, `10.1029/2021JD035423` (nonradiative downward tropospheric expansion).
- Wu & Liu (2024), *GRL*, `10.1029/2024GL111326` (orbital variation `6–10×10⁴ ppmv`).
- Pierrehumbert (2005), *JGR*, `10.1029/2004JD005162` (also cited with quantitative values in Hu et al. 2011 full PDF).
- Note: Byrne & Goldblatt (2014) quadratic forcing formula `5.32 ln(C/C0) + 0.39 [ln(C/C0)]^2` was obtained from search summary and cross-checked directly against `radiation_N2_CO2_Sun.h5` (within `5%` at `T=288 K` for $p_{\mathrm{CO}_2}\le 0.01$ bar); Gough (1981) solar evolution formula is standard and cited in Minsky et al. (2026) and `arXiv:2611.00357`. Zenodo API returned HTTP 403 and was not bypassed.

---

## 7. Reproduction

Single-CPU reproduction from `submission/PC-001173/` (Python 3.10 with `numpy`, `scipy`, `h5py`, `matplotlib`, `numba`):

```bash
cd submission/PC-001173
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_experiments.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 extra_checks.py
```

Measured runtime on this shared host (1 busy core, `< 1 GB` RAM): `run_experiments.py` = `2031 s` (dominated by Sobol `N=512` + `N=256`×2 and 18-tier ladder); `extra_checks.py` = `36 s`.

Artifacts: `snowball_model.py`, `run_experiments.py`, `extra_checks.py`, `data/radiation_N2_CO2_Sun.h5` (+ `HEXtor_MIT_LICENSE.txt`, `PROVENANCE.md`), `results_summary.json`, `extra_checks.json`, `table_convergence.csv`, `table_benchmarks.csv`, `table_regimes_r0_r2.csv`, `table_conditional_bounds.csv`, and `fig1_*.png`–`fig4_*.png`.
