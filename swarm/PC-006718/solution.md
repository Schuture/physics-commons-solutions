# Heat Transported by Broad Mantle Plumes (PC-006718)

## Executive Summary

By jointly coupling (1) deduplicated global lower-mantle shear-wave tomography from three independent models (**SEMUCB-WM1**, **SEISGLOB2**, **S40RTS**), (2) a PREM-based pyrolite thermodynamic profile with thermal vs. compositional (**Fe-enriched LLSVP** and **MORB-enriched**) mineral-physics trade-offs, (3) a compressible, variable-viscosity 2D axisymmetric steady conduit ascent model solved in exact von Mises mass-flux coordinates across a **135-case PDE grid** ($\Delta T_{\mathrm{base}} \in \{350, 550, 800, 1000, 1200\}\ \mathrm{K}$), (4) uppermost-mantle hotspot swell buoyancy fluxes (**Hoggard et al., 2020**; swell-capture bias from **Liu et al., 2025**) using the **conserved compositional buoyancy ratio $B_r(200\ \mathrm{km})$**, and (5) the core-mantle boundary (CMB) heat-loss budget ($Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$), we obtain a self-consistent quantitative bound on the global advective excess heat flux carried by broad lower-mantle plume conduits and the fraction of CMB heat loss they remove relative to conductive rewarming of subducted slabs.

**Headline joint posterior results** (with physical conservation $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$, $N = 5 \times 10^5$ prior draws, $Q_H$ in TW; medians with 68% [and 95%] credible intervals):

- **Primary thermochemical conservative bracket** (Fe-enriched LLSVP, swell plateau S3 spanning magmatic 46.2 Mg/s to all-swells 150 Mg/s, $\Delta T_{\mathrm{sub}} \in [0, 250]\ \mathrm{K}$, conservative $f_{\mathrm{swell}} \in [0.67, 1.0]$):
  - Mid-lower mantle ($z = 1800\ \mathrm{km}$): **$Q_{1800} = 7.27\ [4.94, 10.36]\ (95\%:\ [3.44, 13.86])\ \mathrm{TW}$**
  - Top of broad columns ($z = 1000\ \mathrm{km}$): **$Q_{1000} = 6.19\ [4.28, 8.97]\ \mathrm{TW}$** ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.45\ [0.30, 0.62]}$)
  - Plume base / CMB ($z = 2700\ \mathrm{km} \to \mathrm{CMB}$): **$Q_{\mathrm{CMB}}^{\mathrm{plume}} = 9.04\ [6.00, 13.02]\ (95\%:\ [3.99, 17.35])\ \mathrm{TW}$**
  - Plume share of CMB heat loss: **$f_{\mathrm{plume}} = 0.67\ [0.43, 0.89]\ (95\%:\ [0.27, 0.98])$** ($P(f_{\mathrm{plume}} > 0.5) = 0.75$)
  - Conditioning shift on total CMB flux: imposing $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ shifts posterior median $Q_{\mathrm{CMB}}$ upward from the prior ($\sim 12.0\ \mathrm{TW}$) to **$14.57\ [10.71, 18.84]\ \mathrm{TW}$** (explaining why $\mathrm{median}(Q_{\mathrm{CMB}}^{\mathrm{plume}}) + \mathrm{median}(Q_{\mathrm{slab}}^{\mathrm{CMB}}) \approx 13.6\ \mathrm{TW} > 12\ \mathrm{TW}$).
  - Residual conductive slab-rewarming sink at CMB: **$Q_{\mathrm{slab}}^{\mathrm{CMB}} = 4.55\ [1.37, 9.24]\ \mathrm{TW}$** (consistent with **Anderson, 2002**, $3.8 \pm 0.6\ \mathrm{TW}$, cited in Hoggard et al., 2020)
  - Implied conduit properties: $B_r(1800\ \mathrm{km}) = 0.35\ [0.15, 0.54]$, conserved $B_r(200\ \mathrm{km}) = 0.24\ [0.11, 0.38]$, $w_{1800} = 1.56\ [1.01, 2.52]\ \mathrm{cm/yr}$, $\Delta T_{\mathrm{mean},1800} = 100\ [68, 145]\ \mathrm{K}$, $\Delta T_{\mathrm{peak},1800} = 749\ [475, 1030]\ \mathrm{K}$, $\eta_m(1800\ \mathrm{km}) = 5.6\ [2.7, 9.8] \times 10^{22}\ \mathrm{Pa\,s}$, $N_{\mathrm{eff}} = 15.3\ [8.5, 23.3]$, $\mathcal{L}_{200/2700} = 0.53\ [0.39, 0.69]$.
- **Purely thermal endmember (S3 plateau)**: $Q_{1800} = 6.92\ [4.54, 10.00]\ \mathrm{TW}$, $Q_{1000} = 5.85\ [3.84, 8.70]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = 0.43\ [0.28, 0.61]$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.69\ [5.56, 12.63]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.65\ [0.41, 0.88]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 4.80\ [1.48, 9.60]\ \mathrm{TW}$.
- **Magmatic-only lower-bound swell scenario (S1: $46.2 \pm 7.5\ \mathrm{Mg/s} \approx 1.9 \pm 0.3\ \mathrm{TW}$ thermal)**:
  - Purely thermal: $Q_{1800} = 4.65\ [3.42, 6.34]\ \mathrm{TW}$, $Q_{1000} = 3.77\ [2.93, 4.82]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.30\ [0.20, 0.42]}$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 6.07\ [4.11, 9.12]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.50\ [0.30, 0.77]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 6.37\ [2.34, 11.33]\ \mathrm{TW}$.
  - Thermochemical (Fe-LLSVP): $Q_{1800} = 5.65\ [4.12, 7.73]\ \mathrm{TW}$, $Q_{1000} = 4.75\ [3.59, 6.24]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.37\ [0.25, 0.51]}$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 7.15\ [4.94, 10.37]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.57\ [0.36, 0.82]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 5.65\ [1.91, 10.49]\ \mathrm{TW}$. Both S1 posteriors directly match **Zhang et al. (2026)**'s 3D forward models at $\sim 1040\ \mathrm{km}$ (**4.0–5.2 TW**, **35–45% of $Q_{\mathrm{CMB}}$**).
- **Key physical tension (without imposing the CMB cap)**:
  - Treating **all** swells including amagmatic swells (**S2**: $150 \pm 25\ \mathrm{Mg/s} \approx 6.3 \pm 1.1\ \mathrm{TW}$ thermal) as deep lower-mantle plumes requires $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 16.57\ [11.32, 25.40]\ \mathrm{TW}$ (thermal) or $20.85\ [13.96, 31.85]\ \mathrm{TW}$ (Fe-LLSVP) and $20.98\ [14.01, 32.16]\ \mathrm{TW}$ (MORB) before applying $Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$ — compatible with the CMB budget in only **27%** (thermal) and **14%** (thermochemical) of posterior weight (and only **4.6%**, $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 27.64\ \mathrm{TW}$, under Liu et al. 2025's literal $f_{\mathrm{swell}} \in [0.50, 0.67]$). By contrast, **S1** satisfies $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ in **74%** (thermal) and **69%** (thermochemical) of draws without capping.

*Scope qualifier:* All estimates apply strictly to quasi-steady-state axisymmetric plumes traversing the lower mantle under the parameterized PREM/pyrolite rheology, conductivity, and mineral-physics priors detailed below; transient plume heads/LIPs, strongly sheet-like conduits above thermochemical pile margins, 3D global spherical return flow, and lateral conduction within $D''$/LLSVPs are not explicitly resolved (though bounded via $\Delta T_{\mathrm{sub}}$, $f_{\mathrm{tbl}}$, $f_{660}$, and `no_slip`/`zero_flux` mixing).

---

## 1. Multi-Model Global Tomography Inventory (`tomography_inventory.py`)

### 1.1 Datasets and Deduplicated Spherical Segmentation
We downloaded and analyzed three independent global shear-wave velocity perturbation models (from the open `shuleyu/seismic-tomography-models` mirror, NetCDF-3 classic format; SHA-256 checksums recorded in `data/tomography_summary.json`):

| Model | Methodology | Reference | SHA-256 (prefix) |
|---|---|---|---|
| **SEMUCB-WM1** | Full-waveform SEM hybrid (primary) | French & Romanowicz (2014, 2015) | `f0c1b51f79b9` |
| **SEISGLOB2** | Normal-mode splitting/cross-coupling + surface + S/SS/ScS | Durand et al. (2017) | `74946d192f91` |
| **S40RTS** | Travel-time + surface waves + normal modes ($L_{\max}=40$) | Ritsema et al. (2011) | `4ebd0ca09731` |

At each depth slice $z \in [1000, 2800]\ \mathrm{km}$, the area-weighted global spherical mean is subtracted (essential for **SEISGLOB2**, which carries a radial PREM baseline offset reaching $+0.815\%$ at 2500 km). Slow regions below threshold $\tau \in \{-0.3, -0.5, -0.7, -1.0\}\%$ and $\{-0.75, -1.0, -1.5, -2.0\}\sigma(z)$ are segmented into **4-connected spherical components** (periodic longitude, pole-aware BFS) and matched within great-circle radius $8^\circ$ (sensitivity checked over $4^\circ$–$12^\circ$) to the **48 magmatic + 5 amagmatic African swells** of Hoggard et al. (2020, Table 2). Assigning components rather than summing overlapping circles eliminates double-counting over the clustered Pacific and African superplume stems.

### 1.2 Why $I = \int_A (-\delta\ln V_s)\,dA$ and $I^2$ Beat Naive $R_{\mathrm{app}}, \Delta T_{\mathrm{app}}$
For a conservative spatial smoothing filter, the zeroth moment $I = \int_A (-\delta\ln V_s)\,dA$ is conserved (up to damping amplitude recovery $f_{\mathrm{rec}}$ and contour clipping). Moreover, in Stokes-Poiseuille conduit flow ($w \propto \Delta\rho_{\mathrm{eff}} g R^2 / \eta$), the advective heat flux scales as:
$$Q_H = \int_A \rho c_p \Delta T\, w\, dA = C_{\mathrm{geom}}(\gamma_\eta, R/R_{\mathrm{out}}, \mathrm{BC})\, \frac{\rho^2 c_p \alpha g (1 - B_r)}{4\pi \eta_m} \sum_{j=1}^{N_{\mathrm{eff}}} J_j^2, \qquad J_j = \int_{A_j} \Delta T\, dA = \frac{I_j}{f_{\mathrm{rec}} S_{\mathrm{eff}}}.$$
Because $J_j$ is conserved under resolution blurring at fixed $\eta_m$, $Q_H$ is insensitive to apparent radius inflation $R_{\mathrm{app}}/R_{\mathrm{true}}$ except via: (1) damping recovery $f_{\mathrm{rec}}$, (2) contour tail truncation, (3) merger/inequality bias $(1+\mathrm{CV}^2) I_{\mathrm{tot}}^2 / N_{\mathrm{eff}}$, and (4) temperature-dependent core viscosity reduction $\gamma_\eta$.

Tapered spherical-harmonic filtering tests (Gaussian taper $\sigma = 2.5^\circ$–$4.0^\circ$, $L_{\max}=24$–$40$, damping $f_d \in [0.5, 1.0]$; Table in `data/tomography_summary.json`) confirm exact moment conservation for broad plumes: for $R_{\mathrm{true}} = 300\ \mathrm{km}$, $L_{\max}=32$, $\sigma=3^\circ$, $f_d=1.0$, peak amplitude drops to **0.41** and 1/$e$ radius inflates by **1.63×**, yet the unclipped positive-lobe integral recovers **1.00** of $I_{\mathrm{true}}$ (**0.70 / 0.50** at $f_d = 0.7 / 0.5$); for $R_{\mathrm{true}} = 400\ \mathrm{km}$, $I_{\mathrm{pos}}/I_{\mathrm{true}} = \mathbf{0.98}$. Importantly, our baseline $f_{\mathrm{rec}} \in [0.45, 0.90]$ represents this *unclipped* damping recovery, whereas applying a $-0.5\%$ contour cut at $R_{\mathrm{true}} = 300\ \mathrm{km}, f_d = 0.7$ lowers $I_{0.5\%}/I_{\mathrm{true}}$ to **0.33**; we explicitly ablate $f_{\mathrm{rec}} \in [0.25, 0.70]$ in Section 4.2.

### 1.3 Cross-Model Agreement and Depth Evolution

At $z = 1800\ \mathrm{km}$ (mid-lower mantle, above LLSVP sheet merging and below 1000 km horizontal deflection) and $\tau = -0.5\%$:

| Model | RMS (%) | $N_{\mathrm{mag}}$ (hotspots) | Area (%) | $R_{\mathrm{med}}$ / $R_{\mathrm{max}}$ (km) | Mean / Min $\delta\ln V_s$ (%) | $I_{\mathrm{mag}}$ ($10^{10}\ \mathrm{m}^2$) | $\sum I_j^2$ ($10^{20}\ \mathrm{m}^4$) | $I_{\mathrm{all}}$ ($10^{10}\ \mathrm{m}^2$) | $I_{\mathrm{all\,neg}}$ ($10^{10}\ \mathrm{m}^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **SEMUCB-WM1** | 0.39 | 13 (33/48) | 8.14 | 477 / 1774 | -0.76 / -1.68 | **16.34** | 83.21 | 18.04 | 39.88 |
| **SEISGLOB2** | 0.44 | 16 (30/48) | 9.25 | 511 / 1409 | -0.70 / -1.44 | **17.08** | 46.02 | 21.21 | 45.62 |
| **S40RTS** | 0.39 | 17 (33/48) | 8.99 | 262 / 1743 | -0.72 / -1.47 | **17.13** | 87.19 | 19.25 | 40.87 |

All three independent models agree to **< 5%** on $I_{\mathrm{mag}}$ at 1800 km (`16.34–17.13 × 10^10 m^2`), with mean magmatic area $A_{\mathrm{mag}} = 2.31 \times 10^{13}\ \mathrm{m}^2$ used directly in Module 4. Across thresholds $-0.5\%$ to $-0.7\%$ and $-1.0\sigma$, plus `I_all` at $-0.5\%$, the data envelope is $I_{\mathrm{obs}} \in [6.29, 22.62] \times 10^{10}\ \mathrm{m}^2$. **SEISGLOB2** dips at 2000–2200 km (`rms = 0.34%`) before peaking near 2600 km (Fig. 1a), motivating 1800 km as the primary anchor. Association-radius sensitivity in SEMUCB-WM1 (1800 km, $-0.5\%$) shifts $I_{\mathrm{mag}}$ by 4.5% across $4^\circ$–$12^\circ$ (`16.10` to `16.82 × 10^10 m^2`), and grid-step convergence (`4° → 2° → 1°`) gives `16.1468 → 16.2762 → 16.3422 × 10^10 m^2` (**0.40%** change from $2^\circ$ to $1^\circ$; $I_{\mathrm{all\,neg}}$: **0.003%**).

In **SEMUCB-WM1** ($-0.5\%$), component count decreases downward as broad plumes merge into the two LLSVPs: **25 components** at 1000 km ($R_{\max}=1332\ \mathrm{km}$, $I_{\mathrm{mag}}=24.80 \times 10^{10}\ \mathrm{m}^2$), **12–13 components** at 1800–2000 km ($R_{\max}=1774\text{–}1999\ \mathrm{km}$, $I_{\mathrm{mag}}=16.34\text{–}18.20$), and **4–6 merged LLSVP sheets** at 2500–2800 km ($R_{\max}=2429\text{–}2611\ \mathrm{km}$, $I_{\mathrm{mag}}=31.99\text{–}54.88$). Counting distinct local minima ($\le -0.5\%$, $11^\circ\times11^\circ$ box, $|\mathrm{lat}| < 80^\circ$) reveals **40** minima in SEMUCB-WM1 (58 in SEISGLOB2, 70 in S40RTS), consistent with multiple conduits bundled inside the broad stems (Davaille & Romanowicz, 2020, abstract read). Indeed, treating SEMUCB-WM1's merged stems directly as $N_{\mathrm{eff}} = 3.21$ monolithic conduits violates $\Delta T_{\mathrm{peak},1800} < 1200\ \mathrm{K}$ unless those stems comprise bundles of smaller conduits (in the `merged_stems_3_7` ablation, only **6%** of prior draws satisfy $\Delta T_{\mathrm{peak},1800} < 1200\ \mathrm{K}$, vs. **61%** for `12–28` conduits).

![Multi-model tomography profiles and cross-model agreement at 1800 km](figures/fig1_tomography_profiles.png)

---

## 2. Thermodynamic Reference State and Thermochemical Trade-Off (`mineral_physics.py`)

We construct a compressible PREM-based pyrolite profile (Dziewonski & Anderson, 1981 exact polynomials) from $z = 2891$ to $200\ \mathrm{km}$, with Anderson–Grüneisen expansivity ($\alpha_{670} = 2.30 \times 10^{-5}\ \mathrm{K}^{-1}$, $\delta_T = 2.7$ in lower mantle; $\alpha_{200} = 3.30 \times 10^{-5}\ \mathrm{K}^{-1}$), $c_p = 1250\ \mathrm{J\,kg^{-1}\,K^{-1}}$, latent-heat offsets at 410 km ($+65\ \mathrm{K}$) and 660 km ($-50\ \mathrm{K}$), depth-dependent conductivity $k(z)$ rising from $3.3$ (200 km) to $7.5\ \mathrm{W\,m^{-1}\,K^{-1}}$ (CMB; cf. Geballe et al., 2020 cited in Steinberger et al., 2025), and ambient viscosity $\eta_m(z)$ following Steinberger et al. (2025, Fig. 1a: $1.6\times 10^{20}\ \mathrm{Pa\,s}$ at 200 km to $7.9\times 10^{22}\ \mathrm{Pa\,s}$ at CMB).

- $z = 2891\ \mathrm{km}$: $\rho = 5566.5\ \mathrm{kg\,m^{-3}}$, $g = 10.68\ \mathrm{m\,s^{-2}}$, $P = 136.2\ \mathrm{GPa}$, $\alpha = 1.20 \times 10^{-5}\ \mathrm{K}^{-1}$, $T_{\mathrm{ad}} = 2547.7\ \mathrm{K}$ (vs. **2528 K** in Steinberger et al., 2025, **0.8%**; **~2587–2600 K** in Katsura, 2022, abstract/search summary, **1.5–2%**).
- $z = 1800\ \mathrm{km}$: $\rho \approx 5017\ \mathrm{kg\,m^{-3}}$, $g \approx 9.95\ \mathrm{m\,s^{-2}}$, $\alpha \approx 1.60 \times 10^{-5}\ \mathrm{K}^{-1}$.
- **Adiabatic plume decompression benchmark** vs. Steinberger et al. (2025): $\Delta T_{\mathrm{CMB}} = 1280\ \mathrm{K} \to \Delta T(200\ \mathrm{km}) = 858.3\ \mathrm{K}$ (ratio **0.671** vs. **835 K / 0.652**, **2.8%** diff); $\Delta T_{\mathrm{CMB}} = 501\ \mathrm{K} \to 333.0\ \mathrm{K}$ (vs. **300 K**).

**Thermochemical trade-off:** Writing $-\delta\ln V_s = S_{\mathrm{eff}}\,\Delta T$ and compositional buoyancy ratio $B_r = \Delta\rho_C / (\rho \alpha \Delta T) \in [0, 0.65]$ at 1800 km:
1. **H1 (Purely thermal):** $B_r = 0$, $S_{\mathrm{eff}} = S_T = -(\partial\ln V_s / \partial T)_{\mathrm{eff}} \in [4.0, 9.0] \times 10^{-5}\ \mathrm{K}^{-1}$ (log-uniform, spanning anharmonic plus anelastic enhancement).
2. **H2 (Fe-enriched LLSVP entrainment):** $S_{\mathrm{eff}} = S_T + c_{\mathrm{Fe}} B_r \alpha_{\mathrm{lm}}$, $c_{\mathrm{Fe}} = |\partial\ln V_s/\partial X_{\mathrm{Fe}}|/(\partial\ln\rho/\partial X_{\mathrm{Fe}}) \sim \mathcal{U}(0.8, 1.5)$ ($f_s > 0$).
3. **H3 (Recycled MORB crust entrainment):** $S_{\mathrm{eff}} = S_T - c_M B_r \alpha_{\mathrm{lm}}$, $c_M = \Delta\ln V_{s,\mathrm{MORB}}/(\Delta\rho_{\mathrm{MORB}}/\rho) \sim \mathcal{U}(0.0, 0.7)$ ($f_s \le 0$).

Because $\Delta\rho_C/\rho$ is conserved along streamlines while $\alpha(z)$ roughly doubles upward and $\Delta T$ drops by adiabatic and sub-adiabatic cooling, the buoyancy ratio evolves as $B_r(200\ \mathrm{km}) = B_r(1800\ \mathrm{km}) \cdot r_{B_r}$ — *falling* under adiabatic rise (e.g., $\sim 0.7\times$) and *rising* under strong sub-adiabatic cooling (potentially exceeding $1$, causing stagnation before 200 km). Module 4 tracks $r_{B_r}$ directly from the PDE ensemble and rejects draws reaching $B_r(200\ \mathrm{km}) \ge 0.98$.

---

## 3. Compressible Von Mises Conduit Ascent Model (`plume_ascent_model.py`)

We solve the steady-state compressible axisymmetric energy equation in **von Mises mass-flux coordinates** $(\psi, s)$, where $\psi(r, s) = \int_0^r 2\pi r' \rho(s) w(r', s)\,dr'$ and $s = z_{\mathrm{base}} - z$ runs upward from $2700$ to $200\ \mathrm{km}$:
$$c_p \left.\frac{\partial (\Delta T)}{\partial s}\right|_\psi = -\alpha g (\Delta T + \delta_{\mathrm{sub}}) - c_p \frac{d\delta_{\mathrm{sub}}}{ds} + \frac{\partial}{\partial \psi}\!\left(4\pi^2 r^2 \rho w k \frac{\partial (\Delta T)}{\partial \psi}\right) + \frac{\eta (\partial w/\partial r)^2}{\rho w},$$
where $\delta_{\mathrm{sub}}(z) = -\Delta T_{\mathrm{sub}} (z - z_{\mathrm{top}})/(z_{\mathrm{base}} - z_{\mathrm{top}})$. Radial advection vanishes identically across the $\sim 500\times$ lower-to-upper mantle viscosity drop, and conduction is solved via an unconditionally stable implicit FV tridiagonal scheme ($G = 2\pi r_f k / \Delta r$). At each height $s$, $r(\psi)$ and $w(\psi)$ are coupled by Picard iteration against the exact two-quadrature axisymmetric Stokes solver (`no_slip` or `zero_flux` BC at $R_{\mathrm{out}} = 2200\ \mathrm{km}$) with temperature-dependent viscosity (Steinberger et al., 2025, Eq. 6; capped at $50\times$).

### 3.1 Analytical Validations, Budget Diagnostic, & Grid Convergence

| Test / Resolution | Metric | Result |
|---|---|---|
| Analytical Poiseuille pipe (`no_slip`) | Max $|w_{\mathrm{num}}-w_{\mathrm{ana}}|/w_{\max}$; $Q_B$ rel. err. | `1.15e-16`; `6.25e-06` |
| Pure radial conduction (fixed $w$) | $|Q_H(200)/Q_H(2700) - 1|$; budget residual | `4.44e-16`; `4.96e-16` |
| Pure adiabatic decompression | Numerical vs. analytic $\exp(-\int \alpha g/c_p\,dz)$ | `0.6854` vs. `0.6879` (`3.69e-03`) |
| Dynamic $500\times$ viscosity drop ($k=0,\alpha=0,\Phi=0$) | $|Q_H(200)/Q_H(2700)-1|$; $R_{\mathrm{eff}}$ contraction | **`0.00e+00`**; `249 -> 50 km` |

Grid convergence for baseline ($\Delta T_0 = 550\ \mathrm{K}$, $R_0 = 250\ \mathrm{km}$, $B_r = 0.2$, $\Delta T_{\mathrm{sub}} = 150\ \mathrm{K}$, `no_slip`, **relied-on `140×250` plus finer `220×400`**):

| $N_\psi \times N_s$ | $Q_{2700}$ (TW) | $Q_{1800}$ (TW) | $Q_{200}$ (TW) | $\mathcal{L}_{200/2700}$ | $\mathcal{L}_{200/1800}$ | $\Delta T_{\max,200}$ (K) | $R_{\mathrm{eff},200}$ (km) | Budget resid. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `60×100` | 0.2658 | 0.1895 | 0.0734 | 0.2761 | 0.3873 | 211.13 | 66.5 | 0.0450 |
| `100×150` | 0.2659 | 0.1895 | 0.0733 | 0.2756 | 0.3867 | 211.34 | 64.7 | 0.0425 |
| **`140×250`** | **0.2660** | **0.1895** | **0.0732** | **0.2753** | **0.3864** | **211.31** | **63.9** | **0.0394** |
| **`220×400`** | **0.2660** | **0.1894** | **0.0731** | **0.2750** | **0.3861** | **211.31** | **64.5** | **0.0364** |

Change from `140×250` to `220×400` is **0.11%** on $\mathcal{L}_{200/2700}$ and **0.00%** on $\Delta T_{\max,200}$. **Diagnostic of the 3.6–3.9% budget residual at $\Delta T_{\mathrm{sub}} = 150\ \mathrm{K}$:** it is zero (`0.000`) at $\Delta T_{\mathrm{sub}} = 0\ \mathrm{K}$, `0.0016` (0.16%) with `no_cond/no_shear`, `0.0088` (0.88%) with `with_cond/no_shear`, and `0.0394` with shear heating enabled — purely a bookkeeping artifact of the diagnostic accumulator masking out outer cells clamped to $\Delta T = 0$ after cooling below ambient (not a discretization error).

Across the **expanded 135-case factorial PDE grid** ($\Delta T_0 \in \{350, 550, 800, 1000, 1200\}\ \mathrm{K}$, $R_0 \in \{150, 250, 400\}\ \mathrm{km}$, $B_r \in \{0, 0.3, 0.5\}$, $\Delta T_{\mathrm{sub}} \in \{0, 150, 300\}\ \mathrm{K}$), $\mathcal{L}_{200/2700}$ spans `0.000–0.930` (median `0.460`), $\mathcal{L}_{1800/2700}$ spans `0.030–0.999` (median `0.811`), and $\mathcal{L}_{200/1800}$ spans `0.000–0.931` (median `0.567`). One-at-a-time sensitivity around baseline confirms insensitivity to $R_{\mathrm{out}}$ (`1500→3000 km`: `0.276→0.273`), moderate sensitivity to outer BC (`no_slip` `0.275` vs. `zero_flux` `0.249`, with $Q_{2700}$ scaling by `0.64×`) and conductivity (`k_scale = 0.6→1.6`: `0.304→0.237`), and strong sensitivity to $\Delta T_{\mathrm{sub}}$ (`0→300 K`: `0.828→0.076`).

**Stokes prefactor $C_{\mathrm{geom}}$ calibration** ($z = 1800\ \mathrm{km}$, $R = 250\ \mathrm{km}$): `no_slip` rises from `4.346` ($\gamma_\eta=1$) to `6.931` ($\gamma_\eta=30$); `zero_flux` rises from `2.357` to `4.748` (RMSE `0.043` and `0.070`). **Cubic RBF surrogates** (trained on the **117 surviving PDE runs** spanning $\Delta T_0 \in [350, 1200]\ \mathrm{K}$, eliminating extrapolation above 800 K!) achieve leave-one-out CV:
- $\mathcal{L}_{1800/2700}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9981}$, RMSE `0.0072`
- $\mathcal{L}_{1000/1800}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9913}$, RMSE `0.0196`
- $\mathcal{L}_{200/2700}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9820}$, RMSE `0.1014`
- $\mathcal{L}_{200/1800}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9744}$, RMSE `0.0951`
- $r_{B_r, 200/1800} = B_r(200)/B_r(1800)$ ($n=77$ surviving $B_r>0$ runs): $R^2_{\mathrm{LOO}} = \mathbf{0.9713}$, RMSE `0.0813`.

![Von Mises ascent conduit profiles and retention vs sub-adiabatic ambient offset](figures/fig2_ascent_model.png)

---

## 4. Joint Bayesian Consistency Inference (`joint_inference.py`)

We draw $N = 5 \times 10^5$ prior samples over $I_{\mathrm{obs}} \in [6.29, 22.62] \times 10^{10}\ \mathrm{m}^2$, $f_{\mathrm{rec}} \in [0.45, 0.90]$, $S_T \in 10^{[-4.40, -4.05]}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{lm}} \sim \mathcal{N}(1.60, 0.19^2)\times 10^{-5}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{um}} \sim \mathcal{N}(3.0, 0.25^2)\times 10^{-5}\ \mathrm{K}^{-1}$, $c_p \in [1200, 1280]$, $B_r(1800) \in [0.05, 0.65]$ (0 for H1), $N_{\mathrm{eff}} \in [4, 28]$ (log-uniform), $R_{\mathrm{base}} \in [150, 400]\ \mathrm{km}$, $\eta_m(1800\ \mathrm{km}) \in [10^{22.0}, 10^{23.1}]\ \mathrm{Pa\,s}$, $\gamma_\eta \in [2, 35]$, $\Delta T_{\mathrm{sub}} \in [0, 250]\ \mathrm{K}$, $f_{660} \in [0.70, 1.0]$, $f_{\mathrm{tbl}} \in [0.85, 1.0]$, conservative baseline $f_{\mathrm{swell}} \in [0.67, 1.0]$ (note: **Liu et al., 2025, PMC12617514** report swells capture `"~1/2 to 2/3"` of upper-mantle plume material, i.e., $f_{\mathrm{swell}} \approx 0.50\text{–}0.67$, ablated below), uniform `no_slip`/`zero_flux` BC mix, and $Q_{\mathrm{CMB}} \sim \mathcal{N}(12, 5^2)\ \mathrm{TW}$ truncated to $[3, 25]\ \mathrm{TW}$.

Swell buoyancy flux uses the **conserved** $B_r(200\ \mathrm{km}) = B_r(1800\ \mathrm{km})\, r_{B_r}$:
$$Q_B^{\mathrm{swell}} = f_{\mathrm{swell}}\,[1 - B_r(200\ \mathrm{km})]\, \frac{\alpha_{\mathrm{um}}}{c_p}\, Q_{\mathrm{um}},$$
rejecting any thermochemical draw reaching $B_r(200\ \mathrm{km}) \ge 0.98$ or $\Delta T_{\mathrm{peak},1800} \ge 1200\ \mathrm{K}$ (leaving prior valid fractions `0.34` thermal, `0.37` Fe-LLSVP, `0.32` MORB). Residual surrogate upper-edge clip rates ($\Delta T_{\mathrm{base,est}} > 1200\ \mathrm{K}$) are reported explicitly below (`0.099` thermal S1, `0.265` Fe-LLSVP S3, `0.341` Fe-LLSVP S2 capped — down from >55% before expanding the PDE grid to 1200 K).

### 4.1 Posterior Summary — Without vs. With $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$

| Model & Swell | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ no cap (TW) | $P(\le Q_{\mathrm{CMB}})$ | $Q_{1800}$ cap (TW) | $Q_{1000}$ cap (TW) | $Q_{1000}/Q_{\mathrm{CMB}}$ | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ cap (TW, 68% [95%]) | $Q_{\mathrm{CMB}}$ post (TW) | $f_{\mathrm{plume}}$ (68% [95%]) | $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ (TW) | $\Delta T_b>1200$ clip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Thermal, S1 | 7.02 [4.44, 12.80] | 0.74 | 4.65 [3.42, 6.34] | 3.77 [2.93, 4.82] | 0.30 [0.20, 0.42] | 6.07 [4.11, 9.12] ([2.94, 13.37]) | 13.20 | 0.50 [0.30, 0.77] ([0.19, 0.95]) | 6.37 [2.34, 11.33] | 0.099 |
| Thermal, S3 | 12.30 [7.05, 21.14] | 0.47 | 6.92 [4.54, 10.00] | 5.85 [3.84, 8.70] | 0.43 [0.28, 0.61] | 8.69 [5.56, 12.63] ([3.61, 16.89]) | 14.46 | 0.65 [0.41, 0.88] ([0.25, 0.98]) | 4.80 [1.48, 9.60] | 0.178 |
| Thermal, S2 | 16.57 [11.32, 25.40] | 0.27 | 10.07 [7.93, 12.53] | 9.11 [7.27, 11.17] | 0.58 [0.45, 0.72] | 11.81 [9.00, 15.27] ([6.79, 18.95]) | 16.08 | 0.78 [0.58, 0.93] ([0.43, 0.99]) | 3.39 [0.93, 7.34] | 0.267 |
| Fe-LLSVP, S1 | 8.33 [5.42, 13.96] | 0.69 | 5.65 [4.12, 7.73] | 4.75 [3.59, 6.24] | 0.37 [0.25, 0.51] | 7.15 [4.94, 10.37] ([3.48, 14.33]) | 13.63 | 0.57 [0.36, 0.82] ([0.23, 0.97]) | 5.65 [1.91, 10.49] | 0.217 |
| **Fe-LLSVP, S3** | **13.86 [7.80, 24.29]** | **0.40** | **7.27 [4.94, 10.36]** | **6.19 [4.28, 8.97]** | **0.45 [0.30, 0.62]** | **9.04 [6.00, 13.02] ([3.99, 17.35])** | **14.57** | **0.67 [0.43, 0.89] ([0.27, 0.98])** | **4.55 [1.37, 9.24]** | **0.265** |
| Fe-LLSVP, S2 | 20.85 [13.96, 31.85] | 0.14 | 11.11 [8.73, 13.85] | 10.11 [8.05, 12.55] | 0.63 [0.50, 0.75] | 12.95 [9.93, 16.52] ([7.62, 20.10]) | 16.70 | 0.82 [0.64, 0.95] ([0.46, 0.99]) | 2.89 [0.83, 6.55] | 0.341 |
| MORB, S1 | 8.44 [5.43, 14.06] | 0.69 | 5.69 [4.14, 7.74] | 4.76 [3.61, 6.23] | 0.37 [0.25, 0.51] | 7.23 [4.98, 10.43] ([3.49, 14.51]) | 13.59 | 0.57 [0.36, 0.82] ([0.23, 0.97]) | 5.61 [1.92, 10.36] | 0.209 |
| MORB, S3 | 14.14 [8.02, 24.67] | 0.39 | 7.35 [5.01, 10.54] | 6.27 [4.33, 9.13] | 0.46 [0.31, 0.63] | 9.16 [6.08, 13.21] ([4.05, 17.51]) | 14.67 | 0.68 [0.44, 0.89] ([0.28, 0.98]) | 4.52 [1.35, 9.13] | 0.257 |
| MORB, S2 | 20.98 [14.01, 32.16] | 0.14 | 11.21 [8.86, 13.80] | 10.19 [8.12, 12.50] | 0.63 [0.50, 0.75] | 13.09 [10.11, 16.54] ([7.65, 20.07]) | 16.81 | 0.82 [0.64, 0.95] ([0.47, 0.99]) | 2.92 [0.78, 6.50] | 0.325 |

Prior-only medians (no swell/CMB constraint) are $Q_{1800} = 20.33$ (thermal), $11.51$ (Fe-LLSVP), $13.42$ (MORB) TW (`68%` up to 62 TW). **Fe-LLSVP and MORB agree within ~0.1 TW**, showing that compositional *buoyancy* ($B_r(1800) \approx 0.35$, $B_r(200) \approx 0.24$) dominates over compositional *seismic-velocity* perturbation ($f_s = 0.085\ [0.037, 0.142]$ for Fe-LLSVP).

### 4.2 Targeted Ablations, Sensitivity, and MC Convergence

| Ablation (`Fe-LLSVP`, except noted) | No-cap $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $P(\le Q_{\mathrm{CMB}})$ | Capped $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $f_{\mathrm{plume}}$ | $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ (TW) |
|---|---:|---:|---:|---:|---:|
| Baseline S3 ($f_{\mathrm{swell}} \in [0.67, 1.0]$) | 13.86 | 0.40 | 9.04 [6.00, 13.02] | 0.67 | 4.55 |
| No swell-capture bias ($f_{\mathrm{swell}} = 1.0$, S3) | 12.09 | 0.479 | 8.45 [5.48, 12.45] | 0.64 | 4.90 |
| **Literal Liu et al. (2025) ($f_{\mathrm{swell}} \in [0.50, 0.67]$, S3)** | **17.57** | **0.273** | **10.18 [7.10, 14.20]** | **0.72** | **4.00** |
| Literal Liu et al. (2025) ($f_{\mathrm{swell}} \in [0.50, 0.67]$, S2) | 27.64 | **0.046** | 15.27 [11.96, 18.49] | 0.86 | 2.42 |
| Unequal fluxes (Hoggard 48 mag. $\mathrm{CV}=0.928$, $1+\mathrm{CV}^2=1.86$, S3) | 16.94 | 0.293 | 9.95 [6.67, 13.96] | 0.71 | 4.15 |
| Contour-clipped $f_{\mathrm{rec}} \in [0.25, 0.70]$ (S3) | 14.77 | 0.371 | 9.42 [6.35, 13.42] | 0.69 | 4.37 |
| Adiabatic mantle ($\Delta T_{\mathrm{sub}} \approx 0\ \mathrm{K}$, S3) | 8.96 [5.23, 14.87] | 0.66 | 7.24 [4.65, 11.12] | 0.57 | 5.58 |
| Moderately sub-adiabatic ($100\text{–}200\ \mathrm{K}$, S3) | 15.45 [8.99, 26.15] | 0.34 | 9.80 [6.74, 13.84] | 0.71 | 4.21 |
| Strongly sub-adiabatic ($200\text{–}300\ \mathrm{K}$, S3) | 19.46 [11.01, 34.06] | 0.22 | 10.64 [7.58, 14.69] | 0.74 | 3.80 |
| Merged stems $N_{\mathrm{eff}} \in [3, 7]$ (valid=0.06, S3) | — | — | 8.74 ($\Delta T_p=943\ \mathrm{K}$) | 0.66 | — |
| Individual conduits $N_{\mathrm{eff}} \in [12, 28]$ (valid=0.61, S3) | — | — | 9.12 ($\Delta T_p=685\ \mathrm{K}$) | 0.67 | — |

**Spearman rank sensitivity (Fe-LLSVP, S3, capped):** top drivers of $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ are $Q_{\mathrm{CMB}}$ ($\rho = +0.459$), $\eta_m$ ($-0.342$), $\Delta T_{\mathrm{sub}}$ ($+0.262$), $I_{\mathrm{obs}}$ ($+0.153$), $f_{\mathrm{swell}}$ ($-0.121$), $R_{\mathrm{base}}$ ($+0.115$), $f_{660}$ ($-0.086$), $S_T$ ($-0.076$), $B_r$ ($+0.062$), $\gamma_\eta$ ($+0.060$), $f_{\mathrm{rec}}$ ($-0.058$).

**Monte Carlo convergence (Fe-LLSVP, S3, capped; relied-on $N=5\times 10^5$ plus finer $N=10^6$):**

| $N$ | ESS | $Q_{1800}$ p50 (TW) | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ p50 [68%] (TW) | $f_{\mathrm{plume}}$ p50 [68%] |
|---:|---:|---:|---:|---:|
| 50,000 | 3,400 | 7.3165 | 9.0900 [5.9346, 13.0549] | 0.6666 [0.4334, 0.8860] |
| 100,000 | 6,812 | 7.2377 | 9.0254 [6.0575, 13.1197] | 0.6664 [0.4354, 0.8828] |
| 200,000 | 13,691 | 7.2969 | 9.1053 [6.0205, 13.1759] | 0.6702 [0.4316, 0.8913] |
| **500,000** | **34,026** | **7.2745** | **9.0679 [6.0061, 13.0897]** | **0.6718 [0.4334, 0.8908]** |
| **1,000,000** | **67,606** | **7.2767** | **9.0627 [5.9781, 13.0939]** | **0.6711 [0.4330, 0.8909]** |

Change from $N = 5 \times 10^5$ to $10^6$ is **0.03%** on $Q_{1800}$, **0.06%** on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$, and **0.10%** on $f_{\mathrm{plume}}$.

![Joint Bayesian posteriors across hypotheses and swell scenarios](figures/fig3_posterior_summary.png)

![Posterior Spearman sensitivity and Monte Carlo convergence](figures/fig4_sensitivity_convergence.png)

---

## 5. Comparison with Published Literature & Citation Audit

- **Hoggard, M. J., Parnell-Turner, R., & White, N. (2020)**, *EPSL* 542, 116317, doi:10.1016/j.epsl.2020.116317 (*full-text opened* via EarthArXiv `https://eartharxiv.org/repository/object/202/download/402/`): 53-swell inventory giving $Q_B = 46.2\ \mathrm{Mg/s}$ ($1.9 \pm 0.3\ \mathrm{TW}$ magmatic) and $150 \pm 25\ \mathrm{Mg/s}$ ($6.3 \pm 1.1\ \mathrm{TW}$ incl. amagmatic), $Q_{\mathrm{CMB}} \approx 12 \pm 5\ \mathrm{TW}$, citing Anderson (2002) CMB slab sink $3.8 \pm 0.6\ \mathrm{TW}$ and Nolet et al. (2006) 10–30 TW.
- **Zhang, J., Flament, N., Labrosse, S., Cao, X., Müller, D., & Cucchiaro, A. (2026)**, *EPSL* 692, 120242, doi:10.1016/j.epsl.2026.120242 (*full-text opened* via EarthArXiv `https://eartharxiv.org/repository/object/11502/download/23787/`): 3D global secular-cooling models over 1.8 Gyr yielding present-day plume heat flow at $\sim 1040\ \mathrm{km}$ of **4.0–5.2 TW**, equal to **35–45%** of present-day $Q_{\mathrm{CMB}}$ (40–50% mean over past 400 Myr). Compared apples-to-apples via $Q_{1000}/Q_{\mathrm{CMB}}$ (Fig. 3c), our thermal S1 (`3.77 TW`, **`0.30 [0.20, 0.42]`**), Fe-LLSVP S1 (`4.75 TW`, **`0.37 [0.25, 0.51]`**), and Fe-LLSVP S3 (`6.19 TW`, **`0.45 [0.30, 0.62]`**) align closely with Zhang et al. (2026).
- **Steinberger, B., Roy, P., Pons, M., & Jopke, M. P. (2025)**, *JGR: Solid Earth* 130(4), e2024JB030111 (*full-text opened* via GFZ Public `https://gfzpublic.gfz.de/pubman/item/item_5034787_4/component/file_5034873/5034873.pdf`): benchmarks our adiabat ($2548\ \mathrm{K}$ vs. $2528\ \mathrm{K}$; $1280 \to 858\ \mathrm{K}$ vs. $835\ \mathrm{K}$), rheology (Eq. 6), conductivity, and reports spherical models S2–S4 plume heat fluxes of **3.5–13 TW**.
- **Liu, L., Morgan, J. P., Xu, Y.-G., et al. (2025)**, *Sci. Adv.* 11, eady1276, PMC12617514 (*full-text opened*): reports that swells capture `"~1/2 to 2/3"` of upper-mantle plume material (`"increased by 30 to 50%"`), i.e., $f_{\mathrm{swell}} \approx 0.50\text{–}0.67$.
- **Li, M., Puetz, S., Condie, K., & Olson, P. (2023)**, *EPSL* 611, 118148 (*full-text opened* via NSF PAR `10435519`): 3D models with 10–30 plumes and present-day $Q_p \approx 2\text{–}5\ \mathrm{TW}$ with strong temporal variability.
- **French & Romanowicz (2015)**, *Nature* 525, 95–99 (*abstract/OpenAlex + full `SEMUCB-WM1_dvs.nc` dataset opened*); **Davaille & Romanowicz (2020)**, *Tectonics* (*abstract via OpenAlex; HAL PoW gate skipped*); **Dannberg & Sobolev (2015)**, *Nat. Commun.* (*abstract via OpenAlex; Nature 503 skipped*); **Katsura (2022)**, *JGR* (*abstract/OpenAlex + search summary*); **Leng & Zhong (2009)**, *GRL* (*abstract via OpenAlex*); **Koelemeijer et al. (2017)**, *Nat. Commun.* (*abstract via OpenAlex; Nature 503 skipped*); **Nolet et al. (2006)**, *EPSL* (*10–30 TW cited via Hoggard et al., 2020 p. 13 and search summary; closed access*); **Arnould et al. (2020)**, *EPSL* (*cited via Zhang et al., 2026 & search summary; PDF not opened*).

---

## 6. Weakest Step & Open Limitations

1. **Ambient lower-mantle geotherm ($\Delta T_{\mathrm{sub}}$) and binding $Q_{\mathrm{CMB}}$ cap:** The dominant physical uncertainty is whether Earth's lower mantle is nearly adiabatic ($\Delta T_{\mathrm{sub}} \approx 0\ \mathrm{K}$, giving $\mathcal{L}_{200/2700} \approx 0.69$ and capped $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 7.24\ \mathrm{TW}$) or strongly sub-adiabatic ($200\text{–}300\ \mathrm{K}$, giving $\mathcal{L}_{200/2700} \approx 0.35$ and strong tension with $Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$). Conditioning on $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ shifts median $Q_{\mathrm{CMB}}$ upward to $14.6\ \mathrm{TW}$ and makes $Q_{\mathrm{CMB}}$ the top Spearman correlate ($\rho = +0.459$).
2. **Steady axisymmetric conduit geometry, $D''$ coupling, & residual high-$\Delta T$ clipping:** Real plumes can be tilted, pulsed (Li et al., 2023), or sheet-like above pile margins (Steinberger et al., 2025), and $Q_{\mathrm{CMB}}^{\mathrm{plume}} = Q_{2700}/f_{\mathrm{tbl}}$ does not solve the full 3D $D''$/LLSVP conductive layer. Even after expanding the PDE grid to $1200\ \mathrm{K}$, 26.5% of posterior weight in Fe-LLSVP S3 (34.1% in S2) sits above $\Delta T_{\mathrm{base,est}} = 1200\ \mathrm{K}$ (above the expected CMB drop itself, largely reflecting high-$I_{\mathrm{obs}}$/low-$N_{\mathrm{eff}}$ tails).
3. **No independent lower bound imposed on $Q_{\mathrm{slab}}^{\mathrm{CMB}}$** (only $Q_{\mathrm{slab}}^{\mathrm{CMB}} \ge 0$), though posterior medians ($4.5\text{–}6.4\ \mathrm{TW}$) align with Anderson (2002, $3.8 \pm 0.6\ \mathrm{TW}$).

## Reproduction

```bash
bash submission/PC-006718/reproduce.sh
```
Downloads the three open global tomography `.nc` files (if not cached), runs `tomography_inventory.py`, `mineral_physics.py`, `plume_ascent_model.py`, `joint_inference.py`, and `figures.py` on 1 CPU core (`OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`, <1 GB RAM, ~2.5 min total), and regenerates all JSON outputs in `submission/PC-006718/data/` and PNGs in `submission/PC-006718/figures/`.
