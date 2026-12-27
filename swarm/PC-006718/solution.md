# Heat Transported by Broad Mantle Plumes (PC-006718)

## Executive Summary

We construct a model-conditional joint Bayesian inference of the global advective excess heat flux carried by quasi-steady axisymmetric broad lower-mantle plume conduits and the fraction of core-mantle boundary (CMB) heat loss they remove relative to conductive rewarming of subducted slabs. The framework couples: (1) uppermost-mantle hotspot swell buoyancy fluxes (**Hoggard et al., 2020**; swell-capture efficiency from **Liu et al., 2025**) evaluated with the conserved compositional buoyancy ratio $B_r(200\ \mathrm{km})$, (2) the CMB heat-loss budget ($Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$ with $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$), (3) a compressible, variable-viscosity 2D axisymmetric steady conduit ascent model solved in exact von Mises mass-flux coordinates across an expanded **252-case PDE grid** ($\Delta T_{\mathrm{base}} \in [250, 1400]\ \mathrm{K}$, $B_r \in [0, 0.65]$), (4) a PREM-based pyrolite thermodynamic and thermochemical mineral-physics model (**purely thermal**, **Fe-enriched LLSVP**, and **MORB-enriched**), and (5) deduplicated global lower-mantle shear-wave tomography integrals $I = \int (-\delta\ln V_s)\,dA$ from three independent models (**SEMUCB-WM1**, **SEISGLOB2**, **S40RTS**), enforcing a consistent physical basal excess-temperature cap $\Delta T_{\mathrm{base}}(2700\ \mathrm{km}) \le 1280\ \mathrm{K}$ (zero draws above the quoted $1280\ \mathrm{K}$ CMB temperature drop and zero upper-edge surrogate clipping).

**What drives the headline numbers:** Explicit information-content ablations (Section 4.2) show that the headline plume heat flux and CMB share **rest primarily on the swell buoyancy flux, the $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ conservation cap, and the ascent/rheology/mineral-physics priors**, rather than being a tight bound obtained from tomography alone. Dropping tomography completely (pure swell + ascent PDE + $Q_{\mathrm{CMB}}$ cap with log-uniform $Q_{1800}$) already gives $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.11\ [5.04, 12.40]\ \mathrm{TW}$ and $f_{\mathrm{plume}} = 0.62\ [0.38, 0.87]$, and scaling the tomographic integral $I_{\mathrm{obs}}$ by $0.5\times$ or $2.0\times$ moves median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ only from $9.01\ \mathrm{TW}$ to $8.26$ or $9.92\ \mathrm{TW}$ ($f_{\mathrm{plume}}$ from $0.67$ to $0.63$ or $0.71$). Conversely, dropping the swell likelihood (tomography + priors + $Q_{\mathrm{CMB}}$ cap only) lowers median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ to $5.89\ [2.75, 10.70]\ \mathrm{TW}$ and $f_{\mathrm{plume}}$ to $0.48\ [0.22, 0.80]$. Global tomography serves as a cross-model integral consistency check and strongly constrains the internal ambient-viscosity vs. ascent-speed trade-off ($\eta_m(1800\ \mathrm{km})$ doubles from $3.5$ to $7.4 \times 10^{22}\ \mathrm{Pa\,s}$ and $w_{1800}$ drops from $2.17$ to $1.19\ \mathrm{cm/yr}$ across $0.5\times \to 2.0\times\ I_{\mathrm{obs}}$). Moreover, 2D spherical forward-filtered conduit tests and empirical stacked 1800 km radial plume profiles (Section 4.2) directly validate our conduit radii ($R_{\mathrm{true}} = 290\ \mathrm{km}$ best-fit to the 20-plume SEMUCB-WM1 $\ell \ge 6$ radial stack, $\mathrm{RMSE} = 0.009$, matching posterior median $R_{1800} = 289\ \mathrm{km}$) and match conduit-scale ($\ell \ge 6$) areas, component counts, median widths, and amplitudes, while accounting for only roughly one-third of the full $-0.5\%$ slow area and half of $R_{\max}$ unless superposed on the real planetary $\ell \le 5$ background ($51\text{–}60\%$ of 1800 km tomographic variance); full 3D waveform-resolution width/halo separation therefore remains open. An independent bottom-up generative Bayesian model sampling $\Delta T_{\mathrm{base}} \sim \mathcal{U}(350, 1280)\ \mathrm{K}$ directly with explicit tomographic and swell likelihoods (Section 4.3) reproduces the primary medians within $0.08\ \mathrm{TW}$ ($9.09\ [6.03, 13.11]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.670$).

**Headline joint posterior results** (consistent physical limit $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$, $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$, $N = 5 \times 10^5$ prior draws, $Q_H$ in TW; medians with 68% [and 95%] credible intervals):

- **Primary thermochemical conservative bracket** (Fe-enriched LLSVP, swell plateau S3 spanning magmatic 46.2 Mg/s to all-swells 150 Mg/s, $\Delta T_{\mathrm{sub}} \in [0, 250]\ \mathrm{K}$, conservative $f_{\mathrm{swell}} \in [0.67, 1.0]$):
  - Mid-lower mantle ($z = 1800\ \mathrm{km}$): **$Q_{1800} = 7.19\ [4.89, 10.24]\ (95\%:\ [3.43, 13.72])\ \mathrm{TW}$**
  - Top of broad columns ($z = 1000\ \mathrm{km}$): **$Q_{1000} = 6.09\ [4.22, 8.79]\ \mathrm{TW}$** ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.45\ [0.30, 0.61]}$)
  - Plume base / CMB ($z = 2700\ \mathrm{km} \to \mathrm{CMB}$): **$Q_{\mathrm{CMB}}^{\mathrm{plume}} = 9.01\ [5.97, 13.01]\ (95\%:\ [3.97, 17.38])\ \mathrm{TW}$**
  - Plume share of CMB heat loss: **$f_{\mathrm{plume}} = 0.67\ [0.43, 0.89]\ (95\%:\ [0.27, 0.98])$** ($P(f_{\mathrm{plume}} > 0.5) = 0.75$)
  - Conditioning shift on total CMB flux: imposing $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ shifts posterior median $Q_{\mathrm{CMB}}$ upward from the prior ($\sim 12.0\ \mathrm{TW}$) to **$14.57\ [10.69, 18.83]\ \mathrm{TW}$** (explaining why $\mathrm{median}(Q_{\mathrm{CMB}}^{\mathrm{plume}}) + \mathrm{median}(Q_{\mathrm{slab}}^{\mathrm{CMB}}) \approx 13.6\ \mathrm{TW} > 12\ \mathrm{TW}$).
  - Residual conductive slab-rewarming sink at CMB: **$Q_{\mathrm{slab}}^{\mathrm{CMB}} = 4.57\ [1.38, 9.26]\ \mathrm{TW}$** (consistent with **Anderson, 2002**, $3.8 \pm 0.6\ \mathrm{TW}$, cited in Hoggard et al., 2020).
  - Implied conduit properties: $B_r(1800\ \mathrm{km}) = 0.34\ [0.15, 0.53]$, conserved $B_r(200\ \mathrm{km}) = 0.24\ [0.11, 0.38]$, $w_{1800} = 1.55\ [1.00, 2.51]\ \mathrm{cm/yr}$, $\Delta T_{\mathrm{mean},1800} = 99\ [67, 145]\ \mathrm{K}$, $\Delta T_{\mathrm{peak},1800} = 676\ [448, 891]\ \mathrm{K}$, $\Delta T_{\mathrm{base}}(2700\ \mathrm{km}) = 867\ [575, 1142]\ \mathrm{K}$ (`0.0%` $> 1280\ \mathrm{K}$, `0.0%` upper-grid clip), $\eta_m(1800\ \mathrm{km}) = 5.4\ [2.5, 9.5] \times 10^{22}\ \mathrm{Pa\,s}$, $N_{\mathrm{eff}} = 16.0\ [9.1, 23.6]$, $R_{\mathrm{base}} = 321\ [254, 375]\ \mathrm{km}$, unfiltered $1/e$ cross-section ratio $A_{1/e}/A_{\mathrm{mag}}(-0.5\%) = 15.7\%\ [9.6\%, 25.5\%]$, $\mathcal{L}_{200/2700} = 0.52\ [0.38, 0.68]$.
- **Purely thermal endmember (S3 plateau)**: $Q_{1800} = 6.83\ [4.52, 9.89]\ \mathrm{TW}$, $Q_{1000} = 5.74\ [3.80, 8.54]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = 0.42\ [0.27, 0.60]$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.64\ [5.55, 12.59]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.65\ [0.41, 0.88]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 4.79\ [1.47, 9.61]\ \mathrm{TW}$.
- **Magmatic-only lower-bound swell scenario (S1: $46.2 \pm 7.5\ \mathrm{Mg/s} \approx 1.9 \pm 0.3\ \mathrm{TW}$ thermal)**:
  - Purely thermal: $Q_{1800} = 4.71\ [3.44, 6.43]\ \mathrm{TW}$, $Q_{1000} = 3.79\ [2.95, 4.83]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.30\ [0.20, 0.42]}$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 6.18\ [4.16, 9.30]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.51\ [0.30, 0.78]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 6.28\ [2.28, 11.26]\ \mathrm{TW}$.
  - Thermochemical (Fe-LLSVP): $Q_{1800} = 5.69\ [4.12, 7.81]\ \mathrm{TW}$, $Q_{1000} = 4.74\ [3.58, 6.24]\ \mathrm{TW}$ ($Q_{1000}/Q_{\mathrm{CMB}} = \mathbf{0.37\ [0.25, 0.51]}$), $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 7.24\ [4.96, 10.58]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.57\ [0.36, 0.83]$, $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 5.57\ [1.87, 10.42]\ \mathrm{TW}$. Both S1 posteriors align closely with **Zhang et al. (2026)**'s 3D forward models at $\sim 1040\ \mathrm{km}$ (**4.0–5.2 TW**, **35–45% of $Q_{\mathrm{CMB}}$**).
- **Key physical tension (without imposing the CMB cap)**:
  - Treating **all** swells including amagmatic swells (**S2**: $150 \pm 25\ \mathrm{Mg/s} \approx 6.3 \pm 1.1\ \mathrm{TW}$ thermal) as deep lower-mantle plumes requires $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 16.95\ [11.45, 26.38]\ \mathrm{TW}$ (thermal) or $21.35\ [14.08, 33.16]\ \mathrm{TW}$ (Fe-LLSVP) and $21.40\ [14.15, 33.29]\ \mathrm{TW}$ (MORB) before applying $Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$ — compatible with the CMB budget in only **25%** (thermal) and **14%** (thermochemical) of posterior weight (and only **4.2%**, $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 28.45\ \mathrm{TW}$, under Liu et al. 2025's literal $f_{\mathrm{swell}} \in [0.50, 0.67]$). By contrast, **S1** satisfies $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ in **73%** (thermal) and **67%** (thermochemical) of draws without capping.

*Scope qualifier:* All estimates apply strictly to quasi-steady-state axisymmetric plumes traversing the lower mantle under the parameterized PREM/pyrolite rheology, conductivity, and mineral-physics priors detailed below; transient plume heads/LIPs, strongly sheet-like conduits above thermochemical pile margins, 3D global spherical return flow, lateral conduction within $D''$/LLSVPs, and full 3D tomographic width/halo separation are not explicitly resolved (though bounded via $\Delta T_{\mathrm{sub}}$, $f_{\mathrm{tbl}}$, $f_{660}$, `no_slip`/`zero_flux` mixing, and the Section 4.2 audits).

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

Tapered 1D spherical-harmonic filtering tests (Gaussian taper $\sigma = 2.5^\circ$–$4.0^\circ$, $L_{\max}=24$–$40$, damping $f_d \in [0.5, 1.0]$; `data/tomography_summary.json`) confirm exact moment conservation for broad plumes: for $R_{\mathrm{true}} = 300\ \mathrm{km}$, $L_{\max}=32$, $\sigma=3^\circ$, $f_d=1.0$, peak amplitude drops to **0.41** and $1/e$ radius inflates by **1.63×**, yet the unclipped positive-lobe integral recovers **1.00** of $I_{\mathrm{true}}$ (**0.70 / 0.50** at $f_d = 0.7 / 0.5$); for $R_{\mathrm{true}} = 400\ \mathrm{km}$, $I_{\mathrm{pos}}/I_{\mathrm{true}} = \mathbf{0.98}$. Importantly, our baseline $f_{\mathrm{rec}} \in [0.45, 0.90]$ represents this *unclipped* damping recovery, whereas applying a $-0.5\%$ contour cut lowers $I_{0.5\%}/I_{\mathrm{true}}$ to **0.28–0.38** in full-sphere 2D tests (Section 4.2); we explicitly ablate both `f_rec in [0.25, 0.70]` and a contour-calibrated broader-conduit endmember (`f_rec in [0.25, 0.50]`, $R_{\mathrm{base}} \in [250, 400]\ \mathrm{km}$, $N_{\mathrm{eff}} \in [18, 35]$).

### 1.3 Cross-Model Agreement and Depth Evolution

At $z = 1800\ \mathrm{km}$ (mid-lower mantle, above LLSVP sheet merging and below 1000 km horizontal deflection) and $\tau = -0.5\%$:

| Model | RMS (%) | $N_{\mathrm{mag}}$ (hotspots) | Area (%) | $R_{\mathrm{med}}$ / $R_{\mathrm{max}}$ (km) | Mean / Min $\delta\ln V_s$ (%) | $I_{\mathrm{mag}}$ ($10^{10}\ \mathrm{m}^2$) | $\sum I_j^2$ ($10^{20}\ \mathrm{m}^4$) | $I_{\mathrm{all}}$ ($10^{10}\ \mathrm{m}^2$) | $I_{\mathrm{all\,neg}}$ ($10^{10}\ \mathrm{m}^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **SEMUCB-WM1** | 0.39 | 13 (33/48) | 8.14 | 477 / 1774 | -0.76 / -1.68 | **16.34** | 83.21 | 18.04 | 39.88 |
| **SEISGLOB2** | 0.44 | 16 (30/48) | 9.25 | 511 / 1409 | -0.70 / -1.44 | **17.08** | 46.02 | 21.21 | 45.62 |
| **S40RTS** | 0.39 | 17 (33/48) | 8.99 | 262 / 1743 | -0.72 / -1.47 | **17.13** | 87.19 | 19.25 | 40.87 |

All three independent models agree to **< 5%** on $I_{\mathrm{mag}}$ at 1800 km (`16.34–17.13 × 10^10 m^2`), with mean magmatic area $A_{\mathrm{mag}} = 2.31 \times 10^{13}\ \mathrm{m}^2$ ($8.79\%$ of the 1800 km spherical shell) used in Module 4. Across thresholds $-0.5\%$ to $-0.7\%$ and $-1.0\sigma$, plus `I_all` at $-0.5\%$, the data envelope is $I_{\mathrm{obs}} \in [6.29, 22.62] \times 10^{10}\ \mathrm{m}^2$. Association-radius sensitivity in SEMUCB-WM1 (1800 km, $-0.5\%$) shifts $I_{\mathrm{mag}}$ by 4.5% across $4^\circ$–$12^\circ$ (`16.10` to `16.82 × 10^10 m^2`), and grid-step convergence (`4° → 2° → 1°`) gives `16.1468 → 16.2762 → 16.3422 × 10^10 m^2` (**0.40%** change from $2^\circ$ to $1^\circ$; $I_{\mathrm{all\,neg}}$: **0.003%**).

### 1.4 Spherical Harmonic Power Spectrum and $\ell \le 5$ vs. $\ell \ge 6$ Decomposition at 1800 km
To calibrate our forward tomographic filtering tests (Section 4.2) directly to the imaged fields, we compute the spherical harmonic degree power spectrum ($\ell = 0\text{–}40$) of each model at $z = 1800\ \mathrm{km}$ and separate planetary-scale structures ($\ell = 1\text{–}5$, half-wavelength $\gtrsim 2400\ \mathrm{km}$) from conduit-scale heterogeneity ($\ell \ge 6$):

| Model (1800 km) | Var. $\ell \le 5$ | Cum. var. $\ell \le 24$ / $\le 32$ | $\ell = 1\text{–}5$ ($-0.5\%$): $n$, Area, $R_{\max}$, $I_{\mathrm{mag}}$ | $\ell \ge 6$ ($-0.5\%$): $n$, Area, $R_{\mathrm{med}}$ / $R_{\max}$, $\min$, $I_{\mathrm{mag}}$ |
|---|---:|---:|---|---|
| **SEMUCB-WM1** | **50.9%** | **95.1% / 99.3%** | $n=1$, `4.07%`, `1845 km`, `7.21e10 m^2` | $n=17$, `1.71%`, `273 / 476 km`, `-1.08%`, `2.84e10 m^2` |
| **SEISGLOB2** | **60.3%** | **89.3% / 94.8%** | $n=3$, `7.91%`, `1844 km`, `11.88e10 m^2` | $n=10$, `1.58%`, `280 / 696 km`, `-1.24%`, `2.87e10 m^2` |
| **S40RTS** | **50.8%** | **87.0% / 94.4%** | $n=2$, `5.14%`, `1691 km`, `8.00e10 m^2` | $n=16$, `1.20%`, `242 / 339 km`, `-1.04%`, `1.92e10 m^2` |

Two structural facts follow immediately: (1) **SEMUCB-WM1** has **95.1%** of its 1800 km variance below $\ell = 24$ and **99.3%** below $\ell = 32$ (Fig. 1c), motivating $L_{\max} = 24\text{–}32$ ($\sigma = 3.0^\circ\text{–}3.5^\circ$) as realistic isotropic filter proxies; and (2) **51%–60%** of total variance in all three models sits at planetary degrees $\ell = 1\text{–}5$, where the two giant merged African ($R_{\mathrm{eq}} = 1774\ \mathrm{km}$, $9.89\times 10^6\ \mathrm{km}^2$) and South-Pacific ($R_{\mathrm{eq}} = 1180\ \mathrm{km}$, $4.37\times 10^6\ \mathrm{km}^2$) lobes alone account for **67%** of SEMUCB-WM1's $-0.5\%$ magmatic slow area. Counting distinct local minima ($\le -0.5\%$, $11^\circ\times11^\circ$ box, $|\mathrm{lat}| < 80^\circ$) reveals **40** minima in SEMUCB-WM1 (58 in SEISGLOB2, 70 in S40RTS), consistent with multiple conduits bundled inside broad stems (Davaille & Romanowicz, 2020, abstract read). Indeed, treating SEMUCB-WM1's merged stems directly as $N_{\mathrm{eff}} \in [3, 7]$ monolithic conduits satisfies $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$ in only **3%** of prior draws (vs. **51%** for $N_{\mathrm{eff}} \in [12, 28]$).

![Multi-model tomography profiles, cross-model agreement, and 1800 km spherical harmonic spectrum](figures/fig1_tomography_profiles.png)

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

### 3.1 Analytical Validations, Budget Diagnostic, & Expanded 252-Case PDE Grid

| Test / Resolution | Metric | Result |
|---|---|---|
| Analytical Poiseuille pipe (`no_slip`) | Max $|w_{\mathrm{num}}-w_{\mathrm{ana}}|/w_{\max}$; $Q_B$ rel. err. | `1.15e-16`; `6.25e-06` |
| Pure radial conduction (fixed $w$) | $|Q_H(200)/Q_H(2700) - 1|$; budget residual | `4.44e-16`; `4.96e-16` |
| Pure adiabatic decompression | Numerical vs. analytic $\exp(-\int \alpha g/c_p\,dz)$ | `0.6854` vs. `0.6879` (`3.69e-03`) |
| Dynamic $500\times$ viscosity drop ($k=0,\alpha=0,\Phi=0$) | $|Q_H(200)/Q_H(2700)-1|$; $R_{\mathrm{eff}}$ contraction | **`0.00e+00`**; `249 -> 50 km` |

Grid convergence for baseline ($\Delta T_0 = 550\ \mathrm{K}$, $R_0 = 250\ \mathrm{km}$, $B_r = 0.2$, $\Delta T_{\mathrm{sub}} = 150\ \mathrm{K}$, `no_slip`, relied-on `140×250` plus finer `220×400`):

| $N_\psi \times N_s$ | $Q_{2700}$ (TW) | $Q_{1800}$ (TW) | $Q_{200}$ (TW) | $\mathcal{L}_{200/2700}$ | $\mathcal{L}_{200/1800}$ | $\Delta T_{\max,200}$ (K) | $R_{\mathrm{eff},200}$ (km) | Budget resid. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `60×100` | 0.2658 | 0.1895 | 0.0734 | 0.2761 | 0.3873 | 211.13 | 66.5 | 0.0450 |
| `100×150` | 0.2659 | 0.1895 | 0.0733 | 0.2756 | 0.3867 | 211.34 | 64.7 | 0.0425 |
| **`140×250`** | **0.2660** | **0.1895** | **0.0732** | **0.2753** | **0.3864** | **211.31** | **63.9** | **0.0394** |
| **`220×400`** | **0.2660** | **0.1894** | **0.0731** | **0.2750** | **0.3861** | **211.31** | **64.5** | **0.0364** |

Change from `140×250` to `220×400` is **0.11%** on $\mathcal{L}_{200/2700}$ and **0.00%** on $\Delta T_{\max,200}$. The 3.6–3.9% budget residual at $\Delta T_{\mathrm{sub}} = 150\ \mathrm{K}$ is zero (`0.000`) at $\Delta T_{\mathrm{sub}} = 0\ \mathrm{K}$ and is purely a diagnostic bookkeeping effect of masking outer cells clamped to $\Delta T = 0$ after cooling below ambient (`0.0016` with `no_cond/no_shear`, `0.0088` with `with_cond/no_shear`).

To eliminate **all** upper-edge surrogate clipping in both $\Delta T_{\mathrm{base}}$ and $B_r$, we expanded the factorial PDE grid from 135 cases to **252 cases**: $\Delta T_0 \in \{250, 400, 550, 800, 1000, 1280, 1400\}\ \mathrm{K}$, $R_0 \in \{150, 250, 400\}\ \mathrm{km}$, $B_r \in \{0, 0.25, 0.45, 0.65\}$, $\Delta T_{\mathrm{sub}} \in \{0, 150, 300\}\ \mathrm{K}$. Across all 252 runs, $\mathcal{L}_{200/2700}$ spans `0.000–0.938` (median `0.491`), $\mathcal{L}_{1800/2700}$ spans `0.000–1.000` (median `0.825`), and $\mathcal{L}_{200/1800}$ spans `0.000–0.938` (median `0.593`). One-at-a-time sensitivity around baseline confirms insensitivity to $R_{\mathrm{out}}$ (`1500→3000 km`: `0.276→0.273`), moderate sensitivity to outer BC (`no_slip` `0.275` vs. `zero_flux` `0.245`, with $Q_{2700}$ scaling by `0.64×`; across a 27-case sub-grid at $\Delta T_{\mathrm{sub}} = 150\ \mathrm{K}$, `zero_flux` lowers $\mathcal{L}_{200/1800}$ by median $6.3\%$, well within the $\pm 12\%$ ascent surrogate uncertainty) and conductivity (`k_scale = 0.6→1.6`: `0.304→0.237`), and strong sensitivity to $\Delta T_{\mathrm{sub}}$ (`0→300 K`: `0.828→0.076`).

**Stokes prefactor $C_{\mathrm{geom}}$ calibration** ($z = 1800\ \mathrm{km}$, $R = 250\ \mathrm{km}$): `no_slip` rises from `4.346` ($\gamma_\eta=1$) to `6.931` ($\gamma_\eta=30$); `zero_flux` rises from `2.357` to `4.748` (RMSE `0.043` and `0.070`). **Cubic RBF surrogates** trained on the **206 surviving PDE runs** (and **152 surviving $B_r > 0$ runs**) achieve improved leave-one-out CV:
- $\mathcal{L}_{1800/2700}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9988}$, RMSE `0.0055`
- $\mathcal{L}_{1000/1800}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9934}$, RMSE `0.0165`
- $\mathcal{L}_{200/2700}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9856}$, RMSE `0.0875`
- $\mathcal{L}_{200/1800}$: $R^2_{\mathrm{LOO}} = \mathbf{0.9791}$, RMSE `0.0827`
- $r_{B_r, 200/1800} = B_r(200)/B_r(1800)$ ($n=152$): $R^2_{\mathrm{LOO}} = \mathbf{0.9729}$, RMSE `0.0737`
- $r_{\Delta T, 1800/2700} = \Delta T_{\max,1800}/\Delta T_{\max,2700}$ ($n=206$): $R^2_{\mathrm{LOO}} = \mathbf{0.9982}$, RMSE `0.0113`
- $r_{R, 1800/2700} = R_{\mathrm{eff},1800}/R_{\mathrm{eff},2700}$ ($n=206$): $R^2_{\mathrm{LOO}} = \mathbf{0.9677}$, RMSE `0.0258`.

![Von Mises ascent conduit profiles and retention vs sub-adiabatic ambient offset](figures/fig2_ascent_model.png)

---

## 4. Joint Bayesian Consistency Inference (`joint_inference.py`)

We draw $N = 5 \times 10^5$ prior samples over $I_{\mathrm{obs}} \in [6.29, 22.62] \times 10^{10}\ \mathrm{m}^2$, $f_{\mathrm{rec}} \in [0.45, 0.90]$, $S_T \in 10^{[-4.40, -4.05]}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{lm}} \sim \mathcal{N}(1.60, 0.19^2)\times 10^{-5}\ \mathrm{K}^{-1}$, $\alpha_{\mathrm{um}} \sim \mathcal{N}(3.0, 0.25^2)\times 10^{-5}\ \mathrm{K}^{-1}$, $c_p \in [1200, 1280]$, $B_r(1800) \in [0.05, 0.65]$ (0 for H1), $N_{\mathrm{eff}} \in [4, 28]$ (log-uniform), $R_{\mathrm{base}} \in [150, 400]\ \mathrm{km}$, $\eta_m(1800\ \mathrm{km}) \in [10^{22.0}, 10^{23.1}]\ \mathrm{Pa\,s}$, $\gamma_\eta \in [2, 35]$, $\Delta T_{\mathrm{sub}} \in [0, 250]\ \mathrm{K}$, $f_{660} \in [0.70, 1.0]$, $f_{\mathrm{tbl}} \in [0.85, 1.0]$, conservative baseline $f_{\mathrm{swell}} \in [0.67, 1.0]$ (note: **Liu et al., 2025, PMC12617514** report swells capture `"~1/2 to 2/3"` of upper-mantle plume material, i.e., $f_{\mathrm{swell}} \approx 0.50\text{–}0.67$, ablated below), uniform `no_slip`/`zero_flux` BC mix, and $Q_{\mathrm{CMB}} \sim \mathcal{N}(12, 5^2)\ \mathrm{TW}$ truncated to $[3, 25]\ \mathrm{TW}$.

Swell buoyancy flux uses the conserved $B_r(200\ \mathrm{km}) = B_r(1800\ \mathrm{km})\, r_{B_r}$:
$$Q_B^{\mathrm{swell}} = f_{\mathrm{swell}}\,[1 - B_r(200\ \mathrm{km})]\, \frac{\alpha_{\mathrm{um}}}{c_p}\, Q_{\mathrm{um}}.$$
We apply the physical basal excess-temperature limit **consistently at the plume base ($z = 2700\ \mathrm{km}$)**: every draw with $\Delta T_{\mathrm{base}} = \Delta T_{\mathrm{peak},1800}/0.78 > 1280\ \mathrm{K}$ (exceeding the quoted CMB temperature drop $\Delta T_{\mathrm{CMB}} = 1280\ \mathrm{K}$ from Steinberger et al., 2025; equivalently $\Delta T_{\mathrm{peak},1800} > 998.4\ \mathrm{K}$), $\Delta T_{\mathrm{base}} < 100\ \mathrm{K}$, or $B_r(200\ \mathrm{km}) \ge 0.98$ is rejected (leaving prior valid fractions `0.27` thermal, `0.29` Fe-LLSVP, `0.25` MORB). Coupled with the expanded 252-case PDE grid ($\Delta T_{\mathrm{base}} \in [250, 1400]\ \mathrm{K}$, $B_r \in [0, 0.65]$), this eliminates **100%** of draws above $1280\ \mathrm{K}$, **100%** of upper-edge $\Delta T_{\mathrm{base}}$ surrogate clipping, and **100%** of $B_r$ surrogate clipping (leaving only `0.1%–1.5%` lower-edge $\Delta T_{\mathrm{base}} < 250\ \mathrm{K}$ clipping).

### 4.1 Posterior Summary — Without vs. With $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ ($\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$)

| Model & Swell | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ no cap (TW) | $P(\le Q_{\mathrm{CMB}})$ | $Q_{1800}$ cap (TW) | $Q_{1000}$ cap (TW) | $Q_{1000}/Q_{\mathrm{CMB}}$ | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ cap (TW, 68% [95%]) | $Q_{\mathrm{CMB}}$ post (TW) | $f_{\mathrm{plume}}$ (68% [95%]) | $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ (TW) | $\Delta T_b>1280$ / upper clip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Thermal, S1 | 7.19 [4.53, 12.91] | 0.73 | 4.71 [3.44, 6.43] | 3.79 [2.95, 4.83] | 0.30 [0.20, 0.42] | 6.18 [4.16, 9.30] ([2.97, 13.52]) | 13.23 | 0.51 [0.30, 0.78] ([0.19, 0.96]) | 6.28 [2.28, 11.26] | 0.000 / 0.000 |
| Thermal, S3 | 12.39 [7.05, 21.60] | 0.47 | 6.83 [4.52, 9.89] | 5.74 [3.80, 8.54] | 0.42 [0.27, 0.60] | 8.64 [5.55, 12.59] ([3.60, 16.87]) | 14.42 | 0.65 [0.41, 0.88] ([0.24, 0.98]) | 4.79 [1.47, 9.61] | 0.000 / 0.000 |
| Thermal, S2 | 16.95 [11.45, 26.38] | 0.25 | 10.03 [7.91, 12.48] | 9.05 [7.22, 11.11] | 0.58 [0.45, 0.72] | 11.79 [8.96, 15.28] ([6.75, 19.04]) | 16.07 | 0.78 [0.59, 0.93] ([0.43, 0.99]) | 3.40 [0.92, 7.31] | 0.000 / 0.000 |
| Fe-LLSVP, S1 | 8.58 [5.49, 14.67] | 0.67 | 5.69 [4.12, 7.81] | 4.74 [3.58, 6.24] | 0.37 [0.25, 0.51] | 7.24 [4.96, 10.58] ([3.48, 14.66]) | 13.69 | 0.57 [0.36, 0.83] ([0.23, 0.97]) | 5.57 [1.87, 10.42] | 0.000 / 0.000 |
| **Fe-LLSVP, S3** | **14.03 [7.83, 24.89]** | **0.39** | **7.19 [4.89, 10.24]** | **6.09 [4.22, 8.79]** | **0.45 [0.30, 0.61]** | **9.01 [5.97, 13.01] ([3.97, 17.38])** | **14.57** | **0.67 [0.43, 0.89] ([0.27, 0.98])** | **4.57 [1.38, 9.26]** | **0.000 / 0.000** |
| Fe-LLSVP, S2 | 21.35 [14.08, 33.16] | 0.14 | 11.02 [8.64, 13.78] | 10.03 [7.97, 12.43] | 0.62 [0.49, 0.75] | 12.84 [9.85, 16.51] ([7.61, 20.09]) | 16.63 | 0.82 [0.64, 0.95] ([0.46, 0.99]) | 2.89 [0.85, 6.60] | 0.000 / 0.000 |
| MORB, S1 | 8.63 [5.50, 14.79] | 0.66 | 5.68 [4.13, 7.75] | 4.72 [3.58, 6.19] | 0.36 [0.25, 0.50] | 7.27 [4.99, 10.56] ([3.47, 14.89]) | 13.73 | 0.57 [0.36, 0.83] ([0.23, 0.97]) | 5.57 [1.87, 10.36] | 0.000 / 0.000 |
| MORB, S3 | 14.28 [7.99, 25.38] | 0.38 | 7.26 [4.94, 10.42] | 6.16 [4.25, 8.94] | 0.45 [0.30, 0.61] | 9.12 [6.00, 13.16] ([4.04, 17.58]) | 14.66 | 0.67 [0.43, 0.89] ([0.27, 0.98]) | 4.53 [1.39, 9.20] | 0.000 / 0.000 |
| MORB, S2 | 21.40 [14.15, 33.29] | 0.14 | 11.10 [8.81, 13.70] | 10.09 [8.07, 12.36] | 0.62 [0.49, 0.74] | 12.95 [10.03, 16.48] ([7.53, 19.89]) | 16.82 | 0.82 [0.63, 0.95] ([0.46, 0.99]) | 2.90 [0.82, 6.60] | 0.000 / 0.000 |

Prior-only medians (no swell/CMB constraint) are $Q_{1800} = 17.65$ (thermal), $10.23$ (Fe-LLSVP), $11.84$ (MORB) TW (`68%` up to 53 TW). **Fe-LLSVP and MORB agree within ~0.1 TW**, showing that compositional *buoyancy* ($B_r(1800) \approx 0.34$, $B_r(200) \approx 0.24$) dominates over compositional *seismic-velocity* perturbation ($f_s = 0.083\ [0.036, 0.140]$ for Fe-LLSVP).

![Joint Bayesian posteriors across hypotheses and swell scenarios](figures/fig3_posterior_summary.png)

### 4.2 What Tomography Actually Constrains & Forward-Filtered Width Consistency Audit

To separate the information provided by global tomography from that provided by the swell flux, the $Q_{\mathrm{CMB}}$ cap, and the model priors, we run a systematic **information-content audit** on the primary case (`Fe-LLSVP`, `S3`, $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$, with CMB cap except where noted; $N = 3 \times 10^5$ per ablation; Fig. 5a–b):

| Information Subset / Perturbation | $Q_{1800}$ (TW) | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW, 68% CI) | $f_{\mathrm{plume}}$ (68% CI) | $\eta_m(1800)$ ($10^{22}$ Pa s) | $w_{1800}$ (cm/yr) | $A_{1/e}/A_{\mathrm{mag}}(-0.5\%)$ |
|---|---:|---:|---:|---:|---:|---:|
| **Primary baseline ($I_{\mathrm{obs}} \times 1.0$)** | **7.19** | **9.01 [5.97, 13.01]** | **0.67 [0.43, 0.89]** | **5.36** | **1.55** | **15.7%** |
| Scale $I_{\mathrm{obs}} \times 0.5$ | 6.60 | 8.26 [5.33, 12.19] | 0.63 [0.39, 0.87] | **3.51** | **2.17** | 10.6% |
| Scale $I_{\mathrm{obs}} \times 2.0$ | 7.92 | 9.92 [6.78, 13.95] | 0.71 [0.48, 0.91] | **7.36** | **1.19** | 21.2% |
| Wide $I_{\mathrm{obs}} \in [0.2\times, 5.0\times]$ ($25\times$ span) | 6.95 | 8.72 [5.58, 12.74] | 0.65 [0.41, 0.88] | 4.69 | 1.74 | 14.0% |
| **No tomography** (pure Swell + Ascent + CMB, log-U $Q_{1800}$) | 6.55 | **8.11 [5.04, 12.40]** | **0.62 [0.38, 0.87]** | — | — | — |
| **No swell** (Tomography + Priors + CMB cap only) | 4.35 | **5.89 [2.75, 10.70]** | **0.48 [0.22, 0.80]** | 6.17 | 1.05 | 16.4% |
| No CMB cap (Tomography + Swell only) | 10.88 | 14.03 [7.83, 24.89] | — | 3.74 | 2.18 | 17.5% |
| Prior only (Tomography + Priors, no swell/CMB) | 10.23 | 13.61 [4.50, 40.62] | — | 3.55 | 2.15 | 18.6% |
| Contour $f_{\mathrm{rec}} \in [0.25, 0.50]$ + broader ($R_b \in [250,400]$, $N \in [18,35]$) | 7.99 | 10.15 [6.86, 14.15] | 0.72 [0.49, 0.91] | 7.25 | 1.03 | 29.2% |

**Key conclusions of the information audit:**
1. **Swell flux, the $Q_{\mathrm{CMB}}$ cap, and ascent/mineral-physics priors set the headline flux and CMB share.** Dropping tomography altogether yields $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.11\ [5.04, 12.40]\ \mathrm{TW}$ ($f_{\mathrm{plume}} = 0.62$), whereas dropping the swell likelihood lowers median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ to $5.89\ \mathrm{TW}$ ($f_{\mathrm{plume}} = 0.48$). Because the Stokes-Poiseuille scaling $Q_{1800} \propto I_{\mathrm{obs}}^2 / (f_{\mathrm{rec}}^2 S_{\mathrm{eff}}^2 N_{\mathrm{eff}} \eta_m)$ contains nuisance priors spanning $> 3$ orders of magnitude in combined prefactor, scaling $I_{\mathrm{obs}}$ by $0.5\times$ or $2.0\times$ moves median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ by less than $\pm 1\ \mathrm{TW}$ ($8.26\text{–}9.92\ \mathrm{TW}$). Consistently, across the 22 FR15 deep-rooted hotspots (`fr15_qb_correlation` in `tomography_summary.json`), local $8^\circ$ 1800 km seismic deficit correlates only weakly and non-significantly with individual Hoggard swell buoyancy flux $Q_B$ (Spearman $\rho = +0.23, p=0.31$ in SEMUCB-WM1; $+0.06, p=0.78$ in SEISGLOB2; $+0.24, p=0.29$ in S40RTS; and $+0.23 / -0.05 / +0.33$ in the $\ell \ge 6$ band).
2. **Tomography constrains the internal $\eta_m$–$w$ trade-off and checks physical consistency.** Conditional on the swell-anchored flux, scaling $I_{\mathrm{obs}}$ from $0.5\times$ to $2.0\times$ doubles the inferred ambient lower-mantle viscosity $\eta_m(1800\ \mathrm{km})$ from $3.51$ to $7.36 \times 10^{22}\ \mathrm{Pa\,s}$ and halves ascent speed $w_{1800}$ from $2.17$ to $1.19\ \mathrm{cm/yr}$ (Fig. 5b), confirming that the swell-driven flux is mutually consistent with the observed tomographic deficit at standard lower-mantle viscosity ($\sim 5 \times 10^{22}\ \mathrm{Pa\,s}$). In information-theoretic terms (`kl_information_bits` on the common bottom-up generative prior, Section 4.3), `Swell S3 + CMB` already delivers `1.240` of the `1.344` joint Shannon KL bits on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$: adding the tomographic box on top of `Swell S3 + CMB` adds only `0.030` bits on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ and `0.015` bits on $f_{\mathrm{plume}}$ (vs. `0.135` bits on $\eta_m$ and `0.209` bits on $w_{1800}$; even the tight $-0.5\%$ Gaussian adds `0.108` / `0.057` bits on flux/share vs. `0.424` / `0.647` bits on $\eta_m$ / $w_{1800}$), whereas adding `Swell S3` on top of `Tomo + CMB` adds `0.470` bits on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (`15×` more) and `0.319` bits on $f_{\mathrm{plume}}$ (`20×` more, vs. only `0.026` bits on $\eta_m$).

**2D Spherical Forward-Filtered Conduit Test vs. Real 1800 km Tomography:**
In the primary posterior, the unfiltered $1/e$ conduit cross-section $N_{\mathrm{eff}}\pi R_{1800}^2$ is only **15.7% [9.6%, 25.5%]** of the measured $-0.5\%$ magmatic slow area at 1800 km ($2.31 \times 10^{13}\ \mathrm{m}^2$, $8.79\%$ of the shell). To test whether tomographic resolution blurring and clustering reconcile the model conduits with the imaged anomalies, we run a 2D spherical **Posterior Predictive Check (PPC)** (`run_tomo_width_ppc` in `joint_inference.py`): we draw $M = 150$ posterior realizations of $(N_{\mathrm{eff}}, R_{1800}, I_{\mathrm{true}}, f_{\mathrm{rec}})$, place $N_{\mathrm{eff}}$ Gaussian conduits at the real Earth hotspot locations (French & Romanowicz 2015 deep-rooted hotspots prioritized by Hoggard $Q_B$, then remaining top magmatic hotspots; testing both equal and $Q_B$-weighted amplitudes $A_k \propto \sqrt{Q_{B,k}}$), filter each spherical map with exact spherical-harmonic isotropic filters calibrated to SEMUCB-WM1's measured degree spectrum ($L_{\max}=24, \sigma=3.5^\circ$ and $L_{\max}=32, \sigma=3.0^\circ$), and evaluate both the **full band** ($\ell \ge 1$) and the **conduit-scale high-pass band** ($\ell \ge 6$) with the identical `analyze_slice` segmentation at $-0.5\%$ and $-0.7\%$ (2-deg vs. 1-deg PPC grid check agrees to **0.36%** on area and **0.23%** on $I_{\mathrm{mag}}$; Fig. 5c):

| Dataset / Filtered Conduit Ensemble (1800 km, mag.) | Area $-0.5\%$ full (%) | Area $-0.5\%$ $\ell \ge 6$ (%) | $n_{\mathrm{comp}}$ | $R_{\mathrm{med}}$ (km) | $R_{\max}$ full / $\ell \ge 6$ (km) | Mean / Min $\delta\ln V_s$ (%) | $I_{\mathrm{mag}}(-0.5\%)$ ($10^{10}\ \mathrm{m}^2$) | Rec. $I_{0.5}/I_{\mathrm{true}}$ | Var. $\ell \le 5$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **SEMUCB-WM1 (real)** | **8.14** | **1.71** | **13** | **477** | **1774 / 476** | **-0.76 / -1.68** | **16.34** | — | **51%** |
| **SEISGLOB2 (real)** | **9.25** | **1.58** | **16** | **511** | **1409 / 696** | **-0.70 / -1.44** | **17.08** | — | **60%** |
| **S40RTS (real)** | **8.99** | **1.20** | **17** | **262** | **1743 / 339** | **-0.72 / -1.47** | **17.13** | — | **51%** |
| Primary PPC (equal-amp, $L_{24}, 3.5^\circ$) | 2.60 [0.37, 4.65] | **1.74** | 11 [5, 17] | 388 [224, 543] | 657 / **478** | -0.65 / -0.98 | 4.85 [0.53, 9.51] | 0.32 | 22% |
| Primary PPC ($Q_B$-wt, $L_{24}, 3.5^\circ$) | 2.56 [1.13, 4.32] | **1.73** | 10 [7, 12] | **466 [298, 585]** | 613 / **515** | **-0.72 / -1.30** | 5.09 [1.79, 9.52] | 0.34 | 20% |
| Primary PPC ($Q_B$-wt, $L_{32}, 3.0^\circ$) | 2.83 [1.84, 4.44] | **2.24** | **12 [9, 16]** | **451 [324, 552]** | 640 / **499** | **-0.85 / -1.80** | 6.40 [3.39, 11.54] | 0.39 | 16% |
| Contour-$f_{\mathrm{rec}}$ + broad PPC ($L_{32}, 3.0^\circ$) | 4.53 [2.57, 6.45] | 3.47 | 17 [14, 21] | **451 [360, 524]** | 705 / 631 | -0.82 / -1.87 | 9.69 [4.62, 16.17] | 0.37 | 16% |
| **Real $\ell \le 5$ + conduits ($\ell \ge 6$, SEMUCB)** | **6.99 [6.38, 8.07]** | **2.24** | **10** | **515** | **1869 / 499** | **-0.78 / -1.78** | **14.55** | — | — |
| **Real $\ell \le 5$ + conduits ($\ell \ge 6$, SEISGLOB2)** | **9.14 [8.81, 9.47]** | **2.24** | **12** | **554** | **1581 / 499** | **-0.71 / -1.83** | **17.02** | — | — |
| **Real $\ell \le 5$ + conduits ($\ell \ge 6$, S40RTS)** | **6.86 [6.19, 7.53]** | **2.24** | **10** | **569** | **1660 / 499** | **-0.76 / -1.88** | **13.89** | — | — |

Three interlocking findings emerge from the image tests:
1. **Empirical stacked radial profiles validate our conduit radius prior (Fig. 6a):** Azimuthally averaged radial profiles around the French & Romanowicz (2015) deep-rooted hotspots on the native $1^\circ$ grids at 1800 km (`radial_stack_1800` in `tomography_inventory.py`, re-centered within $8^\circ$ on local $\ell \ge 6$ minima $\le -0.25\%$) yield full-field apparent $1/e$ radii of $624\ \mathrm{km}$ (SEMUCB-WM1, $n=20$), $493\ \mathrm{km}$ (SEISGLOB2, $n=14$), and $670\ \mathrm{km}$ (S40RTS, $n=20$), dropping in the conduit-scale $\ell \ge 6$ band to $448$, $362$, and $383\ \mathrm{km}$, respectively. Fitting forward-filtered Gaussian conduits directly to the $\ell \ge 6$ stacked radial profile yields best-fit true radius $R_{\mathrm{true}} = \mathbf{290\ \mathrm{km}}$ in **SEMUCB-WM1** ($L_{32}, 3.0^\circ$, normalized **$\mathrm{RMSE} = 0.009$** across $0\text{–}850\ \mathrm{km}$; $380\ \mathrm{km}$ at $L_{40}, 2.5^\circ$), $200\text{–}300\ \mathrm{km}$ in **S40RTS**, and $250\ \mathrm{km}$ in **SEISGLOB2** ($L_{40}, 2.5^\circ$) — directly matching our primary posterior median $R_{1800} = 0.90\,R_{\mathrm{base}} = \mathbf{289\ [228, 338]\ \mathrm{km}}$.
2. **Pure conduits match conduit scales ($\ell \ge 6$) and isolated plumes, but miss planetary $\ell \le 5$ slow area:** For a single isolated conduit at posterior median scale ($R_{1800} = 250\ \mathrm{km}$, $A_{\mathrm{peak}} = 4.6\%$, $f_d = 0.70$), $L_{24}, 3.5^\circ$ ($L_{32}, 3.0^\circ$) filtering yields apparent $1/e$ radius $558\ \mathrm{km}$ ($463\ \mathrm{km}$), apparent $-0.5\%$ radius $367\ \mathrm{km}$ ($383\ \mathrm{km}$), and filtered peak $-0.74\%$ ($-1.02\%$), matching isolated imaged plumes (Easter: $492\ \mathrm{km}, -1.06\%$; Fernando/Trindade: $477\ \mathrm{km}, -0.84\%$). Globally, filtered baseline conduits match component counts ($10\text{–}12$ vs. $13\text{–}17$), median widths ($451\text{–}466\ \mathrm{km}$ vs. $262\text{–}511\ \mathrm{km}$), mean/peak amplitudes ($-0.72\%$ to $-0.85\%$ / $-1.30\%$ to $-1.80\%$), and conduit-scale ($\ell \ge 6$) slow area (`1.73%–2.24%` vs. `1.20%–1.71%`) and $R_{\max}$ (`478–515 km` vs. `339–696 km`). On the full field, however, they recover only ~30–33% of the full $-0.5\%$ slow area (`2.6%–2.8%` vs. `8.1%–9.3%`) and under half of full-field $R_{\max}$ (`613–657 km` vs. `1409–1774 km`), because clustered conduits generate only `16%–22%` of their variance in $\ell \le 5$ vs. `51%–60%` in real tomography. The contour-$f_{\mathrm{rec}}$ + broader-conduit endmember (`Area -0.5% = 4.53%`, $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 10.15\ \mathrm{TW}$) **overshoots** real $\ell \ge 6$ area by $>2\times$ (`3.47%` vs. `1.20%–1.71%`) while still falling short of full-field $R_{\max}$.
3. **Superposing filtered $\ell \ge 6$ conduits onto the real planetary $\ell \le 5$ background closes all full-field metrics (Fig. 5c):** Adding our filtered $\ell \ge 6$ posterior conduits directly to the real $\ell = 1\text{–}5$ field of each tomography model reproduces `SEMUCB-WM1` (`Area = 6.99% [6.38, 8.07]%` vs. `8.14%`, `R_max = 1869` vs. `1774 km`, `mean = -0.78%` vs. `-0.76%`, `min = -1.78%` vs. `-1.68%`, `I_mag = 14.55` vs. `16.34e10 m^2`), `SEISGLOB2` (`9.14%` vs. `9.25%`, `I_mag = 17.02` vs. `17.08e10 m^2`), and `S40RTS` (`6.86%` vs. `8.99%`, `R_max = 1660` vs. `1743 km`). Because both bounding interpretations of the $\ell \le 5$ signal — subtracting $\sim 50\%$ non-conduit LLSVP halo ($0.5\times I_{\mathrm{obs}} \implies 8.26\ \mathrm{TW}$) vs. broader conduits at contour-clipped recovery (`10.15 TW`) — leave median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ within $8.3\text{–}10.2\ \mathrm{TW}$, our flux bracket is robust, while **full 3D waveform-resolution width/halo consistency (separating active conduit upwelling from quasi-stationary $\ell \le 5$ LLSVP thermal halos) is explicitly left as still open**.

![Tomography information-content audit, basal-temperature cap check, and forward-filtered conduit PPC](figures/fig5_tomography_audit_and_widths.png)

### 4.3 Consistent Physical Limit on Basal Excess Temperature $\Delta T_{\mathrm{base}}$

In the initial formulation, capping only $\Delta T_{\mathrm{peak},1800} < 1200\ \mathrm{K}$ before dividing by $0.78$ permitted $\Delta T_{\mathrm{base}}(2700\ \mathrm{km})$ up to $1538\ \mathrm{K}$, leaving $20.3\%$ of primary posterior weight above the quoted $1280\ \mathrm{K}$ CMB temperature drop and $27.4\%$ clipped at the old $1200\ \mathrm{K}$ PDE grid edge (reproduced in the final row below). Rejecting draws with $\Delta T_{\mathrm{base}} > 1280\ \mathrm{K}$ and expanding the PDE grid to $[250, 1400]\ \mathrm{K}$ ($B_r \in [0, 0.65]$) removes all unphysical basal temperatures and all upper-edge clipping while shifting flux medians by $< 0.1\ \mathrm{TW}$ (`Fe-LLSVP`, `S3`, with CMB cap):

| Basal Temperature Limit Variant | $Q_{1800}$ (TW) | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW, 68% CI) | $f_{\mathrm{plume}}$ | $\Delta T_{\mathrm{peak},1800}$ (K) | $\Delta T_{\mathrm{base}}$ (K) | Weight $>1280\ \mathrm{K}$ / $>1400\ \mathrm{K}$ |
|---|---:|---:|---:|---:|---:|---:|
| **Primary: $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$ (CMB drop)** | **7.19** | **9.01 [5.97, 13.01]** | **0.669** | **676** | **867** | **0.000 / 0.000** |
| Stricter: $\Delta T_{\mathrm{base}} \le 1200\ \mathrm{K}$ ($\ge 80\ \mathrm{K}$ $D''$ drop) | 7.14 | 8.96 [5.91, 13.08] | 0.667 | 651 | 834 | 0.000 / 0.000 |
| Strong $D''$ cooling: $\Delta T_{\mathrm{base}} \le 1000\ \mathrm{K}$ | 7.10 | 9.01 [5.84, 13.16] | 0.668 | 573 | 735 | 0.000 / 0.000 |
| Higher $T_{\mathrm{CMB}}$: $\Delta T_{\mathrm{base}} \le 1400\ \mathrm{K}$ | 7.26 | 9.02 [5.91, 13.04] | 0.672 | 717 | 919 | 0.110 / 0.000 |
| PDE-consistent $r_{\Delta T}, r_R$ ($\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$) | 7.35 | 9.25 [6.10, 13.30] | 0.679 | 722 | 852 | 0.000 / 0.000 |
| *Legacy pre-revision ($\Delta T_{\mathrm{peak},1800} < 1200\ \mathrm{K}$ only)* | *7.29* | *9.07 [5.96, 13.11]* | *0.673* | *754* | *967* | *0.203 / 0.104* |

Tightening the cap to $1200\ \mathrm{K}$ or $1000\ \mathrm{K}$, relaxing it to $1400\ \mathrm{K}$, or replacing the constant $0.78 / 0.90$ depth-mapping factors with the self-consistent PDE-derived ratios $r_{\Delta T}(1800/2700)$ and $r_R(1800/2700)$ moves median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ by at most $\pm 0.24\ \mathrm{TW}$ ($8.96\text{–}9.25\ \mathrm{TW}$) and $f_{\mathrm{plume}}$ by $\pm 0.01$ ($0.67\text{–}0.68$), while tightening the inferred conduit core temperatures to physically realistic ranges ($\Delta T_{\mathrm{base}} = 867\ [575, 1142]\ \mathrm{K}$).

**Independent Bottom-Up Generative Bayesian Cross-Check (`run_bottom_up_generative_check`, Fig. 6b):**
To verify that inverting $I_{\mathrm{obs}} \to \Delta T_{\mathrm{base}}$ (and rejecting $\Delta T_{\mathrm{base}} > 1280\ \mathrm{K}$) introduces no change-of-variables Jacobian bias, we run an independent $N = 5 \times 10^5$ bottom-up generative model sampling $\Delta T_{\mathrm{base}} \sim \mathcal{U}(350, 1280)\ \mathrm{K}$ directly at $2700\ \mathrm{km}$, propagating upward with the 252-case PDE surrogates ($r_{\Delta T}, r_R, \mathcal{L}, r_{B_r}$), and weighting by explicit likelihoods on $I_{\mathrm{obs}}$, $Q_B^{\mathrm{swell}}$, and $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ (`Fe-LLSVP`, capped):

| Bottom-Up Generative Scenario ($\Delta T_{\mathrm{base}} \sim \mathcal{U}[350, 1280]\ \mathrm{K}$) | $Q_{1800}$ (TW) | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW, 68% CI) | $f_{\mathrm{plume}}$ | $\eta_m$ ($10^{22}$ Pa s) | $w_{1800}$ (cm/yr) | $I_{\mathrm{pred}}$ ($10^{10}\ \mathrm{m}^2$) |
|---|---:|---:|---:|---:|---:|---:|
| **Tomo box $[6.29, 22.62] + \mathrm{S3} + \mathrm{CMB}$** | **7.27** | **9.09 [6.03, 13.11]** | **0.670** | **5.56** | **1.68** | **9.8** |
| Tight Tomo Gaussian ($16.85 \pm 3.0$) $+\ \mathrm{S3} + \mathrm{CMB}$ | 7.76 | 9.73 [6.62, 13.74] | 0.703 | 7.00 | 1.35 | 15.2 |
| Tomo box $\times 0.5 + \mathrm{S3} + \mathrm{CMB}$ | 6.64 | 8.29 [5.36, 12.27] | 0.631 | 3.74 | 2.32 | 6.2 |
| Tomo box $\times 2.0 + \mathrm{S3} + \mathrm{CMB}$ | 8.08 | 10.13 [6.96, 14.22] | 0.718 | 7.53 | 1.25 | 16.3 |
| No tomography ($\mathrm{S3} + \mathrm{CMB}$ only) | 6.75 | 8.43 [5.40, 12.49] | 0.637 | 3.98 | 2.19 | 6.6 |
| No swell (Tomo box $+\ \mathrm{CMB}$ only) | 4.69 | 6.19 [2.98, 10.98] | 0.500 | 6.35 | 1.17 | 9.1 |
| Magmatic S1 $+$ Tomo box $+\ \mathrm{CMB}$ | 5.69 | 7.24 [5.01, 10.49] | 0.571 | 5.97 | 1.39 | 9.5 |

The independent bottom-up formulation agrees with our main model to **$0.08\ \mathrm{TW}$** on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ ($9.09$ vs. $9.01\ \mathrm{TW}$) and **$0.001$** on $f_{\mathrm{plume}}$ ($0.670$ vs. $0.669$), matches S1 identically ($7.24\ \mathrm{TW}$), and reproduces the exact same information-content hierarchy (no-tomo $8.43\ \mathrm{TW}$, no-swell $6.19\ \mathrm{TW}$, tight $-0.5\%$ tomographic Gaussian $9.73\ \mathrm{TW}$).

![Empirical stacked 1800 km radial plume profiles and independent bottom-up generative Bayesian check](figures/fig6_radial_profile_and_bottomup.png)

### 4.4 Additional Physical Ablations, Sensitivity, and MC Convergence

| Ablation (`Fe-LLSVP`, $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$, except noted) | No-cap $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $P(\le Q_{\mathrm{CMB}})$ | Capped $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $f_{\mathrm{plume}}$ | $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ (TW) |
|---|---:|---:|---:|---:|---:|
| Baseline S3 ($f_{\mathrm{swell}} \in [0.67, 1.0]$) | 14.03 | 0.39 | 9.01 [5.97, 13.01] | 0.67 | 4.57 |
| No swell-capture bias ($f_{\mathrm{swell}} = 1.0$, S3) | 12.29 | 0.473 | 8.47 [5.52, 12.49] | 0.64 | 4.83 |
| **Literal Liu et al. (2025) ($f_{\mathrm{swell}} \in [0.50, 0.67]$, S3)** | **17.70** | **0.273** | **10.26 [7.06, 14.24]** | **0.73** | **3.96** |
| Literal Liu et al. (2025) ($f_{\mathrm{swell}} \in [0.50, 0.67]$, S2) | 28.45 | **0.042** | 15.04 [11.92, 18.76] | 0.86 | 2.44 |
| Unequal fluxes (Hoggard 48 mag. $\mathrm{CV}=0.928$, $1+\mathrm{CV}^2=1.86$, S3) | 17.24 | 0.285 | 9.98 [6.70, 14.13] | 0.72 | 4.06 |
| Contour-clipped $f_{\mathrm{rec}} \in [0.25, 0.70]$ (S3) | 15.03 | 0.361 | 9.48 [6.32, 13.61] | 0.69 | 4.32 |
| Adiabatic mantle ($\Delta T_{\mathrm{sub}} \approx 0\ \mathrm{K}$, S3) | 8.80 [5.18, 14.61] | 0.668 | 7.14 [4.61, 10.93] | 0.57 | 5.65 |
| Moderately sub-adiabatic ($100\text{–}200\ \mathrm{K}$, S3) | 15.83 [9.15, 27.16] | 0.326 | 9.91 [6.88, 13.83] | 0.71 | 4.06 |
| Strongly sub-adiabatic ($200\text{–}300\ \mathrm{K}$, S3) | 20.14 [11.36, 35.61] | 0.211 | 10.79 [7.67, 14.69] | 0.74 | 3.79 |
| Merged stems $N_{\mathrm{eff}} \in [3, 7]$ (valid=0.03, S3) | 11.65 | 0.497 | 8.49 ($\Delta T_p=830\ \mathrm{K}$) | 0.63 | 4.85 |
| Individual conduits $N_{\mathrm{eff}} \in [12, 28]$ (valid=0.51, S3) | 14.48 | 0.379 | 9.13 ($\Delta T_p=628\ \mathrm{K}$) | 0.67 | 4.54 |
| Empirical radial-stack width $R_{1800} = 290 \pm 50\ \mathrm{km}$ (S3) | — | — | 9.10 [6.05, 13.09] | 0.67 | 4.54 |
| Multi-depth tomography anchor at $z = 1500\ \mathrm{km}$ (S3) | — | — | 9.04 [5.89, 13.06] | 0.66 | 4.68 |
| Slab lower bound $Q_{\mathrm{slab}}^{\mathrm{CMB}} \ge 2.0\ \mathrm{TW}$ (S3) | — | — | 8.47 [5.69, 12.17] | 0.59 | 5.85 |
| Anderson (2002) slab sink $Q_{\mathrm{slab}}^{\mathrm{CMB}} = 3.8 \pm 0.6\ \mathrm{TW}$ (S3) | — | — | 9.55 [6.44, 13.26] | 0.72 [0.62, 0.79] | 3.78 |
| Tighter $Q_{\mathrm{CMB}}$ prior $12 \pm 3\ \mathrm{TW}$ ($Q_{\mathrm{CMB}}^{\mathrm{post}} = 13.11\ \mathrm{TW}$, S3) | — | — | 8.63 [5.88, 11.83] | 0.70 | 3.84 |
| Higher $Q_{\mathrm{CMB}}$ prior $15 \pm 5\ \mathrm{TW}$ ($Q_{\mathrm{CMB}}^{\mathrm{post}} = 16.63\ \mathrm{TW}$, S3) | — | — | 9.79 [6.33, 14.23] | 0.63 | 5.78 |

**Spearman rank sensitivity (Fe-LLSVP, S3, capped, $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$):** top drivers of $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ are $Q_{\mathrm{CMB}}$ ($\rho = +0.439$), $\eta_m$ ($-0.350$), $\Delta T_{\mathrm{sub}}$ ($+0.295$), $I_{\mathrm{obs}}$ ($+0.147$), $f_{\mathrm{swell}}$ ($-0.118$), $R_{\mathrm{base}}$ ($+0.118$), $f_{660}$ ($-0.080$), $S_T$ ($-0.078$), $B_r$ ($+0.064$), $f_{\mathrm{rec}}$ ($-0.061$), $\gamma_\eta$ ($+0.056$).

**Monte Carlo convergence (Fe-LLSVP, S3, capped, $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$; relied-on $N=5\times 10^5$ plus finer $N=10^6$):**

| $N$ | ESS | $Q_{1800}$ p50 (TW) | $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ p50 [68%] (TW) | $f_{\mathrm{plume}}$ p50 [68%] |
|---:|---:|---:|---:|---:|
| 50,000 | 2,723 | 7.2472 | 9.0864 [5.9180, 13.0119] | 0.6618 [0.4327, 0.8831] |
| 100,000 | 5,431 | 7.1555 | 8.9823 [6.0332, 13.1069] | 0.6614 [0.4329, 0.8794] |
| 200,000 | 11,003 | 7.2061 | 9.0582 [5.9848, 13.1715] | 0.6675 [0.4274, 0.8903] |
| **500,000** | **27,259** | **7.2234** | **9.0632 [5.9962, 13.0688]** | **0.6695 [0.4323, 0.8899]** |
| **1,000,000** | **54,317** | **7.2190** | **9.0516 [5.9536, 13.0915]** | **0.6711 [0.4313, 0.8914]** |

Change from $N = 5 \times 10^5$ to $10^6$ is **0.06%** on $Q_{1800}$, **0.13%** on $Q_{\mathrm{CMB}}^{\mathrm{plume}}$, and **0.24%** on $f_{\mathrm{plume}}$.

![Posterior Spearman sensitivity and Monte Carlo convergence](figures/fig4_sensitivity_convergence.png)

---

## 5. Comparison with Published Literature & Citation Audit

- **Hoggard, M. J., Parnell-Turner, R., & White, N. (2020)**, *EPSL* 542, 116317, doi:10.1016/j.epsl.2020.116317 (*full-text opened* via EarthArXiv `https://eartharxiv.org/repository/object/202/download/402/`): 53-swell inventory giving $Q_B = 46.2\ \mathrm{Mg/s}$ ($1.9 \pm 0.3\ \mathrm{TW}$ magmatic) and $150 \pm 25\ \mathrm{Mg/s}$ ($6.3 \pm 1.1\ \mathrm{TW}$ incl. amagmatic), $Q_{\mathrm{CMB}} \approx 12 \pm 5\ \mathrm{TW}$, citing Anderson (2002) CMB slab sink $3.8 \pm 0.6\ \mathrm{TW}$ and Nolet et al. (2006) 10–30 TW.
- **Zhang, J., Flament, N., Labrosse, S., Cao, X., Müller, D., & Cucchiaro, A. (2026)**, *EPSL* 692, 120242, doi:10.1016/j.epsl.2026.120242 (*full-text opened* via EarthArXiv `https://eartharxiv.org/repository/object/11502/download/23787/`): 3D global secular-cooling models over 1.8 Gyr yielding present-day plume heat flow at $\sim 1040\ \mathrm{km}$ of **4.0–5.2 TW**, equal to **35–45%** of present-day $Q_{\mathrm{CMB}}$ (40–50% mean over past 400 Myr). Compared apples-to-apples via $Q_{1000}/Q_{\mathrm{CMB}}$ (Fig. 3c), our thermal S1 (`3.79 TW`, **`0.30 [0.20, 0.42]`**), Fe-LLSVP S1 (`4.74 TW`, **`0.37 [0.25, 0.51]`**), and Fe-LLSVP S3 (`6.09 TW`, **`0.45 [0.30, 0.61]`**) align closely with Zhang et al. (2026).
- **Steinberger, B., Roy, P., Pons, M., & Jopke, M. P. (2025)**, *JGR: Solid Earth* 130(4), e2024JB030111 (*full-text opened* via GFZ Public `https://gfzpublic.gfz.de/pubman/item/item_5034787_4/component/file_5034873/5034873.pdf`): benchmarks our adiabat ($2548\ \mathrm{K}$ vs. $2528\ \mathrm{K}$; $1280 \to 858\ \mathrm{K}$ vs. $835\ \mathrm{K}$), basal temperature drop ($\Delta T_{\mathrm{CMB}} = 1280\ \mathrm{K}$), rheology (Eq. 6), conductivity, and reports spherical models S2–S4 plume heat fluxes of **3.5–13 TW**.
- **Liu, L., Morgan, J. P., Xu, Y.-G., et al. (2025)**, *Sci. Adv.* 11, eady1276, PMC12617514 (*full-text opened*): reports that swells capture `"~1/2 to 2/3"` of upper-mantle plume material (`"increased by 30 to 50%"`), i.e., $f_{\mathrm{swell}} \approx 0.50\text{–}0.67$.
- **Li, M., Puetz, S., Condie, K., & Olson, P. (2023)**, *EPSL* 611, 118148 (*full-text opened* via NSF PAR `10435519`): 3D models with 10–30 plumes and present-day $Q_p \approx 2\text{–}5\ \mathrm{TW}$ with strong temporal variability.
- **French & Romanowicz (2015)**, *Nature* 525, 95–99 (*abstract/OpenAlex + full `SEMUCB-WM1_dvs.nc` dataset opened*); **Davaille & Romanowicz (2020)**, *Tectonics* (*abstract via OpenAlex*); **Dannberg & Sobolev (2015)**, *Nat. Commun.* (*abstract via OpenAlex*); **Katsura (2022)**, *JGR* (*abstract/OpenAlex + search summary*); **Leng & Zhong (2009)**, *GRL* (*abstract via OpenAlex*); **Koelemeijer et al. (2017)**, *Nat. Commun.* (*abstract via OpenAlex*); **Nolet et al. (2006)**, *EPSL* (*10–30 TW cited via Hoggard et al., 2020 p. 13 and search summary; closed access*); **Arnould et al. (2020)**, *EPSL* (*cited via Zhang et al., 2026 & search summary*).

---

## 6. Weakest Step & Open Limitations

1. **Dominance of swell flux, $Q_{\mathrm{CMB}}$ cap, and ambient lower-mantle geotherm ($\Delta T_{\mathrm{sub}}$):** As shown in Section 4.2, the headline flux and CMB share are driven primarily by the swell buoyancy flux (`S1` vs. `S2` vs. `S3`), the binding $Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$ cap (top Spearman correlate $\rho = +0.439$, shifting posterior median $Q_{\mathrm{CMB}}$ to $14.57\ \mathrm{TW}$), and the poorly known ambient lower-mantle sub-adiabaticity ($\Delta T_{\mathrm{sub}} \approx 0\ \mathrm{K}$ gives $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 7.14\ \mathrm{TW}$ vs. $10.79\ \mathrm{TW}$ at $200\text{–}300\ \mathrm{K}$), rather than tightly pinned by tomography alone.
2. **Full tomographic width and slow-area consistency (still open):** While empirical stacked FR15 radial profiles validate our conduit radius ($R_{\mathrm{true}} = 290\ \mathrm{km}$, $\mathrm{RMSE} = 0.009$ in SEMUCB-WM1 vs. posterior median $289\ \mathrm{km}$), forward-filtered conduits match conduit-scale ($\ell \ge 6$) slow area and $R_{\max}$, and superposing them on the real $\ell \le 5$ background reproduces the full-field metrics, pure conduits alone reproduce only ~30–33% of the full $-0.5\%$ slow area (`2.6%–2.8%` vs. `8.1%–9.3%`) and under half of full-field $R_{\max}$ (`613–657 km` vs. `1409–1774 km`), because $51\text{–}60\%$ of 1800 km tomographic variance resides at planetary degrees $\ell \le 5$. Separating active narrow plume conduits from broad quasi-stationary LLSVP thermal halos requires full-waveform 3D tomographic resolution-operator inversions.
3. **Steady axisymmetric conduit geometry and $D''$ coupling:** Real plumes can be tilted, pulsed (Li et al., 2023), or sheet-like above thermochemical pile margins (Steinberger et al., 2025), and $Q_{\mathrm{CMB}}^{\mathrm{plume}} = Q_{2700}/f_{\mathrm{tbl}}$ does not solve the full 3D $D''$/LLSVP conductive thermal boundary layer.
4. **No independent lower bound imposed on $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ in the primary case** (only $Q_{\mathrm{slab}}^{\mathrm{CMB}} \ge 0$), though primary posterior medians ($4.57\text{–}6.28\ \mathrm{TW}$) align with Anderson (2002, $3.8 \pm 0.6\ \mathrm{TW}$), and Section 4.4 explicitly ablates both $Q_{\mathrm{slab}}^{\mathrm{CMB}} \ge 2.0\ \mathrm{TW}$ ($Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.47\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.59$) and Anderson (2002)'s $3.8 \pm 0.6\ \mathrm{TW}$ likelihood ($Q_{\mathrm{CMB}}^{\mathrm{plume}} = 9.55\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.72\ [0.62, 0.79]$).

## Reproduction

```bash
bash reproduce.sh
```
Downloads the three open global tomography `.nc` files (if not cached in `.tmp/plume-heat`), runs `tomography_inventory.py`, `mineral_physics.py`, `plume_ascent_model.py`, `joint_inference.py`, and `figures.py` on 1 CPU core (`OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`, <1 GB RAM, ~4 min total), and regenerates all JSON outputs in `data/` and PNGs in `figures/`.
