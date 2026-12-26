# Density-Dependent Selection Function and Collective-Perturber Modeling for Gravitational-Imaging Subhalo Detections (PC-015784)

## Executive Summary & Scope

We construct, numerically converge, and validate a nuisance-marginalized, **density-dependent gravitational-imaging selection function** $P_{\rm det}(M_{\rm 2D}(<R_{\rm piv}), \Gamma_{\rm 2D}(R_{\rm piv}), \mathbf{x}_p, z_p \mid \mathrm{PSF}, \sigma_n, \lambda_s, m_{3,4})$ together with a **258-site correlated-bank collective-perturber Poisson and marked-Poisson likelihood model** (including non-detections), covering CDM, WDM, and SIDM perturbers from flat cores ($\Gamma_{\rm 2D}=-0.15$) through NFW/tNFW ($\Gamma_{\rm 2D}\approx -0.60$) to steep core-collapsed cusps ($\Gamma_{\rm 2D}=-1.75$).

**Exact scope (no over-claiming):** All calculations use pure NumPy/SciPy (no GPU, no external astronomy libraries) on **synthetic** galaxy-galaxy strong-lens configurations matched to three observational tiers inspired by Despali et al. (2022, [2111.08718](https://arxiv.org/abs/2111.08718), Table 2) and O'Riordan et al. (2023, [2211.15679](https://arxiv.org/abs/2211.15679)): **HST-like** (`FWHM = 0.09"`, pixel `0.04"`, median arc `SNR = 15`), **JWST-like** (`0.05"`, `0.03"`, `SNR = 30`), and **Euclid-VIS-like** (`0.16"`, `0.10"`, `SNR = 12`), with a single representative lens geometry ($z_l = 0.5$, $z_s = 1.5$, flat $\Lambda$CDM $H_0=70$, $\Omega_m=0.3$, $\theta_E = 1.0'' \approx 6.104\,\mathrm{kpc}$, $q=0.80$, $\phi=0.35\,\mathrm{rad}$, external shear $(0.04,-0.03)$, optional $m=3,4$ multipoles) and a 5-component asymmetric Sérsic source. O'Riordan (2025/2026, [2509.02660](https://arxiv.org/abs/2509.02660)) provides mock lenses only on request, so results apply strictly to the synthetic configurations tested.

## Key Quantitative Findings

1. **Exact Schur-complement selection function & nuisance suppression:** Marginalizing a regularized bilinear pixelized source ($\mathbf{L}_s$, curvature prior $\lambda_s \mathbf{R}_s$, evidence-optimal $\lambda_s^* = 0.4905$, $n_{\rm eff,s} = 129.4$ on HST, `n_d = 1670`, `n_spix = 509`) plus SIE+shear+$m=3,4$ multipoles ($\sigma_{a_m,b_m}=0.02$) agrees with brute-force joint linear optimization to **`4.19e-15`** relative error. For an NFW perturber ($M_{\rm 2D}(<0.6\,\mathrm{kpc}) = 1.5\times 10^8\,M_\odot$) on the HST arc peak `(-0.90", -0.26")`:
   - Source expressivity alone reduces $\Delta\chi^2_{\rm pen}$ monotonically from **`81.40`** ($\lambda_s\to\infty$, $n_{\rm eff,s}=0$) down to **`25.46`** at $\lambda_s^* = 0.4905$ ($n_{\rm eff,s}=129.4$) and **`15.96`** at $\lambda_s=0.005$ ($n_{\rm eff,s}=257.6$), echoing Adam (2026, [2608.18224](https://arxiv.org/abs/2608.18224)).
   - Adding free $m=3,4$ multipoles removes **`53.7%`** of an NFW perturber's remaining signal (retaining `0.463`), **`46.1%`** of a collapsed cusp's signal (`0.539`), and **`12.8%`** of a diffuse core's signal (`0.872`) at fixed $M_{\rm 2D}(<0.6\,\mathrm{kpc})$.
2. **Density-dependent sensitivity & pivot-radius tilt:** Using the deflection-based projected slope $\Gamma_{\rm 2D}(R_{\rm piv}) \equiv \mathrm{d}\ln\alpha/\mathrm{d}\ln R - 1 = 2\pi R^2 \Sigma(R)/M_{\rm 2D}(<R) - 2$ (Tekverk et al. 2026, [2610.31881](https://arxiv.org/abs/2610.31881), Sec. 2.5, Eqs. 13–14) at $R_{\rm piv} = 0.6\,\mathrm{kpc}$:
   - At **fixed total truncated mass $M_{\rm tot}$**, HST $\Delta\chi^2=25$ sensitivity drops from **`8.52e9 M_sun`** (cored $\Gamma_{\rm 2D}=-0.15$) to **`2.61e9`** (NFW $-0.60$), **`4.51e8`** (collapsed $-1.45$, **`5.79×`** boost over NFW and **`18.87×`** over cored), and **`1.90e8`** ($-1.75$); sensitive area for $M_{\rm tot}<10^9\,M_\odot$ over the `95.39 kpc²` HST arc jumps from **`0.0`** to **`66.30`** (`-1.45`) and **`93.00 kpc²`** (`-1.75`).
   - At **fixed $M_{\rm 2D}(<0.6\,\mathrm{kpc})$**, HST is nearly flat (`0.95–1.49e8 M_sun`, quadratic fit RMS `0.024 dex`), confirming `0.6 kpc` is near HST's pivot radius. **JWST tilts downward** (`4.40e7`→`2.45e7 M_sun`, resolving steeper cusps). On **Euclid** (`0.10"` pixels), PSF blurring drives the upward rise in `fixed_all`/`none` (linear `2.81e7`→`1.16e8 M_sun`, `nl/lin=1.00–1.58`), whereas in **`sie_shear_mult`** the *linear* $M_{\rm 2D,low}$ actually *decreases* from `3.33e8 (-0.85)` to `1.97e8 (-1.75)` — so Euclid's nonlinear peak (`8.73e8` at `-1.45`, `nl/lin=3.46`, dipping to `7.95e8` at `-1.75`, `nl/lin=4.03`) is caused by **strong nonlinear deflection/marginalization saturation** on coarse `0.10"` pixels, not pure PSF blurring.
   - **Ray-aligned two-plane LOS lensing:** Naive image-plane placement of background perturbers severely underpredicts sensitivity (`ratio = 0.391` at $z_p=0.80$, `0.318` at $z_p=1.15$). Aligning onto the macro-deflected ray recovers `ratio = 1.148` ($z_p=0.80$) and `2.267` ($z_p=1.15$, macro-shear focusing), while foreground planes give `0.602` ($z_p=0.15$) and `0.551` ($z_p=0.30$).
3. **Nonlinear injection–recovery validation (`120` matched + `40` null + `24` mismatch refits):** Using full nonlinear joint macro (`11` params) + variable-projection pixelized source + perturber optimization:
   - **Collapsed** (`-1.50`, $n=30$ fixed-pos): $\Delta\chi^2_{\rm NL}$ tracks $\Delta\chi^2_{\rm Schur+cross}$ closely (**slope `0.979`**, $r=0.963$, Brier `0.085`; for $\Delta\chi^2<80$, slope `1.068`).
   - **NFW** (`-0.60`, $n=30$): **slope `1.036`**, $r=0.870$ (note `brier_schur_cross_25 = 0.154` is *worse* than `brier_schur_25 = 0.073`, and the pooled `[0.00, 0.25]` bin underpredicts `0.027` vs empirical `0.167`, `n=42`).
   - **Cored** (`-0.20`, $n=30$): tracks threshold below $\Delta\chi^2=80$ (**slope `1.161`**) and breaks down nonlinearly above `80` (overall slope `0.208`, $r=0.632$) as giant diffuse cores ($M_{\rm tot}\gtrsim 3\times 10^{10}\,M_\odot$) are absorbed into macro ellipticity/shear/multipoles (pooled all-profile slope `0.554`).
   - **Systematic `+20–22%` $M_{\rm fit}/M_{\rm true}$ bias:** Recovered medians are `1.197` (cored), `1.207` (NFW), and `1.218` (collapsed). This is **not** driven solely by the linear cross-term $2\Delta\mathbf{d}_p^T\mathbf{S}_{\rm eff}\mathbf{d}_0$ (all `30/30` cored injections have `cross_term < 0`, `-170.4` to `-2.2`, yet still bias upward!). Direct noiseless scans at $M_{\rm true}=1.5\times 10^8\,M_\odot$ show the curvature penalty $\lambda_s\hat{\mathbf{s}}^T\mathbf{R}_s\hat{\mathbf{s}}$ decreases monotonically with $M/M_{\rm true}\in[0.8,1.4]$ across all three profiles (cored: `104.9→89.9`, NFW: `103.9→88.2`, collapsed: `99.4→88.5`; for collapsed even `data_chi2` drops `53.6→38.6`) because slightly stronger local lensing smooths the reconstructed source.
   - **Null FPR:** `0/40` at $\Delta\chi^2\ge 16, 25$; `1/40` (`2.5%`) at $\ge 9$. Fitting an NFW template to a collapsed perturber biases $M_{\rm 2D}$ by `1.089` (median) and loses `31.8%` of $\Delta\chi^2$ (`50.07` vs `73.37`).
4. **Correlated-bank single-halo vs genuine multi-halo collective boost (`exp4_collective.py`, 4 mass-binned `tNFW(tau=5)` templates, `2,000` mocks/model, `FPR = 1.00%`, $\Delta\chi^2_{\rm thr}=15.667$):**
   - **Mass-binning check:** Replacing a single fixed `(r_s=1.5, r_t=15 kpc)` template (`5.113×` total-mass inflation) with 4 logarithmic `tNFW(tau=5)` mass bins covering `[10^6, 10^10] M_sun` matches exact population-integrated `tNFW(tau=5)` total mass to **`1.0298`** (`+2.98%` over `25,960` halos).
   - **Key physical decomposition (de-biasing the O'Riordan `+39%` comparison!):** Using the **exact 258-site correlated-bank single-halo net excess** `P(max_a(Z_a+dz_a)^2 >= thr) - fpr0` (10,000 antithetic noise draws; exact quadratic small-signal law $c_{\rm cls}\,\mathrm{pk}^2$ for $\mathrm{pk}<0.75$ forced by Gaussian symmetry $Z\stackrel{d}{=}-Z$, anchored at $\mathrm{pk}=0.75$: $c_{\rm nfw}=0.00644$, $c_{\rm cored}=0.01157$, $c_{\rm coll}=0.00502$; `0.000000` at `pk=0`; `4.4×` larger than 1-site subtracted `p1(pk)-p0` at `pk=1.0`, `0.00653` vs `0.00147`, because a sub-threshold halo's PSF-correlated footprint boosts neighboring trial sites!), **we separate two distinct effects previously conflated**:
     1. **Single-halo multi-site footprint / look-elsewhere boost (`boost_vs_1site_net`):** Subhalo-only (`f_LOS=0`, $f_s\Sigma_{\rm sub}=0.008\,\mathrm{kpc}^{-2}$, note [2501.17362](https://arxiv.org/abs/2501.17362) Table 2 reports `0.0107` while Symphony is `~0.005–0.006`) gives **`+56.6%` (CDM)**, **`+28.9%` (`WDM_1e8`)**, and **`+8.5%` (`WDM_1e10`)**, closely tracking the magnitude and WDM falloff of O'Riordan ([2509.02660](https://arxiv.org/abs/2509.02660), Table 2: `+39% / +31% / +8%`, CNN detector at $f_{\rm sub}=10^{-2}$).
     2. **Genuine multi-halo collective superposition (`boost_vs_bank_single`):** Once compared apples-to-apples against the *exact* 258-site correlated-bank single-halo rate, the excess is strictly monotonic in both WDM cutoff and SIDM profile width: low-density subhalo-only (`f_LOS=0`: CDM `+16.8%±10.2%`, `WDM_1e8 -1.2%±9.7%`, `WDM_1e10 -10.0%±15.8%`), fiducial `f_LOS=3.0` (`~635` halos/lens: CDM **`+22.3%±5.7%`** at `N=2000`, **`+29.1%±4.4%`** at `N=4000`; `WDM_1e8 +19.0%±5.8%`; `WDM_1e10 +12.1%±8.6%`; `WDM_inf 0.0%`; **`SIDM_cored +48.3%±12.4%`** — widest footprints interfere constructively most!; `SIDM_f005 +31.7%±9.4%`; `SIDM_f020 +27.6%±6.6%`), and high-density `2×` norm (`~1,270` halos/lens: **`+43.1%±5.0%`**, `8.6σ`!).
   - **Exact unbinned `tNFW(tau=5)` superposition check (`10` draws, ~550 halos):** Median `Δθ_E = +0.00376"`, raw `median_rel_err = +5.2%`, post-macro-refit **`median_rel_err = -0.8%`** (IQR `[-2.7%, +2.3%]`, full range **`[-25.1%, +7.2%]`**).
   - **Hierarchical Poisson bias (`100` HST lenses, detections + non-detections):** Naive NFW single-perturber $P_{\rm det}$ biases $\hat f_{\rm sub}/f_{\rm true}$ to **`1.223`** (`+0.89σ`, `Δln L = 0.45`) on CDM, **`0.434`** (**`-3.66σ`**, `Δln L = 3.87`) on `SIDM_cored`, **`0.578`** (**`-2.40σ`**, `Δln L = 2.01`) on `SIDM_f005`, and **`1.173`** (`+0.70σ`, **total count-only cancellation trap!**) on `SIDM_f020`. The correlated-bank density-dependent single-perturber $P_{\rm det}$ eliminates the SIDM sign flip completely, leaving a uniform positive collective bias of **`1.223–1.483`** (`+0.79–1.03σ`) across all four models. Including `mu_null` (split 50/50) and using exact tracked collapsed fraction **`0.772`** inside `SIDM_f020`, **marked-Poisson slope classification** breaks the CDM-vs-`SIDM_f020` cancellation from `Δln L = 0.02` (count-only) to **`2.55 / 7.52 / 16.57 / 35.24`** for *assumed* slope-ID accuracy `p_id = 0.65 / 0.75 / 0.85 / 0.95`.

---

## 1. Methodology

- **Cosmology & profiles (`lens_physics.py`):** Flat $\Lambda$CDM ($H_0=70$, $\Omega_m=0.3$). Spherical-shell projection (Tekverk et al. 2026, [2610.31881](https://arxiv.org/abs/2610.31881), Eqs. 13–14) maps $\rho(r) = \rho_0 ((r^2+r_c^2)/r_s^2)^{-\gamma_{\rm 3D}/2}(1+r/r_s)^{-(3-\gamma_{\rm 3D})}(1+r^2/r_t^2)^{-1}$ to exact $(M_{\rm 2D}(<R), \Sigma(R), \Gamma_{\rm 2D}(R))$ across flat cores ($\gamma_{\rm 3D}=0, r_c=0.35 r_s$), exact tNFW ($\gamma_{\rm 3D}=1, r_c=0$), and core-collapsed cusps ($\gamma_{\rm 3D}\in[1.5,2.87]$). Target $\Gamma_{\rm 2D}(R_{\rm piv})$ matches to `< 0.001` over `[-1.75, -0.15]`.
- **Macro + regularized pixelized source (`selection_function.py`):** SIE + external shear + optional $m=3,4$ circular multipoles ($\psi_m = \frac{r\theta_E}{1-m^2}(a_m\cos m\phi + b_m\sin m\phi)$) + bilinear pixelized source with discrete curvature matrix $\lambda_s\mathbf{R}_s$ ($\lambda_s^*$ maximizes expected Gaussian log-evidence; `inf * 0` RuntimeWarning guarded). Schur projection gives $\mathbf{S}_{\rm eff}$ and exact $\Lambda=\Delta\mathbf{d}_p^T\mathbf{S}_{\rm eff}\Delta\mathbf{d}_p$, $V=\sigma_n^2\|\mathbf{S}_{\rm eff}\Delta\mathbf{d}_p\|^2$.
- **Mass-binned correlated-bank populations (`exp4_collective.py`, `population_models.py`):** Evolved PSHMF follows Gannon et al. (2025, [2501.17362](https://arxiv.org/abs/2501.17362), Eq. 6 & Table 2) with slope $\alpha_b=-1.94$ and **chosen midpoint** $f_s\Sigma_{\rm sub}=0.008\,\mathrm{kpc}^{-2}$ (between Symphony `~0.005–0.006` and Galacticus `0.0107 kpc^-2`); WDM suppression follows O'Riordan ([2509.02660](https://arxiv.org/abs/2509.02660), Eq. 1). Four logarithmic mass bins (`[10^6,10^7,10^8,10^9,10^10] M_sun`) use `tNFW(tau=5)` with Dutton & Macciò (2014) $c_{200}(M,z)$ and matched $r_s(M_{\rm bound}), r_t=5r_s$ for SIDM (`0.45×` cored, `2.8×` collapsed $M_{\rm 2D}$ multipliers). Antithetic noise draws (`10,000` paired) calibrate the `258`-site unit-variance NFW bank (`Δχ²_thr = 15.667` for `FPR = 1.00%`) and exact single-halo net excess `P_bank(pk) - fpr0`. All `boost` error bars use `500` paired bootstrap resamples over the exact `2,000` draws.

## 2. Analytic Verification & Numerical Convergence

| Check | Result |
|---|---|
| Analytic NFW $M_{\rm 2D}$ vs quadrature ($r_{\max}=2000\,\mathrm{kpc}$) | max rel err **`1.43e-6`** |
| Analytic tNFW (BMO09) $M_{\rm 2D}$ vs quadrature ($r_{\max}=500\,\mathrm{kpc}$) | max rel err **`2.04e-9`** |
| SIE ($q=0.8$) / multipole ($m=3,4$) div vs $2\kappa$ | max abs err **`9.83e-9`** / **`2.74e-10`** |
| Point-mass / SIS limit $\Gamma_{\rm 2D}(0.6\,\mathrm{kpc})$ | **`-1.9998`** / **`-1.0210`** |
| Schur-complement vs brute-force linear nuisance solve | rel err **`4.19e-15`** |
| Noise halving ($\sigma_n\to\sigma_n/2$, fixed $\lambda_s\sigma_n^2$): lin / nl | **`0.5009`** / **`0.4992`** |
| Zero source freedom ($\lambda_s\to\infty$) vs exact matched filter | rel err **`2.47e-16`** |
| Native-pixel vs oversampled-subpixel PSF convolution (rel $L_2$) | **`2.24e-3`** |
| 4-bin `tNFW(tau=5)` total mass vs exact (`25,960` halos) | ratio **`1.0298`** (old fixed: `5.113`) |
| Correlated-bank `P_bank(pk)-fpr0` vs 1-site `p1(pk)-p0` | `pk=0: 0/0`; `1: 0.00653/0.00147`; `2: 0.05077/0.02503`; `3: 0.22926/0.16892` |

**Convergence tables (production setting bolded; last row is one step beyond):**

| `n_sub` | NFW $M_{\rm 2D,low}$ | Coll. $M_{\rm 2D,low}$ | `psf_trunc` | ker | NFW $M_{\rm 2D,low}$ | `n_src` (`n_spix`) | $\lambda_s^*$ | NFW $M_{\rm 2D,low}$ | `n_quad` | $\Gamma_{\rm 2D}$ | Coll. $M_{\rm 2D,low}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `1.351e8` | `1.337e8` | 2.5σ | 7 | `1.483e8` | 16 (209) | 0.152 | `1.331e8` | 64 | `-1.5000142` | `1.2746408e8` |
| 2 | `1.374e8` | `1.230e8` | 3.5σ | 9 | `1.483e8` | 22 (348) | 0.282 | `1.409e8` | 128 | `-1.5000142` | `1.2746408e8` |
| **4** | **`1.483e8`** | **`1.275e8`** | **4.5σ** | **11** | **`1.483e8`** | **28 (509)** | **0.490** | **`1.483e8`** | **256** | **`-1.5000142`** | **`1.2746408e8`** |
| 6 | `1.488e8` | `1.269e8` | 6.0σ | 13 | `1.483e8` | 36 (773) | 0.845 | `1.500e8` | 512 | `-1.5000142` | `1.2746408e8` |

Max shift from production to one step beyond: **`0.46%`** (`n_sub`), **`<1e-6`** (`psf_trunc`), **`1.11%`** (`n_src`), **`<1e-12`** (`n_quad`). Exp 4 `CDM` mock convergence (`f_LOS=3`): `N_mock = 200, 500, 1000, 2000, 4000` gives `μ_sig = 0.226, 0.249, 0.231, 0.226, 0.249` and `boost_vs_bank = +8.7%±18.2%, +18.2%±11.7%, +23.4%±8.9%, +17.0%±6.1%, +29.1%±4.4%` (paired bootstrap SE scales cleanly as $N_{\rm mock}^{-1/2}$).

## 3. Selection Function, Sweeps, and Collective Results

![Selection function iso-detectability and nonlinear validation](fig_selection_validation.png)

### HST (`sie_shear_mult_p02`), JWST, and Euclid ($\Delta\chi^2=25$, arc peak `(-0.90", -0.26")`)

| $\Gamma_{\rm 2D}(0.6\,\mathrm{kpc})$ | $\gamma_{\rm 3D}$ | HST $M_{\rm 2D,low}$ | HST $M_{\rm tot,low}$ | JWST $M_{\rm 2D,low}$ | JWST $M_{\rm tot,low}$ | Euclid $M_{\rm 2D,low}$ | Euclid $M_{\rm tot,low}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `-0.15` | 0.00 | `9.51e7` | `8.52e9` | `3.50e7` | `3.14e9` | `1.54e8` | `1.38e10` |
| `-0.25` | 0.00 | `1.24e8` | `6.21e9` | `4.14e7` | `2.07e9` | `2.02e8` | `1.01e10` |
| `-0.40` | 0.40 | `1.41e8` | `3.78e9` | `4.40e7` | `1.18e9` | `2.56e8` | `6.85e9` |
| `-0.60` | 0.88 | `1.48e8` | `2.61e9` | `4.35e7` | `7.67e8` | `3.23e8` | `5.70e9` |
| `-0.85` | 1.37 | `1.49e8` | `1.62e9` | `4.10e7` | `4.45e8` | `4.10e8` | `4.45e9` |
| `-1.15` | 1.89 | `1.44e8` | `8.89e8` | `3.67e7` | `2.26e8` | `5.75e8` | `3.55e9` |
| `-1.45` | 2.36 | `1.31e8` | `4.51e8` | `3.13e7` | `1.08e8` | `8.73e8` | `3.01e9` |
| `-1.65` | 2.68 | `1.15e8` | `2.59e8` | `2.70e7` | `6.10e7` | `8.53e8` | `1.93e9` |
| `-1.75` | 2.87 | `1.05e8` | `1.90e8` | `2.45e7` | `4.41e7` | `7.95e8` | `1.43e9` |

(Full tables across all nuisance modes in [selection_gamma_sweep.csv](selection_gamma_sweep.csv); 2D maps in [sensitivity_maps_hst.npz](sensitivity_maps_hst.npz).)

- **Pivot-radius tilt (HST):** `0.2 kpc`: `2.23e7, 3.57e7, 7.28e7`; `0.6 kpc`: `1.12e8, 1.48e8, 1.27e8`; `1.0 kpc`: `1.97e8, 3.07e8, 1.72e8 M_sun` ($\Gamma_{\rm 2D}=-0.2,-0.6,-1.5$).
- **tNFW $c$-$M$ scatter ($M_{200}=10^9\,M_\odot$):** $-3\sigma$ ($c=5.79$) to $+3\sigma$ ($c=26.45$) raises $M_{\rm 2D}$ `3.23×` and $\Delta\chi^2$ **`10.1×`** (`1.46→14.73`, $P_{\rm det}(25): 0.000→0.074$).
- **Tidal truncation ($r_t/r_s\in\{1,2,5,10\}$):** $M_{\rm 2D,low}$ stays `1.44–1.49e8 M_sun`, while $M_{\rm tot,low}$ scales `4.97e8→2.13e9 M_sun`.

![Collective sub-threshold boost and hierarchical Poisson bias](fig_collective_bias.png)

### Collective-Perturber Results (`2,000` mocks/model, HST, `FPR = 1.00%`, $\Delta\chi^2_{\rm thr}=15.667$)

| Model | $\langle N_{\rm halo}\rangle$ | $P_{\rm det}^{\rm full}$ | $\mu_{\rm sig}^{\rm full}$ | $\mu_{\rm single}^{\rm bank}$ | $\mu_{\rm single}^{\rm 1site}$ | Boost vs bank | Boost vs 1-site | Boost vs bright |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `CDM` (`f_LOS=3`) | 635.0 | 0.228 | 0.2481 | 0.2028 | 0.1503 | `+22.3%±5.7%` | `+65.1%` | `+64.0%±7.8%` |
| `WDM_1e8` | 114.2 | 0.208 | 0.2231 | 0.1875 | 0.1458 | `+19.0%±5.8%` | `+53.0%` | `+57.2%±7.6%` |
| `WDM_1e10` | 12.7 | 0.105 | 0.1014 | 0.0905 | 0.0775 | `+12.1%±8.6%` | `+30.8%` | `+25.3%±5.0%` |
| `WDM_inf` ($10^{13}$) | 0.4 | 0.015 | 0.0046 | 0.0029 | 0.0025 | `0.0%` | — | — |
| `SIDM_cored` | 635.0 | 0.093 | 0.0881 | 0.0594 | 0.0154 | `+48.3%±12.4%` | `+472%` | `+566.6%±203.7%` |
| `SIDM_f005` | 635.7 | 0.119 | 0.1172 | 0.0890 | 0.0424 | `+31.7%±9.4%` | `+176%` | `+173.7%±30.8%` |
| `SIDM_f020` | 634.6 | 0.220 | 0.2378 | 0.1864 | 0.1324 | `+27.6%±6.6%` | `+79.6%` | `+97.1%±10.6%` |
| *Abl:* `CDM` (`f_LOS=0`) | 158.4 | 0.085 | 0.0782 | 0.0670 | 0.0500 | `+16.8%±10.2%` | `+56.6%` | — |
| *Abl:* `WDM_1e8` (`f_LOS=0`) | 28.5 | 0.068 | 0.0604 | 0.0611 | 0.0468 | `-1.2%±9.7%` | `+28.9%` | — |
| *Abl:* `WDM_1e10` (`f_LOS=0`) | 3.2 | 0.033 | 0.0230 | 0.0256 | 0.0212 | `-10.0%±15.8%` | `+8.5%` | — |
| *Abl:* `CDM` (`2× norm`) | 1269.5 | 0.436 | 0.5627 | 0.3931 | 0.2881 | `+43.1%±5.0%` | `+95.3%` | — |
| *Abl:* `CDM` (`0.1 λ*`) | 635.4 | 0.173 | 0.1793 | 0.1428 | 0.1015 | `+25.6%±7.6%` | `+76.7%` | — |

(O'Riordan [2509.02660](https://arxiv.org/abs/2509.02660) Table 2 values at `f_sub=1e-2`, subhalos only, CNN detector vs 1-site sensitivity map: `+39%` CDM, `+31%` $M_{\rm hm}=10^8$, `+8%` $10^{10}$. Note exact qualitative and order-of-magnitude match against our `boost_vs_1site` column, while our exact correlated-bank single-halo rate shows most of the apparent low-density boost is multi-site footprint spillover rather than multi-halo superposition.)

## 4. Weakest Steps & Remaining Open Work

- **Major Exp 4 caveat — single-plane LOS approximation:** Exp 4 treats the `75%` of halos that are LOS (`f_LOS=3.0`) via single-plane `eff_factor` scaling; in our own ray-aligned two-plane test (Sec. 2), exact two-plane $\Delta\chi^2$ differs by **`-40% to -45%`** for foreground planes ($z_p=0.15, 0.30$) and **`+15% to +127%`** for background planes ($z_p=0.80, 1.15$). Full multi-plane LOS ray-tracing over population realizations remains open.
- **Weakest modeling assumptions:** (i) SIDM $M_{\rm 2D}$ multipliers (`0.45×` cored, `2.8×` collapsed) are representative constants rather than distributions from converged gravothermal SIDM evolution (PC-015783); (ii) `p_id` in the marked-Poisson `CDM` vs `SIDM_f020` test is *assumed* (`0.65–0.95`), not measured from nonlinear slope recovery; (iii) `P_bank_lut` averages 20 representative sites using bin-2 profile shapes (exact site/bin lookup left for follow-up); (iv) `f_s Σ_sub = 0.008 kpc^-2` is a chosen midpoint between Symphony and Galacticus; (v) `258`-site linear matched filter replaces full nonlinear multi-perturber forward modeling (verified on 10 unbinned `tNFW(tau=5)` draws to `-0.8%` median post-macro-refit, range `[-25.1%, +7.2%]`).
- **Remaining open:** Real galaxy-lens sample calibration (diverse morphologies, lens-light subtraction, correlated noise, ALMA $uv$-plane likelihoods), full Bayesian evidence marginalization over $\lambda_s$ (eliminating the `+20%` curvature-penalty mass bias), and coupling to PC-015783 converged SIDM profiles.

## 5. Reproduction Commands & Files

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015784/run_experiments.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015784/extra_diagnostics.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015784/exp4_collective.py
python3 submission/PC-015784/plot_diagnostics.py
```

Note: `exp4_collective.py` supersedes `run_experiments.py`'s original Exp 4 block and updates `results_summary.json["exp4_collective"]`, `collective_summary.csv`, and `extra_diagnostics.json`. Runtime: `1430.7 s` (`run_experiments.py`, 4 cores) + `174.6 s` (`extra_diagnostics.py`) + `277.4 s` (`exp4_collective.py --reuse-sup`) + `<2 s` (`plot_diagnostics.py`).

## References (Opened Directly)
- Despali et al. (2022), MNRAS — [arXiv:2111.08718](https://arxiv.org/abs/2111.08718)
- O'Riordan, Despali, Vegetti, Lovell & Moliné (2023), MNRAS 521, 2342 — [arXiv:2211.15679](https://arxiv.org/abs/2211.15679)
- Gannon et al. (2025), PRD — [arXiv:2501.17362](https://arxiv.org/abs/2501.17362) (Eq. 6, Table 2)
- O'Riordan (2025/2026 v2), MNRAS — [arXiv:2509.02660](https://arxiv.org/abs/2509.02660) (Eqs. 1–2, Sec. 3.1, Table 2, Sec. 4.1)
- Kong, Nadler et al. (2025/2026 v2) — [arXiv:2510.01491](https://arxiv.org/abs/2510.01491) (Sec. II.1–II.2)
- Gilman et al. (2026) — [arXiv:2606.05277](https://arxiv.org/abs/2606.05277)
- Adam (2026), ApJ subm. — [arXiv:2608.18224](https://arxiv.org/abs/2608.18224) (Abstract, Sec. VII)
- Gilman et al. (2026 v2) — [arXiv:2609.35974](https://arxiv.org/abs/2609.35974)
- Treu (2026), RMP invited review — [arXiv:2610.19598](https://arxiv.org/pdf/2610.19598)
- Tekverk, Adams, Birrer, Essig & Gilman (2026 v2, Dec 15 2026) — [arXiv:2610.31881](https://arxiv.org/abs/2610.31881) (Sec. 2.5–2.6, Eqs. 13–14)
