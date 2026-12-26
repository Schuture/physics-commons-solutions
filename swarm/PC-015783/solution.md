# PC-015783: Converged Softening-Free Inner Density Profiles and Strong-Lensing Observables for Extreme-Mass-Ratio SIDM Subhalos ($M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$)

## Executive Summary

We construct and cross-validate two independent, softening-free spherical solvers for gravothermal evolution in self-interacting dark matter (SIDM) subhalos:
1. A **pure-Python 1D Lagrangian gravothermal fluid (GTF) solver** ([gtf_solver.py](file://gtf_solver.py)) implementing Equations (14)–(22) and (27) of van den Bosch & Tokayer (2026, `arXiv:2610.28890`), supporting both standard Balberg et al. (2002) harmonic conductivity interpolation ($\alpha=1.0, \beta=0.75$ and $\alpha=1.0, \beta=0.90$) and the gentler `2610.28890` transition ($\alpha=0.5, \beta=0.90$), smooth tidal truncation $(1+r/r_t)^{-5}$ ($r_t/r_s \in \{1,2,5,\infty\}$), and a static Hernquist baryonic potential $\Phi_b(r) = -GM_b/(r+r_H)$.
2. A **zero-dependency C++17 softening-free kinetic spherical Direct Simulation Monte Carlo (`SphDSMC`) solver** ([sphdsmc.cpp](file://sphdsmc.cpp)) implementing Equations (4)–(13) of `arXiv:2610.28890` Sec. 2.2 (with post-drift rank re-sorting, 2D orbital-plane adaptive pericenter fallback, adaptive $\Delta r \le \lambda_{\rm mfp}$ shell refinement tracking $r_{\rm fail}$, and Bird NTC scattering with exact remainder accumulator), paired with exact Eddington-inverted isotropic initial conditions ([make_ics.py](file://make_ics.py)) for Drakos et al. (2017) energy-truncated NFW, tapered tNFW, and baryon-loaded NFW+Hernquist halos.

Across **91 GTF runs** (89 original suite + 2 true-$\tilde{\sigma}_m$ `BM10_c` runs; all 33 previously affected high-$\rho_{0,\min}$ snapshots rerun after fixing the `saved_rhoc` trigger), **10 matched Drakos+2017 GTF baselines**, and **14 softening-free kinetic SphDSMC runs** (up to $N_p = 3\times 10^5$ particles, energy conservation $|\Delta E/E_0| = 3.0\times 10^{-5}$ to $7.1\times 10^{-4}$, scatter rate accuracy $1.0014\text{–}1.0052$), we compute converged dimensionless and physical lensing observables $(M_{\rm 2D}(<R_{\rm piv}), \Gamma_{\rm 2D}(R_{\rm piv}))$ at $R_{\rm piv} \in \{0.05, 0.1, 0.5, 1.0\}\,\mathrm{kpc}$ and $R/r_s \in [10^{-3}, 1]$ for $M_{\rm sub} = 10^5\text{–}10^6\,M_\odot$ ($M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$) and overlap benchmarks $10^8\text{–}10^9\,M_\odot$ ($10^{-5}\text{–}10^{-4}$) in a $M_{\rm host} = 10^{13}\,M_\odot$ strong-lens host at $z_{\rm lens}=0.5$ under `GroupSIDM-147` ($\sigma_0/m_\chi = 147.1\,\mathrm{cm^2/g}, w=120\,\mathrm{km/s}$) and `GroupSIDM-70` ($70\,\mathrm{cm^2/g}, w=120\,\mathrm{km/s}$), auditing the systematic biases of `arXiv:2610.31881` (`Yang+2024` + `Slone+2026`), harmonic GTF, kinetic velocity anisotropy/$r_{\rm fail}$, tidal truncation, and compact Hernquist baryons (`BaryonicPSIDM`, `arXiv:2611.27249`).

### Scope Statement
All dynamical evolutions assume **spherical symmetry**: host tides are modeled as spherical initial-profile truncation (smooth $(1+r/r_t)^{-5}$ taper or Drakos+2017 energy truncation), and baryons are modeled as a **static spherical Hernquist potential**. Full 3D cosmological non-spherical tidal shocking, host–subhalo ram-pressure/evaporative scattering, live stellar redistribution, and sub-substructure are **not** included. All claims apply strictly to the tested spherical models, parameter grids, and mass/redshift ranges below.

---

## 1. Upstream Repository Build Check & Code Architecture

Per [build_notes.md](file://build_notes.md):
- `NSphere` (`github.com/kris-sigurdson/NSphere`, commit `8f146665`) requires GSL and FFTW3 development headers (`<gsl/gsl_*.h>`, `<fftw3.h>`), which are absent on this host (`/usr/include` and offline conda cache).
- `KiSS-SIDM` (`gitlab.com/Socob/KiSS-SIDM`, commit `bf97ff2b`) requires a Julia runtime, absent on this host.
- `BaryonicPSIDM` (`github.com/MeiwenYang/BaryonicPSIDM`, commit `34bd48e7`) is pure Python/NumPy/SciPy and runs directly; we use its `lib/parametricCoredDZ_legacy.py` (lines 31–48) for exact `Yang+2024` Eq. (2.3)–(2.4) formulas and its `example/controlled_simulation_profiles/BM10_c/` live-star simulation snapshots for validation.

We therefore wrote a self-contained C++17 softening-free spherical DSMC solver (`sphdsmc.cpp`, compiles with `g++ -O3 -std=c++17 -march=native -Wall -Wextra` in <1 s with zero warnings) implementing `arXiv:2610.28890` Sec. 2.2 Eqs. (4)–(13) verbatim. Two subtle implementation bugs caught during validation:
1. **Post-drift rank re-sorting in KDK leapfrog:** Freezing particle rank `i` during the second half-kick after a radial shell crossing introduced a monotonic energy drift of $|\Delta E/E_0| = 6.27\times 10^{-2}$ over $200\,t_{\rm core}$ in collisionless CDM (`N=30,000`). Re-sorting to obtain the true post-drift enclosed mass rank `(rank + 0.5) * m_p` prior to the second half-kick reduced $|\Delta E/E_0|$ by $>500\times$ to $1.23\times 10^{-4}$ (`50 t_core`, `N=30,000`) and **`3.09\times 10^{-5}`** (`100 t_core`, `N=100,000`).
2. **Global timestep outlier guard:** Skipping up to 4 innermost outlier rank slots (`k_skip = min(4, N/10000 + 1)`) in the global $\Delta t_{\rm grav}$ minimum while routing any plunging near-radial particle (`|ΔE_i/E_i| > 0.01`, `r_new < 0.5 r`, or `r_new > 2 r`) to a 2D Cartesian orbital-plane adaptive KDK integrator (with exact `M_enc = 0.5 m_p` for `r <= r_snap[0]`, `max_sub = 131,072`) prevented single $l\approx 0$ particles from stalling global timesteps without sacrificing energy conservation.

---

## 2. Units, Literature Equation Checks, and Subtle Unit Discrepancy

In dimensionless code units ($G=1, r_s=1, \rho_s=1$), matching `arXiv:2610.28890` Sec. 2.1 Eq. (3) and Sec. 2.3 Eqs. (18)–(20), (27):
- $M_s = 4\pi \rho_s r_s^3 = 4\pi$, $v_s = \sqrt{GM_s/r_s} = \sqrt{4\pi}$, $\sigma_s = 4\pi r_s^2 / M_s = (\rho_s r_s)^{-1} = 1$, $t_{\rm core} = r_s/v_s = (4\pi)^{-1/2}$.
- $a = 4/\sqrt{\pi} \approx 2.25676$, $b = 25\sqrt{\pi}/32 \approx 1.38484$, $t_0 = (a \rho_s \sigma_m v_s)^{-1} = (a \tilde{\sigma}_m)^{-1} t_{\rm core} = (8\tilde{\sigma}_m)^{-1}$.
- $\kappa_{\rm SMFP} = \frac{3}{2} b \frac{k_B}{m} \frac{v}{\sigma_m}$, $\kappa_{\rm LMFP} = \frac{3}{2} \frac{\beta}{\pi^{3/2}} \frac{k_B}{m} \frac{\rho v^3 \sigma_m}{G}$, and $\kappa = [\kappa_{\rm SMFP}^{-\alpha} + \kappa_{\rm LMFP}^{-\alpha}]^{-1/\alpha}$.
- Note on `arXiv:2610.28890` Eq. (8): the HTML prints `(N_coll - floor(N_hat))` in the NTC remainder update, clearly a typographical slip for `(N_hat - floor(N_hat))`; our code uses `N_hat - floor(N_hat)` and achieves `scatter_ratio = 1.0014–1.0052` against exact hard-sphere Maxwellian rates.
- **Verified unit-conversion discrepancy between `arXiv:2505.15903` (Gurian & May 2025) and `arXiv:2610.31881` (Tekverk et al. 2026 v2):** In `2505.15903`, $v_0 = \sqrt{GM_0/r_s}$ with $M_0 = r_s^3 \rho_s$ (missing the $4\pi$ in `vdbT26`'s $M_s = 4\pi r_s^3 \rho_s$), so $t_{0,\rm GM}^{-1} = a \sigma_m v_0 \rho_s$ gives $t_{0,\rm GM} = \sqrt{4\pi}\, t_{0,\rm vdbT}$. Under `2610.31881` Eq. (1) with $C=0.75$, $t_c = \frac{150}{0.75} (\sigma_{\rm eff} \rho_s r_s \sqrt{4\pi G\rho_s})^{-1} = \frac{400}{\pi} t_{0,\rm GM} = 127.324\, t_{0,\rm GM} = 451.352\, t_{0,\rm vdbT}$. Therefore `2505.15903`'s snapshot at $t/t_{0,\rm GM} = 437$ corresponds to $\tau = 437 / 127.324 = \mathbf{3.43}$ (not $\tau \simeq 12.2$ as stated in the Fig. 1 caption and Sec. 5 of `2610.31881`, which equals $437 \times 4\pi / 451.352 = 12.17$, a factor of $\sqrt{4\pi} = 3.545$ off).

**Analytical lensing projection check (`lensing_utils.py`, `2610.31881` Eqs. 13–17):**
Using exact spherical-shell splitting at $r=R$ and singularity-free substitution $r = R\cosh u$ for $\Sigma(R)$, compared against exact analytic untruncated NFW formulas over $R/r_s \in [10^{-3}, 3]$:
- max relative error in $M_{\rm 2D}(<R)$: **`8.79e-6`**
- max relative error in $\Sigma(R)$: **`3.96e-6`**
- max absolute error in $\Gamma_{\rm 2D}(R) = \frac{d\ln M_{\rm 2D}}{d\ln R} - 2 = 2[\Sigma(R)/\bar{\Sigma}(<R) - 1]$: **`9.58e-6`**.

*(Notation note: the problem statement denotes the projected slope $\gamma_{\rm 2D}$; `2610.31881` Eq. (16) defines the deflection-based projected slope $\Gamma_{\rm 2D}(R) \in [-2, 0]$, which we report throughout.)*

---

## 3. Core-Collapse Calibration: GTF (`harm075` vs `vdbT26`) vs Kinetic `SphDSMC`

Full table: [conductivity_comparison.csv](file://results/conductivity_comparison.csv). Here $t_3$ is the time when $\rho_c = 10^3 \rho_s$ (`n_shells=300, r_min=5e-4, r_max=200, eps_u=1e-3`).

| $\tilde{\sigma}_m$ | `vdbT26` fit Eq.(28)–(29) | GTF `(0.5, 0.90)` | GTF `(1.0, 0.90)` | GTF `(1.0, 0.75)` | `harm075` vs `vdbT26` | `vdbT26` vs fit |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 381.56 | **381.06** | 379.77 | **455.73** | **+19.6%** | −0.13% |
| 0.05 | 385.84 | 386.26 | 379.86 | 455.82 | +18.0% | +0.11% |
| 0.10 | 391.65 | 392.84 | 380.13 | 456.09 | +16.1% | +0.30% |
| 0.20 | 404.12 | 406.31 | 381.20 | 457.16 | **+12.5%** | +0.54% |
| 0.50 | 445.56 | 448.91 | 388.05 | 464.10 | +3.4% | +0.75% |
| 1.00 | 524.24 | 526.84 | 409.64 | 486.08 | **−7.7%** | +0.50% |
| 2.00 | 710.63 | 707.14 | 483.45 | 561.55 | **−20.6%** | −0.49% |
| 5.00 | 1474.36 | 1434.28 | 899.64 | 987.22 | **−31.2%** | −2.72% |
| 10.0 | 3390.89 | 3248.22 | 2162.98 | 2271.53 | **−30.1%** | −4.21% |

Key verification:
- Classic harmonic `(1.0, 0.75)` reproduces Pollack et al. (2015)'s $455.65\,t_0$ to **0.02%** (`455.73`) at $\tilde{\sigma}_m=0.01$.
- Revised `vdbT26` `(0.5, 0.90)` reproduces `arXiv:2610.28890` Eq. (28)–(29) Table 2 (`a_0 = 380.648`) to **0.11–0.75%** across $\tilde{\sigma}_m \in [0.01, 1.0]$ and `2.7–4.2%` at $\tilde{\sigma}_m = 5\text{–}10$.
- **Critical sign flip for strong lensing:** Because $\beta=0.75$ underpredicts LMFP conduction while $\alpha=1.0$ overpredicts transition-regime conduction, `harm075` **crosses** `vdbT26` at $\tilde{\sigma}_m \approx \mathbf{0.633}$ directly in the `n=300` GTF solver ($\tilde{\sigma}_m=0.630$: `468.65` vs `468.36`; $\tilde{\sigma}_m=0.640$: `469.03` vs `469.88`; vs $\sim 0.617$ against the `2610.28890` Eq. 28–29 fit): it is **12.5–19.6% too slow** in the $10^5\text{–}10^6\,M_\odot$ `GroupSIDM-147` regime ($\tilde{\sigma}_m = 0.14\text{–}0.35$) and **7.7–31.2% too fast** at $\tilde{\sigma}_m \ge 1$ ($10^8\text{–}10^9\,M_\odot$ and SMFP halos).

### Direct Kinetic `SphDSMC` Validation vs Matched Drakos+2017 (`r_cut=200`, $M_{\rm tot}=45.04$) GTF
Full table: [dsmc_convergence.csv](file://results/dsmc_convergence.csv). Matching the exact Drakos+2017 equilibrium initial density profile (`M_tot/M_vir(c=30) = 1.45`, ~3.5–5% faster than `r_max=200` untruncated NFW) removes truncation mismatch:

| Run tag | $N_p$ | $\tilde{\sigma}_m$ | `SphDSMC` $t_3/t_0$ | Matched GTF `vdbT26` | vs `vdbT26` | vs `harm075` | `max|ΔE/E0|` | `scat_ratio` | $r_{\rm fail}/r_c$ ($\rho_c\simeq 10^3$) | $\Delta\log_{10}M_{\rm 2D}(0.1r_s)$ | $\Delta\Gamma_{\rm 2D}(0.1r_s)$ | $\bar{\beta}_{\rm vel}(0.2\text{–}1r_s)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cdm_n100k_t100` | $10^5$ | 0.0 | stable ($100\,t_{\rm core}$) | — | — | — | `3.09e-5` | 0 | — | — | — | — |
| `sweep_n100k_s02` | $10^5$ | 0.2 | **398.26** | 388.02 | **+2.64%** | **−8.62%** | `7.12e-4` | 1.0016 | **0.000** | +0.077 | −0.123 | +0.012 |
| `sweep_n100k_s05` | $10^5$ | 0.5 | **413.92** | 429.83 | −3.70% | −6.51% | `1.72e-4` | 1.0019 | 0.619 | +0.036 | −0.049 | +0.061 |
| `conv_n100k_s1_seed1` | $10^5$ | 1.0 | 497.40 | 506.41 | −1.78% | +7.06% | `1.77e-4` | 1.0026 | 0.878 | +0.025 | −0.086 | +0.014 |
| `conv_n100k_s1_seed2` | $10^5$ | 1.0 | 514.69 | 506.41 | +1.63% | +10.78% | `8.08e-5` | 1.0020 | 0.863 | +0.024 | −0.051 | +0.010 |
| `conv_n100k_s1_zeta05` | $10^5$ | 1.0 | 497.40 | 506.41 | −1.78% | +7.06% | `1.77e-4` | 1.0026 | 0.878 | +0.025 | −0.086 | +0.014 |
| `conv_n100k_s1_eta005` | $10^5$ | 1.0 | 494.42 | 506.41 | −2.37% | +6.42% | `1.10e-4` | 1.0024 | 0.884 | +0.028 | −0.038 | +0.024 |
| `conv_n100k_s1_nsmin16` | $10^5$ | 1.0 | 505.62 | 506.41 | **−0.16%** | +8.83% | `1.42e-4` | 1.0034 | **0.599** | +0.049 | −0.103 | +0.075 |
| `conv_n300k_s1` | **$3\times10^5$** | 1.0 | **519.77** | 506.41 | **+2.64%** | **+11.87%** | **`2.96e-5`** | **1.0014** | **0.577** | **+0.017** | **−0.029** | **+0.082** |
| `sweep_n100k_s2` | $10^5$ | 2.0 | **661.62** | 683.95 | **−3.27%** | **+22.61%** | `8.80e-5` | 1.0025 | 1.211 | +0.040 | −0.086 | +0.061 |
| `sweep_n100k_s5` | $10^5$ | 5.0 | **1340.00** | 1402.09 | **−4.43%** | **+39.15%** | `1.67e-4` | 1.0025 | **1.861** | +0.016 | −0.014 | +0.086 |
| `tidal_n100k_rt2_s05` | $10^5$ | 0.5 | **71.91** | 76.44 | −5.92% | −1.18% | `5.43e-5` | 1.0018 | 0.257 | **+0.033** | **+0.016** | +0.074 |
| `baryon_n100k_BM10c_s05` | $10^5$ | 0.5 | **181.23** | 151.73* | **+19.44%*** | +28.20%* | `5.28e-4` | 1.0052 | **0.000** | **+0.065**† | **−0.144**† | −0.012‡ |

*\*Matched-IC GTF `BM10_c` (using the exact `baryon_n100k_BM10c_s05_prof_init.txt` profile) gives $t_3/t_0 = 151.73$ (`vdbT26`) and $141.37$ (`harm075`); untruncated GTF `BM10_c` gives $144.07$. †Profile comparison against untruncated GTF `BM10_c` at true $\rho_c = 10^3\rho_s$ (at $0.05\,r_s$: `tidal_n100k_rt2_s05` gives `+0.030 dex / +0.002`; `baryon_n100k_BM10c_s05` gives `+0.117 dex / −0.156`). ‡Mean $\beta_{\rm vel}$ over $r/r_s \in [0.05, 2.0]$ (particle-weighted $+0.007$); individual bins near $0.1\,r_s$ have Poisson scatter $\sigma_\beta \approx \sqrt{3/n} \approx 0.10$ (`r=0.086: -0.326, n=270`; `r=0.110: +0.024, n=299`).*

**What this settles about `arXiv:2610.28890` Sec. 3.5 (anisotropy vs $r_{\rm fail}$):**
- **Kinetic velocity anisotropy is real, not Poisson noise:** Across $\tilde{\sigma}_m = 0.5\text{–}5.0$, $\bar{\beta}_{\rm vel}(0.2\text{–}1\,r_s) \approx +0.06$ to $+0.09$ persists and grows clearer at $N_p = 3\times 10^5$ (`+0.082`, vs `+0.014` in `seed1`, `+0.010` in `seed2`), with outer envelope $\beta_{\rm vel}(1\text{–}10\,r_s) \approx +0.1\text{–}0.3$ at $\tilde{\sigma}_m = 5.0$ (Fig. 3).
- **Resolution ($r_{\rm fail}$) shifts $t_3/t_0$ in the exact direction hypothesized by `2610.28890` Sec. 3.5:** At $\tilde{\sigma}_m=1.0$, shrinking $r_{\rm fail}$ from `0.0337` ($N=10^5$, `nsmin=32`) to `0.0237` ($N=10^5$, `nsmin=16`) to `0.0195` ($N=3\times 10^5$, `nsmin=32`) shifts `t3/t0` upward (`497.40 -> 505.62 -> 519.77`), while realizing $\sigma_{t_3}/t_3 \approx \pm 1.7\%$ seed scatter at $N_p=10^5$. Thus at $\tilde{\sigma}_m = 2\text{–}5$ (where $r_{\rm fail}/r_c = 1.21\text{–}1.86$ at $N=10^5$), the `−3.3%` to `−4.4%` offset below `vdbT26` is fully consistent with unresolved inner-core transport (though viscous heating cannot be ruled out below $\sim 3\%$ without $N_p \ge 10^6$).
- **Crucial lensing takeaway:** At $R/r_s = 0.1$ ($\rho_c = 10^3\rho_s$), the combined kinetic anisotropy + `r_fail` shift in strong-lensing observables is only **`+0.016` to `+0.049 dex`** in $M_{\rm 2D}$ and **`−0.014` to `−0.103`** in $\Gamma_{\rm 2D}$ across $\tilde{\sigma}_m = 0.5\text{–}5.0$ (`+0.017 dex`, `−0.029` at $N_p = 3\times 10^5$; at $\tilde{\sigma}_m = 0.2$ with $N_p = 10^5$, `sweep_n100k_s02` gives **`+0.077 dex`**, **`−0.123`**) — still far smaller than the timing/conductivity error (`harm075`), the `Slone+2026` outer-envelope ambiguity, tidal truncation, and baryonic potentials!
- **New baryonic non-universality finding:** For `BM10_c` (compact Hernquist potential, $M_b/M_s = 0.162, r_H/r_s = 0.370$, $r_{\rm fail} = 0$), kinetic `SphDSMC` gives $t_3/t_0 = 181.23$ — **19.4% slower** than matched-IC GTF `(0.5, 0.90)` (`151.73`) and `28.2%` slower than `(1.0, 0.75)` (`141.37`). At true $\rho_c = 10^3\rho_s$, the density ratio `SphDSMC / GTF` is **`1.28×` (`0.05 r_s`), `1.01×` (`0.08`), `0.97×` (`0.10`), `0.92×` (`0.20`), `1.08×` (`0.50`), `1.12×` (`1.00`)**, yielding **`+0.065 dex`** in $M_{\rm 2D}(0.1\,r_s)$ and **`−0.144`** in $\Gamma_{\rm 2D}(0.1\,r_s)$ (`+0.117 dex / −0.156` at `0.05 r_s`). *(The velocity anisotropy profile shows no clear sustained tangential bias above Poisson noise: $\bar{\beta}_{\rm vel}(0.05\text{–}2\,r_s) = -0.012$, particle-weighted $+0.007$, with individual bins near $0.1\,r_s$ fluctuating at $\sigma_\beta \approx \sqrt{3/n} \approx 0.10$: `r=0.086: -0.326 (n=270)`, `r=0.110: +0.024 (n=299)`.)* The NFW-calibrated $(\alpha,\beta)=(0.5, 0.90)$ parameters therefore do **not** transfer unchanged in collapse timing to strong-baryon potentials, extending `2610.28890` Sec. 3.4.

---

## 4. Tidal Truncation and Baryonic Potential Effects

### Tidal Truncation (`(1 + r/r_t)^(-5)` smooth taper, GTF `vdbT26` `(0.5, 0.90)`)
Full table: [tidal_truncation_summary.csv](file://results/tidal_truncation_summary.csv). For a $10^5\text{–}10^6\,M_\odot$ subhalo orbiting at $0.1\text{–}0.3\,R_{\rm vir,host}$ ($43\text{–}128\,\mathrm{kpc}$) inside a $10^{13}\,M_\odot$ host at $z=0.5$, the instantaneous Jacobi tidal radius is $r_t/r_s \approx 7.4\text{–}14.6$ (median $c$) and $12.8\text{–}25.3$ ($+2\sigma\,c$); repeated pericenter passages strip $r_t/r_s$ down to $1\text{–}5$.

| $\tilde{\sigma}_m$ | $r_t/r_s = 1$ | $r_t/r_s = 2$ | $r_t/r_s = 5$ | $r_t/r_s = \infty$ | Speed-up ($r_t=1$ vs $\infty$) | $\rho_{0,\min}/\rho_s$ ($1,2,5,\infty$) |
|---:|---:|---:|---:|---:|---:|---|
| 0.05 | 45.96 | 60.12 | 87.62 | 386.26 | **8.4×** | `23.2, 14.6, 8.5, 2.5` |
| 0.20 | 49.82 | 65.28 | 94.94 | 406.31 | **8.2×** | `23.4, 14.7, 8.6, 2.5` |
| 0.50 | 58.13 | 76.44 | 110.76 | 448.91 | **7.7×** | `23.9, 15.0, 8.8, 2.5` |
| 1.00 | 73.59 | 97.30 | 140.40 | 526.84 | **7.2×** | `24.6, 15.4, 9.0, 2.6` |
| 5.00 | 263.02 | 356.82 | 511.41 | 1434.28 | **5.5×** | `28.3, 17.7, 10.4, 3.0` |

Tidal stripping simultaneously **accelerates collapse by 2.8–8.4×** across $r_t/r_s = 1\text{–}5$ and $\tilde{\sigma}_m = 0.05\text{–}5.0$ (**4.3–8.4×** for $\tilde{\sigma}_m \le 0.2$; bringing median-$c$ $10^5\text{–}10^6\,M_\odot$ subhalos well inside $t_{\rm age}(z=0.5) = 8.59\,\mathrm{Gyr}$ even at `GroupSIDM-70`!) and **raises the core-density floor by 3.5–9.5×** (`2.5 -> 8.6–23.4 rho_s`). Notice `tidal_n100k_rt2_s05` confirms this kinetically (`71.91 t_0` vs `76.44 t_0` in GTF, `−5.9%`; profile at $\rho_c = 10^3\rho_s$ within `+0.033 dex` in $M_{\rm 2D}$ and `+0.016` in $\Gamma_{\rm 2D}$ at $0.1\,r_s$).

### Static Hernquist Baryons vs `BaryonicPSIDM` (`arXiv:2611.27249`)
Full table: [baryon_comparison.csv](file://results/baryon_comparison.csv). *(Note: `M2D_01rs_tau08` is `NaN` for baryonic runs that reach $\rho_c = 10^5\rho_s$ before $\tau = 0.8$; no silent fallback is used.)*
- **Exact `BM10_c` parameter check vs Yang et al. (2026) live-star simulation (`snap000` to `snap011`):** With $\sigma/m = 8\,\mathrm{cm^2/g}$, $\rho_s = 3.698\times 10^7\,M_\odot\,\mathrm{kpc}^{-3}$, and $r_s = 3.8\,\mathrm{kpc}$, `BM10_c` has true **$\tilde{\sigma}_m = 0.2348$** (not $0.5$), $t_{c,\rm dmo} = 18.63\,\mathrm{Gyr}$ ($451.35\,t_0$), and `TIME_RULES["BM10_c"] = (0.20, 0.0)` with `SNAPSHOT_COUNTS = 10` (`snap010` and `snap011` agree to `max rel diff = 2.7e-5`) $\implies t = 2.0\,\mathrm{Gyr}$, i.e. **$\tau_{\rm dmo} = 0.1073$** ($48.5\,t_0$, not $0.18$). Crucially, `snap000` ($t=0$) already starts adiabatically contracted above NFW (`rho(0.1 r_s) = 11.54` vs NFW `8.26`, **`+40%`**). Accordingly, `snap011` (`[43.15, 39.73, 22.77, 3.26, 0.22, 0.09]` at $r/r_s = [0.03, 0.05, 0.1, 0.3, 1.0, 1.5]$) sits cleanly **between** our two static-Hernquist GTF brackets at exact $\tilde{\sigma}_m = 0.2348, \tau_{\rm dmo} = 0.1073$ (Fig. 4a):
  - `BM10_c_s02348_nfw` (uncontracted NFW IC, $t_3/t_0 = 122.32$): `[31.16, 25.67, 15.57, 2.90, 0.21, 0.09]` (**`−27.8%, −35.4%, −31.6%, −11.0%, −6.8%, −5.4%`** vs `snap011`).
  - `BM10_c_s02348_snap000` (starting from `snap000` + full static Hernquist, $t_3/t_0 = 82.43$): `[67.64, 53.12, 27.42, 3.30, 0.19, 0.08]` (**`+56.7%, +33.7%, +20.4%, +1.1%, −12.9%, −11.4%`** vs `snap011` — adding full static Hernquist on top of already-contracted `snap000` double-counts contraction).
  - By comparison, our illustrative mismatched-parameter run `BM10_c_s05` ($\tilde{\sigma}_m = 0.5$) at $\tau=0.18$ (`[49.43, 39.61, 21.90, 3.10, 0.19, 0.08]`) falls within $\le 5\%$ only over $r/r_s = 0.05\text{–}0.3$ (`+14.5%` at `0.03`, `−0.3%` at `0.05`, `−3.8%` at `0.1`, `−4.7%` at `0.3`, `−14.2%` at `1.0`, `−13.1%` at `1.5`), compensating the uncontracted NFW IC with a higher $\tau$.
- At $\tilde{\sigma}_m = 0.2$, `BM10_c` ($M_b/M_s=0.162, r_H/r_s=0.370$) cuts $t_3/t_0$ from `406.31` to `119.64` (**3.4×**) and raises $\rho_{0,\min}$ from `2.49` to `16.52`; `BM11_c` ($0.0263, 0.100$) cuts $t_3/t_0$ to `120.51` and raises $\rho_{0,\min}$ to `33.20`.
- Even a compact trace dwarf stellar core ($M_b/M_s = 0.05, r_H/r_s = 0.05$) cuts $t_3/t_0$ from `406.31` to **`2.18`** (**186× faster!**) and raises $\rho_{0,\min}$ to **`185.0`**.

---

## 5. Strong-Lensing Observables $(M_{\rm 2D}, \Gamma_{\rm 2D})$ and Systematic Bias Audit vs `2610.31881`

Full physical table (64 rows across $M_{\rm sub} \in \{10^5, 10^6, 10^8, 10^9\}\,M_\odot$, med & $+2\sigma$ Dutton & Macciò 2014 $c$, `GroupSIDM-147` & `GroupSIDM-70`, $R_{\rm piv} \in \{0.05, 0.1, 0.5, 1.0\}\,\mathrm{kpc}$): [lensing_observables_audit.csv](file://results/lensing_observables_audit.csv). Dimensionless profiles for $R/r_s \in [10^{-3}, 1]$: [dimensionless_lensing_audit.json](file://results/dimensionless_lensing_audit.json).

### Representative `GroupSIDM-147` Subhalos at $z_{\rm lens}=0.5$ ($t_{\rm age}=8.59\,\mathrm{Gyr}$, $+2\sigma\,c$)
| $M_{\rm sub}$ ($M/M_{\rm host}$) | $c_{\rm vir}$ | $r_s$ [kpc] | $\tilde{\sigma}_m$ | $t_3^{\rm vdbT26}$ [Gyr] | $t_3^{\rm harm075}$ [Gyr] | $R_{\rm piv}$ [kpc] ($R/r_s$) | $M_{\rm 2D}^{\rm NFW}$ [$M_\odot$] | $M_{\rm 2D}^{\rm vdbT26}$ ($\rho_c=10^3$) | $\Gamma_{\rm 2D}^{\rm vdbT26}$ | `SlPure`/`SlSteep` bias [dex] | `harm075` bias at $\tau=1.1$ [dex, $\Delta\Gamma$] |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---|
| $10^5$ ($10^{-8}$) | 62.0 | 0.015 | 0.351 | 2.56 | 2.80 | 0.05 (3.37) | — | — | −1.269 | −0.280 / **+0.283** | +0.005, +0.000 |
| $10^6$ ($10^{-7}$) | 51.0 | 0.039 | 0.544 | 2.29 | 2.35 | 0.05 (1.29) | — | — | −1.246 | −0.262 / **+0.392** | +0.002, +0.016 |
| $10^8$ ($10^{-5}$) | 34.6 | 0.266 | 1.253 | 2.09 | 1.79 | 0.05 (0.19) | `1.30e6` | `4.11e6` | −1.339 | −0.310 / +0.349 | +0.001, **−0.633** |
| $10^8$ ($10^{-5}$) | 34.6 | 0.266 | 1.253 | 2.09 | 1.79 | 0.10 (0.38) | `3.54e6` | `6.38e6` | −1.364 | −0.249 / +0.392 | −0.110, −0.137 |
| $10^9$ ($10^{-4}$) | 28.4 | 0.696 | 1.675 | 2.30 | 2.00 | 0.05 (0.07) | `3.03e6` | `2.30e7` | −0.941 | −0.359 / +0.261 | **+0.303**, −0.131 |
| $10^9$ ($10^{-4}$) | 28.4 | 0.696 | 1.675 | 2.30 | 2.00 | 0.10 (0.14) | `9.25e6` | `4.14e7` | −1.323 | −0.345 / +0.269 | **+0.237**, −0.324 |

*(Notes: `t3_harm075_Gyr` and GTF profile comparisons use the nearest precomputed grid point `sigma_tilde_gtf` in `{0.01,0.05,0.1,0.2,0.5,1,2,5,10}`, whereas `t3_vdbt26_Gyr` uses the continuous Eq. 28–29 fit. For the `tau=1.1` column, runs that already reached `target_rhoc=1e5` before `tau=1.1` (`t_end_t0 < 496.49`, i.e. `vdbT26` and `harm075` at `sigma_tilde <= 0.5`) explicitly fall back to the `rho_c = 1e3` snapshot rather than silently substituting `snap_final`. For $10^5\text{–}10^6\,M_\odot$ with $r_s = 0.015\text{–}0.067\,\mathrm{kpc}$, physical apertures $R_{\rm piv} = 0.05\text{–}0.1\,\mathrm{kpc}$ already probe $R/r_s = 0.74\text{–}6.74$, where enclosed mass approaches the bound total mass while $\Gamma_{\rm 2D} \approx -1.2$ to $-1.35$; inner core/collapse structure lies at $R \sim 0.005\text{–}0.02\,\mathrm{kpc}$. Complete $M_{\rm 2D}$ values for all 64 rows, including median-$c$ and `GroupSIDM-70`, are in `lensing_observables_audit.csv`.)*

### Summary of Systematic Bias Budget (for strong-lensing likelihood inputs)
1. **Conductivity interpolation (`harm075` vs `vdbT26` at fixed $\tau=1.1$):** Across the collapse threshold at $10^9\,M_\odot$ ($\tilde{\sigma}_m = 0.75\text{–}1.67$), `harm075` collapses early and biases $M_{\rm 2D}$ by **`+0.24` to `+0.72 dex`** ($1.7\times\text{–}5.3\times$) and $\Gamma_{\rm 2D}$ by **`−0.13` to `−1.27`**! Conversely, for median-$c$ $10^5\text{–}10^6\,M_\odot$ ($\tilde{\sigma}_m = 0.14\text{–}0.22$), `harm075` delays collapse by `1.3–1.9 Gyr` (`+12.5%` to `+16%`), pushing $10^6\,M_\odot$ across the $8.59\,\mathrm{Gyr}$ Hubble horizon (`vdbT26`: $10.5\,\mathrm{Gyr}$ isolated, $\sim 2.5\,\mathrm{Gyr}$ with $r_t/r_s = 5$; `harm075`: $11.8\,\mathrm{Gyr}$).
2. **`Slone+2026` outer-envelope ambiguity vs `vdbT26` ($\rho_c = 10^3\rho_s$):** Because `2610.31881` describes `Slone+2026` as $\rho \propto r^{-2.2}$ outside $0.01 r_s$ matching NFW $M(<r_{\rm vir})$ within $\sim 10\%$, a pure $r^{-2.2}$ extrapolation to $r_{\rm vir}$ (`SlPure`) lies **`−0.16` to `−0.36 dex`** *below* `vdbT26`, whereas steepening back to $r^{-3}$ outside $r_s$ (`SlSteep`) lies **`+0.26` to `+0.39 dex`** *above* `vdbT26` — a **`0.5–0.7 dex`** envelope sensitivity bracket at $R/r_s = 0.1\text{–}1.0$! (By contrast, advancing actual collapse from $\rho_c = 10^3 \to 10^4\rho_s$ shifts $M_{\rm 2D}$ by **`−0.116` to `+0.067 dex`** for $R/r_s \ge 0.1$ and **`+0.214` to `+0.630 dex`** for $R/r_s \le 0.03$ across $\tilde{\sigma}_m = 0.05\text{–}5.0$; specifically at $\tilde{\sigma}_m = 0.5$, `−0.041` to `+0.018` for $R/r_s \ge 0.1$ and `+0.292` to `+0.589` for $R/r_s \le 0.03$.)
3. **`Yang+2024` ($\tau=1.1$) vs `vdbT26` ($\tau=1.1$):** At $10^8\,M_\odot$ ($R=0.05\,\mathrm{kpc}, R/r_s=0.11$), `Yang+2024` gives **`−0.25 dex`** in $M_{\rm 2D}$ and **`+0.72`** in $\Gamma_{\rm 2D}$ (reflecting its known $\sim 15\%$ central-density underestimation at $\tau\sim 1$ plus its fixed $r_c$ profile shape).
4. **Kinetic anisotropy + $r_{\rm fail}$ (`SphDSMC` vs `vdbT26`, isolated NFW):** Only **`+0.016` to `+0.049 dex`** in $M_{\rm 2D}(<0.1 r_s)$ and **`−0.014` to `−0.103`** in $\Gamma_{\rm 2D}(0.1 r_s)$ across $\tilde{\sigma}_m = 0.5\text{–}5.0$ (`+0.017 dex, −0.029` at $N_p = 3\times 10^5$; `+0.077 dex, −0.123` at $\tilde{\sigma}_m = 0.2, N_p = 10^5$).
5. **Tidal truncation & baryons:** Dominate collapse *timing* (**2.8–8.4×** across $r_t/r_s = 1\text{–}5, \tilde{\sigma}_m = 0.05\text{–}5.0$; **3.4–186×** for compact Hernquist baryons) and strongly raise the maximal-core density floor; additionally, compact baryons introduce a **+19.4%** timing offset and **−0.144** $\Gamma_{\rm 2D}(0.1 r_s)$ shift (`+0.065 dex` in $M_{\rm 2D}$) between kinetic `SphDSMC` and NFW-calibrated GTF at $\rho_c = 10^3\rho_s$.

---

## 6. Explicit Convergence Tables (One Step Beyond Relied-Upon Setting)

### 6a. 1D GTF Convergence (`vdbT26`, [gtf_convergence.csv](file://results/gtf_convergence.csv))
Relied-upon setting: `(n_shells=300, r_min=5e-4, r_max=200, eps_u=1e-3)`. One step beyond: `n_shells=600`, `r_min=2e-4`, `r_max=400`, `eps_u=5e-4` and `2.5e-4`.

| $\tilde{\sigma}_m$ | Config | $n_{\rm shells}$ | $r_{\min}$ | $r_{\max}$ | $\epsilon_u$ | $t_3/t_0$ | $\Delta t_3$ vs `n600` | $M_{\rm 2D}(0.1r_s)$ diff | $\Delta\Gamma_{\rm 2D}(0.1r_s)$ | `max|ΔE/E0|` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | `n150` | 150 | 5e-4 | 200 | 1e-3 | 395.59 | −3.29% | +0.112% | −0.0031 | `8.17e-4` |
| 0.2 | `n300` (prod) | 300 | 5e-4 | 200 | 1e-3 | 406.31 | **−0.67%** | **+0.017%** | **−0.0005** | `1.25e-4` |
| 0.2 | `n600` (+1) | 600 | 5e-4 | 200 | 1e-3 | 409.04 | 0.00% | 0.000% | 0.0000 | `4.43e-5` |
| 0.2 | `rmin2e3` / `rmin2e4` | 300 | 2e-3 / 2e-4 | 200 | 1e-3 | 407.05 / 405.77 | −0.49% / −0.80% | +0.028% / +0.022% | −0.0008 / −0.0006 | `7.9e-5 / 1.6e-4` |
| 0.2 | `rmax400` (+1) | 300 | 5e-4 | 400 | 1e-3 | 405.90 | −0.77% | +0.020% | −0.0006 | `1.45e-4` |
| 0.2 | `eps2e3` / `eps5e4` / `eps25e5` | 300 | 5e-4 | 200 | 2e-3 / 5e-4 / 2.5e-4 | 408.31 / 405.32 / 404.84 | −0.18% / −0.91% / −1.03% | +0.208% / −0.078% / −0.122% | −0.0007 / −0.0004 / −0.0004 | `3.1e-5 / 1.7e-4 / 2.0e-4` |
| 1.0 | `n150` | 150 | 5e-4 | 200 | 1e-3 | 514.39 | −2.95% | +0.530% | −0.0037 | `3.42e-3` |
| 1.0 | `n300` (prod) | 300 | 5e-4 | 200 | 1e-3 | 526.84 | **−0.60%** | **+0.110%** | **−0.0009** | `6.25e-4` |
| 1.0 | `n600` (+1) | 600 | 5e-4 | 200 | 1e-3 | 530.01 | 0.00% | 0.000% | 0.0000 | `4.39e-5` |
| 1.0 | `eps5e4` / `eps25e5` (+1/+2) | 300 | 5e-4 | 200 | 5e-4 / 2.5e-4 | 525.66 / 525.07 | −0.82% / −0.93% | +0.012% / −0.042% | −0.0009 / −0.0007 | `7.1e-4 / 7.6e-4` |

### 6b. Kinetic `SphDSMC` Convergence ($\tilde{\sigma}_m = 1.0$, Drakos+2017 `r_cut=200`)
Relied-upon setting: `(N_p=1e5, eta=0.01, zeta=1.0, nshell_min=32)`. One step beyond: `N_p=3e5`, `eta=0.005`, `zeta=0.5`, `nshell_min=16`, plus independent realization `seed2`:
- **$N_p$:** `30,000` (`t3/t0=608.04`, `|dE/E0|=6.0e-3`, heavy Poisson noise) $\to$ `100,000` (`497.40` seed1 / `514.69` seed2, mean **`506.04`**, `|dE/E0|=0.8–1.8e-4`, `r_fail=0.034`) $\to$ **`300,000`** (`519.77`, `|dE/E0|=2.96e-5`, `r_fail=0.020`, `M_2D(0.1r_s)` within `0.008 dex` of `N=10^5`).
- **$\eta$ (timestep):** `0.01` (`497.40`, `|dE/E0|=1.77e-4`) $\to$ **`0.005`** (`494.42`, **`−0.60%`**, `|dE/E0|=1.10e-4`).
- **$\zeta$ (collision timestep):** `1.0` (`497.40`) $\to$ **`0.5`** (`497.40`, **bit-for-bit identical** — gravity-limited).
- **$N_{\rm shell,min}$:** `32` (`497.40`, `r_fail=0.0337`) $\to$ **`16`** (`505.62`, **`+1.65%`**, `r_fail=0.0237`).
- **Note on inner resolution limit:** At $N_p = 3\times 10^5$, the innermost radial profile bin center is $r_{\rm med} \approx 1.3\times 10^{-2}\,r_s$; for $R/r_s < 10^{-2}$, our `SphDSMC` projection extrapolates with the innermost bin slope (visible as the slight `-0.08` offset in Fig. 2b), whereas GTF resolves down to $r_{\min} = 2\times 10^{-4}\,r_s$.

---

## 7. Exact Reproduction Commands & Figures

```bash
# 1. Build softening-free C++17 SphDSMC binary
g++ -O3 -std=c++17 -march=native -Wall -Wextra submission/PC-015783/sphdsmc.cpp -o .tmp/PC-015783/sphdsmc

# 2. Validate GTF solver and lensing projection
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/gtf_solver.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/lensing_utils.py

# 3. Run full 89-job GTF suite (~10.6 min on 1 core, ~5.5 min on 2 cores) + matched Drakos+2017 baselines (~3.4 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/run_gtf_suite.py --workers 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/run_drakos_matched_gtf.py

# 4. Run SphDSMC suite (CDM + convergence + sweep + tidal + baryon; ~30 min on 2 cores)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/run_dsmc_suite.py --workers 2 --mode full

# 5. Analyze and regenerate all compact CSV/JSON tables and figures
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-015783/analyze_and_plot.py
```
*(Total wall-clock executed in this session on max 2 cores: GTF suite 10m 37s + matched Drakos+2017 baselines 3m 21s + 14 SphDSMC runs ~59 CPU-min ≈ 30 min wall-clock on 2 cores + analysis/plots <5 s.)*

Figures generated in `submission/PC-015783/figures/`:
- `fig1_collapse_time_calibration_and_tides.png` — $t_3/t_0$ vs $\tilde{\sigma}_m$ (`harm075`, `harm090`, `vdbT26`, Eq. 28–29 fit, `SphDSMC` $N=10^5, 3\times 10^5$) and tidal truncation ($r_t/r_s = 1, 2, 5, \infty$).
- `fig2_lensing_profiles_comparison.png` — $M_{\rm 2D}(<R)/(\rho_s r_s^3)$ and $\Gamma_{\rm 2D}(R)$ vs $R/r_s$ comparing NFW, `vdbT26` max-core, `Yang+24` ($\tau=1.1$), `Slone+26` outer-envelope bracket, `vdbT26`, `harm075`, and `SphDSMC` ($N=3\times 10^5$).
- `fig3_dsmc_anisotropy_and_rfail.png` — Kinetic `SphDSMC` vs matched GTF density profiles, radial velocity anisotropy $\beta_{\rm vel}(r)$, and $r_{\rm fail}$ resolution radii across $\tilde{\sigma}_m = 0.2, 1.0, 5.0$ and $N_p = 10^5 \to 3\times 10^5$.
- `fig4_baryons_and_lensing_bias.png` — Static-Hernquist GTF brackets at true `BM10_c` parameters ($\tilde{\sigma}_m=0.235, \tau_{\rm dmo}=0.107$, NFW and `snap000` ICs) vs `BaryonicPSIDM` `snap000`/`snap011` (`t=2.0 Gyr`) plus the $\tilde{\sigma}_m=0.5, \tau=0.18$ reference curve, and systematic $\Delta\log_{10} M_{\rm 2D}(<R_{\rm piv})$ biases across $M_{\rm sub} = 10^5\text{–}10^9\,M_\odot$.

## 8. References (All Opened Directly)
- **Treu (2026)**, `arXiv:2610.19598` — RMP invited review posing the $10^{-7}\text{–}10^{-8}$ subhalo numerical precision challenge.
- **van den Bosch & Tokayer (2026)**, `arXiv:2610.28890` — `SphDSMC`, Eq. (3)–(13), (14)–(22), (27)–(29), Table 1–2, Sec. 3.4–3.5.
- **Tekverk, Adams, Birrer, Essig & Gilman (2026 v2)**, `arXiv:2610.31881` — `SatGen` + `Yang+2024` ($\tau\le 1.1$) / `Slone+2026` ($\gamma_{\rm 3D}=2.2$), Eq. (1)–(17), Fig. 1, Sec. 5–6.
- **Yang et al. (2026)**, `arXiv:2611.27249` — `BaryonicPSIDM` (`github.com/MeiwenYang/BaryonicPSIDM`), Table 1, `BM10_c`/`BM11_c` controlled simulation profiles, `Yang+2024` Eq. (2.3)–(2.4).
- **Gurian & May (2025)**, `arXiv:2505.15903` — `KiSS-SIDM` unit convention ($t_0^{-1} = a\sigma_m v_0\rho_s$, $M_0 = r_s^3 \rho_s$) and IMFP anisotropy/viscous transport.
- **Kong, Nadler et al. (2025/2026 v2)**, `arXiv:2510.01491` — Concerto group strong-lens analog (`GroupSIDM-70`/`147`, $w=120\,\mathrm{km/s}$, resolution floor $>4\times 10^8\,M_\odot$).
- **Mace et al. (2025)**, `arXiv:2504.13004`; **Mace et al. (2026)**, `arXiv:2605.24174`; **Kong & Nadler (2026)**, `arXiv:2605.31335`; **Gilman et al. (2026 v2)**, `arXiv:2609.35974`.
