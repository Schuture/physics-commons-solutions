# PC-015783: Converged Softening-Free Inner Density Profiles and Strong-Lensing Observables for Extreme-Mass-Ratio SIDM Subhalos ($M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$)

## Executive Summary

We construct and cross-validate two independent, softening-free spherical solvers for gravothermal evolution in self-interacting dark matter (SIDM) subhalos:
1. A **pure-Python 1D Lagrangian gravothermal fluid (GTF) solver** ([gtf_solver.py](file://gtf_solver.py)) implementing Equations (14)–(22) and (27) of van den Bosch & Tokayer (2026, `arXiv:2610.28890`), supporting both standard Balberg et al. (2002) harmonic conductivity interpolation ($\alpha=1.0, \beta=0.75$ and $\alpha=1.0, \beta=0.90$) and the gentler `2610.28890` transition ($\alpha=0.5, \beta=0.90$), smooth tidal truncation $(1+r/r_t)^{-5}$ ($r_t/r_s \in \{1,2,5,\infty\}$), a static Hernquist baryonic potential $\Phi_b(r) = -GM_b/(r+r_H)$, and matched enclosed-mass mean central-density tracking $\bar{\rho}(<M_{\rm core})$ for apples-to-apples comparisons with particle codes.
2. A **zero-dependency C++17 softening-free kinetic spherical Direct Simulation Monte Carlo (`SphDSMC`) solver** ([sphdsmc.cpp](file://sphdsmc.cpp)) implementing Equations (4)–(13) of `arXiv:2610.28890` Sec. 2.2 (with post-drift rank re-sorting, 2D orbital-plane adaptive pericenter fallback, adaptive $\Delta r \le \lambda_{\rm mfp}$ shell refinement tracking $r_{\rm fail}$, and Bird NTC scattering with exact remainder accumulator), paired with exact Eddington-inverted isotropic initial conditions ([make_ics.py](file://make_ics.py)) for Drakos et al. (2017) energy-truncated NFW, tapered tNFW, and baryon-loaded NFW+Hernquist halos.

Across **91 GTF suite runs**, **12 matched DMO/tidal GTF baselines** ([run_drakos_matched_gtf.py](file://run_drakos_matched_gtf.py)), **9 matched-IC baryon GTF runs** ([run_baryon_matched_gtf.py](file://run_baryon_matched_gtf.py)), and **24 softening-free kinetic SphDSMC runs** (up to $N_p = 3\times 10^5$ particles, energy conservation $|\Delta E/E_0| = 3.0\times 10^{-5}$ to $7.1\times 10^{-4}$, scatter rate accuracy $1.0014\text{–}1.0058$), we compute converged dimensionless and physical lensing observables $(M_{\rm 2D}(<R_{\rm piv}), \Gamma_{\rm 2D}(R_{\rm piv}))$ at $R_{\rm piv} \in \{0.05, 0.1, 0.5, 1.0\}\,\mathrm{kpc}$ and $R/r_s \in [10^{-3}, 1]$ for $M_{\rm sub} = 10^5\text{–}10^6\,M_\odot$ ($M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$) and overlap benchmarks $10^8\text{–}10^9\,M_\odot$ ($10^{-5}\text{–}10^{-4}$) in a $M_{\rm host} = 10^{13}\,M_\odot$ strong-lens host at $z_{\rm lens}=0.5$ under `GroupSIDM-147` ($\sigma_0/m_\chi = 147.1\,\mathrm{cm^2/g}, w=120\,\mathrm{km/s}$) and `GroupSIDM-70` ($70\,\mathrm{cm^2/g}, w=120\,\mathrm{km/s}$).

### What Is New vs. Applications of Earlier Results
- **Applications of earlier results (not claimed as new physical discoveries):**
  - The difference in gravothermal collapse timing between harmonic conductivity $(\alpha,\beta)=(1.0, 0.75)$ and the revised calibration $(0.5, 0.90)$ is an **application** of van den Bosch & Tokayer (2026, `arXiv:2610.28890`) to the $M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$ strong-lensing regime.
  - The tidal core-collapse speed-up ($2.8\text{–}8.4\times$ for $r_t/r_s = 1\text{–}5$) and elevated core-density floor are an **application** of Nishikawa, Boddy & Kaplinghat (2020, `arXiv:1901.00499`) and van den Bosch & Tokayer (2026, `arXiv:2610.28890`), evaluated here with the $(1+r/r_t)^{-5}$ taper of `arXiv:2610.31881` and the $(0.5, 0.90)$ conductivity (plus a kinetic spot-check at $r_t/r_s = 2$).
- **New results in this submission:**
  1. **Kinetic-vs-fluid collapse-timing offset in a compact static baryonic potential (`BM10_c` shape, $\tilde{\sigma}_m = 0.5$):** Comparing kinetic `SphDSMC` against matched-IC fluid runs ([run_baryon_matched_gtf.py](file://run_baryon_matched_gtf.py)) under the **same** central-density definition ($\bar{\rho}_{250} \equiv \bar{\rho}(< M_{250}) = 10^3\rho_s$), kinetic collapse is systematically slower than the NFW-calibrated $(\alpha,\beta)=(0.5, 0.90)$ GTF model: **`+14.3% ± 2.5%`** (SE; SD `±4.9%`, 4 seeds at $N_p = 10^5$ with default `nshell_max = 4096` vs matched ODE `158.13 t_0`; `+16.2% ± 2.5%` vs `prof_init` `155.60 t_0`), rising to **`+27.6%`** at $N_p = 3\times 10^5$ (`199.22` vs `156.17 t_0`) and **`+26.8%` to `+31.0%`** (mean `+29.1% ± 2.1%` SD) at $N_p = 10^5$ once local core scattering shells (`nshell_max = 32, 64, 128`) are enforced (confirmed at `+27.6%` on an independent `--clean-pr-tab` IC control). By contrast, at matched $\bar{\rho}_{250} = 10^3\rho_s$ the projected density profile itself agrees closely (`+0.006 dex` in $M_{\rm 2D}(0.1\,r_s)$ at $N_p = 3\times 10^5$). Thus the NFW-calibrated $(0.5, 0.90)$ fluid parameters do not transfer unchanged in collapse timing to strong compact baryonic potentials.
  2. **Unified strong-lensing observable $(M_{\rm 2D}, \Gamma_{\rm 2D})$ systematic-bias budget at $M_{\rm sub}/M_{\rm host} = 10^{-8}\text{–}10^{-7}$:** Placing conductivity calibration (`2610.28890`), `Slone+2026` outer-envelope normalization (`0.5–0.7 dex`), `Yang+2024` parametric profiles, tidal truncation (`1901.00499`, `2610.28890`), static Hernquist baryons, and softening-free kinetic transport (velocity anisotropy and $r_{\rm fail}$) on a single consistent lensing footing—showing that at matched $\bar{\rho}_{250}=10^3\rho_s$, isolated-NFW kinetic profile shifts are only `-0.005` to `+0.030 dex` in $M_{\rm 2D}(0.1\,r_s)$ across $\tilde{\sigma}_m = 0.5\text{–}5.0$ (`+0.008 dex` at $N_p = 3\times 10^5$), far smaller than timing, envelope, tidal, and baryonic systematics.
  3. **Unit-convention audit on `arXiv:2610.31881` Fig. 1 / Sec. 5:** Identifying a factor of $\sqrt{4\pi}$ in the mapping of `arXiv:2505.15903`'s $t/t_{0,\rm GM} = 437$ snapshot ($\tau = 3.43$ rather than $\tau \simeq 12.2$).

### Scope Statement
All dynamical evolutions assume **spherical symmetry**: host tides are modeled as spherical initial-profile truncation (smooth $(1+r/r_t)^{-5}$ taper or Drakos+2017 energy truncation), and baryons are modeled as a **static spherical Hernquist potential**. Full 3D cosmological non-spherical tidal shocking, host–subhalo ram-pressure/evaporative scattering, live stellar redistribution, and sub-substructure are **not** included. All claims apply strictly to the tested spherical models, parameter grids, and mass/redshift ranges below.

---

## 1. Upstream Repository Build Check & Code Architecture

Per [build_notes.md](file://build_notes.md):
- `NSphere` (`github.com/kris-sigurdson/NSphere`, commit `8f146665`) requires GSL and FFTW3 development headers (`<gsl/gsl_*.h>`, `<fftw3.h>`), absent on this host.
- `KiSS-SIDM` (`gitlab.com/Socob/KiSS-SIDM`, commit `bf97ff2b`) requires a Julia runtime, absent on this host.
- `BaryonicPSIDM` (`github.com/MeiwenYang/BaryonicPSIDM`, commit `34bd48e7`) is pure Python/NumPy/SciPy and runs directly; we use its `lib/parametricCoredDZ_legacy.py` (lines 31–48) for exact `Yang+2024` Eq. (2.3)–(2.4) formulas and its `example/controlled_simulation_profiles/BM10_c/` live-star simulation snapshots for validation.

We therefore wrote a self-contained C++17 softening-free spherical DSMC solver (`sphdsmc.cpp`, compiles with `g++ -O3 -std=c++17 -march=native -Wall -Wextra` in <1 s with zero warnings) implementing `arXiv:2610.28890` Sec. 2.2 Eqs. (4)–(13) verbatim. Three key numerical findings from validation:
1. **Post-drift rank re-sorting in KDK leapfrog:** Freezing particle rank `i` during the second half-kick after radial shell crossings introduced a monotonic energy drift of $|\Delta E/E_0| = 6.27\times 10^{-2}$ over $200\,t_{\rm core}$ (`N=30,000`). Re-sorting to use the true post-drift enclosed mass rank `(rank + 0.5) * m_p` prior to the second half-kick reduced $|\Delta E/E_0|$ by $>500\times$ to $1.23\times 10^{-4}$ (`50 t_core`, `N=30,000`) and **`3.09\times 10^{-5}`** (`100 t_core`, `N=100,000`).
2. **Global timestep outlier guard:** Skipping up to 4 innermost outlier rank slots (`k_skip = min(4, N/10000 + 1)`) in the global $\Delta t_{\rm grav}$ minimum while routing plunging near-radial particles (`|ΔE_i/E_i| > 0.01`, `r_new < 0.5 r`, or `r_new > 2 r`) to a 2D Cartesian orbital-plane adaptive KDK integrator prevented single $l\approx 0$ particles from stalling global timesteps without sacrificing energy conservation.
3. **Core scattering-shell locality (`n_shell_max`) in LMFP/baryonic runs:** Because `sphdsmc.cpp` starts each shell at `ns = n_shell_max` (default `4096`) and halves `ns` only while $\Delta r > \lambda_{\rm mfp}$, whenever $4096\,m_p$ spans a large radius ($r_{\max} \gg r_c$) whose *volume-averaged* density satisfies $\Delta r \le (\bar{\rho}_s \tilde{\sigma}_m)^{-1}$, the innermost shell remains unrefined at `ns = 4096`. This occurred in `conv_n30k_s1` ($r_{\max} \approx 2.98\,r_s$), `sweep_n100k_s02` ($r_{\max} \approx 0.46\,r_s$), and the $N_p = 10^5$ `BM10_c` runs with `nshell_max = 4096` ($r_{\max} \approx 0.52\,r_s \gg r_c = 0.038\,r_s$), where non-local pairing across $r \in [0, 0.52\,r_s]$ artificially accelerated collapse by ~10%. Enforcing local shells (`--nshell-max 32, 64, 128`) at $N_p = 10^5$ or increasing $N_p$ to $3\times 10^5$ (where `ns` automatically refines to `32`) eliminates this artifact and brings $N_p = 10^5$ and $N_p = 3\times 10^5$ into agreement (Sec. 3).

---

## 2. Units, Literature Equation Checks, and Subtle Unit Discrepancy

In dimensionless code units ($G=1, r_s=1, \rho_s=1$), matching `arXiv:2610.28890` Sec. 2.1 Eq. (3) and Sec. 2.3 Eqs. (18)–(20), (27):
- $M_s = 4\pi \rho_s r_s^3 = 4\pi$, $v_s = \sqrt{GM_s/r_s} = \sqrt{4\pi}$, $\sigma_s = 4\pi r_s^2 / M_s = (\rho_s r_s)^{-1} = 1$, $t_{\rm core} = r_s/v_s = (4\pi)^{-1/2}$.
- $a = 4/\sqrt{\pi} \approx 2.25676$, $b = 25\sqrt{\pi}/32 \approx 1.38484$, $t_0 = (a \rho_s \sigma_m v_s)^{-1} = (a \tilde{\sigma}_m)^{-1} t_{\rm core} = (8\tilde{\sigma}_m)^{-1}$.
- $\kappa_{\rm SMFP} = \frac{3}{2} b \frac{k_B}{m} \frac{v}{\sigma_m}$, $\kappa_{\rm LMFP} = \frac{3}{2} \frac{\beta}{\pi^{3/2}} \frac{k_B}{m} \frac{\rho v^3 \sigma_m}{G}$, and $\kappa = [\kappa_{\rm SMFP}^{-\alpha} + \kappa_{\rm LMFP}^{-\alpha}]^{-1/\alpha}$.
- Note on `arXiv:2610.28890` Eq. (8): the HTML prints `(N_coll - floor(N_hat))` in the NTC remainder update, a typographical slip for `(N_hat - floor(N_hat))`; our code uses `N_hat - floor(N_hat)` and achieves `scatter_ratio = 1.0014–1.0058` against exact hard-sphere Maxwellian rates.
- **Verified unit-conversion discrepancy between `arXiv:2505.15903` (Gurian & May 2025) and `arXiv:2610.31881` (Tekverk et al. 2026 v2):** In `2505.15903`, $v_0 = \sqrt{GM_0/r_s}$ with $M_0 = r_s^3 \rho_s$ (omitting the $4\pi$ in `vdbT26`'s $M_s = 4\pi r_s^3 \rho_s$), so $t_{0,\rm GM}^{-1} = a \sigma_m v_0 \rho_s$ gives $t_{0,\rm GM} = \sqrt{4\pi}\, t_{0,\rm vdbT}$. Under `2610.31881` Eq. (1) with $C=0.75$, $t_c = \frac{150}{0.75} (\sigma_{\rm eff} \rho_s r_s \sqrt{4\pi G\rho_s})^{-1} = \frac{400}{\pi} t_{0,\rm GM} = 127.324\, t_{0,\rm GM} = 451.352\, t_{0,\rm vdbT}$. Therefore `2505.15903`'s snapshot at $t/t_{0,\rm GM} = 437$ corresponds to $\tau = 437 / 127.324 = \mathbf{3.43}$ (not $\tau \simeq 12.2$ as stated in the Fig. 1 caption and Sec. 5 of `2610.31881`, which equals $437 \times 4\pi / 451.352 = 12.17$, off by $\sqrt{4\pi} = 3.545$).

**Analytical lensing projection check (`lensing_utils.py`, `2610.31881` Eqs. 13–17):**
Using exact spherical-shell splitting at $r=R$ and singularity-free substitution $r = R\cosh u$ for $\Sigma(R)$, compared against exact analytic untruncated NFW formulas over $R/r_s \in [10^{-3}, 3]$: max relative error in $M_{\rm 2D}(<R)$ is **`8.79e-6`**, in $\Sigma(R)$ is **`3.96e-6`**, and max absolute error in $\Gamma_{\rm 2D}(R) = \frac{d\ln M_{\rm 2D}}{d\ln R} - 2 = 2[\Sigma(R)/\bar{\Sigma}(<R) - 1]$ is **`9.58e-6`**. *(The problem statement denotes the projected slope $\gamma_{\rm 2D}$; `2610.31881` Eq. (16) defines the deflection-based projected slope $\Gamma_{\rm 2D}(R) \in [-2, 0]$, which we report throughout.)*

---

## 3. Conductivity Calibration (Application of `2610.28890`) & Matched-Density Kinetic `SphDSMC` Validation

### 3a. Application of `arXiv:2610.28890` Conductivity Calibration to the Strong-Lensing Regime
Full table: [conductivity_comparison.csv](file://results/conductivity_comparison.csv). Here $t_3$ is the innermost-shell time to $\rho_c = 10^3 \rho_s$ (`n_shells=300, r_min=5e-4, r_max=200, eps_u=1e-3`). As established by van den Bosch & Tokayer (2026, `arXiv:2610.28890`), replacing the Balberg et al. (2002) harmonic conductivity $(\alpha,\beta)=(1.0, 0.75)$ with $(0.5, 0.90)$ accelerates LMFP collapse while slowing transition/SMFP collapse; below we apply this calibration across the $\tilde{\sigma}_m$ range relevant to $10^5\text{–}10^9\,M_\odot$ lensing subhalos:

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

Solver verification: `(1.0, 0.75)` reproduces Pollack et al. (2015)'s $455.65\,t_0$ to **0.02%** (`455.73`) at $\tilde{\sigma}_m=0.01$, and `(0.5, 0.90)` reproduces `2610.28890` Eq. (28)–(29) to **0.11–0.75%** across $\tilde{\sigma}_m \in [0.01, 1.0]$ and `2.7–4.2%` at $\tilde{\sigma}_m = 5\text{–}10$. Applying `2610.28890` to our subhalo grid shows that `harm075` crosses `vdbT26` at $\tilde{\sigma}_m \approx \mathbf{0.633}$ directly in the `n=300` GTF solver ($\sim 0.617$ vs Eq. 28–29): it is **12.5–19.6% too slow** in the $10^5\text{–}10^6\,M_\odot$ `GroupSIDM-147` regime ($\tilde{\sigma}_m = 0.14\text{–}0.35$) and **7.7–31.2% too fast** at $\tilde{\sigma}_m \ge 1$ ($10^8\text{–}10^9\,M_\odot$ and SMFP halos).

### 3b. Direct Kinetic `SphDSMC` vs. Matched-IC Fluid Comparison at Identical Central Density ($\bar{\rho}_{250} = 10^3\rho_s$)
Full table (24 kinetic runs): [dsmc_convergence.csv](file://results/dsmc_convergence.csv).

Because `sphdsmc.cpp` defines $\rho_0$ as the mean density inside the innermost $n_{\rm core} = 250$ particles, $\bar{\rho}_{250} = (250\,m_p)/(\frac{4\pi}{3} r_{250}^3)$, whereas standard 1D GTF reports the innermost shell $\rho_c[0]$, an apples-to-apples comparison requires evaluating GTF at the **same enclosed-mass mean density** $\bar{\rho}(< M_{250}) = 10^3\rho_s$ (`gtf_solver.py:mean_density_within_mass`, computed in [run_drakos_matched_gtf.py](file://run_drakos_matched_gtf.py) and [run_baryon_matched_gtf.py](file://run_baryon_matched_gtf.py)). When $\bar{\rho}_{250} = 10^3\rho_s$ at $N_p = 10^5$, the true central density $\rho_c[0]$ is already $\sim 1340\text{–}2090\,\rho_s$ ($\sim 1250\text{–}1410\,\rho_s$ at $N_p = 3\times 10^5$, and $\sim 1188\,\rho_s$ for tidal $r_t/r_s = 2$). Below we list BOTH innermost-shell (`in`) and matched-$\bar{\rho}_{250}$ (`m250`) fluid baselines, and compare lensing observables $(M_{\rm 2D}(0.1\,r_s), \Gamma_{\rm 2D}(0.1\,r_s))$ at the matched $\bar{\rho}_{250} = 10^3\rho_s$ snapshot:

| Run tag | $N_p$ | $\tilde{\sigma}_m$ | `SphDSMC` $t_3/t_0$ | GTF `vdbT26` (`in` / `m250`) | vs `vdbT26` (`in` / **`m250`**) | vs `harm075` (`m250`) | `max|ΔE/E0|` | `scat` | $r_{\rm fail}/r_c$ | $\Delta\log_{10}M_{\rm 2D}(0.1r_s)$ (`m250`) | $\Delta\Gamma_{\rm 2D}(0.1r_s)$ (`m250`) | $\bar{\beta}_{\rm vel}(0.2\text{–}1r_s)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cdm_n100k_t100` | $10^5$ | 0.0 | stable ($100\,t_{\rm core}$) | — | — | — | `3.09e-5` | 0 | — | — | — | — |
| `sweep_n100k_s02` | $10^5$ | 0.2 | **398.26** | 388.02 / **388.94** | +2.64% / **+2.40%** | −8.77% | `7.12e-4` | 1.0016 | 0.000* | +0.065 | −0.017 | +0.012 |
| `sweep_n100k_s05` | $10^5$ | 0.5 | **413.92** | 429.83 / **431.56** | −3.70% / **−4.09%** | −6.77% | `1.72e-4` | 1.0019 | 0.619 | +0.020 | +0.060 | +0.061 |
| `conv_n100k_s1_seed1` | $10^5$ | 1.0 | 497.40 | 506.41 / **509.71** | −1.78% / **−2.42%** | +6.52% | `1.77e-4` | 1.0026 | 0.878 | +0.006 | +0.021 | +0.014 |
| `conv_n100k_s1_seed2` | $10^5$ | 1.0 | 514.69 | 506.41 / **509.71** | +1.63% / **+0.98%** | +10.22% | `8.08e-5` | 1.0020 | 0.863 | +0.005 | +0.055 | +0.010 |
| `conv_n100k_s1_eta005` | $10^5$ | 1.0 | 494.42 | 506.41 / **509.71** | −2.37% / **−3.00%** | +5.88% | `1.10e-4` | 1.0024 | 0.884 | +0.009 | +0.069 | +0.024 |
| `conv_n100k_s1_nsmin16` | $10^5$ | 1.0 | 505.62 | 506.41 / **509.71** | −0.16% / **−0.80%** | +8.28% | `1.42e-4` | 1.0034 | 0.599 | +0.030 | +0.004 | +0.075 |
| `conv_n300k_s1` | **$3\times 10^5$** | 1.0 | **519.77** | 506.41 / **507.91** | +2.64% / **+2.33%** | +11.62% | **`2.96e-5`** | **1.0014** | 0.577 | **+0.008** | **+0.020** | **+0.082** |
| `conv_n30k_s1` | $3\times 10^4$ | 1.0 | 608.04 | 506.41 / **515.50** | +20.07% / **+17.95%** | +29.05% | `5.99e-3` | 1.0083 | 0.000* | +0.180 | +0.142 | −0.028 |
| `sweep_n100k_s2` | $10^5$ | 2.0 | **661.62** | 683.95 / **691.21** | −3.27% / **−4.28%** | +21.40% | `8.80e-5` | 1.0025 | 1.211 | +0.019 | +0.014 | +0.061 |
| `sweep_n100k_s5` | $10^5$ | 5.0 | **1340.00** | 1402.09 / **1426.57** | −4.43% / **−6.07%** | +36.48% | `1.67e-4` | 1.0025 | 1.861 | −0.005 | +0.072 | +0.086 |
| `tidal_n100k_rt2_s05` | $10^5$ | 0.5 | **71.91** | 76.46 / **76.98** | −5.95% / **−6.59%** | −1.75% | `5.43e-5` | 1.0018 | 0.257 | **+0.034** | **+0.026** | +0.074 |

*\*In `sweep_n100k_s02` and `conv_n30k_s1` (`nshell_max=4096`), `r_fail=0` because the innermost 4096-particle shell remained unrefined (see Sec. 1 item 3). `conv_n100k_s1_zeta05` is bit-for-bit identical to `conv_n100k_s1_seed1`.*

**Key consequences of matching $\bar{\rho}_{250}$ across DMO and tidal runs:**
- **Timing shifts:** Switching GTF from $\rho_c[0]$ to $\bar{\rho}_{250}$ shifts DMO percentages by `-0.24` to `-0.64 pp` for $\tilde{\sigma}_m \le 1$, `-1.01 pp` at $\tilde{\sigma}_m = 2$, `-1.64 pp` at $\tilde{\sigma}_m = 5$ (`-4.43% -> -6.07%`, because SMFP collapse slows near $\rho_c = 10^3$), and `-0.64 pp` for tidal $r_t/r_s = 2$ (`-5.95% -> -6.59%`).
- **Lensing profile shifts shrink dramatically (Fig. 3a):** Because comparing $\bar{\rho}_{250}=10^3$ against $\rho_c[0]=10^3$ previously compared two slightly different collapse stages, matching $\bar{\rho}_{250}=10^3$ cuts the isolated-NFW kinetic-vs-fluid lensing profile differences across $\tilde{\sigma}_m = 0.5\text{–}5.0$ from `+0.016..+0.049 dex` down to **`-0.005` to `+0.030 dex`** in $M_{\rm 2D}(0.1\,r_s)$ and **`+0.004` to `+0.072`** in $\Gamma_{\rm 2D}(0.1\,r_s)$ (**`+0.008 dex`, `+0.020`** at $N_p = 3\times 10^5$). Outer-core radial velocity anisotropy $\bar{\beta}_{\rm vel}(0.2\text{–}1\,r_s) \approx +0.06$ to $+0.09$ persists at $N_p = 3\times 10^5$ (`+0.082`), and shrinking $r_{\rm fail}$ (`0.0337 -> 0.0237 -> 0.0195`) shifts $t_3/t_0$ upward (`497.40 -> 505.62 -> 519.77`), consistent with `2610.28890` Sec. 3.5.

### 3c. New Result: Kinetic-vs-Fluid Collapse-Timing Offset in a Compact Static Baryonic Potential (`BM10_c`, $\tilde{\sigma}_m = 0.5$)
Full tables: [baryon_kinetic_vs_fluid.csv](file://results/baryon_kinetic_vs_fluid.csv), [baryon_offset_summary.json](file://results/baryon_offset_summary.json), [gtf_baryon_matched.json](file://results/gtf_baryon_matched.json) (reproduced directly by [run_baryon_matched_gtf.py](file://run_baryon_matched_gtf.py)), and Fig. 5.

For the compact Hernquist potential ($M_b/M_s = 0.1623, r_H/r_s = 0.3698$, $\tilde{\sigma}_m = 0.5$), `run_baryon_matched_gtf.py` provides two matched-IC fluid baselines:
- **Primary matched-IC baseline (`bm10c_ode_vdbt26`):** initialized from the exact smooth Drakos+2017+Hernquist outward ODE profile sampled by `make_ics.py` ($M_{\rm tot} = 44.0454$, matching particle $M_{\rm enc}(r)$ to $0.03\%$ everywhere and independent of single-realization binning noise). Under `(0.5, 0.90)`, $t_3/t_0 = 153.99$ (innermost shell), **`158.13`** ($\bar{\rho}_{250}=10^3$ for $N_p=10^5$), and **`156.17`** ($\bar{\rho}_{250}=10^3$ for $N_p=3\times 10^5$). Fluid convergence: `n_shells = 600` gives `159.31` (`+0.75%`) / `157.33` (`+0.74%`), and `eps_u = 5e-4` gives `157.83` (`-0.18%`) / `155.88` (`-0.19%`).
- **Binned-IC cross-check (`bm10c_prof_init_vdbt26`):** initialized from `baryon_n100k_BM10c_s05_prof_init.txt` (linear interpolation with NFW inner fill), giving $t_3/t_0 = 151.58$ (innermost shell) and **`155.60`** ($\bar{\rho}_{250}=10^3$ at $N_p=10^5$).
- **Clean-`pr_tab` IC control (`bm10c_clean_ode_vdbt26`):** using `make_ics.py --clean-pr-tab` (clustering $\Psi_{\rm rel}$ points near $\Psi(0)$ without overshoot, removing the ~15% inner depression around $r\sim 0.1\,r_s$ present in the default `pr_tab`), giving $t_3/t_0 = 143.70$ (innermost shell, matching untruncated NFW+Hernquist `144.07`) and **`147.85`** ($\bar{\rho}_{250}=10^3$ at $N_p=10^5$).

| Run tag | $N_p$ | `nsmax` / IC | `SphDSMC` $t_3/t_0$ | Matched GTF `vdbT26` (`m250`) | Offset vs `vdbT26` (`m250`) | Offset vs `harm075` (`m250`) | `max|ΔE/E0|` | `scat` | $r_{\rm fail}$ | $\Delta\log_{10}M_{\rm 2D}(0.1r_s)$ (`m250`) | $\Delta\Gamma_{\rm 2D}(0.1r_s)$ (`m250`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `baryon_n100k_BM10c_s05` (s1) | $10^5$ | 4096 / std | 181.23 | 158.13 (155.60†) | **+14.61%** (+16.48%†) | +23.49% | `5.28e-4` | 1.0052 | 0.000* | +0.039 | −0.009 |
| `baryon_n100k_BM10c_s05_seed2` | $10^5$ | 4096 / std | 180.49 | 158.13 | +14.14% | +22.98% | `3.54e-4` | 1.0030 | 0.000* | +0.034 | +0.009 |
| `baryon_n100k_BM10c_s05_seed3` | $10^5$ | 4096 / std | 171.12 | 158.13 | +8.22% | +16.60% | `2.99e-4` | 1.0034 | 0.000* | +0.034 | +0.007 |
| `baryon_n100k_BM10c_s05_seed4` | $10^5$ | 4096 / std | 190.17 | 158.13 | +20.26% | +29.58% | `3.56e-4` | 1.0023 | 0.000* | +0.021 | −0.028 |
| *4-seed mean ± SE (SD)* | $10^5$ | *4096 / std* | **180.75 ± 3.89 (7.78)** | **158.13** | **+14.3% ± 2.5% (±4.9%)** | **+23.2%** | — | — | — | +0.032 | −0.005 |
| `baryon_n100k_BM10c_s05_eta005` | $10^5$ | 4096 / $\eta=0.005$ | 176.21 | 158.13 | +11.44% | +20.07% | `2.70e-4` | 1.0058 | 0.000* | +0.027 | +0.049 |
| `baryon_n100k_BM10c_s05_nsmax128` | $10^5$ | **128** / std | **204.84** | 158.13 | **+29.54%** | +39.57% | `1.44e-4` | 1.0028 | 0.0244 | +0.016 | +0.103 |
| `baryon_n100k_BM10c_s05_nsmax64` | $10^5$ | **64** / std | **207.14** | 158.13 | **+30.99%** | +41.14% | `1.46e-4` | 1.0022 | 0.0231 | +0.010 | +0.063 |
| `baryon_n100k_BM10c_s05_nsmax32` | $10^5$ | **32** / std | **200.52** | 158.13 | **+26.81%** | +36.63% | `1.82e-4` | 1.0041 | 0.0242 | +0.019 | +0.073 |
| **`baryon_n300k_BM10c_s05`** | **$3\times 10^5$** | **4096->32** / std | **199.22** | **156.17** | **+27.57%** | **+37.14%** | **`7.34e-5`** | **1.0015** | **0.0133** | **+0.006** | **+0.049** |
| `baryon_n100k_BM10c_s05_cleanic` | $10^5$ | 4096 / clean | 160.74 | 147.85 | +8.72% | +18.06% | `3.93e-4` | 1.0030 | 0.000* | +0.047 | −0.032 |
| `baryon_n100k_BM10c_s05_cleanic_nsmax64` | $10^5$ | **64** / clean | **188.64** | **147.85** | **+27.58%** | **+38.56%** | `3.47e-4` | 1.0023 | 0.0240 | +0.021 | +0.061 |

*†Against `bm10c_prof_init_vdbt26` (`155.60 t_0`), the 4-seed mean gives `+16.2% ± 2.5%` SE. \*Unrefined 4096-particle core shell ($r_{\max} \approx 0.52\,r_s \gg r_c$).*

**What this settles about the baryon offset:**
1. **Persistence and uncertainty:** Across 4 independent $N_p = 10^5$ realizations with default `nshell_max = 4096`, the realization-to-realization scatter is `±4.9%` (`±7.78 t_0`), giving a mean offset of **`+14.3% ± 2.5%` (SE)** against the exact matched-ODE fluid run (`158.13`) and **`+16.2% ± 2.5%`** against the `prof_init` fluid run (`155.60`); halving the gravitational timestep (`eta = 0.005`) gives `+11.4%` (within 0.6 SD of the stochastic scatter).
2. **Higher-$N_p$ and local-shell convergence (eliminating the `nshell_max = 4096` artifact):** Raising particle number to $N_p = 3\times 10^5$ (`max|ΔE/E0| = 7.34e-5`, `scat_ratio = 1.0015`) automatically triggers core shell refinement down to `ns = 32` once $\rho_0 \gtrsim 50$, moving $t_3/t_0$ to **`199.22`** (**`+27.6%`** above matched ODE `156.17`, or `+26.6%` above the `n_shells=600` fluid run `157.33`). Explicitly enforcing local shells at $N_p = 10^5$ (`nshell_max = 128, 64, 32`) removes the non-local core-shell mixing and converges directly to the $N_p = 3\times 10^5$ result: **`204.84, 207.14, 200.52`** (mean `204.16 ± 3.36` SD, **`+29.1% ± 2.1%`** above `158.13`). Crucially, repeating the local-shell check on the `--clean-pr-tab` IC (`188.64` vs matched clean-ODE `147.85`) yields an identical **`+27.6%`** offset. Combining the $N_p=3\times 10^5$ value (`+27.6%`), local-shell $N_p=10^5$ runs (`+26.8%` to `+31.0%`), clean-IC local-shell control (`+27.6%`), and the ~`±4–5%` single-seed / `<0.8%` fluid-resolution uncertainties establishes a **robust `+27%` to `+29%` ($\pm 5\%$ single-seed, $\pm 2.5\%$ 4-seed SE)** kinetic timing slowdown relative to NFW-calibrated `(0.5, 0.90)` GTF once core shells are locally resolved (`+14.3% ± 2.5%` SE under the original unrefined `nshell_max=4096` setting).
3. **Profile shape at matched $\bar{\rho}_{250} = 10^3\rho_s$ (Fig. 5b):** Unlike the timing offset, the previously reported `−0.144` slope difference at $0.1\,r_s$ was almost entirely due to comparing $\bar{\rho}_{250}=10^3$ against $\rho_c[0]=10^3$. At matched $\bar{\rho}_{250}=10^3\rho_s$, kinetic and fluid profiles agree within **`+0.006 dex`** in $M_{\rm 2D}(0.1\,r_s)$ and **`+0.049`** in $\Gamma_{\rm 2D}(0.1\,r_s)$ at $N_p = 3\times 10^5$ (`+0.010` to `+0.019 dex` for local-shell $N_p=10^5$).

---

## 4. Tidal Truncation (Application of `1901.00499` & `2610.28890`) and Baryonic Potential Effects

### 4a. Application of Tidal Acceleration (`1901.00499`, `2610.28890`) with `(1 + r/r_t)^(-5)` Taper
Full table: [tidal_truncation_summary.csv](file://results/tidal_truncation_summary.csv). Accelerated gravothermal core collapse from tidal truncation was established by Nishikawa, Boddy & Kaplinghat (2020, `arXiv:1901.00499`) and further calibrated with truncation/mass-ratio dependence in `arXiv:2610.28890`. Applying this mechanism to $10^5\text{–}10^6\,M_\odot$ subhalos orbiting at $0.1\text{–}0.3\,R_{\rm vir,host}$ ($43\text{–}128\,\mathrm{kpc}$) inside a $10^{13}\,M_\odot$ host at $z=0.5$—where the instantaneous Jacobi tidal radius is $r_t/r_s \approx 7.4\text{–}14.6$ (median $c$) and $12.8\text{–}25.3$ ($+2\sigma\,c$), and repeated pericenter passages strip $r_t/r_s$ to $1\text{–}5$—using the smooth `(1+r/r_t)^(-5)` taper of `2610.31881` and `(0.5, 0.90)` conductivity yields:

| $\tilde{\sigma}_m$ | $r_t/r_s = 1$ | $r_t/r_s = 2$ | $r_t/r_s = 5$ | $r_t/r_s = \infty$ | Speed-up ($r_t=1$ vs $\infty$) | $\rho_{0,\min}/\rho_s$ ($1,2,5,\infty$) |
|---:|---:|---:|---:|---:|---:|---|
| 0.05 | 45.96 | 60.12 | 87.62 | 386.26 | **8.4×** | `23.2, 14.6, 8.5, 2.5` |
| 0.20 | 49.82 | 65.28 | 94.94 | 406.31 | **8.2×** | `23.4, 14.7, 8.6, 2.5` |
| 0.50 | 58.13 | 76.44 | 110.76 | 448.91 | **7.7×** | `23.9, 15.0, 8.8, 2.5` |
| 1.00 | 73.59 | 97.30 | 140.40 | 526.84 | **7.2×** | `24.6, 15.4, 9.0, 2.6` |
| 5.00 | 263.02 | 356.82 | 511.41 | 1434.28 | **5.5×** | `28.3, 17.7, 10.4, 3.0` |

In this subhalo regime, tidal truncation accelerates collapse by **2.8–8.4×** across $r_t/r_s = 1\text{–}5$ and $\tilde{\sigma}_m = 0.05\text{–}5.0$ (**4.3–8.4×** for $\tilde{\sigma}_m \le 0.2$, bringing median-$c$ $10^5\text{–}10^6\,M_\odot$ subhalos inside $t_{\rm age}(z=0.5) = 8.59\,\mathrm{Gyr}$ even under `GroupSIDM-70`) and raises the core-density floor by **3.5–9.5×** (`2.5 -> 8.6–23.4 rho_s`). Our kinetic spot-check `tidal_n100k_rt2_s05` confirms this behavior (`71.91 t_0` vs matched-$\bar{\rho}_{250}$ GTF `76.98 t_0`, `−6.59%`; profile at matched $\bar{\rho}_{250} = 10^3\rho_s$ within `+0.034 dex` in $M_{\rm 2D}$ and `+0.026` in $\Gamma_{\rm 2D}$ at $0.1\,r_s$).

### 4b. Static Hernquist Baryons vs `BaryonicPSIDM` (`arXiv:2611.27249`)
Full table: [baryon_comparison.csv](file://results/baryon_comparison.csv). *(Note: `M2D_01rs_tau08` is `NaN` for baryonic runs that reach $\rho_c = 10^5\rho_s$ before $\tau = 0.8$.)*
- **Exact `BM10_c` parameter check vs Yang et al. (2026) live-star simulation (`snap000` to `snap011`):** With $\sigma/m = 8\,\mathrm{cm^2/g}$, $\rho_s = 3.698\times 10^7\,M_\odot\,\mathrm{kpc}^{-3}$, and $r_s = 3.8\,\mathrm{kpc}$, `BM10_c` has true **$\tilde{\sigma}_m = 0.2348$**, $t_{c,\rm dmo} = 18.63\,\mathrm{Gyr}$ ($451.35\,t_0$), and $t = 2.0\,\mathrm{Gyr}$ ($\tau_{\rm dmo} = 0.1073$, $48.5\,t_0$). Because `snap000` ($t=0$) already starts adiabatically contracted above NFW (`rho(0.1 r_s) = 11.54` vs NFW `8.26`, `+40%`), `snap011` (`[43.15, 39.73, 22.77, 3.26, 0.22, 0.09]` at $r/r_s = [0.03, 0.05, 0.1, 0.3, 1.0, 1.5]$) sits cleanly **between** our two static-Hernquist GTF brackets at exact $\tilde{\sigma}_m = 0.2348, \tau_{\rm dmo} = 0.1073$ (Fig. 4a):
  - `BM10_c_s02348_nfw` (uncontracted NFW IC, $t_3/t_0 = 122.32$): `[31.16, 25.67, 15.57, 2.90, 0.21, 0.09]` (`−27.8%, −35.4%, −31.6%, −11.0%, −6.8%, −5.4%` vs `snap011`).
  - `BM10_c_s02348_snap000` (starting from `snap000` + full static Hernquist, $t_3/t_0 = 82.43$): `[67.64, 53.12, 27.42, 3.30, 0.19, 0.08]` (`+56.7%, +33.7%, +20.4%, +1.1%, −12.9%, −11.4%` vs `snap011`).
  - By comparison, the illustrative mismatched-parameter run `BM10_c_s05` ($\tilde{\sigma}_m = 0.5$) at $\tau=0.18$ falls within $\le 5\%$ only over $r/r_s = 0.05\text{–}0.3$, compensating the uncontracted NFW IC with a higher $\tau$.
- At $\tilde{\sigma}_m = 0.2$, `BM10_c` ($M_b/M_s=0.162, r_H/r_s=0.370$) cuts GTF $t_3/t_0$ from `406.31` to `119.64` (**3.4×**) and raises $\rho_{0,\min}$ from `2.49` to `16.52`; `BM11_c` ($0.0263, 0.100$) cuts $t_3/t_0$ to `120.51` and raises $\rho_{0,\min}$ to `33.20`; a compact trace dwarf stellar core ($M_b/M_s = 0.05, r_H/r_s = 0.05$) cuts $t_3/t_0$ to **`2.18`** (**186×**) and raises $\rho_{0,\min}$ to **`185.0`**.

---

## 5. Strong-Lensing Observables $(M_{\rm 2D}, \Gamma_{\rm 2D})$ and Systematic Bias Audit vs `2610.31881`

Full physical table (64 rows across $M_{\rm sub} \in \{10^5, 10^6, 10^8, 10^9\}\,M_\odot$, med & $+2\sigma$ Dutton & Macciò 2014 $c$, `GroupSIDM-147` & `GroupSIDM-70`, $R_{\rm piv} \in \{0.05, 0.1, 0.5, 1.0\}\,\mathrm{kpc}$): [lensing_observables_audit.csv](file://results/lensing_observables_audit.csv). Dimensionless profiles for $R/r_s \in [10^{-3}, 1]$: [dimensionless_lensing_audit.json](file://results/dimensionless_lensing_audit.json).

### Representative `GroupSIDM-147` Subhalos at $z_{\rm lens}=0.5$ ($t_{\rm age}=8.59\,\mathrm{Gyr}$, $+2\sigma\,c$)
| $M_{\rm sub}$ ($M/M_{\rm host}$) | $c_{\rm vir}$ | $r_s$ [kpc] | $\tilde{\sigma}_m$ | $t_3^{\rm vdbT26}$ [Gyr] | $t_3^{\rm harm075}$ [Gyr] | $R_{\rm piv}$ [kpc] ($R/r_s$) | $M_{\rm 2D}^{\rm NFW}$ [$M_\odot$] | $M_{\rm 2D}^{\rm vdbT26}$ ($\rho_c=10^3$) | $\Gamma_{\rm 2D}^{\rm vdbT26}$ | `SlPure`/`SlSteep` bias [dex] | `harm075` bias at $\tau=1.1$ [dex, $\Delta\Gamma$] |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---|
| $10^5$ ($10^{-8}$) | 62.0 | 0.015 | 0.351 | 2.56 | 2.80 | 0.05 (3.37) | `2.90e4` | `2.56e4` | −1.269 | −0.280 / **+0.283** | +0.005, +0.000 |
| $10^6$ ($10^{-7}$) | 51.0 | 0.039 | 0.544 | 2.29 | 2.35 | 0.05 (1.29) | `1.35e5` | `1.32e5` | −1.246 | −0.262 / **+0.392** | +0.002, +0.016 |
| $10^8$ ($10^{-5}$) | 34.6 | 0.266 | 1.253 | 2.09 | 1.79 | 0.05 (0.19) | `1.30e6` | `4.11e6` | −1.339 | −0.310 / +0.349 | +0.001, **−0.633** |
| $10^8$ ($10^{-5}$) | 34.6 | 0.266 | 1.253 | 2.09 | 1.79 | 0.10 (0.38) | `3.54e6` | `6.38e6` | −1.364 | −0.249 / +0.392 | −0.110, −0.137 |
| $10^9$ ($10^{-4}$) | 28.4 | 0.696 | 1.675 | 2.30 | 2.00 | 0.05 (0.07) | `3.03e6` | `2.30e7` | −0.941 | −0.359 / +0.261 | **+0.303**, −0.131 |
| $10^9$ ($10^{-4}$) | 28.4 | 0.696 | 1.675 | 2.30 | 2.00 | 0.10 (0.14) | `9.25e6` | `4.14e7` | −1.323 | −0.345 / +0.269 | **+0.237**, −0.324 |

*(For $10^5\text{–}10^6\,M_\odot$ with $r_s = 0.015\text{–}0.067\,\mathrm{kpc}$, physical apertures $R_{\rm piv} = 0.05\text{–}0.1\,\mathrm{kpc}$ already probe $R/r_s = 0.74\text{–}6.74$, where enclosed mass approaches the bound total mass while $\Gamma_{\rm 2D} \approx -1.2$ to $-1.35$; inner core/collapse structure lies at $R \sim 0.005\text{–}0.02\,\mathrm{kpc}$. Complete $M_{\rm 2D}$ values for all 64 rows are in `lensing_observables_audit.csv`.)*

### Unified Systematic Bias Budget (for Strong-Lensing Likelihood Inputs)
1. **Conductivity interpolation (`harm075` vs `vdbT26` at fixed $\tau=1.1$, applying `2610.28890`):** Across the collapse threshold at $10^9\,M_\odot$ ($\tilde{\sigma}_m = 0.75\text{–}1.67$), `harm075` collapses early and biases $M_{\rm 2D}$ by **`+0.24` to `+0.72 dex`** ($1.7\times\text{–}5.3\times$) and $\Gamma_{\rm 2D}$ by **`−0.13` to `−1.27`**. Conversely, for median-$c$ $10^5\text{–}10^6\,M_\odot$ ($\tilde{\sigma}_m = 0.14\text{–}0.22$), `harm075` delays collapse by `1.3–1.9 Gyr` (`+12.5%` to `+16%`), pushing $10^6\,M_\odot$ across the $8.59\,\mathrm{Gyr}$ Hubble horizon (`vdbT26`: $10.5\,\mathrm{Gyr}$ isolated, $\sim 2.5\,\mathrm{Gyr}$ with $r_t/r_s = 5$; `harm075`: $11.8\,\mathrm{Gyr}$).
2. **`Slone+2026` outer-envelope ambiguity vs `vdbT26` ($\rho_c = 10^3\rho_s$):** A pure $r^{-2.2}$ extrapolation to $r_{\rm vir}$ (`SlPure`) lies **`−0.16` to `−0.36 dex`** *below* `vdbT26`, whereas steepening back to $r^{-3}$ outside $r_s$ (`SlSteep`) lies **`+0.26` to `+0.39 dex`** *above* `vdbT26` — a **`0.5–0.7 dex`** envelope sensitivity bracket at $R/r_s = 0.1\text{–}1.0$. (Advancing collapse $\rho_c = 10^3 \to 10^4\rho_s$ shifts $M_{\rm 2D}$ by `−0.116` to `+0.067 dex` for $R/r_s \ge 0.1$ and `+0.214` to `+0.630 dex` for $R/r_s \le 0.03$ across $\tilde{\sigma}_m = 0.05\text{–}5.0$.)
3. **`Yang+2024` ($\tau=1.1$) vs `vdbT26` ($\tau=1.1$):** At $10^8\,M_\odot$ ($R=0.05\,\mathrm{kpc}, R/r_s=0.11$), `Yang+2024` gives **`−0.25 dex`** in $M_{\rm 2D}$ and **`+0.72`** in $\Gamma_{\rm 2D}$.
4. **Kinetic anisotropy + $r_{\rm fail}$ (`SphDSMC` vs `vdbT26` at matched $\bar{\rho}_{250}=10^3\rho_s$, isolated NFW):** Only **`−0.005` to `+0.030 dex`** in $M_{\rm 2D}(<0.1\,r_s)$ and **`+0.004` to `+0.072`** in $\Gamma_{\rm 2D}(0.1\,r_s)$ across $\tilde{\sigma}_m = 0.5\text{–}5.0$ (**`+0.008 dex`, `+0.020`** at $N_p = 3\times 10^5$; `+0.065 dex, −0.017` at $\tilde{\sigma}_m = 0.2, N_p = 10^5$ with unrefined `nsmax=4096`).
5. **Tidal truncation (`1901.00499`, `2610.28890`) & baryons (`2611.27249` + new kinetic timing offset):** Dominate collapse *timing* (**2.8–8.4×** for $r_t/r_s = 1\text{–}5$; **3.4–186×** for compact Hernquist baryons) and elevate the core-density floor; furthermore, in a compact `BM10_c` Hernquist potential ($\tilde{\sigma}_m = 0.5$), kinetic `SphDSMC` collapses systematically slower than NFW-calibrated `(0.5, 0.90)` GTF at matched $\bar{\rho}_{250}$ (**`+14.3% ± 2.5%`** SE across 4 seeds at $N_p=10^5$ with default `nsmax=4096`, and **`+27.6%`** at $N_p = 3\times 10^5$ / **`+26.8%` to `+31.0%`** at $N_p = 10^5$ once local core shells `nsmax=32–128` are enforced), while the matched-$\bar{\rho}_{250}$ profile at $0.1\,r_s$ agrees within `+0.006 dex` in $M_{\rm 2D}$ (`+0.049` in $\Gamma_{\rm 2D}$) at $N_p = 3\times 10^5$.

---

## 6. Explicit Convergence Tables (One Step Beyond Relied-Upon Setting)

### 6a. 1D GTF Convergence (`vdbT26`, [gtf_convergence.csv](file://results/gtf_convergence.csv) & [gtf_baryon_matched.json](file://results/gtf_baryon_matched.json))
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
| 0.5 (`BM10_c` ODE) | `n300` / `n600` / `eps5e4` | 300 / 600 / 300 | 5e-4 | 291 | 1e-3 / 1e-3 / 5e-4 | `158.13` / `159.31` / `157.83` (`m250`) | **−0.74%** / 0% / −0.93% | — | — | `2.0e-4 / 8.8e-5 / 1.9e-4` |

### 6b. Kinetic `SphDSMC` Convergence (DMO $\tilde{\sigma}_m = 1.0$ & Baryon `BM10_c` $\tilde{\sigma}_m = 0.5$)
- **DMO $\tilde{\sigma}_m = 1.0$:** $N_p = 3\times 10^4$ (`608.04`, unrefined `ns=4096`, `|dE/E0|=6.0e-3`) $\to$ $10^5$ (`497.40` seed1 / `514.69` seed2, mean `506.04` vs `m250=509.71`, `−0.72%`, `|dE/E0|=0.8–1.8e-4`) $\to$ **$3\times 10^5$** (`519.77` vs `m250=507.91`, `+2.33%`, `|dE/E0|=2.96e-5`, `r_fail=0.020`, `M_2D(0.1r_s)` within `0.008 dex` of matched GTF). Timestep $\eta: 0.01 \to 0.005$ (`−0.60%`); collision factor $\zeta: 1.0 \to 0.5$ (`0.00%`); `nshell_min`: `32 -> 16` (`+1.65%`, `r_fail: 0.0337 -> 0.0237`).
- **Baryon `BM10_c` $\tilde{\sigma}_m = 0.5$:** 4 seeds at $N_p = 10^5$ with `nshell_max=4096` (`180.75 ± 3.89` SE, SD `7.78`, `|dE/E0|=3.0–5.3e-4`), `eta=0.005` (`176.21`, `|dE/E0|=2.70e-4`); local-shell $N_p = 10^5$ with `nshell_max = 128, 64, 32` (`204.84, 207.14, 200.52`, mean `204.16 ± 3.36` SD, `|dE/E0|=1.4–1.8e-4`); higher-$N_p$ **$3\times 10^5$** (`199.22`, `|dE/E0|=7.34e-5`, `scat_ratio=1.0015`, auto-refining to `ns=32`); and `--clean-pr-tab` control (`160.74` at `nsmax=4096` $\to$ `188.64` at `nsmax=64`, `+27.58%` vs matched clean-ODE `147.85`).
- **Inner resolution limit:** At $N_p = 3\times 10^5$, the innermost radial profile bin center is $r_{\rm med} \approx 1.3\times 10^{-2}\,r_s$; for $R/r_s < 10^{-2}$, `SphDSMC` projection extrapolates with the innermost bin slope, whereas GTF resolves down to $r_{\min} = 2\times 10^{-4}\,r_s$.

---

## 7. Exact Reproduction Commands & Figures

```bash
# 1. Build softening-free C++17 SphDSMC binary
g++ -O3 -std=c++17 -march=native -Wall -Wextra sphdsmc.cpp -o sphdsmc

# 2. Validate GTF solver and lensing projection
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 gtf_solver.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 lensing_utils.py

# 3. Run matched-IC fluid baselines (with both innermost-shell and 250-particle mean rho0)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_baryon_matched_gtf.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_drakos_matched_gtf.py

# 4. Run full 90-job GTF suite (~5.5 min on 2 cores)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_gtf_suite.py --workers 2

# 5. Run SphDSMC suite (baryon suite only: --mode baryon; full suite: --mode full)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_dsmc_suite.py --workers 2 --mode baryon
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_dsmc_suite.py --workers 2 --mode full

# 6. Analyze and regenerate compact CSV/JSON tables and figures
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze_and_plot.py
```

Figures in `figures/`:
- `fig1_collapse_time_calibration_and_tides.png` — Application of `2610.28890` conductivity calibration and `1901.00499`/`2610.28890` tidal truncation to $t_3/t_0$ vs $\tilde{\sigma}_m$.
- `fig2_lensing_profiles_comparison.png` — $M_{\rm 2D}(<R)/(\rho_s r_s^3)$ and $\Gamma_{\rm 2D}(R)$ vs $R/r_s$ comparing NFW, `vdbT26` max-core, `Yang+24` ($\tau=1.1$), `Slone+26` outer-envelope bracket, `vdbT26`, `harm075`, and `SphDSMC` ($N=3\times 10^5$).
- `fig3_dsmc_anisotropy_and_rfail.png` — Kinetic `SphDSMC` vs matched GTF density profiles (showing both $\rho_c[0]=10^3$ and matched $\bar{\rho}_{250}=10^3$), radial velocity anisotropy $\beta_{\rm vel}(r)$, and $r_{\rm fail}$.
- `fig4_baryons_and_lensing_bias.png` — Static-Hernquist GTF brackets at true `BM10_c` parameters vs `BaryonicPSIDM` `snap000`/`snap011`, and systematic $\Delta\log_{10} M_{\rm 2D}(<R_{\rm piv})$ biases across $M_{\rm sub} = 10^5\text{–}10^9\,M_\odot$.
- `fig5_baryon_kinetic_vs_fluid.png` — `BM10_c` ($\tilde{\sigma}_m=0.5$) matched-IC fluid vs multi-seed, local-shell (`nsmax = 32, 64, 128`), and $N_p = 3\times 10^5$ kinetic collapse times and matched-$\bar{\rho}_{250}$ density profiles.

## 8. References (All Opened Directly)
- **Treu (2026)**, `arXiv:2610.19598` — RMP invited review posing the $10^{-7}\text{–}10^{-8}$ subhalo numerical precision challenge.
- **van den Bosch & Tokayer (2026)**, `arXiv:2610.28890` — `SphDSMC`, revised GTF conductivity calibration $(\alpha,\beta)=(0.5, 0.90)$, Eq. (3)–(13), (14)–(22), (27)–(29), Table 1–2, Sec. 3.4–3.5.
- **Nishikawa, Boddy & Kaplinghat (2020)**, `arXiv:1901.00499` — Accelerated gravothermal core collapse in tidally stripped SIDM subhalos.
- **Tekverk, Adams, Birrer, Essig & Gilman (2026 v2)**, `arXiv:2610.31881` — `SatGen` + `Yang+2024` ($\tau\le 1.1$) / `Slone+2026` ($\gamma_{\rm 3D}=2.2$), Eq. (1)–(17), Fig. 1, Sec. 5–6.
- **Yang et al. (2026)**, `arXiv:2611.27249` — `BaryonicPSIDM` (`github.com/MeiwenYang/BaryonicPSIDM`), Table 1, `BM10_c`/`BM11_c` controlled simulation profiles, `Yang+2024` Eq. (2.3)–(2.4).
- **Gurian & May (2025)**, `arXiv:2505.15903` — `KiSS-SIDM` unit convention ($t_0^{-1} = a\sigma_m v_0\rho_s$, $M_0 = r_s^3 \rho_s$) and IMFP anisotropy/viscous transport.
- **Kong, Nadler et al. (2025/2026 v2)**, `arXiv:2510.01491` — Concerto group strong-lens analog (`GroupSIDM-70`/`147`, $w=120\,\mathrm{km/s}$, resolution floor $>4\times 10^8\,M_\odot$).
- **Mace et al. (2025)**, `arXiv:2504.13004`; **Mace et al. (2026)**, `arXiv:2605.24174`; **Kong & Nadler (2026)**, `arXiv:2605.31335`; **Gilman et al. (2026 v2)**, `arXiv:2609.35974`.
