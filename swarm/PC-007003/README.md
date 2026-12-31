# PC-007003: Predictive Excess Surface-Mass-Density Profile $\Delta\Sigma(R)$ for Void–Galaxy Weak Lensing

**Verdict:** `partial`

Zero-free-profile-parameter analytical framework predicting the stacked weak-lensing excess surface-mass-density profile $\Delta\Sigma(R)$ and exact beyond-thin-lens tangential shear $\Sigma_c \langle \gamma_t(\theta) \rangle$ for dark-matter void catalogues in flat $\Lambda$CDM (plus massive-neutrino suppression at fixed $A_s$), validated out-of-sample against 2LPT + particle-mesh (PM) collisionless dark-matter simulations.

Full derivations, tables, convergence checks, and caveats are in `solution.md`; structured summary metadata is in `result.json`.

---

## Summary of Quantitative Results

All theory predictions take only the cosmology and the measured mean enclosed density of each catalogue as input, with **zero profile-shape parameters fitted** to the stacked profiles.

| Regime | Model | Mesh $\Delta x$ [$h^{-1}\mathrm{Mpc}$] | Radial Range | Fractional RMS vs PM | Notes & Source |
|---|---|---:|---|---|---|
| **3D unconstrained** ($\Delta_{18}\le -0.5$) | `1pt+Sph` | 3.91 ($128^3$, 6 boxes) | $0.4\text{–}1.5\,R_v$ ($0.4\text{–}2.5\,R_v$) | **4.16%** (**5.74%**) | vs `1pt+Zel` 9.73% (11.52%); `supplement_selection_and_bias.json` |
| **3D unconstrained** (Fid / Alt cosmo) | `1pt+Sph` | 1.95 ($256^3$, 2 boxes each) | $0.4\text{–}1.5\,R_v$ ($0.4\text{–}2.5\,R_v$) | **1.15%** Fid / **2.54%** Alt (**1.19%** / **2.22%**) | vs `1pt+Zel` 4.88% / 3.89%; `extended_n256_validation.json` |
| **3D greedy** (6 cases, Fid & Alt) | `EP+Sph+2v` (`1v`) | 3.91 ($128^3$) | $0.4\text{–}1.5\,R_v$ | **7.6–16.1%** (**5.3–14.6%**) | Mass-conserving ($\Delta_E(<R_v)$ exact to $<2\times 10^{-4}$); vs `BBKS+Sph` 38.1–43.0%; `theory_vs_pm.json` |
| **3D greedy** (6 cases, ablation) | `EP+Zel+2v` (`1v`, corrected) | 3.91 ($128^3$) | $0.4\text{–}1.5\,R_v$ | **7.6–10.7%** (**6.9–11.2%**) | Ablation only (worse than `EP+Sph` on deepest $d=-0.7$ voids, 10.7% vs 7.6%, and $>2\times$ worse on unconstrained 3D); `theory_vs_pm.json`, `supplement_selection_and_bias.json` |
| **3D greedy** (Fid, 2 cases) | `EP+Sph+2v` / `EP+Zel+2v` | 1.95 ($256^3$, 2 boxes) | $0.4\text{–}1.5\,R_v$ | **14.6–16.7%** / **4.6–9.9%** | `1v`: 12.6–16.2% / 3.3–9.6%; PM $\Delta\Sigma(R_v)$ shifts $+12.3\%$ from $128^3\to 256^3$; `extended_n256_validation.json` |
| **2D unconstrained slabs** (3 geometries, Fid) | `1pt+1LPT` (axisymmetric) | 1.95 ($256^3$, 2 boxes) | $R = 8\text{–}30$ ($12\text{–}45$ for $R_{v,\rm 2D}=18$) $h^{-1}\mathrm{Mpc}$ | **2.7–5.4%** (3.5%, 2.7%, 5.4%) | $0.65\text{–}2.55\,R_{v,\rm 2D}$; vs Linear `1pt` 17.5–26.8%; 2-box SE 1.3–2.4%; axis ratios 1.30–3.23; `extended_n256_validation.json` |
| **2D unconstrained slabs** (3 geometries, Alt) | `1pt+1LPT` (axisymmetric) | 1.95 ($256^3$, 2 boxes) | $R = 8\text{–}30$ ($12\text{–}45$ for $R_{v,\rm 2D}=18$) $h^{-1}\mathrm{Mpc}$ | **4.3–10.9%** (5.4%, 4.3%, 10.9%) | Out-of-sample ($\Omega_m=0.25, \sigma_8=0.90$); vs Linear `1pt` 18.2–25.2%; 2-box SE 4.0–5.2%; `extended_n256_validation.json` |
| **2D greedy slabs** (3 geometries, Fid & Alt) | Linear 2D-peak / `1LPT` 2D-peak | 1.95 ($256^3$, 2 boxes each) | $R = 8\text{–}30$ ($12\text{–}45$ for $R_{v,\rm 2D}=18$) $h^{-1}\mathrm{Mpc}$ | **9.8–27.4%** / **22.1–35.9%** (**9.8–35.9%** overall) | Unmodeled greedy exclusion; $R_{v,\rm 2D}=12$ PM shifts $+52.5\%$ ($R=12$) to $+62.7\%$ ($R=14$) from $128^3\to 256^3$ ($+15\text{–}18\%$ from $192^3\to 256^3$); `extended_n256_validation.json`, `slab_2d_elongation.json` |
| **Beyond-thin-lens lensing** | Full $q(\chi)$ LOS integral | Analytic | $R/R_v \in [0.4, 1.3]$ (OCVF); $R = 6\text{–}30$ (slabs) | **6.38–32.98%** ($R_v=50\text{–}150$); **−4.55%** ($\Delta\chi\approx 100$ slab at $R=12$) | At $z_l=0.48, z_s=0.50$; stays $\le 2.92\%$ (OCVF) and $+0.32\text{–}0.48\%$ (slabs at $R=12$) for $z_s \ge 0.80$; `thin_lens_benchmark.json`, `extended_n256_validation.json` |

**Important caveat on inner 2D slab bins ($R < 0.65\,R_{v,\rm 2D}$):** The headline 2D slab fractional RMS figures (`2.7–5.4%` fiducial, `4.3–10.9%` shifted cosmology, and `9.8–35.9%` greedy) apply to the evaluation range $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=12$ and $R = 12\text{–}45\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=18$ ($0.65\text{–}2.55\,R_{v,\rm 2D}$). In inner bins below $0.65\,R_{v,\rm 2D}$ ($R = 2, 4, 6$ or $3, 6, 9\,h^{-1}\mathrm{Mpc}$), where $|\Delta\Sigma(R)|$ is small ($\le 13\%$ of peak; $0.3\text{–}3.4\%$ at the innermost edge) and noisy (2-box fractional SE up to $76\text{–}139\%$), unweighted fractional differences are much larger—for example `+68.6%` at $R = 3\,h^{-1}\mathrm{Mpc}$ for fiducial `R18_D50` ($0.90\sigma$) and `+87.4%` at $R = 4\,h^{-1}\mathrm{Mpc}$ plus a sign flip at $R = 2\,h^{-1}\mathrm{Mpc}$ for fiducial `R12_D100`. Normalized by each profile's peak $|\Delta\Sigma_{\rm PM}|$, all inner-bin differences remain $\le 2.9\%$ of peak, and the full-range peak-normalized RMS across all radial bins ($R = 2\text{–}34$ or $3\text{–}51\,h^{-1}\mathrm{Mpc}$) is `1.7–3.7%` fiducial and `2.9–7.3%` shifted (`results/slab_inner_bin_audit.json`).

---

## Scope and Open Problems

- **Validated within scope:** Collisionless dark-matter PM simulations ($\Delta x = 1.95\text{–}7.81\,h^{-1}\mathrm{Mpc}$) with Eulerian-grid 3D spherical top-hat and 2D projected-slab void finders, linear Eisenstein–Hu (1998) no-wiggle + massive-neutrino suppression power spectra, and exact axisymmetric beyond-thin-lens LOS integration. Few-percent zero-free-parameter $\Delta\Sigma(R)$ accuracy is demonstrated only for **unconstrained** thresholded 3D spherical and 2D projected-slab regions (within the stated radial ranges).
- **Still open:** Analytical treatment of greedy non-overlapping deepest-first selection ($\mathrm{sep} \ge 2 R_v$) in 3D and 2D, resolution-converged high-resolution $N$-body tests for greedy catalogues, galaxy/tracer HOD bias and redshift-space distortions (RSD), baryonic feedback, multi-plane ray tracing, watershed/ZOBOV/tunnel void finders, and testing on observed weak-lensing shear catalogues (e.g. UNIONS).

---

## Directory Contents

- `solution.md` — Complete technical write-up, quantitative tables, convergence tables, and references.
- `result.json` — Structured claim, verification summary, weakest step, and open items.
- `cosmology_pk.py` — Flat $\Lambda$CDM distances, linear growth $D(z)$, Eisenstein–Hu (1998) no-wiggle transfer function, and massive-neutrino damping.
- `void_theory.py` — Spherical evolution ODE, BBKS minimum profile, mass-conserving excursion-peak Langevin MC solver, thin-lens and exact beyond-thin-lens $\gamma_t(\theta)$ projection, and 2D slab linear + exact-Jacobian 3D axisymmetric 1LPT solvers.
- `pm_sim_validate.py` — Numba-accelerated 2LPT ($z_i=49$) + DKD leapfrog PM simulation and 3D/2D void finders and stackers.
- `run_void_lensing_study.py` — Main 3D/2D study, thin-lens benchmark, convergence tables, cosmological derivatives ($\Omega_m, \sigma_8, M_\nu$), and Figures 1–3 (`--replot-only` regenerates figures from saved JSONs).
- `supplement_checks.py` — Unconstrained 3D checks, pure linear Gaussian greedy control, Point-2 Zel'dovich inversion audit, $N=192^3$ and 1-box shifted-cosmology $N=256^3$ 2D slab checks, and $N=256^3, L=1000$ / $n_\chi=3200$ convergence updates.
- `extended_n256_validation.py` — 2-box fiducial + 2-box shifted-cosmology $N=256^3$ multi-geometry 2D slab (`R12_D50`, `R18_D50`, `R12_D100`), 3D unconstrained/greedy, beyond-thin-lens slab checks, and Figure 4 (`--replot-only` regenerates Figure 4 from saved JSON).
- `convergence_and_ratio_check.py` — Larger-radius (`R18_D50`) $N=128^3\to 192^3\to 256^3$ resolution ladder, $N=256^3$ cosmological response ratio $\Delta\Sigma_{\rm Alt}/\Delta\Sigma_{\rm Fid}$, and fixed-depth 2D slab $M_\nu$ check.
- `slab_inner_bin_audit.py` — Reproducible inner-bin ($R < 0.65\,R_{v,\rm 2D}$), outer-bin, peak-normalized, lattice-vs-area binning, and 2-box $N=256^3$ pure linear Gaussian 2D-slab null-test audit across all six $N=256^3$ 2D slab cases.
- `results/*.json` — Saved numerical outputs from all scripts (9 JSON files).
- `figures/*.png` — Figures 1–4.

---

## Reproduction Commands

```bash
# 1. Self-checks on cosmology/P(k) and analytical void theory
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 cosmology_pk.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 void_theory.py

# 2. Main study (6x N=128^3 + convergence + 2x N=256^3 + alt cosmo + 2D slabs + derivatives; ~17 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u run_void_lensing_study.py --pm-N 128 --pm-seeds 6 --do-256

# 3. Supplemental checks (~12 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u supplement_checks.py

# 4. Extended N=256^3 multi-geometry 2D slab & 3D validation (~12.5 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u extended_n256_validation.py

# 5. R_v,2D=18 convergence ladder & N=256^3 cosmological response ratio check (~3.5 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u convergence_and_ratio_check.py

# 6. Inner-bin, outer-bin, peak-normalized, lattice-binning, and pure-Gaussian null-test audit (~2 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u slab_inner_bin_audit.py
```
