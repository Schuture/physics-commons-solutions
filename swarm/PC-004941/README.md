# PC-004941: Effect of Subhalo Clustering on Primordial Black Hole Lensing Bounds

Authoritative semi-analytic upper-bound envelope on the microlensing weakening factor
$W_{\max}(M_{\rm PBH}) = f_{\rm PBH}^{\max,\mathrm{clustered}} / f_{\rm PBH}^{\max,\mathrm{smooth}}$
for monochromatic PBHs across $M_{\rm PBH} \in [10^{-10}, 10^2]\,M_\odot$, using continuous two-body evaporation (`spitzer_linear`), sightline-resolved $R_E(x)$ lensing integration, Ly-$\alpha$ shot-noise bounds, validated dynamical limits on massive compact objects (with no flat high-mass extrapolation above $10^4\,M_\odot$), explicit single-object Planck CMB accretion brackets, and—for single-field local non-Gaussian inflation—Planck 2018 dark-matter isocurvature and COBE/FIRAS spectral-distortion bounds.

> **Note on superseded files:** Earlier step-evaporation / midpoint-only outputs (`wmax_envelope.csv`, `results_summary.json`, and earlier step-evaporation values such as `126.56`, `97.46`, and `62.01`) have been removed and superseded by the continuous-evaporation, sightline-resolved outputs listed below.

## Summary of Revised Results

- **Branch A (scanned $(M_{\rm cl}, R_{\rm cl})$, no spectral-distortion limit, continuous `spitzer_linear` evaporation + dynamical compact-object bounds, *no collective CMB accretion limit applied*):**
  - Because ultra-faint dwarf (UFD) dynamical heating above $M_{\rm cl} \sim 10^4\,M_\odot$ depends on the constraining UFD halo mass and encounter sampling, the headline brackets two validated dynamical models (both with Galactic halo wide binaries `1406.5169` and globular cluster disruption `2002.12778` Eq. 76):
    1. **Single-galaxy Eridanus II high-mass branch (`A_EriII_eq77`):** Brandt (2016, `arXiv:1605.03665`) Fig. 3 fiducial compact UFD (`UFdwarfs.txt`) for $M \le 10^4\,M_\odot$ joined to the single-galaxy Eridanus II incredulity branch $f < M/10^6\,M_\odot$ above $10^4\,M_\odot$ (Carr et al. 2021, `arXiv:2002.12778` Eq. 77). Peaks at **`19.41`** at $3.16\times 10^{-7}\,M_\odot$ (`4.18` at $10^{-10}$, `11.37` at $10^{-9}$, `5.78` at $10^{-8}$, `14.54` at $10^{-7}$, `15.65` at $10^{-6}$, `12.03` at $2\times 10^{-6}$ [`12.89`–`13.56` on finer grids], `7.38` at $10^{-5}$, `2.96` at $10^{-4}$, `1.99` at $10^{-3}$, `1.15` at $5\times 10^{-3}$, `1.02` at $1\,M_\odot$, `1.01` at $30\,M_\odot$, `1.00` at $100\,M_\odot$). Using literal `2002.12778` Eq. (77) below $10^4\,M_\odot$ gives `3.22` ($10^{-10}$), `7.99` ($10^{-9}$), `3.95` ($10^{-8}$) and the same values for $\ge 3.16\times 10^{-8}\,M_\odot$.
    2. **First-principles Segue 1 direct + tidal heating (`A_GR24_nomig` / `A_GR24_mig`):** Graham & Ramani (2024, `arXiv:2311.07654`, PRD 110, 075011, Eqs. 14–39) for $M_{\rm UFD}=10^9\,M_\odot$ with explicit $\ge 3$-pass sampling, $\ge 3$-cluster halo occupancy, and host-tidal clump survival $\bar\rho \ge 25\,M_\odot\,\mathrm{pc}^{-3}$ (`arXiv:2404.01378`). Without migration (`A_GR24_nomig`), $W_{\max}$ peaks at **`11.44`** at $10^{-9}\,M_\odot$ (`4.22` at $10^{-10}$, `5.81` at $10^{-8}$, `6.67` at $10^{-7}$, `5.50` at $3.16\times 10^{-7}$, `4.47` at $10^{-6}$, `3.96` at $2\times 10^{-6}$, `2.86` at $10^{-5}$, `2.42` at $10^{-4}$, `1.91` at $10^{-3}$, `1.14` at $5\times 10^{-3}$, `1.03` at $1\,M_\odot$); including dynamical-friction migration (`A_GR24_mig`) lowers $10^{-7}\text{--}2\times 10^{-6}\,M_\odot$ to `6.35`, `5.22`, `3.88`, `3.27`.
- **With single-object Planck CMB accretion applied inside $R_{\rm Bondi}(M_{\rm cl}, z=600)$ (`A_CMB_Agius24` / `A_CMB_Serpico20`):** Both UFD models yield identical results: **`2.09`** ($10^{-10}$), peak **`3.57`** at $3.16\times 10^{-10}$ (`3.83` for Serpico+20), **`2.64`** ($10^{-9}$), **`1.20`** ($10^{-8}$), **`1.82`** ($10^{-7}$), **`1.95`** ($3.16\times 10^{-7}$), **`2.03`** ($2\times 10^{-6}$), **`1.99`** ($10^{-5}$), **`1.83`** ($10^{-4}$), **`1.61`** ($10^{-3}$), **`1.10`** ($5\times 10^{-3}$), **`1.02`** ($1\,M_\odot$).
- **Branch B (single-field local non-Gaussian inflation + COBE/FIRAS):**
  - Scale-independent $f_{\rm NL}$ obeying the exact Planck 2018 isocurvature bound ($-0.0327 < b f_{\rm PBH} < 0.0308$): **`1.00` at all masses** across all three models (`B_broad_pert`, `B_twoscale_lin_FIRAS`, `B_nonpert_FIRAS_isocurv`).
  - Scale-dependent $f_{\rm NL}(k_{\rm CMB})=0$ under COBE/FIRAS (no CMB accretion): brackets **`4.04–4.09`** ($10^{-10}$), **`10.80–10.93`** ($10^{-9}$), **`5.42`** ($10^{-8}$), **`5.65–13.63`** ($10^{-7}$), **`5.53–18.52`** ($3.16\times 10^{-7}$), **`3.66–11.37`** ($2\times 10^{-6}$), **`2.85–7.05`** ($10^{-5}$), **`2.46–2.86`** ($10^{-4}$), and **`1.00`** ($\ge 5\times 10^{-3}\,M_\odot$) across `GR24_nomig` to `EriII_eq77` ($\le 2.20$ with Agius+24 CMB accretion); PIXIE and Voyage2050 give **`1.00` everywhere**.

## Files in This Folder

- `solution.md`: Complete technical write-up, equations, headline/sensitivity/convergence tables, UFD encounter-counting audit, limitations, and citations.
- `result.json`: Structured summary of the revised claim and verification.
- `ISSUE.md` / `RESPONSE.md`: Platform issue text and review response.
- `sightline_resolved.py`: **Authoritative** sightline-resolved solver generating `sightline_resolved.{csv,json}`, `sensitivity_table.csv`, and `ufd_encounter_audit.json`.
- `ufd_bounds.py`: First-principles Graham & Ramani (2024) Segue 1 ODE solver, Carr et al. (2021) Eqs. (76)–(77), Brandt (2016) Table 1 encounter-counting/Poisson occupancy audit, and stochastic Poisson-encounter MC + Plummer finite-size softening validation (`--validate` $\to$ `ufd_mc_validation.json`).
- `solve_pc004941.py`: Shared physics library and 5-benchmark suite (`--benchmarks-only` $\to$ `benchmarks.json`).
- `branch_b_and_checks.py`: `B_broad_pert` compaction check, midpoint Branch B cross-check, and finite-lens `re_factor` sweep (`branch_b_exact.{csv,json}`, `extra_checks.json`).
- `diagnostics_extension.py`: $z=600$ collective accretion thermodynamics, local 2D fine-box polish, and transient-USR $|f_{\rm NL}|$ cap sweep (`diagnostics_extension.json`).
- `data/`: Digitized constraint curves (`bradkav/PBHbounds`) and `tkachev2026_data.json` (`arXiv:2607.09918`).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u sightline_resolved.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u solve_pc004941.py --benchmarks-only
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u branch_b_and_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u diagnostics_extension.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u ufd_bounds.py --validate
```
