# [PC-3182] Log-normal curvature bumps fitting NANOGrav 15-yr: at most ~1% PBH dark matter survives (at 99.7% CL) in a second-order Gaussian scan

This folder contains the self-contained analysis, data tables, figures, and verification scripts for **PC-003182** (*Can the scalar perturbations behind a nanohertz background also make primordial black hole dark matter?*).

## Main Result

Scanning purely Gaussian log-normal primordial curvature power spectra over $\Delta \in \{0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00\}$, $\log_{10}(k_*/\mathrm{Mpc}^{-1}) \in [5.5, 9.5]$, and $\log_{10} A \in [-2.4, 0.2]$ against the NANOGrav 15-yr 14-bin Hellings–Downs free-spectrum posterior using exact-RD and Standard-Model QCD-crossover second-order SIGW kernels (`arXiv:2609.29078`), coupled to QCD-aware nonlinear compaction-function critical-collapse PBH mass functions across 11 systematic prescriptions and 95% CL observational limits solved continuously along the constraint boundary — with both the LVK O1–O4a resolvable-binary bounds of Andrés-Carcasona et al. (`arXiv:2605.15749`) enforced directly inside the scan (as a function of mean mass $\langle m \rangle$ and width $\sigma$) and the O1–O4a subsolar search of Kacanja, Soni, Akyüz & Nitz (`arXiv:2602.12115`, independent PyCBC search, not LVK Collaboration) converted consistently from 90% CL $\tilde{f}_{\rm PBH}$ to 95% CL true $f_{\rm PBH}$ via pair-integrated expected detections with Hütsi et al. (2021) suppression $S = S_1 S_2(z=0)$:

- **95.45% CL (3D, $\Delta\chi^2 \le 8.025$):** No parameter point survives (`max f_PBH = 0`) for any tested width under the fiducial QCD SIGW + `TH_NL_QCD` model (continuous 3D tension $2.02\sigma$–$2.70\sigma$; 2D $2.32\sigma$–$3.03\sigma$).
- **99.73% CL (3D, $\Delta\chi^2 \le 14.156$):** All seven tested widths ($\Delta = 0.10$–$2.00$, including $\Delta = 0.25$) survive, with maximum allowed PBH dark-matter fraction **$f_{\rm PBH}^{\max} = 1.11\times 10^{-2}$ to $1.13\times 10^{-2}$** peaking at **$m_{\rm peak} = 0.96$–$1.36\,M_\odot$** ($\langle m \rangle = 0.53$–$0.89\,M_\odot$, $\sigma = 0.39$–$0.79$) under the conservative agnostic O4a envelope (identical to Fig. 1 astrophysics-only), or **$1.11\times 10^{-2}$ to $1.12\times 10^{-2}$** ($m_{\rm peak} = 0.68$–$1.08\,M_\odot$) under direct Fig. 2 SML/Random Subsets.
- **Additive microlensing (`ML_sum <= 1`):** Enforcing stricter additive microlensing alongside O4a caps all seven widths at **$8.74\times 10^{-3}$ to $9.33\times 10^{-3}$** (`agnostic_env`) or **$8.69\times 10^{-3}$ to $8.95\times 10^{-3}$** (`sml`/`rs`).
- **Subsolar conversion sensitivity:** All suppression-consistent 95% CL conversions of `arXiv:2602.12115` yield $f_{\rm PBH}^{\max} \simeq 1.01\times 10^{-2}$–$1.13\times 10^{-2}$ across all 7 widths; rescaling only from 90% to 95% CL on unsuppressed $\tilde{f}_{\rm PBH}$ also lets all 7 widths survive ($3.54\times 10^{-3}$–$9.74\times 10^{-3}$ exact Chen–Huang inversion; $3.76\times 10^{-3}$–$9.78\times 10^{-3}$ via asymptotic $1.2016\times$ factor), with zero 95.45% CL survivors in every case.
- **Caveat:** 64%–100% of the QCD 95% CL (2D) contour area lies at $A > 0.05$, where omitted third-order SIGW contributions can be significant.

See [solution.md](solution.md) for the complete derivation, tables, convergence benchmarks, and systematic comparisons.

## Files

- `solution.md` — Complete writeup, tables, validation benchmarks, and limitations.
- `result.json` — Structured summary of claim, verification, and open questions.
- `qcd_background.py` — Standard-Model QCD-crossover thermal history and $\Phi(a)$ ODE solver.
- `sigw_pta.py` — Exact-RD and tabulated QCD-crossover SIGW evaluators plus NANOGrav 15-yr 14-bin HD KDE likelihood.
- `pbh_abundance.py` — Gaussian nonlinear compaction-function critical-collapse PBH mass-function model (11 prescriptions).
- `constraints.py` — Microlensing, `arXiv:1908.09752`, converted 95% CL `arXiv:2602.12115` (Kacanja et al.), and `arXiv:2605.15749` (Andrés-Carcasona et al.) O4a bounds, plus Hütsi et al. (2021) suppression.
- `run_analysis.py` — End-to-end analysis, continuous constraint-boundary optimization, convergence checks, and plotting.
- `verify_revision.py` — Standalone feasibility, doubled-grid, merger-rate shape, and 2D 99.73% CL audit.
- `results_main.json`, `results_validation.json`, `results_audit.json` — Machine-readable outputs reproducing every reported number.
- `fig1_pta_qcd_vs_rd.png`, `fig2_map_shifts_vs_delta.png`, `fig3_prescription_systematics.png` — Summary figures.
- `data/` — Tabulated SIGW kernels, lattice $g_*(T)$ table, NANOGrav 15-yr HD KDE likelihood, cached scan curves, and digitized observational bounds in `data/bounds/` (including `pbh_Kacanja-subsolar-O1-O4a-rates.txt` and `pbh_LVK-O4a-2605-*.txt`).

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `matplotlib` (1 CPU core, `< 1 GB` RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_revision.py
```
