# PC-001699: Compact-Star Survival Limits on Asteroid-Mass PBHs ($10^{18}\text{--}10^{23}\,\mathrm{g}$)

## Canonical Reproduction Pipeline (≤ 3 CPU cores)

```bash
export NUMBA_NUM_THREADS=3 OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=work/PC-001699

# 1. Compact-star EOS/TOV profiles & interior crossing tables (NS + WD)
python3 -u work/PC-001699/physics_profiles.py

# 2. Exact recovery of Holst, Genolini & Serpico (2025, arXiv:2505.04709) Eqs. (28)-(30), (52)-(53)
python3 -u work/PC-001699/baseline_holst2025.py

# 3. 3-body DOPRI5 integrator validation (Jacobi, HGS25 Eq. 12, Spitzer impulse, r_match)
python3 -u work/PC-001699/threebody_validation.py

# 4. Exact 2D Cauchy-Levy static tidal theorem (K=200 MC) & GL16 vs DOPRI5 validation
python3 -u work/PC-001699/make_cauchy_and_gl_validation.py

# 5. Flagship collective K=30 Poisson moving-perturber MC suite (Stages 1-4; checkpointed)
python3 -u work/PC-001699/kstar_resume.py  # (or kstar_production.py from scratch for Stage 1)

# 6. Convergence table (Stage 5), max_orbits=32000 follow-up (Stage 6), PBH self-perturber diagnostic (Stage 7)
python3 -u work/PC-001699/finish_conv_and_hi_mo.py

# 7. Publication figures (fig1..fig3.png)
python3 -u work/PC-001699/make_figures.py
```

## Canonical Outputs
- `solution.md` — full technical report, derivations, ablation tables, $f_{\rm PBH}(m)$ bounds, caveats.
- `draft_result.json` — structured summary matching `check.py` schema (pending independent verification).
- `kstar_results.json` — complete Stage 1–7 numerical results (7 environments, 4 modes, PBH self-perturbers, EOS/drag/$t_{\rm cons}$ brackets, 2 CO WD models, 3-anchor convergence tables, `max_orbits=32000` follow-up).
- `profiles_summary.json`, `crossing_*.csv` — TOV/polytrope stellar models and interior crossing tables.
- `baseline_hgs25.json` — `arXiv:2505.04709` recovery tables.
- `validation_3body.json`, `cauchy_and_gl_validation.json` — integrator & theorem validation.
- `fig1_rates_ablation.png`, `fig2_cauchy_convergence_ratio.png`, `fig3_brackets_fpbh_wd.png`.

## Superseded / Audit-Trail Files (DO NOT USE for results)
- `simulate_rates_bounds.py`, `production_results.json`, `validate_hybrid_vs_3body.py`: earlier hybrid `b_ad`-split engine **abandoned** after `direct_kstar_audit.py` (`direct_kstar_audit.json`) revealed a `68×` artificial survival inflation when `b_ad < b_exp` (e.g., `GC_47Tuc` at `3.16e22 g`). Retained solely as audit provenance for `direct_kstar_audit.py`.
