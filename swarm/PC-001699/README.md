# PC-001699: Compact-Star Survival Limits on Asteroid-Mass PBHs ($10^{18}\text{--}10^{23}\,\mathrm{g}$)

## Canonical Reproduction Pipeline (≤ 2 CPU cores)

Run from inside this directory:

```bash
export NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=.

# 1. Compact-star EOS/TOV profiles & interior crossing tables (NS + WD)
python3 -u physics_profiles.py

# 2. Exact recovery of Holst, Genolini & Serpico (2025, arXiv:2505.04709) Eqs. (28)-(30), (52)-(53)
python3 -u baseline_holst2025.py

# 3. 3-body DOPRI5 integrator validation (Jacobi, HGS25 Eq. 12, Spitzer impulse, r_match)
python3 -u threebody_validation.py

# 4. Mass-spectrum adaptation of the Ali-Haimoud, Kovetz & Kamionkowski (2017, arXiv:1709.06576)
#    2D Cauchy static tidal distribution (K=200 MC) & GL16 vs DOPRI5 validation
python3 -u make_cauchy_and_gl_validation.py

# 5. Collective K=30 Poisson moving-perturber MC suite (Stages 1-4; checkpointed)
python3 -u kstar_resume.py  # (or kstar_production.py from scratch for Stage 1)

# 6. Convergence table (Stage 5), max_orbits=32000 follow-up (Stage 6), PBH self-perturber diagnostic (Stage 7)
python3 -u finish_conv_and_hi_mo.py

# 7. Exact Poisson-chord continuous-streaming K_mean invariance & NS streaming runs
python3 -u fix_streaming_respawn.py

# 8. High-statistics exact Poisson-chord streaming MC & 2M-sample M0 baselines below m_pert
python3 -u revision_highstat_streaming.py

# 9. Exact disjoint a_1-stratified streaming variance reduction in the rare-event tail
python3 -u stratified_tail_streaming.py

# 10. Stratum-B (a_1 > 2.5 a_{1,min}) audit, N_B=50k & a_cut=4.5 checks, high-N_B direct streaming,
#     impulsive 2D Cauchy / orbit-0 scaling diagnostics, and full-domain uncertainty propagation
python3 -u stratum_b_audit.py

# 11. Independent constant-weight (truncated-Rayleigh) unstratified Clopper-Pearson verification
python3 -u constant_weight_clopper_pearson_check.py

# 12. Publication figures (fig1..fig3.png)
python3 -u make_figures.py
```

## Canonical Outputs
- `solution.md` — full technical report, derivations, ablation tables, $f_{\rm PBH}(m)$ bounds, caveats.
- `result.json` — structured summary of the revised partial result.
- `kstar_results.json` — complete Stage 1–7 numerical results (7 environments, 4 modes, PBH self-perturbers, EOS/drag/$t_{\rm cons}$ brackets, 2 CO WD models, 3-anchor convergence tables, `max_orbits=32000` follow-up).
- `streaming_fix_results.json` — exact Poisson-chord $K_{\rm mean}$ invariance test (`MW_disk_hgs_sig150`) and initial NS streaming runs.
- `revision_highstat_streaming.json` — 2M-sample `M0` baselines and high-statistics exact Poisson-chord streaming rates across all 7 NS environments below $m_{\rm pert}$.
- `stratified_tail_streaming.json` — exact disjoint $a_1$-stratified streaming variance-reduction runs ($a_{\rm cut}=2.5$, $N_A = 200\text{k}\text{--}500\text{k}$) tightening rare-event MC errors at $m/m_{\rm pert} \le 0.49$.
- `stratum_b_audit.json` — Stratum-B ($a_1 > 2.5\,a_{1,\min}$) audit: deterministic Stratum-A/B decomposition of existing unstratified runs, `GC_47Tuc` $N_B=50\text{k}$ and `GalCenter` $a_{\rm cut}=4.5$ checks, impulsive moving-perturber 2D Cauchy scale & 5-band orbit-0 diagnostics, dedicated high-$N_B$ direct Stratum-B streaming (pooled $N_B = 75\text{k}\text{--}253\text{k}$, 0 hits, plus extended stratified `GC_47Tuc` $10^{22}\,\mathrm{g}$), and full-domain propagated ratios, uncertainties, and 95% CL upper limits.
- `constant_weight_clopper_pearson.json` — independent unstratified truncated-Rayleigh constant-weight ($W_{\max}/W_{\min}=1.000000$) Clopper-Pearson 95% CL verification on `GC_M4` $10^{22}\,\mathrm{g}$, `GC_Ter5` $3.16\times 10^{22}\,\mathrm{g}$, and `Dwarf` $10^{21}\,\mathrm{g}$.
- `profiles_summary.json`, `crossing_*.csv` — TOV/polytrope stellar models and interior crossing tables.
- `baseline_hgs25.json` — `arXiv:2505.04709` recovery tables.
- `validation_3body.json`, `cauchy_and_gl_validation.json` — integrator & static tidal CDF validation.
- `fig1_rates_ablation.png`, `fig2_cauchy_convergence_ratio.png`, `fig3_brackets_fpbh_wd.png`.

## Superseded / Audit-Trail Files (DO NOT USE for results)
- `simulate_rates_bounds.py`, `production_results.json`, `validate_hybrid_vs_3body.py`: earlier hybrid `b_ad`-split engine **abandoned** after `direct_kstar_audit.py` (`direct_kstar_audit.json`) revealed a `68×` artificial survival inflation when `b_ad < b_exp` (e.g., `GC_47Tuc` at `3.16e22 g`). Retained solely as audit provenance for `direct_kstar_audit.py`.
