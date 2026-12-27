# PC-015920: Quasi-Equilibrium Validity for Transcriptional Control of *Drosophila* Gap Genes

## Summary

Within the class $\mathcal{E}$ of connected finite-state continuous-time Markov promoter models satisfying exact detailed balance (zero entropy production, $\dot S \equiv 0$) for all transcription factor (TF) concentrations $f > 0$ with mass-action linear TF binding:

- **Minimal state-number bounds (Theorem 1):** Exact concentration-independent switching correlation time $T_C(f) \equiv \tau$ with non-constant $P_{\rm ON}(f)$ is impossible for $N \le 3$, for $N = 4$ unless $P_{\min} = 0$ and $P_{\max} = 1$, and for $N = 5$ with $0 < P_{\min} < P_{\max} < 1$. Explicit exact zero-EPR constructions exist at $N = 4$ ($P_{\min}=0, P_{\max}=1$), $N = 5$ ($P_{\min}=(E+1)^{-1}, P_{\max}=1$), and $N = 6$ ($P_{\min}=(E+1)^{-1}, P_{\max}=E/(E+1)$).
- **Affinity-span bound (Theorem 2):** For two-row $M$-site reversible ladders with uniform per-site binding rate $\kappa$, per-site unbinding rates within a ratio $\Omega = b_{\max}/b_{\min}$, and symmetric endpoints $P_{\min} = (E+1)^{-1}$, $P_{\max} = E/(E+1)$, detailed balance requires $\Omega^M \ge E^2$ (excluding $M \le 5$ at $E = 10^3, \Omega = 10$).
- **Gap-gene-like reversible models ($M \ge 6$, $E = 10^3$, $b_e \in [6, 60]\,\mathrm{min}^{-1}$, $K = 6\,\mathrm{mRNA\,min}^{-1}$, $T_M = 20\,\mathrm{min}$):**
  - **30-state ($n = 7$, $M = 14$) exact MWC-squared model at $T_C = 1.370\,\mathrm{min}$ ($V = 1/T_C = 0.730\,\mathrm{min}^{-1}$):** $P_{\max}/P_{\min} = 1000$, TF residence times $1.0\text{–}7.15\,\mathrm{s}$ ($b_e \in [8.39, 60.0]\,\mathrm{min}^{-1}$), promoter rates $[7.29 \times 10^{-4}, 0.729]\,\mathrm{min}^{-1}$, Hill coefficient $n_H = 3.198$, $f_{0.99}/f_{0.01} = 30.55$, autocorrelation mismatch $\Delta_{\rm AC} = 5.00 \times 10^{-3}$ (continuous supremum $5.01 \times 10^{-3}$), and full Master-equation channel capacity $I = 1.8212\,\mathrm{bits}$.
  - **Same 30-state model rescaled to match Zoller et al. (2026) NEQ switching speed $V = V_{\rm NEQ} = 0.798\,\mathrm{min}^{-1}$ ($T_C = 1/V_{\rm NEQ} = 1.254\,\mathrm{min}$):** promoter rates $[7.97 \times 10^{-4}, 0.797]\,\mathrm{min}^{-1}$, $\Delta_{\rm AC} = 5.46 \times 10^{-3}$ (continuous supremum $5.48 \times 10^{-3}$), and $I = 1.8458\,\mathrm{bits}$ (compared with Zoller et al.'s best-fit 4-state NEQ cycle: $I = 1.8164\,\mathrm{bits}$ at $V = 0.798\,\mathrm{min}^{-1}$ and $\Delta_{\rm AC} = 4.98 \times 10^{-2}$).
  - **Optimized bounded-rate ladders ($M = 6, 7, 8, 10$; $N = 14, 16, 18, 22$):** simultaneously achieve $b_e \in [6, 60]\,\mathrm{min}^{-1}$, flatness $0.687\text{–}0.919$ over full $c \in [0, \infty]$, $n_H = 2.28\text{–}4.97$, $\Delta_{\rm AC} \le 3.78 \times 10^{-2}$, and $I = 1.7823\text{–}1.8212\,\mathrm{bits}$ at $V = 0.718\text{–}0.732\,\mathrm{min}^{-1}$.

See `solution.md` for full proofs, derivations, complete comparison tables for both $T_C = 1.370\,\mathrm{min}$ and $T_C = 1.254\,\mathrm{min}$ parameter sets, convergence checks, and limitations.

## Files

- `solution.md`: Complete proofs, model constructions, comparison tables, convergence analysis, and scope/limitations.
- `result.json`: Structured summary of claim, open questions, and verification.
- `verify_theorem1_sympy.py`: Symbolic (`SymPy`) verification of Theorem 1 identities and impossibility steps.
- `test_eq_exact.py`: Analysis of Zoller 4-state NEQ/EQ cycles and exact 5-state and 6-state equilibrium models.
- `test_chain_and_mp.py`: Analysis of the exact 4-state linear chain, cooperative extensions, and 80-digit `mpmath` detailed-balance and $T_C$-invariance checks.
- `test_mwc_and_bounds.py`: MWC-squared exact reversible family construction and rate analysis.
- `compute_info_flow.py`: Exact full $N$-state promoter + mRNA Master-equation channel capacity (Blahut–Arimoto) for both $T_C = 1.370\,\mathrm{min}$ and $T_C = 1/V_{\rm NEQ} = 1.254\,\mathrm{min}$ parameter sets.
- `compute_robustness_and_constraints.py`: Log-normal perturbation robustness, Fisher information spectra, and bounded-rate ladder scans.
- `clean_analysis_and_export.py`: Log-space Boltzmann weight analysis and bounded-rate ladder optimizer.
- `run_final_checks.py` / `final_checks.json`: Zoller Fig. S2 check, general 4-state EQ bounds, $\tau$-grid convergence, and exported bounded-rate $M = 6, 7, 8$ parameters.
- `verify_fixes_export.py` / `verified_metrics.json`: Full-range endpoint evaluation, Steep $M = 10$ export, exact analytic $n_H$ and $f_{0.99}/f_{0.01}$, `mpmath` $\tau_{\rm int}$ verification, and complete single-parameter-set metrics for both $T_C = 1.370\,\mathrm{min}$ and $T_C = 1.254\,\mathrm{min}$.
- `mwc_and_minimal.json`: Sweep across MWC-squared $n = 1\text{–}14$ and minimal models at $T_C = 1.370\,\mathrm{min}$.

## Reproduction

From this directory (single CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_theorem1_sympy.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 test_eq_exact.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 test_chain_and_mp.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_info_flow.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_robustness_and_constraints.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_final_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_fixes_export.py
```
