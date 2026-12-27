# PC-002223 · Testing two-step nucleation with unstable precursors: core-shell threshold, committor sufficiency test, and lattice-gas tests

## Claim

**Partial result.** Full derivations, tables, figures, and caveats are in [solution.md](solution.md) and [result.json](result.json).

## Result

In a spherical core-shell model with core size $c$, shell size $a$, and unstable bulk amorphous phase ($\Delta\mu_{AS} < 0$), adding a thin continuous disordered shell lowers the free energy at fixed core size for $r > 2\xi$ when the spreading parameter $\sigma_{CS} - \sigma_{AS} - \sigma_{CA}$ exceeds $(\xi/(1 - 2\xi/r))(|\Delta\mu_{AS}|/v_0 + 2\sigma_{AS}/r)$.

For a finite, irreducible, reversible continuous-time Markov chain with separable free energy $F_1(c) + F_2(a)$, single-coordinate moves whose rates depend only on the moving coordinate, and whole-slice boundary sets $A = \{c = 0\}$ and $B = \{c \ge c_B\}$ (Section 3.2 of [solution.md](solution.md)), the forward committor depends only on $c$ and the reactive flux, rate, and transition-path duration distribution are independent of $F_2$ and shell mobility, even if the $(n_o, n)$ projection looks sequential. Restricting the reactant to the singleton $A = \{(0, 0)\}$ breaks committor invariance and can make $q$ depend strongly on $a$ even for separable $F_1(c) + F_2(a)$ with the stated product dynamics (Section 5.1: on `R0a_fake_2step_separable` at $D_a = 10^{-4}$, switching $A$ from $\{c = 0\}$ to $\{(0, 0)\}$ changes $\eta_q$ from $0$ to $0.998$, flux ratio $\mathcal{A}$ from $1$ to $0.594$, $q(0, 10)$ from $0$ to $0.530$, and $q(28, a)$ from constant $0.4405$ to $0.4410$–$0.9878$). In any finite reversible Markov chain, the core-only equilibrium-conductance flux bounds the full reactive flux from above ($\mathcal{A} = J_{\rm 2D}/J_{\rm 1D,eff} \le 1$, with equality iff $q$ depends only on $c$), and at fixed free energy varying only shell mobility changes the finite-chain rate by a factor of $2.17$ (with $A = \{c = 0\}$).

The proposed four-regime cutoffs fail the 3D Potts lattice-gas test at $L = 16$ (Sections 6–6.3 of [solution.md](solution.md)). Referring to `R0`–`R3` strictly as input settings with undetermined bulk phase stability (all lattice bulk-bistability, coexistence, and bulk-density claims are withdrawn), all four input settings exceed both $0.5$ cutoffs: input setting `R0` gives reactive shell excess $0.91$ (95% bootstrap CI $[0.71, 1.13]$) and loop area $1.82$ ($[0.96, 2.65]$), and input setting `R1` gives $3.45$ and $9.76$ where near zero was expected. The core-adjusted committor shell slopes $\partial q/\partial a$ for input settings `R1` ($0.00421 \pm 0.00069$) and `R0` ($0.00351 \pm 0.00152$) are not resolved: the difference is $0.00070 \pm 0.00167$, or $0.42$ standard errors under an independent-fit HC1 approximation, with only $5$ of $40$ distinct $(c_0, a_0)$ pairs shared.

On the original NaCl grid ($a_{\max} = 80$, Section 7.1), fast, matched, and slow shell mobilities all return raw algorithm label `R2` at both $15$ mol/kg (fast shell via loop area $2.12 > 0.5$) and $18$ mol/kg (where $\Delta\mu_{AS} = +3.50$ kJ/mol ion favors bulk amorphous material, outside the unstable-precursor question, and increasing $a_{\max}$ to $140$ yields `R3` only by counting the reflecting wall as a minimum). Aqueous urea remains unclassified: no all-atom reactive trajectories or committor shooting were run.

## Notes

- **Scope and open part:** Addresses the request for an operational thermodynamic and kinetic criterion for nucleation with thermodynamically unstable disordered precursors via the local core-shell wetting threshold and the core-only committor/conductance-flux sufficiency test. The heuristic four-regime cutoffs are withdrawn as a decision rule. Aqueous urea remains open.
- **Lattice identifiers and bulk stability:** In all code and data files, `R0_nonwetting`, `R1_wet_fast_rot`, `R2_wet_slow_rot`, and `R3_ripening` (`R0`–`R3`) are historical input-setting IDs only; they do not assign physical regimes or bulk phase behavior. The lattice simulator (`solute_lattice.cpp`) has no bulk mode, and conditional $c = 0$ umbrella profiles (`data/umbrella_windows.npz`) do not establish bulk coexistence or bistability.
- **Boundary sets in the null model:** Core-only committor invariance for separable $F_1(c) + F_2(a)$ and product dynamics $L = L_c \otimes I + I \otimes L_a$ requires whole-slice boundaries $A = \{c = 0\}$ and $B = \{c \ge c_B\}$. See `separable_boundary_check` in `data/master_eq_results.json` and Section 5.1 of [solution.md](solution.md) for the singleton-reactant contrast $A = \{(0, 0)\}$.

## Files and Reproduction

| File | Purpose |
|---|---|
| [solution.md](solution.md) | Complete write-up, derivations, tables, figures, and caveats |
| [result.json](result.json) | Machine-readable claim and audit summary |
| [data/README.md](data/README.md) | Guide to archived CSV, JSON, and NPZ files |
| `verify_theorems_and_master_eq.py` | Finite-chain TPT solves, NaCl/urea parameter mappings, and boundary checks |
| `solute_lattice.cpp`, `run_lattice_suite.py` | 3D Potts lattice-gas simulator and suite runner |
| `lattice_diagnostics.py`, `analyze_and_plot.py` | Shooting regressions, launch bootstrap audit, and figures |
| `verify_revision.py` | Independent numerical verification against archived outputs |

Quick check using the archived data (see Section 9 of [solution.md](solution.md) for full regeneration):

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.tmp/matplotlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_and_plot.py
python3 verify_revision.py
```
