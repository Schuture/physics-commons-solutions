# Reproducing the checks

Run from the parent directory, alongside `solution.md`. Use Python 3 with NumPy and SciPy. Integration requires Bash and `g++` with C++17. All integrations are serial. Use a fresh output directory for each comparison. The default is `repro_out`. The commands below leave the archived files in `data` intact.

| Command | Operation |
|---|---|
| `bash run_all.sh --audit` | Compute all scalar checks. Reconstruct diagnostics from the archive, compare the four JSON files and all manuscript table rows, and test the solver benchmarks in the saved data. No integration. |
| `python3 step_certificate.py --fractions` | Verify the scalar upper and lower bounds using direct rational arithmetic. |
| `OUT_DIR=test1 bash run_all.sh --smoke` | Compile both solvers and run the four shortest tests. |
| `OUT_DIR=test2 bash run_all.sh --short` | Add two uniform step sizes and check refinement. |
| `OUT_DIR=test3 bash run_all.sh --case p25_096_N256_du04` | Integrate one specified case and analyze it. Substitute any tag from `cases.tsv`. |
| `OUT_DIR=test4 bash run_all.sh --key` | Integrate the `key` cases and run the scalar checks. |
| `OUT_DIR=test5 bash run_all.sh --full` | Run the short tests, `key` cases and the `grid` study, then verify their diagnostics. |
| `OUT_DIR=test6 bash run_all.sh --archive` | Additionally attempt the auxiliary and legacy cases. Some of the longer runs can be very slow. |

Use `python3 tables.py` to print the data rows in Sections 2.2, 2.5 and 3, or `python3 tables.py --check` to verify their rounding against the manuscript. The default for `run_all.sh` without options is `--smoke`. For direct analysis of an existing run directory use `python3 analyze_pc005690.py data --require full --out recomputed.json`. The `--require full` option checks for all `key` and `grid` cases. Without `--out` the analyzer updates `summary.json` **in the given directory**.

## Case manifest and data quality

[The manifest](../cases.tsv) maps each tag to `runs/TAG.dat` and, if recorded, `profiles/PROFILE_profile.txt`. Its fields are the group, tag, powers $p,s$, mixture weight $\lambda$, starting temperature $T$ (a negative input means $\beta=0$), requested final time, number of mapped grid points $n$, target log step $d$, map scale and profile prefix. A dash means no profile is required. The grid is determined by the requested time and map scale. Changing the end time can change earlier discretization errors even with the same $n,d$. For the common-grid check of Section 3.3, scale is set to $10^6/t_{\max}$, so the product entering the mapping is fixed. The audit compares the actual $\theta$ nodes with those of the $10^6$ run.

- `key` and `grid` contain the reference and sensitivity runs. All numbers in the main tables have matched traces and were regenerated with the fixed uniform-grid startup (`dmfe_fast.cpp` and `dmfe_uniform.cpp`, correcting the diagonal initial-condition factor at $j=n$). The `short/` benchmarks were regenerated with the same fix.
- `archive` contains additional original benchmarks and sweeps. In particular, five $3+4$ traces ended early. `reached_tmax` is false for these traces. They are analyzed at their actual last printed times. A rerun with the same target can go further. Some long, coarse $2+5$ traces have jumps discussed in Section 3.3. They are retained for diagnosis.
- `profile` denotes older profiles supplied without traces. The header and mapped grid fix the output time, grid size and mapping. Names identify the mixture and temperature. The listed target steps for these rows are reconstruction settings based on the other sweeps. They are not recorded in the original profiles. These rows are excluded from the numerical claims. The archived arrays themselves suffice to recompute their overlap and response diagnostics.

The full integrations can take much longer than the audit. Numerical details of the adaptive step sequence can vary across builds. The audit checks postprocessing of fixed data to floating-point tolerances. It does not assume bitwise agreement between different integrations. All table values are rounded after computing with the recorded precision.

## Numerical columns

- The columns in `runs/` are $t,Q(t),R(t,0),\mu(t),E(t),F(t,0),D(t)$. Here $F(t,0)=-\chi_t$ by mapped spline quadrature and $D$ is the left side of (5) minus its right side. The startup row at $t=2$ uses zero placeholders for the last two columns. Subsequent rows are sampled in $\log t$, plus the endpoint. `max_printed_energy_rise` and `max_abs_dV` refer to printed rows only.
- `short/` contains four fast or uniform checks and two extra uniform refinements. The uniform solver prints just the first five columns. `verify_revision.py` compares its energies and overlaps and checks the pure two-spin benchmark with scaled Bessel functions.
- In `profiles/` the columns are $\theta=u/t$, $u$, $C(t,u)$, $R(t,u)$, $F(t,u)$ and $X(t,u)$. Here $F$ is minus the integrated response from $u$ to $t$ by trapezoids, and $X=R/\partial_uC$ uses finite differences with a guard against zero denominators. The postprocessor integrates $R$ directly and avoids dividing by a noisy derivative to compute the moments.
- The analyzer reconstructs the map and natural cubic splines in the uniform coordinate $y$, including $t\,d\theta/dy$ in the weights. It checks the matched $Q,R,\chi,\mu,E$ against the trace. With the solver's clipping of the arguments to $f'$ and $f''$ it recovers the recorded energy and reaction. It also computes the raw monomial moments without clipping. `E_clip_shift` and `mu_clip_shift` are clipped minus raw values on the same profile.
- `Delta_mem` is $Q-R(t,0)-\beta\chi_t f'(Q)-D$, using the trace and the printed residual. `memory_fraction` is $[R(t,0)+\Delta_{\rm mem}]/Q$. An unmatched profile only gives the proxy $Q-\beta\chi_t f'(Q)$ for the combined memory before removing the residual.
- `step_C1` and `step_gap` insert the observed $Q$ into (14)–(15). `response_below_step` integrates up to the first crossing, provided later samples stay above the cut. The suffix `_trap` denotes a separate trapezoidal estimate with a linearly interpolated crossing. `response_before_one` integrates to fixed $u=1$. These are finite-time diagnostics. `radial_term` and `s_term` sum to the raw gap by the last identity of Section 3.3. `moment_error` measures agreement of the algebraic decompositions on the same data.

## Derived files

- `summary.json` contains the trace and profile diagnostics. $E_W$ in the analyzer uses the one-step reference for the tabulated runs. The optional slopes of benchmark traces are finite-time fits only.
- `theory_table.json` contains weak-reference inputs and auxiliary scalar estimates from `theory_exact.py`. The legacy filename does not indicate exact numerical precision. For $p=2$, `T_lin` is the weak-side lower bound $2\lambda\chi_W$ for the **formally continued** Eqs. (1)–(4) only; marginal stability forces $\chi_W\le 1/\sqrt{2\lambda}$ and $2\lambda\chi_W\le\sqrt{2\lambda}\le T_K\le T_d$, so `T_lin` gives no bound on $T_{cu}$ for the Gibbs protocol in the problem (Section 2.2). `T_nogo_M1` is a maximum from the two step constraints. `T_fol` uses the additional empirical FFRT relation. Neither determines $T_{cu}$. Other state-following and scan fields are retained for comparison.
- `step_bounds.json` lists a rational witness $C_1$, strict bounds on the supremum allowed by (8) and (14), and interval counts. `step_certificate.py` regenerates the full dyadic cover with exact comparisons.
- `moment_tests.json` gives exact fractions for the manufactured profiles in Section 2.5. The field `required_memory_over_q` is what (7) would require of a trajectory with those moments. The test constructs no trajectory.
