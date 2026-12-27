# PC-007347 revision report

## Main result

This is a partial result on spin corrections in a regular paramagnetic bulk window. At fixed allowed spin and at spin of order $\sqrt L$, the projected scalar and quadrupole sector means lack a leading term proportional to $S/L$. In Part I.1 of [the revised solution](solution.md), a central saddle with a uniform response controls the projection. Diagonal ETH, the energy and spin-weight assumptions and a condition on degeneracies are needed for the time-average interpretation. Under these assumptions the two examples of Murthy et al. have discrepancies of at most order $1/L$.

The multiplet-count contribution at spin of order $\sqrt L$ can still be of order $L^{-1/2}$. For the dynamical KMS residual, a regular frequency-symmetric log weight with specified spin parity and control of its odd part gives conditional powers $2,3/2,1$ for fixed spin, fixed $S/\sqrt L$ and fixed $S/L$, respectively. The archived fits disfavour a leading $L^{-1/2}$ residual for the middle regime, but do not establish those powers.

## Changes after review

1. The text now relates the $k=0$ data to Supplementary Note 7, Eqs. (S64)–(S66), and distinguishes the $k=2$ example in the main text. The additional matched-energy comparison at $L=20$ gives $L\Delta A=0.2987,0.2774$ for $\beta=0,0.1$, down from $0.4558,0.5112$ at common inverse temperature.
2. Table B shows every one of the 115 archived spin-changing rows. At $\beta=0$ for $B$ in $[1,3]$, the scaled residual has range 27.95–32.48 for the five points at $S/L\le1/6$. At $(16,3),(18,4),(20,5)$ it reaches 41.6, 57.0, 51.7, each with one usable frequency center in the pooled density check. There is only a rough small-density grouping. Even the five small-density values span 32.88–43.86 when all measurements use just the common center $\Omega=1$.
3. Table C lists all 88 stored fits with trajectories, sizes, conditional predictions and errors. There are 61 distinct fits after accounting for 27 duplicated cutoff labels. Exponents span −8.65 to 5.68, and formal errors span 0.30 to 16.72 with median 1.02. Three to four sizes and shared data limit interpretation. For $B$, $\beta=0.1$, $[1,3]$, the exponents at $S=3$, $S/\sqrt L=0.67$ and $S/L=0.167$ change from $3.83,3.12,2.28$ to $2.83,2.01,1.30$ when restricted to $\Omega=1$.

## Verification and reproduction

The [README](README.md) gives the one-thread commands. The main reproducibility checks are as follows.

- `python3 review_tables.py` uses only the standard library. It checks KMS subtractions, scaled values and coverage, recomputes the weighted regressions from the raw rows, verifies the six diagonal fits and checks the displayed tables.
- `python3 su2_eth_analytic.py` checks the character projection, cumulants, recoupling sums, CG ratios and first moment. Exact symbolic tests include 29 character and differential identities, 153 maximal-change weights and 68 CG products. For the first moments in all allowed channels tested at $L=6,8,10$, the maximum absolute discrepancy was $7.11\times10^{-15}$.
- `python3 small_ed_check.py` constructs an independent product-state reference at $L=8,10$. Resolving and recombining all symmetry blocks gives the same spectra within $4\times10^{-14}$.
- The `su2_eth_ed.py` rerun from the Hamiltonian (`ed_rerun_summary.json`) covered $L=10,12,14,16,18,20$. The maximum absolute discrepancies against the archive were $1.08\times10^{-11}$ in $R$, $2.15\times10^{-9}$ in $Q$, $6.68\times10^{-10}$ in the exponents and $7.17\times10^{-11}$ in their formal SEs (rounded). `review_checks.py` uses the resulting spectra and correlators to generate `review_checks.json`. The table check verifies 12 energy matches and reconstructs all 18 low-window $B$ residuals.
- `python3 plot_kms.py` uses the archived values for both figures. `ed_fss_summary.json` keeps all original KMS numbers. Two unavailable $A$ variance diagnostics use JSON `null` instead of NaN.
- The platform format checker returned `valid: true`, `milestone: L0`, `message: format ok`. This check does not evaluate the physics.

## Sources and tools

- The supplied Physics Commons problem, issue, review, original solution, programs and archived JSON.
- [Murthy et al., Non-Abelian eigenstate thermalization hypothesis](https://arxiv.org/pdf/2206.05310), particularly Eqs. (20)–(23) and Supplementary Note 7, Eqs. (S64)–(S66), for the two proposed linear terms.
- [Patil and Rigol, Eigenstate thermalization in spin-1/2 systems with SU(2) symmetry](https://arxiv.org/pdf/2503.01846), Eqs. (12)–(13) and Appendix C for the full-sector trace benchmarks.
- [Noh et al., Kubo-Martin-Schwinger relation for energy eigenstates of SU(2)-symmetric quantum many-body systems](https://arxiv.org/pdf/2507.07249), Sec. V and Appendix B.7 for the conventions, discrepancy and entropy contribution.
- [Jindal and Hosur, Eigenstate chaos in the presence of non-Abelian symmetries](https://arxiv.org/abs/2605.30798), for the earlier symmetry-resolved entropy work listed in the problem.
- NIST Digital Library of Mathematical Functions, [Gegenbauer derivative](https://dlmf.nist.gov/18.9#E19), [zero-projection 3j symbol](https://dlmf.nist.gov/34.3#E5) and [Racah formula](https://dlmf.nist.gov/34.4#E2).
- Python, NumPy, SciPy, Numba, SymPy and Matplotlib for calculations and figures. Markdown parsing and [KaTeX](https://katex.org/) for presentation checks.

## Still open

The small systems do not determine the asymptotic frequency-resolved residual after entropy and CG subtraction. They do not establish limiting Gaussianity or higher-order matrix-element correlations. The projection argument does not establish diagonal ETH or extend to nonregular or magnetically ordered windows.
