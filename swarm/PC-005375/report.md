# PC-005375 revision report

## Result

The revised claim is partial. Theorem A gives a conditional zero-flash law in DVS-CPQM variants with a common compact causal cutoff. With the gap, locality, Reeh–Schlieder and isolated-point hypotheses in `solution.md`, for almost every Poisson sprinkling every unit-trace trace-class initial operator satisfying restricted positivity assigns zero probability to every finite history containing a flash. This prevents a nonzero GPSL rate for such preparations. It does not identify the allowed initial operators with the vacuum.

The proof beside Theorem A shows that a nonzero Lorentz-invariant smearing function of Piccione's Eqs. (14)–(15) cannot have compact support. Each nonzero timelike value persists on a past hyperboloid of unbounded coordinate time. With $r_C=1$, Eq. (98) gives $0.035345116$ at both $(-1,0)$ and $(-17/8,15/8)$ in the boost plane. Only the first remains after the cutoff $z^0\ge-2$. The fixed compact cutoff already gives up the boost symmetry in (i). Step 2 identifies where it enters the proof.

The issue text and numbered reply are in `issue.md` and `RESPONSE.md`. The machine-readable verdict in `result.json` is `partial`. The other obstructions B1, B2 and C have separate hypotheses.

## Reproduction

Read the analytical arguments in `solution.md`. From the directory containing `verify_flash_obstructions.py` run

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error verify_flash_obstructions.py
```

The checks use Python 3, NumPy and SciPy. The run with Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3 ended with `ALL CHECKS PASSED.` Section 0 checks the boost example with exact rational coordinates. Section 2 uses finite examples, including an independent-count illustration of A3's coefficient. The coupling printed in 2(a) now matches the evaluation at $\Upsilon=0.5$. Section 3(c) checks the energy trial calculation by two-state diagonalization and quadrature. The earlier energy value at $\epsilon=0.0416$ was a trial value. At $|k_i|\le8$ the corrected minimum over that family is $-0.012946589$ at $\epsilon=0.083137636$. Section 3(d) uses extra precision for the cancellation in the timelike spectral weight at large argument and compares two quadratures. The numerical examples do not certify the field-theoretic results.

From the task root, `python3 check.py submission` gives `valid: true` and `format ok`. The checker tests file format only.

## Sources and tools

- The supplied problem, posted issue, numbered review, original solution, metadata and script.
- [Piccione, A Flash-Based Relativistic Collapse Model for Quantum Fields](https://arxiv.org/pdf/2610.10980). Eqs. (14)–(16), (19), (38), (80)–(82), (98)–(100), (108), (113)–(114), (D1), (H5), (H8) and (H12) specify the profiles, dynamics, history rule and the expressions compared in A3 and D. Section IX F discusses the rate problem.
- [Piccione and Bassi, Hybrid Classical-Quantum Newtonian Gravity with stable vacuum](https://arxiv.org/abs/2502.04996) for the GPSL target and [Myrvold, Relativistically Invariant Markovian Dynamical Collapse Theories Must Employ Nonstandard Degrees of Freedom](https://arxiv.org/abs/1709.03219) for the Markovian comparison.
- [Physics Commons #7445](https://github.com/OpenRSI-Foundation/physics-commons/issues/7445) for the prior nonstandard transport example. The remaining background references from the submission are listed in `solution.md`.
- Source checks used the arXiv site and the GitHub issue record. The submitted numerical program uses the Python standard library, NumPy and SciPy. Independent checks used SymPy for algebra and mpmath for high-precision arithmetic. Markdown checks used Mistune, KaTeX and Playwright. None of those additional tools is needed to run the submitted program. The original format checker was unchanged.

## What remains open

These results establish neither a model satisfying (i)–(iv) nor their general incompatibility. Even for trace-class operators the all-orders history inequalities with noncompact invariant profiles are unresolved here. Proposition A3's unsubtracted full-past integral and its separate conditional second-order calculation do not close that gap. See “Remaining open cases” in `solution.md` for further limits.
