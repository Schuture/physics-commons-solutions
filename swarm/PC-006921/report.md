# PC-006921 revision report

## Result

This is a partial result for a two-channel, unsubtracted retarded response. A fixed signed density $f=\nu'$ with analytic branches at threshold contributes $-[\nu']\log\omega-[\nu'']\omega\log\omega$ through the first two logarithmic orders of the reduced response. The brackets mean the right limit minus the left limit. At $\ell=|s|$ the second jump alone controls the log in the problem. Simultaneous cancellation needs both jumps to vanish. An analytic explicit dependence on the external frequency changes the second coefficient to $-[\partial_y f+\partial_\omega f]$ at the origin. Freezing both positive-axis integer-spin weights at $c\omega$ gives $-2c$ for that coefficient. In 32 independent numerical evaluations of the mass-channel integrals, the largest absolute discrepancy from the four formulas in Sec. 3.1 was $4.44\times10^{-13}$.

For integer spin, nonnegative fixed weights supported at or above $M$ with nonzero absorption give a positive static moment or a positive divergence. No nonnegative heavy tail can cancel the low-energy contribution. With lower masses the extension needs a sign for the net spectrum over the overlap region. The proof in `PROOF.md` gives the hypotheses and a finite-interval lower bound. The two lowest log tests and the sign proof are independent. The positive half-integer example is conditional on the specified crossing sign and leading matching.

The Kerr sign argument applies directly at $m=0$ under these hypotheses. For either sign of nonzero $m$ it depends on the paired spectrum. All 36 sampled sums were positive, the smallest about $7.07\times 10^{-8}$. For the 72 factors in Sec. 4.3, tighter direct Teukolsky integration gave a largest relative difference of $2.40\times10^{-12}$ from MST. These comparisons cover only the listed frequencies and modes. The Schwarzschild tests distinguish cutoff tails from numerical resolution. The maximum relative RW–MST discrepancy at the 12 comparison points is $9.8\times10^{-12}$ after correcting the asymptotic recurrence. For the quadrupole the Simpson estimate of $I(12)$ is $127.02619514$. Integrating the unit-transmission part analytically on $[2,12]$ changes the estimate to $127.02619498$. The omitted tail is bounded by $9.043\times10^{-5}$. Direct Teukolsky integration with 16 Gauss–Legendre nodes per panel and the refined RW Simpson grid differ by $1.51\times10^{-8}$ at cutoff 2 for that mode. This comparison does not bound the discretization error.

## Reproduction

Use the directory containing `solution.md`. The numerical and symbolic scripts use Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0 and SymPy 1.14.0, as listed in the README. No downloads are needed to use the saved-data audit.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_integrals_sympy.py
python3 verify_modes_sympy.py
python3 verify_pc006921.py
python3 verify_ode.py
python3 verify_results.py
```

The numerical runner writes `results.json` and `results_part4_5.json`. The direct solver writes the Kerr comparisons and Schwarzschild quadrature checks to `results_ode.json`. The separate `result.json` gives the claim. `verify_results.py` recomputes the pair sums, cross-method discrepancies and Simpson integrals from saved samples using only the standard library. Running the calculations in a clean copy without the three generated JSON files reproduced all three byte for byte with the listed versions. Both symbolic checks and the saved-data audit passed. The format checker tests file presence, size and JSON structure only.

## Sources and tools

The revision used the supplied platform problem, issue, review and posted solution, with the primary sources below checked through arXiv. In addition to the scientific software above, the checks used Ruff, markdown-it-py and [KaTeX 0.16.22](https://registry.npmjs.org/katex/-/katex-0.16.22.tgz) for code and document quality.

- [Vidal, Dantas, Sturani & Menezes, Gravitational Polarizability of Schwarzschild Black Holes](https://arxiv.org/abs/2410.23384). The prior quadrupolar sum rule and sign conflict appear in [Sec. 4, Eq. (4.7)](https://arxiv.org/pdf/2410.23384v2#page=14), also displayed as [Eq. (52)](https://arxiv.org/html/2410.23384v2#S4.E52). Sec. 5 addresses analytic terms.
- [Bautista, Huang & Kim, Absorptive Effects in Black Hole Scattering](https://arxiv.org/html/2411.03382v2). Sec. II.4 and IV give the off-shell problem. Eqs. (12), (22) and (23) are used in the low-frequency checks.
- [Gatica & Jones, Classical Spin Transitions and Absorptive Scattering](https://arxiv.org/html/2511.19601v2), Secs. 2.2 and 5, for the split into regions and soft prescription.
- [Brunello, Meo & Smith, Gravitational Compton scattering at the fifth post-Minkowskian order](https://arxiv.org/abs/2608.17946) for the independent static matching result.
- [Aoude, Marinellis & Ochirov, Superradiance from Scattering Amplitudes](https://arxiv.org/html/2612.29257v1), Eqs. (169)–(173), for the gravitational horizon-frequency sign and normalization comparison.
- [Sasaki & Tagoshi, Analytic Black Hole Perturbation Approach to Gravitational Radiation](https://arxiv.org/abs/gr-qc/0306120), Sec. 4, for the separated equations and MST series.
- [Solon, Universal Closed Form for Dynamical Love Numbers of Black Holes](https://arxiv.org/html/2606.19281v3), Eq. (8), for the factorial normalization used in the Schwarzschild tests.
- [Kehagias & Riotto, A Bound on the Dynamical Love Number](https://arxiv.org/html/2607.26686v1), Sec. 5.4, for the distinction between a low-frequency expression and the full matched response.

## Open questions

The global paired Kerr sign and the static integral for general nonaxisymmetric modes remain unsettled by these tests. A real-frequency greybody factor is insufficient to identify the full matched discontinuity or the large upper-half-plane arc. The physical all-mass continuation outside the stated hypotheses and full Dirac and Rarita–Schwinger matching, including the Kerr terms odd in $m$, remain open here.
