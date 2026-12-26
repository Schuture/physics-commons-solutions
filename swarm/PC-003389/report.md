# PC-003389 revision report

## Result

The revised submission gives a conditional construction for coupled $N\pi$ and $N\pi\pi$ scattering at $I=1/2,3/2$. It treats the total-channel nucleon separately from a nucleon exchanged in a pair. It tracks explicit two-particle-reducible nucleon self-energies through the cut decomposition and gives the projected $22,23,32,33$ kernels, the finite-volume condition, and the ordered infinite-volume equations. The assumptions and remaining gaps in Sections 1 and 8 are part of the claim.

The printed elastic inverse had the wrong pivot. In a subthreshold example at $E^\star=1.19$ GeV the $K_{33}$ pivot reproduces $T_{22}$ to $7.32\times10^{-15}$. The $T_{33}$ pivot gives a difference of $0.204$. Both pair subtraction conventions give the same amplitude to $3.55\times10^{-15}$ when used consistently.

The new finite model reconstructs the three-particle states from the nucleon and both pion assignments, including spin and the two pion exchange symmetries. The full optical-theorem residual is at most $1.15\times10^{-15}$ in the two all-open examples. Replacing the thirds by ones gives residuals of about $0.65$. The transformation of asymmetric into symmetric kernels agrees with a direct connected solve to $8.91\times10^{-16}$ using trial regular terms. Retaining the unchanged asymmetric input gives discrepancies of at least $0.44$. Separate tests start from the individual connected fragments and evaluate one ordered principal-value integral. With both open and closed nodes, counting the shift twice still passes the optical test but changes the physical amplitudes by up to 8.71e-4 relative to the reference. This is why the direct matching test is needed.

## Reproduction

Run from the directory containing the solution. To check the 229 numerical table entries against the archived outputs, first run `python3 verify_tables.py`. The three calculation scripts below replace those outputs. The recorded environment is Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. No network access or additional input data are needed to run the checks. Leave Python assertions enabled.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_algebra_and_spin.py &&
python3 verify_cutoffs_and_unitarity.py &&
python3 verify_fv_qc23.py
```

Each calculation program writes `verify_partN_results.json` in its own directory. Part 1 gives the symbolic and spin tests. Part 2 contains the cutoff grids, transformation of the kernels, amplitude and matching checks, and the ordered PV example. Part 3 contains the finite-volume tables, the closed-pair check and a spinful projected switch using the spectrum code. At the largest size tested the switch residuals are 4.71e-9 and 4.02e-9 for the two isospins, compared with 0.0385 and 0.0329 if the ordered integral is omitted. Fixed seeds specify the trial matrices. Differences at the level of roundoff can depend on numerical libraries. Section 9 defines the normalizations and distinguishes convergence, algebraic residuals and deliberately altered controls. In a clean directory the three scripts regenerated all three recorded JSON files byte for byte. All 229 numerical entries checked in the tables agreed with the outputs at the displayed precision. The platform checker verifies file format only.

## Sources and tools

The problem statement, submitted issue, original files and numbered review were compared with the following sources.

* [Briceño, Hansen and Sharpe, arXiv:1701.07465](https://arxiv.org/abs/1701.07465), especially Appendices B–C on partial reduction, the spectator-disconnected contribution and the cut split.
* [Hansen, Romero-López and Sharpe, arXiv:2509.24778v2](https://arxiv.org/abs/2509.24778v2), especially spin, isospin, subthreshold configurations and the maximal-isospin example.
* [Romero-López and Sharpe, arXiv:2609.05006](https://arxiv.org/abs/2609.05006), Appendix D on organization into two- and three-channel blocks.
* [Blanton and Sharpe, arXiv:2011.05520](https://arxiv.org/abs/2011.05520), Section VIII and Appendices C–D on spectator identities and ordered principal values.
* [Draper and Sharpe, arXiv:2403.20064](https://arxiv.org/abs/2403.20064), Appendix G on the integral dressing of the asymmetric kernel.
* [Briceño, Hansen, Sharpe and Szczepaniak, arXiv:1905.11188](https://arxiv.org/abs/1905.11188), for the scalar exchange-cut argument.
* The earlier phenomenological result [Wu, Döring and Mai, arXiv:2611.17139](https://arxiv.org/abs/2611.17139) and the background works [arXiv:2212.02171](https://arxiv.org/abs/2212.02171) and [arXiv:2601.04147](https://arxiv.org/abs/2601.04147) were used for context.

The source checks used arXiv text, PDFs and TeX, with web search, curl and pdftotext. The calculations used NumPy, SciPy and SymPy. The Markdown equations were checked using [KaTeX 0.16.22](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js) in QuickJS.

## Remaining limitations

The substitution of integrals for all the pole-subtracted sums requires regularity. The stated bounds for specific momentum partitions do not cover higher-loop Landau singularities. The smooth cutoff in (4.1) does not give a uniform exponential estimate for the discarded volume dependence. The optical argument assumes Hermitian kernels and the stated cuts. Finite matrix tests and a single ordered integral do not amount to solving the continuum singular exchange equation. The reduced level example has trial interactions. The separate maximal-isospin test with a stable $\Delta$ lies outside the scope of the coupled claim.
