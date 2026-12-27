# PC-008094 revision report

## Result

The local four-stack charge assignment gives a conditional cancellation in the derivative couplings of the QCD axion. It does not establish a compact F-theory example that passes SN1987A cooling.

The residual ALP₁ carries the same top charge per unit open phase. The revision evolves that current at the same Higgs angle as the QCD current and applies the residual mixing projection once. There is no gluonic subtraction for ALP₁. At 72.8 meV (B3), its vacuum proton and neutron coefficients are 0.44335 and −0.02571. The combined ratio to the squared-coupling reference of 3.6 × 10⁻¹⁹ is 1.063 in vacuum and 1.256 in the original conservative proxy. At the temperature peak it is 1.079 with the evolved ALP₁ coefficients fixed at their vacuum values and 0.749 with both particles in medium. Only B2, B3 and B6 are below one in the latter comparison. None of the six is below one in the other three.

The separate shift-breaking estimate rescales the published LO+NLO calculation including tree-level emission from nucleons. It gives about 1.97 and 3.44 times the neutrino luminosity at one second for B3 and B2 (96.2 meV). Both exceed the central 53 meV bound but lie within the quoted 68% uncertainty on that bound. These estimates cannot be added to the derivative shell ratios. Those use a schematic profile and a vacuum KSVZ reference at 15 meV.

The geometric analysis retains its limited scope. Restoring integral toric wall relations before sign tests removed numerical artifacts. On the same 400 blow-up histories, the corrected scan has 883 negative candidates and 2,350 feasible unit-area slices. Its largest sampled ratio is still 1 at the reported precision. Section 2.3 specifies the selection and the restricted optimization.

## Reproduction

Run in the directory containing the submission files. The checked environment used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. The numerical runs used one CPU core.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_ftheory_axion.py
python3 verify_results.py
python3 tables.py
```

- The main script rebuilds `results_data.json` using `toric_paths.json` for the geometry. Use `--verify-paths` for a seed-based regeneration and comparison of all 400 histories. The calculation needs no network access.
- For the two review requests alone, run `python3 analyze_ftheory_axion.py --matching-only --output quick.json` and `python3 verify_results.py quick.json`. These leave the full data file intact.
- The standard-library verifier uses a separate analytic mixing projection, continuous angle zero and neighboring grid points, direct proton and neutron spin contractions, and independent shell weights. It checks the matching, both ALP prescriptions, both kernels, sensitivity variations, rescaling, classifications and the numerical claim fields. In full mode it also checks the exact primal and dual certificate for trial 232, divisor 9.
- The table script compares all 16 solution tables, the issue summary and the review reply table with the saved data. It checks the oriented string endpoints against the local charges. Use `--print` to regenerate the Markdown tables.
- From the parent of the submission directory, `python3 check.py submission` returned `format ok`. This tests the format only.

A clean run with `--verify-paths` regenerated the 400 histories and reproduced `results_data.json` byte for byte. The quick run exactly matched parts 2 and 3 of the full run. The independent check finds a maximum change of 0.0001671 in the default peak ratio when replacing the grid point by the continuous isovector zero. No peak classification changes. The grid uncertainty here is small compared with the effects of changing the hadronic inputs in §4.3.

## Sources and tools

The baseline was the posted solution, numerical data, code, issue, problem statement and both review requests. The original calculation reproduced the submitted data byte for byte before revision. The following primary sources were consulted for conventions, physical inputs and the scope of prior work.

- [Di Luzio et al., arXiv:2410.04613v2](https://arxiv.org/pdf/2410.04613v2), Eqs. (2)–(6), (11), (18)–(24) and (27), for the M1 current, top running, finite-density matching and shell comparison.
- [Springmann, Stadlbauer, Stelzl and Weiler, arXiv:2410.19902v2](https://arxiv.org/pdf/2410.19902v2), Eq. (5), Figs. 2 and 4, Eqs. (9)–(16) and Appendices A–B, for the shift-breaking vertex, luminosity criterion and quoted uncertainties.
- [Di Luzio et al., arXiv:1712.04940](https://arxiv.org/pdf/1712.04940), for the coupling reference and flavor estimates. [Grilli di Cortona et al., arXiv:1511.02867](https://arxiv.org/pdf/1511.02867), Eq. (50), for a separate vacuum comparison.
- [Fallon et al., arXiv:2606.14575](https://arxiv.org/pdf/2606.14575), Fig. 1, Eqs. (4)–(5) and Fig. 3, for the volume fit, instanton scale and gluon-only comparison.
- [Chen, Lou and Wang, arXiv:2605.03963v4](https://arxiv.org/pdf/2605.03963v4) and [Benabou et al., arXiv:2609.20911v3](https://arxiv.org/pdf/2609.20911v3), for the earlier compactification results and matter connection.
- [Conlon, Cremades and Quevedo, hep-th/0609180](https://arxiv.org/pdf/hep-th/0609180), for the matter-metric motivation. [Grimm et al., arXiv:1107.3842](https://arxiv.org/pdf/1107.3842), for Stückelberg terms in orientifolds.

Numerical tools were Python, NumPy and SciPy including HiGHS. The literature checks used web search, arXiv PDFs and text extraction. Ruff, markdown-it-py, Beautiful Soup and [KaTeX 0.16.22](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js) were used for code and presentation checks. Only the numerical dependencies above are needed to rerun the analysis.

## What remains open

A compact, weakly curved fourfold must realize the spectrum, fluxes, tadpole constraints, kinetic matrix, vacuum expectation values, flavor rotations and axion potential. The local model assumes these inputs and tests only one illustrative non-QCD scale. A common stellar calculation of the relevant amplitudes, residual species, medium response and transport is needed for a total energy-loss claim. No new mass ceiling or bound at general Hodge number follows.
