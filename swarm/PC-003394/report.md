# PC-003394 revision report

The revision gives a conditional semiclassical result for the Z2 real singlet family with a2 = 2 and b4 = 1. With the added hard mass terms, mu4 = pi T and Lambda3 = T, the tree-level two-field B = 140 prescription and a unit prefactor lead to W = 1 at M_S = 218.032 GeV, Tc = 131.893 GeV, Tn = 124.424 GeV, vc/Tc = 0.6197 and vn/Tn = 0.8875. The corrected mass input at the crossing is outside the original window. The singlet determinant on the two requested old backgrounds gives minus log kappa_S of 11.757 and 11.841. We withdraw the prefactor band and give the singlet block's linear response only.

## Reproduction

From the folder containing solution.md, set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1. Run these commands in order.

```sh
python3 bounce_check.py
python3 run_revision.py
python3 loop_response.py
```

The supplied data include a separate fixed-temperature replay, full temperature-grid refinement, separately solved scale and prefactor examples, and finite-difference checks. The format checker verifies file presence and JSON type only.

## Sources and tools

- The supplied problem statement, issue, review, original code and data. The posted nucleation temperatures are archived as inputs to the quadrature-only controls.
- [Schicho, Tenkanen and Österman, arXiv:2102.11145](https://arxiv.org/abs/2102.11145), Sec. 4, for hard matching and the change of temporal threshold with scale.
- [Niemi, Schicho and Tenkanen, arXiv:2103.07467](https://arxiv.org/abs/2103.07467), Eqs. (27) and (29)–(31), for the constant and matching cross-check.
- [Li et al., arXiv:2506.01585](https://arxiv.org/abs/2506.01585), especially Sec. 4, for the washout convention. [Annala et al., arXiv:2506.04939](https://arxiv.org/abs/2506.04939) for the minimal EFT lattice freeze-out comparison.
- [Hu, Yu and Zhou, arXiv:2307.04713](https://arxiv.org/abs/2307.04713) for the earlier static triplet study.
- [Dunne and Kirsten, hep-th/0607066](https://arxiv.org/abs/hep-th/0607066) and [Ekstedt, Gould and Hirvonen, arXiv:2308.15652](https://arxiv.org/abs/2308.15652) for background on radial determinants and separate scalar blocks.
- Web and arXiv PDFs, pdftotext, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath for the matching constant. The calculations use the supplied numerical solvers and new routines included with the solution.

## Remaining work

A physical one-loop bound needs consistent thermodynamics, the coupled bounce, gauge–Higgs and mixed fluctuation terms and a real-time prefactor. Complete finite mass matching, a loop-level pole-input map, nonperturbative rate checks and bubble reheating remain outside the result. The evidence for a missing nucleation crossing in the original mass window is a finite scan of a specified branch. No general exclusion is claimed.
