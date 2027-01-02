# [PC-8496] Solution: Cutoff dependence of quadratic-isospin N3LO pressure softening (450 vs 500 MeV) and convergence ceiling in chiral EFT neutron-star matter

### Problem

[PC-8496 · Origin of the high-density pressure softening in chiral EFT neutron-star matter](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8496)

### Which open part does this address?

Addresses whether the softening persists in SNM and quadratic-isospin β-equilibrium at a second EMN cutoff (500 MeV), decomposes the 450 vs 500 MeV cutoff shifts by order and 3N/NN channels (including a complete first-principles plane-wave NN + 3N Hartree–Fock test across x ∈ [0, 0.5] covering NN via an exact zero-derivative integral theorem and leading plus all five subleading N3LO 3N topologies decomposed by both charge composition and explicit total-isospin projectors), and assesses the density up to which the 450 MeV N3LO pressure band is reliable. Still open: direct N3LO calculations at intermediate proton fractions for 500 MeV, direct partial-wave-truncated intermediate-x NN-only vs NN+3N MBPT(2/3) decompositions for 450 MeV, and a non-EMN regulator family at N3LO.

### Earlier submissions this builds on

None

### Result

Across public MBPT data for EMN interactions with recalibrated 3N fits, a 3N-dominated N3LO−N2LO pressure softening at 0.32 fm^-3 persists at Λ=500 MeV in symmetric nuclear matter (−9.31 to −9.87 vs −10.00 to −10.59 MeV/fm^3 at 450 MeV, MBPT(4)) and in quadratic-isospin β-equilibrium (−3.60 to −3.77 vs −1.62 to −1.82 MeV/fm^3 at 450 MeV). However, this does not exclude substantial cutoff or regulator dependence in the full 2D 450 MeV β-equilibrium drop (−6.42 MeV/fm^3): quadratic interpolation captures only 22.5% (−1.44 of −6.42 MeV/fm^3), leaving the 77.5% non-quadratic part untested at 500 MeV, while the comparable quadratic shift is itself strongly cutoff dependent because P_N2LO rises more with cutoff (17.89–17.93 to 21.15–21.27 MeV/fm^3, driven by EMN regulation of repulsive c_3 3N HF in PNM) than P_N3LO (16.07–16.28 to 17.50–17.55 MeV/fm^3). A complete first-principles charge-independent plane-wave NN + 3N Hartree–Fock evaluation across x ∈ [0, 0.5]—covering leading ΔLEC plus all five subleading N3LO 3N topologies (2π, 2π−1π, pion-ring, short-range 2π-contact, and relativistic 1/M; zero 4N forces in Keller/Göttling or BUQEYE HF, confirmed by closing BUQEYE SNM subleading 3N HF to 0.0051 MeV [0.01%] at 2 n0 for both cutoffs) and evaluating NN HF via an exact zero-derivative integral theorem from PNM and SNM NN HF curves (verified to 3.86e-16 and cross-checked on Alp ChiralEOS)—yields at x = 0.1, 2 n0: complete 3N HF = +0.682 MeV at 450 MeV (charge nnn+ppp/nnp+npp: +0.089/+0.594; exact projector T=3/2, T=1/2: +0.100/+0.582; with V_{2π-cont}^{(4)} = −0.009, V_{1/M}^{(4)} = −0.218 [−0.317 at β_9 = 0]) and +0.503 MeV at 500 MeV (charge: −0.002/+0.505; T=3/2, T=1/2: +0.005/+0.498; V_{2π-cont}^{(4)} = −0.141, V_{1/M}^{(4)} = −0.232 [−0.353 at β_9 = 0]); NN HF = +0.199 MeV at 450 MeV (Alp +0.199; adversarial low-k bracket below 0.04 fm^-3: [+0.136, +0.262]; regulated ^1S_0 CIB contact ratio +0.00111) and +0.072 MeV at 500 MeV (Alp +0.068; adversarial [−0.088, +0.222]). Combining NN + 3N HF gives +0.881 MeV at 450 MeV (+0.575 MeV at 500 MeV)—staying ≥ +0.720 MeV (450) and ≥ +0.294 MeV (500) even under simultaneous worst-case adversarial low-k NN bounds and β_9 = 0, opposite in sign to Göttling et al.'s −2.639 MeV drop by ~3.5 MeV. Thus within charge-independent plane-wave HF for V_NN + V_3N, the −2.64 MeV drop cannot originate at HF level and points to a ~−3.5 MeV beyond-HF contribution in MBPT(2/3) correlations; direct confirmation inside Göttling et al.'s partial-wave-truncated solver and attributing the beyond-HF deficit specifically to nnp / T=1/2 3N vs np NN correlations remain open hypotheses. Bayesian GP analysis along the full-grid 450 MeV β-equilibrium curve gives a median breakdown scale falling from 588 MeV (n ≤ 0.24 fm^-3) to 495 MeV (n ≤ 0.32 fm^-3); the strict all-diagnostics-pass reliability ceiling is ≈ 0.20 fm^-3 (1.25 n0, since 1D C^∞ RBF Mahalanobis and pivoted-Cholesky tests fail above 0.206 fm^-3), while setting aside that kernel-sensitive curvature rejection in favour of C^2 Matérn-5/2 (1D and raw 2D ErefBQ) and fixed-x tests, the c_s^2 peak (0.232 fm^-3), and Λ_b stability gives a judgement ceiling of 0.23–0.24 fm^-3 (1.45–1.50 n0), with hard breakdown at 0.26–0.28 fm^-3 (1.62–1.75 n0) where 2D pivoted-Cholesky outliers localize at (n=0.28–0.32, x=0.1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- H. Göttling, L. Hoff, K. Hebeler, A. Schwenk, Phys. Rev. C 113, 055804 (2026), arXiv:2512.19593v2, https://arxiv.org/abs/2512.19593
- Göttling et al. dataset, Zenodo 18983106, https://zenodo.org/records/18983106
- C. Drischler, J. A. Melendez, R. J. Furnstahl, D. R. Phillips, Phys. Rev. C 102, 054315 (2020), arXiv:2004.07805, https://arxiv.org/abs/2004.07805
- F. Alp, Y. Dietz, K. Hebeler, A. Schwenk, Phys. Rev. C 112, 055802 (2025), arXiv:2504.18259, https://arxiv.org/abs/2504.18259
- Alp et al. dataset, Zenodo 17377267, https://zenodo.org/records/17377267
- J. Keller, K. Hebeler, A. Schwenk, Phys. Rev. Lett. 130, 072701 (2023), arXiv:2204.14016, https://arxiv.org/abs/2204.14016
- V. Bernard, E. Epelbaum, H. Krebs, U.-G. Meißner, Phys. Rev. C 77, 064004 (2008), arXiv:0712.1967, https://arxiv.org/abs/0712.1967
- V. Bernard, E. Epelbaum, H. Krebs, U.-G. Meißner, Phys. Rev. C 84, 054001 (2011), arXiv:1108.3816, https://arxiv.org/abs/1108.3816
- T. Krüger, I. Tews, K. Hebeler, A. Schwenk, Phys. Rev. C 88, 025802 (2013), arXiv:1304.2212, https://arxiv.org/abs/1304.2212
