# [PC-4630] Solution: Proton gluon GFFs from near-threshold J/psi data: hQCD, LO/NLO GPD and lattice comparison in MSbar at 2 GeV

### Problem

[PC-4630 · Reconciling holographic-QCD and GPD extractions of the proton gluon gravitational form factors with lattice QCD](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4630)

### Which open part does this address?

Addresses the reaction-model, extrapolation and uncertainty-budget comparison of A_g(t) and D_g(t) over 0 <= -t <= 2 GeV^2. It does not settle compatibility with continuum, physical-pion-mass, volume-controlled lattice QCD at nonzero t, which the text reports is not yet publicly available.

### Earlier submissions this builds on

None

### Result

In fits to GlueX and CLAS12 J/psi differential data in MSbar at 2 GeV (48 points for holographic QCD, 25 points with xi > 0.45 for the baseline GPD fits) using corrected symmetric distinct-pair DE-MC with verified zero-trapped-walker MCMC sampling, all covariance-sum (Cov1 + Cov2) Mahalanobis scores (Z_indep) and quadrature differences (sigma_quad = sqrt(sig1^2 + sig2^2)) for pairs sharing experimental measurements, forward anchors, quark-GFF priors, or lattice shapes are reported strictly as descriptive independent-posterior comparisons without calibrated significance claims, and the 28-point total cross-section check (Table 6c) is a correlated consistency check using the same GlueX and CLAS12 event samples rather than an independent out-of-sample test. Tripole LO GPD and fixed-normalization holographic QCD (hQCD) show a descriptive independent-posterior joint index Z_indep = 9.47 (shared 25 xi > 0.45 points and CT18 A_g(0)). Because Hackett et al. (2024) publish marginal z-expansion and dipole parameter errors without correlation matrices or cross-GFF covariances, we identify the default assumptions in hackett_lattice_curves (z-expansion rho01 = rho02 = 0, rho12 = -0.95 clipped for D_g and -0.8857 for A_g; dipole rho(alpha, Lambda) = 0; Cov(A_g, D_g) = 0) and propagate all admissible PSD correlation matrices consistent with Hackett's published errors. Fixed-normalization tripole hQCD (N*e = 2.549 fixed) agrees with Hackett D_g(t) at t = 0 (+1.57 sigma) while differing at finite t: under the default assumed covariance, Delta D_g(-0.5) = -0.515 +/- 0.076 (-6.78; admissible PSD range [-6.79, -6.49]), Delta D_g(-1.0) = -0.439 +/- 0.058 (-7.56; [-9.51, -7.01]), and D_g^nf = 6.97 (continuous admissible PSD envelope [6.42, 8.26] exact / [6.38, 8.34] rounded). Freeing only N*e in the tripole fit lowers -t = 0.5 GeV^2 to -5.12 (Delta D_g = -0.522 +/- 0.102; admissible [-5.12, -4.99]; D_g^nf = 6.62, admissible [5.57, 8.34] exact / [5.31, 8.39] rounded), and marginalizing N*e with dipole A_g lowers it to -3.91 (Delta D_g = -0.406 +/- 0.104; admissible [-3.91, -3.82]; D_g^nf = 5.31, admissible [4.42, 6.61] exact / [4.18, 6.76] rounded, or 3.48 [3.01, 4.09] under ETMC 2026 and 3.15 [2.64, 4.42] under mz19 kinematics; independently verified by Laplace-Hessian and exact profile-likelihood checks giving Delta chi^2 = 45.12, 28.70, and 17.83 at Hackett D_g(-0.5) = -0.367). Thus the finite-t mz22 D_g discrepancy persists across all admissible z-expansion correlations (because z(-0.5) = -0.0275 tightly constrains sigma_lat(D_g(-0.5)) to [0.0286, 0.0368]), while exact multivariate D_g^nf and Joint scores vary across the admissible range. NLO GPD, restricted to the branch H_eff + E_eff > 0, closely matches normalization-marginalized dipole-tripole hQCD in finite-t D_g(t) (descriptive Z_indep(D_g^nf) = 0.17; Delta D_g = +0.075 +/- 0.405_quad at -t = 0.5 GeV^2, -0.017 +/- 0.184_quad at -t = 1.0 GeV^2) but separates in multipole A_g(t) (Delta A_g = +0.096 +/- 0.028_quad at -t = 0.5 GeV^2, +0.118 +/- 0.031_quad at -t = 1.0 GeV^2; descriptive Z_indep(A_g) = 3.39, Joint = 4.26). Relaxing both models to an unconstrained k_max = 4 conformal z-expansion gives a descriptive independent-posterior joint index of 0.13 (A_g = 0.33, D_g^nf = 0.72), which does not resolve or reconcile the split: the central-value gap remains comparable in A_g with reversed sign (Delta A_g = -0.078 +/- 0.141_quad at -t = 0.5 GeV^2, -0.040 +/- 0.111_quad at -t = 1.0 GeV^2) and widens in D_g (Delta D_g = +0.133 +/- 0.843_quad at -t = 0.5 GeV^2, +0.326 +/- 0.436_quad at -t = 1.0 GeV^2, +0.294 +/- 0.292_quad at -t = 1.5 GeV^2) while A_g posterior widths inflate 4.5-6.3x, showing that the flexible fits cannot discriminate between the two models (a monotonic-A_g k_max = 4 check likewise leaves wide 1D errors, Delta A_g(-0.5) = -0.011 +/- 0.075_quad and Delta D_g(-1.0) = +0.276 +/- 0.273_quad, with a cutoff-sensitive descriptive joint index of 4.45 at rel_eig_tol = 1e-3 vs 0.73 at 1e-2..5e-2).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- C. Alexandrou et al. (ETMC), Nucleon unpolarized second Mellin moments using lattice QCD ensembles with physical quark masses and in the continuum limit, arXiv:2607.20337, https://arxiv.org/abs/2607.20337
- A. I. Syamtomov, Gottfried–Jackson polarization filters for holographic dilaton and transverse-traceless gluon responses in near-threshold J/psi photoproduction, arXiv:2609.33908, https://arxiv.org/abs/2609.33908
- S. Joosten et al. (J/psi-007 Collaboration), Near-Threshold J/psi → mu+mu- Photoproduction and the Gluonic Gravitational Form Factors of the Proton, arXiv:2602.14416, https://arxiv.org/abs/2602.14416
