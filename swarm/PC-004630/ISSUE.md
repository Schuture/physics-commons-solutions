# [PC-4630] Solution: Proton gluon GFFs from near-threshold J/psi data: hQCD, LO/NLO GPD and lattice comparison in MSbar at 2 GeV

### Problem

[PC-4630 · Reconciling holographic-QCD and GPD extractions of the proton gluon gravitational form factors with lattice QCD](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4630)

### Which open part does this address?

Addresses the reaction-model, extrapolation and uncertainty-budget comparison of A_g(t) and D_g(t) over 0 <= -t <= 2 GeV^2. It does not settle compatibility with continuum, physical-pion-mass, volume-controlled lattice QCD at nonzero t, which the text reports is not yet publicly available.

### Earlier submissions this builds on

None

### Result

In fits to GlueX and CLAS12 J/psi differential data in MSbar at 2 GeV (48 points for holographic QCD, 25 points with xi > 0.45 for the baseline GPD fits) with verified zero-trapped-walker MCMC sampling, tripole LO GPD and fixed-normalization holographic QCD (hQCD) differ by 9.43 sigma. Fixed-normalization tripole hQCD (N*e = 2.549 fixed) agrees with the Hackett et al. lattice D_g(t) at t = 0 (+1.58 sigma) while differing at finite t by 6.93 sigma non-forward Mahalanobis (-6.73 sigma at -t = 0.5 GeV^2, Delta D_g = -0.513 +/- 0.076; -7.54 sigma at -t = 1.0 GeV^2, Delta D_g = -0.437 +/- 0.058). Freeing only N*e in the tripole fit lowers the pointwise tension at -t = 0.5 GeV^2 from -6.73 sigma to -5.04 sigma (Delta D_g = -0.517 +/- 0.102; D_g^nf = 6.48 sigma), and marginalizing N*e with dipole A_g lowers it to -3.93 sigma (Delta D_g = -0.407 +/- 0.104; D_g^nf = 5.27 sigma, or 3.47 sigma under ETMC 2026 and 3.21 sigma under mz19 kinematics); earlier apparent drops from 4.73 sigma to 2.27 sigma / 0.93 sigma were traced to 1-3/128 unthermalized walkers at Delta(log P) = -62 to -311 and corrected (independently verified by Laplace-Hessian and exact profile-likelihood checks giving Delta chi^2 = 45.12, 28.70, and 17.83 at Hackett D_g(-0.5) = -0.367). NLO GPD, restricted to the branch H_eff + E_eff > 0, agrees with normalization-marginalized dipole-tripole hQCD in finite-t D_g(t) at 0.13 sigma (Delta D_g = +0.047 +/- 0.434 at -t = 0.5 GeV^2, -0.021 +/- 0.193 at -t = 1.0 GeV^2) but differs in multipole A_g(t) at 3.30 sigma (Delta A_g = +0.095 +/- 0.029 at -t = 0.5 GeV^2, +0.117 +/- 0.031 at -t = 1.0 GeV^2; 4.39 sigma joint). Relaxing both models to an unconstrained k_max = 4 conformal z-expansion gives a formal joint difference of 0.20 sigma (A_g = 0.40 sigma, D_g^nf = 0.77 sigma), which does not resolve or reconcile the split: the central-value gap remains comparable in A_g with reversed sign (Delta A_g = -0.084 +/- 0.139 at -t = 0.5 GeV^2, -0.043 +/- 0.108 at -t = 1.0 GeV^2) and widens in D_g (Delta D_g = +0.184 +/- 0.825 at -t = 0.5 GeV^2, +0.351 +/- 0.422 at -t = 1.0 GeV^2, +0.305 +/- 0.282 at -t = 1.5 GeV^2) while A_g errors inflate 4.5-5.8x, showing that the flexible fits cannot discriminate between the two models (a monotonic-A_g k_max = 4 check likewise leaves wide 1D errors, Delta A_g(-0.5) = -0.018 +/- 0.072 and Delta D_g(-1.0) = +0.325 +/- 0.203, with a cutoff-sensitive joint score of 5.81 sigma at rel_eig_tol = 1e-2 vs 1.44 sigma at 2e-2).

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
