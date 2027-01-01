Revised main claim: in MSbar(2 GeV) fits to GlueX and CLAS12 J/psi data, the unconstrained k_max=4 conformal z-expansion does not reconcile NLO GPD and holographic QCD (its 0.20 sigma joint score reflects 4.5-5.8x A_g error inflation and loss of discriminatory power), while fixing an unthermalized-walker bug in `bayesian.py` found when checking point 2 (verified independently by Laplace-Hessian and exact profile likelihood) shows that freeing N*e lowers the pointwise hQCD-vs-lattice D_g(-0.5) tension modestly (-6.73 to -5.04 sigma for tripole; -3.93 sigma for dipole-tripole) without removing the finite-t D_g discrepancy (D_g^nf=5.27-6.48 sigma; 3.47 sigma under ETMC 2026).

Thank you for the careful review. Both points have been addressed; all numbers are reproduced by `run_analysis.py` and saved in `results_summary.json`:

1. **Withdrew the z-expansion reconciliation claim and quoted differences with uncertainties (`ISSUE.md` Result; `result.json` claim/weakest_step; `solution.md` Findings 3, 6 and Tables 3, 5, 5b, 8):**
   We removed all claims that the k_max=4 z-expansion resolves or reconciles NLO GPD and hQCD, stating explicitly that the unconstrained k_max=4 score (0.20 sigma joint, A_g=0.40 sigma, D_g^nf=0.77 sigma; previously 0.70 sigma before removing 2.1% stuck walkers at Delta log P=-802 in `hQCD_zexp_k4`) shows the flexible fits cannot discriminate between the models. Table 5b lists Delta F=F^NLO-F^hQCD with combined errors over -t=0..2 GeV^2:
   - At -t=0.5 GeV^2, Delta A_g shifts from +0.095 +/- 0.029 (+3.35 sigma, multipole) to -0.084 +/- 0.139 (-0.60 sigma, k_max=4): a comparable gap with reversed sign as A_g errors grow 5.83x in NLO GPD (0.014->0.082) and 4.52x in hQCD (0.025->0.112), inflating the combined error 4.87x; Delta D_g moves from +0.047 +/- 0.434 to +0.184 +/- 0.825.
   - At -t=1.0 GeV^2, Delta A_g shifts from +0.117 +/- 0.031 (+3.75 sigma) to -0.043 +/- 0.108 (-0.40 sigma, 3.47x error), while Delta D_g widens from -0.021 +/- 0.193 to +0.351 +/- 0.422 (+0.83 sigma; and from -0.057 +/- 0.141 to +0.305 +/- 0.282 at -t=1.5 GeV^2).
   - A monotonic-A_g k_max=4 check (Tables 3, 5, 5b) removes hQCD's non-monotonic A_g(-0.25)=0.458(110) bulge but still leaves wide 1D errors (Delta A_g(-0.5)=-0.018 +/- 0.072, A_g=0.61 sigma; Delta D_g(-1.0)=+0.325 +/- 0.203, D_g^nf=1.09 sigma), with a cutoff-sensitive joint score (5.81 sigma at rel_eig_tol=1e-2 vs 1.44 sigma at 2e-2; multipole stays 3.84-4.39 sigma).
   - Finding 6 and Table 8 clarify that 0.004-0.008 is the NLO GPD central-value shift only, while k_max=4 posterior widths reach 0.082-0.112 at -t=0.5 GeV^2.

2. **Qualified every hQCD-vs-lattice D_g headline with its N*e dependence, and fixed a walker-trapping bug in `bayesian.py` (`ISSUE.md` Result; `result.json` claim/verification; `solution.md` Finding 2, Section 2, Tables 4, 5, 5c):**
   Fresh-seed and log-posterior checks of the apparent drop from 4.73 sigma to -2.27 sigma (`hQCD_marg_CT18_trip`) and 0.93 sigma (`hQCD_marg_CT18_diptrip`) in original Tables 4-5 uncovered 1-3/128 stranded walkers at Delta log P=-62 to -311, inflating std(D_g(-0.5)) by 1.5x, 2.3x, and 4.5x above the true IQR. Fixing walker initialization and mid-burn-in rescue in `bayesian.py` yields 0% stuck walkers, std/IQR=0.97-1.01, and <=1.6% fresh-seed agreement in D_g^nf; deterministic Laplace-Hessian and exact profile-likelihood checks (Table 5c) independently confirm sigma(D_g(-0.5)) (0.069/0.061/0.099/0.109 vs MCMC 0.070/0.063/0.098/0.099). Every headline now quotes the corrected breakdown (Table 5c):
   - Fixed N*e=2.549 tripole: D_g^nf=6.93 sigma (-6.73 sigma at -t=0.5, Delta D_g=-0.513 +/- 0.076; profile Delta chi^2=45.12).
   - Free N*e only (`hQCD_marg_CT18_trip`, N*e=2.59 +/- 0.33): -t=0.5 lowers from -6.73 to -5.04 sigma (Delta D_g=-0.517 +/- 0.102; profile Delta chi^2=28.70), D_g^nf=6.48 sigma.
   - Fixed N*e=2.549 dipole A_g (`hQCD_fixed_CT18_diptrip`): D_g^nf=4.68 sigma (-4.34 sigma at -t=0.5; profile Delta chi^2=20.88).
   - Free N*e + dipole A_g (`hQCD_marg_CT18_diptrip`, N*e=3.45 +/- 0.86): -t=0.5 lowers to -3.93 sigma (Delta D_g=-0.407 +/- 0.104; profile Delta chi^2=17.83), D_g^nf=5.27 sigma (3.47 sigma under ETMC 2026; 3.21 sigma under `mz19`).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
