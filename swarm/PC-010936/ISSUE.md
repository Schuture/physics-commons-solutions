# [PC-10936] Solution: Forecast: full PRISM separates matched-SPS leakers from t_q>=6 Myr impostors, but t_q~2.6 Myr quenching degrades PRISM and needs deep G140M; remnant leakers stay unconstrained

### Problem

[PC-10936 · Breaking the Lyman-continuum escape versus recent-quenching degeneracy via rest-UV stellar absorption](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10936)

### Which open part does this address?

Addresses, by forecast only, whether rest-UV stellar absorption (with filter-specific JWST/NIRSpec G140M/G140H settings) improves separation of ongoing LyC leakage from recent quenching beyond full pixel-level PRISM spectra for individual z=5-9 galaxies, including against continuous ultra-recent (t_q~2.6 Myr) quenching impostors, and at what exposure times. Still open: tests on real grating and full-PRISM spectra, robustness to stellar-population and star-formation-history uncertainties, and constraining f_esc in remnant leakers, which here required the added assumption that ISM covering fraction equals 1-f_esc.

### Earlier submissions this builds on

None

### Result

In simulations assuming matched stellar-population models (Starburst99 v7.0.1, cross-checked with BPASS v2.2.1), a picket-fence escape model, step or burst star-formation histories, and the Jakobsen et al. (2022, Table 4 & Figs. 5-13) filter-specific JWST/NIRSpec noise model, evaluating the full pixel-level PRISM spectrum (lambda_rest >= 1300 A; 312 pixels at z=6, 344 at z=8.5, with explicit per-pixel noise floors 0-10% and analytically marginalized multiplicative flux-calibration polynomials) shows: (1) Full PRISM is full-rank at z=8.5 across all noise/calibration settings (Fisher sigma(f_esc) = 0.014 at 0%/amp, 0.049 at 5% floor/5% cal prior, 0.229 at 5%/free quadratic at m_AB=25, t=5.22 h) and strongly separates the z=6, 0.2 Zsun ongoing leaker (A1, f_esc=0.55) from older t_q>=6-20 Myr f_esc=0 impostors (e.g., t_q=20 Myr, D=5x: chi2=20.9 at 4.77 h, 5%/5%, AUC=0.992). (2) However, searching continuously over (t_q, D, Z, E(B-V)) at f_esc=0 rather than only on the discrete fitting grid uncovers a much closer ultra-recent quenching valley at t_q=2.64 Myr, D=9.0x, Z=0.00482, E(B-V)=0 (AdvImp_cont), which reduces full-PRISM chi2 to 3.98 at z=6 (4.77 h) and 4.18 at z=8.5 (5.22 h) under 5%/5% (down to 1.50/1.74 under 5%/free quadratic at t_q=2.41-2.42 Myr, D=23-27x, E(B-V)=0.08-0.09, and 1.08/1.17 under 10%/10%; 2.86 at z=6 5%/5% under finer dt_fine=0.0625 Myr quadrature). Against AdvImp_cont, the original 176k-state coarse fitting grid suffers off-grid false positives (z=6, 4.77 h, 5%/5%: PRISM AUC=0.838, TPR=0.820, FPR=0.300; z=8.5, 5.22 h: AUC=0.798, FPR=0.360). Refining the 5D fitting grid to resolve t_q~2-4 Myr, D, and Z (189k states, verified converged against 445k states) reduces FPR to 0.01-0.02, but the physical degeneracy caps full-PRISM A1 B12>100 completeness at TPR=0.51-0.53 (AUC=0.922-0.947 at z=6, 4.77-10 h, 5%/5%), collapsing to TPR=0.03-0.06 (AUC=0.774-0.815) under 5%/free quadratic. (3) Rest-UV G140M helps meaningfully against AdvImp_cont even at fiducial 5%/5% calibration once integration is deep (>=10-19 h at m_AB=25), though neither mode cleanly breaks it at matched 4.77 h (standalone G140M/F070LP UV-only Delta-chi2=2.86, AUC_NP=0.884; joint PRISM+G140M AUC=0.959, TPR=0.69 at 5%/5%, and 0.893, TPR=0.23 at 5%/free quadratic). At 10 h (19.1 h), adding G140M/F070LP at z=6 lifts AUC from 0.947 to 0.990 (TPR 0.53 to 0.81; 0.995, TPR=0.90 at 19.1 h) at 5%/5% and from 0.815 to 0.968 (TPR 0.06 to 0.51; 0.985, TPR=0.67 at 19.1 h) at 5%/free quadratic. Against a joint continuous (PRISM+G140M) adversary at 10 h, total chi2 is 9.37 at z=6 (PRISM 4.70 + G140M 4.67) and 8.22 at z=8.5 (PRISM 5.55 + G140M 2.67, where the DLA mask removes N V 1240); at Z=0.05 Zsun (10 h, PRISM chi2=6.08, G140M Delta-chi2=0.89), weak winds limit both modes (TPR=0.23 -> 0.40 at 5%/5%, 0.03 -> 0.05 at free quadratic). In BPASS v2.2.1 (continuous impostor t_q=2.37 Myr, D=1000x, Z=0.00526; PRISM chi2=7.96), 10 h G140M/F070LP adds Delta-chi2=22.51. (4) For the z=6 1225-1980 A (0.86-1.39 um) window, primary single-filter G140M/F070LP (0.70-1.26 um, rest 1000-1800 A; keeps N V 1240 and C IV 1550, loses Fe III 1950) needs 4.77 h (3-shutter nod; 3.37 h master-sky) for SNR_FWHM=10 at 1500 A (m_AB=25, PCE=0.447, R=749) and 12.18 h at N V 1240 (PCE=0.221, R=619); G140M/F100LP (0.98-1.88 um; loses N V) needs 4.37 h; dual-filter needs 9.14 h; at z=8.5 single-filter G140M/F100LP covers 1300-1980 A in 5.22 h (699 h for JADES-GS8-RL-1 at m_AB=27.72, vs 4,865 h in G140H/F100LP). At fixed time, G140M beats G140H by 1.28-1.42x in Delta-chi2 on wind-dominated older impostors (1.84-2.07x if G140H's 0.037 um detector gap hits C IV), while on the metallicity-shifted t_q=2.64 Myr PRISM impostor they are nearly tied (0.96-1.04x without gap, 1.17-1.21x with gap). (5) For a JADES-GS8-RL-1-like remnant leaker (z=8.5, t_q=30 Myr, f_esc=0.50), both full PRISM and rest-UV stellar absorption leave f_esc unconstrained (Fisher sigma 8.5-31.0; TPR=0.00 at 10 h), and SPS model mismatch dominates over photon noise in both modes.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Giovinazzo et al. (2025), arXiv:2507.01096, A&A 707, A352, https://arxiv.org/abs/2507.01096
- Giovinazzo et al. (2026), arXiv:2607.22834, https://arxiv.org/abs/2607.22834
- Baker et al. (2025), arXiv:2501.09070, A&A 697, A90, https://arxiv.org/abs/2501.09070
- Binggeli et al. (2018), arXiv:1804.08932, MNRAS 479, 368, https://arxiv.org/abs/1804.08932
- Chisholm et al. (2019), arXiv:1905.04314, MNRAS 488, 3539, https://arxiv.org/abs/1905.04314
- Leitherer et al. (2010), arXiv:1006.5624, ApJS 189, 309, https://arxiv.org/abs/1006.5624
- Katz et al. (2023), arXiv:2210.09156, MNRAS 519, 1, https://arxiv.org/abs/2210.09156
- Jakobsen et al. (2022), arXiv:2202.03305, A&A 661, A80, https://arxiv.org/abs/2202.03305
- arXiv:2610.30265, https://arxiv.org/abs/2610.30265
- arXiv:2512.02000, https://arxiv.org/abs/2512.02000

### Notes

All primary comparisons represent JWST/NIRSpec PRISM by the full pixel-level spectrum (lambda_rest >= 1300 A; 312 pixels at z=6, 344 at z=8.5, with exact Jakobsen et al. 2022 Fig. 5 R_PRISM(lambda), Figs. 7-13 throughput/slit-loss, explicit 0-10% per-pixel noise floors, and analytically marginalized multiplicative flux-calibration polynomials), rather than 3-4 summary observables; earlier summary-observable estimates and the z=8.5 rank-deficiency claim are retired. Against continuous ultra-recent (t_q ~ 2.64 Myr, D ~ 9.0x, Z ~ 0.0048) f_esc=0 impostors on a converged refined 5D fitting grid, full PRISM alone achieves AUC = 0.922-0.947 (TPR = 0.51-0.53 at B12 > 100, FPR = 0.01) at z=6 (4.77-10 h, 5%/5%) and AUC = 0.774-0.815 (TPR = 0.03-0.06) under free quadratic calibration; adding 10-19 h G140M/F070LP raises this to AUC = 0.990-0.995 (TPR = 0.81-0.90) at 5%/5% and AUC = 0.968-0.985 (TPR = 0.51-0.67) under free quadratic calibration (at z=8.5, 10-20.9 h G140M/F100LP lifts AUC from 0.938-0.950 to 0.984-0.996 and TPR from 0.50-0.56 to 0.77-0.90 at 5%/5%). Full code, reproducible results, and documentation are in the linked folder (`README.md`, `solution.md`, `full_prism_grating.py`, `exposure_time.py`).
