# [PC-4469] Solution: Two-stage elastic-subtraction and cluster-flip overlap analysis shows no extended rearrangements or large-domain defect correlations in 3D r^-12 soft-sphere glasses cooled at constant density

### Problem

[PC-4469 · Disentangling collective Gardner criticality from localized defect excitations in constant-density cooled soft-sphere glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4469)

### Which open part does this address?

Addresses the requested size and time dependence of inter-copy overlap correlations with localized rearrangements separated out—distinguishing (i) the 1/R far-field failure of spherical geometric masking, (ii) absence of extended connected clusters and nonlinear matrix rearrangements via linear-elastic subtraction, and (iii) direct clone-symmetric tests of correlated flipping among the removed localized clusters with explicit finite-(Ns, Nc) resolution limits—and finds no critical scaling for this model and cooling path within N <= 8000 (fixed matched waiting time 40 across sizes, plus waiting time <= 1600 at N = 1000). Weak localized-cluster correlations below our N = 8000 resolution floor (D_corr <= 2 domains or <= 25-30% coherent flipping), longer times, larger systems, temperatures far below 1e-4, other potentials and dimensions, and whether a sharp Gardner transition exists in three dimensions remain open.

### Earlier submissions this builds on

None

### Result

Numerically, for 3D polydisperse non-additive r^-12 spheres at density 1.0 cooled from Tg = 0.070 to T = 1e-4 under a strictly matched equilibration and waiting-time protocol across N = 500-8000 (waiting time 40, Nc = 6, 100% FIRE-converged inherent structures), we separate the analysis into two distinct stages with explicitly scoped sensitivity. First (Stage I, extended clusters and matrix linearity), subtracting the exact symmetrized pair-Hessian linear-elastic far-field of individually identified localized inherent-structure clusters (single-cluster participation ratio P <= 40, 1-hop interaction-graph boundary) retains 86.8-94.8% of active particles across all sizes, finds zero extended connected clusters (P > 40; at tighter P <= 25, 1/120 pair at N = 4000 has a P = 35.9 cluster), explains 99.68-99.93% (median) of outside-core inherent-structure squared displacement with small midpoint-Hessian force residuals |H_bar * dr_IS|_rms(r > 3) = (6.8-9.1)e-4, and collapses the residual susceptibility to the T = 0.03 harmonic phonon floor: chi_el-sub ~ N^(-0.012 +- 0.047) (ratio over harmonic baseline N^(-0.239 +- 0.089); S_el-sub(k_min)/S_harm(k_min) ~ N^(+0.060 +- 0.078); unchanged at 10x longer waiting time 400 with chi_el-sub = 3.87 +- 0.82; full-IS-subtracted intra-basin R_vib ~ N^(-0.195 +- 0.087)). By exact force balance H_MM(dr_M^IS - u_M^el) = (H_bar * dr^IS)_M = f_M^nl (verified to 3.8e-5), linear-elastic subtraction removes any force-balanced far-field sourced by the removed localized clusters and therefore does not test whether those clusters flip coherently together (verified on a K = 4 force-balanced synthetic benchmark on real N = 1000 dumps where chi_el-sub = 2.22-2.52 whether defects flip independently or coherently, against 58.7 vs 196-201 unmasked); the earlier non-force-balanced plane-wave bound is withdrawn, and the near-jamming WCA phi = 0.85 control (N = 500-2000, waiting time 300; chi_el-sub ~ N^(+0.62-0.69), extended clusters P > 40 rising from 16% to 77%, R^2_med = 2.9%) validates detection of unremoved extended clusters only. Second (Stage II, inter-basin correlations among the removed localized clusters), we introduce a clone-permutation-invariant localized-cluster-site overlap susceptibility chi_site^th (exact independent-TLS null = 1, responding strongly to both ferromagnetic and frustrated spin-glass coherent flipping on the K = 4 benchmark: 1.20 -> 4.29 and 4.89, with chi_site^(w): 0.99 -> 3.65 and 3.75, and Fano factor F_in: 0.57 -> 1.72 and 1.96). Across N = 500-8000 (active sites/parent rising from 1.65 to 20.75 while individual clusters remain microscopic, <P> = 1.44-2.63), chi_site^th stays flat at 1.52 +- 0.11, 1.48 +- 0.29, 1.50 +- 0.16, 1.62 +- 0.40, 1.45 +- 0.30 ~ N^(-0.006 +- 0.062) (95% UB +0.115; tw = 400: 1.21 +- 0.14; Nc = 12 convergence check at N = 2000: 1.30 +- 0.19 with chi_site^(w) = 0.97 +- 0.06; deeper Tg = 0.062 at N = 1000: 0.96 +- 0.11, F_in = 0.52 +- 0.10), displacement-weighted chi_site^(w) ~ N^(-0.077 +- 0.038) (95% UB -0.003), F_in = 0.834 +- 0.083 to 0.788 +- 0.159 ~ N^(-0.058 +- 0.068) (95% UB +0.075; flat ~1.5x above the finite-Nc = 6 independent-TLS null 0.47-0.50 due to short-range R <= 3.5 sigma coupling), zero-bias pair co-activation C_site(R) drops from +0.33..0.65 at R = 2.5 sigma to +0.036 +- 0.037 (N = 4000) and +0.037 +- 0.014 (N = 8000) for R > 4 sigma (long-range contribution Delta chi_site^long = +0.21 +- 0.08 to +0.36 +- 0.24), g_cc(r >= 3.5) ~ 1.0, S_cc(k_min) = 0.91-1.21, and S_site(k_min) = 1.00 +- 0.07 -> 1.22 +- 0.06 ~ N^(+0.063 +- 0.027) (95% UB +0.116). Calibrated finite-(Ns, Nc = 6) Monte Carlo at N = 8000 (Ns = 4, K = 21) rules out correlated domains of D_corr >= 3 localized clusters and global coherent flipping of >= 35-40% of sites at 95% confidence, while not excluding D_corr <= 2, coherent fractions <= 25-30%, weak long-range pair correlations |rho_bar(R > 4 sigma)| <= 0.06, or slow scaling <= N^(+0.115). At T = 1e-3, pure geometric r = 2.5 masking retains 57.4-74.2% across all five sizes with R(1e-3/0.03) ~ N^(+0.002 +- 0.114), and a continuum elasticity derivation explains why spherical IS-core masking at T = 1e-4 leaves an unmasked Eshelby tail decaying only as 0.827 r_halo/R (keeping ismask_chi_qT at 48-64% of unmasked susceptibility).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- C. Scalliet, L. Berthier, and F. Zamponi, Absence of Marginal Stability in a Structural Glass, Phys. Rev. Lett. 119, 205501 (2017), https://arxiv.org/abs/1706.04112
- C. Scalliet, L. Berthier, and F. Zamponi, Nature of excitations and defects in structural glasses, Nat. Commun. 10, 5104 (2019), https://arxiv.org/abs/1906.06894
- L. Berthier, G. Biroli, P. Charbonneau, E. I. Corwin, S. Franz, and F. Zamponi, Perspective: Gardner Physics in Amorphous Solids and Beyond, J. Chem. Phys. 151, 010901 (2019), https://arxiv.org/abs/1902.10494
- C. L. Hicks, M. J. Wheatley, M. J. Godfrey, and M. A. Moore, The Gardner transition in physical dimensions, Phys. Rev. Lett. 120, 225501 (2018), https://arxiv.org/abs/1708.05644
- Q. Liao and L. Berthier, Hierarchical landscape of hard disk glasses, Phys. Rev. X 9, 011049 (2019), https://arxiv.org/abs/1810.10256
- Y. Jin and H. Yoshino, Computer simulations of the Gardner transition in structural glasses, arXiv:2206.07868 (2022), https://arxiv.org/abs/2206.07868
- L. Berthier and D. R. Reichman, Modern computational studies of the glass transition, Nat. Rev. Phys. 5, 102 (2023), https://arxiv.org/abs/2208.02206
- Q. Liao, L. Berthier, H.-J. Zhou, and N. Xu, Dynamic Gardner crossover in a simple structural glass, Proc. Natl. Acad. Sci. 120, e2218218120 (2023), https://arxiv.org/abs/2209.10917
- M. Rahman and S. Boettcher, Real-space model for activated processes in rejuvenation and memory behavior of glassy systems, Soft Matter 20 (2024), https://arxiv.org/abs/2209.00794
- Q. Wang, D. Pan, and Y. Jin, Gardner transition coincides with the emergence of jamming scalings in hard spheres and disks, arXiv:2410.23797 (2024), https://arxiv.org/abs/2410.23797
- F. Leoni, M. Ozawa, J. Russo, T. Yanagishima, and A. Ninarello, Computational Methods toward Ultrastable Glasses, J. Chem. Phys. 165, 031001 (2026), https://arxiv.org/abs/2605.02679
