# [PC-1365] Solution: Near-symmetry flip Monte Carlo for rigid Lewis-Wahnström ortho-terphenyl: in-plane orientational speedups, parity with MD on site and centroid relaxation

### Problem

[PC-1365 · Enhanced-sampling algorithms for ultrastable molecular glasses with rotational degrees of freedom](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1365)

### Which open part does this address?

It addresses whether enhanced-sampling gains can be obtained for a rigid molecular glass former with attractive (and optionally dipolar) interactions while keeping the Hamiltonian and composition. Still open: equilibration of all orientational and translational observables below the model's own glass transition, structural/site-density and centroid-translational speedups over MD, decorrelation of the ±n director, and strongly asymmetric or all-atom molecules.

### Earlier submissions this builds on

None

### Result

For rigid 3-site Lewis-Wahnström ortho-terphenyl at fixed density 0.3212 σ⁻³, Metropolis flips by the single physical near-symmetry move family modulo exact C2 base-site symmetry — body-frame in-plane rotations Q_{±121.000299°} (RMSD 0.1503 σ) — combined with local moves, satisfy detailed balance by Haar right-invariance without changing the Hamiltonian or composition. (Because the two base sites are identical, the 180° turn about the apex axis is an exact C2 symmetry; the sign of n is unphysical, and the earlier K180 moves satisfy K180 = Q121 × Rx(π) and are physically identical to Q121.) Once identical-site relabeling is removed by reassigning site indices to the nearest previous positions after each accepted flip (and cross-checked with permutation-invariant collective F_coh(q≈7.0)), genuine wall-clock CPU speedups over same-hardware symplectic rigid-body MD (N=108) occur only for physical in-plane apex/dipole reorientation: directly (without extrapolation) at T=0.55 by 11.1× for P1(u) and 2.9× for P2(u), at T=0.48 (2 vs 2 seeds) by 4.3× direct for P2(u) and ~14.9× for P1(u), and at T=0.42 (3 vs 3 seeds, using single-exponential lower bounds on partially decayed MD curves) by ~13.9× for P1(u) (48.5 s vs ~672 s) and ~4.2× for P2(u) (73.5 s vs ~305 s). By contrast, relabeling-free site F_s(q=7.0) (71.9 s curve-mean; 61.7–89.4 s across seeds) and collective F_coh(q≈7.0) (~127 s) roughly match MD to ~2× within ~2.4× single-seed MD variance (0.68–0.75× at T=0.55, 1.34× at T=0.48, and 1.3–2.1× vs our T=0.42 MD seeds or ~1.0–1.2× vs the earlier 76.5 s MD figure), and the centroid MSD rate per CPU second matches MD (7.85e-4 vs 6.99e-4), although the late-time centroid diffusion slope per sweep is 3.8–10.1× that of local Monte Carlo for T=0.55–0.32.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Leoni, Ozawa, Russo, Yanagishima, Ninarello, Computational Methods toward Ultrastable Glasses, arXiv:2605.02679v2, https://arxiv.org/abs/2605.02679v2
- Simon, Barrat, Berthier, Molecular motion at the experimental glass transition, Phys. Rev. X 16, 011035, arXiv:2506.21290v2, https://arxiv.org/abs/2506.21290v2
- Böhmer, Dyre, Costigliola, Swap Monte Carlo for diatomic molecules, Phys. Rev. E 112, 035402, arXiv:2504.15238v2, https://arxiv.org/abs/2504.15238v2
- Pedersen, Hudson, Harrowell, Crystallization of the Lewis–Wahnström ortho-terphenyl model, J. Chem. Phys. 134, 114501, arXiv:1011.1702, https://arxiv.org/abs/1011.1702
