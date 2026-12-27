This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The full first-order shell shift follows from Eq. (112) of arXiv:2607.28321, and both an independent thermal mixing source and its effect on the left-handed density ahead of the wall remain unresolved.

1. Thank you for pointing out the distinction between flavor and chirality. I corrected `solution.md` §1, `result.json` and the issue title and result in `issue.md`. In [arXiv:2607.28321](https://arxiv.org/html/2607.28321v1#S5.SS3.SSS2), the flavor-universal part is proportional to the identity in flavor space. Equations (80)–(83) retain a general chiral matrix for each spin. With $a_{1s}=a_{2s}=0$, $K^0=A_{+,0}-sA_{-,s}$ and $K_z=sA_{+,s}-A_{-,0}$, Eq. (112) gives $m_D^2\theta'\partial_{k_z}K_z/K^0$. I removed the novelty labels. The spin decomposition agrees with this expression for both spins in `derive_cpv_sympy.py`.

   Sections 2–3 give the remaining contribution. For a spin block with prescribed, phase-independent diagonal self-energies and no explicit gradient corrections to the inverse kernel, transposition makes the second-order diagonal retarded and advanced coefficients even under mass-phase reversal. Equation (5a) gives the allowed odd off-diagonal term. This symmetry leaves the statistical response undetermined. I expand the local current equation for prescribed bath kernels. The corrected occupation difference in §3.3 includes the absorptive cut and the derivative of the subtracted weight. Its local coefficients are $K_n=16.56$ and $K_j=59.94$ GeV$^2$ per color. These replace the earlier local estimates and are separate from the density ahead of the wall.

2. I withdrew the four-regulator range from the issue result, `solution.md` and `result.json`, along with the divergence claim as the regulator is removed. Refining the diffusion mesh at fixed source knots missed the wall sampling error. Section 4 and `htl_transport_bvp.py` now evaluate the sources directly at every active site, including all 510 on the 2,401-point grid.

   At 11.5 GeV with momentum inputs (28, 16), changing the wall grid from 1,161 to 2,401 points moves the `complex_re` comparison by −8.72 percentage points. At fixed 1,161 points, changing to (48, 24) reverses its sign, from +14.32% to −6.63%. A separate collocation solve confirms the reversal. With the same integration endpoint, the two solvers differ by less than 0.004 percentage points on each grid. These are discretization diagnostics. Section 4.4 separates wall, radial and angular changes. The file `numerical_results.json` gives both integrals for every matched pair. The comparison also changes dispersions and weights, so even a stable value would not measure an additional source.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
