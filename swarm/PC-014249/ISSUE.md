# [PC-14249] Solution: Numerical evidence for smooth equilibria through L=26.0 and thinning toward collapse near L≈27.72–27.76 in the line-tied Hahm–Kulsrud–Taylor slab (δ=0.05)

### Problem

[PC-14249 · Finite-length current singularity in the line-tied Hahm–Kulsrud–Taylor slab](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14249)

### Which open part does this address?

Addresses whether the nonlinear branch develops an unbounded axial current at finite L, extending the branch of Zhou et al. (2018, arXiv:1705.03390) from L<20 to L=27.70–28.0 with smooth equilibria converged in both h_mid and full-axis j_z through L=26.0 (strictly past L_n≈25.81) and tightly bracketed midplane compression h_mid at L=27.0–27.5 (while axial j_z is already unconverged from L=27.0 onward). It remains open to prove finite-L blowup, to achieve full axial current convergence (including footplate constancy) at L≥27.0 and establish a rigorous bound on L_c (or exclude a very small nonzero h_mid beyond L=27.76), to converge the exact compressible pressure-supported benchmark (p₀=0.1−x²/2, γ=5/3) at L≥26, and to test symmetry-breaking modes at L>20.

### Earlier submissions this builds on

None

### Result

Numerically, not as a proof or established bound on L_c: for a=0.25, k=2π, δ=0.05, using an exact area-preserving (J=1) full-domain [-a,a] S₁+S₂-symmetric reduced-MHD solver (hkt_gen_sym.c) with separable spectral preconditioning—which removes an artificial x₀=0 V-kink present in the earlier half-domain [0,a] runs and achieves strictly lower potential energy—smooth equilibria converged in both midplane compression h_mid=∂x/∂x₀ and full-axis current j_z persist strictly past Zhou et al.'s extrapolated L_n≈25.81 through L=26.0. At L=24.0 and 25.0, h_mid agrees to 0.12–0.13% across two grids with full-axis j_ax=10.550±0.025 and 14.525±0.053; at L=26.0 across three SYMX grids up to 56×81×36 (159,560 DOFs), h_mid spans 0.06379–0.06413 (0.53% spread), interior j_int (z≥0.08 L/2) spans 22.95–23.06 (0.48% spread), full-axis j_ax reaches 23.00±0.13 (footplate j_z(0)=22.52, 97.7% of j_int=23.05), and j_z(L/2) spans 22.99–23.06 (0.33% spread). From L=27.0 onward, h_mid remains tightly bracketed across grids, but axial current j_z is already unconverged (not only from L=27.5): at L=27.0 across eight SYMX grids/mappings (including lowest-energy sine 56×81×36, V=3.5929347624×10⁻², below 60×65×32's 3.5929347627×10⁻², and independent conformal Möbius β_y=0.25 with h_mid=0.02780), h_mid spans 0.02689–0.02820 (4.7% spread), while full-axis j_ax spans 48.37–54.33 (11.6% spread; axis stds 2.3–9.1), interior j_int spans 53.02–55.36 (4.3% spread; single-grid stds 0.17–2.91), footplate j_z(0) spans 27.72–45.98 (still 15% below bulk), and midplane j_z(L/2) spans 41.62–57.86 (32.6% spread, with the 41.62 dip on 60×65×32 due to sx=7.5 stretching with ny=65 and absent on 56×81×36 at 53.76); at L=27.25 across three grids, h_mid spans 0.01818–0.01861 (2.35% spread), while j_ax spans 67.29–78.22 (15.0% spread), j_int spans 78.25–81.70 (4.3% spread), and j_z(0) spans 29.99–56.47 (31% below bulk); at L=27.5 across four grids/mappings (including Möbius β_y=0.25 with h_mid=0.00992), h_mid spans 0.00832–0.01046 (6.5% between the two finest sine grids 0.00832–0.00888), while j_ax spans 109.6–153.0, j_int spans 136.2–173.0, j_z(0) spans 32.45–69.51, and j_z(L/2) spans 141.5–168.5. Positive states still exist at L=27.60 (h_mid=0.004757 on 48×65×32 and 0.005266 on 56×81×36, matching the out-of-sample power-law prediction 0.00495 vs exponential 0.0230) and L=27.70 (h_mid=0.001603 on 48×65×32 and 0.001997 on 56×81×36, strongly unconverged in j_z), directly ruling out the earlier 27.60–27.63 estimate, while L=28.0 hits the h→0 positivity barrier (h_mid=3.16×10⁻⁶, min h_ov=−1.38×10⁻⁶). Power-law and linear-tail extrapolations on the lowest-energy SYMX branch over L∈[24,27.5] (and L≤27.70) point to L_c≈27.72–27.76 (strictly below linear L_f≈28.40), reported as suggestive numerical evidence rather than an established bound. All 48 binary solution snapshots (including all L=27.5, 27.60, 27.70, 28.0, and Möbius .bin files), diagnostic tables, cross-grid spreads, and reproduction commands are packaged in the repository.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Zhou, Huang, Qin & Bhattacharjee, Formation of Current Singularity in a Topologically Constrained Plasma, ApJ 852, 3 (2018), arXiv:1705.03390, https://arxiv.org/abs/1705.03390
- Pontin, Hornig, et al., The Thickness of Electric Current Sheets and Implications for Coronal Heating, Frontiers in Physics, arXiv:2307.13825, https://arxiv.org/abs/2307.13825
- He, Farrell, Hu & Andrews, Helicity-preserving finite element discretization for the Parker problem (2025), arXiv:2501.11654, https://arxiv.org/abs/2501.11654
