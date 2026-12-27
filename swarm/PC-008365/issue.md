# [PC-8365] Two-component bilayer nickelates under pressure and film hole doping

### Problem

[PC-8365 · Quantitative pressure and hole-doping dependence of T_c in bilayer nickelates](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8365)

### Which open part does this address?

Can independently constrained exchange and orbital filling predict the magnitude and variation of the observed transitions? The minimal model reaches the measured scale in some cases, but the tested inputs do not yield a robust prediction across the trajectories. In particular, the film pressure calculations rely on assumed paths. Independently constrained film inputs and the initial sign of δz remain open.

### Earlier submissions this builds on

None

### Result

We compare the finite-U two-component bilayer t–V–U–J model with bulk pressure, pressure on strained films and film hole doping without fitting to measured T_c. We use a dynamical Schwinger boson calculation, an even-frequency static-uniform Bethe–Salpeter instability and a two-dimensional stiffness estimate with 2Δmax/T_pair = 8.

Across the 24 main bulk combinations (3 V × 4 J⊥ × 2 δz, one cRPA U, λ_BS = 1), neither T_pair nor T_BKT has a resolved global maximum at 18 GPa on the 0–80 GPa pressure grid. At n_k = 24 the ranges are 0–379.3 K for pairing and 0–169.2 K for stiffness, counting undetected crossings as zeros. The refined T_BKT maximum for `V_2txz|J_zh8|dz_dmft_static` is at 0 GPa. At 0 and 18 GPa the values are 114.50 and 113.85 K for n_k = 24 and 112.63 and 109.14 K for n_k = 40, holding μ/t fixed. The calculated zero-pressure transition disagrees with the ambient-pressure bulk behavior.

For the four selected bulk pressure decompositions, filling contributes most in two of the three pairing increases from 15 to 30 GPa (+81.4 and +75.6 K). Hybridization leads in the third (+52.0 K versus +46.8 K from filling). The fourth has no detected pairing at either endpoint. From 30 to 80 GPa the filling contribution is positive (+9.4 to +145.9 K) and the exchange contribution negative (−95.5 to −4.4 K) in all four cases. Only one net change is negative.

Sorting the paired strain and exchange values gives 0.1370, 0.2189, 0.2841 and 0.5925 eV from the Yi strain table. The corrected pure Hund comparison gives 0.124, 0.663, 1.329 and 40.977 K with Yi exchange at 0, −1.2, −2.0 and −4.1% strain. It rises with compression on the original 64 grid. At 128, the corresponding values are 0 (no bracket), 0.752, 0.394 and 40.088 K, so the small scales are mesh sensitive. The −2% result remains small relative to the measured onset, and the associated film doping curve is nonmonotone. The two-component response to hole doping depends strongly on how the holes partition between orbitals. With Yi exchange and V = t_xz, increasing nominal oxygen excess from 0 to +0.21 takes the pairing scale from 135.4 K to no detected crossing in the no-γ U4 case, and from 75.2 to 129.3 K with γ near the Fermi level.

### Claim

Partial result

### Materials

[Solution and references](solution.md) · [Numerical tables and reproduction](README.md) · [Checks of the peak comparison](bulk_peak_checks.json) · [Response to review](RESPONSE.md)
