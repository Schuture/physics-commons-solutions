# [PC-6998] Solution: Kac–Rice model of redshift-space void–void and void–galaxy correlations for a spherical-minima finder, tested on particle-mesh mocks

### Problem

[PC-6998 · Predicting cosmic void auto-correlations and void–galaxy cross-correlations in redshift space](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6998)

### Which open part does this address?

This addresses parameter-free prediction of both redshift-space correlations from cosmology and a specified void finder, for one spherical-minima finder family only. Unbiased parameter recovery is not achieved (even at the true fiducial cosmology, with void-center velocity included in the Case A void–galaxy pairwise velocity, the five-bin void–galaxy monopole+quadrupole fit is rejected and biased at f = 0.9215 ± 0.0213 [+8.10σ] and ε_AP = -0.00740 ± 0.00129 [-5.75σ], χ²_min/dof = 27.06/8; s_min = 32.5 and 42.5 fits hit the ε_AP = -0.024 grid bound; the joint vvA+vgA fit is rejected and biased at 40.95/12; and mismatched fiducial Ω_m = 0.25 and 0.35 are biased by -2.50σ and -14.33σ in ε_AP), and accurate wall and redshift-space-void modeling, watershed-type finders, HOD galaxies and survey effects remain open.

### Earlier submissions this builds on

None

### Result

For a Gaussian-smoothed spherical-minima void finder in flat ΛCDM, with measured linear tracer bias and no fitted nuisance parameters, a model built on Gaussian-peak (Kac–Rice) statistics, a sharp hard-sphere cut Θ(r − R_ex) (without a Percus–Yevick g_PY factor; adding g_PY shifts the Case A monopole at s = 22.5 h⁻¹ Mpc from -0.265 to -0.246 and worsens χ²/dof from 5.72 to 7.37), and Desjacques (2008) peak-velocity mapping gives 24-box χ²/dof (z=0.5, 6.29 h⁻³ Gpc³, dark matter) of 5.72 (monopole) and 0.55 (quadrupole) for the void auto-correlation with real-space-found voids, and 64.28 and 3.39 with redshift-space-found voids without the extra advection term. For the Case A void–galaxy cross-correlation, including the Desjacques (2008) void-center peculiar-velocity pull term −⟨δ_g(r) v_v(0)·r̂⟩ in the mean pairwise velocity v_12^vg(r) brings theory v_vg(r) within -3.3%/+0.4%/+3.3% of the 24-box mock measurement at r = 32.5/37.5/42.5 h⁻¹ Mpc (vs. +28% to +56% without it), cuts fiducial 24-box vgA0/vgA2 χ²/dof from 31.18/13.84 to 22.71/6.16 (272.50/12 and 73.96/12), cuts out-of-sample Ω_m=0.35/σ_8=0.90 vgA0 from 142.80 to 43.98, and reproduces the biased-tracer (b_g = 1.965) large-scale infall reversal and negative vgA2 sign flip (6.77/dof). At the true fiducial cosmology, fitting only the velocity-field amplitude f (at fixed P_L(k) and real-space density profile) and AP distortion ε_AP to five void–galaxy monopole+quadrupole separation bins (s = 22.5, 32.5, 42.5, 52.5, 62.5 h⁻¹ Mpc; dof = 8) gives f = 0.9215 ± 0.0213 (+8.10σ vs. true 0.7492) and ε_AP = -0.00740 ± 0.00129 (-5.75σ vs. true 0) with χ²_min/dof = 27.06/8 (p = 6.9×10⁻⁴; χ² = 99.74 at truth), so the model is both rejected and strongly biased; s_min = 32.5 and 42.5 h⁻¹ Mpc reach the lower ε_AP = -0.024 grid bound (22.46/6 and 18.72/6), the joint vvA+vgA fit gives f = 0.9215 ± 0.0219 and ε_AP = -0.00760 ± 0.00128 (χ²_min/dof = 40.95/12, p = 5.0×10⁻⁵), and mismatched Ω_m^fid = 0.25 and 0.35 give +5.30σ/+13.27σ in f and -2.50σ/-14.33σ in ε_AP (30.47/8 and 40.96/8). Fitting the quadrupole alone improves goodness of fit (χ²_min/dof = 1.81/3, 1.80/3, and 3.17/3 at Ω_m^fid = 0.30, 0.25, and 0.35), confirming that the inner-wall monopole profile mismatch drives the strong 0+2 bias, yet truth remains displaced in the correlated 2D (f, ε_AP) plane (Δχ² = 6.61 at 0.30 and 39.55 at 0.35), and Hartlap-safe 12-box biased and out-of-sample vgA fits remain biased (biased 0+2: 1496.37/4 at bounds, quad: -4.74σ/-3.96σ; out-of-sample 0+2: +6.75σ/-5.55σ at σ_8=0.70, -5.40σ at σ_8=0.90, -8.43σ/-2.95σ at R_G=10).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Contarini, Verza & Pisani (2026), arXiv:2601.14362, https://arxiv.org/abs/2601.14362
- Chuang et al. (2017), arXiv:1605.05352, https://arxiv.org/abs/1605.05352
- Desjacques (2008), arXiv:0806.0007, https://arxiv.org/abs/0806.0007
- Variu et al. (2023), arXiv:2211.04328, https://arxiv.org/abs/2211.04328
- Correa et al. (2021), arXiv:2007.12064, https://arxiv.org/abs/2007.12064
- Correa et al. (2022), arXiv:2107.01314, https://arxiv.org/abs/2107.01314
- Fraser et al. (2024/2025), arXiv:2407.03221, https://arxiv.org/abs/2407.03221
- Degni et al. (2025/2026), arXiv:2509.08884, https://arxiv.org/abs/2509.08884
- Nan (2026), arXiv:2605.12482, https://arxiv.org/abs/2605.12482
