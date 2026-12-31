# [PC-3787] Solution: Ekpyrosis-to-ghost-bounce evolution in 1+1D planar GR: homogeneous shear bound, gradient smoothing, and stopping-criterion limits

### Problem

[PC-3787 · Connecting ekpyrotic smoothing to a nonsingular bounce with inhomogeneities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3787)

### Which open part does this address?

Addresses the request for one explicit NEC-violating model evolved continuously from inhomogeneous ekpyrotic contraction through a bounce, giving the exact homogeneous Bianchi-I shear threshold, head-to-head ekpyrotic vs. matter-like contraction comparison for scalar-gradient/curvature smoothing (including the bands where each model yields lower pre-bounce gradients) and the upper wavenumber collapse cutoff, Kasner-axis shear-sign asymmetry with ultralocal collapse certification for negative background shear, and an explicit audit of harmonic-slicing stopping-criterion and post-bounce turnaround limits. Asymptotic inhomogeneous ghost-gradient and positive-shear thresholds, a general multi-parameter criterion in shear, gradient and curvature fractions at the start of the bounce, 3+1D evolution, ghost-free NEC violation, and long ekpyrotic phases remain open.

### Earlier submissions this builds on

None

### Result

Numerically, in 1+1D planar GR (8πG=1, periodic, harmonic gauge) with a canonical scalar (c=4 ekpyrotic potential turning over to w=0, about 1.2–2.5 e-folds) and a classical massless ghost χ, homogeneous Bianchi-I data bounce at σ²/|E_χ|=0.98 and collapse at 1.02 (matching proper-time DOP853 to ≤3.2e-7). Comparing ekpyrotic contraction (N_ekp≈1.54) head-to-head against matched w=0 contraction (arXiv:1308.3044) at f1=0.03 (eps_ko=0.025) at the pre-bounce peak-|H_loc| (pk) reference time: ekpyrotic contraction's own initial-to-pk scalar-gradient suppression is 7.7–12.6× for k1/|H0|∈[1.0,3.2] (vs. 2.4–2.7× in the w=0 control) and 15.4–99.3× for k1/|H0|∈[11.1,44.0] (vs. 4.3–26.1× in the control), corresponding to direct control-to-ekpyrotic pk gradient ratios of 3.1–5.2× on [1.0,3.2] (curvature 3.0–5.0×) and 2.8–23× on [11.1,44.0] (curvature 1.9–38×), with smaller gains of 1.3–1.8× at k1/|H0|∈{4.8,8.5,9.5} (all confirmed at N=512, and at N=1024 for 1.0, 3.2, 11.1, 15.8, and 44.0). Conversely, the w=0 control suppresses scalar gradients more than the ekpyrotic run at k1/|H0|=6.3 by 4.32× (N=256,512; 4.33× at N=1024; control-favored across [5.5,7.5] due to a control standing-wave gradient node near pk) and at k1/|H0|=50.6 by 3.54× at N=256 (control 12392× vs. ekpyrotic 3502.5× own suppression), 3.35× (~3.4×) using the probe_H_post_fix.csv N=512 rows (k1=1.60 vs. control 50.6), and 3.47×/3.50× at exact matched N=512/1024 (driven by near-collapse deep contraction N_min=-2.14, σ²/|E_χ|=0.807 and a standing-wave node in the control, while ekpyrosis still retains 2.44× smaller pk curvature and 2.56× smaller shear). The ekpyrotic gradient-smoothing advantage is therefore restricted to the supported bands [1.0,3.2], {4.8,8.5,9.5}, and [11.1,44.0], while N_ekp≈1.54 shifts the upper bounce wavenumber cutoff up ~15–25% from the w=0 control's k1/|H0|∈[50.6,53.8] (already collapsing at 52.5 in harmonic slicing; (53.2,53.5] in synchronous proper time) to k1∈[1.940234,1.940430] in harmonic slicing (k1/|H0|≈61.34, N=1024, stop-invariant across rel_expand_stop∈{0.4,0.8,1.5} and H_crunch_stop∈{500,5000,50000}) and to k1∈(2.00,2.05] (k1/|H0|∈(63.2,64.8], +18–22% synchronous-to-synchronous) in synchronous proper-time cross-checks (where k1=1.95 and 2.00 still bounce cleanly at N=256,512). For pure ghost-gradient data (k1=0.0316, initial peak σ²/|E_χ|=1.58 f3²), all worldlines cleanly pass first bounce at least up to f3=0.54 (N=512,1024, rel_expand_stop=1.9, H_norm≈3e-4), and tested f3∈[0.55,4.00] yield mixed outcomes without global collapse; however, the previously reported f3∈[0.520056,0.520117] threshold and quantitative comparison with the local analytic fraction are withdrawn because both depend on rel_expand_stop and H_crunch_stop in harmonic slicing. For k1=0.80, f1=0.03, the previously reported positive-shear threshold near 0.516 is likewise withdrawn because a post-bounce sub-Hubble curvature wave causes later re-contraction at all tested background shears including 0 (already mixed at 0.30 for rel_expand_stop=1.5 at N=256–1024). Separating first bounce from later re-contraction, all worldlines pass first bounce for positive background shear up through at least 1.25 (H_crunch_stop=500, rel_expand_stop-independent) and 1.50 (H_crunch_stop=50000), while the asymptotic positive-shear threshold remains inconclusive; for negative background shear, slow g11 contraction freezes gradients/curvature (≤1.4e-4 by t=250) and cross-checking with an independent synchronous-gauge solver (sync1d_bounce.cpp) resolves a sharp proper-time first-bounce threshold in [0.654, 0.658] (via pre-bounce reflection into kination, identical at H_crunch_stop=500 and 50000, 3-resolution N=256–1024 converged) and certifies asymptotic global collapse for background shear ≥0.99 in both gauges (frozen min σ²/|E_χ|=1.00730>1 at 0.99 and 1.02004 at 1.00, ne=0 through H_crunch_stop=50000 at N=256, 512).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Xue, Garfinkle, Pretorius, Steinhardt, Phys. Rev. D 88, 083509 (2013), arXiv:1308.3044, https://arxiv.org/abs/1308.3044
- Corman, East, Ripley, JCAP (2022), arXiv:2206.08466, https://arxiv.org/abs/2206.08466
- Ijjas, Steinhardt, Garfinkle, Cook, JCAP (2024), arXiv:2404.00867, https://arxiv.org/abs/2404.00867
- Aurrekoetxea, Clough, Lim, Living Reviews in Relativity (2025), arXiv:2409.01939, https://arxiv.org/abs/2409.01939
- Stingley, General Relativity and Gravitation (2026), arXiv:2512.11885, https://arxiv.org/abs/2512.11885
- Brown, McNamara, Saini, Singh, arXiv:2412.12274, https://arxiv.org/abs/2412.12274
