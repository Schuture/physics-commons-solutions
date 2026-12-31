# [PC-7011] Solution: Stochastic-bispectrum P+B scale cuts on f_NL=0 and nonzero-f_NL FastPM biased mocks, and a toy test of a correlator-organized field-level likelihood

### Problem

[PC-7011 · Valid scale cuts for comparing field-level and correlator-based galaxy inference](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7011)

### Which open part does this address?

It addresses the scale-cut choice on the P+B side (for both shared Gaussian-IC f_NL=0 mocks and distinct nonzero-f_NL local/equilateral PNG mocks under flat priors on f_NL and the two standard stochastic bispectrum amplitudes, plus informative EFT prior sweeps) and, in a toy model, whether a correlator-organized field-level likelihood can recover discarded information; in the 3D test (k_P=0.14, f_NL=0 mocks) the marginalized local error (65.8 flat / 55.5 Gauss prior) is indistinguishable from the power-spectrum-only value (67.2 flat / 55.8 Gauss prior), so no 3D recovery is shown. The requested ratio of field-level to P+B f_NL errors at bias-validated cuts is not obtained, and TreePM N-body halo or galaxy mocks are not tested.

### Earlier submissions this builds on

None

### Result

On 1 (Gpc/h)^3, z=0.5, nbar=3e-4 (h/Mpc)^3 FastPM dark-matter mocks with Lagrangian cubic bias, Poisson counts, a 2nd-order bias model, flat f_NL prior, and the two standard stochastic bispectrum terms A_shot0/nbar^2 + B_shot*(P_det(k1)+P_det(k2)+P_det(k3))/nbar with flat priors (removing the unmodeled Poisson shot-noise bias that previously produced apparent gains of 1.296x, 1.198x, 1.333x, 1.055x), requiring |bias| <= 0.25 sigma lets matched P+B reach the highest baseline bispectrum cutoff (0.18 h/Mpc) with tighter valid errors and near-unity asymmetric-to-matched cutoff gains on gb3_poiss (unconstrained selection): 1.000x for shared f_NL=0 local (128 boxes, 1000 cov; 0.18 sig=54.4 vs 0.18_0.18 sig=54.4, +0.218±0.024 sigma; mock boot 90% CI [1.000, 1.024], joint mock+cov 68% CI [1.000, 1.016]), 1.003x for shared f_NL=0 equilateral (0.18 sig=746.6 vs 0.20_0.18 sig=744.7; mock boot 90% CI [1.003, 1.003], joint 68% CI [1.000, 1.006]), 1.000x for distinct local f_NL=+50 (64 boxes; 0.18 sig=54.7, +0.174±0.034 sigma, nonlinear recovery 117.9%), and 1.001x for distinct equilateral f_NL=+500 (64 boxes; 0.18 sig=705.0 vs 0.20_0.18 sig=704.2, nonlinear recovery 126.1%); negative-f_NL checks (-50, -500) give 1.000x and 1.000x. Matched 1000-box Poisson covariance (1.017x local, 1.005x equilateral) and an extended-k test to k_P<=0.285, k_B<=0.24 h/Mpc (N_g=96^3, 48 boxes: 1.000x/1.004x on gb3_poiss; 1.003x/1.003x on unclipped gb3 even where equilateral breaks at k_B=0.24 and caps at 0.21 while P stays valid to 0.285) confirm gains remain near unity. Under physically motivated Poisson-centered EFT priors N(1, sig_c^2), local gains stay <=1.027x for sig_c>=0.2 (1.085-1.098x at fixed exact Poisson sig_c=0) and 1.000x for sig_c>=2, while equilateral gb3_poiss gives 1.178-1.186x (f_NL=0, sig_c<=2) and 1.067-1.076x (+500, sig_c<=5; monotone-prefix flat 1.436x/1.075x) due to a non-monotone bias bump at k=0.10-0.16 that 32-box component separation traces to max(1+delta_g,0) void-rectification clipping (12.8% clipped cells, +0.406 sigma on gb3_clip / +0.390 on 2lpt_clip at k=0.14) rather than pure Poisson shot noise (-0.023±0.051 local, -0.118±0.038 equilateral at 0.18), confirmed by a nearly clip-free ELG-like control suite (b1E=1.3, 1.24% clipped cells) where the equilateral bump vanishes (+0.008 to +0.066 sigma) and both unconstrained and monotone-prefix gains remain 1.000-1.018x (local) and 1.017-1.035x (equilateral) across all sig_c in [0, inf]. On the same clip-free fields, non-Poisson discrete tracers confirm tight Poisson priors (sig_c<=1-2) severely bias super-Poisson satellites (up to +-6.5 sigma) and sub-Poisson counts (+-1.5 sigma) — justifying flat or wide (sig_c>=5) priors — while finite-radius 1-halo satellites (R_1h=3.5 Mpc/h) break the 8p model at k=0.10-0.12 (still 1.000-1.015x asym gain) and are restored to k=0.18 (1.41-1.52x tighter valid errors, 1.000-1.001x asym gain) by adding the two 1-loop k^2-stochastic EFT counterterms. In an exact 3-mode test at moderate coupling, a field-level likelihood with matrix-exponential conditional covariance has score bias/sigma -0.0030 (vs -0.0819 for the quadratic truncation) and sigma 2.84, compared with 10.88 for a hybrid Gaussian high-k likelihood and 2.65 for exact field-level inference.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Pietroni & F. Schmidt, On the Relation Between Field-Level Posteriors, Correlators, and their Likelihoods, arXiv:2604.25385v2, https://arxiv.org/abs/2604.25385
- J. Stadler, Cosmological information from field-level analysis in redshift space, arXiv:2609.16719v1, https://arxiv.org/abs/2609.16719
- A. Andrews et al., Field-Level Inference of Primordial Non-Gaussianity with the Quijote Simulation Suite, arXiv:2603.20855v1, https://arxiv.org/abs/2603.20855
- K. Akitsu et al., Cosmology inference with perturbative forward modeling at the field level..., arXiv:2509.09673v2, https://arxiv.org/abs/2509.09673
- O. H. E. Philcox, M. M. Ivanov, G. Cabass et al., Cosmology with the Redshift-Space Galaxy Bispectrum Monopole at One-Loop Order, arXiv:2206.02800v2, https://arxiv.org/abs/2206.02800
- G. Cabass, M. M. Ivanov, O. H. E. Philcox, M. Simonović & M. Zaldarriaga, Constraints on Multi-Field Inflation from the BOSS Galaxy Survey, arXiv:2204.01781, https://arxiv.org/abs/2204.01781
