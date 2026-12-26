# PC-7011: f_NL scale cuts for P+B on FastPM biased mocks, and a toy test of a correlator-organized field-level likelihood

On 1 (Gpc/h)^3, z=0.5, nbar=3e-4 (h/Mpc)^3 FastPM dark-matter mocks with Lagrangian cubic bias, Poisson counts and a second-order bias model with Gaussian noise, requiring |bias| <= 0.25 sigma, separate P and B cutoffs give sigma(f_NL) smaller than matched cutoffs by a factor 1.173 (local: 59.2 vs 69.4) and 1.113 (equilateral: 629.5 vs 700.8). In an exact 3-mode test at moderate coupling, a field-level likelihood with matrix-exponential conditional covariance has score bias/sigma -0.0030 (vs -0.0819 for the quadratic truncation) and sigma 2.84, compared with 10.88 for a hybrid Gaussian high-k likelihood and 2.65 for exact field-level inference.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7011

Limits: The mocks are particle-mesh dark-matter fields (2.8-8.0% power deficit at k=0.09-0.17 h/Mpc against a finer mesh), without halos or redshift-space distortions, and the quoted P cutoff labelled 0.20 h/Mpc reaches a bin centre of 0.1876. The cutoff gains depend on the noise case: with Gaussian noise they are only 1.001 (local) and 1.061 (equilateral). The 3D field-level and sampling checks use small grids and few realizations, and the longer pipeline scripts were audited but not rerun end to end.
