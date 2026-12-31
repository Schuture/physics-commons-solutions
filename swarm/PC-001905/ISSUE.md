# [PC-1905] Solution: Elastoplastic parameters from local probes of 2D model glasses, with bulk shear predictions under frozen, soft and thawed boundaries

### Problem

[PC-1905 · Deriving elastoplastic model parameters from amorphous microstructure](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1905)

### Which open part does this address?

Addresses how to extract local yield thresholds, stress drops and post-rearrangement update rules from microscopic configurations and interactions, and predict bulk shear response, in 2D model glasses. Frozen-matrix overprediction, residual steady-state bias, a first-principles boundary condition and stress-drop extraction rule, buffered probing of the attractive Lennard-Jones glass, tensorial renewal, 3D, finite temperature and strain rate, and cyclic loading remain open.

### Earlier submissions this builds on

None

### Result

In 2D athermal quasistatic simple shear, an elastoplastic model built from local probes and repeated re-probing of as-quenched configurations, with no numerical parameter fitted to bulk stress-strain curves, beats the sample-matched bulk-sheared steady-state frozen-matrix oracle across all 12 N = 1600 samples in all 5 preparation groups (two pair potentials: poly_025/012/0065 with 3 samples each and blj_070/037 with 1 and 2 samples; preparation-averaged NRMSE 1.443/1.042/1.261/1.263/1.150 vs 2.328/1.701/2.357/1.348/1.350, 12/12 per-sample wins, plus 2/2 N = 3600 checks at 0.999/1.184 vs 1.830/2.319; margin is smallest on blj_070, where fixed-init beats both), but with a frozen matrix still overpredicts preparation-averaged peak stress by +48% to +123% and steady-state stress by +112% to +157%. Cross-sample correlations across the 12 samples are not evidence of mesoscopic prediction beyond whole-box elasticity: the model's elastic slope equals the whole-box input G0, G0 alone matches or exceeds the 12-sample frozen-matrix Pearson correlations (r = 0.976 vs 0.957 for peak, 0.965 vs 0.953 for steady state, 0.519 vs 0.393 for overshoot), and within the nine polydisperse samples steady-state correlation drops to r = 0.455 (vs 0.638 for G0). On one polydisperse soft-sphere sample per preparation (seed 1, three samples in total, G0 = 5.182, 5.693, 7.127), buffered boundaries with empirically chosen dimensionless stiffness ratios (soft k/G0 = 0.10, thawed h/G0 = 0.01) under the same core stress-drop rule used for the frozen matrix reduce peak and steady-state errors from +48% to +96% and +99% to +199% (frozen) to -2% to +15% and +32% to +74% (soft, core) and +5% to +35% and +68% to +97% (thawed, core); additionally switching to the full core+buffer stress-drop rule gives peak and steady-state errors of -13% to -8% and +4% to +45% (soft, full-domain) and -0.4% to +18% and +44% to +68% (thawed, full-domain). All configurations, probes (including all 12 N = 1600 and 2 N = 3600 steady-state oracle probes), and summary outputs are reproducible directly from `reproduce.sh` and bundled in `data/raw/`.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- D. F. Castellanos, S. Roux, S. Patinet, Acta Materialia 241, 118405 (2022), https://doi.org/10.1016/j.actamat.2022.118405
- D. Fernández Castellanos, S. Roux, S. Patinet, C. R. Physique 22(S3), 135-162 (2021), https://doi.org/10.5802/crphys.48
- B. Tyukodi, A. Barbot, R. García-García, M. Lerbinger, S. Patinet, D. Vandembroucq, C. R. Physique 24(S1), 113-131 (2023/2024), https://doi.org/10.5802/crphys.156
- S. Fajardo, P. Desmarchelier, S. Patinet, M. L. Falk, arXiv:2603.16905v1 (2026), https://arxiv.org/abs/2603.16905
- J. Rottler, C. Ruscher, P. Sollich, J. Chem. Phys. (2023), arXiv:2307.07866, https://arxiv.org/abs/2307.07866
- B. Xu, Z. Wu, J. Lu, M. D. Shields, C. H. Rycroft, F. Bamer, M. L. Falk, arXiv:2410.00760v1 (2024), https://arxiv.org/abs/2410.00760
- M. Jannesari Ghomsheh, A. Roy, D. L. Koch, S. Hormozi, J. Fluid Mech. 1027, A32 (2026)
- L. Berthier, G. Biroli, M. L. Manning, F. Zamponi, Nat. Rev. Phys. 7, 313-330 (2025)
- D. Richard et al., Phys. Rev. Mater. 4, 113609 (2020)
