# [PC-13058] Solution: Host-mass dust and intrinsic offset between Pantheon+SH0ES calibrator and Hubble-flow SNe Ia, and its effect on H0

### Problem

[PC-13058 · Host-population and dust bias when transferring the Type Ia supernova calibration](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13058)

### Which open part does this address?

Addresses how much the calibrator and Hubble-flow mean standardized magnitudes differ because of host mass, dust, and selection using the corrected Pantheon+ low-redshift host masses, audits the calibrator host-mass scale and propagates both downward and upward zero-point uncertainties (`-0.18` to `+0.36 dex`) to H0, splits the host-population transfer offset into intrinsic and dust terms under a baseline-explicit selection separation (validated independently in synthetic simulations), and propagates a postulated residual offset (including zero) to H0 while demonstrating the exact H0–residual-offset degeneracy. It stays open for homogeneous Union3.1/Prospector re-measurement of the 37 SH0ES calibrator hosts (needed to remove the remaining `~0.26–0.42 km/s/Mpc` calibrator mass-scale systematic), for survey-specific SNANA selection forward modelling inside the hierarchical fit, for local environment or age proxies, and for full reconciliation with the larger intrinsic step in the ZTF DR2 BayeSN analysis (arXiv:2605.06799).

### Earlier submissions this builds on

None

### Result

Reanalyzing Pantheon+SH0ES with the Union3.1/Hoyt et al. (2026, arXiv:2601.19424 App. F) +0.5989 dex low-z host-mass correction on non-calibrator 0.01<=z_CMB<0.15 and baseline-explicit selection isolation from Pantheon+'s biasCor_m_b: (1) Pantheon+ HOSTGAL_LOGMASS.txt provenance (dedicated lines 1–45 block) and cross-matches to Leroy et al. (2019) z0MGS (36/37 unique hosts: P+ − z0MGS = +0.164±0.078 vs -0.389 dex at low-z), Neill et al. (2009) (+0.426±0.165 vs -0.310 dex), and Uddin et al. (2020) CSP-I (+0.071±0.407 med / +0.296±0.239 mean vs -0.198 dex, N=5) show that calibrator overrides sit systematically above the -0.60 dex biased low-z LePHARE scale (apart from four defective rows: 2021pit, NGC 3147 2008fv_comb & 2021hpr, and 2005df_ANU), but do not pin calibrators to zero offset on the Union3.1/Prospector scale: the indirect bridges span -0.36 to +0.18 dex (Uddin+20 N=5 implies -0.36 med / -0.13 mean; z0MGS implies ~-0.02 after z0MGS − Prospector ~ -0.19; Neill+09 implies +0.18 med / +0.08 mean). Propagating both downward and upward calibrator zero-point shifts (-0.18 to +0.36 dex) shifts H0 by an amount comparable to the host-mass+dust term itself: adding +0.36 dex to raw Pantheon+ calibrators (8 rows crossing 10^10) moves S2_Hoyt from 73.318 to 73.535±1.048 km/s/Mpc (+0.217), and in selection-corrected M1a (4x36k total variance), shifting HOYT_CAL across -0.18/0/+0.13/+0.36 dex moves H0 across 73.223 / 73.293 / 73.438 / 73.557 km/s/Mpc (dM_gls from +0.0090 to +0.0069 to +0.0026 to -0.0009 mag), while CLEAN_CAL spans 73.380 to 73.645 (0 to +0.36 dex) and z0MGS spans 73.302 to 73.645 (0 to +0.19 dex). (2) Isolating selection delta_sel shifts raw fixed-Tripp H0 from 73.869 to S0_sel = 73.526±1.048 km/s/Mpc (-0.343 km/s/Mpc, +0.0101 mag GLS; 73.526–73.573 across 5 baselines including no-CAL-anchor z->0 extrapolation); on real data the -0.343 / -0.233 km/s/Mpc division depends on the assumed volume-limited baseline (rebuilt closure cancels mass-independent baseline offsets identically and is removed as validation), while independent synthetic ground-truth tests validate delta_sel recovery to <=0.00029 mag across 6 injected selection models and +0.00048/+0.00127 mag in paired volume-limited vs flux-limited Malmquist simulations. In selection- and mass-corrected M1a (N=1309, tuned 4x36k MCMC), the -0.0543 mag host-mass step splits into comparable intrinsic (-0.0271±0.0161 mag, P<0=0.952; MLE -0.0293) and dust-law (dR_B=+0.578±0.284, P>0=0.979) terms, yielding at the Hoyt-aligned benchmark (0 dex shift) dM_unwt = +0.0032±0.0015 mag (+0.0020 int, +0.0012 dust), dM_gls = +0.0069±0.0014 mag (+0.0038 int, +0.0031 dust), and H0 = 73.293±1.046 km/s/Mpc (spanning 73.22–73.65 km/s/Mpc across -0.18 to +0.36 dex calibrator shifts, all >=5 sigma above Planck 67.4±0.5). (3) An achromatic calibrator residual offset Delta M_resid is strictly degenerate with -5 log10 H0 in Cepheid+SN Ia data alone (verified max |d ln L| = 9.95e-13), propagating as H0(Delta M_resid) = H0(0)*10^(-Delta M_resid/5) (+0.182±0.035 mag needed for Planck 67.4±0.5 from 73.293), while H0-independent calibrator (R_B, tau_E) tests (nested p=0.681 all 42, p=0.089 |c|<0.15) show no significant discrepancy.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hoyt, Rubin, Aldering et al. (2026), Union3.1, arXiv:2601.19424, https://arxiv.org/abs/2601.19424 and https://github.com/tjhoyt/panplus_CorrectedLowZ
- Roy Choudhury (2026), arXiv:2607.24443, https://arxiv.org/abs/2607.24443
- Leroy et al. (2019), ApJS 244, 24 (z0MGS, VizieR J/ApJS/244/24/table4)
- Leja et al. (2019), ApJ 877, 140, arXiv:1812.05608, https://arxiv.org/abs/1812.05608
- Neill et al. (2009), ApJ 707, 1449, arXiv:0911.0690, https://arxiv.org/abs/0911.0690
- Uddin et al. (2020), ApJ 901, 143, arXiv:2006.15164, https://arxiv.org/abs/2006.15164
- Wojtak & Hjorth (2022), MNRAS 515, 2790, arXiv:2206.08160, https://arxiv.org/abs/2206.08160
- Wojtak & Hjorth (2025), A&A 702, A176, arXiv:2506.22150, https://arxiv.org/abs/2506.22150
- Martins, González-Gaitán, Duarte & Mourão, arXiv:2511.14332, https://arxiv.org/abs/2511.14332
- Dixon et al. (2025), MNRAS 538, 782, https://doi.org/10.1093/mnras/staf266
- Ginolin et al. (2026), arXiv:2605.06799, https://arxiv.org/abs/2605.06799
- Popovic et al. (2023), arXiv:2112.04456, https://arxiv.org/abs/2112.04456
- Riess et al. (2022), arXiv:2112.04510, https://arxiv.org/abs/2112.04510
- Pantheon+SH0ES data release, https://github.com/PantheonPlusSH0ES/DataRelease

### Notes

- Revised selection- and Hoyt-mass-corrected hierarchical fit (`M1a`, `N = 1309`, `4×36k` MCMC): intrinsic host-mass step `ΔM_B = -0.0271 ± 0.0161 mag` (`P(<0) = 0.9523`; MLE `-0.0293 mag`) alongside `ΔR_B = +0.578 ± 0.284` (`P(>0) = 0.9785`).
- Calibrator mass-scale uncertainty (`-0.18` to `+0.36 dex` across indirect external bridges) propagates to `H0 = 73.22–73.65 km/s/Mpc` (`ΔM_gls = +0.0090` to `-0.0035 mag`; `Uniform[-0.18, +0.36]` prior marginalization gives `σ_cal = ±0.115 km/s/Mpc`, and a per-host external Prospector-bridged composite across `23` unambiguous HM / `5` LM / `9` discrepant hosts gives `73.691` sharp or `73.415 / 73.368` at `τ_M = 0.25 / 0.50`), comparable in size to the host-mass+dust term at the `0 dex` Hoyt benchmark (`73.293 ± 1.046 km/s/Mpc`).
- On real Pantheon+ data, the `-0.343 / -0.233 km/s/Mpc` selection-vs-host division depends on the assumed volume-limited `BS21` baseline (`S0_sel = 73.526–73.573 km/s/Mpc` across five parametric baselines; `73.527` under model-free local-linear `(c, M*)` kernel matching); an achromatic residual offset `ΔM_resid` is strictly degenerate with `-5 log10 H0` in Cepheid+SN Ia data alone (`max |Δ ln L| = 9.95e-13`).
