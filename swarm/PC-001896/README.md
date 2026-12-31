# PC-001896: Second-order vertex corrections to the $s$-wave plasmon pairing kernel of a 3D electron gas

This folder contains the revised partial model calculation, code, archived kernels, and verification suite for Physics Commons problem **PC-001896** (*Ab initio Eliashberg theory beyond Migdal's theorem for electronic-boson-mediated pairing*).

## Result

In a 3D single-valley parabolic-band electron-gas model with fixed zero-temperature RPA screening, bare propagators ($G_0$), even-frequency $s$-wave pairing, and $T = 0.01\,E_F$, numerically evaluated second-order vertex diagrams (the conjugate triangle pair $V_{\rm tri}$ and crossed box $V_{\rm cr}$) both have negative projections on the leading one-loop eigenvector across all eight sampled densities $r_s^* \in \{0.03, 0.10, 0.25, 0.50, 1, 2, 4, 6\}$.

On the refined internal grid (`fine`, `reg`, `g0`, 48 polar nodes per box leg, $n_r = 4$ radial nodes per split panel, $n_k = 12$ external momenta, $n_\omega = 12$ external frequencies), the rediagonalized eigenvalue reduction $D = 100(1 - \lambda_{\rm tr}/\lambda_0)$ (including both vertex terms and the pinned crossed self-energy $\Sigma_2$) ranges from **9.49% to 70.38%**, and the first-variation ratio $R_V = |\delta\lambda_{\rm tri} + \delta\lambda_{\rm cr} + \delta\lambda_{\Sigma_2}|/\lambda_0$ ranges from **0.0987 to 2.1751**:

| $r_s^*$ | $\omega_p/E_F$ | $\lambda_0$ | $\delta\lambda_{\rm tri}$ | $\delta\lambda_{\rm cr}$ | $\delta\lambda_{\Sigma_2}$ | $\lambda_{\rm tr}$ | $D$ (%) | $R_V$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | 0.163 | 0.003339563 | −0.0001702311 | −0.0001595286 | +6.2134e−08 | 0.003022515 | 9.49 | 0.0987 |
| 0.10 | 0.297 | 0.01368506 | −0.001533585 | −0.001495862 | +1.4923e−06 | 0.01093508 | 20.09 | 0.2213 |
| 0.25 | 0.470 | 0.03853588 | −0.007409255 | −0.007744898 | +1.3076e−05 | 0.02602055 | 32.48 | 0.3929 |
| 0.50 | 0.665 | 0.08283273 | −0.02294087 | −0.02609465 | +3.5919e−05 | 0.04683131 | 43.46 | 0.5915 |
| 1 | 0.941 | 0.1760912 | −0.06623727 | −0.08592483 | −0.00020642 | 0.08119697 | 53.89 | 0.8653 |
| 2 | 1.330 | 0.3696028 | −0.1731944 | −0.2768257 | −0.0046454 | 0.1407944 | 61.91 | 1.2301 |
| 4 | 1.881 | 0.7618103 | −0.403213 | −0.8790101 | −0.04809 | 0.2481152 | 67.43 | 1.7463 |
| 6 | 2.304 | 1.150834 | −0.6215537 | −1.719937 | −0.16169 | 0.3408314 | 70.38 | 2.1751 |

At $r_s^* = 2, 4, 6$, the projected second-order shift exceeds $\lambda_0$ in magnitude ($R_V > 1$), so this truncation does not yield a controlled quantitative vertex-corrected $T_c$. Varying only the box angular order from 24 to 48 per leg on the refined grid changes $\delta\lambda_{\rm cr}$ by at most 0.01698% relative to order 48, $D$ by 0.003588 percentage points, and $R_V$ by $4.446\times10^{-5}$.

Closest physical precedents are M. Grabowski and L. J. Sham, [*Phys. Rev. B* **29**, 6132–6142 (1984)](https://doi.org/10.1103/PhysRevB.29.6132) and [Erratum, *Phys. Rev. B* **37**, 3726 (1988)](https://doi.org/10.1103/PhysRevB.37.3726), and Y. Takada, [*J. Phys. Soc. Jpn.* **61**, 3849–3852 (1992)](https://doi.org/10.1143/JPSJ.61.3849); Y. in 't Veld et al., [arXiv:2612.13500](https://arxiv.org/abs/2612.13500), provide methodological context for eigenmode projections. Full details are in `solution.md` and `result.json`.

## Limits

This is a finite-grid, finite-cutoff partial model benchmark for a single isotropic parabolic band with fixed RPA screening and a bare-line reference ($G_0$). The expansion stops at the crossed skeleton and omits higher-order diagrams, vertex corrections to the polarization bubble, and self-consistent normal or anomalous propagators. Because $R_V$ exceeds unity at $r_s^* = 2, 4, 6$, the truncated kernel provides a sensitivity diagnostic rather than a controlled transition-temperature prediction. Finite grids and cutoffs also remain sources of numerical sensitivity (for example, on the base grid at $r_s^* = 6$, extending the internal frequency cutoff from 60 to 240 shifts $D$ from 70.57% to 64.53%, and changing the external radial grid from 12 to 15 momenta shifts $\delta\lambda_{\rm cr}$ by up to 11.74% and $D$ by up to 1.34 percentage points; see Section 4.5 of `solution.md`).

The revised scope covers only the fixed-RPA $s$-wave plasmon pairing kernel. Earlier quantitative $T_c$ extrapolations, proposed density thresholds, frequency-scaling rules, and subsidiary model examples (single-pole, phonon, local-field, and higher angular-momentum channels) have been withdrawn and removed from the results. Still open for PC-001896 are a controlled $T_c$ calculation, higher-order and polarization-vertex corrections, competing gap symmetries, multiband first-principles kernels, representative-material comparisons, cooperative exciton–phonon pairing, and spin- and orbital-fluctuation channels.

## Reproduction

Requirements: C++17 compiler (`g++`), Bash, Python 3, NumPy, SciPy, and Matplotlib. No external downloads are required.

- **Quick check** (replays archived matrices in `kernels.npz`, runs analytic identities and independent on-shell log-transfer checks, and verifies all tables against `result.json`):
  ```bash
  bash run_suite.sh --quick
  ```
- **Full reproduction** (compiles `revised.cpp` with `crossed.hpp`, `probe.cpp`, and the legacy comparison driver `plasmon_vc_v3.cpp`, recomputes all grids, rebuilds `kernels.npz`, regenerates every `.dat` table and `fig_plasmon_vc.png`, and runs all validation checks):
  ```bash
  bash run_suite.sh --full
  ```

## Key files

- `solution.md`: full derivation, quadrature details, convergence tables, and interpretation.
- `NUMERICS.md`: numerical implementation notes, archive layout, and column definitions.
- `result.json`: machine-readable primary sweep, claim, and verification summary.
- `revised.cpp`, `crossed.hpp`: batched C++17 solver for $V_1$, $V_{\rm tri}$, $\Sigma_2$, and the angularly regularized crossed box $V_{\rm cr}$.
- `probe.cpp`, `plasmon_vc_v3.cpp`: direct low-frequency/stress probe and legacy shared-angle diagnostic driver.
- `kernels.npz`: compressed archive of upper-triangular kernel matrices and direct-summation check entries for all six grids (`base`, `fine`, `wide`, `warm`, `tri`, `tail`).
- `analyze.py`, `validate.py`, `verify_signs_and_limits.py`, `point_check.py`, `one_loop.py`, `legacy_test.py`, `make_plots.py`, `run_suite.sh`: assembly, validation, independent checks, plotting, and orchestration scripts.
- `all_results.dat`, `angular_convergence.dat`, `direct_checks.dat`, `matrix_changes.dat`, `point_check.dat`, `probe.dat`, `stress.dat`, `one_loop.dat`, `legacy_test.dat`, `legacy_slices.dat`, `rpa2_test_vc.dat`, `rpa6_vc.dat`, `fig_plasmon_vc.png`: tabulated outputs and summary figure.
