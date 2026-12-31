# PC-002433: Forcing Universality of Intermittent Scaling in 2D Surface Quasigeostrophic Turbulence

**Verdict:** `partial` (see [`solution.md`](solution.md) and [`result.json`](result.json) for full derivations, tables, and caveats).

## Summary of Main Results

### 1. Exact Analytical Identities
For forced–dissipative 2D SQG on $\mathbb{T}^2 = [0, 2\pi)^2$, $\partial_t \theta + \mathbf{u}\cdot\nabla\theta = -\nu_m(-\Delta)^m\theta - \alpha\mathcal{L}_\alpha\theta + F$ with $\psi = (-\Delta)^{-1/2}\theta$ and $\mathbf{u} = \sigma \nabla^\perp \psi$:
- **Sign-convention conjugacy:** $\sigma = +1$ and $\sigma = -1$ are exact mirror conjugates; both preserve the direct-cascade Yaglom law $S_3^\parallel(\ell) = -2\varepsilon_\nu\ell$.
- **Exact isotropic KHM balance & damping-type scaling:** $S_3^\parallel(\ell) = -2\varepsilon_\nu\ell\,[1 - \mathfrak{C}_F(\ell) + \mathfrak{C}_\alpha^+(\ell) - \mathfrak{C}_\nu(\ell)]$. For band-limited or hypodiffusive ($\gamma=1$) damping, $\mathfrak{C}_\alpha^+(\ell) \propto \ell^2$; for uniform Ekman drag ($\gamma=0$), $\mathfrak{C}_\alpha^+(\ell) \propto (\alpha/\varepsilon_\nu)\ell^{\zeta_2^\theta}$, lifting $S_3^\parallel/(-2\varepsilon_\nu\ell)$ strictly above $1$ and biasing apparent $\zeta_3^\parallel > 1$ (confirmed in `W512_m4_ek008_long`: `CA_slope = 1.06`, `Yag = 1.23`, `Kerr = 0.031`, $\zeta_3^\parallel = 1.17 \pm 0.06$).
- **Finite-$\alpha$, finite-$\nu$ Hamiltonian cubic law:** $S_H(\ell) = -\gamma_\nu\ell + [(\chi - \alpha\chi_\alpha)/8]\ell^3 + O(\ell^5)$ for band/hypo damping, extending Liu, Lu, & Wang (2026) Theorem 2.9(i) (whose bare $\chi/8$ errs by $-42.1\%$ to $-54.5\%$ on moderate-$\alpha$ runs where the corrected coefficient matches within $-4.0\%$ to $+13.4\%$, while Ekman $\chi_\alpha$ UV-diverges as $k_\nu^{1/3}$).
- **Higher-order Casimir balances ($m=1$, $q \ge 2$):** Odd mixed moments $S_{2q+1}^\parallel$ are not closed by constant flux; they couple to the dissipation–increment correlator $\langle(\delta\theta)^{2q-2}\varepsilon(\mathbf{x})\rangle$, implying a negative anomaly $\delta_2 = (\zeta_5^\parallel - 1) - \zeta_2^\theta$ (K62 log-normal predicts $\delta_2 = -(4/3)\mu_{62} = -0.213$ for $\mu_{62} = 0.16$; DNS confirms $\delta_2 \in [-0.78, -0.28]$ on band/hypo runs).

### 2. Multi-Protocol & Leakage-Sweep DNS ($m=4$, $N = 256^2 \to 512^2 \to 1024^2$)
All cross-protocol and leakage comparisons are evaluated under one symmetric total-uncertainty criterion (`analyze_revision.py`):
$$\sigma_{\mathrm{tot}}(\bar{X}_A) = \sqrt{\frac{\overline{\sigma_{\mathrm{stat},A}^2} + \tau_{\mathrm{run}}^2}{n_A} + \overline{\sigma_{\mathrm{win},A}}^2}, \qquad Z_{\mathrm{tot}} = \frac{|\bar{X}_A - \bar{X}_B|}{\sqrt{\sigma_{\mathrm{tot}}(\bar{X}_A)^2 + \sigma_{\mathrm{tot}}(\bar{X}_B)^2}},$$
combining moving-block bootstrap SE ($\sigma_{\mathrm{stat}}$), inertial-range fit-window spread ($\sigma_{\mathrm{win}}$), and non-circular DerSimonian–Laird identical-parameter run-to-run scatter $\tau_{\mathrm{run}} = (0.0134, 0.0648, 0, 0)$ for $(C_4^{u_\parallel}, C_6^{u_\parallel}, C_4^\theta, C_6^\theta)$ estimated from the 4 identical-parameter $N=256^2$ broadband realizations and inherited at $N=512^2$ and $1024^2$ (consistent if $Z_{\mathrm{tot}} \le 2.0$; differs only if $Z_{\mathrm{tot}} \ge 3.0$ with preserved sign across all fit windows including near-forcing and $N=512^2$ confirmation; inconclusive otherwise).

- **Stationary closed-budget ($|\mathrm{budg}| \le 0.12$) $N=512^2$ broadband leakage sweep ($\phi_\nu \in [0.204, 0.529]$, $2.6\times$, 4 runs including equilibrated `W512_m4_b040_long` with `budg = -0.003`):**
  - Separate observed ESS ranges: $C_4^{u_\parallel} \in [1.750, 1.815]$ (span $0.065$), $C_6^{u_\parallel} \in [2.350, 2.566]$ (span $0.216$), $C_4^\theta \in [1.610, 1.668]$ (span $0.058$), and $C_6^\theta \in [2.017, 2.186]$ (span $0.169$).
  - Across all 6 pairwise comparisons: **consistent** in $C_4^{u_\parallel}$ ($Z_{\mathrm{tot}} \le 1.14$), $C_6^{u_\parallel}$ ($Z_{\mathrm{tot}} \le 1.84$), and $C_4^\theta$ ($Z_{\mathrm{tot}} \le 1.79$), and **inconclusive in scalar $C_6^\theta$** (`W512_m4_b003` vs `W512_m4_b01` gives $Z_{\mathrm{tot}} = 2.23$; the other 5 pairs have $Z_{\mathrm{tot}} \le 1.22$, non-monotonic in $\phi_\nu$). Overall $N=512^2$ $C_4$–$C_6$ leakage-sweep verdict: **inconclusive** (no pair reaches the `'differs'` threshold).
  - The equilibrated long Ekman run `W512_m4_ek008_long` ($\phi_\nu = 0.208$, flat energy $E: 4.10 \to 4.20$, $\mathrm{budg} = -0.161 = -1.56\sigma_M$) lies strictly inside all four closed-budget ranges ($C_4^{u_\parallel} = 1.774$, $C_6^{u_\parallel} = 2.411$, $C_4^\theta = 1.648$, $C_6^\theta = 2.126$) and is **consistent** with `W512` across all four observables ($Z_{\mathrm{tot}} \le 0.98$).
- **Broadband (`W`) vs narrow-shell (`N`) Gaussian white forcing:**
  - At $N = 256^2$: **consistent** across $C_4$ and $C_6$ ($Z_{\mathrm{tot}} \le 0.29$; `W256` damping comparisons also consistent, $Z_{\mathrm{tot}} \le 1.10$).
  - At $N = 512^2$: **consistent** in $C_4^{u_\parallel}$ ($Z_{\mathrm{tot}} \le 0.66$), $C_6^{u_\parallel}$ ($Z_{\mathrm{tot}} \le 0.83$), and $C_4^\theta$ ($Z_{\mathrm{tot}} \le 1.73$), and consistent vs matched-damping `W512_m4_b01` in $C_6^\theta$ ($Z_{\mathrm{tot}} = 1.54$), but **inconclusive in scalar $C_6^\theta$** against the 4-run stationary broadband ensemble `W512_stat_ens` ($Z_{\mathrm{tot}} = 2.47$). Overall $N=512^2$ $C_4$–$C_6$ verdict: **inconclusive** (no pair reaches `'differs'`).
  - `W1024_m4_b01` is **consistent** with `W512` across all four observables ($Z_{\mathrm{tot}} \le 1.73$).
- **Constant-power shell feedback (`C256_m4_b01`):** **Differs** via non-stationary coherent-vortex condensation runaway (scalar flatness $2.94 \to 32.5$, $\Pi/\varepsilon = 0.53$, `Kerr = 0.434`, $C_4^{u_\parallel} = 1.939$ [$Z_{\mathrm{tot}} = 3.80$], $C_4^\theta = 1.807$ [$Z_{\mathrm{tot}} = 3.67$], same sign across all windows).
- **Steady anisotropic Kolmogorov (`K512_m4_b01`) and mirror-breaking non-Gaussian OU (`NG256_m4_b01`):** Both are reported as **inconclusive** for inertial-range protocol dependence. For `K512`, isotropy is restored deep in the inertial range ($C_4^\theta$ drops from $1.998$ near forcing to $1.664$ deep), velocity $C_4^{u_\parallel} = 1.725$ gives $Z_{\mathrm{tot}} = 1.53$ vs `W512_m4_b01` ($0.89$ vs `W512_stat_ens`) and reverses sign in the near-forcing window ($1.805$ vs $1.765$), and $C_6^{u_\parallel} = 2.152$ gives $Z_{\mathrm{tot}} = 2.79$ vs `W512_m4_b01` ($1.95$ vs `W512_stat_ens`). For `NG256`, the elevated scalar ESS over $[0.08, 0.22]$ ($C_4^\theta = 1.815$, $C_6^\theta = 2.506$) rests on a single $N=256^2$ run untested in the deep inertial range at $N=512^2$.

## Files & Reproduction

- `solution.md` — Complete analytical derivations, tables, and discussion.
- `result.json` — Machine-readable summary of claim, verification, and open questions.
- `sqg_solver.py`, `sqg_analysis.py`, `run_sqg.py` — FFTW3 pseudo-spectral SQG solver, exact full-360° FFT/SF/RSS diagnostics, and CLI runner.
- `analyze_suite.py`, `build_final_report_data.py`, `postprocess_final.py`, `analyze_revision.py` — Analysis and figure-generation scripts.
- `original_results.json`, `revision_data/`, `final_results.json` — Archived baseline dataset, raw revision run archives (including supplementary $N=512^2$ identical-parameter repeats `W512_m4_b01_r2/r3`), and complete merged results with Q-profile CIs and sensitivity checks.
- `figures/fig1_spectra_khm.png` … `figures/fig3_damping_hamiltonian_casimir.png` (original 16-run baseline suite) and `figures/fig4_stationarity_and_unified_errors.png`, `figures/fig5_unified_zscores_512.png` (equilibrated `_long` runs, non-circular unified `C_4`/`C_6` error bars, and `N=512^2`–`1024^2` `Z_{\mathrm{tot}}` verdicts).

```bash
# Run solver unit tests (~1 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 sqg_solver.py

# Reproduce final_results.json, unified comparison tables, sensitivity checks, fig4, and fig5 (~15 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_revision.py
```
