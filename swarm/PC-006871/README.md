# PC-006871: Phase Stiffness and Superconducting Coherence in the Ultradilute SrTiO₃ Pair Fluid

**Verdict:** `partial`

This folder contains the revised solution, verification code, and numerical datasets for **PC-006871** in the vertex-free self-consistent $GV$ ($n \to 0$ $\mathrm{scGW}$) approximation to the exact three-mode polar $\mathrm{SrTiO}_3$ model ($m^* = 2.1\,m_e$, $\epsilon_\infty = 6.16$, $\omega_{\mathrm{TO}} = [1.24, 22.39, 73.24]\ \mathrm{meV}$, $\omega_{\mathrm{LO}} = [21.80, 55.72, 102.14]\ \mathrm{meV}$, $\epsilon_0 = 22932.92$, omitting carrier RPA screening $\Pi$). See [solution.md](solution.md) for the full derivation, limiting-case and Ward-identity checks, convergence tables, and discussion, and [result.json](result.json) for the structured summary.

## Summary of Main Results

### Benchmark Density $n = 10^{16}\ \mathrm{cm}^{-3}$

- **Reference scales:** $T_F = 0.9353\ \mathrm{K}$, $Z_{k_F}^{GV} = 1.9305$, $T_F^* \equiv E_F/Z_{k_F} = 0.4845\ \mathrm{K}$ (vs `arXiv:2607.18757` $\mathrm{scGW}$: $Z_{k_F} = 1.8862$, $T_F^* = 0.4959\ \mathrm{K}$, $T_{\mathrm{pair}} = 0.7908\ \mathrm{K}$), inter-pair spacing $d_B = (n/2)^{-1/3} = 58.48\ \mathrm{nm}$, diamagnetic scale $\rho_{\mathrm{dia}} = n/(4m^*) = 1.0527\times 10^{-3}\ \mathrm{K/nm}$ (with $f = \frac{1}{2}\rho_s (\nabla\theta)^2$).
- **Pairing onset and gap:** Continuous (second-order) onset at $T_{\mathrm{pair}}^{GV} = 0.7870\ \mathrm{K}$ ($1.624\,T_F^*$, within $0.48\%$ of `arXiv:2607.18757` $\mathrm{scGW}$), reaching $\Delta_0(0.15\ \mathrm{K}) = 1.279\ \mathrm{K}$ (frozen-$\Sigma_N$) / $1.304\ \mathrm{K}$ (full self-consistent Nambu–Gor'kov) and compact internal pair size $\xi_{\mathrm{pair}} \approx 13.3\text{–}13.7\ \mathrm{nm} \ll d_B$.
- **Direct low-temperature conserving phase stiffness:** Using a pole-subtracted direct-Lorentzian Matsubara engine free of low-$T$ sparse-IR ringing, direct evaluation at $T = 0.15\ \mathrm{K}$ (where bare BCS Yosida depletion is $<0.03\%$) gives
  $$\frac{\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K})}{\rho_{\mathrm{dia}}} = 0.809\text{–}0.810 \qquad (\rho_s^{\mathrm{MF}} = 8.52\times 10^{-4}\ \mathrm{K/nm})$$
  (`0.8093` at $n_{\mathrm{ex}} = 75$, `0.8097` at $n_{\mathrm{ex}} = 110$; frozen and full Nambu–Gor'kov agree to $<0.01\%$; anomalous $\tau_1$ vertex $<0.06\%$). Via $\rho_s = n/(2m_B)$, this corresponds to $m_B/(2m^*) = \rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}} = 1.235\text{–}1.236$.
- **Converged low-temperature bipolaron mass:** Momentum dependence of the polaronic self-energy ($Z_k = 1.565\text{–}1.589$) yields single-polaron mass $m_p^*/m^* = Z_\omega/Z_k = 1.232\text{–}1.233$ as $T \to 0$. On a fixed radial momentum grid (eliminating the moving-grid discretization shift in $E_{\mathrm{pol}}$) and cooled into the low-temperature regime where thermal Pauli blocking vanishes, the vacuum two-body bipolaron mass converges to:
  - $m_B/(2m^*) = 1.224$ (fixed-$\Sigma_{\mathrm{rel}}$) / $1.225$ (full finite difference) at $T = 0.16\ \mathrm{K}$ ($\le 0.13\%$ variation across $n_k = 240\text{–}640$; direct 2D finite-$Q$ agrees to 4 digits as $Q \to 0$),
  - $m_B/(2m^*) = 1.233\text{–}1.240$ for $T \le 0.10\ \mathrm{K}$ down to exact $T = 0$ ($E_b = 1.295\text{–}1.296\ \mathrm{K}$, $\xi_{\mathrm{pair}} = 17.13\ \mathrm{nm}$).
  All three microscopic mass scales ($m_p^*/m^* = 1.232$, vacuum $m_B/(2m^*) = 1.224\text{–}1.240$, and $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K}) = 1.235\text{–}1.236$) agree to within $\sim 1\%$.
- **3D phase-coherence temperature estimates (estimates, not rigorous bounds):** Thermal quasiparticle depletion is $<0.2\%$ for $T \le 0.20\ \mathrm{K}$; thermal phase fluctuations dominate:
  - **3D XY lattice estimate ($a = d_B = 58.48\ \mathrm{nm}$):** $T_\theta^{\mathrm{XY}}(d_B) = 2.2018\,\rho_s^{\mathrm{MF}} d_B = \mathbf{0.110\ \mathrm{K}}$ ($0.227\,T_F^*$, $0.117\,T_F$).
  - **Dilute ideal 3D bipolaron BEC estimate ($m_B/(2m^*) = 1.224\text{–}1.240$):** $T_{\mathrm{BEC}}(m_B) = \mathbf{0.165\text{–}0.167\ \mathrm{K}}$ ($0.340\text{–}0.344\,T_F^*$, $0.176\text{–}0.178\,T_F$; bare $2m^*$ gives $0.2039\ \mathrm{K}$).
  - **Combined estimate at $n = 10^{16}\ \mathrm{cm}^{-3}$:** **$T_c \approx 0.11\text{–}0.17\ \mathrm{K}$** (**$T_c/T_F^* \approx 0.22\text{–}0.35$**, **$T_c/T_F \approx 0.12\text{–}0.18$**, **$T_c/T_F^{\mathrm{qp}} \approx 0.14\text{–}0.22$**), suppressing 3D coherence by **$4.7\times\text{–}7.2\times$** below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$.
  - **Exclusion of the pair-size XY cutoff ($a = \sqrt{\pi}\xi_{\mathrm{pair}}$):** In the compact-pair regime ($\sqrt{\pi}\xi_{\mathrm{pair}} < d_B$, all $n \lesssim 3\times 10^{16}\ \mathrm{cm}^{-3}$), the internal pair radius $\xi_{\mathrm{pair}}$ decouples from the condensate phase-coherence/healing length $\xi_{\mathrm{phase}} \gtrsim d_B$. Applying $a = \sqrt{\pi}\xi_{\mathrm{pair}} \approx 23.6\ \mathrm{nm}$ ($\sim 0.044\ \mathrm{K}$) assigns $(d_B/a)^3 \approx 15$ independent phase variables per pair, vanishes unphysically as $\xi_{\mathrm{pair}} \to 0$, and gives $n^1$ rather than $n^{2/3}$ scaling. The physical XY cutoff is $a = \max(d_B, \sqrt{\pi}\xi_{\mathrm{pair}})$, so the naive pair-size value is excluded from our $T_c$ estimate range (while `Txy_xi_K` is retained in CSV files only as a diagnostic column that becomes the active cutoff in the overlapping-pair BCS regime at $n \sim 10^{18}\ \mathrm{cm}^{-3}$).

### Ultradilute Density Range ($n = 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$)

Directly computed low-$T$ conserving stiffness remains nearly density-independent ($\rho_s^{\mathrm{MF}}/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.81$), yielding $T_c(n) \propto n^{2/3}$ and a flat plateau **$T_c(n)/T_F^*(n) \approx 0.22\text{–}0.35$** while $T_{\mathrm{pair}}(n)/T_c(n)$ widens rapidly toward lower density:

| $n$ ($\mathrm{cm}^{-3}$) | $T_F^*$ (K) | $T_{\mathrm{pair}}^{GV}$ (K) | Low-$T$ $\rho_s^{\mathrm{MF}}/\rho_{\mathrm{dia}}$ | $T_\theta^{\mathrm{XY}}(d_B)$ (K) | $T_{\mathrm{BEC}}(m_B)$ (K) | $T_c$ estimate (K) | $T_c/T_F^*$ | $T_{\mathrm{pair}}/T_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{15}$ | 0.1044 | 0.3789 | 0.785 (0.15 K) | 0.0229 | 0.0356 | 0.023–0.036 | 0.22–0.34 | 11–16× |
| $3\times 10^{15}$ | 0.2171 | 0.5281 | 0.803 (0.15 K) | 0.0488 | 0.0742 | 0.049–0.075 | 0.22–0.34 | 7–11× |
| $10^{16}$ | 0.4845 | 0.7870 | 0.809 (0.15 K) | 0.1097 | 0.1655 | 0.11–0.17 | 0.23–0.34 | 4.7–7.2× |
| $3\times 10^{16}$ | 1.0078 | 1.1605 | 0.809 (0.25 K) | 0.2282 | 0.3443 | 0.23–0.35 | 0.23–0.34 | 3.3–5.1× |

## Remaining Open Problems and Scope

This submission is a partial result in the vertex-free $GV$ approximation without carrier screening. What remains open:
1. A non-perturbative finite-momentum pair-fluctuation calculation of $T_c(n)$ for the retarded Coulomb–phonon pair fluid including charged-boson plasma screening ($r_{s,B} \approx 0.62\text{–}1.33$, $\omega_{p,B}/T_{\mathrm{BEC}} \approx 1.07\text{–}1.57$ for $n = 10^{15}\text{–}10^{16}\ \mathrm{cm}^{-3}$).
2. Crossed-phonon vertex corrections beyond $GV$/$\mathrm{scGW}$ (relevant at total $\sum_j \alpha_j = 3.02$).
3. Finite-gap Nambu–$\mathrm{scGW}$ calculations with self-consistent electronic RPA screening $\Pi(q,i\nu)$ (small at $10^{16}\ \mathrm{cm}^{-3}$, important for $n \ge 10^{17}\ \mathrm{cm}^{-3}$).

## File Inventory

- **Documentation & Summary:**
  - `solution.md` — Complete technical report (model, solvers, Ward-identity/limiting checks, convergence tables, results, scope).
  - `result.json` — Machine-readable summary of claim, verification, weakest step, and open parts.
  - `README.md` — This overview and reproduction guide.
- **Core Solvers & Runner Scripts:**
  - `solver_core.py` — Three-mode polar interaction, radial Coulomb kernels ($M_0, M_1$), sparse-IR basis helpers, and pole-subtracted direct-Lorentzian Matsubara engine.
  - `nambu_stiffness.py` — Self-consistent Nambu–Gor'kov $GV$ solver and Ward-identity-consistent $\ell=1$ Bethe–Salpeter phase-stiffness calculator (sparse-IR and direct-Lorentzian).
  - `bipolaron_pair.py` — Fixed-grid vacuum two-body bipolaron solver ($E_b, \xi_{\mathrm{pair}}, m_B$, including $\ell=1$ odd-frequency mixing and direct 2D finite-$Q$ verification).
  - `run_suite_1.py` — Static BCS / Yukawa-Fock limiting checks, normal-state Ward checks, and sparse-IR temperature/density scans ($T \ge 0.35\ \mathrm{K}$).
  - `run_finish.py` — Sparse-IR density completion ($3\times 10^{15}, 10^{17}, 10^{18}\ \mathrm{cm}^{-3}$) and $T = 0.70\ \mathrm{K}$ convergence tables (`nk`, `lam`, `tol`).
  - `run_suite_2.py` — Helper routines for fixed-grid sparse-IR bipolaron cross-checks and convergence scans.
  - `run_revision.py` — Fixed-grid pole-subtracted direct-Lorentzian vacuum bipolaron scan ($T = 0.50\ \mathrm{K} \to 0$), convergence tables (`nk`, `n_ex`, `h_K`, 2D `n_theta`/`Q`), bare-$G_0$ thermal Pauli-blocking diagnostic, and low-$T$ conserving phase stiffness ($T = 0.70 \to 0.15\ \mathrm{K}$ across $n = 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$).
- **Datasets:**
  - `n1e16_T_scan.csv`, `lowT_stiffness.csv`, `density_summary.csv`, `extra_density_rows.csv` — Temperature and density scans of Nambu–Gor'kov gap, pair size, and conserving phase stiffness.
  - `bipolaron_runs.csv`, `bipolaron_nk_conv.csv`, `bipolaron_2d_conv.csv` — Fixed-grid vacuum bipolaron $T$-scan ($0.50 \to 0.00\ \mathrm{K}$) and convergence tables.
  - `conv_nk.csv`, `conv_lam.csv`, `conv_tol.csv` — Sparse-IR stiffness convergence tables at $n = 10^{16}\ \mathrm{cm}^{-3}, T = 0.70\ \mathrm{K}$.
  - `checks_and_ref.json`, `finish_suite.json`, `revision_suite.json`, `revision_checks.json` — Complete structured outputs from validation, production, and low-$T$ convergence/Ward/$\tau_1$ check runs.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `sparse-ir` (note: the pole-subtracted direct-Lorentzian solvers in `run_revision.py` run with `numpy` and `scipy` alone, and automatically enable IR cross-checks when `sparse-ir` is installed). All scripts run on 1 CPU core (`< 1 GB` RAM) from inside this directory:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u run_suite_1.py
python3 -u run_finish.py
python3 -u run_revision.py
python3 -u run_revision.py --part checks
```
