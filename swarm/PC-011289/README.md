# PC-011289 — Two-Fluid & Finite-Ion-Gyroradius Effects on the Flux-Pumping / Sawtooth Boundary in ASDEX Upgrade (#36663)

**Verdict:** `partial` (reduced linear matched-asymptotic and 2D single-helicity cylindrical two-fluid MHD estimates; full 3D toroidal nonlinear two-fluid simulations at AUG `#36663` parameters remain open).

## Current Revised Summary

1. **Linear matched-asymptotic $m/n = 1/1$ model (`linear_twofluid_11.py`, $H_L = 7.9\times 10^7$, $P_m = 1400$):**
   - Under derived unreduced circular Bussac drive ($c_{\rm bus} = 3\pi/(2\sqrt{3}) = 2.721$, $\beta_{p,\rm crit} = \sqrt{13/144} = 0.3005$, $\beta_{p1} = \beta_p$), anchored to Zhang et al. (2026) case (26) at $\beta_p = 1.12$, warm-ion diamagnetic + FLR effects raise $\beta_{p,c}$ only from **`1.12` to `1.128`** (`+0.7%`; cold-ion electron two-fluid gives `1.120`; $L_p \in [0.15, 0.40]\text{ m}$ gives `1.123–1.142`; $T_0 \in [4.5, 7.5]\text{ keV}$ gives `1.125–1.133`; Porcelli 1991 $S^{-1/7}$ scaling gives `1.128`).
   - Larger linear shifts appear only in explicitly assumed reduced-drive sensitivity cases (consistent $\beta_{p1}/\beta_p(0.5) = \kappa \in [0.30, 0.70]$ yields `1.155–1.822`; multiplicative $f_{\rm drive} \in [0.10, 0.50]$ yields `1.151–1.570`; quasi-interchange yields `1.680`).

2. **Post-transient 2D single-helicity reduced two-fluid MHD (`helicity_2d_twofluid.py`, `chi_perp_sensitivity_2d.py`):**
   - **Baseline $P_m = 10$, $\chi_\perp/\nu = 0.40$ ($H = 500\text{–}3000$, $t_{\rm end} = 2000\text{–}5000$):**
     - At $\beta_c = 0.008$, single-fluid (`SF`) settles at $q_0 = 0.914$ (`FP_marg`, $H = 500$), $0.936$ (`FP`, $H = 1500$), and $0.939$ (`FP`, $H = 3000$), while full two-fluid (`2F`) gives $0.878$ (`QS_LOW`, $H = 500$) and steady `FP` at $0.989$ ($H = 1500$) and $0.991$ ($H = 3000$).
     - At $\beta_c = 0.016\text{–}0.028$, `SF` settles steadily below $0.90$ (`QS_LOW`: $H = 500$: `0.896, 0.855`; $H = 1500$: `0.884, 0.836`; $H = 3000$: `0.887, 0.858`), while `2F` holds steady `FP` at `0.981–0.991` across all three $H$.
     - At $\beta_c = 0.003$, `2F` exhibits a **finite low-$\beta_c$ sawtooth window** ($H = 500$: `0.824 ± 0.024, Δq_0 = 0.067` vs `SF` `QS_LOW 0.898`; $H = 1500$: `0.947 ± 0.044, Δq_0 = 0.127` vs `SF` `FP 0.965`; $H = 3000$: `0.959 ± 0.071, Δq_0 = 0.182` vs `SF` `FP 0.979`). At $H = 1500$ and $3000$, `2F` already flux pumps at $\beta_c = 0$ (`0.952`, `0.962`); finer sampling at $H = 1500$ maps the sawtooth window to $\beta_c = 0.001\text{–}0.005$ ($\Delta q_0 = 0.049\text{–}0.139$).
   - **Dependence on $\chi_\perp/\nu$ at $P_m = 10$ (`chi_perp_sensitivity_2d.py`):**
     - The baseline $P_m = 10$ sawtooth split (`SF` steady at $\beta_c = 0.016\text{–}0.028$; `2F` sustained `ST` window at $\beta_c = 0.003$) is **restricted to $\chi_\perp/\nu \ge 0.20$ at $H = 1500$** ($\ge 0.40$ at $H = 3000$; absolute $\chi_\perp \gtrsim 4.2\times 10^{-4}$).
     - At lower diffusivity ($\chi_\perp \lesssim 2.1\times 10^{-4}$, i.e. $\chi_\perp/\nu = 0.10$ at $H = 1500$ and $\chi_\perp/\nu = 0.10\text{–}0.20$ at $H = 3000$), both features invert: `SF` develops small-amplitude sustained sawteeth at $\beta_c = 0.016$ ($H = 1500, \chi_\perp/\nu = 0.10$: $\Delta q_0 = 0.049$ to $t = 4800$, $0.052$ at $N_r = 40, M = 7, dt = 0.025$; $H = 3000, \chi_\perp/\nu = 0.20$: $\Delta q_0 = 0.049$ to $t = 6000$), while warm-ion `2F` sawteeth at $\beta_c = 0.003$ damp out ($H = 1500$: `FP_marg 0.929` by $t = 4800$; $H = 3000$: `FP 0.964` by $t = 6000$).
     - Across all tested $\chi_\perp/\nu \in [0.10, 2.00]$ and $H = 500\text{–}3000$ at $P_m = 10$, `2F` at $\beta_c = 0.016$ consistently settles in steady `FP` (`0.932–1.019`), stabilizing `SF` sawteeth at low $\chi_\perp$ and elevating steady $q_0$ at higher $\chi_\perp$.
   - **Prandtl-number scaling (`P_m = 1, 100, 1400`, $H = 1500, \beta_c = 0.016$):**
     - `P_m = 1` ($\chi_\perp/\nu = 0.40$): `2F` stabilizes `SF` sawteeth (`0.874 ± 0.039, Δq_0 = 0.108`) to steady `FP` (`0.959`).
     - `P_m = 100` ($\chi_\perp/\nu = 0.40, t_{\rm end} = 6000$): `2F` steady `FP` (`0.984`) vs `SF` `QS_LOW` (`0.794`).
     - `P_m = 1400` ($t_{\rm end} = 12000$): $\chi_\perp/\nu = 0.40$ ($\chi_\perp = 560\eta$) decays to `QS_LOW` (`2F 0.812` vs `SF 0.765`), whereas $\chi_\perp/\nu = 0.02$ ($\chi_\perp = 28\eta$) saturates in steady `2F` `FP` (`0.978` vs `SF 0.817`).

## Superseded Earlier Statements

The following preliminary numbers from earlier revisions are **superseded and withdrawn**:
- Linear `beta_{p,c} = 1.63` (from the inconsistent `c_eff = 0.246` prefactor); superseded by the derived circular Bussac baseline `1.128` (`+0.7%`).
- Transient ($t_{\rm end} = 260$) 2D `P_m = 10` comparison `0.972 vs 0.886` and `P_m = 1400` matched-diffusivity (`chi_perp/nu = 0.40`) transient `q_0 = 0.983 ± 0.049`; superseded by the post-transient saturated values above (`0.812` at $P_m = 1400, \chi_\perp/\nu = 0.40$).
- The earlier phrasing describing `P_m = 10` `SF` at $\beta_c = 0.008$ as below `0.90`, `beta_c = 0.003` as an upward shift of flux-pumping onset, or the `chi_perp/nu = 0.40` regime split as holding independent of $\chi_\perp/\nu$.

## Files & Reproduction

- `solution.md`: full technical write-up, tables, verification, and limitations.
- `result.json`: machine-readable revised claim and verification summary.
- `linear_twofluid_11.py`: linear matched-asymptotic $m/n = 1/1$ solver.
- `helicity_2d_twofluid.py`: 2D reduced two-fluid MHD solver and baseline $\chi_\perp/\nu = 0.40$ + $P_m$ scan.
- `chi_perp_sensitivity_2d.py`: $\chi_\perp/\nu$ sensitivity, fine $\beta_c$ window, multi-$H$ collapse, and convergence checks at $P_m = 10$.
- `mechanism_checks_2d.py`: $\chi_\perp/\nu = 0.10$ 5-model ablation, $\chi_\parallel$ invariance control, cross-$P_m$ checks (`P_m = 1, 100`), and Numba/NumPy verification.
- `make_figures.py`: regenerates `figures/fig1_*.png` through `figures/fig5_*.png`.
- `results/`: all CSV, JSON, and NPZ data files reproducing every reported number.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u linear_twofluid_11.py && python3 -u helicity_2d_twofluid.py && python3 -u chi_perp_sensitivity_2d.py && python3 -u mechanism_checks_2d.py && python3 -u make_figures.py
```
