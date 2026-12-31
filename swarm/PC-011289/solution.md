# PC-011289 — Pressure and Dissipation Boundary Between Magnetic Flux Pumping and Sawteeth in ASDEX Upgrade

**Recommended verdict:** `partial` (addresses how two-fluid and finite-ion-gyroradius effects shift the flux-pumping/sawtooth transition relative to the single-fluid baseline of Zhang et al. 2026 [`ae7613`] for ASDEX Upgrade discharge `#36663` via **two complementary reduced models**: (1) a matched-asymptotic linear two-fluid + FLR $m/n=1/1$ dispersion solver at AUG `#36663` parameters `H_L = 7.9e7, P_m = 1400`, and (2) an energy-conserving 2D single-helicity cylindrical reduced two-fluid MHD solver with warm ions, exact gyro-viscous cancellation, and implicit Backward-Euler diffusion integrated to post-transient saturation across `H = 500–3000`, `P_m = 1–1400`, and $\chi_\perp/\nu = 0.02\text{–}2.00$; **no** 3D toroidal nonlinear two-fluid JOREK/XTOR-2F simulation at `H = 7.9e7` is performed).

---

## 1. Exact Claim & Literature Boundary

**Question (`PC-011289`):** What range of plasma pressure and effective viscous/resistive dissipation separates persistent flux pumping from recurrent sawteeth in ASDEX Upgrade (`#36663`), and how does the predicted transition shift when extended MHD includes separate ion/electron responses and finite ion gyroradius effects?

**Prior literature boundary:**
- **Zhang et al. (2026, *Nucl. Fusion* 66, 076027, `ae7613`):** 3D single-fluid two-temperature JOREK simulations at `P_m = 1400` (`L = 1.0 m`, `eta_base = 2.4e-9 Ohm*m`, `nu_base = 2.7 m^2/s`, `H_base = 7.9e7`, `S_base ~ 3e9`, `S_nu ~ 2e6`). In Fig. 9, single-fluid JOREK retains flux pumping down to `beta_N ~ 2` (`beta_p ~ 2.2` at `rho_p = 0.5`, case 25) and transitions to small sawteeth only at `beta_N ~ 1` (`beta_p ~ 1.1`, case 26)—lower than the AUG `#36663` experimental operating window where sawteeth occur near `beta_N ~ 2` (`beta_{p,c} ~ 2.0–2.2`, `H_c ~ 3e7`). Sec. 3 notes that gyro-viscosity `nu_x` is perpendicular/non-dissipative and largely cancelled by diamagnetic advection, and Sec. 5 leaves the Hall and diamagnetic dynamo open.
- **Yu, Günter & Lackner (2024, *Nucl. Fusion* 64, 086053):** 2D single-helicity reduced two-fluid MHD (`TM1`) assumes cold ions (`T_i = 0`, no `omega_*i`, no gyro-viscous cancellation) and finds higher `v_A` / `S` is required to enter the sawtooth-free regime due to electron diamagnetic drift.
- **Stefanelli et al. (2026, `arXiv:2611.37365`):** 1D ASTRA/Bussac reduced dynamo model with fixed measured pressure and no two-fluid/FLR terms.
- **Zhang et al. (2025, *Nucl. Fusion* 65, 066001, `arXiv:2503.03344`) & Hoelzl et al. (2026, *Nucl. Fusion* 66, 116006):** Restate the extended-MHD boundary shift as open.
- **Paywalled / not inspected verbatim:** Halpern, Lütjens & Luciani (2011, *Phys. Plasmas*, `10.1063/1.3646305`) was not directly accessible; only the platform problem-summary statement of two diamagnetic thresholds is noted.

### Headline Quantitative Findings

1. **Linear matched-asymptotic shift at AUG `#36663` (`H = 7.9e7, P_m = 1400`, [linear_twofluid_11.py](linear_twofluid_11.py)):**
   - Warm-ion AUG `#36663` parameters (`R_0 = 1.65 m, a = 0.50 m, r_1 = 0.20 m, B_0 = 2.5 T, n_e0 = 6.5e19 m^-3, T_e0 = T_i0 = 6.0 keV, L_p = 0.25 m, s_1 = 0.15, L = 1.0 m`): `v_A = 4.783e6 m/s`, `tau_{A,R} = 3.450e-7 s`, `S_L = 2.504e9`, `S_{nu,L} = 1.771e6`, `P_m = 1414`, `H_L = 6.66e7`, `S_{r1} = 6.07e7`, `rho_s/r_1 = 0.0224`, `rho_tau/r_1 = 0.0317`, `omega_*i * tau_{A,R} = -0.01656`, `omega_*e * tau_{A,R} = +0.01656`, and uncancelled `nu_x = T_i/(e B_0) = 2400 m^2/s = 889 * nu`.
   - **Baseline derived ideal drive — unreduced circular Bussac internal kink** (Bussac et al. 1975; Porcelli, Boucher & Rosenbluth 1996) with parabolic $q(r)$ ($s_1 = 2(1 - q_0)$) and $\beta_{p1} = \beta_p(\rho_p = 0.5)$:
     $$\lambda_H(\beta_p) = \frac{3\pi}{2\sqrt{3}}\,\epsilon_1^2 \left(\beta_p^2 - \frac{13}{144}\right) = 2.7207\,\epsilon_1^2\left(\beta_p^2 - 0.3005^2\right).$$
     Anchored to Zhang 2026 Fig. 9 case (26) (`beta_p = 1.12, H = 7.9e7, P_m = 1400`), $\lambda_H(1.12) = 0.04653$ exceeds $|\omega_{*i}|\tau_{A,R}/2 = 0.00828$ by $5.6\times$. Consequently:
     - **Cold-ion electron two-fluid (`T_i = 0`, Yu 2024 limit)** leaves $\beta_{p,c} = 1.120$ ($\Delta = 0.000$).
     - **Warm-ion two-fluid + FLR** raises the linear critical $\beta_{p,c}$ only from **`1.12` to `1.128`** ($\Delta\beta_p = +0.008$, $+0.7\%$; growth rate at $\beta_p = 1.12$ shifts only from $4.653\times 10^{-2}$ to $4.579\times 10^{-2}$). Across profile variations around this baseline, $L_p \in [0.15, 0.40]\text{ m}$ gives $\beta_{p,c} = 1.123\text{–}1.142$ ($\Delta = +0.003$ to $+0.022$) and $T_{e0} = T_{i0} \in [4.5, 7.5]\text{ keV}$ gives $1.125\text{–}1.133$ ($\Delta = +0.005$ to $+0.013$). Using the Porcelli (1991) $S^{-1/7}$ semicollisional $\gamma_\rho$ scaling instead of $S^{-1/3}$ leaves $\beta_{p,c} = 1.128$ unchanged.
     - The ideal diamagnetic onset ($\lambda_H = |\omega_{*i}|/2$) moves from $\beta_p = 0.3005$ to $0.5454$ ($\Delta = +0.2449$).
     - **Visco-resistive vs. ideal-diamagnetic plateau:** For $H_L \ge 10^4$, the linear onset sits on an ideal-diamagnetic plateau independent of $H_L$ and $P_m$ (`1.120` SF / e-2F vs `1.128` full 2F; even the uncancelled gyro-viscous dissipative upper bound $P_{m,\rm eff} = 889\,P_m$ changes $\beta_{p,c}$ by $<0.001$ for $H_L \ge 10^3$, shifting `1.116 -> 1.128` only down at $H_L = 10^2$).
   - **Assumed drive sensitivity cases (not headline claims; full table in `results/linear_cbus_sens.csv`):**
     Linear warm-ion diamagnetic stabilization produces a large upward shift only if the effective ideal drive $\lambda_H(1.12)$ in shaped, low-shear AUG `#36663` is an order of magnitude below unreduced circular Bussac (comparable to $|\omega_{*i}|\tau_{A,R}/2 = 0.00828$):
     - *Consistent Bussac core-pressure ratio* $\beta_{p1} = \kappa\,\beta_p(0.5)$ substituted into both terms of $\lambda_H = c_{\rm bus}\epsilon_1^2(\kappa^2\beta_p^2 - 13/144)$ (consistently shifting the single-fluid ideal threshold to $\beta_{p,\rm crit}^{\rm id} = 0.3005/\kappa$):
       - $\kappa = 0.70$ ($\beta_{p,\rm crit}^{\rm id} = 0.429$, $\lambda_H(1.12) = 2.10\times 10^{-2}$): $\beta_{p,c}^{\rm 2F} = 1.155$ ($\Delta = +0.035$).
       - $\kappa = 0.50$ ($\beta_{p,\rm crit}^{\rm id} = 0.601$, $\lambda_H(1.12) = 8.93\times 10^{-3}$): $\beta_{p,c}^{\rm 2F} = 1.257$ ($\Delta = +0.137$).
       - $\kappa = 0.35$ ($\beta_{p,\rm crit}^{\rm id} = 0.858$, $\lambda_H(1.12) = 2.53\times 10^{-3}$): $\beta_{p,c}^{\rm 2F} = 1.583$ ($\Delta = +0.463$).
       - $\kappa = 0.30$ ($\beta_{p,\rm crit}^{\rm id} = 1.002$, $\lambda_H(1.12) = 9.04\times 10^{-4}$): $\beta_{p,c}^{\rm 2F} = 1.822$ ($\Delta = +0.702$; $1.821$ with $S^{-1/7}$).
     - *Assumed multiplicative drive reduction* $f_{\rm drive}\,\lambda_{H,\rm Bus}(\beta_p)$ at fixed threshold $\beta_{p,\rm crit}^{\rm id} = 0.3005$: $f_{\rm drive} = 0.50, 0.20, 0.10$ yield $\beta_{p,c}^{\rm 2F} = 1.151, 1.284, 1.570$.
     - *Assumed quasi-interchange scaling* ($\lambda_H = 0.45\,\epsilon_1^2\beta_p$): $\beta_{p,c}^{\rm 2F} = 1.680$ ($\Delta = +0.560$).

2. **Nonlinear 2D single-helicity reduced two-fluid MHD integrated to post-transient saturation ([helicity_2d_twofluid.py](helicity_2d_twofluid.py), [chi_perp_sensitivity_2d.py](chi_perp_sensitivity_2d.py), `H = 500–3000`, `P_m = 1–1400`, $\chi_\perp/\nu = 0.02\text{–}2.00$):**
   - Solves the 4-field $(\psi_*, U, p_e, p_i)$ system with warm ions ($T_i = T_e$), electron pressure-gradient/Hall coupling $\alpha_e [p_e, \psi_*]$, sound-radius compression $\rho_s^2 [J, \psi_*]$, exact energy-conserving gyro-viscous cancellation $G(p_i, \phi)$ ($\sum \phi G\,dA = 0$ identically), parallel conduction $\chi_\parallel [\psi_*, [\psi_*, p]]$, and implicit Backward-Euler diffusion.
   - **Post-transient classification & saturation protocol:** Every run is integrated well beyond the initial transient (`t_end = 2000` at `H = 500`, `2400–4800` at `H = 1500, P_m = 1–10`, `3000–6000` at `H = 3000`, `6000` at `P_m = 100`, `12000` at `P_m = 1400`). Summary values are computed on the final quarter `Q4 = [0.75*t_end, t_end]` alongside the saturation drift `dQ = <q0>_Q4 - <q0>_Q3`. A **sawtooth (`ST`)** label requires **repeated non-decaying crash-and-recovery cycles** in `[0.50*t_end, t_end]`: at least 3 cycles with upward jump $\Delta q_0 \ge 0.04$ and concomitant core pressure drop $\Delta p_0 \ge 0.03$ ($\ge 2$ cycles in `Q4`), without rapid exponential decay.
   - **Four post-transient findings (explicitly scoped by $H$, $\beta_c$, $P_m$, and $\chi_\perp/\nu$):**
     1. **Baseline `P_m = 10, chi_perp/nu = 0.40` regimes across `H = 500, 1500, 3000` (Table 3.1a, `results/helical2d_scan.csv`):**
        - **At $\beta_c = 0.008$:** `SF` does **not** settle below $0.90$; it settles steadily at `0.914 ± 0.000 (FP_marg)` at `H = 500`, `0.936 ± 0.000 (FP)` at `H = 1500`, and `0.939 ± 0.001 (FP)` at `H = 3000`. Meanwhile `full_2F` gives `0.878 ± 0.001 (QS_LOW)` at `H = 500`, and steady `FP` at `0.989 ± 0.000` (`H = 1500`) and `0.991 ± 0.000` (`H = 3000`).
        - **At $\beta_c = 0.016\text{–}0.028$:** Across all three Hartmann numbers, `SF` settles steadily below $0.90$ (`QS_LOW`, `0/0` cycles: `H = 500`: `0.896, 0.855`; `H = 1500`: `0.884, 0.836`; `H = 3000`: `0.887, 0.858`), whereas `full_2F` holds steady flux pumping (`FP`, `0/0` cycles) at **`q_0 = 0.981–0.991`** (`H = 500`: `0.981, 0.987`; `H = 1500`: `0.989, 0.991`; `H = 3000`: `0.987, 0.987`; `F_FP = 0.920–0.963`).
        - **Low-$\beta_c$ two-fluid sawtooth window at $\beta_c = 0.003$ (not an upward shift of flux-pumping onset):** At `H = 1500` and `H = 3000`, `full_2F` (and `e-2F`) **already flux pump at $\beta_c = 0$** (`0.952` and `0.962` for `full_2F`; `0.955` and `0.969` for `e-2F`). At $\beta_c = 0.003$, both `full_2F` and `e-2F` enter a **finite low-$\beta_c$ periodic sawtooth window (`ST`)**: at `H = 1500`, `8/4` cycles with $\Delta q_0 = 0.127, \Delta p_0 = 0.148$ (`0.947 ± 0.044`, converged at `N_r = 40, M = 7` to `0.948 ± 0.045, dq_0 = 0.131`) versus `SF` steady `FP` (`0.965 ± 0.000`); at `H = 3000`, `7/4` cycles with $\Delta q_0 = 0.182, \Delta p_0 = 0.188$ (`0.959 ± 0.071`; `e-2F`: `11/7` cycles, $\Delta q_0 = 0.120$) versus `SF` steady `FP` (`0.979 ± 0.001`). Finer sampling at `H = 1500` (`results/helical2d_chi_beta_window.csv`, Table 3.1b) maps this sawtooth window to $\beta_c \in [0.001, 0.005]$ ($\Delta q_0 = 0.049, 0.093, 0.127, 0.139$ at $\beta_c = 0.001, 0.002, 0.003, 0.005$, while `SF` stays steady `FP` `0.956–0.967`), flanked by steady `2F` `FP` at $\beta_c = 0$ (`0.952`) and $\beta_c \ge 0.008$ (`0.989`). At `H = 500`, neither model flux pumps at $\beta_c = 0$ (`SF 0.862`, `2F 0.823`, both `QS_LOW`) and at $\beta_c = 0.003$ `SF` is steady `QS_LOW` (`0.898`, not flux pumping) while `2F` shows `ST` (`9/4` cycles, $\Delta q_0 = 0.067, \Delta p_0 = 0.036$, `0.824 ± 0.024`); `2F` enters `FP` at $\beta_c \ge 0.016$. (At $\beta_c = 0$, `SF` is steady `FP` at `H = 1500` [`0.962` at `t = 4500`] and `ST` at `H = 3000` [`4/2` cycles, $\Delta q_0 = 0.181$, `t = 5000`].)
        - **Saturated 5-model ablation (`H = 1500, P_m = 10, chi_perp/nu = 0.40, t_end = 2400`) & Ohm's-law balance (`results/ohm_decomp_sat.json`):** Removing $\alpha_e$ and $\rho_s$ (`ion_diamag_GVon`) stays close to `SF` (`0.941, 0.903, 0.869` across $\beta_c = 0.008\text{–}0.028$, all steady). Retaining $\alpha_e$ and $\rho_s$ lifts all three electron-coupled models into steady `FP` through $\beta_c = 0.028$: `electron_2F_Yu24` reaches `0.979, 0.979, 0.975` and `full_2F_GVoff` reaches `0.981, 0.981, 0.983`, while warm ions with GV cancellation (`full_2F_FLR_GVon`) add `+0.008` to `+0.016` to reach `0.989–0.991`. In the saturated `Q4` core Ohm's-law balance at `H = 1500, P_m = 10, chi_perp/nu = 0.40, beta_c = 0.016`, `SF` relies on convective `emf_MHD = +7.00e-5` (`emf_Hall = 0`), whereas in `full_2F` the steady Hall/electron-pressure dynamo **`emf_Hall = +8.85e-5`** replaces convective MHD (`emf_MHD = -2.00e-5`, balancing `emf_eta = -6.49e-5`).
     2. **Dependence of the `P_m = 10` conclusions on $\chi_\perp/\nu$ and collapse with absolute $\chi_\perp$ (`chi_perp_sensitivity_2d.py`, Tables 2.3, 3.2a–b, Fig. 5):**
        - The baseline `P_m = 10` sawtooth split (`SF` steady at $\beta_c = 0.016\text{–}0.028$; `full_2F` sustained `ST` window at $\beta_c = 0.003$) is **sensitive to $\chi_\perp/\nu$** and is **limited to $\chi_\perp/\nu \ge 0.20$ at `H = 1500`** ($\chi_\perp/\nu \ge 0.40$ at `H = 3000`; absolute $\chi_\perp = (\chi_\perp/\nu)\sqrt{P_m}/H \gtrsim 4.2\times 10^{-4}$):
          - At **`H = 1500, chi_perp/nu = 0.10`** ($\chi_\perp = \eta = 2.11\times 10^{-4}$), **both sawtooth patterns invert**:
            - `SF` at $\beta_c = 0.016$ develops small-amplitude **sustained sawteeth (`ST`)** that satisfy our repeated-cycle criterion out to `t = 4800` (`0.889 ± 0.015`, `6/2` cycles, $\Delta q_0 = 0.049, \Delta p_0 = 0.097$ at `t = 2400`; `0.887 ± 0.015`, `11/6` cycles, $\Delta q_0 = 0.049, \Delta p_0 = 0.103$ at `t = 4800`; grid/timestep-converged at `N_r = 40, M = 7, dt = 0.025, t = 2400` to `0.884 ± 0.016`, `6/3` cycles, $\Delta q_0 = 0.052, \Delta p_0 = 0.101$). `SF` at $\beta_c = 0.028$ likewise sustains `ST` (`0.864 ± 0.017`, `23/11` cycles, $\Delta q_0 = 0.064, \Delta p_0 = 0.058$ at `t = 4800`), whereas $\beta_c = 0.003$ and `0.008` damp to steady `FP` (`0.950`) and `FP_marg` (`0.927`) by `t = 4800`. Raising $\chi_\perp/\nu$ slightly to `0.15` restores steady `SF` `QS_LOW` (`0.897`) at $\beta_c = 0.016$.
            - Warm-ion `full_2F` sawteeth at $\beta_c = 0.003$ **die out** (`OSC_DAMP` at `t = 2400`: `0.944 ± 0.013`, `2/0` cycles; `N_r = 40, M = 7, dt = 0.025`: `0.925 ± 0.020`, `2/0` cycles), settling to steady `FP_marg` (`0.9285 ± 0.0003`, `0/0` cycles) by `t = 4800`. By contrast, cold-ion `e-2F` at $\chi_\perp/\nu = 0.10, \beta_c = 0.003$ still sustains `ST` through `t = 4800` (`0.910 ± 0.045`, `12/6` cycles, $\Delta q_0 = 0.129$).
          - Across **`H = 1500, chi_perp/nu in [0.20, 2.00]`** ($\chi_\perp \in [4.22\times 10^{-4}, 4.22\times 10^{-3}]$), the baseline split holds: `SF` settles steadily at $\beta_c = 0.016\text{–}0.028$ (falling monotonically from `0.896` at `0.20` to `0.821` at `2.00` for $\beta_c = 0.016$), while `full_2F` (and `e-2F`) retain sustained `ST` at $\beta_c = 0.003$ (`0.20`: `13/6` cycles, $\Delta q_0 = 0.152$ at `t = 4800`, converged `0.151` at `N_r = 40`; `1.00`: `25/12` cycles, $\Delta q_0 = 0.129$ at `t = 4800`, converged `0.137` at `N_r = 40`; `2.00`: `13/6` cycles, $\Delta q_0 = 0.123$ at `t = 2400`).
          - **Cross-Hartmann collapse with absolute $\chi_\perp$ (`results/helical2d_chi_multiH.csv`, Table 3.2b, Fig. 5c):** At `H = 3000`, $\chi_\perp/\nu = 0.20$ has the **identical absolute $\chi_\perp = 2.11\times 10^{-4}$** as `H = 1500, chi_perp/nu = 0.10` and displays the identical inversion: `SF` shows sustained `ST` at $\beta_c = 0.016$ (`0.891 ± 0.016`, `17/9` cycles, $\Delta q_0 = 0.049$ at `t = 6000`; and $\Delta q_0 = 0.112$ at $\chi_\perp/\nu = 0.10$) and at $\beta_c = 0.003$ (`5/2` cycles, $\Delta q_0 = 0.107$ at `t = 3000`), while `full_2F` at $\beta_c = 0.003$ damps to steady `FP` (`0.964 ± 0.001`, `0/0` cycles at `t = 6000`). At `H = 500`, where $\chi_\perp \ge 6.32\times 10^{-4}$ even at $\chi_\perp/\nu = 0.10$, `SF` stays steady `QS_LOW` at $\beta_c = 0.016$ across $\chi_\perp/\nu = 0.10\text{–}1.00$, while `full_2F` keeps `ST` at $\beta_c = 0.003$ for $\chi_\perp/\nu = 0.10\text{–}0.40$ (at `1.00`, `q_0` still oscillates with `ptp = 0.060` but `dp_0` falls below `0.03`).
          - **Robust feature across all tested $\chi_\perp/\nu \in [0.10, 2.00]$ and `H = 500–3000` at `P_m = 10`:** At $\beta_c = 0.016$ (and $\beta_c = 0.008\text{–}0.028$ at `H = 1500`), `full_2F` consistently settles into steady `FP` (`0/0` cycles): at `H = 1500, beta_c = 0.016`, `q_0` rises from `0.970` (`0.971` at `t = 4800`, `0.969` at `N_r = 40, dt = 0.025`) at $\chi_\perp/\nu = 0.10$ through `0.977` (`0.20`) and `0.989` (`0.40`) to mild $q_0 > 1$ overshoot `1.010` (`1.00`) and `1.019` (`2.00`). Thus at high $\beta_c$, two-fluid coupling stabilizes `SF` sawteeth at low $\chi_\perp$ and elevates steady $q_0$ above `SF`'s `QS_LOW` state at higher $\chi_\perp$.
          - **Mechanism isolation (`mechanism_checks_2d.py`, Table 3.2c, `results/helical2d_mech_checks.csv`):** Completing the 5-model ablation at `H = 1500, P_m = 10, chi_perp/nu = 0.10` (`t = 4800`) shows that at $\beta_c = 0.003$ both warm-ion two-fluid variants damp to steady states (`full_2F_GVoff`: `FP 0.964`; `full_2F_FLR_GVon`: `FP_marg 0.929`) while cold-ion `e-2F` keeps `ST` (`Δq_0 = 0.129`), isolating warm-ion diamagnetic damping; at $\beta_c = 0.016$, `ion_diamag_GVon` suppresses `SF` sawteeth to `FP_marg 0.906` while electron Hall coupling elevates steady `FP` to `0.965–0.971`. Varying $\chi_\parallel$ (`0.25` at $\chi_\perp/\nu = 0.10$; `1.00` at $\chi_\perp/\nu = 0.20$, swapping the anisotropy ratio $\chi_\parallel/\chi_\perp$ between `1185` and `2370`) leaves all regimes unchanged (`SF` `ST 0.050` & `2F` `OSC_DAMP` at `0.10`; `SF` `QS_LOW 0.895` & `2F` `ST 0.170` at `0.20`), confirming that absolute $\chi_\perp$ rather than $\chi_\parallel/\chi_\perp$ sets the crossover.
     3. **Low-`P_m` single-fluid sawteeth (`P_m = 1, H = 1500, beta_c = 0.016`):** At baseline `chi_perp/nu = 0.40`, `SF` exhibits a grid-converged sustained periodic sawtooth limit cycle (`10/5` cycles in `t = [1200, 2400]`, constant $\Delta q_0 = 0.108, \Delta p_0 = 0.174$, mean `0.874 ± 0.039`; `N_r = 40, M = 7`: `0.872 ± 0.038, dq_0 = 0.109`), which `full_2F` converts into rock-steady `FP` (`0.959 ± 0.000`, `0/0` cycles). This regime also depends on $\chi_\perp/\nu$ (Table 3.2c): at `chi_perp/nu = 0.10`, both `SF` (`0.897 ± 0.069, Δq_0 = 0.197`) and `2F` (`0.909 ± 0.070, Δq_0 = 0.166`) sawtooth, whereas at `chi_perp/nu = 1.00` both are steady (`SF FP_marg 0.905` vs `2F FP 0.946`).
     4. **High-`P_m` saturation (`H = 1500, beta_c = 0.016`, `P_m = 100` to `t = 6000` and `P_m = 1400` to `t = 12000`):**
        - At `P_m = 100` (`t_end = 6000`), `full_2F` saturates in steady `FP` at both `chi_perp/nu = 0.40` (**`0.984 ± 0.0001`**, `F_FP = 0.93`, vs `SF` `QS_LOW 0.794 ± 0.001`) and `chi_perp/nu = 0.10` (**`1.001 ± 0.0001`** vs `SF` `QS_LOW 0.850 ± 0.001`).
        - **At `P_m = 1400` with matched `chi_perp/nu = 0.40` (`t_end = 12000`, core resistive time $r_1^2/\eta = 11365$):** `full_2F` decays monotonically from its early transient through `0.90` (`t ~ 1300`) and `0.84` (`t ~ 3000`) to a saturated low-$q_0$ steady state **`0.812 ± 0.001` (`QS_LOW`, `F_FP = 0.22`)** versus `SF` **`0.765 ± 0.001` (`QS_LOW`, `F_FP = 0.02`)** (withdrawing the earlier preliminary transient report of `0.983 ± 0.049`). Scaling $\chi_\perp = 0.40\,\nu \propto \sqrt{P_m}$ raises $\chi_\perp / \eta$ to `560` while also raising viscosity by $\sqrt{140}$, suppressing the net dynamo (`emf_MHD = +6.95e-5` and `emf_Hall = -6.77e-5` nearly cancel).
        - **At `P_m = 1400` with `chi_perp/nu = 0.02` (`t_end = 12000`)** — keeping $\chi_\perp = 5.0\times 10^{-4}$ ($\chi_\perp/\eta = 28$) comparable to the `P_m = 10, chi_perp/nu = 0.40` value $8.4\times 10^{-4}$ — `full_2F` saturates cleanly in steady `FP` at **`0.978 ± 0.0002`** (`F_FP = 0.91`, `dQ = +0.0004`) versus `SF` steady `QS_LOW` at **`0.817 ± 0.002`** (`F_FP = 0.24`). Thus, at both `P_m = 10` and `P_m = 1400`, the nonlinear regime boundaries depend critically on perpendicular thermal diffusivity.

---

## 2. Verification & Long-Time Convergence

### 2.1 Analytical & Conservation Tests (all PASS)
- **Linear `CGPRR (1976) / Porcelli (1987, 1991)` pole-free `rgamma` solver:**
  1. Ideal diamagnetic threshold $\lambda_H = |\omega_{*i}|/2$: `0.008 -> 0.000000`, `0.012 -> 0.006633` (exact `0.006633`), `0.030 -> 0.028284` (exact `0.028284`).
  2. Single-fluid resistive kink ($\lambda_H = 0, P_m = 1$): `6.985747e-3`, rel. err = `3.72e-16`.
  3. Visco-resistive $P_m^{-1/6}$ kink (`H = 7.9e7, P_m = 1400`): `1.455329e-4`, rel. err = `5.59e-16`.
- **2D reduced two-fluid MHD ideal energy conservation (`beta_c = 0, eta = nu = chi = 0, t = 10`):**
  - Single-fluid: `max |dE/E_0| = 2.153e-6`.
  - Full two-fluid + exact GV cancellation + $\rho_s$: `max |dE/E_0| = 3.908e-6`.
- **Accelerated kernel verification:** Optional Numba kernel agrees with the pure-NumPy reference to `max |dq_0| <= 5.84e-14` over `t = 0–260`, `<= 1.88e-14` over `t = 0–2400`, and `5.91e-14` on the `chi_perp/nu = 0.10` single-fluid sawtooth case (`t = 0–200`, `mechanism_checks_2d.py`).

### 2.2 Baseline Grid & Timestep Convergence (`H = 1500, chi_perp/nu = 0.40, t_end = 2400`, `results/helical2d_conv.csv`)

| Model | `P_m` | `beta_c` | `N_r` | `M` | `dt` | State | `q0_mean ± q0_std` | `F_FP` | `cyc(H2/Q4)` (`dq_0`) |
|---|---:|---:|---:|---:|---:|---|---|---:|---|
| `full_2F_FLR_GVon` | 10 | 0.016 | 20 | 4 | 0.050 | `FP` | `0.9885 ± 0.0004` | `0.952` | `0/0` |
| `full_2F_FLR_GVon` | 10 | 0.016 | 28 | 5 | 0.050 | `FP` | **`0.9894 ± 0.0004`** | **`0.956`** | `0/0` |
| `full_2F_FLR_GVon` | 10 | 0.016 | 40 | 7 | 0.050 | `FP` | **`0.9894 ± 0.0004`** | **`0.956`** | `0/0` |
| `full_2F_FLR_GVon` | 10 | 0.016 | 28 | 5 | 0.025 | `FP` | **`0.9894 ± 0.0004`** | **`0.956`** | `0/0` |
| `single_fluid` | 10 | 0.016 | 28 | 5 | 0.050 | `QS_LOW` | `0.8843 ± 0.0006` | `0.518` | `0/0` |
| `single_fluid` | 10 | 0.016 | 40 | 7 | 0.050 | `QS_LOW` | `0.8725 ± 0.0007` | `0.469` | `0/0` |
| `full_2F_FLR_GVon` | 10 | 0.003 | 28 | 5 | 0.050 | `ST` | `0.9468 ± 0.0439` | `0.778` | `8/4` (`0.127`) |
| `full_2F_FLR_GVon` | 10 | 0.003 | 40 | 7 | 0.050 | `ST` | **`0.9477 ± 0.0454`** | **`0.782`** | `8/4` (`0.131`) |
| `single_fluid` | 1 | 0.016 | 28 | 5 | 0.050 | `ST` | `0.8740 ± 0.0389` | `0.475` | `10/5` (`0.108`) |
| `single_fluid` | 1 | 0.016 | 40 | 7 | 0.050 | `ST` | **`0.8720 ± 0.0378`** | **`0.467`** | `10/5` (`0.109`) |

### 2.3 Grid, Timestep & Long-Time Convergence for $\chi_\perp/\nu = 0.10, 0.20, 1.00$ (`H = 1500, P_m = 10`, `results/helical2d_chi_conv.csv`)

| Model | $\chi_\perp/\nu$ | `beta_c` | `N_r` | `M` | `dt` | `t_end` | State | `q0_mean ± q0_std` | `cyc(H2/Q4)` (`dq_0`, `dp_0`) |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `single_fluid` | 0.10 | 0.016 | 28 | 5 | 0.050 | 2398 | **`ST`** | `0.8890 ± 0.0153` | `6/2` (`0.049, 0.097`) |
| `single_fluid` | 0.10 | 0.016 | 28 | 5 | 0.050 | 4800 | **`ST`** | `0.8871 ± 0.0147` | `11/6` (`0.049, 0.103`) |
| `single_fluid` | 0.10 | 0.016 | 40 | 7 | 0.025 | 2400 | **`ST`** | **`0.8843 ± 0.0157`** | `6/3` (`0.052, 0.101`) |
| `full_2F_FLR_GVon` | 0.10 | 0.016 | 28 | 5 | 0.050 | 2398 | **`FP`** | `0.9695 ± 0.0003` | `0/0` |
| `full_2F_FLR_GVon` | 0.10 | 0.016 | 28 | 5 | 0.050 | 4800 | **`FP`** | `0.9709 ± 0.0001` | `0/0` |
| `full_2F_FLR_GVon` | 0.10 | 0.016 | 40 | 7 | 0.025 | 2400 | **`FP`** | **`0.9685 ± 0.0003`** | `0/0` |
| `full_2F_FLR_GVon` | 0.10 | 0.003 | 28 | 5 | 0.050 | 2398 | `OSC_DAMP` | `0.9438 ± 0.0131` | `2/0` (damping) |
| `full_2F_FLR_GVon` | 0.10 | 0.003 | 28 | 5 | 0.050 | 4800 | **`FP_marg`** | **`0.9285 ± 0.0003`** | `0/0` (steady) |
| `full_2F_FLR_GVon` | 0.10 | 0.003 | 40 | 7 | 0.025 | 2400 | `OSC_DAMP` | `0.9254 ± 0.0197` | `2/0` (damping) |
| `full_2F_FLR_GVon` | 0.20 | 0.003 | 28 | 5 | 0.050 | 2398 | **`ST`** | `0.9264 ± 0.0519` | `6/3` (`0.148, 0.137`) |
| `full_2F_FLR_GVon` | 0.20 | 0.003 | 28 | 5 | 0.050 | 4800 | **`ST`** | `0.9348 ± 0.0514` | `13/6` (`0.152, 0.156`) |
| `full_2F_FLR_GVon` | 0.20 | 0.003 | 40 | 7 | 0.050 | 2400 | **`ST`** | **`0.9235 ± 0.0530`** | `6/3` (`0.151, 0.130`) |
| `full_2F_FLR_GVon` | 1.00 | 0.003 | 28 | 5 | 0.050 | 2398 | **`ST`** | `0.9245 ± 0.0480` | `12/6` (`0.131, 0.079`) |
| `full_2F_FLR_GVon` | 1.00 | 0.003 | 28 | 5 | 0.050 | 4800 | **`ST`** | `0.9205 ± 0.0460` | `25/12` (`0.129, 0.075`) |
| `full_2F_FLR_GVon` | 1.00 | 0.003 | 40 | 7 | 0.050 | 2400 | **`ST`** | **`0.9234 ± 0.0500`** | `12/6` (`0.137, 0.079`) |

Every regime across $\chi_\perp/\nu = 0.10, 0.20, 0.40, 1.00$—both the single-fluid sawtooth cycle at $\chi_\perp/\nu = 0.10, \beta_c = 0.016$ and the two-fluid sawtooth damping at $0.10$ versus persistence at $0.20\text{–}1.00$—is confirmed at $t = 4800$ and at higher resolution ($N_r = 40, M = 7, dt = 0.025$). (Note: at $\chi_\perp/\nu = 0.10, \beta_c = 0$, the default $dt = 0.05$ exceeds explicit parallel-conduction stability for `full_2F`, whereas $dt = 0.025$ and $0.0125$ are identical and blowup-free, giving `0.9377 ± 0.0082`, `OSC_DAMP`, `1/0` cycles at $t = 2400$.)

---

## 3. Figures & Summary Tables

![Linear two-fluid m/n=1/1 rates, baseline Bussac beta_{p,c}(H), and assumed drive sensitivities](figures/fig1_linear_twofluid_bpc.png)

![Post-transient 2D MHD traces at chi_perp/nu = 0.40: steady saturation at P_m=10, true sustained sawtooth cycles, and P_m=1400 relaxation](figures/fig2_helical2d_traces.png)

![Post-transient 2D flux-pumping phase diagram at chi_perp/nu = 0.40, saturated 5-model ablation, and P_m scaling](figures/fig3_helical2d_phase.png)

![Long-time grid/dt convergence, ideal energy conservation, and linear P_m plateau](figures/fig4_convergence_energy.png)

![Perpendicular thermal diffusivity (chi_perp/nu) sensitivity at P_m = 10: long-time traces at chi_perp/nu=0.10 vs 0.20, regime shift at H=1500, and cross-Hartmann collapse in absolute chi_perp](figures/fig5_chi_perp_sensitivity.png)

### 3.1a Baseline `P_m = 10, chi_perp/nu = 0.40` Post-Transient Scan across `H = 500, 1500, 3000` (`results/helical2d_scan.csv`)

| `H` | Model | `beta_c = 0.000` | `beta_c = 0.003` | `beta_c = 0.008` | `beta_c = 0.016` | `beta_c = 0.028` |
|---:|---|---|---|---|---|---|
| 500 | `single_fluid` | `QS_LOW 0.862±0.000` | `QS_LOW 0.898±0.000` | `FP_marg 0.914±0.000` | `QS_LOW 0.896±0.000` | `QS_LOW 0.855±0.000` |
| 500 | `electron_2F_Yu24` | `QS_LOW 0.839±0.000` | **`ST 0.839±0.026`** (`9/4`) | `QS_LOW 0.874±0.005` | `FP 0.979±0.000` | `FP 0.969±0.000` |
| 500 | `full_2F_FLR_GVon` | `QS_LOW 0.823±0.000` | **`ST 0.824±0.024`** (`9/4`) | `QS_LOW 0.878±0.001` | **`FP 0.981±0.000`** | **`FP 0.987±0.000`** |
| 1500 | `single_fluid` | `FP 0.962±0.003` | `FP 0.965±0.000` | `FP 0.936±0.000` | `QS_LOW 0.884±0.001` | `QS_LOW 0.836±0.001` |
| 1500 | `ion_diamag_GVon` | `FP 0.959±0.007` | — | `FP 0.941±0.000` | `FP_marg 0.903±0.000` | `QS_LOW 0.869±0.001` |
| 1500 | `electron_2F_Yu24` | `FP 0.955±0.000` | **`ST 0.953±0.039`** (`9/5`) | `FP 0.979±0.002` | `FP 0.979±0.002` | `FP 0.975±0.002` |
| 1500 | `full_2F_GVoff` | `FP 0.948±0.001` | — | `FP 0.981±0.001` | `FP 0.981±0.001` | `FP 0.983±0.001` |
| 1500 | `full_2F_FLR_GVon` | `FP 0.952±0.001` | **`ST 0.947±0.044`** (`8/4`) | **`FP 0.989±0.000`** | **`FP 0.989±0.000`** | **`FP 0.991±0.000`** |
| 3000 | `single_fluid` | **`ST 0.893±0.066`** (`4/2`) | `FP 0.979±0.001` | `FP 0.939±0.001` | `QS_LOW 0.887±0.001` | `QS_LOW 0.858±0.001` |
| 3000 | `electron_2F_Yu24` | `FP 0.969±0.001` | **`ST 0.974±0.043`** (`11/7`) | `FP 0.984±0.001` | `FP 0.983±0.001` | `FP 0.977±0.003` |
| 3000 | `full_2F_FLR_GVon` | `FP 0.962±0.002` | **`ST 0.959±0.071`** (`7/4`) | **`FP 0.991±0.000`** | **`FP 0.987±0.000`** | **`FP 0.987±0.000`** |

*(Integration lengths: `t_end = 2000` at `H = 500`; `2400` at `H = 1500` except `SF bc=0` at `4500`; `3000` at `H = 3000` except `SF bc=0` at `5000` and `e2F bc=0.003` at `4500`.)*

### 3.1b Fine $\beta_c$ Scan of the Low-$\beta_c$ Two-Fluid Sawtooth Window (`H = 1500, P_m = 10, chi_perp/nu = 0.40`, `results/helical2d_chi_beta_window.csv`)

| Model | `beta_c = 0.000` | `0.001` | `0.002` | `0.003` | `0.005` | `0.008` |
|---|---|---|---|---|---|---|
| `single_fluid` | `FP 0.962` | `FP 0.966` | `FP 0.967` | `FP 0.965` | `FP 0.956` | `FP 0.936` |
| `full_2F_FLR_GVon` | `FP 0.952` | **`ST 0.950±0.017`** (`dq=0.049`) | **`ST 0.948±0.032`** (`dq=0.093`) | **`ST 0.947±0.044`** (`dq=0.127`) | **`ST 0.941±0.047`** (`dq=0.139`) | **`FP 0.989`** |

### 3.2a Perpendicular Diffusivity ($\chi_\perp/\nu$) Scan at `H = 1500, P_m = 10` (`results/helical2d_chi_scan.csv`; longest `t_end` shown)

| $\chi_\perp/\nu$ | $\chi_\perp/\eta$ | Model | `beta_c = 0.003` | `beta_c = 0.008` | `beta_c = 0.016` | `beta_c = 0.028` |
|---:|---:|---|---|---|---|---|
| 0.10 | 1.0 | `single_fluid` (`t=4800`) | `FP 0.950±0.002` | `FP_marg 0.927±0.003` | **`ST 0.887±0.015`** (`11/6, dq=0.049`) | **`ST 0.864±0.017`** (`23/11, dq=0.064`) |
| 0.10 | 1.0 | `electron_2F_Yu24` | **`ST 0.910±0.045`** (`12/6, t=4800`) | — | `FP 0.965±0.000` (`t=2400`) | — |
| 0.10 | 1.0 | `full_2F_FLR_GVon` | **`FP_marg 0.929±0.000`** (`0/0, t=4800`) | `FP 0.971±0.000` (`t=2400`) | **`FP 0.971±0.000`** (`0/0, t=4800`) | `FP 0.967±0.001` (`t=2400`) |
| 0.15 | 1.5 | `single_fluid` (`t=2400`) | — | — | `QS_LOW 0.897±0.001` | — |
| 0.15 | 1.5 | `full_2F_FLR_GVon` (`t=2400`) | `OSC_DAMP 0.907±0.042` (`3/1`) | — | `FP 0.973±0.000` | — |
| 0.20 | 2.0 | `single_fluid` (`t=2400`) | `FP 0.958±0.001` | `FP 0.935±0.000` | `QS_LOW 0.896±0.001` | `QS_LOW 0.857±0.001` |
| 0.20 | 2.0 | `full_2F_FLR_GVon` | **`ST 0.935±0.051`** (`13/6, t=4800`) | `FP 0.977±0.000` (`t=2400`) | **`FP 0.977±0.000`** (`t=2400`) | `FP 0.977±0.001` (`t=2400`) |
| 0.40 | 4.0 | `single_fluid` (`t=2400`) | `FP 0.965±0.000` | `FP 0.936±0.000` | `QS_LOW 0.884±0.001` | `QS_LOW 0.836±0.001` |
| 0.40 | 4.0 | `full_2F_FLR_GVon` (`t=2400`) | **`ST 0.947±0.044`** (`8/4, dq=0.127`) | `FP 0.989±0.000` | **`FP 0.989±0.000`** | `FP 0.991±0.000` |
| 1.00 | 10.0 | `single_fluid` (`t=2400`) | `FP 0.972±0.000` | `FP_marg 0.925±0.001` | `QS_LOW 0.851±0.001` | `QS_LOW 0.789±0.001` |
| 1.00 | 10.0 | `full_2F_FLR_GVon` | **`ST 0.921±0.046`** (`25/12, t=4800`) | `FP 0.976±0.000` (`t=2400`) | **`FP 1.010±0.000`** (`t=2400`) | `FP 1.016±0.001` (`t=2400`) |
| 2.00 | 20.0 | `single_fluid` (`t=2400`) | `FP 0.975±0.001` | `FP_marg 0.913±0.000` | `QS_LOW 0.821±0.001` | `QS_LOW 0.752±0.001` |
| 2.00 | 20.0 | `full_2F_FLR_GVon` (`t=2400`) | **`ST 0.921±0.045`** (`13/6, dq=0.123`) | `FP 0.937±0.002` | **`FP 1.019±0.000`** | `FP 1.039±0.001` |

### 3.2b Multi-Hartmann Collapse vs. Absolute $\chi_\perp = (\chi_\perp/\nu)\sqrt{P_m}/H$ (`P_m = 10`, `results/helical2d_chi_multiH.csv`)

| `H` | $\chi_\perp/\nu$ | $\chi_\perp$ | `SF (bc=0.016)` | `2F (bc=0.016)` | `SF (bc=0.003)` | `2F (bc=0.003)` |
|---:|---:|---:|---|---|---|---|
| 3000 | 0.10 | `1.05e-4` | **`ST 0.884±0.035`** (`17/8, dq=0.112, t=6000`) | `FP 0.977±0.000` | `OSC_DAMP 0.900±0.068` | `OSC_DAMP 0.976±0.023` (`0/0`) |
| 3000 | 0.20 | `2.11e-4` | **`ST 0.891±0.016`** (`17/9, dq=0.049, t=6000`) | `FP 0.981±0.000` | **`ST 0.939±0.037`** (`5/2, dq=0.107`) | **`FP 0.964±0.001`** (`0/0, t=6000`) |
| 1500 | 0.10 | `2.11e-4` | **`ST 0.887±0.015`** (`11/6, dq=0.049, t=4800`) | `FP 0.971±0.000` | `FP 0.950±0.002` (`t=4800`) | **`FP_marg 0.929±0.000`** (`0/0, t=4800`) |
| 3000 | 0.40 | `4.22e-4` | `QS_LOW 0.887±0.001` | `FP 0.987±0.000` | `FP 0.979±0.001` | **`ST 0.959±0.071`** (`7/4, dq=0.182`) |
| 1500 | 0.20 | `4.22e-4` | `QS_LOW 0.896±0.001` | `FP 0.977±0.000` | `FP 0.958±0.001` | **`ST 0.935±0.051`** (`13/6, dq=0.152, t=4800`) |
| 500 | 0.10 | `6.32e-4` | `QS_LOW 0.887±0.000` | `FP 0.932±0.000` | `QS_LOW 0.881±0.000` | **`ST 0.829±0.029`** (`5/3, dq=0.082`) |
| 1500 | 0.40 | `8.43e-4` | `QS_LOW 0.884±0.001` | `FP 0.989±0.000` | `FP 0.965±0.000` | **`ST 0.947±0.044`** (`8/4, dq=0.127`) |
| 3000 | 1.00 | `1.05e-3` | `QS_LOW 0.865±0.001` | `FP 0.997±0.000` | `FP 0.988±0.001` | **`ST 0.928±0.066`** (`12/6, dq=0.183`) |
| 500 | 0.20 | `1.26e-3` | `QS_LOW 0.896±0.000` | `FP 0.954±0.000` | `QS_LOW 0.892±0.000` | **`ST 0.829±0.028`** (`7/3, dq=0.081`) |
| 1500 | 1.00 | `2.11e-3` | `QS_LOW 0.851±0.001` | `FP 1.010±0.000` | `FP 0.972±0.000` | **`ST 0.921±0.046`** (`25/12, dq=0.129, t=4800`) |
| 500 | 0.40 | `2.53e-3` | `QS_LOW 0.896±0.000` | `FP 0.981±0.000` | `QS_LOW 0.898±0.000` | **`ST 0.824±0.024`** (`9/4, dq=0.067`) |
| 500 | 1.00 | `6.32e-3` | `QS_LOW 0.888±0.000` | `FP 0.965±0.000` | `FP_marg 0.900±0.000` | `OSC_DAMP 0.832±0.021` (`0/0`) |

### 3.2c Mechanism Controls: `chi_perp/nu = 0.10` Ablation, `chi_par` Test & Cross-`P_m` Checks (`H = 1500`, `results/helical2d_mech_checks.csv`)

| Test | `P_m` | $\chi_\perp/\nu$ | $\chi_\parallel$ | Model | `beta_c` | `t_end` | State (`Q4`, cycles, `dq_0`) |
|---|---:|---:|---:|---|---:|---:|---|
| Ablation | 10 | 0.10 | 0.50 | `ion_diamag_GVon` | 0.003 | 4800 | `FP 0.951±0.000` (`0/0`) |
| Ablation | 10 | 0.10 | 0.50 | `ion_diamag_GVon` | 0.016 | 4800 | `FP_marg 0.906±0.009` (`0/0`) |
| Ablation | 10 | 0.10 | 0.50 | `full_2F_GVoff` | 0.003 | 4800 | `FP 0.964±0.000` (`0/0`) |
| Ablation | 10 | 0.10 | 0.50 | `full_2F_GVoff` | 0.016 | 4800 | `FP 0.967±0.000` (`0/0`) |
| $\chi_\parallel$ control | 10 | 0.10 | 0.25 | `single_fluid` | 0.016 | 2400 | **`ST 0.885±0.016`** (`6/3, dq=0.050`) |
| $\chi_\parallel$ control | 10 | 0.10 | 0.25 | `full_2F_FLR_GVon` | 0.003 | 2400 | `OSC_DAMP 0.928±0.024` (`5/1`) |
| $\chi_\parallel$ control | 10 | 0.20 | 1.00 | `single_fluid` | 0.016 | 2400 | `QS_LOW 0.895±0.001` (`0/0`) |
| $\chi_\parallel$ control | 10 | 0.20 | 1.00 | `full_2F_FLR_GVon` | 0.003 | 2400 | **`ST 0.914±0.050`** (`5/3, dq=0.170`) |
| Cross-$P_m$ | 1 | 0.10 | 0.50 | `single_fluid` | 0.016 | 2400 | **`ST 0.897±0.069`** (`7/3, dq=0.197`) |
| Cross-$P_m$ | 1 | 0.10 | 0.50 | `full_2F_FLR_GVon` | 0.016 | 2400 | **`ST 0.909±0.070`** (`8/3, dq=0.166`) |
| Cross-$P_m$ | 1 | 1.00 | 0.50 | `single_fluid` | 0.016 | 2400 | `FP_marg 0.905±0.000` (`0/0`) |
| Cross-$P_m$ | 1 | 1.00 | 0.50 | `full_2F_FLR_GVon` | 0.016 | 2400 | `FP 0.946±0.000` (`0/0`) |
| Cross-$P_m$ | 100 | 0.10 | 0.50 | `single_fluid` | 0.016 | 6000 | `QS_LOW 0.850±0.001` (`0/0`) |
| Cross-$P_m$ | 100 | 0.10 | 0.50 | `full_2F_FLR_GVon` | 0.016 | 6000 | `FP 1.001±0.000` (`0/0`) |

### 3.3 Saturated `P_m` Scan (`H = 1500, beta_c = 0.016`, `results/helical2d_Pm.csv`)

| `P_m` | $\chi_\perp/\nu$ | `t_end` | `single_fluid` (`Q4`, `F_FP`, cycles) | `full_2F_FLR_GVon` (`Q4`, `F_FP`, cycles) |
|---:|---:|---:|---|---|
| 1 | 0.40 | 2400 | **`ST`** `0.874±0.039` (`F=0.475`, `10/5` cyc, `dq=0.108`) | **`FP`** `0.959±0.000` (`F=0.829`, `0/0`) |
| 10 | 0.40 | 2400 | `QS_LOW` `0.884±0.001` (`F=0.518`, `0/0`) | **`FP`** `0.989±0.000` (`F=0.956`, `0/0`) |
| 100 | 0.40 | 6000 | `QS_LOW` `0.794±0.001` (`F=0.141`, `0/0`) | **`FP`** `0.984±0.000` (`F=0.932`, `0/0`) |
| 1400 | 0.40 | 12000 | `QS_LOW` `0.765±0.001` (`F=0.020`, `0/0`) | `QS_LOW` `0.812±0.001` (`F=0.218`, `0/0`) |
| 1400 | 0.02 | 12000 | `QS_LOW` `0.817±0.002` (`F=0.239`, `0/0`) | **`FP`** `0.978±0.000` (`F=0.906`, `0/0`) |

---

## 4. Weakest Step & Risks
1. **Dimensionality, Hartmann gap, and $\chi_\perp$ sensitivity (`2D cylindrical H <= 3000` vs `3D toroidal AUG H = 7.9e7`):** The 2D single-helicity solver omits toroidal $m/n = 2/2, 3/2$ and interchange $m = n > 1$ sidebands, neoclassical bootstrap current, and X-point shaping, and uses $\beta_c [p, r\cos\alpha]$ as a cylindrical curvature proxy. Both the `P_m = 10` sawtooth regimes and the `P_m = 1400` flux-pumping survival depend strongly on perpendicular thermal diffusivity $\chi_\perp$: at `P_m = 10`, lowering $\chi_\perp$ below $\sim 2.1\times 10^{-4}$ ($\chi_\perp/\nu = 0.10$ at `H = 1500`; $\le 0.20$ at `H = 3000`) induces small sustained `SF` sawteeth at $\beta_c = 0.016\text{–}0.028$ and eliminates the warm-ion `2F` sawtooth window at $\beta_c = 0.003$, while raising $\chi_\perp/\nu \ge 1.0$ causes mild $q_0 > 1$ overshoot (`1.010–1.039`) in `2F` at $\beta_c = 0.016\text{–}0.028$; at `P_m = 1400`, fixed $\chi_\perp/\nu = 0.40$ ($\chi_\perp = 560\,\eta$) decays to `0.812` whereas $\chi_\perp/\nu = 0.02$ ($\chi_\perp = 28\,\eta$) sustains `0.978`. Therefore, the 2D regime boundaries cannot be extrapolated quantitatively to AUG `#36663` without fixing realistic 3D toroidal heat transport.
2. **Linear AUG ideal-drive uncertainty:** Under derived unreduced circular Bussac drive ($c_{\rm bus} = 2.721$, $\beta_{p1} = \beta_p$), linear warm-ion diamagnetic stabilization gives only a tiny shift (`1.12 -> 1.128`, $+0.7\%$). Obtaining a large linear shift toward AUG `#36663`'s `2.0–2.2` requires a strongly reduced effective ideal drive ($\lambda_H(1.12) \lesssim 0.008$, as illustrated by the assumed $\kappa = \beta_{p1}/\beta_p(0.5) \le 0.35$, $f_{\rm drive} \le 0.10$, or quasi-interchange sensitivity cases), which cannot be pinned down without a full shaped toroidal equilibrium and kinetic/energetic-particle $\delta W_h$ calculation for AUG `#36663`.
3. **Paywalled Halpern et al. (2011, `10.1063/1.3646305`)** was not directly inspected.

---

## 5. Superseded Preliminary Statements & Reproduction Command

Earlier preliminary figures—the linear `beta_{p,c} = 1.63` boundary from `c_eff = 0.246`, the transient (`t_end = 260`) `0.972 vs 0.886` comparison, the `P_m = 1400` matched-diffusivity transient `q_0 = 0.983 ± 0.049`, and the earlier Round-1 phrasing claiming `SF < 0.90` at $\beta_c = 0.008$ or an "upward shift of flux-pumping onset" independent of $\chi_\perp/\nu$—are superseded by the post-transient results and tables above (also updated in [README.md](README.md)).

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u linear_twofluid_11.py && python3 -u helicity_2d_twofluid.py && python3 -u chi_perp_sensitivity_2d.py && python3 -u mechanism_checks_2d.py && python3 -u make_figures.py
```

(Runtimes on 2 CPU cores with Numba enabled: `linear_twofluid_11.py` `<5 s`; `helicity_2d_twofluid.py` `~22 min` for the 67 baseline/high-$P_m$ runs up to `t_end = 12000`; `chi_perp_sensitivity_2d.py` `~26 min` for the 82 $\chi_\perp/\nu$, fine-$\beta_c$, multi-$H$, and convergence runs; `mechanism_checks_2d.py` `~5 min` for the 14 ablation/$\chi_\parallel$/cross-$P_m$ checks and Numba/NumPy spot-check; `make_figures.py` `<5 s`. Pure-NumPy fallback runs automatically if Numba is unavailable.)
