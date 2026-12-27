# PC-011289 — Pressure and Dissipation Boundary Between Magnetic Flux Pumping and Sawteeth in ASDEX Upgrade

**Recommended verdict:** `partial` (addresses how two-fluid and finite-ion-gyroradius effects shift the flux-pumping/sawtooth transition relative to the single-fluid baseline of Zhang et al. 2026 [`ae7613`] for ASDEX Upgrade discharge `#36663` via **two complementary reduced models**: (1) a matched-asymptotic linear two-fluid + FLR $m/n=1/1$ dispersion solver at AUG `#36663` parameters `H_L = 7.9e7, P_m = 1400`, and (2) an energy-conserving 2D single-helicity cylindrical reduced two-fluid MHD solver with warm ions, exact gyro-viscous cancellation, and implicit Backward-Euler diffusion integrated to post-transient saturation across `H = 500–3000` and `P_m = 1–1400`; **no** 3D toroidal nonlinear two-fluid JOREK/XTOR-2F simulation at `H = 7.9e7` is performed).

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

2. **Nonlinear 2D single-helicity reduced two-fluid MHD integrated to post-transient saturation ([helicity_2d_twofluid.py](helicity_2d_twofluid.py), `H = 500–3000`, `P_m = 1–1400`):**
   - Solves the 4-field $(\psi_*, U, p_e, p_i)$ system with warm ions ($T_i = T_e$), electron pressure-gradient/Hall coupling $\alpha_e [p_e, \psi_*]$, sound-radius compression $\rho_s^2 [J, \psi_*]$, exact energy-conserving gyro-viscous cancellation $G(p_i, \phi)$ ($\sum \phi G\,dA = 0$ identically), parallel conduction $\chi_\parallel [\psi_*, [\psi_*, p]]$, and implicit Backward-Euler diffusion.
   - **Post-transient classification & saturation protocol:** Every run is integrated well beyond the initial transient (`t_end = 2000` at `H = 500`, `2400–4500` at `H = 1500, P_m = 1–10`, `3000–5000` at `H = 3000`, `6000` at `P_m = 100`, `12000` at `P_m = 1400`). Summary values are computed on the final quarter `Q4 = [0.75*t_end, t_end]` alongside the saturation drift `dQ = <q0>_Q4 - <q0>_Q3`. A **sawtooth (`ST`)** label requires **repeated non-decaying crash-and-recovery cycles** in `[0.50*t_end, t_end]`: at least 3 cycles with upward jump $\Delta q_0 \ge 0.04$ and concomitant core pressure drop $\Delta p_0 \ge 0.03$ ($\ge 2$ cycles in `Q4`), without rapid exponential decay.
   - **Three post-transient findings (revising the transient `t_end = 260` classification):**
     1. **At `P_m = 10` and moderate/high $\beta_c = 0.016\text{–}0.028$, single-fluid runs do NOT sawtooth — both SF and 2F settle to steady helical states, with 2F elevating steady $q_0$ close to 1:**
        - At `H = 1500, P_m = 10`, `SF` settles by `t ~ 800` to steady helical cores whose saturated $q_0$ drops monotonically with $\beta_c$: `0.965 ± 0.0004 (FP)` at $\beta_c = 0.003$, `0.936 ± 0.0005 (FP)` at `0.008`, `0.884 ± 0.0006 (QS_LOW)` at `0.016`, and `0.836 ± 0.0006 (QS_LOW)` at `0.028` (0 cycles). At `H = 3000, P_m = 10`, `SF` similarly settles steadily to `0.979 (FP)`, `0.939 (FP)`, `0.887 (QS_LOW)`, and `0.858 (QS_LOW)` across $\beta_c = 0.003\text{–}0.028$.
        - By contrast, `full_2F_FLR_GVon` locks into steady flux pumping (`FP`) across $\beta_c = 0.008\text{–}0.028$ at both `H = 1500` (**`q_0 = 0.989, 0.989, 0.991`**, `F_FP = 0.956–0.963`, $\sigma(q_0) \le 0.0005$) and `H = 3000` (**`q_0 = 0.991, 0.987, 0.987`**, `F_FP = 0.946–0.960`, $\sigma(q_0) \le 0.0004$), and across $\beta_c = 0.016\text{–}0.028$ at `H = 500` (**`q_0 = 0.981, 0.987`** vs `SF` steady `0.896, 0.855`).
        - **Saturated 5-model ablation (`H = 1500, P_m = 10, t_end = 2400`) & Ohm's-law balance (`results/ohm_decomp_sat.json`):** Removing $\alpha_e$ and $\rho_s$ (`ion_diamag_GVon`) stays close to `SF` (`0.941, 0.903, 0.869` across $\beta_c = 0.008\text{–}0.028$, all steady). Retaining $\alpha_e$ and $\rho_s$ lifts all three electron-coupled models into steady `FP` through $\beta_c = 0.028$: `electron_2F_Yu24` reaches `0.979, 0.979, 0.975` and `full_2F_GVoff` reaches `0.981, 0.981, 0.983` (revising the transient `t = 260` report that they weakened to `0.898` and `0.923` at $\beta_c = 0.028$), while warm ions with GV cancellation (`full_2F_FLR_GVon`) give an additional `+0.008` to `+0.016` lift to `0.989–0.991`. In the saturated `Q4` core Ohm's-law balance at `H = 1500, P_m = 10, beta_c = 0.016`, `SF` relies on convective `emf_MHD = +7.0e-5` (`emf_Hall = 0`), whereas in `full_2F` the steady Hall/electron-pressure dynamo **`emf_Hall = +8.85e-5`** replaces convective MHD (`emf_MHD = -2.00e-5`, balancing `emf_eta = -6.49e-5`).
     2. **Where genuine repeated sawtooth cycles occur — two-fluid destabilization of low-$\beta_c$ steady `FP` and stabilization of `P_m = 1` single-fluid sawteeth:**
        - **Low-$\beta_c$ two-fluid sawtooth window (`beta_c = 0.003, P_m = 10`):** At `H = 1500, beta_c = 0.003`, `SF` settles to steady `FP` (`0.965 ± 0.0004`, 0 cycles). After the initial dip (`q_0 ~ 0.89` at `t = 260`), `full_2F` rises to `0.96–1.03` around `t = 450` and enters a **true non-decaying periodic sawtooth limit cycle (`ST`)** with `8` cycles in `t = [1200, 2400]` (`4` in `Q4`), constant amplitude $\Delta q_0 = 0.127$ and $\Delta p_0 = 0.148$, oscillating between $q_0 \approx 0.874$ and $1.002$ (`Q4` mean `0.947 ± 0.044`, grid-converged at `N_r = 40, M = 7` to `0.948 ± 0.045, dq_0 = 0.131`). The identical periodic `ST` regime appears at $\beta_c = 0.003$ in both `full_2F` and `e2F` at `H = 500` (`9/4` cycles, $\Delta q_0 = 0.067, \Delta p_0 = 0.036$, mean `0.824 ± 0.024` vs `SF` steady `0.898`) and `H = 3000` (`7/4` cycles in `2F`, $\Delta q_0 = 0.182, \Delta p_0 = 0.188$, mean `0.959 ± 0.071`; `11/7` cycles in `e2F` over `t = 2250–4500`, $\Delta q_0 = 0.120$, vs `SF` steady `FP 0.979`). Thus, at finite low curvature drive ($\beta_c = 0.003$), electron two-fluid coupling converts steady `SF` flux pumping (`H = 1500, 3000`) into periodic sawteeth, requiring $\beta_c \ge 0.008$ (`\ge 0.016` at `H = 500`) for steady `2F` flux pumping. (At $\beta_c = 0$ and `H = 1500–3000`, slow resistive-kink growth also leads to `FP` in `2F`/`e2F` [`0.952–0.969`] and `SF` at `H = 1500` [`0.962` at `t = 4500`], while `SF` at `H = 3000, beta_c = 0` exhibits sustained large crashes `4/2` cycles, $\Delta q_0 = 0.18\text{–}0.24$.)
        - **Low-`P_m` single-fluid sawteeth (`P_m = 1, H = 1500, beta_c = 0.016`):** `SF` exhibits a grid-converged sustained periodic sawtooth limit cycle (`10/5` cycles in `t = [1200, 2400]`, constant $\Delta q_0 = 0.108, \Delta p_0 = 0.176$, mean `0.874 ± 0.039`; `N_r = 40, M = 7`: `0.872 ± 0.038, dq_0 = 0.109`), which `full_2F` converts into rock-steady `FP` (`0.959 ± 0.000`, 0 cycles).
     3. **High-`P_m` saturation (`H = 1500, beta_c = 0.016`, `P_m = 100` to `t = 6000` and `P_m = 1400` to `t = 12000`):**
        - At `P_m = 100` (`chi_perp_fac = 0.40`, `t_end = 6000`), `full_2F` saturates in steady `FP` at **`0.984 ± 0.0001`** (`F_FP = 0.93`, `dQ = -0.0004`) vs `SF` steady `QS_LOW` at **`0.794 ± 0.001`** (`F_FP = 0.14`).
        - **At `P_m = 1400` with matched `chi_perp_fac = 0.40` (`t_end = 12000`, core resistive time $r_1^2/\eta = 11365$), the earlier `0.983 ± 0.049` (`t_end = 260`) was a transient and is withdrawn:** continuing to `t = 12000`, `full_2F` decays monotonically from `0.98` through `0.90` (`t ~ 1300`) and `0.84` (`t ~ 3000`) to a saturated low-$q_0$ steady state **`0.812 ± 0.001` (`QS_LOW`, `F_FP = 0.22`)** versus `SF` **`0.765 ± 0.001` (`QS_LOW`, `F_FP = 0.02`)**. Scaling $\chi_\perp = 0.40\,\nu \propto \sqrt{P_m}$ raises $\chi_\perp / \eta$ to `560`, pinning $p_e$ to $p_{\rm eq}$ and causing `emf_MHD` (`+6.9e-5`) and `emf_Hall` (`-6.8e-5`) to nearly cancel.
        - **At `P_m = 1400` with `chi_perp_fac = 0.02` (`t_end = 12000`)** — keeping $\chi_\perp = 5.0\times 10^{-4}$ ($\chi_\perp/\eta = 28$) comparable to the `P_m = 10, cpf = 0.40` value $8.4\times 10^{-4}$ — `full_2F` saturates cleanly in steady `FP` at **`0.978 ± 0.0002`** (`F_FP = 0.91`, `dQ = +0.0004`, with no persistent $q_0 > 1$ overshoot) versus `SF` steady `QS_LOW` at **`0.817 ± 0.002`** (`F_FP = 0.24`). Thus, at `P_m = 1400`, sustained two-fluid flux pumping in this 2D model depends critically on $\chi_\perp/\eta$.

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
- **Accelerated kernel verification:** Optional Numba kernel agrees with the pure-NumPy reference to `max |dq_0| <= 5.84e-14` over `t = 0–260` and `<= 1.88e-14` over `t = 0–2400`.

### 2.2 Post-Transient Grid & Timestep Convergence (`H = 1500, t_end = 2400`, `Q4 = [1800, 2400]`)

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

Both the steady flux-pumping attractor (`<0.01%` shift from `N_r = 28 -> 40` and `dt = 0.05 -> 0.025`) and both periodic sawtooth limit cycles (`2F` at `beta_c = 0.003` and `SF` at `P_m = 1`) are quantitatively grid-converged.

---

## 3. Figures & Summary Tables

![Linear two-fluid m/n=1/1 rates, baseline Bussac beta_{p,c}(H), and assumed drive sensitivities](figures/fig1_linear_twofluid_bpc.png)

![Post-transient 2D MHD traces: steady saturation at P_m=10, true sustained sawtooth cycles, and P_m=1400 relaxation](figures/fig2_helical2d_traces.png)

![Post-transient 2D flux-pumping phase diagram, saturated 5-model ablation, and P_m scaling](figures/fig3_helical2d_phase.png)

![Long-time grid/dt convergence, ideal energy conservation, and linear P_m plateau](figures/fig4_convergence_energy.png)

### 3.1 Post-Transient 2D Scan at `H = 1500, P_m = 10` (`Q4 = [1800, 2400]`; `SF bc=0` at `t_end = 4500`; full CSV in `results/helical2d_scan.csv`)

| Model | `beta_c = 0.000` | `beta_c = 0.003` | `beta_c = 0.008` | `beta_c = 0.016` | `beta_c = 0.028` |
|---|---|---|---|---|---|
| `single_fluid` | `FP 0.962±0.003` | `FP 0.965±0.000` | `FP 0.936±0.001` | `QS_LOW 0.884±0.001` | `QS_LOW 0.836±0.001` |
| `ion_diamag_GVon` | `FP 0.959±0.007` | — | `FP 0.941±0.000` | `FP_marg 0.903±0.000` | `QS_LOW 0.869±0.001` |
| `electron_2F_Yu24` | `FP 0.955±0.000` | **`ST 0.953±0.039`** (`9/5`) | `FP 0.979±0.002` | `FP 0.979±0.002` | `FP 0.975±0.002` |
| `full_2F_GVoff` | `FP 0.948±0.001` | — | `FP 0.981±0.001` | `FP 0.981±0.001` | `FP 0.983±0.001` |
| `full_2F_FLR_GVon` | `FP 0.952±0.001` | **`ST 0.947±0.044`** (`8/4`) | **`FP 0.989±0.000`** | **`FP 0.989±0.000`** | **`FP 0.991±0.001`** |

### 3.2 Saturated `P_m` Scan (`H = 1500, beta_c = 0.016`, full CSV in `results/helical2d_Pm.csv`)

| `P_m` | `chi_perp_fac` | `t_end` | `single_fluid` (`Q4`, `F_FP`, cycles) | `full_2F_FLR_GVon` (`Q4`, `F_FP`, cycles) |
|---:|---:|---:|---|---|
| 1 | 0.40 | 2400 | **`ST`** `0.874±0.039` (`F=0.475`, `10/5` cyc, `dq=0.108`) | **`FP`** `0.959±0.000` (`F=0.829`, `0/0`) |
| 10 | 0.40 | 2400 | `QS_LOW` `0.884±0.001` (`F=0.518`, `0/0`) | **`FP`** `0.989±0.000` (`F=0.956`, `0/0`) |
| 100 | 0.40 | 6000 | `QS_LOW` `0.794±0.001` (`F=0.141`, `0/0`) | **`FP`** `0.984±0.000` (`F=0.932`, `0/0`) |
| 1400 | 0.40 | 12000 | `QS_LOW` `0.765±0.001` (`F=0.020`, `0/0`) | `QS_LOW` `0.812±0.001` (`F=0.218`, `0/0`) |
| 1400 | 0.02 | 12000 | `QS_LOW` `0.817±0.002` (`F=0.239`, `0/0`) | **`FP`** `0.978±0.000` (`F=0.906`, `0/0`) |

---

## 4. Weakest Step & Risks
1. **Dimensionality, Hartmann gap, and $\chi_\perp$ dependence (`2D cylindrical H <= 3000` vs `3D toroidal AUG H = 7.9e7`):** The 2D single-helicity solver omits toroidal $m/n = 2/2, 3/2$ and interchange $m = n > 1$ sidebands, neoclassical bootstrap current, and X-point shaping, and uses $\beta_c [p, r\cos\alpha]$ as a cylindrical curvature proxy. At `P_m = 1400`, whether two-fluid effects sustain flux pumping near $q_0 \approx 1$ depends critically on perpendicular thermal diffusivity: fixed `chi_perp_fac = 0.40` ($\chi_\perp = 560\,\eta$) suppresses the pressure perturbation and decays to `0.812`, whereas `chi_perp_fac = 0.02` ($\chi_\perp = 28\,\eta$) sustains `0.978`. Furthermore, because `SF` at `P_m = 10` does not sawtooth for $\beta_c \ge 0.003$ (it settles to steady lower-$q_0$ states), the 2D `P_m = 10` results map the shift between steady `FP`, steady low-$q_0$ helical states, and low-$\beta_c$ two-fluid sawtooth cycles rather than a single-fluid high-$\beta_c$ sawtooth boundary.
2. **Linear AUG ideal-drive uncertainty:** Under derived unreduced circular Bussac drive ($c_{\rm bus} = 2.721$, $\beta_{p1} = \beta_p$), linear warm-ion diamagnetic stabilization gives only a tiny shift (`1.12 -> 1.128`, $+0.7\%$). Obtaining a large linear shift toward AUG `#36663`'s `2.0–2.2` requires a strongly reduced effective ideal drive ($\lambda_H(1.12) \lesssim 0.008$, as illustrated by the assumed $\kappa = \beta_{p1}/\beta_p(0.5) \le 0.35$, $f_{\rm drive} \le 0.10$, or quasi-interchange sensitivity cases), which cannot be pinned down without a full shaped toroidal equilibrium and kinetic/energetic-particle $\delta W_h$ calculation for AUG `#36663`.
3. **Paywalled Halpern et al. (2011, `10.1063/1.3646305`)** was not directly inspected.

---

## 5. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u linear_twofluid_11.py && python3 -u helicity_2d_twofluid.py && python3 -u make_figures.py
```

(Runtimes on 2 CPU cores with Numba enabled: `linear_twofluid_11.py` `<5 s`; `helicity_2d_twofluid.py` `~22 min` for all 67 post-transient runs up to `t_end = 12000`; `make_figures.py` `<5 s`. Pure-NumPy fallback runs automatically if Numba is unavailable.)
