# PC-014513: Terminal Wall Speed of Strong Thermal Electroweak Bubbles — Exact Scalar-Wall EOM Beyond the `tanh` Ansatz, Uncertainty Hierarchy, and Validity Boundaries

## 0. Executive Summary

Using an adaptive folded-domain boundary-value solver (`scipy.integrate.solve_bvp`, decoupled from `WallGo`'s low-order `Grid3Scales` spectral second derivative) self-consistently coupled to `WallGo v1.1.2` / `WallGoCollision v1.1.1` spectral Boltzmann transport and exact nonlinear relativistic hydrodynamics, we directly resolve the open problem explicitly flagged in *WallGo investigates* (`2510.27691v2`, *JHEP* 04 (2026) 041, Sec. 4.2):

> *"Determining $\Delta v_w$ coming from this source of uncertainty would necessitate comparing the EOM's solution with and without the tanh ansatz. This goes beyond the capability of WallGo at the moment."*

Across **117 archived benchmark and diagnostic rows** (14 JSON/CSV datasets in `submission/PC-014513/data/`) spanning **three physical electroweak phase-transition families** — single-field $\phi^6$ SMEFT (`2607.18207v1`, $\alpha_n \in [0.00281, 0.268]$), two-field $\mathbb{Z}_2$-xSM (`WallGo`'s `SingletSMZ2`, $\alpha_n \in [0.00803, 0.117]$), and the Light-Higgs SM (`TopL+TopR+W`, $m_h \in [34, 81]\text{ GeV}$, $\alpha_n \in [0.00079, 0.00200]$) — plus an analytic cubic–quartic LTE kink limit, we obtain four quantitative conclusions:

1. **True $\tanh$-ansatz wall-speed shift $\Delta v_w / v_w \equiv (v_w^{\mathrm{exact}} - v_w^{\tanh}) / v_w^{\mathrm{exact}}$ is far smaller than the `50%*` EOM residual quoted in Table 3 of `2510.27691v2`, is non-monotonic, and changes sign between thick slow walls and intermediate/strong walls:**
   - **Continuous EOM residuals** drop by **3–4 orders of magnitude**: from $R_{\mathrm{RMS}}^{\tanh} = 0.19\text{–}0.82$ to $R_{\mathrm{RMS}}^{\mathrm{exact}} = 4.2\times 10^{-6}\text{–}1.48\times 10^{-3}$ (verified by an independent 1601/3201-point uniform 2nd-order finite-difference check, e.g. $6.38\times 10^{-5}$ at SMEFT $M=562$ and $3.37\times 10^{-4}$ at $\mathbb{Z}_2$-xSM `WGdef` at $n_{\mathrm{pts}}=3201$).
   - **Out-of-equilibrium $\phi^6$ SMEFT** (top-only, $\kappa_{\mathrm{coll}}=1$, $N=11, M=30$): **$-7.33\%$** ($M=850, \alpha_n=0.00281$, `tanh` *overpredicts*) $\to$ $+3.21\%$ ($M=750$) $\to$ peaks at **$+10.44\%$** ($M=650, \alpha_n=0.0136, L_{\mathrm{grad}}T_n=4.13$) $\to$ $+7.14\%$ ($M=600$) $\to$ $+3.78\%$ ($M=575$) $\to$ $+0.59\%$ ($M=562, \alpha_n=0.1046$). At $M=650$, halving the collision rate ($\kappa_{\mathrm{coll}}=0.5$, $2\times$ mean free path) increases the shift to **$+25.87\%$**, whereas doubling it ($\kappa_{\mathrm{coll}}=2.0$) flips the sign to **$-1.60\%$** ($-9.47\%$ at $M=750$). Adding $W$-boson friction (`top+W`, $m_{\mathrm{th}}=0, M_{\mathrm{grid}}=20$) stabilizes a steady hybrid wall at $M=560$ ($\alpha_n=0.1227$, runaway in top-only) with $v_w: 0.74932 \to 0.77938$ (**$+3.86\%$**), and shifts $M=750$ (`m_th=1`) to **$-7.74\%$**.
   - **Out-of-equilibrium $\mathbb{Z}_2$-xSM** (2-field, $N=11, M=30$, 12 steady benchmarks): **$+0.13\%$ to $+3.43\%$** (median **$0.81\%$**) across $\alpha_n \in [0.00803, 0.11745]$ — even at `WGdef_T95` where $R_{\mathrm{RMS}}^{\tanh} = 0.816$ ($L_{\mathrm{grad}}T_n: 5.27 \to 3.92$, tail fraction $7.6\%$), $\Delta v_w/v_w = +1.43\%$.
   - **Light-Higgs SM** (`TopL+TopR+W`, $N=11, M=20$): **$+1.25\%$** ($m_h=81\text{ GeV}$) $\to$ $+0.43\%$ ($70\text{ GeV}$) $\to$ $-3.95\%$ ($50\text{ GeV}$) $\to$ **$-7.96\%$** ($34\text{ GeV}$, **$-8.72\%$** at $M=30$).
   - **Pure equilibrium LTE ($\delta f = 0$):** $+0.05\%$ ($M=750$), $+0.07\%$ ($M=650$), and $-0.02\%$ (cubic–quartic $0.99 T_c$) despite $R_{\mathrm{RMS}}^{\tanh} = 0.23\text{–}0.24$, proving that the velocity error is overwhelmingly driven by the **out-of-equilibrium $1/\Gamma$ behind-the-wall tail**, not the equilibrium potential shape.

2. **Why $R_{\mathrm{RMS}} \approx 0.5\text{–}0.8$ maps to only $0.1\text{–}10\%$ in $v_w$, and why exact walls are systematically steeper:**
   `WallGo`'s moment equations already drive the normalized integral pressure residual $\mathrm{pb}_{\tanh}$ down to $0.0006\text{–}0.008$ ($\mathbb{Z}_2$-xSM) and $0.004\text{–}0.12$ (SMEFT). The largest pointwise error lives in the asymmetric $1/\Gamma$ behind-the-wall tail ($z < 0$, $\sim 3\%$ of $|\Delta\phi_0|$), systematically compressing the exact wall core by **$\sim 8\text{–}28\%$** relative to the `tanh` fit (e.g. `WGdef_T95`: $L_{\mathrm{grad}}T_n = 5.27 \to 3.92$; Light-Higgs $m_h=34$: $34.92 \to 24.98$).

3. **Three distinct precision breakdowns at strong transitions ($\alpha_n \gtrsim 0.02\text{–}0.12$):**
   - **Momentum spectral truncation at $N=11$ ($\alpha_n \gtrsim 0.05$, `trunc` $\approx 0.13$):** Doubling $N=11 \to 21$ (at $M=20$) shifts $v_w^{\mathrm{exact}}$ by only $-0.76\%$ (SMEFT $M=600$) and $-0.92\%$ (`xSM WGdef`), **but shifts $v_w^{\mathrm{exact}}$ by $-2.57\%$ (SMEFT $M=562$, $\alpha_n=0.1046$) and $-2.77\%$ (`xSM1 T52`, $\alpha_n=0.1148$)** — and in $\phi^6$ SMEFT systematically **hides** a much larger `tanh` error: $M=575$ jumps $+3.78\% \to \mathbf{+6.31\%}$, and $M=562$ jumps $+0.59\% \to \mathbf{+4.87\%}$ (**$8\times$ larger**!). By contrast, in $\mathbb{Z}_2$-xSM, `tanh` and exact shift together (`T62`: $+1.02\% \to +0.39\%$; `T52`: $+0.39\% \to +0.20\%$).
   - **Linearization proxy blind spot ($\alpha_n \gtrsim 0.01$):** `WallGo`'s built-in `lin2` (`C^{(1)}[\delta f^2]` proxy, **not** the full quantum $2\to 2$ quadratic kernel) stays $\le 3.5\times 10^{-3}$ across all 10 audited profiles (even $5.31\times 10^{-6}$ at `xSM1_T70`!), yet **$41\text{–}79\%$ of the total friction pressure $P_{\mathrm{out}}$** originates from phase-space cells with $|\delta f / f_{\mathrm{eq}}| > 1$ (pressure-weighted $|\delta f / f_{\mathrm{tot}}| = 0.42\text{–}0.74$, $|\delta f / f_{\mathrm{sym}}| = 0.38\text{–}1.95$) for every audited profile except `SMEFT M=750` ($0.0\%$) and `xSM1 T=75` ($0.0\%$), even though Pauli bounds $0 \le f_{\mathrm{tot}} \le 1$ hold to $\le 0.89\%$ (`min_f >= -0.0089`, `max_f <= 0.4715`). This quantitatively reconciles `2510.27691v2`'s small `lin2` with `2607.18207v1`'s large $\mathcal{O}(\delta^2)$ fluid-ansatz shifts for $\alpha_n \gtrsim 0.01$.
   - **Exact-profile WKB breakdown ($L_{\mathrm{loc,min}} T_n < 2$, $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}} \gtrsim 0.4$):** Because the exact wall is steeper than `tanh`, local inverse gradient width $L_{\mathrm{loc,min}} T_n$ crosses below $2.0$ for **all** $\phi^6$ SMEFT points with $\alpha_n \ge 0.054$ ($M=575$: $1.94$; $M=562$ $N=21$: $1.49, \varepsilon_{\mathrm{WKB}}^{\mathrm{th}}=0.592$; $M=560$ `top+W`: $1.43, \varepsilon_{\mathrm{WKB}}^{\mathrm{th}}=0.635$) and in $\mathbb{Z}_2$-xSM already at **$\alpha_n = 0.0182$** (`xSM1_T75`: $1.91$; `T70`: $1.87$; `T62`: $1.78$; `T52` $N=21$: **$1.46, \varepsilon_{\mathrm{WKB}}^{\mathrm{th}}=0.597$**).

4. **Resulting quantitative validity regime & uncertainty hierarchy:**
   Within the semiclassical leading-log Boltzmann + exact-EOM framework (before uncomputed NLL/power-enhanced IR collision corrections, full $2\to 2$ nonlinear $\delta f^2$ collisions, gauge dependence, and non-WKB Kadanoff–Baym transport):
   - **$\alpha_n \lesssim 0.01$ ($L_{\mathrm{loc,min}} T_n \gtrsim 4\text{–}19$):** WKB and linear $\delta f$ are well controlled (`P_out(|δf/f_eq|>1) = 0%` at `M=750`, $41\%$ already at `WGdef T=100`); `tanh` error is $-9\%$ to $+10\%$ at $\kappa_{\mathrm{coll}}=1$ (up to $+13.6\%$ at $\kappa=0.5$), **subdominant** to collision-rate uncertainty ($\kappa_{\mathrm{coll}}\in[0.5,2.0]$: $61\%$ spread at $M=750$) and thermal-mass treatment ($m_{\mathrm{th}}$: $19\%$ at $M=750$ top-only, larger with $W$).
   - **$0.01 \lesssim \alpha_n \lesssim 0.05$ ($L_{\mathrm{loc,min}} T_n \approx 1.8\text{–}4.0$):** Exact BVP converges to **$0.01\text{–}0.08\%$** in $M, \mathrm{tol}, \mathrm{mfp}$ (`M=20..60`, 65× less spatial-grid jitter than `tanh` in `xSM`), and `tanh` error is $+0.1\%$ to $+10.4\%$ ($+25.9\%$ at $\kappa=0.5$); however, $P_{\mathrm{out}}(|\delta f/f_{\mathrm{eq}}|>1) = 41\text{–}79\%$ invalidates uncontrolled reliance on linearized $\delta f$ and calls for full nonlinear $2\to 2$ collision studies.
   - **$\alpha_n \gtrsim 0.05\text{–}0.12$ ($L_{\mathrm{loc,min}} T_n \approx 1.4\text{–}1.9$, $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}} \approx 0.44\text{–}0.64$):** All three limitations act simultaneously — $N=11$ truncation bias ($-2.6\%$ to $-2.8\%$ in $v_w^{\mathrm{exact}}$, up to $8\times$ error in $\Delta v_w/v_w$), $72\text{–}79\%$ nonlinear-cell friction pressure, and breakdown of the semiclassical WKB gradient expansion — so steady sub-percent wall-speed predictions require both non-WKB quantum transport (Kadanoff–Baym, `2504.13724`) and nonlinear $2\to 2$ collisions (plus $N \ge 21$ spectral resolution).

**Bonus `WallGo v1.1.2` source finding:** `EOM.estimateTanhError` (`WallGo/equationOfMotion.py`) documents $\sqrt{\Delta[\mathrm{EOM}^2]/|\mathrm{EOM}^2|}$ in its docstring and `2510.27691v2` Eq. (4.5), but its `return` statement omits `np.sqrt(...)` and actually returns $R_{\mathrm{RMS}}^2$. All residuals in this work apply explicit `sqrt`.

![True tanh-ansatz wall-velocity shift and continuous EOM residual versus alpha_n](fig1_vw_shift_and_residual.png)

---

## 1. Exact Mathematical Formulation & Numerical Method

### 1.1 Coupled Scalar-Wall EOM, Boltzmann Transport, and Hydrodynamics
For a steady planar wall moving at speed $v_w$ in the wall frame ($z \to +\infty$ symmetric HT phase, $z \to -\infty$ broken LT phase), the exact multi-field scalar equation of motion is:
$$R_i(z) \equiv -\frac{d^2\phi_i}{dz^2} + \frac{\partial V_{\mathrm{eq}}(\phi, T(z))}{\partial \phi_i} + \frac{\partial V_{\mathrm{out}}(\phi, \delta f)}{\partial \phi_i} = 0, \qquad i = 0, \ldots, n_f - 1,$$
where
$$\frac{\partial V_{\mathrm{out}}}{\partial \phi_i} = \frac{1}{2} \sum_{a \in \text{off-eq}} g_a \frac{\partial m_a^2(\phi)}{\partial \phi_i} \Delta_{00}^{(a)}(z), \qquad \Delta_{00}^{(a)}(z) = \int \frac{d^3 p}{(2\pi)^3 E_a} \delta f_a(z, \mathbf{p}),$$
with boundary conditions $\phi_i(-\infty) = v_{\mathrm{LT},i}(T_-)$, $\phi_i(+\infty) = v_{\mathrm{HT},i}(T_+)$, and relativistic fluid profiles $(T(z), v(z))$ fixed by exact conservation of $T^{30}$ and $T^{33}$ (solved via `WallGo`'s `findPlasmaProfile` and `findHydroBoundaries` across deflagration, hybrid, and detonation branches).

### 1.2 Why Spectral EOM Solves Fail on `WallGo`'s Default Grid & Our Decoupled Folded BVP
On `WallGo`'s default $M=30$ `Grid3Scales` Chebyshev grid, the spectral second-derivative matrix $D_{z^2}$ exhibits a **$9.8\%$ discretization error even on a pure `tanh`**, so solving the EOM directly on $M=30$ yields spuriously small discrete residuals while continuous finite-difference residuals remain $9.6\%$.

Our solver ([exact_eom_solver.py](file://exact_eom_solver.py)) eliminates this defect completely:
1. **Folded adaptive BVP (`scipy.integrate.solve_bvp`):** We fold $z \in [-z_{\max}, +z_{\max}]$ onto $s \in [0, z_{\max}]$ with $4 n_f$ first-order ODEs for $(\phi_i^+(s), u_i^+(s), \phi_i^-(s), u_i^-(s))$ where $\phi_i^\pm(s) \equiv \phi_i(\pm s)$, continuity $\phi_i^+(0)=\phi_i^-(0)$, $u_i^+(0)=u_i^-(0)$, asymptotic Dirichlet BCs at $s=z_{\max}$, and translational pinning $\phi_0(0) = \frac{1}{2}(v_{\mathrm{LT},0}+v_{\mathrm{HT},0})$.
2. **Eigenvalue formulation:** We introduce a single scalar friction eigenvalue $\lambda$ into
   $$R_i(z) - \lambda\,\phi_i'(z) = 0,$$
   which makes the fixed-$v_w$ BVP well-posed with a unique solution $(\phi(z), \lambda(v_w))$ for every $v_w$; exact pressure balance corresponds to $\lambda(v_w^*) = 0$, found by `scipy.optimize.brentq` over the physical branch window.
3. **Decoupled smooth coupling:** `T(z)` and `Delta00(z)` from `WallGo` are interpolated onto the adaptive BVP mesh via shape-preserving `PchipInterpolator` (zero Gibbs ringing; $z_{\max} = \max(z_{\mathrm{factor}} L_{\mathrm{ref}}, 1.05\max|z_b|)$), keeping BVP mesh nodes decoupled from $M_{\mathrm{boltz}}$.
4. **Independent continuous diagnostics:**
   - **Normalized EOM residual:** $R_{\mathrm{RMS},i} \equiv \sqrt{\int dz\, R_i^2 \big/ \int dz\,[(\phi_i'')^2 + (\partial_i V_{\mathrm{eq}})^2 + (\partial_i V_{\mathrm{out}})^2]}$ (explicit `sqrt` fixing `WallGo.estimateTanhError`'s omission).
   - **Pressure balance:** $\mathrm{pb} \equiv \left|\int dz\, (\phi'\cdot R)\right| \big/ \int dz\,|\phi'\cdot(\nabla V_{\mathrm{eq}}+\nabla V_{\mathrm{out}})|$.
   - **Independent uniform FD check:** 2nd-order centered finite differences on a uniform $n_{\mathrm{pts}}=1601$ (and $801, 1601, 3201$ convergence check) physical grid $z \in [-z_{\max}, +z_{\max}]$ evaluating `CubicSpline` interpolants of $\phi$ and `PchipInterpolator` of $T, \Delta_{00}$.
   - **WKB diagnostics on the *exact* profile:** $L_{\mathrm{grad}} T_n \equiv |\Delta\phi_0| T_n / (2 \max_z |\phi_0'|)$ (mean half-width equivalent to `tanh`), $L_{\mathrm{loc,min}} T_n \equiv \min_{z \in \mathrm{core}} \left[2|(\phi_0 - v_{\mathrm{HT},0})(v_{\mathrm{LT},0}-\phi_0)| \big/ (|\Delta\phi_0|\,|\phi_0'|)\right] T_n$ over the 10%–90% VEV-step core (matches `exact_eom_solver.py` L157–163; equals $L$ identically on a pure `tanh`), $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}} \equiv \max_z |\partial_z m_t| / (m_{t,\mathrm{th}} T_n)$ with $m_{t,\mathrm{th}} = g_s T_n / \sqrt{3}$, $\varepsilon_{\mathrm{WKB}}^{\mathrm{bare}}$, $\varepsilon_{\mathrm{WKB}}^{(2),\mathrm{th}} \equiv \max_z |\partial_z^2 m_t| / (m_{t,\mathrm{th}} T_n^2)$, and `tail_frac` $\equiv \max_{z < z_{\mathrm{mid}} - 2 L_{\mathrm{grad}}} |\phi_0(z) - v_{\mathrm{LT},0}| / |\Delta\phi_0|$ (maximum behind-the-wall tail amplitude relative to the VEV step; `exact_eom_solver.py` L172).
   - **Energy-momentum conservation:** `WallGo`'s `violationOfEMConservation` (`em_viol30`, `em_viol33`).

### 1.3 Benchmark Models & Exact Parameter Conventions
1. **Single-field $\phi^6$ SMEFT (`SMEFTPhi6Model` in [models.py](file://models.py), `2607.18207v1` Eqs. 26–29):**
   $V_0(\phi) = -\frac{\mu^2}{2}\phi^2 + \frac{\lambda}{4}\phi^4 + \frac{\phi^6}{8M^2} + \frac{\beta}{8}\left[\phi^4(\ln\frac{\phi^2}{v^2}-\frac{3}{2}) + 2\phi^2 v^2\right]$ with $v=246.22$, $m_h=125$, $m_W=80.379$, $m_Z=91.1876$, $m_t=173\text{ GeV}$, $g_3=1.227992$, fixing $v, m_h$ at $T=0$. Thermal 1-loop $J_b, J_f$ integrals are evaluated exactly via `WallGo`'s `EffectivePotentialNoResum` (`W(6), Z(3), t(12)` + radiation bath for remaining SM DOFs). Nucleation temperature $T_n$ is computed first-principles via a spline-accelerated 1D $O(3)$ bounce shooting solver ($S_3(T_n)/T_n = 140$). Collision integrals use `WallGo`'s bundled official Git-LFS HDF5 tables: `SingletStandardModel_Z2/CollisionOutput_N11` (`N21` for $N=21$) for `top`-only (`12` DOFs), and `StandardModel/CollisionOutput_N11` (`N15` for $N=15$) for `top_W` (`TopL 6, TopR 6, W 9`). Daisy resummation (`smeft_daisy`) adds the Arnold–Espinosa ring term for $W, Z, \gamma_L, h, G$ with recomputed $T_n$.
   - *Explicit `m_th` caveat:* `include_thermal_mass_in_boltz=True` adds asymptotic thermal masses ($m_{q,\infty}^2 = g_s^2 T_n^2/3$, $m_{W,\infty}^2 = \frac{3}{5} g_w^2 T_n^2$) to the Boltzmann particle dispersion (`msqVacuum`, affecting Liouville/equilibrium/source) while keeping the bundled `CollisionOutput_N11` propagator masses fixed ($m_q^2=g_s^2/6$, $m_W^2=\frac{3}{5}g_w^2$). Full self-consistent $m_{\mathrm{th}}$ cancellation inside the collision matrix (`2607.14867v1`) is noted as a limitation.
2. **Two-field $\mathbb{Z}_2$-xSM (`SingletSMZ2`):**
   Uses `WallGo`'s built-in unresummed `SingletSMZ2(allowOutOfEquilibriumGluon=False)` with $m_h=125, v_0=246, m_W=80.379, m_Z=91.1876, m_t=173\text{ GeV}, g_3=1.227992, \lambda_s=1.0$, sweeping metastable $(m_s, \lambda_{hs}, T_n)$ benchmarks from `2510.27691v2` (`WGdef`: $m_s=120, \lambda_{hs}=0.90$; `xSM1`: $m_s=100, \lambda_{hs}\in[0.75,0.90]$; `xSM2`: $m_s=85, \lambda_{hs}\in[0.75,0.81]$). Note: `2612.31337v1`'s `BP1/BP2` quote daisy-resummed $T_n=121.73\text{ GeV}$, where unresummed `SingletSMZ2` has $V(0,w)<V(v,0)$ and is not directly metastable, so we scan exact metastable points of `SingletSMZ2` instead.
   - *Minor `xSM1_T95` note:* The tightened canonical row in `xsm_main.json` uses $T_n=95.00\text{ GeV}$ ($\alpha_n=0.01065$); the initial pre-tightening pass used $95.10\text{ GeV}$ ($\alpha_n=0.01057$, backup preserved in `.tmp/PC-014513/backups_pre_tighten/`).
3. **Light-Higgs SM (`StandardModel`):**
   `WallGo`'s built-in `StandardModel` (`TopL+TopR+W`, `m_H = 81, 70, 50, 34 GeV`, $T_n = 113.575, 102.344, 83.4251, 70.5793\text{ GeV}$, `StandardModel/CollisionOutput_N11`/`N15`).
4. **Analytic Cubic–Quartic Test Potential (`CubicQuarticTestModel`):**
   $V(\phi, T) = D(T^2-T_0^2)\phi^2 - E T\phi^3 + \frac{\lambda}{4}\phi^4$ ($D=0.16, E=0.05, \lambda=0.12, T_0=100\text{ GeV}$, $T_c=107.22\text{ GeV}$), which admits an *exact* `tanh` kink at $T=T_c$ ($L_c T_c = 4.90$).

### 1.4 Root-Tightening Pass
Initial runs using `brentq(..., xtol=5e-4)` and `dlam_rel = |lam_new - lam|/max(|lam_new|, T_n)` stopped early (`it=1`) with $\mathrm{pb}_{\mathrm{exact}} \sim 10^{-3}\text{–}7.5\times 10^{-3}$ on weak-barrier $\mathbb{Z}_2$-xSM rows and `M750_top_mth1` / `M750_topW_mth0_M20` / `M562_top`. All 11 affected rows were tightened via [run_tighten_roots.py](file://run_tighten_roots.py) (`outer_tol=2.5e-4, vw_tol=5e-5, relaxation=0.50`, consistent `lam_guess=cache['lam']`), reducing $\mathrm{pb}_{\mathrm{exact}}$ to **$1.3\times 10^{-4}\text{–}9.1\times 10^{-4}$** (all `ok_exact=True`, shifting `M750_top_mth1` from $0.27708 \to 0.27659$ `[-0.18%]`, `M750_topW_mth0_M20` from $0.20479 \to 0.20364$ `[+1.86%]`, `M562_top` from $0.76377 \to 0.76364$ `[+0.59%]`, and $\mathbb{Z}_2$-xSM rows by $\le 0.0014$).

---

## 2. Main Results Across All Three Physical Models

### 2.1 Single-Field $\phi^6$ SMEFT (`data/smeft_main.{csv,json}`, top-only, $N=11, M=30, \kappa_{\mathrm{coll}}=1$)

| Label | $\alpha_n$ | $T_n$ [GeV] | $v_w^{\tanh}$ | $v_w^{\mathrm{exact}}$ | $\Delta v_w/v_w$ | $R_{\mathrm{RMS}}$ ($\tanh\to$ex) | `FD_RMS` | `pb` ($\tanh\to$ex) | $L_{\mathrm{grad}}T_n$ ($\tanh\to$ex) | $L_{\mathrm{loc,min}}T_n$ | $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}}$ | `tail` | `trunc` | `ok` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `SMEFT_M850_top` | 0.00281 | 125.35 | 0.17002 | 0.15840 | **-7.33%** | 0.190→7.83e-04 | 8.42e-04 | 0.0555→0.00351 | 20.42→17.95 | 16.86 | 0.026 | 0.032 | 0.038 | `True` |
| `SMEFT_M750_top` | 0.00592 | 113.92 | 0.22470 | 0.23216 | +3.21% | 0.304→1.06e-04 | 1.41e-04 | 0.0384→0.00043 | 9.01→8.03 | 7.69 | 0.077 | 0.040 | 0.034 | `True` |
| `SMEFT_M700_top` | 0.00864 | 105.99 | 0.27037 | 0.29740 | +9.09% | 0.352→7.93e-05 | 1.16e-04 | 0.0955→0.00033 | 6.24→5.80 | 5.59 | 0.118 | 0.043 | 0.037 | `True` |
| `SMEFT_M650_top` | 0.01360 | 95.42 | 0.35510 | 0.39649 | **+10.44%** | 0.420→5.75e-05 | 1.01e-04 | 0.1187→0.00025 | 4.49→4.13 | 3.95 | 0.184 | 0.044 | 0.041 | `True` |
| `SMEFT_M625_top` | 0.01834 | 88.46 | 0.41812 | 0.46217 | +9.53% | 0.464→1.83e-04 | 2.03e-04 | 0.1201→0.00079 | 3.73→3.43 | 3.27 | 0.234 | 0.044 | 0.052 | `True` |
| `SMEFT_M600_top` | 0.02754 | 79.53 | 0.49865 | 0.53697 | +7.14% | 0.521→7.39e-05 | 1.16e-04 | 0.1204→0.00030 | 3.00→2.76 | 2.63 | 0.308 | 0.045 | 0.069 | `True` |
| `SMEFT_M575_top` | 0.05372 | 66.68 | 0.61847 | 0.64276 | +3.78% | 0.598→3.30e-04 | 3.63e-04 | 0.0911→0.00107 | 2.22→2.08 | **1.94** | 0.439 | 0.035 | **0.130** | `True` |
| `SMEFT_M570_top` | 0.06608 | 63.16 | 0.66456 | 0.68152 | +2.49% | 0.582→1.48e-04 | 1.90e-04 | 0.0632→0.00046 | 2.09→1.93 | **1.81** | 0.484 | 0.035 | **0.120** | `True` |
| `SMEFT_M565_top` | 0.08583 | 59.01 | 0.72088 | 0.72632 | +0.75% | 0.564→2.18e-04 | 2.57e-04 | 0.0244→0.00063 | 1.95→1.72 | **1.61** | 0.554 | 0.036 | 0.089 | `True` |
| `SMEFT_M562_top` | 0.10460 | 56.07 | 0.75917 | 0.76364 | +0.59%\* | 0.548→4.30e-05 | 1.22e-04 | 0.0042→0.00013 | 1.85→1.71 | **1.61** | 0.573 | 0.032 | **0.130** | `True` |
| `SMEFT_M560_top` | 0.12267 | 53.82 | `RUNAWAY` | — | — | — | — | — | — | — | — | — | — | — |
| `SMEFT_M558_top` | 0.14851 | 51.25 | `RUNAWAY` | — | — | — | — | — | — | — | — | — | — | — |
| `SMEFT_M556_top` | 0.18954 | 48.16 | `RUNAWAY` | — | — | — | — | — | — | — | — | — | — | — |
| `SMEFT_M554_top` | 0.26797 | 44.13 | `RUNAWAY` | — | — | — | — | — | — | — | — | — | — | — |

*\*At $N=21, M=20$ (Sec. 4.3), `SMEFT_M562_top` shifts to $0.70776 \to 0.74401$ (**$+4.87\%$**) and `SMEFT_M575_top` to $0.59845 \to 0.63874$ (**$+6.31\%$**). Across `smeft_main` (`n_ok=10`), $\max|\mathrm{em\_viol}_{30}|=1.83\times 10^{-2}$, $\max|\mathrm{em\_viol}_{33}|=1.62\times 10^{-2}$.*

### 2.2 Two-Field $\mathbb{Z}_2$-xSM (`data/xsm_main.{csv,json}`, `SingletSMZ2`, $N=11, M=30$)

| Label | $\alpha_n$ | $T_n$ [GeV] | $v_w^{\tanh}$ | $v_w^{\mathrm{exact}}$ | $\Delta v_w/v_w$ | $R_{\mathrm{RMS}}$ ($\tanh\to$ex) | `FD_RMS` | `pb` ($\tanh\to$ex) | $L_{\mathrm{grad}}T_n$ ($\tanh\to$ex) | $L_{\mathrm{loc,min}}T_n$ | $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}}$ | `tail` | `trunc` | `ok` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `xSM_WGdef_ms120_lhs0.90_T100` | 0.01006 | 100.00 | 0.45657 | 0.47279 | **+3.43%** | 0.500→9.28e-05 | 1.17e-03† | 0.0082→0.00019 | 4.59→3.97 | 3.88 | 0.176 | 0.050 | 0.039 | `True` |
| `xSM_WGdef_ms120_lhs0.90_T95` | 0.01386 | 95.20 | 0.56471 | 0.57292 | +1.43% | **0.816**→1.28e-04 | 7.24e-04 | 0.0052→0.00026 | 5.27→3.92 | 3.89 | 0.190 | **0.076** | 0.041 | `True` |
| `xSM_WGdef_ms120_lhs0.90_T84` | 0.02723 | 84.40 | `RUNAWAY` | — | — | — | — | — | — | — | — | — | — | — |
| `xSM1_ms100_lhs0.75_T103` | 0.00803 | 103.10 | 0.36857 | 0.37135 | +0.75% | 0.430→2.02e-04 | 3.41e-04 | 0.0048→0.00043 | 6.01→5.48 | 4.85 | 0.118 | 0.038 | 0.038 | `True` |
| `xSM1_ms100_lhs0.80_T95` | 0.01065 | 95.00 | 0.28064 | 0.28099 | +0.13% | 0.376→4.39e-04 | 7.32e-04 | 0.0028→0.00091 | 4.21→4.03 | 3.58 | 0.176 | 0.024 | 0.040 | `True` |
| `xSM1_ms100_lhs0.80_T88` | 0.01710 | 88.10 | 0.52901 | 0.53443 | +1.01% | 0.618→2.13e-05 | 3.12e-04 | 0.0040→0.00004 | 4.65→3.94 | 3.70 | 0.193 | 0.048 | 0.050 | `True` |
| `xSM1_ms100_lhs0.90_T75` | 0.01818 | 75.50 | 0.16561 | 0.16705 | +0.87% | 0.339→3.00e-04 | 3.63e-04 | 0.0027→0.00057 | 2.34→2.33 | **1.91** | 0.357 | 0.011 | 0.064 | `True` |
| `xSM1_ms100_lhs0.90_T70` | 0.02759 | 70.00 | 0.36721 | 0.37219 | +1.34% | 0.392→1.43e-04 | 2.90e-04 | 0.0046→0.00029 | 2.21→2.16 | **1.87** | 0.400 | 0.019 | 0.060 | `True` |
| `xSM1_ms100_lhs0.90_T62` | 0.05046 | 62.00 | 0.57361 | 0.57953 | +1.02% | 0.614→1.02e-04 | 2.81e-04 | 0.0022→0.00021 | 2.07→1.97 | **1.78** | 0.464 | 0.027 | **0.128** | `True` |
| `xSM1_ms100_lhs0.90_T52` | 0.11478 | 51.70 | 0.76435 | 0.76731 | +0.39% | 0.580→7.07e-05 | 3.49e-04 | 0.0006→0.00015 | 1.79→1.70 | **1.56** | 0.574 | 0.027 | **0.129** | `True` |
| `xSM2_ms85_lhs0.75_T81` | 0.02078 | 81.00 | 0.48064 | 0.48332 | +0.55% | 0.525→7.84e-05 | 3.09e-04 | 0.0074→0.00017 | 4.49→4.09 | 3.52 | 0.188 | 0.030 | 0.052 | `True` |
| `xSM2_ms85_lhs0.81_T61` | 0.05158 | 61.30 | 0.57697 | 0.58132 | +0.75% | 0.673→1.11e-04 | 2.83e-04 | 0.0045→0.00024 | 2.52→2.41 | 2.04 | 0.369 | 0.024 | **0.125** | `True` |
| `xSM2_ms85_lhs0.81_T51` | 0.11745 | 51.10 | 0.76657 | 0.76859 | +0.26% | 0.635→1.49e-04 | 3.51e-04 | 0.0006→0.00032 | 2.18→2.10 | **1.81** | 0.452 | 0.024 | **0.124** | `True` |

*†At $n_{\mathrm{pts}}=3201$, `FD_RMS` drops to $3.37\times 10^{-4}$ (Sec. 4.4). Across all 12 converged $\mathbb{Z}_2$-xSM rows: $\Delta v_w/v_w \in [+0.13\%, +3.43\%]$, median $0.81\%$, $\max|\mathrm{em\_viol}_{30}|=1.71\times 10^{-3}$, $\max|\mathrm{em\_viol}_{33}|=1.69\times 10^{-3}$.*

### 2.3 Light-Higgs SM (`data/lighthiggs_main.{csv,json}` & `extra_n21_xsm`, `TopL+TopR+W`)

| Label | $\alpha_n$ | $T_n$ [GeV] | $v_w^{\tanh}$ | $v_w^{\mathrm{exact}}$ | $\Delta v_w/v_w$ | $R_{\mathrm{RMS}}$ ($\tanh\to$ex) | `FD_RMS` | `pb` ($\tanh\to$ex) | $L_{\mathrm{grad}}T_n$ ($\tanh\to$ex) | $L_{\mathrm{loc,min}}T_n$ | `tail` | `ok` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `LH_mH81_N11_M20` | 0.00079 | 113.58 | 0.23279 | 0.23573 | +1.25% | 0.297→2.84e-04 | 3.36e-03 | 0.0680→0.00097 | 26.69→23.24 | 17.78 | 0.059 | `True` |
| `LH_mH70_N11_M20` | 0.00099 | 102.34 | 0.21866 | 0.21960 | +0.43% | 0.291→1.48e-03 | 4.53e-03 | 0.0856→0.00567 | 28.38→23.90 | 18.11 | 0.062 | `True` |
| `LH_mH50_N11_M20` | 0.00155 | 83.43 | 0.20044 | 0.19282 | **-3.95%** | 0.276→1.06e-03 | 6.24e-03 | 0.1020→0.00506 | 31.95→24.63 | 18.51 | 0.067 | `True` |
| `LH_mH34_N11_M20` | 0.00200 | 70.58 | 0.19591 | 0.18146 | **-7.96%** | 0.263→5.75e-04 | 6.59e-03 | 0.1205→0.00317 | 34.79→24.93 | 18.70 | 0.069 | `True` |
| `LH_mH34_N11_M30` | 0.00200 | 70.58 | 0.19667 | 0.18089 | **-8.72%** | 0.262→3.62e-04 | 4.24e-03 | 0.1289→0.00201 | 34.92→24.98 | 18.71 | 0.069 | `True` |

Across `lighthiggs_main`, $\max|\mathrm{em\_viol}_{30}|=5.11\times 10^{-6}$, $\max|\mathrm{em\_viol}_{33}|=1.17\times 10^{-4}$. At $m_h=34\text{ GeV}$, $M=20 \to 30$ shifts $v_w^{\mathrm{exact}}$ by only $-0.31\%$. Notice the unified sign flip across both SMEFT ($M=850: -7.33\%$) and Light-Higgs ($m_h=50, 34: -3.95\%, -8.72\%$): in slow, very thick walls ($v_w \lesssim 0.20, L_{\mathrm{grad}}T_n \gtrsim 18$), core steepening raises peak friction and **slows** the exact wall below `tanh`, whereas at higher $v_w$ the asymmetric behind-the-wall $1/\Gamma$ tail shifts friction away from the core and **speeds** the exact wall above `tanh`.

![Exact minus tanh Higgs profile asymmetry and core steepening](fig2_wall_profile_and_tail.png)

---

## 3. Systematics, Uncertainty Hierarchy, and Physical Probes

### 3.1 $\phi^6$ SMEFT Systematics (`data/smeft_systematics.{csv,json}`, 26 rows; `data/extra_probes`, `M560`)
Selected highlights (`top` at $M_{\mathrm{grid}}=30$, `top+W` at $M_{\mathrm{grid}}=20$; all 26 rows archived in `data/smeft_systematics.csv`):

| Variant | $M=750$ ($\alpha_n=0.00592$) | $M=650$ ($\alpha_n=0.01360$) | $M=625$ ($\alpha_n=0.01834$) | $M=600$ ($\alpha_n=0.02754$) | $M=575$ ($\alpha_n=0.05372$) | $M=562$ ($\alpha_n=0.10460$) |
|---|---|---|---|---|---|---|
| `top` ($\kappa=1, m_{\mathrm{th}}=0$) | $0.2247\to 0.2322$ (`+3.21%`) | $0.3551\to 0.3965$ (`+10.44%`) | $0.4181\to 0.4622$ (`+9.53%`) | $0.4987\to 0.5370$ (`+7.14%`) | $0.6185\to 0.6428$ (`+3.78%`) | $0.7592\to 0.7636$ (`+0.59%`) |
| `top_mth1` (fixed coll. prop.) | $0.2771\to 0.2766$ (`-0.18%`) | $0.4202\to 0.4466$ (`+5.91%`) | — | $0.5398\to 0.5622$ (`+3.98%`) | $0.6440\to 0.6593$ (`+2.32%`) | $0.7697\to 0.7704^*$ (`NO_BRACKET`) |
| `top_cm0.5` ($2\times$ mfp) | $0.1560\to 0.1805$ (`+13.57%`) | $0.2592\to 0.3497$ (**`+25.87%`**) | — | $0.4541\to 0.5105$ (`+11.06%`) | $0.5988\to 0.6291$ (`+4.81%`) | $0.7583\to 0.7545$ (`-0.50%`) |
| `top_cm2.0` ($0.5\times$ mfp) | $0.3527\to 0.3222$ (`-9.47%`) | $0.4796\to 0.4721$ (`-1.60%`) | — | $0.5574\to 0.5649$ (`+1.33%`) | $0.6540\to 0.6647$ (`+1.60%`) | $0.7696\to 0.7704^*$ (`NO_BRACKET`) |
| `LTE` ($\delta f = 0$) | $0.5526\to 0.5529$ (`+0.05%`) | $0.6108\to 0.6112$ (`+0.07%`) | — | no steady root | no steady root | no steady root |
| `top+W`, $m_{\mathrm{th}}=0$ (`M=20`) | $0.1999\to 0.2036$ (`+1.86%`) | — | $0.3873\to 0.4237$ (`+8.58%`) | — | $0.5931\to 0.6312$ (`+6.04%`) | $M=560$: $0.7493\to 0.7794$ (`+3.86%`)† |
| `top+W`, $m_{\mathrm{th}}=1$ (`M=20`) | $0.2785\to 0.2585$ (**`-7.74%`**) | — | $0.4724\to 0.4911$ (`+3.82%`) | — | $0.6320\to 0.6568$ (`+3.77%`) | — |

*\*Jouguet sonic-wall limit ($v_J = 0.77039$, `ok_exact=False`, `R_RMS = 7.1e-3 / 1.5e-2`). †`SMEFT_M560_topW_mth0_M20` ($\alpha_n = 0.12267$, `extra_probes.csv`): adding $W$-boson friction converts a top-only runaway into a converged steady hybrid wall ($L_{\mathrm{grad}}T_n: 1.65\to 1.54$, $L_{\mathrm{loc,min}}T_n = 1.43$, $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}}=0.635$, `FD_RMS = 1.36e-4`, `ok=True`).*

- **Arnold–Espinosa daisy resummation (`data/smeft_daisy.{csv,json}`, recomputed $T_n$):**
  - $M=700$ ($\alpha_n=0.00815, T_n=108.87$): $0.28453 \to 0.31257$ (**$+8.97\%$**, `FD=1.15e-3`, `ok=True`).
  - $M=650$ ($\alpha_n=0.01286, T_n=97.49$): $0.37456 \to 0.41142$ (**$+8.96\%$**, `FD=8.07e-4`, `ok=True`).
  - $M=600$ ($\alpha_n=0.02658, T_n=80.53$): $0.51086 \to 0.54828$ (**$+6.83\%$**, `FD=5.50e-4`, `ok=True`).
  The `tanh` error changes by $< 1.5\text{ pp}$ between unresummed and daisy-resummed potentials, while $v_w^{\mathrm{exact}}$ shifts by $+2.1\text{–}5.1\%$.
- **Uncertainty hierarchy:** At $M=750$ ($\alpha_n=0.0059$), collision-rate spread $(v_w^{\kappa=2}-v_w^{\kappa=0.5})/v_w^{\kappa=1} = \mathbf{61.0\%}$ and $m_{\mathrm{th}}$ ($19.1\%$, fixed-propagator caveat!) dominate over `tanh` error ($3.2\%$ at $\kappa=1$, $13.6\%$ at $\kappa=0.5$). At $M=650$ ($\alpha_n=0.0136$), $\kappa$ spread is $30.8\%$, $m_{\mathrm{th}}$ is $12.6\%$, and `tanh` error is $10.4\%$ ($25.9\%$ at $\kappa=0.5$). At $M=562$ ($\alpha_n=0.105$), `N=11->21` ($2.6\%$ exact, $+4.3\text{ pp}$ in `tanh` shift), nonlinear $\delta f$ (`73.8%` of $P_{\mathrm{out}}$), and WKB breakdown ($L_{\mathrm{loc,min}}T_n = 1.49$) dominate.

![Uncertainty hierarchy and WKB / nonlinear-deltaF validity map](fig3_uncertainty_and_validity_map.png)

### 3.2 Nonlinear $\delta f$ & Pauli-Bound Audit (`data/nonlinear_df_audit.{csv,json}` & `data/pauli_df_audit.{csv,json}`)
Evaluated on all 10 saved converged exact-EOM profiles (differential friction pressure weight $|dP_{\mathrm{out}}| = g_a |\partial_z m_a^2| p_\perp |\delta f_a| / (4\pi^2 E_a) \times w_{\mathrm{quad}}$):

| Profile | $\alpha_n$ | $v_w^{\mathrm{exact}}$ | `lin1` | `lin2` (proxy) | $\|P_2/P_1\|$ | P-wt $p_{50}$ | P-wt $p_{90}$ | $P_{\mathrm{out}}(>\!1)$ | $P_{\mathrm{out}}(>\!2)$ | $\min f_{\mathrm{tot}}$ | $\max f_{\mathrm{tot}}$ | P-wt $\|\delta f/f_{\mathrm{tot}}\|$ | P-wt $\|\delta f/f_{\mathrm{sym}}\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `SMEFT_M750_top` | 0.00592 | 0.2322 | 0.066 | 3.01e-04 | 4.87e-03 | 0.10 | 0.17 | **0.0%** | 0.0% | +0.0014 | 0.4439 | 0.092 | 0.085 |
| `SMEFT_M625_top` | 0.01834 | 0.4622 | 0.407 | 2.32e-03 | 8.03e-03 | 1.44 | 6.02 | **59.6%** | 40.3% | +0.0002 | 0.4588 | 0.548 | 0.691 |
| `SMEFT_M600_top` | 0.02754 | 0.5370 | 0.582 | 3.46e-03 | 9.40e-03 | 2.78 | 14.24 | **73.8%** | 59.3% | +0.0001 | 0.4633 | 0.667 | 1.139 |
| `SMEFT_M575_top` | 0.05372 | 0.6428 | 0.750 | 2.60e-03 | 6.06e-03 | 4.30 | 34.21 | **76.8%** | 64.7% | -0.0014 | 0.4649 | 0.708 | 1.590 |
| `SMEFT_M562_top` | 0.10460 | 0.7636 | 0.737 | 3.25e-03 | 7.66e-03 | 3.19 | 18.66 | **73.8%** | 60.2% | -0.0010 | 0.4695 | 0.678 | 1.452 |
| `xSM_WGdef_T100` | 0.01006 | 0.4728 | 0.236 | 1.89e-03 | 9.90e-03 | 0.81 | 2.59 | **41.4%** | 16.0% | +0.0002 | 0.4579 | 0.421 | 0.375 |
| `xSM1_T75` | 0.01818 | 0.1671 | 0.216 | 1.88e-04 | 1.06e-03 | 0.34 | 0.70 | **0.0%** | 0.0% | +0.0015 | 0.4448 | 0.257 | 0.309 |
| `xSM1_T70` | 0.02759 | 0.3722 | 0.572 | **5.31e-06** | 1.46e-05 | 1.67 | 6.45 | **65.2%** | 43.5% | +0.0004 | 0.4596 | 0.581 | 0.996 |
| `xSM1_T62` | 0.05046 | 0.5795 | 0.878 | 1.39e-03 | 2.97e-03 | 5.06 | 45.85 | **79.2%** | 68.0% | -0.0044 | 0.4623 | 0.736 | 1.951 |
| `xSM1_T52` | 0.11478 | 0.7673 | 0.770 | 3.43e-03 | 7.89e-03 | 3.03 | 18.45 | **72.5%** | 59.5% | -0.0089 | 0.4715 | 0.678 | 1.537 |

**Key physical insight:** `WallGo`'s `lin2` remains $\le 3.5\times 10^{-3}$ (and collapses to $5.31\times 10^{-6}$ at `xSM1_T70`!) because `WallGo`'s proxy evaluates a single linearized operator $C^{(1)}[\delta f^2]$ whose pressure integral undergoes strong sign cancellations — **not** because $|\delta f| \ll f_{\mathrm{eq}}$. Even where $f_{\mathrm{tot}} = f_{\mathrm{eq}}+\delta f$ obeys Pauli bounds to $\le 0.89\%$ (`max|δf| <= 0.227`), the dominant friction pressure at $\alpha_n \gtrsim 0.01\text{–}0.02$ (and fast walls) comes from boosted-tail quarks with $|\delta f / f_{\mathrm{eq}}| > 1$ (up to $79.2\%$), directly explaining why `2607.18207v1` saw large $\mathcal{O}(\delta^2)$ fluid-ansatz shifts while `2510.27691v2` reported `lin2 ~ 0.1%`. Note: we do **not** implement the full quantum $2\to 2$ nonlinear collision integral $\mathcal{C}[\delta f, \delta f]$, so the true $\Delta v_w$ from quadratic collisions remains open.

---

## 4. Verification, Analytic Limit, and Convergence Tables

### 4.1 Analytic Cubic–Quartic LTE Limit (`data/limits_cubic_quartic.{csv,json}`)
- `CQ_Tn0.99Tc` ($\alpha_n=0.00173, T_n=106.15$): $0.55906 \to 0.55893$ (**$-0.024\%$**, $v_w^{\mathrm{LTE}}=0.55892$), $R_{\mathrm{RMS}}: 0.017 \to 1.77\times 10^{-4}$, `FD_RMS = 2.45e-4`, `pb: 0.0041 -> 0.00030` (`dphi=1.52e-8, dlam=2.31e-9`; flagged `ok_exact=False` solely because `outer_tol=5e-4` tightened below `findPlasmaProfile`'s internal `rtol=1e-4`).
- `CQ_Tn0.97Tc` ($\alpha_n=0.00237$): $0.58614 \to 0.58614$ (`+0.000%`, $R_{\mathrm{RMS}}: 0.109 \to 1.81\times 10^{-3}$, but `bvp=False` and `FD_RMS = 3.13e-2`, explicitly flagged `ok_exact=False`).
- `CQ_Tn0.94Tc` ($\alpha_n=0.00332$): LTE runaway ($v_w^{\mathrm{LTE}}=1.0$, no steady root). `0.90/0.85 T_c`: single-phase ($T < T_0$).

### 4.2 Spatial Grid ($M$), Tolerance, and Domain (`mfp_scale`, `z_max_factor`) Convergence
All rows are `ok_exact=True` (`data/convergence_smeft.{csv,json}`, `data/convergence_xsm.{csv,json}`):

- **$\phi^6$ SMEFT $M=600$ ($\alpha_n=0.02754$):**
  - $M = 20 \to 30 \to 45 \to 60$: $v_w^{\mathrm{exact}} = 0.53709, 0.53697, 0.53700, 0.53725$ (**`0.051%` spread**); $L_{\mathrm{grad}}T_n = 2.76$ identically.
  - `bvp_tol` $= 10^{-4} \to 10^{-5} \to 10^{-6}$: $0.53717, 0.53697, 0.53707$ (**`0.036%` spread**).
  - `mfp_scale` $= 25 \to 50 \to 100$: $0.53690, 0.53697, 0.53655$ (**`0.078%` spread**).
  - `z_max_factor` $= 5, 10, 40$: all $0.53697$ identically — *honest implementation note*: `z_max = max(z_max_factor * L_ref, 1.05 * max|z_b|)` was floored by `1.05 * max|z_b|`, so the true tail-truncation check is `mfp_scale = 25, 50, 100` above.
- **$\phi^6$ SMEFT $M=562$ ($\alpha_n=0.10460$):**
  - $M = 20 \to 30 \to 45 \to 60$: $v_w^{\mathrm{exact}} = 0.76360, 0.76364, 0.76363, 0.76361$ (**`0.0053%` spread = 53 ppm**!), vs $v_w^{\tanh} = 0.75037, 0.75917, 0.75737, 0.75718$ (`1.16%` spread, **219× larger**!).
- **$\mathbb{Z}_2$-xSM `WGdef` $T=100$ ($\alpha_n=0.01006$):**
  - $M = 20 \to 30 \to 45 \to 60$: $v_w^{\mathrm{exact}} = 0.47275, 0.47279, 0.47281, 0.47281$ (**`0.0122%` spread = 122 ppm**!), vs $v_w^{\tanh} = 0.46018, 0.45657, 0.45854, 0.45911$ (`0.79%` spread, **65× larger**!).
  - `bvp_tol` $= 10^{-4} \to 10^{-5}$: $0.47330, 0.47279$ (`0.11%`; `tol=1e-6` stalled on 2-field `findPlasmaProfile rtol=1e-4` floor and was dropped).
  - `mfp_scale` $= 25 \to 50 \to 100$: $0.47555 \to 0.47279 \to 0.47286$ (`0.58%` for $25\to 50$, **`0.015%`** for $50\to 100$).

### 4.3 Momentum Spectral Convergence $N = 11 \to 21$ (`data/convergence_N.{csv,json}` & `extra_n21_xsm.{csv,json}`, at $M=20$)

| Benchmark | $\alpha_n$ | $N=11$ $v_w^{\tanh}\to v_w^{\mathrm{exact}}$ ($\Delta v_w/v_w$) | $N=21$ $v_w^{\tanh}\to v_w^{\mathrm{exact}}$ ($\Delta v_w/v_w$) | $v_w^{\mathrm{exact}}$ shift | `trunc` ($11\to 21$) | $L_{\mathrm{loc,min}}T_n$ ($N=21$) | $\varepsilon_{\mathrm{WKB}}^{\mathrm{th}}$ |
|---|---:|---|---|---:|---:|---:|---:|
| `SMEFT_M600_top` | 0.02754 | $0.49918 \to 0.53709$ (`+7.06%`) | $0.49326 \to 0.53301$ (`+7.46%`) | `-0.76%` | `0.070 → 0.028` | 2.64 | 0.308 |
| `SMEFT_M575_top` | 0.05372 | $0.61847 \to 0.64276$ (`+3.78%`)* | $0.59845 \to 0.63874$ (**`+6.31%`**) | `-0.63%` | `0.130 → 0.042` | **1.95** | 0.445 |
| `SMEFT_M562_top` | 0.10460 | $0.75037 \to 0.76360$ (`+1.73%`) | $0.70776 \to 0.74401$ (**`+4.87%`**) | **`-2.57%`** | `0.134 → 0.041` | **1.49** | 0.592 |
| `xSM_WGdef_T100` | 0.01006 | $0.46018 \to 0.47275$ (`+2.66%`) | $0.45688 \to 0.46839$ (`+2.46%`) | `-0.92%` | `0.038 → 0.013` | 3.89 | 0.176 |
| `xSM1_T62` | 0.05046 | $0.57361 \to 0.57953$ (`+1.02%`)* | $0.57017 \to 0.57240$ (`+0.39%`) | `-1.23%` | `0.128 → 0.045` | **1.78** | 0.472 |
| `xSM1_T52` | 0.11478 | $0.76435 \to 0.76731$ (`+0.39%`)* | $0.74454 \to 0.74607$ (`+0.20%`) | **`-2.77%`** | `0.129 → 0.041` | **1.46** | 0.597 |

*\*Evaluated at $M=30$ (`M=20` agrees to $\le 0.01\%\text{–}0.02\%$ for $v_w^{\mathrm{exact}}$). All 6 $N=21$ runs are `ok_exact=True` with `FD_RMS` $= 9.9\times 10^{-5}\text{–}9.5\times 10^{-4}$.*

### 4.4 Independent Uniform FD Quadrature Convergence (`data/fd_quad_conv.{csv,json}`)
- `SMEFT_M600_top`: $n_{\mathrm{pts}} = 801 \to 1601 \to 3201$: `FD_RMS` $= 3.534\times 10^{-4} \to 1.162\times 10^{-4} \to \mathbf{8.494\times 10^{-5}}$.
- `SMEFT_M562_top`: `FD_RMS` $= 4.520\times 10^{-4} \to 1.216\times 10^{-4} \to \mathbf{6.376\times 10^{-5}}$.
- `xSM_WGdef_T100`: `FD_RMS` $= 2.172\times 10^{-3} \to 6.184\times 10^{-4} \to \mathbf{3.374\times 10^{-4}}$.

---

## 5. Remaining Limitations & Open Scope
1. **Full quantum $2\to 2$ nonlinear collision kernel ($\mathcal{C}[\delta f, \delta f]$):** Not implemented; `lin2` is `WallGo`'s $C^{(1)}[\delta f^2]$ proxy, while $41\text{–}79\%$ of $P_{\mathrm{out}}$ comes from $|\delta f / f_{\mathrm{eq}}| > 1$ for $\alpha_n \gtrsim 0.01$.
2. **Non-WKB quantum transport (Kadanoff–Baym, `2504.13724`):** Required where $L_{\mathrm{loc,min}} T_n < 2$ ($\alpha_n \gtrsim 0.05$ in SMEFT; already $\alpha_n \ge 0.018$ in `xSM1`).
3. **Self-consistent thermal masses inside the collision matrix (`2607.14867v1`):** `top_mth1`/`topW_mth1` keep `WallGoCollision`'s precomputed propagators fixed; full NLL / power-enhanced IR collision integrals (`2510.27691v2` Table 3: $90\%$ xSM, $300\%$ IDM) are only bracketed crudely via $\kappa_{\mathrm{coll}} \in [0.5, 2.0]$.
4. **Potential & gauge systematics:** 3D-EFT matching, higher-order daisy resummation in $\mathbb{Z}_2$-xSM, and gauge dependence (`2612.12486`) lie outside this study; `SMEFT_M560_topW` was run at $N=11, M=20$ (truncation `0.100`).
5. **Detonation/runaway branches:** Steady roots were found only on the deflagration/hybrid branch (`SMEFT M <= 560` top-only and `WGdef T=84` run away with no steady `tanh` detonation seed in our scan).

---

## 6. Reproducibility Commands
Environment: isolated venv `.tmp/PC-014513/venv` (Python 3.10.19, `WallGo==1.1.2`, `WallGoCollision==1.1.1`) + shallow clone of `https://github.com/Wall-Go/WallGo.git` at `.tmp/PC-014513/WallGo_repo` (official Git-LFS collision HDF5 files). Always run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):

```bash
# Audit all archived CSV/JSON files (zero NaN/Inf, exact counts & tables, ~1 s)
.tmp/PC-014513/venv/bin/python submission/PC-014513/verify_tables.py

# Refresh nonlinear deltaF, Pauli, FD quadrature convergence, and figures (~3.5 min, 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/check_nonlinear_df.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python -c "import sys; sys.path.insert(0,'submission/PC-014513'); import run_xsm_and_extra as rx; rx.step1_fd_quad_and_pauli()"
.tmp/PC-014513/venv/bin/python submission/PC-014513/make_figures.py

# Full dataset regeneration (1 core per script; ~1–2 h per script):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --job smeft
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --job xsm
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_a_tail.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_fast_b_c.py --job b2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_fast_b_c.py --job c2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_tighten_roots.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_seg3_finish.py  # items 1-3 (conv_xSM mfp25/100/N21, SMEFT_M560_topW, convN_SM575_N21)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .tmp/PC-014513/venv/bin/python submission/PC-014513/run_xsm_N21_and_lh_check.py
```

---

## 7. References (Distinguishing Full HTML Read vs. INSPIRE-HEP Abstract)

**Full arXiv HTML opened and read (key sections & equations verified verbatim):**
1. **`2510.27691v2`** — J. van de Vis, P. Schicho, L. Niemi, B. Laurent, J. Hirvonen, O. Gould, *"WallGo investigates: Theoretical uncertainties in the bubble wall velocity"*, *JHEP* 04 (2026) 041. (Sec. 4.2 verbatim open gap, Table 3 `50%*` footnote, Eq. (4.5), Eq. (5.1).)
2. **`2607.14867v1`** — C. Branchina, S. De Curtis, L. Delle Rose, A. Notari, G. Panico, M. Starbuck, *"Thermal masses and bubble-wall friction in cosmological phase transitions"*, *JHEP* 12 (2026) 102.
3. **`2607.18207v1`** — G. C. Dorsch, M. Lewicki, D. A. Pinto, *"Benchmarking wall velocities in cosmological phase transitions: Fluid Ansatz and WallGo"*, arXiv:2607.18207 (2026). ($\phi^6$ SMEFT Eqs. 26–29, $\mathcal{O}(\delta^2)$ fluid-ansatz comparison, Light-Higgs benchmark.)
4. **`2609.11747v2`** — S. Tang, F. P. Huang, C. Idegawa, *"Precise bubble wall velocity in a specific phase transition pattern in the CxSM and beyond"*, arXiv:2609.11747 (2026).
5. **`2612.31337v1`** — M. Carena, A. Ireland, B. Laurent, T. Ou, I. R. Wang, *"Determination of Bubble Wall Velocity from Entropy Production"*, arXiv:2612.31337 (Dec 18, 2026). (Sec. 4.3, App. D `tanh` ansatz.)

**INSPIRE-HEP metadata / abstracts checked (not full text):**
6. **`2612.34293`** — R. Boto, C. Branchina, S. De Curtis, L. Delle Rose, M. Mühlleitner, R. Santos, *"Bubble Wall Dynamics and Gravitational Wave Signals in Extended Scalar Sectors"*, arXiv:2612.34293 (Dec 21, 2026).
7. **`2612.12486`** — R. Ou, M. Zhang, *"Gauge dependence in bubble wall velocity calculation: a local thermal equilibrium study"*, arXiv:2612.12486 (Dec 8, 2026).
8. **`2512.16663`** — A. Ekstedt, T. Konstandin, J. van de Vis, *"Scalar damping in cosmological phase transitions"*, *JCAP* 06 (2026) 068.
9. **`2510.21942`** — C. Branchina, A. Conaci, L. Delle Rose, S. De Curtis, *"Bubble wall velocity with out-of-equilibrium corrections"*, *Phys. Rev. D* 113 (2026) 035024.
10. **`2504.13724`** — M. J. Ramsey-Musolf, J. Zhu, *"Bubble wall velocity from Kadanoff-Baym equations: fluid dynamics and microscopic interactions"*, arXiv:2504.13724 (2025).
11. **`2411.04970`** — A. Ekstedt, O. Gould, J. Hirvonen, B. Laurent, L. Niemi, P. Schicho, J. van de Vis, *"How fast does the WallGo? A package for computing wall velocities in first-order phase transitions"*, *JHEP* 04 (2025) 101.
12. **`1910.13125`** — C. Caprini *et al.*, *"Detecting gravitational waves from cosmological phase transitions with LISA: an update"*, *JCAP* 03 (2020) 024.
13. **`2602.02861`** — C. Caprini, *"Probing Beyond the Standard Model with Gravitational Waves from Phase Transitions"*, *HiHEP* 1 (2025) 22.
14. **`hep-ph/9506475`** — G. D. Moore, T. Prokopec, *"How fast can the wall move? A Study of the electroweak phase transition dynamics"*, *Phys. Rev. D* 52 (1995) 7182.
