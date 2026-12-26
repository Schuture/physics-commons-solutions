# Linear Coupling Between the Kinetic Electron Magnetothermal Instability (eMTI) and Heat-Flux-Driven Whistlers (WHFI)

**Problem ID:** `PC-001768`  
**Verdict:** `partial` (rigorous linear stratified Vlasov–Maxwell dispersion theory, exact high-frequency identity verified, benchmarks, overlap map, resonant coupling discovery, polarization, quasilinear heat-flux feedback, and convergence; nonlinear 2D3V/3D3V stratified EM-PIC saturation remains open).

---

## 1. Executive Summary

We construct, audit, and solve the unapproximated linear stratified Vlasov–Maxwell dispersion tensor (`stratified_vlasov.py`) in electron units ($\rho_e = v_{{\rm th}e}/\Omega_e$, $\Omega_e = eB_0/m_e c$, $v_{{\rm th}e} = \sqrt{2T_e/m_e}$) retaining:
- finite $\omega/\Omega_e$, finite $k_\parallel\rho_e$ and $k_\perp\rho_e$, and arbitrary cyclotron harmonics $|n|\le N_e$ (and $|n|\le N_i$ for magnetized ions, plus an exact $\sum_n \Gamma_n(\alpha_i)=1$ stratified closure for fast $k_\perp\rho_i\gg 1$ scans);
- gravity $\mathbf{g}=-g\hat{\mathbf{e}}_z$, self-consistent ambipolar $\mathbf{E}_0$, diamagnetic and $\nabla T$ drifts, and wavevector obliquity $\psi = \tan^{-1}(k_z/k_y)$;
- exact zero-current parallel heat-flux equilibria $F_{0e}(\mathcal{Z}_e,\mathcal{E}_e,v_x)$ built from exact constants of motion — both the analytic Krook model $h_K = \epsilon_q x_\parallel(x^2-5/2)$ (including $\partial_{\mathcal{Z}_e}(h_K F_M)$ and optional $\nabla\epsilon_q$) and a Galilean-exact two-population core–strahl Maxwellian equilibrium — **with the exact non-resonant $\sigma_{xy}^{\rm nr}, \sigma_{yx}^{\rm nr}, \sigma_{yy}^{\rm nr}$ terms ensuring the exact high-frequency identity $\tilde{\mathbf{D}}_{eq}(\omega\to\infty)\equiv \mathbf{0}$**.

*(Post-audit correction note: independent audit by `verify-wave1` caught a non-resonant tensor sign flip / missing $yx$ term in an earlier draft that violated $\tilde{\mathbf{D}}_{eq}(\omega\to\infty)\equiv \mathbf{0}$ and produced a spurious electrostatic instability. That bug is completely fixed here, verified by permanent regression test `Exp 4-0` to $1.46\times 10^{-10}\text{--}9.58\times 10^{-9}$, and all affected results, tables, and figures were regenerated cleanly.)*

### Headline Quantitative Findings

1. **Exact Benchmarks & Regression Verification (`Exp 1`, `Exp 4-0`):**
   - **High-frequency identity:** $\max|\tilde{\mathbf{D}}_{eq}(\omega=10^4+10i)| = 1.69\times 10^{-10}$ (Krook full, $\psi=0$), $1.46\times 10^{-10}$ ($\psi=30^\circ$, $r=1.5$), $3.60\times 10^{-9}$ (Krook no-`q_grad`), $9.58\times 10^{-9}$ / $8.31\times 10^{-9}$ (`core_strahl`, $N_e=10$, $\psi=0/30^\circ$); electrostatic $\beta_e=10^{-3}$ $\chi_{eq}(0.01+0.015i) = +0.00330366 + 0.02157648i$ matches direct Vlasov quadrature to 6 digits.
   - **Xu & Kunz (2016, `arXiv:1608.05316`) Eq. (103) / Fig. 6 slice** ($\beta_i=10^4, H/L_T=1/3, k_\parallel H=5, L_T=3\times 10^4\rho_e$): full magnetized Vlasov ($N_e=4, N_i=7\text{--}180$) matches gyrokinetic Eq. (103) to **`0.50%–1.52%`** across all 13 points spanning MTI $\to$ ion-FLR $\to$ eMTI $\to$ electron-FLR.
   - **Komarov et al. (2018, `arXiv:1711.11462`) unstratified WHFI** ($L_T=\infty$): universal threshold $\epsilon_q\beta_e \approx 0.55$ across $\beta_e\in\{20, 100, 1000\}$, $P_{\rm RH}(B)=+1.000\to+0.741$ ($\theta=0\to 60^\circ$), and negative quasilinear feedback $\dot{q}_\parallel^{\rm QL}=-6.264\times 10^{-3}$ ($\beta_e=100, \epsilon_q\beta_e=2$).
   - **Quasilinear energy conservation:** `energy_cons_err` $= 3.5\times 10^{-15}\text{--}9.3\times 10^{-13}$ across parallel WHFI, oblique WHFI, eMTI, `no_qg`, `dln_epsq_ratio`, `psi=30°`, and full coupled modes.

2. **Parameter-Space Scale & Frequency Overlap Map (`Exp 2`):**
   - Wavenumber overlap ($k_{\parallel,\max}^{\rm eMTI}\sim k_{\parallel,\max}^{\rm WHFI}$) occurs along $\sqrt{\beta_e}\,\rho_e/L_T \sim 0.3\text{--}0.8$ (bulk ICM $\sim 10^{-14}$ is cleanly decoupled; sharp fronts/PIC boxes above Davies+26 $\eta_{\rm HWI}=\beta_e\rho_e/L_T=1$ overlap).
   - Along $\sqrt{\beta_e}/L_T = 0.5$, $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$ rises from `0.353` ($\beta_e=25$) to `1.264` (`100`), `3.103` (`400`), `3.520` (`1600`), `7.415` (`6400`), and `15.115` (`25600`), fitting $\propto \beta_e^{0.42}$ for $\beta_e\ge 100$ (steeper than naive $\beta_e^{0.25}$).
   - Along $+k_\parallel$ only (`Exp 2`, 62 clean points with $\text{enh\_same}<10$), coupling is modest (`0.544–1.457`, median `0.988`; global ratio `0.47–0.80`). Strong resonant synergy requires matching the **sign of $k_\parallel$ and helicity** (`Exp 3`).

3. **Helicity-Matched Resonant Whistler–eMTI Synergy & $\pm k_\parallel$ Symmetry Breaking (`Exp 3`):**
   - For $q_\parallel > 0$ ($\epsilon_q > 0$), **pure eMTI** is symmetric under $k_\parallel\to -k_\parallel$ and its high-$k_\parallel$ branch ($k_\parallel\rho_e\gtrsim 0.5$) is **left-hand / electron-diamagnetic** with $\operatorname{Re}(\omega)<0$ and $P_{\rm RH}(B)\approx -0.55\text{ to }-0.91$.
   - The heat-flux-driven whistler at **`-k_par`** propagates with **matching $\operatorname{Re}(\omega)<0$ and $P_{\rm RH}(B)\approx -1.00$** (the same physical right-hand whistler wrt $-\hat{\mathbf{e}}_x$!), while at **`+k_par`** it has opposite $\operatorname{Re}(\omega)>0, P_{\rm RH}=+1.00$.
   - **Constructive resonance at $k_\parallel q_\parallel < 0$ vs destructive suppression at $k_\parallel q_\parallel > 0$:**
     - At flagship `C2` ($\beta_e=100, L_T=25, \epsilon_q\beta_e=2$), **`(-0.70, 0.25)`**: `eMTI-only` $= 8.19\times 10^{-4}$ ($\omega_r=-2.57\times 10^{-3}, P_{\rm RH}=-0.91$), `WHFI-only` $= 1.40\times 10^{-3}$ ($\omega_r=-4.03\times 10^{-3}, P_{\rm RH}=-1.00$), **`coupled_full` $= 3.055\times 10^{-3}$** ($\omega_r=-2.65\times 10^{-3}, P_{\rm RH}=-0.95$) — **`3.73×` faster than `eMTI-only`, `2.18×` faster than `WHFI-only`, and `1.38×` faster than their sum (`2.22e-3`)!** At `(-0.70, 0.50)`, `coupled_full` reaches `4.494e-3` (`2.15×` vs `eMTI`, `6.88×` vs `WHFI`). At the exact opposite `(+0.70, 0.25)` and `(+0.70, 0.50)`, **the unstable mode is completely stabilized (`0`)**.
     - Exact parity verified to machine precision: `(-0.70, +0.02)` $\equiv$ `(+0.70, -0.02)` $= (-2.646458\times 10^{-3}, +3.055064\times 10^{-3})$ and `(+0.30, +0.02)` $\equiv$ `(-0.30, -0.02)` $= (+2.334622\times 10^{-3}, +1.220711\times 10^{-3})$.
     - At low $k_\parallel$ ($0.15\text{--}0.30$, $\operatorname{Re}(\omega)>0$), the asymmetry gently reverses: `+kp` is enhanced by `+12%–+19%` (`(0.30, 0.50)`: `1.027e-3 -> 1.221e-3`) and `-kp` is suppressed by `-13%–-18%` (`8.463e-4`).
   - **4-way ablations across the sub-gyroradius band ($|k_\parallel|, k_y\le 0.8$):**
     - `C1` ($40,15$), `C2` ($100,25$), `C3` ($1000,80$) at $\epsilon_q\beta_e=2$: peak **`synergy_vs_max = 1.63×, 1.88×, 1.50×`** (already `1.10×, 1.12×, 1.33×` at $\epsilon_q\beta_e=0.5$, **below** the unstratified WHFI threshold!).
     - Decoupled control **`U0`** ($100, 300$, $\sqrt{\beta_e}/L_T=0.033$): **`coupled_full` collapses identically to `WHFI-only` (`syn_max = 1.00`)** for $\epsilon_q\beta_e=1,2,4$ (`1.608e-3` vs `1.609e-3`, `P_RH=-1.00, B_par=0.00`).
     - **Critical role of $\partial_{\mathcal{Z}_e}(h_K F_M)$ (`include_q_grad`):** omitting this stratification cross-term (`coupled_no_qgrad`) **overpredicts** peak growth by **`2.2×–5.7×`** at `C1`/`C2` (and even `2.15×` in decoupled `U0`: `3.466e-3` vs `1.608e-3`), while vanishing to `0.5%` at larger $L_T=80\rho_e$ (`C3`, $\epsilon_q\beta_e=0.5$).
   - **Quasilinear heat-flux feedback (`Exp 3-1`, `3-2`, `Exp 4-4`):**
     - At `C2` $\epsilon_q\beta_e=2$, the resonant `-k_par` peak `(-0.75, 0.80)` gives $\dot{q}_\parallel^{\rm QL} = -1.672\times 10^{-2}$ per $|\delta B/B_0|^2$ (`2.7×` stronger negative feedback than unstratified WHFI peak `-6.264e-3`, and opposite in sign to $+k_\parallel$ `eMTI-only`'s `+1.369e-2`).
     - At fixed `(-0.70, 0.25)`, the coupled mode yields $\dot{q}_\parallel^{\rm QL} = -1.3270\times 10^{-2}$ (`from_max = -8.135e-4`, `from_hf = -1.2456e-2`, `e_err = 2.07e-13`), **`2.16×` more negative** than unstratified `WHFI-only` (`-6.149e-3`, where `from_max = +6.714e-3` partially cancels `from_hf = -1.2862e-2`).
   - **Oblique $k_z H$ persistence (`Exp 3-5`):** At `C2` `(-0.70, 0.25)`, `eMTI-only` shuts off by $k_z H=5$ (`6.2e-6`), while the resonant coupled mode remains strongly unstable at **`k_z H = 5.0` (`1.884e-3`, `62%` of $k_z=0$)** before cutting off by $k_z H = 10$ (`2.2e-5`).
   - **Core–strahl ablation (`Exp 3-6`):** An exact two-temperature core–strahl equilibrium ($n_s=0.1, T_s/T_c=2.0, u_s=0.25, q/q_{\rm fs}=0.071$) shows the same helicity-matched `-k_par` boost at `(-0.70, 0.25)` (`3.145e-3, P_RH=-0.97`) vs `(+0.70, 0.25)` (`8.43e-4, P_RH=+0.92`; `3.73×` asymmetry). At `(+0.30, 0.50)`, however, a **$\beta_e$-independent two-temperature drift mode** already operates even at $u_s=0$ (`q=0`, $\gamma=6.361\times 10^{-3}$ at $\beta_e=100$, `5.978e-3` at $\beta_e=10$, `6.000e-3` at $\beta_e=1$) due to the relative $\mathbf{E}_0\times\mathbf{B}_0$ vs diamagnetic drift $u_{y,a}=(T_a-1)v_{de}$ between core and strahl (`zero net j_y`); thus our clean single-component `Krook` model provides the unconfounded eMTI–WHFI headline.

---

## 2. Governing Equations & Audit-Verified Implementation (`stratified_vlasov.py`)

In electron dimensionless units ($m_e=1, v_{{\rm th}e}=\sqrt{2T_e/m_e}=1, \Omega_e=1, \rho_e=1$, $\tilde{\mathbf{D}}=(\rho_e^2/v_A^2)\mathbf{D}$ with $\beta_e=8\pi n_e T_e/B_0^2$):
$$\tilde{\mathbf{D}}(\omega,\mathbf{k}) = (k^2\mathbf{I}-\mathbf{k}\mathbf{k}) - \frac{\beta_e(1+\tau_i)}{2HL_T}\hat{\mathbf{e}}_y\hat{\mathbf{e}}_y + \tilde{\mathbf{D}}_e^{\rm res} + \tilde{\mathbf{D}}_e^{\rm nr} + \tilde{\mathbf{D}}_i + \tilde{\mathbf{D}}_{\rm disp}.$$
Here $L_T^{-1} = -{\rm d}\ln T/{\rm d}z$, $H^{-1}=-{\rm d}\ln P/{\rm d}z$ (default $H/L_T=1/3$), $\omega_{Te}=-k_y/(2L_T)$, $\omega_{Pe}=-k_y/(2H)$, $v_{de}=-1/(2H)$, and $q_\parallel/q_{\rm fs} = \frac{5}{4}\epsilon_q$ where $q_{\rm fs}=n_e T_e v_{{\rm th}e}$.

For any zero-current equilibrium $F_{0e}(\mathcal{Z}_e,\mathcal{E}_e,v_x)$ carrying explicit $v_x$ dependence, the linearized Vlasov equation (Xu & Kunz 2016 Eqs. 38–40a) yields **both** a $\partial_{\mathcal{Z}_e} F_{0e}$ non-resonant current (column $y$) and a $\partial_{v_x} F_{0e}|_{\mathcal{Z}_e,\mathcal{E}_e}$ non-resonant current (column $x$). Defining the energy-skewed heat-flux moment
$$\chi_e \equiv \frac{1}{n_e}\int {\rm d}^3v\,\frac{v_\parallel}{v_{{\rm th}e}}\left(-T_e\frac{\partial F_{0e}}{\partial \mathcal{E}_e}\right) = \begin{cases}-\frac{1}{2}\epsilon_q & \text{(Krook)}\\ \frac{n_c u_c}{T_c} + \frac{n_s u_s}{T_s} & \text{(core–strahl)}\end{cases},$$
exact cancellation of $\tilde{\mathbf{D}}_e^{\rm res}(\omega\to\infty)$ requires:
1. **Krook (`dispersion_components`):** $\tilde{D}_{eq}^{\rm nr}[0,1] = \tilde{D}_{eq}^{\rm nr}[1,0] = -\beta_e\chi_e/H = +\frac{1}{2}\beta_e\epsilon_q/H$ (applied whenever stratified with $\epsilon_q\ne 0$, including `include_q_grad=False`).
2. **Core–strahl:** uniform $\mathbf{E}_0\times\mathbf{B}_0$ drift $v_{da}/v_{{\rm th},a} = v_{de}/\sqrt{T_a}$, $\tilde{D}_{cs}^{\rm nr}[0,1] = \tilde{D}_{cs}^{\rm nr}[1,0] = -\beta_e\chi_e/H$, and $\tilde{D}_{cs}^{\rm nr}[1,1] = -2\beta_e v_{de}^2(n_c/T_c + n_s/T_s - 1)$, plus $-2\beta_e n_a u_a^2/T_a$ in $[0,0]$.
3. **Ion stratified closure (`boltzmann` / `unmagnetized_kinetic`):** $\tilde{D}_i[1,1] \mathrel{+}= (2\beta_e/\tau_i)[(\omega_{Pi}-\omega_{Ti})\omega + \omega_{Pi}\omega_{Ti}]/k_y^2$, recovering $\sum_{n=-\infty}^\infty \Gamma_n(\alpha_i)=1$ identically.
4. **Quasilinear rates (`ql_heat_flux_rate`):** $\dot{q}_\parallel^{\rm QL} \equiv \frac{{\rm d}(q_\parallel/q_{\rm fs})}{{\rm d}(\Omega_e t)} / |\delta B/B_0|^2$, including the matching `+inv_LT` sign on `fac_b` and the non-resonant `I_Kperp += c_even * (-1) * (2 v_de E_y^*)` term matching $\tilde{D}_{nr}[1,0]$ and electron buoyancy $\tilde{D}_{{\rm buoy},e}[1,1]$.

---

## 3. Benchmarks & Regression Tests (`Exp 1`, `Exp 4-0`, `Exp 4-1`)

- **Xu & Kunz (2016) Eq. (103) / Fig. 6 (`fig1(a)`):** All 13 points ($\beta_i=10^4, k_\parallel H=5, H/L_T=1/3, L_T=3\times 10^4\rho_e$) match to **`0.50%–1.52%`**: e.g., $k_y\rho_i=0.21$ (`(-0.0385,+0.8664)` vs `(-0.0377,+0.8707)`), $k_y\rho_e=0.50$ (`(+2.3400,+0.9616)` vs `(+2.3533,+0.9852)`), $k_y\rho_e=1.10$ (`(+14.2161,+1.5267)` vs `(+14.3279,+1.7129)`). `UK+closure` matches `Full` to `0.03%–0.22%` for $k_y\rho_e\ge 0.50$. High-mass-ratio Fig. 7 check ($\mu=183600$): `0.88%` at $k_y\rho_e=0.7$.
- **Unstratified WHFI (`fig1(b,c)`):** Universal threshold $\epsilon_q\beta_e\approx 0.55$ ($\beta_e=100$: $\beta_e\gamma_{\max}/\Omega_e = -0.0118, +0.0032, +0.0377, +0.1609, +0.4668$ at $\epsilon_q\beta_e=0.3, 0.6, 1, 2, 4$; $\beta_e=1000$: `+0.0356, +0.4732` at `1, 4`). Oblique ($\beta_e=100, \epsilon_q\beta_e=4$): $\theta=0^\circ\to 60^\circ$, $P_{\rm RH}=+1.000\to+0.741$, $|\delta B_\parallel|/|\delta B|=0\to 0.585$, $\dot{q}_\parallel^{\rm QL}=-1.442\times 10^{-2}\to -3.633\times 10^{-3}$ (`e_err = 7.5e-15–1.1e-13`).
  *(Note: `Exp 1b` `core_strahl` automated seed check for $u_s=0.4\text{--}0.8$ missed the narrow whistler seed; `Exp 3-6` uses explicit seeds and converges to `sv ~ 1e-16`.)*
- **Overlap-zone ion closure (`Exp 1c`, $\beta_e=100, L_T=25, \epsilon_q=0.02$):** At $\psi=0^\circ$: `(0.15, 0.35)` `UK+closure = (+0.00244, +0.00179)` vs `Full(N_i=65) = (+0.00247, +0.00164)` (`5.05%`); `(0.30, 0.50)` `UK+closure = (+0.00233, +0.00122)` vs `Full(N_i=90) = (+0.00248, +0.00100)` (`9.98%`). Direct seeded check at $\psi=30^\circ$: `(0.15, 0.35)` `(+0.00187,+0.00149)` vs `(+0.00189,+0.00137)`; `(0.30, 0.50)` `(+0.00158,+0.00080)` vs `(+0.00179,+0.00053)`. *(The automated `find_unstable_roots` grid in `Exp 1c` missed the narrow $\psi=30^\circ$ and `(0.50,0.40)` roots, landing near zero.)*
- **Equilibrium Vlasov residual (`Exp 4-1`):** `1.71e-10`; Krook moments at $\epsilon_q=0.04$: $\delta n=-1.73\times 10^{-18}$, $u_x=-6.16\times 10^{-16}$, $\delta P_{zz}=-2.60\times 10^{-18}$, $q_\parallel/q_{\rm fs}=0.050000$ (exact).
- **High-frequency regression (`Exp 4-0`):** All 5 cases pass `< 1e-7`: `Krook_full_psi0` `1.69e-10` (`xy,yx: 7.85e-13`), `Krook_full_psi30_r15` `1.46e-10`, `Krook_no_qg_psi0` `3.60e-9`, `CS_psi0_Ne10` `9.58e-9`, `CS_psi30_Ne10` `8.31e-9`.

---

## 4. Overlap Map & Coupled Regime (`Exp 2`, `fig2`)

The 8×8 $(\beta_e, L_T/\rho_e)$ grid ($\beta_e\in[10, 10^4], L_T/\rho_e\in[10, 10^3]$) maps both $k_{\parallel,\max}^{\rm eMTI}/k_{\parallel,\max}^{\rm WHFI}$ and $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$:
- Scale overlap sits along $\sqrt{\beta_e}\rho_e/L_T \sim 0.3\text{--}0.8$ (bulk ICM $\beta_e\sim 100, L_T/\rho_e\sim 10^{15}\implies\sim 10^{-14}$ is decoupled; sharp fronts/PIC boxes above Davies+26 $\eta_{\rm HWI}=1$ overlap).
- Along $\sqrt{\beta_e}/L_T=0.5$ (`fig2(c)`):

| $\beta_e$ | $L_T/\rho_e$ | $\eta_{\rm HWI}$ | $\gamma_{\rm eMTI}^*/\Omega_e$ | $\omega_{r,\rm WHFI}^*/\Omega_e$ | $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$ | $/ \beta_e^{0.25}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 10 | 2.5 | `5.248e-3` | `1.487e-2` | `0.353` | `0.158` |
| 100 | 20 | 5.0 | `4.938e-3` | `3.906e-3` | `1.264` | `0.400` |
| 400 | 40 | 10.0 | `3.051e-3` | `9.831e-4` | `3.103` | `0.694` |
| 1600 | 80 | 20.0 | `8.661e-4` | `2.461e-4` | `3.520` | `0.556` |
| 6400 | 160 | 40.0 | `4.563e-4` | `6.154e-5` | `7.415` | `0.829` |
| 25600 | 320 | 80.0 | `2.326e-4` | `1.539e-5` | `15.115` | `1.195` |

Fit for $\beta_e\ge 100$: $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^* \propto \beta_e^{0.42}$. On the $+k_\parallel$-only grid of `Exp 2` (62 points with `enh_same < 10`), `enh_same` spans `0.544–1.457` (median `0.988`); note one isolated outlier `(10000, 1000)` has `enh_same=49.4` purely from a tiny near-marginal `eMTI-only` denominator (`1.07e-6` vs `5.29e-5`).

---

## 5. True Coupled Physics: 4-Way Ablations, $\pm k_\parallel$ Resonance & QL Feedback (`Exp 3`, `fig3`–`fig4`)

### 5.1 4-Way Ablations (`|k_par|, k_y <= 0.8`)

| Case ($\beta_e, L_T, \sqrt{\beta_e}/L_T$) | $\epsilon_q\beta_e$ | `eMTI-only` | `WHFI-only` | `C_noQ` | **`C_full`** ($k_\parallel^*, k_y^*$) | **`syn_max`** | $P_{\rm RH}$ | $B_\parallel/B$ | $\dot{q}_\parallel^{\rm QL}$ | `e_err` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C1` ($40, 15, 0.42$) | 2.0 | `2.730e-3` | `4.034e-3` | `3.751e-2` | **`6.584e-3`** (`-0.75, 0.50`) | **`1.63×`** | `-0.92` | `0.35` | `-3.575e-2` | `2.9e-13` |
| `C2` ($100, 25, 0.40$) | 0.0 | `2.746e-3` | `0` | `2.746e-3` | `2.746e-3` (`+0.50, 0.80`) | `1.00×` | `-0.55` | `0.48` | `+1.369e-2` | `5.2e-13` |
| `C2` ($100, 25, 0.40$) | 0.5 | `2.746e-3` | `0` | `5.782e-3` | **`3.081e-3`** (`-0.75, 0.80`) | **`1.12×`** | `-0.83` | `0.49` | `-1.238e-2` | `2.3e-13` |
| `C2` ($100, 25, 0.40$) | 1.0 | `2.746e-3` | `1.790e-4` | `8.758e-3` | **`3.779e-3`** (`-0.75, 0.80`) | **`1.38×`** | `-0.83` | `0.49` | `-1.382e-2` | `1.6e-13` |
| `C2` ($100, 25, 0.40$) | 2.0 | `2.746e-3` | `1.585e-3` | `1.641e-2` | **`5.163e-3`** (`-0.75, 0.80`) | **`1.88×`** | `-0.84` | `0.50` | `-1.672e-2` | `1.2e-13` |
| `C2` ($100, 25, 0.40$) | 4.0 | `2.746e-3` | `4.537e-3` | `1.919e-2` | **`7.883e-3`** (`-0.75, 0.80`) | **`1.74×`** | `-0.86` | `0.51` | `-2.251e-2` | `7.0e-14` |
| `C3` ($1000, 80, 0.40$) | 0.5 | `1.416e-3` | `4.103e-6` | `1.868e-3` | **`1.878e-3`** (`-0.75, 0.80`) | **`1.33×`** | `-0.89` | `0.53` | `-3.582e-3` | — |
| `C3` ($1000, 80, 0.40$) | 2.0 | `1.416e-3` | `1.569e-4` | `2.470e-3` | **`2.123e-3`** (`-0.75, 0.80`) | **`1.50×`** | `-0.89` | `0.53` | `-3.986e-3` | `7.6e-15` |
| `U0` ($100, 300, 0.03$) | 2.0 | `1.600e-6` | `1.609e-3` | `3.466e-3` | **`1.608e-3`** (`-0.70, 0.00`) | **`1.00×`** | `-1.00` | `0.00` | `-6.267e-3` | `1.1e-13` |

*(Note: `U0` is a crucial control — `coupled_full` recovers unstratified `WHFI-only` to `0.08%`, while omitting $\partial_{\mathcal{Z}_e}(h_K F_M)$ (`C_noQ`) spuriously inflates `U0` by `2.15×`, `C2` by `3.18×`, and `C1` by `5.70×`. In `C2`, `syn_sum = gamma_full / (gamma_eMTI + gamma_WHFI)` is `1.12, 1.29, 1.19, 1.08` for $\epsilon_q\beta_e = 0.5, 1, 2, 4$ — genuinely super-additive!)*

### 5.2 $\pm k_\parallel$ Helicity-Matched Resonance (`C2`, $\epsilon_q\beta_e=2$)

| $(|k_\parallel|, k_y)$ | `eMTI-only` ($\omega_r, P_{\rm RH}$) | `WHFI` ($-k_\parallel$) | `coupled` ($+k_\parallel$) | **`coupled` ($-k_\parallel$)** | `(-/+)` | $\dot{q}_\parallel^{\rm QL}(-k_\parallel)$ |
|---|---:|---:|---:|---:|---:|---:|
| `(0.15, 0.50)` | `1.946e-3` (`+5.70e-3, -0.06`) | `0` | **`2.180e-3`** | `1.698e-3` | `0.78×` | `-1.189e-2` |
| `(0.30, 0.50)` | `1.027e-3` (`+3.06e-3, -0.05`) | `0` | **`1.221e-3`** | `8.463e-4` | `0.69×` | `-5.616e-3` |
| `(0.50, 0.50)` | `1.650e-3` (`-1.95e-3, -0.63`) | `7.17e-5` (`-3.61e-3, -0.91`) | `7.555e-4` | **`2.509e-3`** | **`3.32×`** | `-1.662e-2` |
| `(0.70, 0.25)` | `8.191e-4` (`-2.57e-3, -0.91`) | `1.402e-3` (`-4.03e-3, -1.00`) | **damped (`0`)** | **`3.055e-3`** | **$\infty$** | **`-1.327e-2`** |
| `(0.70, 0.50)` | `2.090e-3` (`-2.77e-3, -0.89`) | `6.531e-4` (`-4.42e-3, -0.97`) | **damped (`0`)** | **`4.494e-3`** | **$\infty$** | **`-1.707e-2`** |

In the 2D `(-0.85..+0.85)` map (`fig3`), `eMTI-only` peaks at `3.444e-3` `(-0.55, 0.85)` (symmetric with `+0.55`), `WHFI-only` at `1.609e-3` `(-0.70, 0.00)`, and `coupled_full` at **`5.543e-3` `(-0.70, 0.85)`** (`1.61×` over `eMTI` map peak, `3.44×` over `WHFI` map peak).

At `(-0.70, 0.25)`, decomposition of $\dot{q}_\parallel^{\rm QL}$ shows why the resonant mode cools the heat flux more than twice as efficiently per unit $|\delta B/B_0|^2$:
- `WHFI-only`: `-6.149e-3` (`from_max = +6.714e-3`, `from_hf = -1.2862e-2`, `e_err = 9.73e-14`)
- `coupled_full`: **`-1.3270e-2`** (`from_max = -8.135e-4`, `from_hf = -1.2456e-2`, `e_err = 2.07e-13`) — the Maxwellian response switches sign from opposing to reinforcing the heat-flux relaxation!

### 5.3 Oblique $k_z H$ & Core–Strahl Controls

- **Local-WKB $k_z H$ (`C2`, $\epsilon_q\beta_e=2$):** At `(-0.70, 0.25)`, `eMTI-only` drops from `8.191e-4` ($k_z H=0$) to `3.414e-4` ($3$), `6.2e-6` ($5$), whereas `coupled_full` holds `3.055e-3` ($0$), `2.914e-3` ($2$), `2.714e-3` ($3$), **`1.884e-3` ($5$, $\psi=67.4^\circ$)**, shutting off at $k_z H=10$ (`2.2e-5`). At `(+0.30, 0.50)`, both decay by $k_z H=3$ (`0` and `4.2e-5`).
- **Core–strahl (`Exp 3-6`, `fig4(c)`):** At `(-0.70, 0.25)` vs `(+0.70, 0.25)` ($n_s=0.1, T_s/T_c=2.0, u_s=0.25, q/q_{\rm fs}=0.071$), the same helicity-matched asymmetry appears: `3.145e-3` (`P_RH=-0.97`) vs `8.432e-4` (`P_RH=+0.92`, **`3.73×`**), converged to `3.30e-3` with `magnetized_full` (`N_i=60`). At `(+0.30, 0.50)`, `CS` gives `5.257e-3` (`b=100`), `3.985e-3` (`b=40`), `5.448e-3` (`b=400`), damped at `b=10` (`-6.2e-4`) and `b=1` (`-1.08e-3`), and `4.87e-4` unstratified — **however**, setting $u_s=0$ (`q=0`, pure two-temperature $T_s/T_c=2.0$) exposes a separate $\beta_e$-independent drift mode (`6.361e-3` at `b=100`, `5.978e-3` at `b=10`, `6.000e-3` at `b=1`, `N_i=100: 5.862e-3`, `max|D_eq(1e4)|=1.35e-9`) driven by the relative $\mathbf{E}_0\times\mathbf{B}_0$ vs diamagnetic drift $u_{y,a}=(T_a-1)v_{de}$ between core and strahl (`zero net j_y`). Matched single-component `Krook` ($\epsilon_q=0.0568$) at `(+0.30, 0.50)` gives `1.660e-3` (`full`), `3.366e-3` (`no_qg`).

---

## 6. Convergence & Robustness (`Exp 4`, `C2`, `kp=-0.70, ky=0.25`)

- **Electron harmonics $N_e$:** `N_e=0`: `rel=9.47e-1`; `1`: `3.94e-2`; `2`: `6.29e-4`; `4`: `2.68e-8`; `8` & `12`: `3.87e-16` (`(-2.646458e-3, +3.055064e-3)`).
- **Ion harmonics $N_i$ (`magnetized_full`) vs closures:** `N_i=5`: `(-1.452e-3, +2.370e-3)`; `10`: `(-3.765e-3, +2.913e-3)`; `20`: `(-3.313e-3, +3.066e-3)`; `40`: `(-3.260599e-3, +3.100203e-3)`; `60, 80, 120`: **`(-3.260596e-3, +3.100206e-3)`** (7-digit exact!). `UK+closure` gives `(-2.646e-3, +3.055e-3)` (**`1.45%` error in growth rate**, `13.7%` in complex $\omega$ due to $\omega_r$ shift); `Boltz+closure` gives `(-2.590e-3, +3.168e-3)` (`2.20%` in $\gamma$, `15.0%` in $|\Delta\omega|/|\omega|$).
- **Quasilinear Gauss–Laguerre $N_u$:** `N_u=16, 24, 32, 48, 64` all return **`dq = -1.32698829e-02`** (9 digits identical!), `e_err = 3.51e-15` to `2.08e-13`.
- **eMTI $k$-grid refinement (`beta_e=100, L_T=25`):** `(9×5): 1.972e-3`, `(15×9): 2.176e-3`, `(21×13): 2.965e-3`, `(27×17): 2.783e-3` (single-seed sensitivity near $\omega_r\approx 0$; multi-seed `Exp 3-3` map finds `3.444e-3` at `(-0.55, 0.85)`).
- **Robustness (`C2, eb=2, (-0.70, 0.25)`):** $H/L_T = 0.20, 0.33, 0.50 \implies \gamma = 2.737, 3.055, 3.189\times 10^{-3}$; $\tau_i = 0.5, 1.0, 2.0 \implies 3.017, 3.055, 3.091\times 10^{-3}$ (`±1.2%`); `dln_epsq_ratio` $= -1, 0, +2 \implies 3.098, 3.055, 2.969\times 10^{-3}$ (`±2.8%`); displacement current $v_{{\rm th}e}/c = 0, 0.1, 0.2 \implies$ identical to 5 digits (`3.05506e-3`).

---

## 7. Opened Primary References & Search Summary

- Xu, R. & Kunz, M. W. (2016), *J. Plasma Phys.* **82**, 905820507 (`https://arxiv.org/abs/1608.05316`) — Eqs. (17), (24–26), (36–40a), (46–55), (101–114), (120–132), Figs. 6–7.
- Komarov, S., Schekochihin, A. A., Churazov, E. & Spitkovsky, A. (2018), *J. Plasma Phys.* **84**, 905840305 (`https://arxiv.org/abs/1711.11462`) — §§2.2–2.5, WHFI threshold and oblique dispersion.
- Perrone, L. M., Berlok, T. & Pfrommer, C. (2025), (`https://arxiv.org/abs/2402.06718`) — fluid MTI with scale-separated whistler heat-flux closure.
- Davies, M. et al. (2026), (`https://arxiv.org/abs/2607.11761`) — §4.1–4.2, Eq. (31), $\eta_{\rm HWI}=\beta_e\rho_e/L_T$ boundary.
- Searches performed (up through 2026) found no prior linear stratified Vlasov–Maxwell calculation coupling kinetic eMTI and heat-flux-driven whistlers.

---

## 8. Limitations & Open Work

- No self-consistent 2D3V/3D3V nonlinear stratified EM-PIC simulation is performed; nonlinear saturation, competition between resonant $-k_\parallel$ cooling and low-$k_\parallel$ $+k_\parallel$ heat-flux feedback, and the saturated turbulent $q_\parallel$ remain open.
- Finite-orbit $\mathcal{O}((\rho_e/H)^2)$ corrections (`W_{n,s}` in Xu & Kunz Eq. 54 and the $\mathcal{O}(v_{de}^2)$ $yy$ piece in `D_emax`/`D_ion`) are omitted at reduced scale separation ($L_T/\rho_e = 15\text{--}25$).
- `UK+closure` agrees with converged `magnetized_full` (`N_i=120`) to `1.45%` in growth rate (`13.7%` in complex $\omega$ due to $\omega_r$ shift) at `C2 (-0.70, 0.25)` and `5.1%–10.0%` at `(+0.15,0.35)/(+0.30,0.50)`.
