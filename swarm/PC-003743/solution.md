# PC-003743: In-Medium Mode Mixing and Spacelike Spectral Structure Near the QCD Critical Endpoint

## Executive Summary & Direct Answers

We analyze the coupled 1-loop RPA $\mathcal{CK}$-symmetric inverse propagator $\Gamma^{(2)}_{ij}(p_0,\mathbf{p})$ and its exact analytic continuation $ip_0 \to \omega + i0^+$ (no Padé approximation) in the **2+1-flavor Polyakov–quark–meson–vector (PQMV)** model (Cao `2504.18874` parameters, Haar-bounded logarithmic Polyakov potential plus `rtw_6`/`rtw_3` checks) in the canonical field basis $(\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$, cross-validated against the **2-flavor PQM/PQMV** (`2308.16244`) and **2-flavor QM/QMV** (`2510.06712`) models.

Direct answers to every clause of PC-003743 within this 1-loop RPA effective-model framework:

1. **How baryon-density and Polyakov-loop mixing shift the moaton and finite-momentum instability:**
   - **Repulsive density mixing ($\sigma_l\text{–}\omega_0$, purely imaginary off-diagonal $\Gamma^{(2)}_{\sigma_l\omega_0}$)** raises $\Gamma_{\rm eff}(0,0)$ strongly (stabilizing the homogeneous state and moving the CEP to larger $\mu_B$, lower $T$), while the quark loop $B_{S0}(0,|\mathbf{p}|)$ falls off with $|\mathbf{p}|$, so fluctuation mixing contributes **strictly negatively** to $Z^\perp_{\rm eff} = \partial_{\mathbf{p}^2}\mathrm{Re}\,\lambda_{\rm soft}(0,\mathbf{p})\big|_0$. Adding a Proca kinetic term $p^2\omega_0^2$ lowers $Z_5^\perp$ by an additional $-0.011$ to $-0.016$.
   - **Attractive Polyakov mixing ($\sigma_l\text{–}A_0^{3,8}$, $\Gamma^{(2)}_{\sigma_l A_0^3}$ real in Euclidean space)** lowers $\Gamma_{\rm eff}(0,0)$ and contributes **positively** to $Z^\perp_{\rm eff}$, opposing the moat. Increasing $g_s$ stiffens $A_0^{3,8}$ in the canonical basis ($H_{A_0 A_0} \propto g_s^2$) and decouples this positive shift, so at $g_s = 1.954$ ($\alpha_s = 0.304$) repulsive $\omega_0$ mixing dominates in 2+1f PQMV ($h_\omega=2.0, \delta T=0.5$ MeV above the exact CEP $(86.79, 793.69)$ MeV: $Z_u^\perp=+0.524 \to Z_3^\perp=+0.502 \to Z_4^\perp=+0.537 \to Z_5^\perp=+0.499$, or $+0.484$ with Proca $\omega_0$).
   - **Mean-field suppression vs. fluctuation-induced moat & preemption:** At fixed $(T,\mu_B)$, repulsive $\omega_0$ shifts $\bar\mu = \mu_B/3 - G_V n_q$, increasing $m_l$ and **strongly suppressing the moat** (2+1f PQMV, $T=60, \mu_B=1000$ MeV: $Z_5^\perp = -0.099, p_M=160$ MeV at $h_\omega=0 \to -0.053, p_M=110$ at $h_\omega=1.0 \to +0.059, p_M=0$ at $h_\omega=2.0$). Conversely, at fixed equilibrium in 2f QMV ($h=7.5, m_\sigma=480$ MeV), fluctuation mixing alone **induces a moat from an unmixed non-moat state** ($Z_u^\perp > 0 \to Z_m^\perp < 0$): e.g. at $h_\omega=2.5, T=18, \mu_B=1050$ MeV (unique global minimum), $Z_u^\perp=+0.128\,(p_M=0) \to Z_m^\perp=-0.018\,(p_M=50\text{ MeV}, d_M=0.0007)$, and at $T=6, \mu_B=1050$ MeV (global minimum on the chirally restored side of the first-order transition), $Z_u^\perp=+0.139 \to Z_m^\perp=-0.030\,(p_M=70\text{ MeV})$.
   - **Finite-momentum instability preemption:** At physical scalar masses ($m_{f_0}\in\{400, 475, 550\}$ MeV in 2+1f PQMV, where $Z_5^\perp\in[+0.392, +1.001]$ at $\delta T=0$ and $[+0.333, +1.009]$ at $\delta T=0.5$ MeV across all CEPs studied; and $m_\sigma=480$ MeV in 2f QMV for $h_\omega\in[0,2.5]$, where $Z_m^\perp\in[+0.197,+0.335]$ at $\delta T=0.5$ MeV), **every homogeneous CEP lies outside the moat ($Z^\perp > 0$) and is stable against finite-$|\mathbf{p}|$ preemption**. By contrast, increasing $m_\sigma$ in 2f QMV ($h=7.5, h_\omega=1.0$) reveals three regimes: (i) for $m_\sigma=665$ MeV, the exact CEP $(25.58, 1057.62)$ MeV remains **stably reachable without preemption** ($Z_m^\perp(\text{CEP})=+0.013>0$, $\min\lambda_{\min}\ge +0.05\text{ MeV}^2$ for all $\delta T\ge 0.002$ MeV) yet sits directly adjacent to the moat ($Z_m^\perp<0$ for $\delta T\ge 0.01$ MeV); (ii) at **$m_\sigma=680$ MeV** (CEP $(21.94, 1070.38)$ MeV), **repulsive $\omega_0$ mixing alone flips a stable unmixed CEP ($Z_u^\perp=+0.025>0$) into a finite-$|\mathbf{p}|$-preempted moat-CEP ($Z_m^\perp=-0.039<0, \lambda_{\min}=-131\text{ MeV}^2$)**; and (iii) at $m_\sigma=700$ MeV (putative CEP $(14.58, 1087.93)$ MeV), both unmixed and mixed states are preempted, with $T_{\rm inst} = 15.41$ MeV ($\lambda_{\rm soft}(0,0)=+6090\text{ MeV}^2$, $\lambda_{\rm soft}(0, p_M=220\text{ MeV}) = 0$).

2. **Double spacelike peaks ($0 < \omega < |\mathbf{p}|$) and visibility in the $\sigma$-channel:**
   - **Near every stably reachable homogeneous CEP ($Z^\perp_{\rm CEP} > 0$) — both 2+1f PQMV ($g_m=5.756, m_{f_0}=475$ MeV, $h_\omega\in[0,2.0]$) and 2f QMV ($h=7.5, m_\sigma=480$ MeV, $h_\omega\in[0,2.5]$): No.** Because $Z^\perp > 0$ at the CEP, there is no moaton mode near the endpoint. Instead, the spacelike spectrum exhibits a **single softening critical ridge** running all the way toward the origin $(\omega, |\mathbf{p}|)\to(0,0)$ along a nearly constant phase velocity $\omega_{\max}(|\mathbf{p}|)/|\mathbf{p}| \propto \lambda_0$, with no isolated 2D peak at finite $(\omega, |\mathbf{p}|)$. At the corrected 2+1f PQMV CEPs ($\delta T = 0.5$ MeV), the fixed-$|\mathbf{p}|$ maximum $\max_\omega \rho(\omega, |\mathbf{p}|)$ plateaus as $|\mathbf{p}|\to 0$ with phase velocity $\omega_{\max}/|\mathbf{p}| \to 0.112, 0.109, 0.086$ (vs. $0.339, 0.305, 0.195$ unmixed) and mixing enhancement **4.0–4.4×** at low $|\mathbf{p}| \le 30$ MeV across $h_\omega=0.0, 1.0, 2.0$ (e.g., at $|\mathbf{p}|=8$ MeV: $\rho_{\sigma_l\sigma_l}^{\max} = 1.27\times10^{-5}, 1.47\times10^{-5}, 2.44\times10^{-5}\text{ MeV}^{-2}$ vs. unmixed $3.09\times10^{-6}, 3.55\times10^{-6}, 5.87\times10^{-6}\text{ MeV}^{-2}$). Deep inside the 2+1f moat ($T=60, \mu_B=1000$ MeV), there is a **single** moaton peak at $(165, 375)$ MeV ($h_\omega=0$) or $(159, 360)$ MeV ($h_\omega=1.0$).
   - **2f QMV ($h=7.5, m_\sigma=480$ MeV) crossover moat point $(h_\omega=2.5, T=18, \mu_B=1100$ MeV): Not critical + moaton peaks.** Although the fixed-$\omega$ slice has two maxima (e.g. at $\omega=27$ MeV: $p_1 \approx 35.8\text{–}36.0$ MeV, $p_2 \approx 239\text{–}242$ MeV, dip $9.1\text{–}11.2\%$), the low-$|\mathbf{p}|$ maximum tracks $|\mathbf{p}| \approx \omega/0.75$ across $\omega = 3\text{–}70$ MeV ($p_1 = 4.2, 18.7, 35.8, 66.0, 90.8$ MeV in `herm_crit0`) with nearly constant height ($2.78\text{–}2.53\times10^{-6}\text{ MeV}^{-2}$), tracking the baryon-density Landau-damping peak ($\omega/|\mathbf{p}| \approx 0.77\text{–}0.82$). Moreover, $(18, 1100)$ MeV is a crossover point $60$ MeV above the true CEP $(11.21, 1039.70)$ MeV; moving toward the CEP removes the moat and collapses the slice to a single softening critical ridge.
   - **Approaching an endpoint adjacent to or inside a moat in 2f QMV ($h=7.5, m_\sigma=665\text{–}700$ MeV, $h_\omega=1.0$, `vs_msbar_o4`): Yes, in low-$\omega$ fixed-$\omega$ slices, with explicit caveats.**
     - **Stably reachable CEP adjacent to the moat ($m_\sigma=665$ MeV, CEP $(25.58, 1057.62)$ MeV, zero preemption):** Approaching the stable CEP from $T=40.0$ down to $T=26.2$ MeV ($\omega=0.5$ MeV) and $T=25.7$ MeV ($\delta T=0.12$ MeV, $\omega=0.05$ MeV), the low-$|\mathbf{p}|$ peak **grows 19.8×** ($3.14\times10^{-6}\to 6.23\times10^{-5}\text{ MeV}^{-2}$) and its **velocity drops 42×** ($0.256 \to 0.0061$), coexisting with the softening moaton peak ($p_2=242 \to 119$ MeV, dips $4.4\text{–}9.6\%$ in `herm_crit0`/`sigma_l`, up to $4.1\%$ in $\rho_{n_B n_B}$) before the moat vanishes smoothly at $\delta T\lesssim 0.008$ MeV.
     - **Preempted moat-CEP ($m_\sigma=700$ MeV, putative CEP $(14.58, 1087.93)$ MeV, $T_{\rm inst}=15.41$ MeV):** Approaching $T_{\rm inst}$ ($T = 30.0 \to 22.0 \to 18.0 \to 16.2 \to 15.6$ MeV at $\mu_B = 1087.93$ MeV), fixed-$\omega$ slices ($\omega = 0.1\text{–}5$ MeV) exhibit two deeply separated peaks in `biorth_crit0`, `herm_crit0`, `sigma_l`, and $\rho_{n_B n_B}$: at $\omega = 0.5$ MeV, the low-$|\mathbf{p}|$ critical peak **grows 6.4×** (`herm_crit0`: $4.05\times10^{-6} \to 2.57\times10^{-5}\text{ MeV}^{-2}$) while its **phase velocity falls 13.2×** ($\omega/p_1 = 0.185 \to 0.014$), cleanly separated from the softening moaton peak at $p_2 = 277.7 \to 225.5$ MeV (valley dip up to **60.8%** at $T=18.0, \omega=0.5$ MeV and **74.0%** at $T=15.6, \omega=0.1$ MeV; compared to $3\text{–}15\%$ at $h_\omega=0$).
     - **Caveats:** (i) both regimes require $m_\sigma = 665\text{–}700$ MeV (heavier than the physical $f_0(500)$ band); (ii) the low-$|\mathbf{p}|$ peak is the cross-section of a softening critical ridge running into $(0,0)$ rather than an isolated 2D peak, and fixed-$|\mathbf{p}|$ slices remain single-peaked; (iii) the double peak holds in `vs_msbar_o4`/`msbar` and is absent in shallower-moat `cao_vac` and chiral-breaking `vs_msbar`/`cutoff3d`.

**Verdict calibration (`partial`):** We solve 2+1f PQMV and 2f QM/QMV/PQMV effective models in 1-loop RPA rather than full nonperturbative fRG-QCD (`2412.15949`, `2510.06712`). Within these models, all physical-mass homogeneous CEPs ($m_{f_0}\in\{400,475,550\}$ MeV in 2+1f PQMV; $m_\sigma=480$ MeV in 2f QMV) lie outside the moat ($Z^\perp > 0$) and show only a single softening critical ridge, while genuine critical-ridge + moaton double peaks appear in low-$\omega$ slices of 2f QMV only at heavier $m_\sigma = 665\text{–}700$ MeV (either approaching a stably reachable CEP adjacent to the moat at $m_\sigma=665$ MeV, or approaching a finite-$|\mathbf{p}|$-preempted moat-CEP at $m_\sigma=700$ MeV).

---

## 1. Model, Conventions, and Reproduction

### 1.1 2+1-Flavor PQMV Action & $\mathcal{CK}$-Symmetric Basis

In canonical fields $\phi = (\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$ with $\hat\sigma_l = 2\sigma_l$, $\hat\sigma_s = \sqrt{2}\sigma_s$, $A_0^{3,8} = a_{3,8}/g_s$, and quark masses $m_l = \tfrac{1}{2} g_m \hat\sigma_l$, $m_s = \tfrac{1}{\sqrt{2}} g_m \hat\sigma_s$ (kinetic term $\tfrac{1}{2}(\partial\hat\sigma_l)^2 + \tfrac{1}{2}(\partial\hat\sigma_s)^2$, Cao `2504.18874` Table 1 parameters with $m_{f_0(500)} = 475$ MeV: $m_\phi=452$ MeV, $h_1=-3.58$, $h_2=46.5$, $\kappa=4810$ MeV, $c_l=121^3\text{ MeV}^3$, $c_s=378^3\text{ MeV}^3$, $g_m=5.756$; also checked $m_{f_0}=400, 550$ MeV):
- **Effective potential:** $\Omega = V_{\rm tree}(\hat\sigma_l,\hat\sigma_s) + U(\Phi,\bar\Phi; T, T_0(\mu_B)) - \tfrac{1}{2}m_\omega^2 \omega_{0,\rm im}^2 + 2\Omega_q(m_l,\bar\mu) + \Omega_q(m_s,\bar\mu)$, with $\bar\mu = \mu_B/3 - h_\omega \omega_{0,\rm im}$ ($G_V = h_\omega^2/m_\omega^2$, $m_\omega=782$ MeV). Thermal momentum integrals use $n_k = 256$ Gauss–Legendre nodes (`make_k_quad(300.0, 256)`, relative accuracy $\le 1.5\times10^{-11}$ down to $T=6$ MeV and $\le 3\times10^{-14}$ for $T\ge 18$ MeV).
- **Polyakov potential:** Roessner–Ratti–Weise logarithmic Haar-bounded potential (`pot='log'`, keeping $0 < \Phi < \bar\Phi < 1$ strictly inside the SU(3) Haar domain everywhere) with `sww` $T_0(\mu_B)$, compared against polynomial `rtw_6` (`2504.18874`) and `rtw_3` (`2308.16244`). All extrema are genuine saddle points (minimum in $\hat\sigma_l, \hat\sigma_s, a_3$; maximum in $a_{8,\rm im}, \omega_{0,\rm im}$).
- **Exact parametric CEP location:** Near a chiral CEP, $\hat\sigma_l(T)$ becomes steep or multi-valued, so naive $T$-sweeps can jump across narrow spinodals or stall on poorly converged roots. In [pqmv_lib.py](file://pqmv_lib.py) (`solve_at_hsl`) and [static_analysis.py](file://static_analysis.py) (`find_cep_precise`), we instead fix $\hat\sigma_l$ and $\mu_B$ and solve the gap equations for $(T, \hat\sigma_s, \Phi, \bar\Phi[, \omega_{0,\rm im}])$, yielding a single-valued smooth curve $T(\hat\sigma_l; \mu_B)$. Bisecting $\mu_B$ where $\min_{\hat\sigma_l}\lambda_{\rm soft}(\hat\sigma_l;\mu_B) = 0$ locates every 2+1f CEP to $|\lambda_{\rm soft}(0,0)| \le 2\times10^{-4}\text{ MeV}^2$, independently verified by fine ($\Delta T = 0.02$ MeV) forward/backward $T$-sweeps. Similarly, for 2f QM/QMV ([check_ry_moat_cep.py](file://check_ry_moat_cep.py), `find_cep_exact_2f_qmv`), solving $\mu_B(\sigma; T)$ locates every CEP without hysteresis artifacts, and `check_global_min_2f` verifies global thermodynamic stability across $\sigma\in[1,94]$ MeV.
- **1-loop quark bubbles & exact analytic continuation:** Implemented in [polarization.py](file://polarization.py) via exact Matsubara summation, closed-form angular integration, exact Sokhotski–Plemelj $\epsilon = 0^+$ limit (and finite $\epsilon > 0$ convergence checks), and composite Gauss–Legendre panels split at all kinematic branch points and $k_F$.
- **Minkowski conversion & projections:** With $A_0^E = i A_0^M$, $D_{\rm phys} = D_{E\to M} = \mathrm{diag}(1,1,i,i,i)$ and $\Gamma^{(2),R}_M = D_{\rm phys}\Gamma^{(2)}_E D_{\rm phys}$. We evaluate biorthogonal c-product projections (`biorth_crit0`, `biorth_critp`), positive-definite Hermitian Minkowski projection `herm_crit0` ($\tfrac{1}{\pi}\mathrm{Im}[u_0^\dagger G_M^R u_0]$, full 5-component unit $u_0$), mixed $\sigma_l\sigma_l$, nested truncations (`unmix_sl`, `density_3x3`, `poly_4x4`), unmixed $\pi^0$, and the exact baryon-number correlator
  $$G_{n_B n_B}^R(\omega,\mathbf{p}) = \frac{1}{9}\left[\chi_0 + v_\mu^T G_E^R(\omega,\mathbf{p}) v_\mu\right],\quad v_\mu = \left(2h_l B_{S0}^{(1)},\, h_s B_{S0}^{(1)},\, -ih_\omega\chi_0,\, -ig_s\chi_3,\, -ig_s\chi_8\right)^T.$$
- **Vacuum renormalization schemes:** Lorentz-invariant O(4)/chiral-symmetric vacuum-subtracted $\overline{\text{MS}}$ (`vs_msbar_o4`, dynamical $q_E^2$ extension of `2510.06712` Eq. (27)), `cao_vac` (`2504.18874` Eqs. (39)–(40)), unsubtracted `msbar` (used for timelike checks above $2m_0$), chiral-breaking per-channel `vs_msbar`, sharp 3D cutoff `cutoff3d` ($\Lambda = 650\text{–}2000$ MeV, raw and Ward-identity-restored), and `none` (thermal only). `_B_00_vac` uses the exact closed-form 1-loop expression.

### 1.2 Reproduction Commands (1 CPU Core, Self-Contained)

Run inside this directory (`run_benchmarks_static.py` recomputes all CEPs from scratch and writes both `static_results.json` and `static_final.json`):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_benchmarks_static.py   # ~5.4 min -> static_results.json, static_final.json
python3 run_final_spectra.py       # ~8.5 min -> final_spectra.json, final_grids.npz
python3 make_figures.py            # ~2 s     -> fig1..fig4 PNGs
```

---

## 2. Literature Benchmarks & Core Verifications

| Benchmark / Check | Reference Value | Our Value | Precision / Status |
|---|---|---|---|
| **2f PQMV (`2308.16244`, `rtw_3`, vac pot)** | CEP $(60.1, 906)$ MeV; $\hat{v}_3=(0.807,0.082,0.003,0.108)$; complex $\mu_B\in[230,810]$ | Exact parametric CEP $(58.11, 906.23)$ MeV (`min|ev|=0.01`, $H_{0,\sigma\sigma}=-9315$); $\hat{v}_3=(0.815,0.074,0.003,0.108)^\dagger$; complex $\mu_B\in[250,750]$ | Reproduced to $\le 0.008$ in $|\hat v_3|$ (`log` exact CEP $(61.63, 907.73)$) |
| **2f QM (`2510.06712`, $h=6.5, m_\sigma=480$)** | CEP $(30, 870)$ MeV | Exact parametric CEP $(30.62, 877.25)$ MeV (`min|ev|=5.3`) | Reproduced ($\Delta T = 0.6$ MeV, $\Delta\mu_B = 7.2$ MeV) |
| **2+1f PQMV (`2504.18874`, Table 1 vac)** | $m_\pi\approx138, m_K\approx496, m_{f_0}\in\{400,475,550\}$ | $m_\pi=138.3, m_K=496.4, m_{f_0}=\{401.0,476.2,551.1\}$ MeV | $\le 0.2\%$ |
| **5×5 quark-loop Hessian vs. $\partial^2\Omega$ FD** | Analytic consistency | Max rel. error $1.38\times 10^{-5}$ across all 15 entries | Verified |
| **Static $\chi_B = G_{n_B n_B}(0,0)$ vs. FD** | Exact thermodynamic identity | 2f QMV: $7480.0281$ vs $7480.0269$ (**$1.51\times 10^{-7}$**); 2+1f ($T_0=\text{const}$): $4736.2321$ vs $4736.2316$ (**$8.90\times 10^{-8}$**) | Verified |
| **Dynamic $G_{n_B n_B}(80,90)$ vs. 2-step Dyson** | Exact algebraic resummation | $-4585.27+6890.62i$ vs $-4585.26+6890.62i$ (**$2.14\times 10^{-7}$**) | Verified |
| **Static $(0,p\to0)$, $B_{00}(\omega,0)$, HTL, Cauchy** | Analytic limits | $B_{00}(100,10^{-4})=9.5\times 10^{-8}$; HTL rel. $1.78\times 10^{-3}$; Cauchy $z=80+10i$ rel. $4\times 10^{-7}\text{–}4\times 10^{-6}$ | Verified |

$^\dagger$Reordered from our basis $(\sigma,\omega_0,a_3,a_8) = (0.809, 0.108, 0.081, 0.003)$ to `2308.16244`'s $(\sigma,a_3,a_8,\omega_0)$.

*Note on Polyakov potentials (`rtw_6` vs `log`):* At $(T,\mu_B,h_\omega)=(130, 400, 1.0)$, polynomial `rtw_6` enters a complex-conjugate $\mathcal{CK}$ regime ($\Phi=0.595,\bar\Phi=1.193, \max|\mathrm{Im}\,\lambda|=61037.7\text{ MeV}^2$), whereas Haar-bounded `log` stays strictly real at $p=0$ ($\Phi=0.268,\bar\Phi=0.294, \max|\mathrm{Im}\,\lambda|=0$).

---

## 3. Static Mode Mixing, Exact CEPs, Moaton, and Finite-Momentum Instability

![Static mixing and moaton](fig1_static_mixing_moat.png)

### 3.1 Exact 2+1f PQMV CEPs (`m_f500=475, pot='log', T0='sww', gs=1.954, vs_msbar_o4`)

Recomputing all five 2+1f PQMV critical endpoints from scratch via single-valued parametric $\hat\sigma_l$-continuation corrects the three previously stalled crossover points ($h_\omega = 0.0, 1.0, 1.5$) and drives the soft static eigenvalue $\lambda_{\rm soft}(0,0)$ to zero at every CEP (Fig. 1a; independently verified by $\Delta T = 0.02$ MeV forward/backward $T$-sweeps showing zero hysteresis at $\mu_{B,\rm CEP}-2$ MeV, $\lambda_{\rm soft}\le 0.02\text{ MeV}^2$ at $\mu_{B,\rm CEP}$, and $10.3\text{–}12.1$ MeV first-order hysteresis at $\mu_{B,\rm CEP}+5$ MeV):

| $h_\omega$ | Exact $(T_{\rm CEP}, \mu_{B,\rm CEP})$ [MeV] | $\lambda_{\rm soft}(0,0)$ at CEP [$\text{MeV}^2$] | $\min_{\hat\sigma_l}\lambda_{\rm soft}$ at $\mu_{B,\rm CEP}\mp 2$ MeV | $Z_5^\perp$ ($\delta T=0$) | $\delta T=0.5$: $m_l$ [MeV] | $Z_u^\perp$ ($1\times1$) | $Z_3^\perp$ (dens) | $Z_4^\perp$ (Poly) | $Z_5^\perp$ (full $5\times5$) | $Z_\pi^\perp$ | $\delta T=0.5$: $\lambda_0$ vs $H_{0,\sigma\sigma}$ [$\text{MeV}^2$] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | (112.07, 618.83) | $+0.0001$ | $+246.9 / -248.3$ | **+0.792** | 104.0 | +0.730 | +0.732 | +0.741 | **+0.741** | +0.702 | 10491 vs 36274 |
| 0.5 | (110.61, 631.48) | $+0.0000$ | $+248.2 / -249.6$ | **+0.778** | 104.6 | +0.718 | +0.719 | +0.730 | **+0.727** | +0.688 | 10222 vs 35520 |
| 1.0 | (106.12, 668.28) | $+0.0000$ | $+254.5 / -256.1$ | **+0.734** | 106.6 | +0.681 | +0.677 | +0.693 | **+0.682** | +0.644 | 9401 vs 33164 |
| 1.5 | (98.30, 725.06) | $+0.0001$ | $+273.1 / -275.3$ | **+0.655** | 110.1 | +0.616 | +0.604 | +0.629 | **+0.605** | +0.568 | 8008 vs 28981 |
| 2.0 | (86.79, 793.69) | $+0.0002$ | $+316.9 / -320.3$ | **+0.543** | 115.2 | +0.524 | +0.502 | +0.537 | **+0.499** | +0.465 | 6095 vs 22820 |

Every static quantity ($T_{\rm CEP}$, $\mu_{B,\rm CEP}$, $m_l$, $\lambda_0$, $H_{0,\sigma\sigma}$, and all $Z^\perp$) is now strictly monotonic across $h_\omega \in [0, 2.0]$. At $\delta T = 5.0$ MeV, $Z_5^\perp = +0.701, +0.689, +0.651, +0.584, +0.488$. Notice the smooth sign crossover of the net mixing shift $Z_5^\perp - Z_u^\perp$ at $\delta T=0.5$ MeV: $+0.011$ ($h_\omega=0$, pure Polyakov) $\to +0.009$ ($0.5$) $\to +0.001$ ($1.0$, near-cancellation) $\to -0.011$ ($1.5$) $\to -0.025$ ($2.0$, repulsive $\omega_0$ dominates). At $h_\omega = 2.0, \delta T = 0.5$ MeV, the critical-mode eigenvector is $|\hat r_0| = (0.711, 0.110, 0.088, 0.080, 0.011)$ in $(\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$. Varying $g_s$ and enabling Proca $p^2\omega_0^2$ exposes the opposite-sign competition cleanly (Fig. 1b–c):
- $g_s = 0.5$: $Z_4^\perp=+0.605$, $Z_5^\perp = +0.676$ ($+0.665$ Proca) — Polyakov wins;
- $g_s = 1.0$: $Z_4^\perp=+0.562$, $Z_5^\perp = +0.520$ ($+0.505$ Proca) — near cancellation;
- $g_s = 1.954$: $Z_4^\perp=+0.537$, $Z_5^\perp = +0.499$ ($+0.484$ Proca) — repulsive $\omega_0$ wins;
- $g_s = 3.0$: $Z_4^\perp=+0.530$, $Z_5^\perp = +0.496$ ($+0.480$ Proca) — Polyakov decoupled.

### 3.2 Mean-Field Suppression, Mixing-Induced Moat, and Preemption in 2f QMV

- **2+1f PQMV deep moat ($T=60, \mu_B=1000$ MeV, Fig. 1d):** Increasing $h_\omega$ shifts $\bar\mu = 333.3 \to 293.5$ MeV and $m_l = 24.4 \to 38.6$ MeV, suppressing the moat monotonically: $Z_5^\perp = -0.099\,(p_M=160, d_M=0.0066)$ at $h_\omega=0 \to -0.088\,(150)$ at $0.5 \to -0.053\,(110)$ at $1.0 \to -0.001\,(20)$ at $1.5 \to +0.059\,(p_M=0)$ at $h_\omega=2.0$. Across $m_{f_0(500)} \in \{400, 475, 550\}$ MeV at $h_\omega=0$, $Z_u^\perp \approx -0.112$ is nearly invariant, while Polyakov mixing softens the moat more strongly at $m_{f_0}=400$ ($Z_5^\perp=+0.027, p_M=150, d_M=0.0013$) than at $475$ ($-0.099$) or $550$ ($-0.104$).
- **2+1f PQMV $m_{f_0(500)} \in \{400, 550\}$ MeV exact CEPs:** Across Cao's other two parameter sets (`2504.18874` Table 1), exact parametric continuation likewise finds $Z_5^\perp > 0$ at every CEP: for $m_{f_0}=400$ MeV, CEPs at $(123.01, 466.87)$ [$h_\omega=0$, $Z_5^\perp=+1.001/+1.009$ at $\delta T=0/0.5$], $(119.75, 505.34)$ [$h_\omega=1$, $+0.974/+0.975$], and $(108.71, 615.40)$ [$h_\omega=2$, $+0.874/+0.858$]; for $m_{f_0}=550$ MeV, CEPs at $(94.23, 771.89)$ [$h_\omega=0$, $+0.501/+0.430$] and $(82.59, 831.53)$ [$h_\omega=1$, $+0.392/+0.333$].
- **2f QMV with physical $m_\sigma = 480$ MeV ($h=7.5$, `vs_msbar_o4`):** Exact parametric CEPs with $n_k=256$ are $(49.49, 883.03)$ [$h_\omega=0$], $(47.72, 892.68)$ [$0.5$], $(42.52, 919.79)$ [$1.0$], $(34.24, 959.06)$ [$1.5$], $(23.48, 1002.44)$ [$2.0$], and $(11.21, 1039.70)$ MeV [$h_\omega=2.5$]. At $\delta T = 0.5$ MeV above every CEP, $Z_m^\perp \in [+0.197, +0.335] > 0$ ($Z_m^\perp = +0.255$ at $h_\omega=2.5$), so **all physical-$m_\sigma$ CEPs sit outside the moat and are stable against finite-$|\mathbf{p}|$ preemption**. Away from the CEP, repulsive $\sigma\text{–}\omega_0$ fluctuation mixing induces a moat from an unmixed non-moat state (Fig. 1e): at $h_\omega=2.5, T=18, \mu_B=1050$ MeV (unique global minimum, $m_l=180.8$), $Z_u^\perp=+0.128\,(p_M=0) \to Z_m^\perp=-0.018\,(p_M=50\text{ MeV}, d_M=0.0007)$, and at $T=6, \mu_B=1050$ MeV (global minimum on the restored side of the first-order line, $m_l=197.3$), $Z_u^\perp=+0.139 \to Z_m^\perp=-0.030\,(p_M=70\text{ MeV}, d_M=0.0030)$. In 2f PQMV ($h=7.5$, `pot='log'`, $T_0=270$), exact parametric CEPs sit at $(129.70, 855.81)$ ($h_\omega=0.0$, $Z_u=Z_m=+0.441$) and $(113.84, 904.17)$ ($h_\omega=1.0$, $Z_u=+0.399\to Z_m=+0.362$).
- **2f QMV moat-CEP & mixing-induced preemption regime ($h=7.5, m_\sigma = 600\text{–}700$ MeV, `vs_msbar_o4`, Fig. 1f):** Increasing $m_\sigma$ at $h_\omega=1.0$ moves the CEP smoothly into the moat:
  - $m_\sigma=600, 635, 650$ MeV: CEPs $(35.13, 1004.9)$, $(30.84, 1032.8)$, $(28.46, 1045.1)$ MeV; at $\delta T=0$, $Z_m^\perp > 0$ (all stably reachable), while at $\delta T=0.5$ MeV $Z_m^\perp = +0.002, -0.086, -0.123$;
  - **$m_\sigma=665$ MeV (stably reachable CEP adjacent to the moat):** Exact CEP $(25.58, 1057.62)$ MeV has $Z_u^\perp=+0.070 \to Z_m^\perp=+0.009\text{ to }+0.013 > 0$ at $\delta T=0\text{–}0.002$ MeV with $\min\lambda_{\min} = +0.05\text{ MeV}^2 > 0$ across all $\delta T \ge 0.002$ MeV (zero finite-$|\mathbf{p}|$ preemption!), while for $\delta T \ge 0.01$ MeV the steep $\sigma(T)-\sigma_{\rm CEP}\propto -(T-T_{\rm CEP})^{1/3}$ drop places the approach path inside the moat ($Z_m^\perp = -0.051$ at $\delta T=0.01$ to $-0.287$ at $T=40$ MeV);
  - **$m_\sigma=680$ MeV (pure mixing-induced CEP preemption):** Exact CEP $(21.94, 1070.38)$ MeV has **unmixed $Z_u^\perp = +0.025 > 0$ ($p_M=0$, stable unmixed CEP)** while **repulsive $\omega_0$ mixing turns $Z_m^\perp = -0.039 < 0$ ($p_M=80$ MeV, $\lambda_{\min} = -131\text{ MeV}^2$)**, directly preempting the homogeneous CEP via mixing alone;
  - $m_\sigma=700$ MeV: at $h_\omega=0.0$, putative CEP $(36.91, 1037.4)$ ($\delta T=0.5$: $Z_u^\perp = Z_m^\perp = -0.169$); at $h_\omega=1.0$, putative CEP $(14.58, 1087.93)$ ($\delta T=0$: $Z_u^\perp=-0.039 \to Z_m^\perp=-0.107, \lambda_{\min}=-976\text{ MeV}^2$), with exact **preemption temperature $T_{\rm inst} = 15.41$ MeV** ($\lambda_0 = +6090\text{ MeV}^2$, $\lambda_{\min}(p_M=220\text{ MeV}) = 0$). Above $T_{\rm inst}$ ($T = 30.0 \to 15.6$ MeV, unique global minimum at every point), both $\lambda_0$ and $\lambda_{\min}(p_M)$ soften simultaneously (Fig. 1f).

---

## 4. Real-Time Spacelike Spectra ($0 < \omega < |\mathbf{p}|$) & Double-Peak Analysis

![2D spacelike spectral maps](fig2_spacelike_2d_maps.png)
![Critical ridge, crossover audit, and moat-CEP slices](fig3_double_peak_slices.png)

### 4.1 2+1f PQMV Near Corrected CEPs: Single Critical Ridge (No Isolated Peak at $(3,30)$ MeV)

We withdraw the earlier claim of an isolated peak at $(\omega, |\mathbf{p}|)=(3, 30)$ MeV: $\omega=3$ MeV was simply the lowest frequency on the coarse overview grid. Extending the computation down to $\omega = 0.05\text{–}30$ MeV and $|\mathbf{p}| = 1\text{–}100$ MeV at the corrected CEPs (Fig. 2 col. 1 and Fig. 3a) reveals a **single critical ridge** running all the way toward $(\omega, |\mathbf{p}|)\to(0,0)$ along nearly constant phase velocity $\omega_{\max}(|\mathbf{p}|)/|\mathbf{p}|$, with height increasing monotonically as $|\mathbf{p}|\to 0$ toward the $\sim 1/(2\pi\lambda_0)$ plateau. Reporting the maximum over $\omega$ at fixed $|\mathbf{p}|$ at $\delta T = 0.5$ MeV:

| Fixed $|\mathbf{p}|$ [MeV] | $h_\omega=0.0$: $\omega_{\max}/|\mathbf{p}|$, $\rho_{\sigma_l}^{\max}$ (enh. $\sigma_l$ / biorth) | $h_\omega=1.0$: $\omega_{\max}/|\mathbf{p}|$, $\rho_{\sigma_l}^{\max}$ (enh. $\sigma_l$ / biorth) | $h_\omega=2.0$: $\omega_{\max}/|\mathbf{p}|$, $\rho_{\sigma_l}^{\max}$ (enh. $\sigma_l$ / biorth) |
|---:|---|---|---|
| 1.0 | $0.112$, $1.278\times10^{-5}$ (**4.13×** / 4.43×) | $0.109$, $1.472\times10^{-5}$ (**4.15×** / 4.37×) | $0.086$, $2.454\times10^{-5}$ (**4.17×** / 4.25×) |
| 8.0 | $0.113$, $1.272\times10^{-5}$ (**4.12×** / 4.41×) | $0.109$, $1.465\times10^{-5}$ (**4.13×** / 4.36×) | $0.086$, $2.441\times10^{-5}$ (**4.16×** / 4.23×) |
| 30.0 | $0.117$, $1.196\times10^{-5}$ (**3.93×** / 4.22×) | $0.113$, $1.377\times10^{-5}$ (**3.95×** / 4.16×) | $0.090$, $2.280\times10^{-5}$ (**3.96×** / 4.03×) |
| 60.0 | $0.132$, $1.001\times10^{-5}$ (**3.46×** / 3.71×) | $0.127$, $1.149\times10^{-5}$ (**3.47×** / 3.66×) | $0.101$, $1.871\times10^{-5}$ (**3.46×** / 3.52×) |
| 100.0 | $0.161$, $7.123\times10^{-6}$ (**2.76×** / 2.96×) | $0.156$, $8.136\times10^{-6}$ (**2.77×** / 2.92×) | $0.125$, $1.288\times10^{-5}$ (**2.74×** / 2.78×) |

At the corrected CEPs ($\delta T = 0.5$ MeV), mixing enhances the low-$|\mathbf{p}|$ critical ridge uniformly by **4.0–4.4×** across $h_\omega\in[0,2.0]$ (replacing the earlier 4–6× range, whose 6.1× value at $h_\omega=0$ came from the erroneous crossover point) and slows its phase velocity by $2.3\text{–}3.0\times$ relative to unmixed $\sigma_l$ ($\omega_{\max}/|\mathbf{p}| = 0.339, 0.305, 0.195$). Approaching the CEP ($\delta T = 5.0 \to 1.0 \to 0.5 \to 0.1$ MeV at $|\mathbf{p}|=8$ MeV), the ridge softens cleanly as expected:
- $h_\omega=0.0$ ($\lambda_0: 44194 \to 16251 \to 10491 \to 3733\text{ MeV}^2$): $\omega_{\max}/|\mathbf{p}| = 0.502 \to 0.185 \to 0.113 \to 0.036$, $\rho_{\sigma_l}^{\max} = 1.81\times10^{-6} \to 7.68\times10^{-6} \to 1.27\times10^{-5} \to 3.77\times10^{-5}\text{ MeV}^{-2}$ (enhancement $1.42\times \to 11.67\times$).
- $h_\omega=2.0$ ($\lambda_0: 26047 \to 9449 \to 6095 \to 2174\text{ MeV}^2$): $\omega_{\max}/|\mathbf{p}| = 0.463 \to 0.144 \to 0.086 \to 0.027$, $\rho_{\sigma_l}^{\max} = 4.72\times10^{-6} \to 1.54\times10^{-5} \to 2.44\times10^{-5} \to 6.93\times10^{-5}\text{ MeV}^{-2}$ (enhancement $1.55\times \to 11.41\times$).
- **Deep moat (Regime B, Fig. 2 col. 2):** At $T=60, \mu_B=1000$ MeV, all scalar channels show a **single moaton peak** at $(165, 375)$ MeV ($h_\omega=0$: $4.16\times10^{-7}\text{ MeV}^{-2}$) and $(159, 360)$ MeV ($h_\omega=1.0$: $4.81\times10^{-7}\text{ MeV}^{-2}$); likewise at $(T=45, \mu_B=1050)$ [$(171, 405)$] and $m_{f_0}=400, (50, 1000)$ [$(177, 390)$].
- **Timelike check ($\omega > |\mathbf{p}|+2$, corrected $h_\omega=2.0, \delta T=0.5$, pure `msbar`):** At $p=0$ ($2m_l=230.4$ MeV), `sigma_l` peaks at $\omega=348.6$ MeV ($6.76\times10^{-6}$) and `unmix_pi` at $\omega=282.8$ MeV ($3.63\times10^{-6}$), $\min\mathrm{eig}_3 = -4.96\times10^{-10}$; at $p=150$ ($2q_{\rm th}=274.9$ MeV), `sigma_l` peaks at $\omega=392.9$ MeV ($3.09\times10^{-7}$) and `unmix_pi` at $\omega=317.5$ MeV ($3.90\times10^{-7}$), $\min\mathrm{eig}_3 = -3.47\times10^{-10}$.

### 4.2 Reclassification of 2f QMV ($m_\sigma=480$ MeV) Crossover Moat Double Maxima

At the previously highlighted 2f QMV ($h=7.5, m_\sigma=480$ MeV, $h_\omega=2.5$) crossover moat point $(T,\mu_B) = (18, 1100)$ MeV ($m_l=103.2$ MeV, $\bar\mu=311.8$ MeV, $v_F = k_F/\bar\mu = 0.944$, $\lambda_0 = 63273\text{ MeV}^2$), auditing the low-$|\mathbf{p}|$ maximum across $\omega \in [3, 70]$ MeV (Fig. 3b) confirms that it is **not** a critical fluctuation peak:
- Across $\omega = 3, 14, 27, 50, 70$ MeV, the low-$|\mathbf{p}|$ maximum sits at $p_1 = 4.23, 18.67, 35.84, 66.01, 90.80$ MeV (`herm_crit0`), corresponding to a **fixed velocity $\omega/p_1 = 0.709, 0.750, 0.753, 0.758, 0.771$** with **nearly constant height** $2.74, 2.78, 2.75, 2.66, 2.53 \times 10^{-6}\text{ MeV}^{-2}$ (`sigma_l`: $2.47, 2.51, 2.48, 2.39, 2.28 \times 10^{-6}$, $\omega/p_1 = 0.707\text{–}0.756$), closely tracking the Landau-damping baryon-density peak ($\rho_{n_B n_B}$ at $\omega/p_1 = 0.77\text{–}0.82$).
- Furthermore, $(18, 1100)$ MeV is $60$ MeV above the true CEP $(11.21, 1039.70)$ MeV. Following the trajectory $(18, 1100) \to (18, 1070) \to (18, 1050) \to (14.0, 1039.71) \to (11.69, 1039.71)$ MeV at $\omega = 15$ MeV, the two maxima collapse immediately to a **single** softening critical ridge as the moat disappears: `(18, 1100)`: 2 maxima ($p_1=20.3, p_2=245.4$, dip $11.9\%$) $\to$ `(18, 1070)`: 1 peak ($p=43.3, v=0.346, h=3.76\times10^{-6}$) $\to$ `(18, 1050)`: 1 peak ($p=106.8, v=0.140, h=5.34\times10^{-6}$) $\to$ `(14.0, 1039.71)`: 1 peak ($p=165.5, v=0.091, h=6.79\times10^{-6}$) $\to$ `(11.69, 1039.71)`: 1 peak ($p=179.1, v=0.084, h=6.59\times10^{-6}$). The $(h_\omega=1.0, T=18, \mu_B=1000)$ point similarly exhibits a fixed-velocity Landau-damping ridge ($\omega/p_1 \approx 0.74\text{–}0.78$) far from its CEP $(42.52, 919.79)$ MeV. We therefore withdraw presenting these crossover slices as critical + moaton peaks.

### 4.3 Approaching an Endpoint Adjacent to or Inside a Moat in 2f QMV ($h=7.5, m_\sigma=665\text{–}700$ MeV, $h_\omega=1.0$)

To test whether a low-$|\mathbf{p}|$ maximum *controlled by the softening critical mode* can coexist with a distinct moaton peak when approaching an endpoint—both **with** and **without** finite-momentum preemption—we evaluate `2f QMV` ($h=7.5, h_\omega=1.0$, `vs_msbar_o4`) at $m_\sigma=665$ MeV (stably reachable CEP $(25.58, 1057.62)$ MeV adjacent to the moat) and $m_\sigma=700$ MeV (preempted moat-CEP $(14.58, 1087.93)$ MeV, $T_{\rm inst}=15.41$ MeV; unique global minimum and $\min\mathrm{eig}(-\mathrm{Im}\,G_M^{-1}) > 0$ at every point).

1. **Stably reachable CEP adjacent to the moat ($m_\sigma=665$ MeV, $\mu_B=1057.62$ MeV, zero preemption):** Approaching $T_{\rm CEP}=25.58$ MeV across $T = 40.0, 34.0, 30.0, 27.5, 26.2$ MeV ($\omega=0.5$ MeV) and down to $T=25.7$ MeV ($\delta T=0.12$ MeV, $\omega=0.05$ MeV):
   - $T=40.0$ ($\delta T=14.42, \lambda_0=45282$): $p_1=1.95$ ($v_1=0.256, h_1=3.14\times10^{-6}$), $p_2=242.2$ ($h_2=1.63\times10^{-7}$), dip **9.2%** (`herm`) / **9.6%** (`sigma_l`);
   - $T=34.0$ ($\delta T=8.42, \lambda_0=32900$): $p_1=3.22$ ($v_1=0.155, h_1=4.65\times10^{-6}$), $p_2=226.3$ ($h_2=4.09\times10^{-7}$), dip **7.5%** / **7.8%**;
   - $T=30.0$ ($\delta T=4.42, \lambda_0=22714$): $p_1=5.73$ ($v_1=0.087, h_1=7.04\times10^{-6}$), $p_2=207.3$ ($h_2=1.14\times10^{-6}$), dip **6.5%** / **6.7%**;
   - $T=27.5$ ($\delta T=1.92, \lambda_0=14107$): $p_1=11.31$ ($v_1=0.044, h_1=1.17\times10^{-5}$), $p_2=184.2$ ($h_2=3.96\times10^{-6}$), dip **6.0%** / **6.1%** (`nB_nB` 1.4%);
   - $T=26.2$ ($\delta T=0.62, \lambda_0=7314$): $p_1=27.67$ ($v_1=0.0181, h_1=2.34\times10^{-5}$), $p_2=157.4$ ($h_2=1.92\times10^{-5}$), dip **7.5%** / **7.6%** (`nB_nB` 4.1%);
   - $T=25.7$ ($\delta T=0.12, \lambda_0=2741, \omega=0.05$): $p_1=8.23$ ($v_1=0.0061, h_1=6.23\times10^{-5}$), $p_2=119.4$ ($h_2=2.19\times10^{-5}$), dip **4.4%** / **4.5%** (`nB_nB` 2.9%).
   Thus, along the approach to a **stably reachable** homogeneous CEP, the low-$|\mathbf{p}|$ critical peak height grows **19.8×** while its velocity falls **42×**, coexisting with a distinct moaton peak all the way down to $\delta T=0.12$ MeV before the moat vanishes smoothly at $\delta T\lesssim 0.008$ MeV.

2. **Preempted moat-CEP ($m_\sigma=700$ MeV, $\mu_B=1087.93$ MeV, $T_{\rm inst}=15.41$ MeV, Fig. 2 col. 3 & Fig. 3c–d):** Low-frequency fixed-$\omega$ slices ($\omega = 0.1\text{–}5$ MeV) produce even deeper separation in **every** mixed channel (`herm_crit0`, `biorth_crit0`, `sigma_l`, and $\rho_{n_B n_B}$), while fixed-$|\mathbf{p}|$ slices remain single-peaked (`n_multi_p = 0`):

| $T$ [MeV] ($\mu_B=1087.93$) | $\lambda_0$ / $\lambda_{\min}(p_M)$ [$\text{MeV}^2$] | $\omega=0.5$: $p_1$ [MeV] | $v_1 = \omega/p_1$ | $h_1$ (`herm` / `sigma_l`) [$\text{MeV}^{-2}$] | $p_2$ (moaton) [MeV] | $h_2$ (`herm` / `sigma_l`) [$\text{MeV}^{-2}$] | Valley dip (`herm` / `sigma_l` / `nB_nB`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30.0 | 37422 / 23534 ($p_M=275$) | 2.71 | **0.185** | $4.05 / 3.92\times10^{-6}$ | 277.7 | $4.73 / 4.64\times10^{-7}$ | 37.1% / 37.5% / 17.3% |
| 22.0 | 23185 / 11101 ($p_M=265$) | 5.86 | **0.085** | $6.96 / 6.73\times10^{-6}$ | 262.4 | $2.54 / 2.48\times10^{-6}$ | 52.0% / 52.3% / 41.8% |
| 18.0 | 14342 / 4717 ($p_M=245$) | 11.83 | **0.042** | $1.16 / 1.12\times10^{-5}$ | 245.8 | $1.57 / 1.53\times10^{-5}$ | **60.8% / 60.8% / 62.5%** |
| 16.2 | 9123 / 1555 ($p_M=230$) | 22.40 | **0.022** | $1.88 / 1.81\times10^{-5}$ | 231.3 | $1.06 / 1.03\times10^{-4}$ | 25.5% / 25.4% / 27.1% |
| 15.6 | 6904 / 393 ($p_M=220$) | 35.84 | **0.014** | $2.57 / 2.48\times10^{-5}$ | 225.5 | $2.38 / 2.31\times10^{-4}$ | 3.0% / 2.9% / 3.9% |
| 15.6 ($\omega=0.1$) | 6904 / 393 ($p_M=220$) | 6.06 | **0.0165** | $2.46 / 2.37\times10^{-5}$ | 222.2 | $4.04 / 3.91\times10^{-4}$ | **74.0% / 73.9% / 74.5%** |

Key physical features:
1. **Critical control of the low-$|\mathbf{p}|$ peak:** Between $T=30.0$ and $T=15.6$ MeV at $\omega=0.5$ MeV, the low-$|\mathbf{p}|$ peak height **grows 6.4×** ($4.05\times10^{-6} \to 2.57\times10^{-5}\text{ MeV}^{-2}$, obeying the critical RPA scaling $2\pi\lambda_0 h_1 \in [0.95, 1.11]$ across a $5.4\times$ drop in $\lambda_0$) while its phase velocity **falls 13.2×** ($0.185 \to 0.014$, tracking $\lambda_0$). Because $p_1 \approx \omega / v_1$ grows as $v_1$ falls, at fixed $\omega=0.5$ MeV the critical peak shifts outward toward the moaton at $T=15.6$ MeV (dip shrinks to $3.0\%$), whereas lowering $\omega$ to $0.1$ MeV restores a $74.0\%$ dip ($p_1=6.06, p_2=222.2$ MeV).
2. **Role of density mixing:** At $h_\omega = 0$ ($m_\sigma=700$, $\mu_B=1037.4$, $T=50 \to 37.5$ MeV), the same softening critical ridge + moaton structure exists in $\sigma_l\sigma_l$ but with much shallower dips ($15.3\% \to 8.8\% \to 5.4\% \to 3.2\%$ at $\omega=0.5$ MeV). Repulsive $\sigma\text{–}\omega_0$ mixing ($h_\omega=1.0$) deepens the valley to **$25.5\text{–}60.8\%$** (and $74.0\%$ at $\omega=0.1$ MeV) and imprints both peaks cleanly onto the baryon-number spectral function $\rho_{n_B n_B}$ (dip $62.5\%$ at $T=18, \omega=0.5$ MeV).
3. **Renormalization sensitivity:** At $T=18.0, \omega=0.5$ MeV, the double peak holds in `vs_msbar_o4` ($60.8\%$) and unsubtracted `msbar` ($60.1\%$, though `msbar` has already hit finite-$p$ instability at $p_M=350$), whereas it disappears ($0\%$) in `cao_vac` (whose shallower moat keeps $Z_m^\perp$ small and turns positive before $T_{\rm CEP}$) and in chiral-breaking `vs_msbar` and `cutoff3d (900 MeV)`.

---

## 5. Optical Theorem / Positivity Audit, Renormalization & Convergence

![Renormalization audit and convergence](fig4_renorm_convergence.png)

### 5.1 Positivity of the Dynamical Absorptive Matrix

With $D_{\rm phys} = \mathrm{diag}(1,1,i,i,i)$ and isolating the dynamical absorptive matrix $-\mathrm{Im}[D_{\rm phys}(\Gamma^{(2)}-H_0)D_{\rm phys}]$ (separating the static non-Hermitian $\mathcal{CK}$ entry $H_0[3,4] = +45438.0i$ at corrected $h_\omega=2.0, \delta T=0.5$):
- **2f QMV (no Polyakov loop):** **Strictly positive semidefinite across the entire spacelike domain** (`min_eig >= 2.28e-10` on the full `m_sig=700, T=18` 2D zoom grid; `>= 0.233` across all `m_sig=480, T=18, muB=1100` slices).
- **2+1f PQMV (`vs_msbar_o4`, spacelike):** The **3×3 matter subblock** $(\hat\sigma_l, \hat\sigma_s, \omega_0)$ is **strictly positive semidefinite across the entire spacelike grid** ($\min\mathrm{eig}_3 \ge 0$, and $\ge -4.96\times10^{-10}$ in timelike `msbar`). For the **full 5×5 dynamical matrix**, all 5 eigenvalues are strictly positive at low and moderate $\omega/|\mathbf{p}|$ (e.g., at corrected $h_\omega=2.0, \delta T=0.5, (\omega, p)=(50, 150)$: $\mathrm{eig}_5 = [+952.1, +8546.8, +19239.0, +34438.2, +124958.2]$, Polyakov 2×2 $[+9466.8, +19210.9]$; at $(0.72, 8)$: Polyakov 2×2 $[+3594.5, +5046.0]$). Near the light cone ($\omega/|\mathbf{p}| \to 1^-$), finite-momentum complex color chemical potentials $\mu_c = \bar\mu + i\theta_c$ induce a non-zero $\mathrm{Im}\,\Delta\Pi_{34}$ that yields a negative eigenvalue in the 5×5 Polyakov-coupled matrix while the 3×3 matter block remains $\ge 0$.

### 5.2 Renormalization & 3D Cutoff Audit (`2+1f moat T=60, muB=1000, hw=0`, Fig. 4a)

| Scheme ($\Lambda/M$ [MeV]) | $Z_{\sigma_l}^\perp$ | $Z_5^\perp$ (raw) | $Z_5^\perp$ (WT-restored) | $Z_\pi^\perp$ | $B_{00}(0,0.1)$ [$\text{MeV}^2$] |
|---|---:|---:|---:|---:|---:|
| `vs_msbar_o4` (300) | $-0.112$ ($p_M=170,d_M=0.0078$) | $-0.099$ ($p_M=160,d_M=0.0066$) | — | $-0.114$ | 0 |
| `cao_vac` (300) | $-0.109$ ($p_M=170,d_M=0.0073$) | $-0.095$ ($p_M=160,d_M=0.0061$) | — | $-0.114$ | 0 |
| `msbar` (300) | $-0.112$ ($p_M=300,d_M=0.0257$) | $-0.099$ ($p_M=290,d_M=0.0233$) | — | $-0.114$ | 0 |
| `vs_msbar` (300, per-ch) | $+0.307$ ($p_M=0$) | $+0.317$ ($p_M=0$) | — | $-0.114$ | 0 |
| `cutoff3d` (650) | $+0.173$ | $-0.925$ | $+0.184$ | $-0.256$ | $-8020$ |
| `cutoff3d` (900) | $+0.239$ | $-3.021$ | $+0.249$ | $-0.191$ | $-10146$ |
| `cutoff3d` (1200) | $+0.270$ | $+3.143$ | $+0.280$ | $-0.158$ | $-12101$ |
| `cutoff3d` (1600) | $+0.287$ | $+2.005$ | $+0.296$ | $-0.139$ | $-14097$ |
| `cutoff3d` (2000) | $+0.294$ | $+1.653$ | $+0.304$ | $-0.130$ | $-15663$ |
| `none` (thermal only) | $-2.690$ ($p_M=400,d_M=0.549$) | $-2.645$ ($p_M=400,d_M=0.550$) | — | $-3.099$ | 0 |

The per-channel `vs_msbar` shift equals the exact chiral-breaking offset $+g_m^2/(8\pi^2) = +0.420$. Sharp 3D cutoff violates the $B_{00}(0,p\to0)=0$ Ward identity by $-8020$ to $-15663\text{ MeV}^2$; subtracting $B_{00}(0,0.1)$ restores monotonic convergence as $\Lambda\to\infty$ into `vs_msbar` ($+0.307/+0.317/-0.114$).

### 5.3 Convergence Tables (One Size Beyond Relied Resolution, Fig. 4b–c)

- **Composite GL quadrature `n_panel` (rel. err. in $\rho_{\sigma_l\sigma_l}$ vs. `n_panel=96`, $\epsilon=0$):**
  - 2+1f PQMV (corrected $h_\omega=2.0, \delta T=0.5$, $(50, 150)$): `16`: $1.65\times10^{-5}$, `24`: $3.38\times10^{-6}$, `32`: $1.08\times10^{-6}$, `48`: $2.06\times10^{-7}$, `64`: $5.63\times10^{-8}$, `96`: $0$.
  - 2f QMV moat-CEP ($m_\sigma=700, h_\omega=1.0, T=18$, $(0.5, 245)$): `16`: $7.79\times10^{-4}$, `24`: $1.60\times10^{-4}$, `36`: $3.18\times10^{-5}$, `48`: $9.74\times10^{-6}$, `64`: $2.66\times10^{-6}$, `96`: $0$.
- **Retarded regulator $\epsilon \to 0^+$ (rel. err. vs. exact Sokhotski–Plemelj $\epsilon=0$ at $n_{\rm panel}=96$):**
  - 2+1f PQMV $(50, 150)$: `1.0`: $1.60\times10^{-2}$, `0.1`: $1.59\times10^{-3}$, `0.01`: $1.59\times10^{-4}$, `0.001`: $1.60\times10^{-5}$, `0.0`: $5.63\times10^{-8}$ (exact $\mathcal{O}(\epsilon)$ scaling).
  - 2f QMV moat-CEP $(0.5, 245)$: `1.0`: $5.22\times10^{-1}$, `0.1`: $8.31\times10^{-2}$, `0.01`: $8.80\times10^{-3}$, `0.001`: $8.77\times10^{-4}$, `0.0`: $2.66\times10^{-6}$ (exact $\mathcal{O}(\epsilon)$ scaling for $\epsilon \ll \omega=0.5$).
- **Grid-spacing & quadrature convergence on the `2f QMV m_sig=700, hw=1.0, T=18, w=0.5 MeV` double peak:**
  - `dp=2.0/10.0, np=24`: `herm` $(11.896, 245.51)$, dip `0.60857`; `sigma_l` $(11.897, 245.57)$, dip `0.60800`;
  - `dp=1.0/5.0,  np=36`: `herm` $(11.865, 245.70)$, dip `0.60820`; `sigma_l` $(11.865, 245.76)$, dip `0.60762`;
  - `dp=0.5/2.5,  np=48`: `herm` $(11.831, 245.75)$, dip `0.60821`; `sigma_l` $(11.832, 245.81)$, dip `0.60764`;
  - `dp=0.5/2.5,  np=96`: `herm` $(11.831, 245.75)$, dip `0.60821`; `sigma_l` $(11.832, 245.81)$, dip `0.60764` (identical to 5 significant digits).

---

## 6. Key Limitations & Open Questions

1. **Effective model vs. full QCD:** 1-loop RPA in PQMV/QMV neglects meson-loop backreaction, momentum-dependent Yukawa couplings, gluon propagators, and non-mean-field critical dynamics (`2412.15949`, `2510.06712`).
2. **Stably reachable homogeneous CEP vs. preempted moat-CEP:** In all our physical-mass models ($m_{f_0}=475$ MeV in 2+1f PQMV; $m_\sigma=480$ MeV in 2f QMV), the homogeneous CEP lies outside the moat ($Z^\perp > 0$) and produces only a single softening critical ridge. Conversely, placing the putative CEP inside a moat ($Z^\perp < 0$, e.g. 2f QMV with $m_\sigma=700$ MeV) generates genuine critical-ridge + moaton double peaks in low-$\omega$ slices up to $T_{\rm inst}$, but simultaneously preempts the homogeneous CEP via a finite-$|\mathbf{p}|$ instability at $T_{\rm inst} > T_{\rm CEP}$. Whether nonperturbative fluctuation backreaction in full 2+1f QCD can stabilize a homogeneous CEP inside or directly adjacent to a deep moat without preemption—and yield two distinct peaks there—remains open.
3. **Ridge geometry & scheme sensitivity:** Even in the preempted moat-CEP regime, the critical feature in 1-loop RPA is a low-$(\omega, |\mathbf{p}|)$ ridge running into $(0,0)$ (so double peaks occur in fixed-$\omega$ slices, while fixed-$|\mathbf{p}|$ slices remain single-peaked), and its persistence depends on chiral-preserving renormalization (`vs_msbar_o4` / `msbar` vs. `cao_vac`, `vs_msbar`, `cutoff3d`).
4. **$\mathcal{CK}$ non-Hermiticity of Polyakov sector:** While the 3×3 matter dynamical absorptive subblock is positive semidefinite throughout the spacelike region (and all 5 eigenvalues are positive at low/moderate $\omega/|\mathbf{p}|$), the complex color chemical potentials generate a negative eigenvalue in the 5×5 Polyakov-coupled dynamical matrix near the light cone $\omega/|\mathbf{p}| \to 1^-$.

---

## References

- `arXiv:2308.16244`: *Medium induced mixing, spatial modulations and critical modes in QCD* (PQM/PQM$_V$ $\mathcal{CK}$-symmetric Hessian, avoided crossing, complex regimes, CEP benchmark).
- `arXiv:2412.15949`: *The QCD moat regime and its real-time properties* (real-time pion/sigma spacelike moaton peak).
- `arXiv:2504.18874`: *Moat regimes within a 2+1 flavor Polyakov-quark-meson model* (Cao 2+1f PQMV parameter table, `cao_vac` Eqs. (39)–(40), moat re-entrance).
- `arXiv:2510.06712`: *Dissecting the moat regime at low energies I: Renormalization and the phase structure* (2f QM CEP benchmark, O(4)-symmetric `vs_msbar` Eq. (27), renormalization-scheme sensitivity).
- `arXiv:2612.26481`: *Probing moat regime via baryon number correlations* (baryon-number correlator resummation structure Eq. (37)).
