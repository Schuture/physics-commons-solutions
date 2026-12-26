# PC-003743: In-Medium Mode Mixing and Spacelike Double-Peak Spectral Structure Near the QCD Critical Endpoint

## Executive Summary & Direct Answers

We analyze the coupled 1-loop RPA $\mathcal{CK}$-symmetric inverse propagator $\Gamma^{(2)}_{ij}(p_0,\mathbf{p})$ and its exact analytic continuation $ip_0 \to \omega + i0^+$ (no Padé approximation) in the **2+1-flavor Polyakov–quark–meson–vector (PQMV)** model (Cao `2504.18874` parameters, Haar-bounded logarithmic Polyakov potential plus `rtw_6`/`rtw_3` checks) in the canonical field basis $(\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$, cross-validated against the **2-flavor PQM/PQMV** (`2308.16244`) and **2-flavor QM** (`2510.06712`) benchmarks.

Direct answers to every clause of PC-003743 within this 1-loop RPA effective-model framework:

1. **How baryon-density and Polyakov-loop mixing shift the moaton and finite-momentum instability:**
   - **Repulsive density mixing ($\sigma_l\text{–}\omega_0$, purely imaginary off-diagonal $\Gamma^{(2)}_{\sigma_l\omega_0}$)** raises $\Gamma_{\rm eff}(0,0)$ strongly (stabilizing the homogeneous state and moving the CEP to larger $\mu_B$, lower $T$), while the quark loop $B_{S0}(0,|\mathbf{p}|)$ falls off with $|\mathbf{p}|$, so fluctuation mixing contributes **strictly negatively** to $Z^\perp_{\rm eff} = \partial_{\mathbf{p}^2}\mathrm{Re}\,\lambda_{\rm soft}(0,\mathbf{p})\big|_0$. Adding a Proca kinetic term $p^2\omega_0^2$ lowers $Z_5^\perp$ by an additional $-0.011$ to $-0.015$.
   - **Attractive Polyakov mixing ($\sigma_l\text{–}A_0^{3,8}$, $\Gamma^{(2)}_{\sigma_l A_0^3}$ real in Euclidean space)** lowers $\Gamma_{\rm eff}(0,0)$ and contributes **positively** to $Z^\perp_{\rm eff}$, opposing the moat. Increasing $g_s$ stiffens $A_0^{3,8}$ in the canonical basis ($H_{A_0 A_0} \propto g_s^2$) and decouples this positive shift, so at $g_s = 1.954$ ($\alpha_s = 0.304$) repulsive $\omega_0$ mixing dominates in 2+1f PQMV ($h_\omega=2.0, \delta T=0.5$ MeV: $Z_u^\perp=+0.524 \to Z_3^\perp=+0.502 \to Z_4^\perp=+0.538 \to Z_5^\perp=+0.499$, or $+0.484$ with Proca $\omega_0$).
   - **Mean-field vs. fluctuation competition:** At fixed $(T,\mu_B)$, repulsive $\omega_0$ shifts $\bar\mu = \mu_B/3 - G_V n_q$, increasing $m_l$ and **strongly suppressing the moat** (2+1f PQMV, $T=60, \mu_B=1000$ MeV: $Z_5^\perp = -0.099, p_M=160$ MeV at $h_\omega=0 \to -0.053, p_M=110$ at $h_\omega=1.0 \to +0.059, p_M=0$ at $h_\omega=2.0$). Conversely, at fixed equilibrium near the transition in 2f QMV ($h=7.5$), fluctuation mixing alone **induces a moat from an unmixed non-moat state** ($Z_u^\perp > 0 \to Z_m^\perp < 0$): e.g. at $h_\omega=2.5, T=18, \mu_B=1050$ MeV (`is_global_min=True`), $Z_u^\perp=+0.128\,(p_M=0) \to Z_m^\perp=-0.018\,(p_M=50\text{ MeV}, d_M=0.0007)$, and at $T=6, \mu_B=1050$ MeV (`is_global_min=True`, near the CEP), $Z_u^\perp=+0.140 \to Z_m^\perp=-0.030$.
   - **Mixing-induced moat & finite-momentum instability preemption:** At fixed equilibrium near the transition in 2f QMV ($h=7.5$), fluctuation mixing alone **induces a moat from an unmixed non-moat state** ($Z_u^\perp > 0 \to Z_m^\perp < 0$): e.g. at $h_\omega=2.5, T=18, \mu_B=1050$ MeV (`is_global_min=True`), $Z_u^\perp=+0.128\,(p_M=0) \to Z_m^\perp=-0.018\,(p_M=50\text{ MeV}, d_M=0.0007)$, and at $T=6, \mu_B=1050$ MeV (`is_global_min=True`, near the CEP at $T\approx 2\text{–}4, \mu_B\approx 1045\text{–}1047$ MeV; at $T=6,\mu_B=1050$ $\min\mathrm{ev}=+25173\text{ MeV}^2$), $Z_u^\perp=+0.140 \to Z_m^\perp=-0.030$. At global thermodynamic minima we did **not** find $\lambda_{\rm soft}(0,p_M)\le 0$ with $\lambda_{\rm soft}(0,0)>0$ in either 2+1f PQMV ($g_m=5.756$, where $Z_5^\perp \ge +0.499$ at every CEP for $h_\omega\in[0,2.0]$) or 2f QMV ($h=7.5, h_\omega=2.5$, where at $T=10,\mu_B=1045$ $\lambda_0=+19346\text{ MeV}^2$; a metastable spinodal extremum at $h_\omega=0$ shows $\lambda_0=+81, \lambda_{\min}(p_M=80)=-56\text{ MeV}^2$, explicitly flagged below as non-global). Thus mixing pushes the equilibrium system **closer** to—and induces a shallow moat toward—a finite-momentum instability, without preempting the global-minimum homogeneous CEP in these parameter sets.

2. **Double spacelike peaks ($0 < \omega < |\mathbf{p}|$) and visibility in the $\sigma$-channel:**
   - **In 2+1f PQMV (`2504.18874`, $g_m=5.756$, Lorentz-invariant `vs_msbar_o4`):** **No.** Because $Z_5^\perp \approx +0.499$ to $+0.792 > 0$ at every CEP ($h_\omega=0\text{–}2.0$), the spacelike spectrum near the CEP exhibits a **single** critical-mode peak moving to $(\omega, |\mathbf{p}|) = (3, 30)$ MeV at $\delta T = 0.5$ MeV, enhanced **$\sim 4\text{–}6\times$** over unmixed $\sigma_l$ (at $h_\omega=0$: $1.77\times 10^{-5}$ vs. $2.90\times 10^{-6}\text{ MeV}^{-2}$; at $h_\omega=2.0$: $2.35\times 10^{-5}$ vs. $5.86\times 10^{-6}\text{ MeV}^{-2}$). Deep inside the moat ($T=60, \mu_B=1000$ MeV), it exhibits a **single** moaton peak at $(165, 375)$ MeV ($h_\omega=0$, $4.16\times 10^{-7}\text{ MeV}^{-2}$; $+5.4\%$ relative to static-$p^2$ subtraction at $(159,375)$) or $(159, 360)$ MeV ($h_\omega=1.0$, $4.81\times 10^{-7}\text{ MeV}^{-2}$). Varying $m_{f_0(500)} \in \{400, 475, 550\}$ MeV or scanning $T=45\text{–}60, \mu_B=1000\text{–}1050$ MeV leaves this single-peak conclusion unchanged.
   - **In 2f QMV ($h=7.5, m_\sigma=480$ MeV, Lorentz-invariant `vs_msbar_o4`, unique global equilibrium minimum):** **Yes.** In the crossover moat regime at $h_\omega=2.5, T=18, \mu_B=1100$ MeV ($m_l=103.2$ MeV, $Z_u^\perp=-0.145, p_M=170 \to Z_m^\perp=-0.192, p_M=190$ MeV), repulsive $\sigma\text{–}\omega_0$ mixing **carves out distinct double spacelike peaks in fixed-$\omega$ slices $\rho(|\mathbf{p}|\,|\,\omega)$** (fixed-$|\mathbf{p}|$ slices $\rho(\omega\,|\,|\mathbf{p}|)$ remain single-peaked, `best_multi_p = None`) visible in **both** the soft-mode projections (`biorth_crit0`, `biorth_critp`, `herm_crit0`) **and** the pure mixed $\sigma_l\sigma_l$ channel, while fixed-$\omega$ unmixed $\sigma_l$ shows only a **single** peak at $p=195.0$ MeV and the corrected baryon-number correlator $\rho_{n_B n_B}$ shows only a single low-$p$ peak at $p=34.8$ MeV:
     - On the converged ultra-fine $\omega = 27$ MeV slice ($\Delta p = 2.5$ MeV, $n_{\rm panel}=96$):
       - **Low-$p$ critical/Landau-damping ridge:** $p_1 = 36.00\text{–}36.20$ MeV ($\omega/|\mathbf{p}|\approx 0.75$); heights $2.756\times 10^{-6}$ (`herm_crit0`), $2.215\times 10^{-6}$ (`biorth_crit0`), $2.482\times 10^{-6}$ (`sigma_l`) $\text{MeV}^{-2}$.
       - **Moaton peak:** $p_2 = 238.75\text{–}244.51$ MeV (rising to the true 2D local maximum at $(\omega, |\mathbf{p}|) = (50, 230)$ MeV, height $2.251\times 10^{-6}\text{ MeV}^{-2}$ in `biorth_crit0`); heights $2.093\times 10^{-6}$ (`herm_crit0`), $1.891\times 10^{-6}$ (`biorth_crit0`), $1.991\times 10^{-6}$ (`sigma_l`) $\text{MeV}^{-2}$.
       - **Valley dip (at $p = 112.5\text{–}122.5$ MeV):** **13.75%** (`biorth_crit0`), **9.11%** (`herm_crit0`), **11.26%** (`sigma_l`).
     - A second double-peak equilibrium point occurs at $h_\omega=1.0, T=18, \mu_B=1000$ MeV ($m_l=63.6$ MeV, $Z_m^\perp=-0.297, p_M=250$ MeV): at $\omega=27$ MeV ($\Delta p=2.5, n_{\rm panel}=48$), $p_1 = 36.16\text{–}36.31$ MeV, $p_2 = 303.94\text{–}304.92$ MeV, with valley dips **17.65%** (`biorth_crit0`), **19.54%** (`herm_crit0`), **18.66%** (`sigma_l`) vs. 8.06% (`unmix_sl`).
     - **Renormalization robustness:** The double peak persists across all three chiral-preserving/dim-reg schemes (`vs_msbar_o4`: 9.1%/11.2%; `cao_vac`: 3.7%/5.5%; unsubtracted `msbar`: 25.2%/27.7%, with $p_2$ inflated from $239$ to $312$ MeV by the UV tail), and is **destroyed** by chiral-symmetry-breaking per-channel `vs_msbar` (0.0%) and sharp 3D cutoff `cutoff3d` ($\Lambda=900$ MeV, 0.0%).

**Verdict calibration (`partial`):** We solve the 2+1f PQMV and 2f QM/QMV/PQMV effective models in 1-loop RPA rather than full nonperturbative fRG-QCD (`2412.15949`, `2510.06712`), and the explicit double-peak demonstration occurs in 2f QMV crossover moat rather than at Cao's 2+1f PQMV CEP. Note that once Wick rotation $A_0^{3,E}=iA_0^{3,M}$ is properly applied and the static non-Hermitian $\mathcal{CK}$ entry $H_0[3,4]$ is separated from the dynamical absorptive part, **all 5 eigenvalues** of $-\mathrm{Im}[D_{\rm phys}(\Gamma^{(2)}-H_0)D_{\rm phys}]$ in the spacelike region are **strictly positive** in both 2+1f PQMV and 2f QMV!

---

## 1. Model, Conventions, and Reproduction

### 1.1 2+1-Flavor PQMV Action & $\mathcal{CK}$-Symmetric Basis

In canonical fields $\phi = (\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$ with $\hat\sigma_l = 2\sigma_l$, $\hat\sigma_s = \sqrt{2}\sigma_s$, $A_0^{3,8} = a_{3,8}/g_s$, and quark masses $m_l = \tfrac{1}{2} g_m \hat\sigma_l$, $m_s = \tfrac{1}{\sqrt{2}} g_m \hat\sigma_s$ (kinetic term $\tfrac{1}{2}(\partial\hat\sigma_l)^2 + \tfrac{1}{2}(\partial\hat\sigma_s)^2$, Cao `2504.18874` Table 1 parameters with $m_{f_0(500)} = 475$ MeV: $m_\phi=452$ MeV, $h_1=-3.58$, $h_2=46.5$, $\kappa=4810$ MeV, $c_l=121^3\text{ MeV}^3$, $c_s=378^3\text{ MeV}^3$, $g_m=5.756$; also checked $m_{f_0}=400, 550$ MeV and $g_m=6.5, 7.0$):
- **Effective potential:** $\Omega = V_{\rm tree}(\hat\sigma_l,\hat\sigma_s) + U(\Phi,\bar\Phi; T, T_0(\mu_B)) - \tfrac{1}{2}m_\omega^2 \omega_{0,\rm im}^2 + 2\Omega_q(m_l,\bar\mu) + \Omega_q(m_s,\bar\mu)$, with $\bar\mu = \mu_B/3 - h_\omega \omega_{0,\rm im}$ ($G_V = h_\omega^2/m_\omega^2$, $m_\omega=782$ MeV).
- **Polyakov potential:** Roessner–Ratti–Weise logarithmic Haar-bounded potential (`pot='log'`, keeping $0 < \Phi < \bar\Phi < 1$ strictly inside the SU(3) Haar domain everywhere) with `sww` $T_0(\mu_B)$, compared against polynomial `rtw_6` (`2504.18874`) and `rtw_3` (`2308.16244`). All extrema are solved as genuine **saddle points** (minimum in $\hat\sigma_l, \hat\sigma_s, a_3$; maximum in $a_{8,\rm im}, \omega_{0,\rm im}$), ensuring all 5 diagonal entries of Euclidean $H_0$ are positive.
- **1-loop quark bubbles & exact analytic continuation:** Implemented in [polarization.py](file://polarization.py) via exact Matsubara summation, closed-form angular integration ($kp\,dx = E_2\,dE_2$), exact Sokhotski–Plemelj $\epsilon = 0^+$ limit (and finite $\epsilon > 0$ convergence check), and composite Gauss–Legendre panels split at all kinematic branch points and the Fermi surface. Color sums evaluate all 3 colors explicitly with $\mu_c = \bar\mu + i\theta_c$.
- **Minkowski conversion & projections:** All three temporal vector/gluon fields rotate as $A_0^E = i A_0^M$, so $D_{\rm phys} = D_{E\to M} = \mathrm{diag}(1,1,i,i,i)$ and $\Gamma^{(2),R}_M = D_{\rm phys}\Gamma^{(2)}_E D_{\rm phys}$. We compute:
  1. Biorthogonal c-product projections $\rho_{\rm crit}^{\rm biorth}(0)$ and $\rho_{\rm crit}^{\rm biorth}(p)$ ($\ell^T r = 1$) onto the soft complex-symmetric eigenmode at $(0,0)$ and $(0,|\mathbf{p}|)$,
  2. Positive-definite Hermitian Minkowski projection $\rho_{\rm crit}^{\rm herm} = \tfrac{1}{\pi}\mathrm{Im}[u_0^\dagger G_M^R u_0]$ with unit vector $u_0 = D_{\rm phys}^{-1} r_0 / \|D_{\rm phys}^{-1} r_0\|_2$ (retaining all 5 components),
  3. Pure mixed $\sigma_l\sigma_l$, nested truncations (`unmix_sl`, `density_3x3`, `poly_4x4`), unmixed $\pi^0$, and the exact physical baryon-number correlator
     $$G_{n_B n_B}^R(\omega,\mathbf{p}) = \frac{1}{9}\left[\chi_0 + v_\mu^T G_E^R(\omega,\mathbf{p}) v_\mu\right],\quad v_\mu = \left(2h_l B_{S0}^{(1)},\, h_s B_{S0}^{(1)},\, -ih_\omega\chi_0,\, -ig_s\chi_3,\, -ig_s\chi_8\right)^T.$$
- **Vacuum renormalization schemes:** `'vs_msbar_o4'` (Lorentz-invariant O(4)/chiral-symmetric vacuum-subtracted $\overline{\text{MS}}$, dynamical $q_E^2$ extension of `2510.06712` Eq. (27): subtracts `_dB_PP(q2_E, m0, m0)` and `_B_00_vac(q2_E, p, m0, m0)`, preserving `vac['PP']=vac['00']=0` at $T=\mu=0, m=m_0$ for all $(\omega,\mathbf{p})$), `'cao_vac'` (`2504.18874` Eqs. (39)–(40)), unsubtracted `'msbar'` (used for timelike checks above $2m_0$ to avoid subtracting a spurious $2m_0$ imaginary cut), Lorentz-invariant per-channel `'vs_msbar'`, sharp 3D cutoff `'cutoff3d'` ($\Lambda = 650\text{–}2000$ MeV, raw and Ward-identity-restored), and `'none'` (thermal only). `_B_00_vac` uses the exact closed-form QED/QCD 1-loop expression (matching split `scipy.integrate.quad` to $2.9\times 10^{-15}$ timelike and $3.1\times 10^{-16}$ spacelike).

### 1.2 Reproduction Commands (1 CPU Core, Self-Contained)

All scripts and compact outputs live in `submission/PC-003743/` and are fully self-contained:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-003743/run_benchmarks_static.py   # ~2.4 min -> static_final.json
python3 submission/PC-003743/run_final_spectra.py       # ~5.0 min -> final_spectra.json, final_grids.npz
python3 submission/PC-003743/make_figures.py            # ~2 s     -> fig1..fig4 PNGs
```
*(Note: `static_results.json` stores the pre-computed `2+1f` CEP brackets used by both drivers.)*

---

## 2. Literature Benchmarks & Core Verifications

| Benchmark / Check | Reference Value | Our Value | Precision / Status |
|---|---|---|---|
| **2f PQMV (`2308.16244`, `rtw_3`, vac pot)** | CEP $(60.1, 906)$ MeV; $\hat{v}_3=(0.807,0.082,0.003,0.108)$; complex $\mu_B\in[230,810]$ | CEP $(59.0, 905.5)$ MeV (`min|ev|=921.3`, $H_{0,\sigma\sigma}=-7992$); $\hat{v}_3=(0.809,0.081,0.003,0.108)^\dagger$; complex $\mu_B\in[250,800]$ | Reproduced to $\le 0.002$ in $|\hat v_3|$ (`log` gives $(43.0,915.6)$ with no complex pair at $T_{\rm CEP}$) |
| **2f QM (`2510.06712`, $h=6.5, m_\sigma=480$)** | CEP $(30, 870)$ MeV | CEP $(24.8, 877.9)$ MeV (w/ `m_sig` curvature match) | Reproduced (5–8 MeV offset) |
| **2+1f PQMV (`2504.18874`, Table 1 vac)** | $m_\pi\approx138, m_K\approx496, m_{f_0}\in\{400,475,550\}$ | $m_\pi=138.3, m_K=496.4, m_{f_0}=\{401.0,476.2,551.1\}$ MeV | $\le 0.2\%$ |
| **5×5 quark-loop Hessian vs. $\partial^2\Omega$ FD** | Analytic consistency | Max rel. error $1.38\times 10^{-5}$ across all 15 entries | Verified |
| **Static $\chi_B = G_{n_B n_B}(0,0)$ vs. FD** | Exact thermodynamic identity | 2f QMV: $7480.0270$ vs $7480.0254$ (**$2.07\times 10^{-7}$**); 2+1f ($T_0=\text{const}$): $4736.2316$ vs $4736.2321$ (**$8.87\times 10^{-8}$**) | Verified |
| **Dynamic $G_{n_B n_B}(80,90)$ vs. 2-step Dyson** | Exact algebraic resummation | $-4585.27+6890.62i$ vs $-4585.26+6890.62i$ (**$2.14\times 10^{-7}$**), $\mathrm{Im}\,G_{n_B}/\pi = +2193.35 > 0$ | Verified |
| **Static $(0,p\to0)$, $B_{00}(\omega,0)$, HTL, Cauchy** | Analytic limits | $B_{00}(100,10^{-4})=9.5\times10^{-8}$; HTL rel. $1.78\times10^{-3}$; Cauchy $z=80+10i$ rel. $4\times10^{-7}\text{–}4\times10^{-6}$ | Verified |

$^\dagger$Reordered from our basis $(\sigma,\omega_0,a_3,a_8) = (0.809, 0.108, 0.081, 0.003)$ to `2308.16244`'s $(\sigma,a_3,a_8,\omega_0)$.

*Note on Polyakov potentials (`rtw_6` vs `log`):* At $(T,\mu_B,h_\omega)=(130, 400, 1.0)$, polynomial `rtw_6` already enters a complex-conjugate $\mathcal{CK}$ regime ($\Phi=0.595,\bar\Phi=1.193, \max|\mathrm{Im}\,\lambda|=61038\text{ MeV}^2$), whereas Haar-bounded `log` stays strictly real at $p=0$ ($\Phi=0.268,\bar\Phi=0.294, \max|\mathrm{Im}\,\lambda|=0$). Note also that for `sww` $T_0(\mu_B)$, fixed-$T_0$ dynamical $\chi_B$ ($7787.41$) differs from total static $\partial n_B/\partial\mu_B$ ($9203.89$) purely by the explicit background derivative $\partial T_0/\partial\mu_B$.

---

## 3. Static Mode Mixing, Moaton, and Finite-Momentum Instability

![Static mixing and moaton](fig1_static_mixing_moat.png)

### 3.1 2+1f PQMV Near the CEP (`m_f500=475, pot='log', T0='sww', gs=1.954, vs_msbar_o4`)

| $h_\omega$ | $(T_{\rm CEP}, \mu_{B,\rm CEP})$ [MeV] | $\delta T=0.5$: $m_l$ [MeV] | $Z_u^\perp$ ($1\times1$) | $Z_3^\perp$ (dens) | $Z_4^\perp$ (Poly) | $Z_5^\perp$ (full $5\times5$) | $Z_\pi^\perp$ | Soft $\lambda_0$ vs $H_{0,\sigma\sigma}$ [$\text{MeV}^2$] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | (115.79, 595.43) | 114.2 | +0.780 | +0.781 | +0.792 | **+0.792** | +0.756 | 7371 vs 38197 |
| 0.5 | (110.52, 631.89) | 104.9 | +0.718 | +0.718 | +0.729 | **+0.726** | +0.687 | 10033 vs 35442 |
| 1.0 | (107.42, 661.91) | 107.0 | +0.694 | +0.690 | +0.706 | **+0.695** | +0.659 | 9755 vs 33788 |
| 1.5 | (103.01, 704.53) | 114.5 | +0.670 | +0.657 | +0.683 | **+0.659** | +0.625 | 7907 vs 31347 |
| 2.0 | (86.77, 793.68) | 115.5 | +0.524 | +0.502 | +0.538 | **+0.499** | +0.465 | 5954 vs 22776 |

At $\delta T = 5.0$ MeV, $Z_5^\perp$ shifts slightly lower ($+0.745, +0.688, +0.665, +0.635, +0.488$) while remaining firmly positive. At $h_\omega = 2.0, \delta T = 0.5$ MeV, the critical-mode eigenvector is $|\hat r_0| = (0.711, 0.110, 0.088, 0.080, 0.011)$ in $(\hat\sigma_l, \hat\sigma_s, \omega_0^E, A_0^3, A_0^8)$. Varying $g_s$ and enabling Proca $p^2\omega_0^2$ exposes the opposite-sign competition cleanly (Fig. 1b):
- $g_s = 0.5$: $Z_4^\perp=+0.605$, $Z_5^\perp = +0.673$ ($+0.662$ Proca) — Polyakov wins;
- $g_s = 1.0$: $Z_4^\perp=+0.563$, $Z_5^\perp = +0.520$ ($+0.505$ Proca) — nearly cancels;
- $g_s = 1.954$: $Z_4^\perp=+0.538$, $Z_5^\perp = +0.499$ ($+0.484$ Proca) — repulsive $\omega_0$ wins;
- $g_s = 3.0$: $Z_4^\perp=+0.531$, $Z_5^\perp = +0.496$ ($+0.481$ Proca) — Polyakov decoupled.

Increasing $g_m$ to $6.5, 7.0$ (`hw=0.0, 1.0`) shifts the CEP out of $[350,1050]$ MeV (only `gm=6.5, hw=1.0` remained inside, at $(65.0, 375.0)$ MeV with $m_l=300.9$ and $Z_5^\perp = +0.466$).

### 3.2 Mean-Field Suppression vs. Fluctuation-Induced Moat

- **2+1f PQMV deep moat ($T=60, \mu_B=1000$ MeV, Fig. 1c):** Increasing $h_\omega$ shifts $\bar\mu = 333.3 \to 293.5$ MeV and $m_l = 24.4 \to 38.6$ MeV, suppressing the moat monotonically:
  - $h_\omega=0.0$: $Z_u^\perp=-0.112\,(p_M=170) \to Z_5^\perp=-0.099\,(p_M=160, d_M=0.0066)$;
  - $h_\omega=0.5$: $Z_u^\perp=-0.098\,(p_M=160) \to Z_5^\perp=-0.088\,(p_M=150, d_M=0.0052)$;
  - $h_\omega=1.0$: $Z_u^\perp=-0.058\,(p_M=120) \to Z_5^\perp=-0.053\,(p_M=110, d_M=0.0020)$;
  - $h_\omega=1.5$: $Z_u^\perp=-0.003\,(p_M=30) \to Z_5^\perp=-0.001\,(p_M=20, d_M=0.0000)$;
  - $h_\omega=2.0$: $Z_u^\perp=+0.059\,(p_M=0) \to Z_5^\perp=+0.059\,(p_M=0)$.
  - Across $m_{f_0(500)} \in \{400, 475, 550\}$ MeV at $h_\omega=0$, $Z_u^\perp \approx -0.112$ is nearly invariant, while Polyakov mixing softens the moat more strongly at $m_{f_0}=400$ ($Z_5^\perp=+0.027$, shallow minimum at $p_M=150, d_M=0.0013$) than at $475$ ($-0.099$) or $550$ ($-0.104$).
- **2f QMV mixing-induced moat ($h=7.5, m_\sigma=480$ MeV, `vs_msbar_o4`, Fig. 1d):** At fixed equilibrium points where `unmix` has **no moat** ($Z_u^\perp > 0, p_M=0$), repulsive $\sigma\text{–}\omega_0$ mixing turns $Z_m^\perp$ **negative**:
  - $h_\omega=2.5, T=18, \mu_B=1050$ MeV (`global_min=True`, $m_l=180.8$): $Z_u^\perp=+0.128\,(p_M=0) \to Z_m^\perp=-0.018\,(p_M=50\text{ MeV}, d_M=0.0007)$, $\Delta Z^\perp = -0.146$.
  - $h_\omega=2.5, T=6, \mu_B=1050$ MeV (`global_min=True`, $m_l=197.4$): $Z_u^\perp=+0.140 \to Z_m^\perp=-0.030$.
  - $h_\omega=2.5, T=18, \mu_B=1100$ MeV (`global_min=True`, $m_l=103.2$): $Z_u^\perp=-0.145\,(p_M=170, d_M=0.0679) \to Z_m^\perp=-0.192\,(p_M=190, d_M=0.0556)$, $\Delta Z^\perp = -0.047$.
  - $h_\omega=1.0, T=18, \mu_B=1000$ MeV (`global_min=True`, $m_l=63.6$): $Z_u^\perp=-0.290\,(p_M=245, d_M=0.1010) \to Z_m^\perp=-0.297\,(p_M=250, d_M=0.1013)$.
  - In 2f PQMV ($h=7.5$, `pot='log'`, $T_0=270$), $h_\omega=1.0$ yields CEP $(115.6, 900.8)$ with $\Delta Z^\perp = -0.042$ ($+0.499\to+0.457$), and $h_\omega=2.0$ yields CEP $(35.7, 996.9)$ with $\Delta Z^\perp = -0.154$ ($+0.893\to+0.739$).
- **Metastable branch caveat:** A naive `hybr` root at 2f QM ($h=7.5, h_\omega=0, T=14.43, \mu_B=871.05$) gave $\lambda_0=+81, \lambda_{\min}(p_M=80)=-56\text{ MeV}^2$, and 2f QMV ($h_\omega=1.8, T=18, \mu_B=1000$) gave `global_min=False`. Direct global-min $\Omega(\sigma,\omega_0(\sigma))$ scans confirm both are metastable/spinodal extrema (the global minimum at $h_\omega=0, T=14.43, \mu_B=871.05$ is $\sigma=92, m_l=345$ MeV), and our `2f PQMV hw=0.0` bracket hit a negative-$\sigma$ branch ($m_l=-17.4$). None of those are used for physical claims.

---

## 4. Real-Time Spacelike Spectra ($0 < \omega < |\mathbf{p}|$) & Double Peaks

![2D spacelike spectral maps](fig2_spacelike_2d_maps.png)
![Double-peak slices and robustness](fig3_double_peak_slices.png)

### 4.1 2+1f PQMV (`gm=5.756, gs=1.954, vs_msbar_o4`): Single Peak Only

- **Near CEP (Regime A, Fig. 2 col. 1 & Fig. 3d):** At $h_\omega=2.0, \delta T=0.5$ MeV, all mixed projections and pure $\sigma_l$ peak sharply at $(\omega,|\mathbf{p}|) = (3.0, 30.0)$ MeV (`biorth_crit0`: $2.351\times10^{-5}$, `herm_crit0`: $2.382\times10^{-5}$, `sigma_l`: $2.311\times10^{-5}\text{ MeV}^{-2}$), **4.0× larger** than `unmix_sl` ($5.862\times10^{-6}$ at $(3,15)$); at $h_\omega=0.0, \delta T=0.5$ MeV the enhancement is **6.1×** (`biorth_crit0`: $1.775\times10^{-5}$, `herm_crit0`: $1.605\times10^{-5}$, `sigma_l`: $1.641\times10^{-5}$ vs. `unmix_sl`: $2.900\times10^{-6}$). Unmixed $\pi^0$ exhibits a separate moaton-like peak at $(93,195)$ MeV ($h_\omega=2.0$) / $(99,180)$ MeV ($h_\omega=0$). No double peak appears in any mixed channel or $\sigma_l$.
- **Deep moat (Regime B, Fig. 2 col. 2):** At $T=60, \mu_B=1000$ MeV, all scalar channels converge to a **single moaton peak** at $(165, 375)$ MeV ($h_\omega=0$: $4.165\times10^{-7}\text{ MeV}^{-2}$, $+5.4\%$ vs. static-$p^2$ subtraction at $(159,375)$) and $(159, 360)$ MeV ($h_\omega=1.0$: $4.812\times10^{-7}\text{ MeV}^{-2}$). Deeper points ($T=45, \mu_B=1050$ and $m_{f_0}=400, T=50, \mu_B=1000$) likewise show a single moaton peak.
- **Timelike check ($\omega > |\mathbf{p}|+2$, $h_\omega=2.0, \delta T=0.5$, pure `msbar`):** Using unsubtracted `msbar` (so no spurious $2m_0=532$ MeV imaginary cut is subtracted above $\sqrt{p^2+4m_0^2}$), at $p=0$ ($2m_l=231.0$ MeV), `sigma_l` peaks at $\omega=348.6$ MeV ($3.309\times10^{-6}$) and `unmix_pi` at $\omega=233.4$ MeV ($2.985\times10^{-5}$), with $\min\mathrm{eig}_3 = -1.23\times10^{-9}$; at $p=150$ ($2q_{\rm th}=275.5$ MeV), `sigma_l` peaks at $\omega=392.9$ MeV ($3.078\times10^{-7}$) and `unmix_pi` at $\omega=317.5$ MeV ($3.872\times10^{-7}$), with $\min\mathrm{eig}_3 = -1.10\times10^{-9}$. (By contrast, timelike `vs_msbar_o4` with $q_E^2$ subtraction turns $\min\mathrm{eig}_3 = -3.61\times10^5$ above $\sqrt{p^2+4m_0^2}$ because it subtracts the vacuum $2m_0$ imaginary part; in the spacelike region $q_E^2 > 0$, that subtraction is strictly real.)

### 4.2 2f QMV (`h=7.5, m_sig=480, vs_msbar_o4`): Distinct Double Spacelike Peaks!

At **`h_w=2.5, T=18, muB=1100` MeV** (verified unique global minimum, $m_l=103.2$ MeV, $\min\mathrm{eig}(-\mathrm{Im}\,\Gamma^{(2),R}_M) = +1.326\times10^{-9} \ge 0$ across the entire $\Delta p=5, \Delta\omega=2$ zoom grid), Fig. 2 col. 3 and Fig. 3a reveal a **clean double-peak structure in fixed-$\omega$ slices $\rho(|\mathbf{p}|\,|\,\omega)$** (fixed-$|\mathbf{p}|$ slices remain single-peaked, `best_multi_p = None`):
- **Physical mechanism:** At $\omega=27$ MeV, unmixed $\Gamma^{(2)}_{00}$ drops smoothly from $105740-108770i$ ($p=36$) to $35585-42890i$ ($p=118$) to $33619-37600i$ ($p=241$), giving a single broad peak at $p=195.0$ MeV ($4.914\times10^{-6}$). Repulsive $\sigma\text{–}\omega_0$ mixing boosts the low-$p$ critical/Landau-damping ridge ($p=36$: $\rho_{\sigma\sigma}/\rho_{\rm unmix} \approx +65\%$) while screening the intermediate valley ($p=118$: $-60\%$) and moaton ($p=241$: $-58\%$), carving a crisp valley between the two modes!
- Note that the sharp edge directly along $\omega \to |\mathbf{p}|^-$ in Fig. 2 col. 3 is physical relativistic Boltzmann suppression of Landau damping ($\rho \sim 5.8\times10^{-9} \to 1.4\times10^{-16}$ as $p-\omega = 1$ MeV increases along the light cone).

| Channel (`hw=2.5, T=18, muB=1100, w=27 MeV, dp=2.5, n_panel=96`) | $p_1$ (ridge) [MeV] | $h_1$ [$\text{MeV}^{-2}$] | $p_2$ (moaton) [MeV] | $h_2$ [$\text{MeV}^{-2}$] | Valley $p_v$ [MeV] | Rel. dip |
|---|---:|---:|---:|---:|---:|---:|
| `biorth_crit0` (2D moaton max: $(50,230)$, $2.251\times10^{-6}$) | 36.20 | $2.215\times10^{-6}$ | 244.51 | $1.891\times10^{-6}$ | 112.5 | **13.75%** |
| `herm_crit0` | 36.00 | $2.756\times10^{-6}$ | 238.75 | $2.093\times10^{-6}$ | 122.5 | **9.11%** |
| `sigma_l` (mixed pure $\sigma$) | 36.09 | $2.482\times10^{-6}$ | 241.65 | $1.991\times10^{-6}$ | 117.5 | **11.26%** |
| `unmix_sl` | — | — | 195.04 (single) | $4.914\times10^{-6}$ | — | 0% |
| `nB_nB` (corrected baryon-number) | 34.85 (single) | $2.438\times10^{3}$ | — | — | — | 0% |

*(Because the two broad bumps overlap across a plateau above half-maximum, the raw half-maximum span is $\sim285$ MeV; peak-to-valley separation is $\Delta p = 203\text{–}208$ MeV with $9.1\text{–}13.8\%$ valley depth.)*

**Second double-peak point (`hw=1.0, T=18, muB=1000` MeV, `global_min=True`, $\omega=27$ MeV, $\Delta p=2.5, n_{\rm panel}=48$, Fig. 3b):**
- `biorth_crit0`: $p_1=36.31\,(9.092\times10^{-7})$, $p_2=304.92\,(1.212\times10^{-6})$, valley $p_v=92.5$, dip **17.65%**;
- `herm_crit0`: $p_1=36.16\,(9.751\times10^{-7})$, $p_2=303.94\,(1.230\times10^{-6})$, valley $p_v=97.5$, dip **19.54%**;
- `sigma_l`: $p_1=36.22\,(9.424\times10^{-7})$, $p_2=304.43\,(1.221\times10^{-6})$, valley $p_v=95.0$, dip **18.66%**;
- `unmix_sl`: $p_1=45.73$, $p_2=298.71$, dip **8.06%**; `nB_nB`: single peak at $p=34.57\,(2.742\times10^3)$.

**Renormalization robustness of the `hw=2.5, w=27` double peak (Fig. 3c):**
- `vs_msbar_o4`: `herm` $37.0, 238.7$ (**9.1%**), `sigma_l` (**11.2%**);
- `cao_vac`: `herm` $36.9, 218.6$ (**3.7%**), `sigma_l` (**5.5%**);
- unsubtracted `msbar`: `herm` $37.0, 311.7$ (**25.2%**), `sigma_l` (**27.7%**) — UV negative tail inflates moaton position & dip;
- per-channel `vs_msbar` & `cutoff3d (900 MeV)`: **1 peak only (0.0% dip)** — confirms `2510.06712`'s warning that chiral-symmetry-breaking subtraction erases the moat!

---

## 5. Optical Theorem / Positivity Audit, Renormalization & Convergence

![Renormalization audit and convergence](fig4_renorm_convergence.png)

### 5.1 Optical Theorem / Positivity of the Dynamical Absorptive Matrix

Rotating all three temporal vector/gluon fields as $A_0^E = i A_0^M$ ($D_{\rm phys} = \mathrm{diag}(1,1,i,i,i)$) and isolating the **dynamical absorptive part** $-\mathrm{Im}[D_{\rm phys}(\Gamma^{(2)} - H_0)D_{\rm phys}]$ (separating the static non-Hermitian $\mathcal{CK}$ mixing entry $H_0[3,4] = +45445.2i$ from dynamical dissipation):
- **2f QMV (no Polyakov loop):** **100% strictly positive semidefinite** across the entire $\Delta p=5, \Delta\omega=2$ zoom grid ($\min\mathrm{eig} = +1.326\times10^{-9} \ge 0$; `+5.805` at `hw=1.0`).
- **2+1f PQMV (spacelike, `vs_msbar_o4`):** **All 5 eigenvalues are strictly positive!** At $h_\omega=2.0, \delta T=0.5, (\omega,p)=(50,150)$:
  - Full $5\times5$ dynamical matrix: $\mathrm{eig} = [+934.7, +8532.1, +19236.5, +34441.9, +125081.8]$;
  - $3\times3$ matter subblock: $[+7549.1, +29459.4, +122546.1]$;
  - $2\times2$ Polyakov $A_0^3\text{–}A_0^8$ subblock: $[+9463.6, +19208.7]$ (and $[+3951.7, +5611.6]$ at $(3,30)$).
  - *(Using raw $-\mathrm{Im}[D_{\rm phys}\Gamma^{(2)}D_{\rm phys}]$ yields a spurious negative eigenvalue $-45646.9$ solely from static $H_0[3,4] = +45445.2i$. In the timelike `msbar` check above, the $3\times3$ matter block remains $\ge -1.23\times10^{-9}$, while $\mathrm{Im}\,B_{S0}^{(3,8)}$ generates a negative eigenvalue in the $5\times5$ matrix because the complex color chemical potentials mix $\sigma_l$ with $A_0^{3,8}$.)*

### 5.2 Renormalization & 3D Cutoff Audit (`2+1f moat T=60, muB=1000, hw=0`, Fig. 4a)

| Scheme ($\Lambda/M$ [MeV]) | $Z_{\sigma_l}^\perp$ | $Z_5^\perp$ (raw) | $Z_5^\perp$ (WT-restored) | $Z_\pi^\perp$ | $B_{00}(0,0.1)$ [$\text{MeV}^2$] |
|---|---:|---:|---:|---:|---:|
| `vs_msbar_o4` (300) | -0.112 ($p_M=170,d_M=0.0078$) | -0.099 ($p_M=160,d_M=0.0066$) | — | -0.114 | 0 |
| `cao_vac` (300) | -0.109 ($p_M=170,d_M=0.0073$) | -0.095 ($p_M=160,d_M=0.0061$) | — | -0.114 | 0 |
| `msbar` (300) | -0.112 ($p_M=300,d_M=0.0257$) | -0.099 ($p_M=290,d_M=0.0233$) | — | -0.114 | 0 |
| `vs_msbar` (300, per-ch) | +0.307 ($p_M=0$) | +0.317 ($p_M=0$) | — | -0.114 | 0 |
| `cutoff3d` (650) | +0.173 | -0.925 | +0.184 | -0.256 | -8020 |
| `cutoff3d` (900) | +0.239 | -3.021 | +0.249 | -0.191 | -10146 |
| `cutoff3d` (1200) | +0.270 | +3.143 | +0.280 | -0.158 | -12101 |
| `cutoff3d` (1600) | +0.287 | +2.005 | +0.296 | -0.139 | -14097 |
| `cutoff3d` (2000) | +0.294 | +1.653 | +0.304 | -0.130 | -15663 |
| `none` (thermal only) | -2.690 ($p_M=400,d_M=0.549$) | -2.645 ($p_M=400,d_M=0.550$) | — | -3.099 | 0 |

The per-channel `vs_msbar` shift equals the exact chiral-breaking offset $+g_m^2/(8\pi^2) = +0.420$. Sharp 3D cutoff breaks the $B_{00}(0,p\to0)=0$ Ward identity by $-8020$ to $-15663\text{ MeV}^2$, causing $Z_5^\perp$ (raw) to jump wildly; subtracting $B_{00}(0,0.1)$ restores monotonic convergence as $\Lambda\to\infty$ straight into `vs_msbar` ($+0.307/+0.317/-0.114$).

### 5.3 Convergence Tables (One Size Beyond Relied Resolution, Fig. 4b–c)

- **Composite GL quadrature `n_panel` (rel. err. in $\rho_{\sigma_l\sigma_l}$ vs. `n_panel=96`, $\epsilon=0$):**
  - 2+1f PQMV ($50, 150$): `16`: $1.65\times10^{-5}$, `24`: $3.37\times10^{-6}$, `32`: $1.08\times10^{-6}$, `48`: $2.06\times10^{-7}$, `64`: $5.61\times10^{-8}$, `96`: $0$.
  - 2f QMV ($27, 241$): `16`: $3.05\times10^{-5}$, `24`: $6.23\times10^{-6}$, `36`: $1.24\times10^{-6}$, `48`: $3.80\times10^{-7}$, `64`: $1.04\times10^{-7}$, `96`: $0$.
- **Retarded regulator $\epsilon \to 0^+$ (rel. err. vs. exact Sokhotski–Plemelj $\epsilon=0$ at $n_{\rm panel}=96$):**
  - 2+1f PQMV ($50, 150$): `1.0`: $1.59\times10^{-2}$, `0.1`: $1.59\times10^{-3}$, `0.01`: $1.59\times10^{-4}$, `0.001`: $1.59\times10^{-5}$, `0.0`: $5.61\times10^{-8}$ (exact $\mathcal{O}(\epsilon)$ scaling).
  - 2f QMV ($27, 241$): `1.0`: $3.04\times10^{-2}$, `0.1`: $3.10\times10^{-3}$, `0.01`: $3.11\times10^{-4}$, `0.001`: $3.09\times10^{-5}$, `0.0`: $1.04\times10^{-7}$.
- **Momentum-grid spacing convergence on the `2f QMV hw=2.5, w=27 MeV` double peak:**
  - `dp=15.0, np=24`: `herm` $(43.48, 238.36)$, dip $0.0909$; `sigma_l` $(43.91, 241.30)$, dip $0.1124$;
  - `dp=10.0, np=36`: `herm` $(40.89, 238.58)$, dip $0.0909$; `sigma_l` $(41.08, 241.50)$, dip $0.1124$;
  - `dp=5.0,  np=48`: `herm` $(36.96, 238.71)$, dip $0.0911$; `sigma_l` $(37.03, 241.63)$, dip $0.1124$;
  - `dp=2.5,  np=48`: `herm` $(36.00, 238.75)$, dip $0.0911$; `sigma_l` $(36.09, 241.65)$, dip $0.1126$;
  - `dp=2.5,  np=96`: `herm` $(36.00, 238.75)$, dip $0.0911$; `sigma_l` $(36.09, 241.65)$, dip $0.1126$ (identical to 4 digits!).

---

## 6. Key Limitations & Open Questions

1. **Effective model vs. full QCD:** 1-loop RPA in PQMV/QMV neglects meson-loop backreaction, momentum-dependent Yukawa couplings, gluon propagators, and critical slowing down beyond mean-field/RPA scaling (`2412.15949`, `2510.06712`).
2. **2+1f vs. 2f double-peak gap:** For Cao's 2+1f parameters ($g_m=5.756$), $Z_5^\perp > 0$ at every CEP, so no double peak appears near the CEP; explicit double peaks occur in 2f QMV ($h=7.5$) in fixed-$\omega$ slices of its crossover moat regime. Testing whether full 2+1f fRG-QCD (where the CEP sits deeper in the moat region, $Z^\perp < 0$, with $m_l \sim 300$ MeV) exhibits the same mixing-carved double peak remains open.
3. **Static non-Hermitian $\mathcal{CK}$ vs. timelike vacuum subtraction:** While the spacelike dynamical absorptive matrix $-\mathrm{Im}[D_{\rm phys}(\Gamma^{(2)}-H_0)D_{\rm phys}]$ is strictly positive definite in all 5 channels of 2+1f PQMV, the static non-Hermitian entry $H_0[3,4]$ remains purely imaginary, and subtracting $\mathrm{Im}\,B^{\rm vac}(q_E^2;m_0)$ in `vs_msbar_o4` above $\omega > \sqrt{p^2+4m_0^2}$ produces a spurious negative imaginary part (cured in the timelike region by pure `msbar`).
4. **No finite-momentum instability preemption at global minima:** Within these models and parameters, the global-minimum homogeneous CEP is never preempted by $\lambda_{\rm soft}(0, p_M) \le 0$ (though mixing narrows the gap and produces a shallow moat).

---

## References (Opened & Consulted)

- `arXiv:2308.16244`: *Medium induced mixing, spatial modulations and critical modes in QCD* (PQM/PQM$_V$ $\mathcal{CK}$-symmetric Hessian, avoided crossing, complex regimes, CEP benchmark).
- `arXiv:2412.15949`: *The QCD moat regime and its real-time properties* (real-time pion/sigma spacelike moaton peak).
- `arXiv:2504.18874`: *Moat regimes within a 2+1 flavor Polyakov-quark-meson model* (Cao 2+1f PQMV parameter table, `cao_vac` Eqs. (39)–(40), moat re-entrance).
- `arXiv:2510.06712`: *Dissecting the moat regime at low energies I: Renormalization and the phase structure* (2f QM CEP benchmark, O(4)-symmetric `vs_msbar` Eq. (27), renormalization-scheme sensitivity).
- `arXiv:2612.26481`: *Probing moat regime via baryon number correlations* (baryon-number correlator resummation structure Eq. (37)).
