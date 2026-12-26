# Real-Time Evolution of Critical Baryon Correlations Through Freeze-Out (PC-008508)

## 1. Executive Summary

We solve the linearized fluctuating **Hydro+ / coupled Model H** equations for the conserved hydrodynamic multiplet $\delta U = (\delta\epsilon, \delta n, \delta g_\perp, \delta g_\eta)^T$ on both (i) a Bjorken $0+1$D expanding background along realistic isentropic QCD cooling trajectories and (ii) a $1+1$D boost-invariant, azimuthally symmetric Woods–Saxon radial-flow background, using continuum $(2+1)$-flavor lattice QCD thermodynamics (`1309.5258`, `2402.08636v3`) coupled to the exact-derivative 3D Ising equation of state (`2508.19237v2`). For every trajectory we compute **both**:

1. the equal-time covariance $W_{nn}(\tau_f, \mathbf Q)$ (plus isolated positive critical excess $W_{nn}^{\rm crit}(\tau_f, \mathbf Q)$, real-space correlator $\tilde W_{nn}^{\rm crit}(\tau_f, \Delta x)$, and net-proton acceptance integrals for $y_{\max}=1.0, 0.5$); and
2. the **unequal-time** connected correlation function $W_{nn}(\tau, \tau'; \mathbf Q) = \sqrt{\tau\tau'}\,[G^R(\tau,\tau';\mathbf Q)\,C(\tau',\tau';\mathbf Q)]_{nn}$ via the exact real-time retarded propagator $G^R(\tau,\tau';\mathbf Q)$ (validated against the exact Onsager baryon diffusion rate $D_{\rm eff}=D_B(Q)Q^2$ to $2.9\times 10^{-16}$, static fluctuation-dissipation / KMS theorem to $<10^{-12}$, Lyapunov equation to $2.9\times 10^{-13}$, exact baryon conservation, Sogabe–Yin `2111.14667` diffusive limit to $3.0\times 10^{-5}$, and Pradeep et al. `2204.00639` Fig. 7).

**Main physical conclusions (post-audit corrected run):**

- **Quantitative freeze-out comparison to equilibrium (Model H, $D_0=0.5\text{ fm}$, $\Delta T_f = 6\text{ MeV}$):**
  - **CEP-C $(T_c,\mu_{Bc})=(115.98, 500)\text{ MeV}$** (`2402.08636v3` Fig. 12, $\tau_f=11.18\text{ fm}$, $\xi_{\max}=4.31\text{ fm}$): acceptance-integrated full baryon variance reaches only **$R_{\rm full/eq}(y_{\max}=1)=0.230$** ($Q=0$: $0.210$; $y_{\max}=0.5$: $0.255$). By contrast, non-conserved **Model A** on the identical trajectory recovers **$0.631$** ($\Gamma_0=1\text{ fm}^{-1}$, **$2.7\times$ higher**) and **$0.802$** ($\Gamma_0=8\text{ fm}^{-1}$, **$3.5\times$ higher**).
  - **CEP-A $(89.93, 600)\text{ MeV}$** (`2508.19237v2`, $\tau_f=6.28\text{ fm}$, $\xi_{\max}=4.95\text{ fm}$): **$R_{\rm full/eq}(y_{\max}=1)=0.342$** (Model H) vs **$0.582$** (Model A, $\Gamma_0=1$) and **$0.804$** ($\Gamma_0=8$).
  - **CEP-B $(107.00, 635)\text{ MeV}$** (`2512.03614` fRG CEP, $\tau_f=2.31\text{ fm}$, $\xi_{\max}=3.29\text{ fm}$): because the short fireball lifetime $\tau_f\approx 2.3\text{ fm}$ is comparable to the Model A relaxation time $\tau_{A1}\approx 1.98\text{ fm}$, integrated ratios are close (**$0.490$** for Model H vs **$0.509$** for Model A $\Gamma_0=1$, diverging to **$0.651$** for $\Gamma_0=8$), yet the wavenumber shape and real-space tail remain qualitatively opposite.
- **Direct test of the `2512.03614` claim of "mild critical slowing down at freeze-out":** Scanning along the chemical freeze-out curve confirms that **Model A** exhibits rapid relaxation ($\tau_{A1}\approx 1.94\text{–}2.55\text{ fm}$), recovering $R_{\rm full/eq}=0.564\text{–}0.654$ ($\Gamma_0=1$) and $0.788\text{–}0.828$ ($\Gamma_0=8$) on CEP-C. Under conserved **Model H** with Kawasaki scaling ($\Gamma_Q \propto Q^2\xi^{-1}$ for $Q\xi\ll 1$, $\propto Q^3$ for $Q\xi\gg 1$), the exact same long-lived hydrodynamic trajectories remain strongly out of equilibrium ($R_{\rm full/eq}=0.185\text{–}0.486$ on CEP-C; $0.331\text{–}0.631$ on CEP-B).
- **Qualitative smoking-gun signatures distinguishing Model H from Model A:**
  1. **Peaked $Q$-spectrum** of the isolated critical mode ($Q_{\rm peak}=0.200\text{–}0.300\text{ fm}^{-1}$ for Model H vs strictly $Q_{\rm peak}=0$ for Model A).
  2. **Negative real-space correlation tail** required by baryon conservation ($\min \Delta x^2 \tilde W_{nn}^{\rm crit} < 0$ for all three CEPs in Model H, vs strictly positive in Model A).
  3. **Slowly decaying, spreading unequal-time memory** from the critical peak ($\tau_{\rm peak}\to\tau_f$): on CEP-C ($\Delta\tau=5.74\text{ fm}$), $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};Q) = 0.394$ ($Q=0.25$), $0.132$ ($Q=0.5$), $0.0015$ ($Q=1.0$); in real space the positive peak drops from $6.69\times 10^{-4}$ ($\Delta x=2.3\text{ fm}$) to $2.27\times 10^{-4}$ ($\Delta x=5.3\text{ fm}$) while the negative dip propagates outward.
  4. **Memory overshoot above freeze-out equilibrium:** immediately below crossover ($\Delta T_f = 2\text{ MeV}$ on CEP-C; $\Delta T_f = 2\text{–}9\text{ MeV}$ on CEP-B), the surviving critical excess exceeds the instantaneous freeze-out equilibrium ($R_{\rm crit^+/eq} = 1.22$ on CEP-C at $\Delta T_f=2\text{ MeV}$; $1.44\text{–}1.74$ on CEP-B for $\Delta T_f=2\text{–}9\text{ MeV}$). Even on CEP-A at $T_f < T_c$ where $c_p^{\rm sing} < 0$, the slow mode ratio $R_{mm}=W_{mm}/W_{mm}^{\rm eq}$ overshoots unity ($1.18\text{–}1.25$ at $Q\le 0.25\text{ fm}^{-1}$).
- **1+1D radial flow & mapping sensitivity:** On central Au+Au Woods–Saxon streamlines (CEP-C, zero floor hits, $N_B$ conserved to $+0.065\%$ through $\tau=12\text{ fm}$), the center ($r_i=0$, $v_r=0$) reproduces Bjorken $0+1$D to $0.06\%$ ($0.2296$ vs $0.2297$). Moving toward the corona ($r_i=5.5\text{ fm}$, $v_r^{\max}=0.201$, $\tau_f=5.77\text{ fm}$ vs $11.02\text{ fm}$), Model A drops $-23.6\%$ ($0.625\to 0.477$) from shorter cooling time, while Model H rises $+9.0\%$ ($0.230\to 0.250$) due to reduced $1/\tau$ dilution. Critical-exponent RG corrections ($z_H=3.048, x_\eta=0.068$) and critical bulk viscosity ($\zeta_{\rm crit}$) affect $R_{\rm full/eq}$ by $<0.1\%$; longitudinal Bjorken redshifting induces a $1.67\times$ orientation anisotropy at $Q=0.5\text{ fm}^{-1}$ ($0.609$ for $\mathbf Q\parallel\hat\eta$ vs $1.015$ for $\mathbf Q\perp\hat\eta$); and correlation-length saturation is numerically exact for $\xi_{\rm cap}\ge 5\text{ fm}$.

---

## 2. Theoretical Framework & Numerical Method

### 2.1 QCD-Mapped 3D Ising Equation of State (`qcd_ising_hydro_eos.py`)

Total pressure is $P(T,\mu_B) = P_{\rm lat}(T,\mu_B) + P_{\rm sing}(T,\mu_B)$:

- **Regular part $P_{\rm lat}(T,\mu_B)$:** continuum $(2+1)$-flavor lattice QCD zero-density trace anomaly from Borsanyi et al. (`1309.5258`, Eq. (2), Table 1) extended to finite $\mu_B$ via the $T'$-expansion of Kahangirwe et al. (`2402.08636v3`, Eqs. (4), (7), (8), Tables 1–2):
  $$n_B^{\rm lat}(T,\mu_B) = T^2\mu_B\,\chi_2^B(T'(T,\mu_B)), \qquad T' = T\!\left[1 + \kappa_2^{BB}(T)\left(\frac{\mu_B}{T}\right)^2\right].$$
  *Literature note:* we use **`2402.08636v3`** Eq. (8) for $\kappa_2^{BB}(x)$ ($x=T/200\text{ MeV}$): $(A_1 b_0 x + a_2 x^2 + a_3 x^3 + A_2 x^4)/(b_0 + b_1 x + x^2)$ with $A_1=1/(6 m_p/200)$, $A_2=1/(54 d_3 d_4^2)$, $a_2=0.652$, $a_3=-2.60$, $b_0=21.4$, $b_1=-9.81$, which fixes the spurious pole near $T\approx 158\text{ MeV}$ present in v1's Table 2 typo.
- **Singular part $P_{\rm sing}(T,\mu_B)$:** exact degree-4 automatic-differentiation (`Jet2`) 3D Ising Schofield scaling EoS (`ising_eos.py`, bundled verbatim from `2508.19237v2`), plus exact analytic $2\times 2$ Schofield Jacobian (`_sing_sn_fast`) used inside the isentrope root-finder (verified against `Jet2` to $\le 7.2\times 10^{-13}$ relative error).
- **Correlation length:** `2508.19237v2` Eqs. (7)–(9), $\xi_{\rm Ising}^2 = R^{-2\nu} g_\xi(\theta)$ with $\mathcal{O}(\epsilon^2)$ integral $I = \int_0^1 \ln[x(1-x)]/[1-x(1-x)]\,dx = -2.34390723868946$, combined as $\xi = \sqrt{\xi_0^2 + \min(f_\xi \xi_{\rm Ising},\,\xi_{\rm cap})^2}$ with baseline $\xi_0=0.5\text{ fm}$, default $f_\xi=0.5$.
- **Benchmark CEPs** (default mapping $w=5, \rho=1, \alpha_2=0^\circ$, all thermodynamically stable with $c_s^2>0, c_p>0, c_V>0, \chi_{nn}>0$ along every trajectory):
  - **CEP-A** (`2508.19237v2`, quadratic map): $(T_c,\mu_{Bc}) = (89.93, 600.0)\text{ MeV}$, $\alpha_1=16.61^\circ$.
  - **CEP-B** (`2512.03614` fRG CEP, linear map + fRG crossover curve $T_0=156\text{ MeV}, \kappa_2=0.0153$): $(T_c,\mu_{Bc}) = (107.00, 635.0)\text{ MeV}$, $\alpha_1=10.43^\circ$.
  - **CEP-C** (`2402.08636v3` Fig. 12, quadratic map): $(T_c,\mu_{Bc}) = (115.98, 500.0)\text{ MeV}$, $\alpha_1=12.31^\circ$.

Chemical freeze-out curves are parameterized as $T_f(\mu_B) = T_{\rm co}(\mu_B) - \Delta T_f$ with canonical $\Delta T_f = 6\text{ MeV}$ (also scanning $\Delta T_f = 0, 2, 4, 6, 9\text{ MeV}$).

### 2.2 Coupled $4\times 4$ Linearized Fluctuating Hydro+ / Model H (`hydro_modelh.py`)

Following An, Basar, Stephanov & Yee (`1912.13456`, Eqs. (16)–(27), (49)–(51), (155)–(157)), we evolve the conserved local-rest-frame density vector $\delta U = (\delta\epsilon, \delta n, \delta g_\perp, \delta g_\eta)^T$ (the orthogonal shear mode $\delta g_\phi$ decouples):
$$\partial_\tau \delta U = -M(\tau, \mathbf Q)\,\delta U + \xi, \qquad \langle \xi(\tau)\xi^\dagger(\tau')\rangle = \frac{2L(\tau,\mathbf Q)}{V_{\rm eff}}\,\delta(\tau-\tau'),$$
where $M = A_{\rm rev} + D_{\rm diss}$ uses the exact thermodynamic Jacobian $T_2: (\delta m, \delta p) \mapsto (\delta\epsilon, \delta n)$ with $m=s/n$, Ornstein–Zernike $c_p^{\rm eq}(Q) = c_p^{\rm reg} + c_p^{\rm sing,-} + c_p^{\rm sing,+}/(1+Q^2\xi^2)$, and wavevector redshifting $Q_\eta(\tau) = k_\eta/\tau$.

- **Model H transport:** with dimensionless chemical potential $\alpha=\mu_B/T$, the Onsager baryon conductivity is $\lambda_B(Q) = T\sigma_B(Q) = \lambda_{\rm reg} + \lambda_{\rm crit}(Q)$ (units $[\text{fm}^{-2}]$, giving $L_{11}=\lambda_B Q^2$ in $[\text{fm}^{-4}]$ and exact fixed-$p$ relaxation rate $(T_2^{-1} L T_2^{-T})_{00}/W_{mm} = D_B(Q)Q^2$):
  $$\lambda_{\rm reg} = \frac{T^2 n^2}{w^2}\max(c_p^{\rm reg}+c_p^{\rm sing,-},0)\,D_0, \qquad \lambda_{\rm crit}(Q) = \frac{T^2 n^2}{w^2}\frac{c_p^{\rm sing,+}}{1+x^2}\,\frac{D_0 \xi_0}{\xi}\left(\frac{\xi_0}{\xi}\right)^{z_H-3}\frac{K(x)}{x^2}, \qquad x = Q\xi,$$
  $$K(x) = \frac{3}{4}\!\left[1 + x^2 + \left(x^3 - \frac{1}{x}\right)\arctan x\right] \underset{x\to 0}{=} x^2 + \frac{3}{5}x^4 - \frac{1}{7}x^6 + \frac{1}{15}x^8 - \frac{3}{77}x^{10}+\cdots,$$
  baseline $D_0=0.5\text{ fm}$, $\eta/s = 0.08 (\xi/\xi_0)^{x_\eta}$, $\zeta_{\rm reg}/s=0.05$, and Onuki/Hydro+ critical bulk viscosity $\zeta_{\rm crit}(Q) = c_\zeta \frac{T}{4\pi\Gamma_\xi \xi^3}(c_p^{\rm sing,+}/c_p^{\rm tot})^2(\xi/\xi_0)^{-\alpha/\nu}/(1+x^2)$ (default $c_\zeta=1$, $z_H=3$, $x_\eta=0$; RG check $z_H=3.048, x_\eta=0.068, \alpha/\nu=0.174$).
- **Model A comparison** (`2204.00639` Eq. (10), `2512.03614`): non-conserved relaxation on $\delta m$ at rate $\gamma_A(Q) = \frac{\Gamma_0}{2}(\xi_0/\xi)^{z_A}(1+Q^2\xi^2)$ ($\Gamma_0 = 1.0, 8.0\text{ fm}^{-1}$; $z_A=2.0$ or $2.024$) coupled to the identical ideal/viscous $(\delta p, \delta g)$ fluid sector.
- **Equal-time and exact unequal-time correlators:** Using an unconditionally stable, PSD- and Hermitian-preserving Cayley-midpoint propagator $U_k = (I+\frac{\Delta\tau}{2}M_m)^{-1}(I-\frac{\Delta\tau}{2}M_m)$:
  $$C_{k+1} = U_k C_k U_k^\dagger + \Delta\tau\,B_k\,(2L_m/\tau_m)\,B_k^\dagger, \qquad B_k = \left(I+\tfrac{\Delta\tau}{2}M_m\right)^{-1},$$
  $$G^R(\tau_{k+1},\tau';\mathbf Q) = U_k\,G^R(\tau_k,\tau';\mathbf Q), \qquad W(\tau,\tau';\mathbf Q) = \sqrt{\tau\tau'}\,G^R(\tau,\tau';\mathbf Q)\,C(\tau',\tau';\mathbf Q).$$
  The isolated strictly positive critical mode ($\delta n_{\rm crit}=n_m\delta m_{\rm sing}$) is evolved alongside with exact $1/\tau$ Bjorken dilution, redshifting, and rate $\gamma(Q)$ ($G^R_m(\tau,\tau') = \exp[-\int_{\tau'}^\tau (\gamma/2)\,d\tilde\tau]$).
- **Acceptance integral & real-space transform:** Proton-yield fluctuations use the `2204.00639` Eq. (62) freeze-out Cooper–Frye acceptance kernel $K(Q; y_{\max}, \tau_f, T_f)$ integrated over $Q$. Spatial transforms $\tilde W_{nn}^{\rm crit}(\Delta x)$ use a wide $Q_{\max}=16\text{ fm}^{-1}$ grid ($N_Q=641$) with a smooth cosine taper on $[0.75, 1.0]\,Q_{\max}$ to eliminate Gibbs ringing.
- **1+1D radial flow (`RadialHydro1p1D`):** Conservative Kurganov–Tadmor SSP-RK2 solver for ideal boost-invariant, azimuthally symmetric relativistic hydrodynamics with central Au+Au Woods–Saxon profile ($R_{\rm WS}=6.38\text{ fm}$, $a_{\rm WS}=0.535\text{ fm}$, $T_{\rm bg}=82\text{ MeV}$, $T_{\min}=80\text{ MeV}$, $N_r=200$, $r_{\max}=16\text{ fm}$, $\Delta\tau=0.02\text{ fm}$). Below $T_{\min}=80\text{ MeV}$ (where the 3D Ising first-order region begins), the 1D isentropic EoS table is extended smoothly down to $10^{-3}\epsilon(80\text{ MeV})$ via an exact constant-$c_{\rm bar}=P_0/\epsilon_0$ barotropic tail ($n,s\propto\epsilon^{1/(1+c_{\rm bar})}$, $T,\mu\propto\epsilon^{c_{\rm bar}/(1+c_{\rm bar})}$, preserving $s/n=m$ identically) so outer cells cool naturally with **`floor_hits = 0`**. Along streamlines, the exact uniform-$m$ isentropic identity $\alpha_p w a_r + \partial_r\alpha = 0$ removes any spurious $\partial_r m$ coupling while retaining the true radial acceleration coupling on $\delta g_\perp$.

---

## 3. Verification & Benchmarks

### 3.1 Analytic & Limit Checks (`verify_basics.py`) — All 5/5 PASS

| Test | Result | Tolerance / Metric |
|---|---|---|
| `test_kawasaki_taylor` | PASS | Exact series matches closed-form at $x\to 0.05$ |
| `test_thermo_identities_fd` | PASS | $H_{nn}$ reconstruction err $=0.0\times 10^0$; $c_s^2=0.1413$, $c_p/s=2.563$ |
| `test_static_fdt_and_kms` | PASS | Model H & Model A static FDT and unequal-time KMS err $<10^{-12}$ (continuous Lyapunov err $2.91\times 10^{-13}$) |
| `test_bjorken_conservation_and_limits` | PASS | **Exact $\lambda_B$ diffusion rate err $=2.9\times 10^{-16}$** (scalar & batch); $n$ conservation $1.2\times 10^{-15}$, $s/n$ drift $6.9\times 10^{-4}$ (spline interp), vectorized vs scalar err $1.1\times 10^{-14}$ (H) / $6.3\times 10^{-16}$ (A), Sogabe–Yin `2111.14667` diffusive propagator err $2.99\times 10^{-5}$ |
| `test_radial_to_bjorken_limit` | PASS | Uniform 1+1D radial hydro matches Bjorken: $T$ err $9.98\times 10^{-6}$, $W_{nn}$ err $5.61\times 10^{-4}$, $\max|v_r|=0$, `floor_hits=0`, $N_B$ drift $5.15\times 10^{-5}$ |

*Post-audit fixes verified by `@verify-crit`:* (1) restored the missing factor of $T$ in Onsager baryon conductivity $\lambda_B = (T^2 n^2/w^2) c_p D_B$ in both `build_4x4_system` and `_build_4x4_batch` (previously too fast by $1/T\approx 1.83\text{–}2.59\times$, shifting $R_{\rm full/eq}^H$ by $-2.6\%$ to $-4.9\%$); (2) enforced $\alpha_p w a_r + \partial_r\alpha = 0$ on uniform-$m$ isentropic streamlines (`dm_coeff = 0`); (3) added the smooth barotropic low-$T$ tail below $80\text{ MeV}$ eliminating outer floor clamping (`floor_hits = 0`; $N_B$ drift reduced from $+110.7\%$ to $+0.065\%$ through $\tau=12\text{ fm}$, and $-14.1\%$ by $\tau=16\text{ fm}$ as the blast wave exits the open boundary $r_{\max}=16\text{ fm}$).

### 3.2 Benchmark Against Pradeep et al. (`2204.00639` Sec. III.3, Fig. 7) (`bench_2204.py`)

Using the toy $c_V(T)$ EoS of `2204.00639` App. A ($\tau_f=8.97\text{ fm}$ at $T_f=140\text{ MeV}$; $\xi_{\max}=3\text{ fm}$):
- Normalized variance $\tilde\omega_p = \omega_p / \omega_p^{\rm nc}$ at $\xi_{\max}=3\text{ fm}$:
  - Equilibrium: $1.80$ ($T_f=140\text{ MeV}$), $7.51$ ($156\text{ MeV}$).
  - Model H (`2204.00639` Eq. (53), no dilution/redshift): $D_0=0.25\text{ fm}\to 1.08$ ($140$), $1.12$ ($156$); $D_0=1.0\text{ fm}\to 1.25$ ($140$), $1.41$ ($156$).
  - Model H **with** longitudinal redshifting: $D_0=1.0\text{ fm}\to 1.62$ ($140$, $+30\%$ boost from $k_\eta/\tau$ shifting peak modes into slower $Q$), $1.56$ ($156$).
  - Model A: $\Gamma_0=1.0\text{ fm}^{-1}\to 2.61$ ($140$), $3.09$ ($156$); $\Gamma_0=8.0\text{ fm}^{-1}\to 1.87$ ($140$), $9.41$ ($156$).
- Shape & rapidity correlator ($\xi_{\max}=3, D_0=1, T_f=140$): Model H peaks at $Q_{\rm peak}=0.425\text{ fm}^{-1}$ ($\phi_{\rm peak}=2.589$, $\phi(0)=1.019$); $C_p^H(0)=1.597$ with conservation negative dip $C_p^{H,\min}=-0.174$ (vs Model A $\phi(0)=2.619$, $C_p^{A,\min}=+0.004$). Note: in `bench_2204.py`'s untapered transform, $\min r^2\tilde\phi_A=-0.0238$ was finite-cutoff Gibbs ringing (eliminated in `run_pc008508.py` via cosine taper at $Q_{\max}=16\text{ fm}^{-1}$), whereas Model H's dip is physical.

### 3.3 Convergence Tables (CEP-C, Model H $D_0=0.5\text{ fm}$ — One Size Beyond Relied-Upon Grid)

**Time step** (rely on $n_{\rm steps}=800$, check $1600$):

| $n_{\rm steps}$ | $\Delta\tau$ [fm] | $R_{\rm full/eq}(y_{\max}=1)$ | $W_{nn}^{\rm full}(0.5)$ | $W_{nn}^{\rm crit+}(0.25)$ |
|---:|---:|---:|---:|---:|
| 200 | 0.05090 | 0.2297419 | $5.554321\times 10^{-2}$ | $8.647250\times 10^{-3}$ |
| 400 | 0.02545 | 0.2297446 | $5.553998\times 10^{-2}$ | $8.647047\times 10^{-3}$ |
| **800** | **0.01273** | **0.2297454** | **$5.553909\times 10^{-2}$** | **$8.647124\times 10^{-3}$** |
| 1600 | 0.00636 | 0.2297455 | $5.553889\times 10^{-2}$ | $8.647107\times 10^{-3}$ |

Relative change $800\to 1600$: $7.5\times 10^{-7}$ in $R_{\rm full/eq}$, $3.5\times 10^{-6}$ in $W_{nn}^{\rm full}(0.5)$.

**Momentum grid / cutoff** (rely on $N_Q=321, Q_{\max}=8\text{ fm}^{-1}$, check $641, 12\text{ fm}^{-1}$):

| $N_Q$ | $Q_{\max}$ [fm$^{-1}$] | $\Delta Q$ [fm$^{-1}$] | $R_{\rm full/eq}(y_{\max}=1)$ | $\tilde W(1\text{ fm})$ | $\tilde W(3\text{ fm})$ | $\tilde W(6\text{ fm})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 81 | 4.0 | 0.05000 | 0.22974536 | $1.388810\times 10^{-5}$ | $1.053626\times 10^{-5}$ | $4.152082\times 10^{-6}$ |
| 161 | 6.0 | 0.03750 | 0.22974536 | $1.388810\times 10^{-5}$ | $1.053626\times 10^{-5}$ | $4.152082\times 10^{-6}$ |
| **321** | **8.0** | **0.02500** | **0.22974536** | **$1.388810\times 10^{-5}$** | **$1.053626\times 10^{-5}$** | **$4.152082\times 10^{-6}$** |
| 641 | 12.0 | 0.01875 | 0.22974536 | $1.388810\times 10^{-5}$ | $1.053626\times 10^{-5}$ | $4.152082\times 10^{-6}$ |

Identical to 7+ significant digits across all four grids.

**1+1D radial hydro grid** (streamline $r_i=2.0\text{ fm}$; rely on $N_r=200$, check $400$):

| $N_r$ | $\Delta\tau$ [fm] | $\tau_f$ [fm] | $r_f$ [fm] | $\max v_r$ | $W_{nn}^{\rm full}(0.5)$ |
|---:|---:|---:|---:|---:|---:|
| 100 | 0.04 | 10.3021 | 2.0406 | 0.02112 | $5.162231\times 10^{-2}$ |
| **200** | **0.02** | **10.3156** | **2.0396** | **0.02072** | **$5.165817\times 10^{-2}$** |
| 400 | 0.01 | 10.3187 | 2.0394 | 0.02064 | $5.167471\times 10^{-2}$ |

Relative change $200\to 400$: $0.030\%$ in $\tau_f$, $0.014\%$ in $r_f$, $0.032\%$ in $W_{nn}^{\rm full}(0.5)$.

---

## 4. Main Results

### 4.1 Equal-Time Freeze-Out Strength vs Equilibrium (All Three Benchmark CEPs)

Canonical Bjorken trajectories ($\tau_i=1.0\text{ fm}$, $w=5, \rho=1, \alpha_2=0^\circ$, $f_\xi=0.5$, $\Delta T_f=6\text{ MeV}$, $\mathbf Q\parallel\hat\eta$):

| Benchmark | $m=s/n$ | $T_i\to T_{\rm pk}\to T_f$ [MeV] | $\mu_f$ [MeV] | $\tau_{\rm pk}/\tau_f$ [fm] | $\xi_{\max}$ [fm] | $R_{\rm full/eq}^H$ ($y=1$/$0.5$/$Q=0$) | $R_{\rm full/eq}^{A1}$ ($y=1$/$Q=0$) | $R_{\rm full/eq}^{A8}$ ($y=1$/$Q=0$) | $Q_{\rm pk}^{\rm crit}$ (H/A1) |
|---|---:|---|---:|---|---:|---|---|---|---:|
| CEP-A $(89.93,600)$ | 6.95 | $110\to 93.0\to 76.2$ | 625.5 | $2.80 / 6.28$ | 4.95 | 0.342 / 0.358 / 0.330 | 0.582 / 0.597 | 0.804 / 0.835 | 0.20 / 0.00 |
| CEP-B $(107.0,635)$ [fRG] | 7.70 | $120\to 111.9\to 108.0$ | 595.1 | $1.70 / 2.31$ | 3.29 | 0.490 / 0.513 / 0.464 | 0.509 / 0.496 | 0.651 / 0.609 | 0.30 / 0.00 |
| CEP-C $(115.98,500)$ | 11.15 | $160\to 119.9\to 106.7$ | 514.5 | $5.44 / 11.18$ | 4.31 | 0.230 / 0.255 / 0.210 | 0.631 / 0.652 | 0.802 / 0.828 | 0.20 / 0.00 |

Full $W_{nn}(\tau_f, Q)/W_{nn}^{\rm eq}(T_f,\mu_f,Q)$ spectrum (`fig1_spectra_and_spatial.png`):
- **CEP-C** Model H: `Q=0: 0.210`, `0.1: 0.235`, `0.25: 0.356`, `0.5: 0.609`, `1.0: 0.808`, `2.0: 0.896` (vs Model A $\Gamma_0=1$: `0.652, 0.614, 0.627, 0.778, 0.873, 0.936`).
- **CEP-A** Model H: `0.330, 0.335, 0.353, 0.433, 0.679, 0.834`; slow mode $R_{mm}^H$ **exceeds 1** at low $Q$ (`1.179, 1.225, 1.247, 1.074, 0.994, 0.978`).
- **CEP-B** Model H: `0.464, 0.466, 0.476, 0.504, 0.571, 0.688` (vs A1: `0.496, 0.496, 0.500, 0.512, 0.566, 0.768`).
- **Freeze-out gap $\Delta T_f$ scan** (CEP-A / CEP-B / CEP-C): At $\Delta T_f=0$ (crossover), $R_{\rm full/eq}^H = 0.107$ (A) / $0.170$ (B) / $0.059$ (C) and $R_{\rm crit^+/eq}^H = 0.047$ (A) / $0.173$ (B) / $0.031$ (C). Moving below crossover, surviving memory exceeds freeze-out equilibrium: CEP-B $R_{\rm crit^+/eq}^H = 1.442$ ($\Delta T_f=2$), $1.743$ ($4$), $1.691$ ($6$), $1.480$ ($9$); CEP-C $1.216$ ($\Delta T_f=2$; Model A1 gives $2.524$). For $\Delta T_f \ge 4$ (CEP-C) and $\ge 2$ (CEP-A), $c_p^{\rm sing} < 0$ at freeze-out so the *equilibrium* positive critical mode vanishes while dynamic memory remains finite ($I_{\rm crit^+}=7.50\times 10^{-12}$ on CEP-C, $7.06\times 10^{-15}$ on CEP-A).
- **Real-space critical correlator $\Delta x^2 \tilde W_{nn}^{\rm crit}(\tau_f, \Delta x)$:** Model H always develops a negative conservation tail: $\min = -3.43\times 10^{-5}$ at $\Delta x = 12.0\text{ fm}$ (CEP-C, peak $+1.54\times 10^{-4}$ at $5.3\text{ fm}$), $-1.81\times 10^{-5}$ at $12.0\text{ fm}$ (CEP-A, peak $+7.83\times 10^{-5}$ at $4.7\text{ fm}$), and $-2.16\times 10^{-6}$ at $6.5\text{ fm}$ (CEP-B, peak $+2.02\times 10^{-5}$ at $1.7\text{ fm}$). For CEP-A and CEP-C the minimum sits at the outer boundary of our $\Delta x \le 12\text{ fm}$ plot window, indicating the negative dip extends slightly past $12\text{ fm}$. Model A remains strictly positive everywhere ($\min = +1.07\times 10^{-7}, +9.98\times 10^{-8}, +5.29\times 10^{-8}$). The tiny short-distance ripple ($\Delta x < 1\text{ fm}$) in CEP-B reflects the broad $\xi_f=0.704\text{ fm}$ tail intersecting the $Q_{\max}=16\text{ fm}^{-1}$ cosine window.

![Equal-time spectra, ratios to freeze-out equilibrium, and real-space critical correlators for CEP-C and CEP-B](fig1_spectra_and_spatial.png)

### 4.2 Unequal-Time Connected Correlator & Real-Time Retarded Propagator

From the critical peak $\tau_{\rm peak}$ to freeze-out $\tau_f$ (`fig2_unequal_time_and_memory.png`):

| Benchmark ($\tau_{\rm pk}\to\tau_f$, $\Delta\tau$) | $Q$ [fm$^{-1}$] | $G^R_{nn}(\tau_f,\tau_{\rm pk};Q)$ | $G^R_m(\tau_f,\tau_{\rm pk};Q)$ | $W_{nn}^{\rm crit+}(\tau_f,\tau_{\rm pk})/W_{nn}^{\rm crit+}(\tau_{\rm pk},\tau_{\rm pk})$ | $W_{nn}^{\rm full}(\tau_f,\tau_{\rm pk})/W_{nn}^{\rm full}(\tau_{\rm pk},\tau_{\rm pk})$ |
|---|---:|---:|---:|---:|---:|
| CEP-C ($5.44\to 11.18$, $5.74\text{ fm}$) | 0.00 / 0.10 / 0.25 / 0.50 / 1.00 / 2.00 | 0.487 / 0.464 / 0.362 / 0.179 / 0.045 / 0.003 | 1.000 / 0.952 / 0.718 / 0.241 / 0.003 / 0.000 | — / — / 0.394 / 0.132 / 0.0015 / — | 0.698 / — / 0.608 / 0.488 / — / — |
| CEP-A ($2.80\to 6.28$, $3.48\text{ fm}$) | 0.00 / 0.10 / 0.25 / 0.50 / 1.00 / 2.00 | 0.446 / 0.434 / 0.375 / 0.238 / 0.094 / 0.016 | 1.000 / 0.967 / 0.800 / 0.387 / 0.020 / 0.000 | — / — / 0.472 / 0.228 / 0.0118 / — | 0.668 / — / 0.629 / 0.564 / — / — |
| CEP-B ($1.70\to 2.31$, $0.61\text{ fm}$) | 0.00 / 0.10 / 0.25 / 0.50 / 1.00 / 2.00 | 0.736 / 0.733 / 0.717 / 0.664 / 0.486 / 0.147 | 1.000 / 0.996 / 0.975 / 0.903 / 0.661 / 0.189 | — / — / 0.296 / 0.274 / 0.200 / — | 0.858 / — / 0.855 / 0.845 / — / — |

Notice $G^R_m(\tau_f,\tau_{\rm pk};0)=1$ identically (exact entropy/baryon conservation), while $G^R_{nn}(\tau_f,\tau_{\rm pk};0)=\tau_{\rm pk}/\tau_f$ identically (exact Bjorken $1/\tau$ dilution: $5.441/11.180 = 0.4867$, $2.802/6.280 = 0.4461$, $1.700/2.311 = 0.7355$). In real space on CEP-C, $\Delta x^2\tilde W_{nn}^{\rm crit}(\tau,\tau_{\rm peak};\Delta x)$ spreads from peak $+6.69\times 10^{-4}$ ($\Delta x=2.3\text{ fm}$, dip $-2.06\times 10^{-4}$ at $11.1\text{ fm}$) at $\Delta\tau=0$, to $+2.92\times 10^{-4}$ ($4.7\text{ fm}$, dip $-9.51\times 10^{-5}$ at $11.9\text{ fm}$) at $\Delta\tau=2.88\text{ fm}$, to $+2.27\times 10^{-4}$ ($5.3\text{ fm}$, dip $-5.88\times 10^{-5}$ at $11.9\text{ fm}$) at $\Delta\tau=5.75\text{ fm}$. On CEP-B ($\Delta\tau=0.61\text{ fm}$), peak moves $1.1\to 1.5\to 1.7\text{ fm}$ and dip shifts $5.5\to 5.9\to 6.1\text{ fm}$.

![Unequal-time decay and real-space diffusive spreading from the critical peak](fig2_unequal_time_and_memory.png)

### 4.3 Model H vs Model A Across the Chemical Freeze-Out Curve (`fig3_freezeout_modelH_vs_modelA.png`)

- **CEP-C** ($\mu_{B,f}=406.0\text{–}534.6\text{ MeV}$, $m=17.0\to 10.15$, $\tau_f=3.88\text{–}13.53\text{ fm}$, $\xi_{\max}=1.57\text{–}45.5\text{ fm}$): Model A stays fast ($\tau_{A1}=1.94\text{–}2.55\text{ fm}$) and recovers $R_{\rm full/eq}=0.564\text{–}0.654$ ($\Gamma_0=1$) / $0.788\text{–}0.828$ ($\Gamma_0=8$). Conserved Model H stays deeply suppressed: $R_{\rm full/eq}=0.185\text{–}0.486$ ($Q=0$: $0.167\text{–}0.464$), monotonically worsening as $\mu_{B,f}$ approaches $\mu_{Bc}=500\text{ MeV}$ and $\tau_f$ grows.
- **CEP-B [fRG]** ($\mu_{B,f}=515.7\text{–}611.4\text{ MeV}$, $m=10.5\to 7.3$, $\tau_f=1.81\text{–}4.49\text{ fm}$, $\xi_{\max}=1.43\text{–}6.19\text{ fm}$): Model H gives $R_{\rm full/eq}=0.331\text{–}0.631$, Model A1 gives $0.432\text{–}0.645$, and Model A8 gives $0.603\text{–}0.770$. The gap narrows at short $\tau_f\approx 2\text{ fm}$ (matching the intuition of `2512.03614` for integrated yields *in Model A* at short lifetime), yet widens at larger $\tau_f$ (e.g. $m=9.5, \tau_f=4.49\text{ fm}$: $H=0.331$ vs $A1=0.432, A8=0.603$).

![Chemical freeze-out scan comparing Model H vs Model A and benchmark against 2204.00639 Fig. 7](fig3_freezeout_modelH_vs_modelA.png)

### 4.4 Transport, Orientation, Mapping Sensitivity & 1+1D Radial Flow (`fig4_radial_and_sensitivity.png`)

**Transport & orientation scan (CEP-C, $y_{\max}=1$):**
- $D_0 = 0.15, 0.25, 0.50, 1.00, 2.00\text{ fm}$: $R_{\rm full/eq} = 0.209, 0.216, 0.230, 0.249, 0.272$; $Q_{\rm peak}^{\rm crit} = 0.30, 0.25, 0.20, 0.15, 0.125\text{ fm}^{-1}$.
- 3D Ising RG exponents ($z_H=3.048, x_\eta=0.068$): $0.2297$ vs Kawasaki $0.2297$ ($<0.05\%$).
- Critical bulk viscosity ($c_\zeta = 0, 1, 2$): $0.2297, 0.2297, 0.2298$ ($<0.05\%$; sound decouples from the slow diffusive mode at freeze-out).
- Shear viscosity ($\eta/s=0.16$ vs $0.08$): $0.234$ vs $0.230$ ($+1.7\%$).
- Wavevector orientation (longitudinal Bjorken redshifting): $\hat\eta$ ($R_{\rm full/eq}=0.230$, $R(Q=0.5)=0.609$), diagonal ($0.247$, $0.758$), $\perp$ ($0.258$, **$1.015$** — $1.67\times$ anisotropy at $Q=0.5\text{ fm}^{-1}$ and local overshoot above 1).
- Model A ($\Gamma_0 = 0.5, 1.0, 2.0, 8.0\text{ fm}^{-1}$; $z_A=2.024$): $0.509, 0.631, 0.724, 0.802$; $z_A=2.024$ gives $0.628$ ($-0.4\%$).

**Mapping sensitivity (CEP-C, $D_0=0.5\text{ fm}$, all stable):**
- Width $w=5\to 10\to 20$: $\xi_{\max}=4.31\to 6.38\to 9.81\text{ fm}$, $R_{\rm full/eq}^H = 0.230\to 0.294\to 0.314$ while $R_{\rm full/eq}^{A1}=0.631\to 0.483\to 0.433$ (wider critical region reduces $\tau_f$ to $7.75\text{ fm}$).
- Aspect ratio $\rho=0.5\to 1\to 2$: $R_{\rm full/eq}^H = 0.235\to 0.230\to 0.228$ ($\le 2\%$).
- Angle $\alpha_2=0^\circ\to 90^\circ$: $R_{\rm full/eq}^H = 0.230\to 0.357$, $A1 = 0.631\to 0.454$ ($\tau_f=11.18\to 7.27\text{ fm}$).
- Prefactor $f_\xi=0.35\to 0.50\to 0.75$: $R_{\rm full/eq}^H = 0.231\to 0.230\to 0.228$ ($<2\%$); Model A shifts sharply $0.693\to 0.631\to 0.532$.
- Hard cap $\xi_{\rm cap}=3, 5, 10, 100\text{ fm}$: $R_{\rm full/eq}^H = 0.230, 0.230, 0.230, 0.230$ (exact critical-slowing-down saturation once $\xi_{\rm cap}\gtrsim 4.3\text{ fm}$).

**1+1D radial-flow background (CEP-C, central Au+Au Woods–Saxon, $N_r=200$, `floor_hits=0`, $N_B$ drift $+0.065\%$ at $\tau=12\text{ fm}$ / $-14.1\%$ at $\tau=16\text{ fm}$ outflow boundary):**

| $r_i$ [fm] | $r_f$ [fm] | $\tau_f$ [fm] | $T_f$ [MeV] | $\max v_r$ | $\xi_{\max}$ [fm] | $R_{\rm full/eq}^H(y=1)$ | $R_{\rm full/eq}^{A1}(y=1)$ | $R_{\rm full}^H(Q=0 / 0.5)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.0 | 0.00 | 11.02 | 106.72 | 0.000 | 4.312 | 0.2296 | 0.6248 | 0.210 / 0.601 |
| 2.0 | 2.04 | 10.32 | 106.72 | 0.021 | 4.312 | 0.2293 | 0.6013 | 0.210 / 0.566 |
| 4.0 | 4.24 | 8.02 | 106.72 | 0.092 | 4.308 | 0.2299 | 0.5300 | 0.211 / 0.439 |
| 5.5 | 6.05 | 5.77 | 106.72 | 0.201 | 4.299 | 0.2503 | 0.4773 | 0.228 / 0.356 |

The central streamline ($r_i=0$) agrees with Bjorken $0+1$D ($H=0.2297, A1=0.6307$) to $0.06\%$ (H) and $0.9\%$ (A1); the opposite trends with $r_i$ (H rising $+9.0\%$, A1 falling $-23.6\%$) reflect shorter cooling times suppressing relaxation in Model A while limiting $1/\tau$ dilution in Model H.

![Transport/orientation sensitivity and 1+1D radial-flow comparison against Bjorken 0+1D](fig4_radial_and_sensitivity.png)

---

## 5. Honest Scope, Caveats & Closest Prior Work

- **What is exact vs approximated:** All static thermodynamic derivatives (`Jet2` + analytic Schofield Jacobian), Kawasaki Taylor expansion, Onsager baryon diffusion rate $D_{\rm eff}=D_B(Q)Q^2$ ($2.9\times 10^{-16}$), Cayley-midpoint positivity/PSD, static FDT/KMS ($<10^{-12}$), Lyapunov fixed point ($2.9\times 10^{-13}$), Bjorken conservation sum rules, Sogabe–Yin diffusive limit ($3.0\times 10^{-5}$), and uniform radial-to-Bjorken reduction are exact/numerically verified. However, the dynamical evolution uses **linearized** fluctuating Hydro+ (no nonlinear mode-coupling loops beyond Kawasaki scaling, no 3- or 4-point cumulants $\kappa_3,\kappa_4$, no 3+1D event-by-event viscous background).
- **EoS & background caveats:** The `2402.08636v3` $T'$-expansion is calibrated to lattice QCD up to $\mu_B/T\lesssim 3.5\text{–}4$ and is extrapolated into the high-$\mu_B/T$ regime at CEP-A $(90,600)$ and CEP-B $(107,635)$. The $1+1$D radial-flow background is ideal relativistic hydrodynamics (without Israel–Stewart/MIS viscous backreaction), uses a smooth barotropic tail below $T=80\text{ MeV}$ to avoid the coexistence jump and floor clamping, and omits post-freeze-out hadronic rescattering / resonance feed-down / thermal smearing beyond the `2204.00639` Cooper–Frye kernel.
- **Comparison with prior literature:**
  - `2204.00639` (Pradeep et al.): toy $c_V(T)$ EoS, single slow mode without full $4\times 4$ $(\epsilon,n,\mathbf g)$ coupling, drops $1/\tau$ dilution and $k_\eta/\tau$ redshifting in Eq. (53), no unequal-time correlator.
  - `2111.14667` (Sogabe & Yin): analytic unequal-time retarded propagator for generic 1D diffusion, without full hydrodynamic coupling or QCD-Ising EoS.
  - `2502.11202` (MUSIC stochastic baryon diffusion) & `2205.12834`: baryon diffusion without full Model H energy-momentum-critical-mode unequal-time propagator and lattice-matched 3D Ising $g_\xi(\theta)$.
  - `2512.03614` (Tan et al., fRG): Model A relaxation estimate concluding mild critical slowing down at freeze-out; we reproduce that qualitative Model A behavior while showing that conserved Model H yields strong suppression (and qualitatively distinct $Q$-peaks and negative spatial tails) on the same trajectories.
  - `2606.03703` & `2608.01957`: restate real-time unequal-time Model H evolution near the QCD CEP through freeze-out as open.

---

## 6. Reproducibility (Self-Contained Bundle, 1 CPU Core)

All code, data files (`ising_eos.py`, `tf_pdg2020.dat` — bundled locally so the fallback lookup in `ising_eos.py:647` is never triggered), precomputed outputs (`results_pc008508.json`, `bench_2204.json`), and figures (`fig1`–`fig4`) reside in `submission/PC-008508/`:

```bash
# Fast unit, Deff, FDT/KMS, conservation, Sogabe-Yin & radial-limit verification (~37 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008508/verify_basics.py

# Benchmark reproducing 2204.00639 Fig. 7 (~30 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008508/bench_2204.py

# Full production run + convergence tables (~8.3 min, 1 core, RAM < 4 GB):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008508/run_pc008508.py

# Regenerate all 4 figures (~2 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-008508/make_figures.py
```

Production run metadata: `wall_time_s = 498.45 s` on 1 CPU core (`hbarc = 197.3269804 MeV fm`, `n_steps_main = 800`, `N_Q_main = 321`, `Q_max_main = 8.0 fm^-1`).
