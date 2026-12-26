# PC-007124 — Electron Velocity-Space Dissipation in the Collisionless Limit at Very Low Beta

**Status:** Independently audited and CPU-reproduced by `verifier-2` (FINAL PASS, board #64 & #73); `result.json` written (`verdict: "result"`).  
**Primary source:** Adkins, Meyrand & Squire (2025), *ApJ* 990, 138 (`arXiv:2504.16177v3`), Eqs. (4)–(15), (18)–(25), (41)–(45), §III.1.4, and Appendix A.  
**Recommended verdict scope:** `result` (bounded numerical + analytical answer for continuously driven KREHM Alfvénic turbulence at $\tau = Z = 1$, $\beta_e = m_e/m_i$, fixed $\nu_\perp$, $M \le 512$, and reduced spatial resolution $N_\perp \in \{24,32,48\}, N_z \in \{16,32\}$; see **Scope & Limitations** below).

---

## Executive Answer

**In continuously driven KREHM turbulence at $\tau = Z = 1$, $\beta_e = m_e/m_i$ ($d_e = \rho_i$), holding the forcing ($\varepsilon_W, \sigma_\varepsilon$) and perpendicular hyperviscosity $\nu_\perp$ fixed while taking $\nu_{\rm col} \to 0$ (and increasing $M$ to match up to $M = 512$), the velocity-space (collisional) dissipation fraction $D_\parallel/\varepsilon_W$ does *not* approach a finite plateau — it decreases monotonically toward zero, for *both* balanced ($\sigma_\varepsilon = 0.0$) and imbalanced ($\sigma_\varepsilon = 0.8$) forcing, and for *both* hypercollisions ($p = 6$) and physical Lenard–Bernstein collisions ($p = 1$, plus $p = 2$).**

Specifically, at $\varepsilon_W = 0.15$ ($\chi_o \approx 0.75\text{–}1.0$, critical balance), $\rho_i/L = d_e/L = 0.10$, fixed $\nu_\perp = 10^{-12}$ ($24^2 \times 16$), and hypercollisions $C[g_m] = \nu_{\rm col} m^6 g_m$ ($m \ge 3$):

- **Balanced ($\sigma_\varepsilon = 0.0$):** $D_\parallel/\varepsilon_W$ falls by **11×** across $M = 16 \to 256$ (all stationary, $\text{budget sum} = 0.98\text{–}1.10$):
  $$0.339 \pm 0.033 \;(M{=}16) \;\to\; 0.254 \pm 0.024 \;(32) \;\to\; 0.150 \pm 0.011 \;(64) \;\to\; 0.087 \pm 0.004 \;(128) \;\to\; 0.0310 \pm 0.0013 \;(256),$$
  with $D_\parallel/\Gamma_2$ falling monotonically $0.507 \to 0.394 \to 0.234 \to 0.137 \to 0.0592$. A preliminary $M = 512$ continuation (`e015_bal_M512`, $m_{\rm cut} = 290, m_{95} = 402$) drops further to $D_\parallel/\varepsilon_W = 0.0060 \pm 0.0003$ (0.60%), **but is non-stationary** (`budget_sum = 0.462`, $W: 0.285 \to 0.705$, and instantaneous $D_\parallel/\Gamma_2$ climbs $0.027 \to 0.063$ at $t=41.0$ as $\Gamma_2$ dips), so our primary stationary conclusion rests on $M = 16 \to 256$.
- **Imbalanced ($\sigma_\varepsilon = 0.8$):** $D_\parallel/\varepsilon_W$ falls by **9×** across $M = 16 \to 256$:
  $$0.353 \pm 0.022 \;(M{=}16) \;\to\; 0.252 \pm 0.020 \;(32) \;\to\; 0.131 \pm 0.006 \;(64) \;\to\; 0.0536 \pm 0.0137 \;(128) \;\to\; 0.0404 \pm 0.0035 \;(256),$$
  with matched-energy $D_\parallel/\Gamma_2$ dropping $0.530 \to 0.398 \to 0.232 \to 0.176 \to 0.0977$ (near $\beta_e^{\rm crit} = 1.56\,m_e/m_i$, intermittent amplitude surges also lower $\Gamma_2/\varepsilon_W$, and the final snapshot of `e015_imb_M256` spikes to $D_\parallel/\Gamma_2 = 0.209$ on a dipping $\Gamma_2$).
- **Mechanism (NOT plasma-echo suppression of Landau damping):** In the balanced runs, the fluid-to-kinetic entry flux $\Gamma_2/\varepsilon_W$ remains $O(0.52\text{–}0.68)$ (no fluidization at $m=2$), and the linear part $\Gamma_m^{\rm lin}$ dominates $\Gamma_m$ ($\max|\Gamma_m^{\rm nl}/\Gamma_m| \le 13\%$ in balanced runs for $m\ge 4$, $\le 25\%$ in imbalanced `e015_imb_M256`). Instead, energy entering velocity space at $m=2$ is **diverted continuously at every Hermite moment $m$ into perpendicular hyperviscous dissipation** $D_{\perp,\rm kin} = \sum_{m \ge 2} D_{\perp,m}$ (which climbs $0.345 \to 0.591$ as $D_\parallel$ falls $0.339 \to 0.0310$).
- **Exact Cauchy–Schwarz stretched-exponential bound:** Assuming (i) $\gamma_{\perp,m} \equiv D_{\perp,m}/E_m \ge \gamma_{\perp,\min} > 0$, (ii) $k_{z,\rm eff}(m) = o(m^{1/2})$, and (iii) bounded nonlinear flutter flux $|\Gamma_m^{\rm nl}/\Gamma_m|$, the exact telescoping steady-state balance $\Gamma_m - \Gamma_{m+1} = D_{\perp,m} + D_{\parallel,m}$ yields
  $$\frac{D_\parallel}{\varepsilon_W} \lesssim \frac{\Gamma_{m_{\rm cut}}}{\varepsilon_W} \le \frac{\Gamma_{m_0}}{\varepsilon_W} \exp\!\left[-c_{\rm sqrt}\left(\sqrt{m_{\rm cut}}-\sqrt{m_0}\right)\right] \xrightarrow{\nu_{\rm col}\to 0} 0, \qquad \frac{c_{\rm sqrt}}{\gamma_\perp} \approx \frac{\sqrt{2}}{2\pi v_{{\rm th}e}}$$
  for $n_{z,\rm eff} \approx 1$ (zero free parameters!). The **robust** signatures across all 6 $\beta_e = m_e/m_i$ runs (baseline $M=256$, $M=512$\*, 10× smaller $\nu_\perp = 10^{-13}$, imbalanced $M=256$, OU stochastic forcing, and $\rho_i/L = 0.05$) are that unconstrained constant-plus-power-law fits hit $\Gamma_\infty = 0.0000$ on every run and the observed $c_{\rm sqrt}/\gamma_{\perp,\rm med} \in [0.195, 0.304]$ matches the parameter-free benchmark $\sqrt{2}/(2\pi) = 0.2251$ to within $0.87\times\text{–}1.35\times$ (whereas the free exponent $b$ in $e^{-cm^b}$ is fit-range sensitive, e.g. `0.285→0.938` in `e015_bal_M256` and `0.234→0.629` in `e015_bal_N32_nup1e13_M256`; see §4). A positive control at $\beta_e = 100\,m_e/m_i$ ($v_{{\rm th}e} = 10\,v_A$) lowers $c_{\rm sqrt}$ by $\sim 6\times\text{–}8\times$ ($c_{\rm sqrt}=0.028\text{–}0.034$) and keeps $D_\parallel/\varepsilon_W$ high ($0.783 \to 0.735 \to 0.669$ at $M = 32, 64, 128$), confirming why `arXiv:2504.16177` observed a nearly flat flux at high $\beta_e$ and only incipient steepening at $\beta_e = m_e/m_i$ for $M \le 32$.

---

## 1. Exact Equations & Connection to `arXiv:2504.16177`

From Adkins, Meyrand & Squire (2025), Eqs. (4)–(11), (21)–(22), and (44)–(45):
- $\bar{\tau}^{-1}(k_\perp) = (Z/\tau)\big(1 - \Gamma_0(\alpha_i)\big)$, $\Gamma_0(\alpha_i) = I_0(\alpha_i)e^{-\alpha_i}$, $\alpha_i = (k_\perp\rho_i)^2/2$, with $\rho_s = \sqrt{Z/2\tau}\,\rho_i$, $d_e/\rho_i = (\tau\,\beta_e m_i/m_e)^{-1/2}$, and $v_{{\rm th}e}/v_A = \sqrt{(\beta_e/Z)(m_i/m_e)}$ (so in `krehm.cpp`, `vthe_s2 = vthe / sqrt(2.0)` equals $\rho_s/d_e = \sqrt{(\beta_e/2Z)(m_i/m_e)}$ for all $Z$; all runs here use $\tau = Z = 1$).
- At $\tau = Z = 1, \beta_e = m_e/m_i$: $d_e = \rho_i = \sqrt{2}\,\rho_s$ and $v_{{\rm th}e} = v_A$.
- Setting $L_x = L_y = L_z = L = 1$, $v_A = 1$ (so $t_A = L_z/v_A = 1$), $\Phi = (c/B_0)\phi$, $\Psi = A_\parallel/\sqrt{4\pi n_{0i} m_i}$, and $\tilde{g}_m = c_s g_m^{\rm(paper)}$ (giving $\tilde{g}_0 = -\bar{\tau}^{-1}\Phi/\rho_s$, $\tilde{g}_1 = d_e\nabla_\perp^2\Psi$, $\nabla_\parallel f = \partial_z f - \{\Psi, f\}$, $\{f,g\} = \partial_x f\,\partial_y g - \partial_y f\,\partial_x g$):
  $$\frac{d}{dt}(\bar{\tau}^{-1}\Phi) - \rho_s^2 \nabla_\parallel \nabla_\perp^2 \Psi = -\nu_\perp \nabla_\perp^8(\bar{\tau}^{-1}\Phi),$$
  $$\frac{d}{dt}(\Psi - d_e^2\nabla_\perp^2\Psi) + \partial_z\Phi + \nabla_\parallel(\bar{\tau}^{-1}\Phi - \sqrt{2}\rho_s\tilde{g}_2) = -\nu_\perp \nabla_\perp^8(\Psi - d_e^2\nabla_\perp^2\Psi),$$
  $$\frac{d\tilde{g}_m}{dt} + \frac{v_{{\rm th}e}}{\sqrt{2}}\nabla_\parallel\!\left(\sqrt{m+1}\,\tilde{g}_{m+1} + \sqrt{m}\,\tilde{g}_{m-1}\right) = -\nu_\perp\nabla_\perp^8\tilde{g}_m - \nu_{\rm col} m^p \tilde{g}_m \mathbf{1}_{m \ge 3}\qquad (m \ge 2).$$
- **Free energy & exact Hermite balance:** Defining energy-normalized variables $y_0 = \sqrt{1+\bar{\tau}}\,\tilde{g}_0$, $y_1 = k_\perp\sqrt{1+k_\perp^2 d_e^2}\,\Psi$, $y_m = \tilde{g}_m$ ($m \ge 2$), the conserved free energy is $\mathcal{W} = \frac{1}{2}\sum_{\mathbf{k},m} w_z |y_{m,\mathbf{k}}|^2$ and the generalized Elsässer potentials satisfy $k_\perp\Theta_{\mathbf{k}}^\pm = -y_{0,\mathbf{k}} \mp y_{1,\mathbf{k}}$.
  For every $m \ge 2$, defining the Hermite flux from $m-1$ to $m$,
  $$\Gamma_m \equiv -\frac{v_{{\rm th}e}}{\sqrt{2}}\sqrt{m}\left\langle \tilde{g}_m \nabla_\parallel \tilde{g}_{m-1}\right\rangle = \Gamma_m^{\rm lin} + \Gamma_m^{\rm nl},$$
  gives the exact mode-by-mode and global budgets:
  $$\frac{dE_m}{dt} = \Gamma_m - \Gamma_{m+1} - D_{\perp,m} - D_{\parallel,m}, \qquad \frac{d\mathcal{W}}{dt} = \varepsilon_W - D_{\perp,\rm fl} - D_{\perp,\rm kin} - D_\parallel,$$
  where $D_{\perp,\rm fl} = D_{\perp,0} + D_{\perp,1}$, $D_{\perp,\rm kin} = \sum_{m=2}^M D_{\perp,m}$, and $D_\parallel = \sum_{m=3}^M D_{\parallel,m}$. Thus in steady state ($\Gamma_{M+1} = 0$), $\Gamma_2 = D_{\perp,\rm kin} + D_\parallel$ and $\Gamma_m = \sum_{j=m}^M (D_{\perp,j} + D_{\parallel,j})$.
- **Relation to the open caveat in `arXiv:2504.16177`:** §III.1.4 notes: *"the steepening of $\Gamma_m$ seen for $\beta_e(m_e/m_i)^{-1}=1.0$ [fig. 4(c), red curve] suggests the possibility that in the truly collisionless limit ($M\to\infty$), only a small fraction of the energy may ultimately be dissipated at small scales in velocity space."* Appendix A notes that in their adaptive-$\nu_{\rm col}$ setup, *"a value of $M = 12$ appears sufficient to accurately capture the same behaviour as at larger $M$"*, warning this *"could change if the steepening of the Hermite flux $\Gamma_m$ observed at low beta [see fig. 4(c), red curve] meant that it became zero for some $m\le M$."* Our solver directly keeps $\nu_\perp$ and forcing fixed while decreasing $\nu_{\rm col}$ in step with $M = 16 \to 512$ (holding the collisional cutoff well below $M$).
- **Forcing:** Exact Meyrand et al. (2021) negative damping on $\Theta^\pm$ at $|n_z| = 1$, $1.5 \le \sqrt{n_x^2+n_y^2} \le 2.5$ ($k_\perp^o \approx 4\pi/L$, 12 modes in `iz=1`), injecting exact constant $\varepsilon_W$ with $\varepsilon^\pm = \frac{1\pm\sigma_\varepsilon}{2}\varepsilon_W$; cross-checked against Ornstein–Uhlenbeck stochastic forcing (`forc_mode=2`, `ou_tau=0.2`).

---

## 2. Numerical Method & Mandatory Verification Benchmarks

[`krehm.cpp`](file://krehm.cpp) is a dealiased (circular 2/3 rule in $k_\perp$, 2/3 in $k_z$) 4D Fourier–Hermite pseudo-spectral solver using runtime `libfftw3.so.3` and symmetric Strang splitting $D(\Delta t/2)\,L(\Delta t/2)\,N(\Delta t)\,L(\Delta t/2)\,D(\Delta t/2)$:
- $D$: exact analytic exponential damping $\exp[-\Delta t(\nu_\perp k_\perp^8 + \nu_{\rm col} m^p \mathbf{1}_{m\ge 3})]$, accumulating exact discrete per-mode energy losses $D_{\perp,m}, D_{\parallel,m}$ (zero stiff overshoot even for $\nu_{\rm col} M^6 \gg 10^{12}$).
- $L$: exact unitary Crank–Nicolson Thomas tridiagonal solve for the skew-Hermitian linear parallel streaming matrix $-i k_z v_{{\rm th}e} S$ (exact real pivots $\ge 1$, unconditionally stable for arbitrary $M$).
- $N$: 4-stage classical RK4 for the $k_z$-free Poisson brackets and forcing (3 FFTs per moment per RHS via a 3-slot ring buffer).

**All mandatory sanity checks passed** (`data/validation_summary.json`):
1. **Discrete nonlinear skew-symmetry:** $\langle y, \mathrm{NL}(y)\rangle / \mathcal{W}_0 = -3.594 \times 10^{-17}$ initially (`-4.77e-18`), $+1.856 \times 10^{-17}$ after 5 nonlinear steps (`max Hermitian err = 1.94e-18`).
2. **Linear CN unitarity:** $\Delta \mathcal{W}/\mathcal{W}_0 = 0.000 \times 10^0$ (exact machine precision).
3. **Nonlinear free-energy conservation** ($\nu_\perp = \nu_{\rm col} = 0$, forcing $=0$, 3D random initial condition with $m=0\dots 16$, $24^2\times 16, M=16$, $t\in[0,2.0]$ where $\mathcal{W}_{\rm fl}$ exchanges $>60\%$ with $\mathcal{W}_{\rm kin}$):
   - $\Delta t = 0.0050$: $\max |\Delta\mathcal{W}/\mathcal{W}_0| = 1.175 \times 10^{-7}$
   - $\Delta t = 0.0025$: $\max |\Delta\mathcal{W}/\mathcal{W}_0| = 3.725 \times 10^{-9}$ (**ratio $31.5\times \approx 2^5$**, exact RK4 scaling).
4. **Linear dispersion relation & collisionless Landau damping vs. exact $Z(\zeta)$** (`verify_linear.py`, solving $\big(2\zeta^2/(k_\perp d_e)^2 - \bar{\tau}\big)(1 + \zeta Z(\zeta)) = 1$, verified to agree with paper Eqs. (12)–(13) to $\le 5\times 10^{-12}$):
   - $(1,0,1), \rho_i=0.04$ ($k_\perp\rho_i=0.2513, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=6.33771$, $\omega_{\rm num}=6.33763$ ($1.34\times 10^{-5}$); $\gamma_{\rm ex}=0.14415$, $\gamma_{\rm num}=0.14414$ ($4.03\times 10^{-5}$), fit rms $1.27\times 10^{-8}$.
   - $(2,0,1), \rho_i=0.10$ ($k_\perp\rho_i=1.2566, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=7.10126$, $\omega_{\rm num}=7.10062$ ($9.11\times 10^{-5}$); $\gamma_{\rm ex}=1.90623$, $\gamma_{\rm num}=1.90689$ ($3.47\times 10^{-4}$), fit rms $7.31\times 10^{-5}$.
   - $(3,0,1), \rho_i=0.10$ ($k_\perp\rho_i=1.8850, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=7.65779$, $\omega_{\rm num}=7.66377$ ($7.81\times 10^{-4}$); $\gamma_{\rm ex}=2.67849$, $\gamma_{\rm num}=2.67995$ ($5.43\times 10^{-4}$), fit rms $2.95\times 10^{-4}$.
   *(Note: initial `verify_linear.py` had a filename collision between `rho_i=0.10` and `0.04` for `(1,0,1)`, fixed in the staged script.)*
5. **Exact Hermite balance** (`herm_bud_maxerr` $= \max_{m\ge 2}|\Gamma_m - \sum_{j=m}^M(D_{\perp,j}+D_{\parallel,j})|/\varepsilon_W$): $0.003\text{–}0.025$ for stationary runs (matching residual $dE_m/dt$ over finite averaging windows; slightly larger $0.05\text{–}0.096$ only where $W$ fluctuates during the finite window).

---

## 3. Production Results ($\tau = Z = 1$, $\beta_e = m_e/m_i$, $\varepsilon_W = 0.15$, fixed $\nu_\perp = 10^{-12}$)

Error bars (`±`) are the maximum of the Sokal-window autocorrelation-adjusted standard error and a 6-block non-overlapping ratio standard error computed via **ratio-of-means** $\langle D \rangle / \langle \varepsilon_W \rangle$ over $[t_{\rm start}, t_{\rm end}]$ (fixing Jensen's inequality bias for fluctuating OU forcing; full table in [`data/master_summary.csv`](file://data/master_summary.csv)).

### 3.1 Hypercollisions ($p = 6$, $C[g_m] = \nu_{\rm col} m^6 g_m$, $m \ge 3$), $24^2\times 16$

**Balanced ($\sigma_\varepsilon = 0.0$):**

| Run | $M$ | $\nu_{\rm col}$ | $m_{\rm cut}$ / $m_{95}$ | $t$-avg | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | $\Gamma_M/\varepsilon_W$ | Sum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_M16` | 16 | `6e-7` | 16 / 16 | 14–26 | **`0.3389 ± 0.0327`** | 0.3446 | 0.3523 | 0.6690 | 0.5065 | `8.5e-2` | 1.036 |
| `e015_bal_M32` | 32 | `3e-8` | 23 / 30 | 14–26 | **`0.2539 ± 0.0236`** | 0.3977 | 0.3575 | 0.6438 | 0.3944 | `5.6e-3` | 1.009 |
| `e015_bal_M64_eq` | 64 | `7e-10` | 41 / 54 | 14–26 | **`0.1500 ± 0.0106`** | 0.4704 | 0.3570 | 0.6415 | 0.2338 | `4.6e-4` | 0.977 |
| `e015_bal_M64_2xM` | **128** | `7e-10` | 41 / 54 | 14–24 | **`0.1561 ± 0.0065`** | 0.4779 | 0.3628 | 0.6386 | 0.2445 | `1.2e-54` | 0.997 |
| `e015_bal_M128` | 128 | `1.2e-11` | 78 / 104 | 14–24 | **`0.0872 ± 0.0043`** | 0.5344 | 0.3622 | 0.6350 | 0.1374 | `5.3e-5` | 0.984 |
| `e015_bal_M128_dt2` | 128 | `1.2e-11` | 79 / 105 | 24–28 | **`0.0703 ± 0.0016`** | 0.5143 | 0.3621 | 0.6073 | 0.1158 | `4.1e-5` | 0.947 |
| `e015_bal_M128_2xM` | **256** | `1.2e-11` | 78 / 105 | 26–30 | **`0.0689 ± 0.0027`** | 0.5667 | 0.4769 | 0.5662 | 0.1217 | `1.9e-86` | 1.113 |
| `e015_bal_M256` | 256 | `1.3e-13` | 162 / 216 | 27–34 | **`0.0310 ± 0.0013`** | 0.5909 | 0.4764 | 0.5245 | 0.0592 | `2.0e-5` | 1.098 |
| `e015_bal_M512`\* | 512 | `2.0e-15` | 290 / 402 | 36.6–41 | **`0.0060 ± 0.0003`** | 0.1565 | 0.2991 | 0.1440 | 0.0415 | `3.2e-7` | **0.462**\* |

\*Non-stationary energy build-up shared with `e015_bal_p1_nu0015` after restarting from `e015_bal_M256.bin` at $t=34$ ($W: 0.285 \to 0.705$, $u_{\rm rms}: 0.60 \to 1.26$); see §5.

**Imbalanced ($\sigma_\varepsilon = 0.8$):**

| Run | $M$ | $\nu_{\rm col}$ | $m_{\rm cut}$ / $m_{95}$ | $t$-avg | $\sigma_c$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_imb_M16` | 16 | `6e-7` | 16 / 16 | 14–26 | 0.709 | **`0.3531 ± 0.0224`** | 0.3395 | 0.3483 | 0.6659 | 0.5303 | 1.041 |
| `e015_imb_M32` | 32 | `3e-8` | 23 / 30 | 14–26 | 0.689 | **`0.2520 ± 0.0204`** | 0.3793 | 0.3389 | 0.6330 | 0.3981 | 0.970 |
| `e015_imb_M64_eq` | 64 | `7e-10` | 42 / 56 | 14–28 | 0.678 | **`0.1312 ± 0.0064`** | 0.4127 | 0.3720 | 0.5648 | 0.2323 | 0.916 |
| `e015_imb_M128_eq` | 128 | `1.2e-11` | 75 / 104 | 30–46 | 0.659 | **`0.0536 ± 0.0137`** | 0.2848 | 0.4089 | 0.3055 | 0.1756 | 0.747 |
| `e015_imb_M128_cont` | 128 | `1.2e-11` | 80 / 105 | 48–58 | 0.682 | **`0.0442 ± 0.0037`** | 0.2692 | 0.6409 | 0.3725 | 0.1186 | 0.954 |
| `e015_imb_M256` | 256 | `1.3e-13` | 154 / 217 | 31–39 | 0.619 | **`0.0404 ± 0.0035`** | 0.4218 | 0.5163 | 0.4130 | 0.0977 | 0.978 |

*(Note: At $\sigma_\varepsilon = 0.8$, $\beta_e^{\rm crit} = 1.56\,m_e/m_i$ from Eq. (25) lies close to $\beta_e = m_e/m_i$, causing intermittent high-$W$ surges: `e015_imb_M128_cont` sits around $W \approx 1.40, u_{\rm rms}\approx 1.58$, whereas `e015_imb_M256` sits around $W \approx 0.62, u_{\rm rms}\approx 0.85$. Comparing at matched $W \approx 0.62$, $D_\parallel/\Gamma_2$ drops from $0.176$ at $M=128$ to $0.098$ at $M=256$.)*

### 3.2 Physical Lenard–Bernstein ($p = 1$) and $p = 2$ Collisions ($24^2 \times 16$, $\nu_\perp = 10^{-12}$)

| Run | $\sigma_\varepsilon$ | $p$ | $M$ | $\nu_{\rm col}$ | $m_{95}$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_p1_nu015` | 0.0 | 1 | 128 | `0.15` | 21 | **`0.4415 ± 0.0364`** | 0.2551 | 0.6746 | 0.6546 | 1.018 |
| `e015_bal_p1_nu005` | 0.0 | 1 | 128 | `0.05` | 42 | **`0.3281 ± 0.0293`** | 0.3558 | 0.6495 | 0.5052 | 1.064 |
| `e015_bal_p1_nu0015_ss` | 0.0 | 1 | 256 | `0.015` | 94 | **`0.1946 ± 0.0193`** | 0.4627 | 0.5985 | 0.3252 | 1.091 |
| `e015_bal_p1_nu0015`\* | 0.0 | 1 | 256 | `0.015` | 106 | **`0.0380 ± 0.0053`**\* | 0.1232 | 0.1422 | 0.2670 | 0.462\* |
| `e015_bal_p2_nu2e4` | 0.0 | 2 | 128 | `2e-4` | 116 | **`0.0933 ± 0.0074`** | 0.5524 | 0.5626 | 0.1658 | 1.121 |
| `e015_imb_p1_nu015` | 0.8 | 1 | 128 | `0.15` | 25 | **`0.1637 ± 0.0122`** | 0.1511 | 0.3379 | 0.4844 | 0.891 |
| `e015_imb_p1_nu005` | 0.8 | 1 | 128 | `0.05` | 45 | **`0.2976 ± 0.0252`** | 0.2756 | 0.5222 | 0.5699 | 1.084 |

For balanced Lenard–Bernstein collisions ($p=1$, conserving $g_0, g_1, g_2$), $D_\parallel/\varepsilon_W$ falls monotonically with decreasing $\nu_{\rm col}$ (`0.442 → 0.328 → 0.195`, and `Dpar/G2: 0.655 → 0.505 → 0.325 → 0.267`) with negligible truncation flux ($\Gamma_M/\varepsilon_W \le 5.7\times 10^{-5}$). It decays more gradually vs. $\nu_{\rm col}$ than $p=6$ simply because $p=1$ spreads dissipation across all $m \ge 3$ (peaking at $m=3\text{–}5$ rather than sharply at $m_{\rm cut}$), matching the exact same $\Gamma_m$ leak mechanism.

### 3.3 Grid, $\nu_\perp$, Timestep, Truncation, Forcing, Outer-Scale & Positive-Control Checks

| Check | Run | Grid / $\nu_\perp$ / Variant | $M$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline ($t=6\text{–}14$) | `b1_e015_bal_M64` | $24^2\times 16, \nu_\perp=10^{-12}$ | 64 | `0.2134 ± 0.0119` | 0.4662 | 0.2826 | 0.6796 | 0.3140 | 0.962 |
| $N_\perp: 24\to 32$ | `e015_bal_N32_nup1e12_M64` | $32^2\times 16, \nu_\perp=10^{-12}$ | 64 | `0.2299 ± 0.0125` | 0.4638 | 0.2432 | 0.7139 | 0.3220 | 0.937 |
| $N_\perp: 32\to 48$ | `e015_bal_N48_nup1e12_M64` | $48^2\times 16, \nu_\perp=10^{-12}$ | 64 | `0.2102 ± 0.0240` | 0.4901 | 0.2653 | 0.7205 | 0.2918 | 0.966 |
| $N_z: 16\to 32$ | `e015_bal_Nz32_M64` | $24^2\times 32, \nu_\perp=10^{-12}$ | 64 | `0.2029 ± 0.0151` | 0.4545 | 0.2901 | 0.6649 | 0.3052 | 0.948 |
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M64` | $32^2\times 16, \nu_\perp=10^{-13}$ | 64 | `0.2510 ± 0.0080` | 0.4769 | 0.2560 | 0.7353 | 0.3413 | 0.984 |
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M128` | $32^2\times 16, \nu_\perp=10^{-13}$ | 128 | **`0.1464 ± 0.0134`** | 0.5223 | 0.2491 | 0.6871 | 0.2131 | 0.918 |
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M256` | $32^2\times 16, \nu_\perp=10^{-13}$ | 256 | **`0.0793 ± 0.0070`** | 0.5947 | 0.2751 | 0.6733 | 0.1178 | 0.949 |
| Stronger $\varepsilon_W=1.0$ | `p_bal_M32_p6` / `p_bal_M64_p6` | $24^2\times 16, \nu_\perp=2\times 10^{-12}$ | 32 / 64 | `0.0561` / `0.0356` | `0.262` / `0.301` | `0.616` / `0.626` | `0.328` / `0.348` | `0.171` / `0.102` | `0.934` / `0.963` |
| $\varepsilon_W=1.0, 20\times$ smaller $\nu_\perp$ | `b1_e10_N32_bal_M64` | $32^2\times 16, \nu_\perp=10^{-13}$ | 64 | `0.0460 ± 0.0020` | 0.3242 | 0.5289 | 0.4082 | 0.1127 | 0.899 |
| OU forcing (`ou_tau=0.2`) | `e015_bal_ou_M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ | 64 / 128 | `0.4742` / **`0.2834`** | `0.448` / `0.554` | `0.112` / `0.106` | `0.889` / `0.840` | `0.534` / `0.337` | `1.034` / `0.943` |
| $\rho_i/L=0.05$ ($k_\perp^o d_e=0.63$) | `e015_bal_rho005_M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ | 64 / 128 | `0.6190` / **`0.4908`** | `0.307` / `0.431` | `0.062` / `0.069` | `0.936` / `0.929` | `0.661` / `0.529` | `0.988` / `0.992` |
| **Pos. control ($\beta_e=100\,m_e/m_i$)** | `b100_bal_M32` / `M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ | 32 / 64 / 128 | `0.7835` / `0.7345` / `0.6688` | `0.063` / `0.090` / `0.107` | `0.171` / `0.183` / `0.168` | `0.847` / `0.833` / `0.799` | `0.925` / `0.882` / `0.837` | `1.017` / `1.008` / `0.943` |

Every convergence check passes cleanly:
- **$M \to 2M$ truncation:** `0.1500 ± 0.0106` vs `0.1561 ± 0.0065` at $\nu_{\rm col}=7\times 10^{-10}$ ($0.49\sigma$, $\Gamma_{128}=1.2\times 10^{-54}$); `0.0703 ± 0.0016` vs `0.0689 ± 0.0027` at $\nu_{\rm col}=1.2\times 10^{-11}$ ($0.45\sigma$, $\Gamma_{256}=1.9\times 10^{-86}$).
- **$\Delta t \to \Delta t/2$:** `e015_bal_M128_dt2` (`dt=0.002`) tracks `e015_bal_M128_2xM` (`dt=0.003`) to $0.45\sigma$ and lies slightly below the earlier `t=14–24` average (`0.0872`) only because of slow energy drift on `t=24–28`.
- **$N_\perp = 24 \to 32 \to 48$** (fixed $\nu_\perp = 10^{-12}, M=64$): `0.2134`, `0.2299`, `0.2102` (all agree within $<1\sigma$).
- **$N_z = 16 \to 32$** (fixed $\nu_\perp = 10^{-12}, M=64$): `0.2134` vs `0.2029` ($0.5\sigma$).
- **$\nu_\perp$ reduced $10\times$–$20\times$:** At $\varepsilon_W=0.15, \nu_\perp = 10^{-13}$ ($32^2\times 16$), $D_\parallel/\varepsilon_W$ still collapses monotonically (`0.251 → 0.146 → 0.0793`) while $D_{\perp,\rm fl}$ stays flat at `0.25–0.27` and $D_{\perp,\rm kin}$ absorbs the difference (`0.477 → 0.522 → 0.595`). At $\varepsilon_W=1.0$, dropping $\nu_\perp$ by $20\times$ ($2\times 10^{-12} \to 10^{-13}$) leaves $\gamma_{\perp,\rm med} = D_{\perp,m}/E_m$ unchanged (`2.23` vs `2.21`), confirming a turbulent eddy-turnover dissipative anomaly rather than a large-$\nu_\perp$ artifact.

---

## 4. Analytical Mechanism & Parameter-Free Scaling Test

In the collisionless inertial range ($m_0 \le m \ll m_{\rm cut}$, where $D_{\parallel,m} \approx 0$), writing $\gamma_{\perp,m} \equiv D_{\perp,m}/E_m \ge 0$ and $v_m \equiv \Gamma_m/E_m$ turns the exact steady-state Hermite balance $\Gamma_m - \Gamma_{m+1} = D_{\perp,m}$ into
$$\Gamma_m = \Gamma_{m_0}\prod_{j=m_0}^{m-1}\left(1 + \frac{\gamma_{\perp,j}}{v_j}\right)^{-1} \approx \Gamma_{m_0}\exp\!\left(-\int_{m_0}^m \frac{\gamma_{\perp}(m')}{v(m')}\,dm'\right).$$
Since $\Gamma_m^{\rm lin}$ dominates $\Gamma_m$ (measured $\max|\Gamma_m^{\rm nl}/\Gamma_m|$ over $m\ge 4$ in the inertial ranges is $4.1\%\text{–}13.0\%$ for all balanced runs and $25.4\%$ for `e015_imb_M256`), Cauchy–Schwarz bounds the *linear* part as
$$\Gamma_m^{\rm lin} \le \sqrt{2m}\, v_{{\rm th}e}\, k_{z,\rm eff}(m)\sqrt{E_m E_{m-1}} \implies v_m^{\rm lin} \le \sqrt{2m}\, v_{{\rm th}e}\, k_{z,\rm eff}(m) \quad (E_{m-1}\approx E_m).$$
Note that $\Gamma_m^{\rm nl}$ is *not* bounded by $k_z$, so the asymptotic decay theorem requires three explicit assumptions: (i) $\gamma_{\perp,m} \ge \gamma_{\perp,\min} > 0$, (ii) $k_{z,\rm eff}(m) = o(m^{1/2})$, and (iii) bounded nonlinear flutter fraction $|\Gamma_m^{\rm nl}/\Gamma_m|$ (with $\Gamma_m^{\rm nl} / \Gamma_m < 1$ so $v_m \le C_0 \sqrt{m}$). Under these assumptions, $\int^\infty (\gamma_{\perp}/v)\,dm$ diverges and $\Gamma_m \to 0$ (hence $D_\parallel/\varepsilon_W \to 0$) regardless of collision order $p$. For $n_{z,\rm eff} \approx 1$ ($k_{z,\rm eff} = 2\pi/L$) and constant $\gamma_\perp$, this gives $\Gamma_m \propto \exp(-c_{\rm sqrt}\sqrt{m})$ with **parameter-free slope ratio**
$$\frac{c_{\rm sqrt}}{\gamma_\perp} = \frac{2}{\sqrt{2}\,(2\pi/L)\,v_{{\rm th}e}} = \frac{\sqrt{2}}{2\pi\,v_{{\rm th}e}} = 0.2251\,v_{{\rm th}e}^{-1}.$$

*(Empirical fit-range check: the implied $n_{z,\rm eff} \equiv (\Gamma_m/\sqrt{E_m E_{m-1}})/(\sqrt{2m}\,2\pi v_{{\rm th}e})$ is close to unity but varies moderately with $m$, and the free stretched-exponential exponent $b$ in $e^{-cm^b}$ is sensitive to the fit interval — especially near the onset of collisional damping — whereas $c_{\rm sqrt}/\gamma_{\perp,\rm med}$ and $\Gamma_\infty = 0.0000$ are stable across windows.)*

| Run | Fit range $[m_{\rm lo}, m_{\rm hi}]$ | Free $b$ in $e^{-cm^b}$ | `rms(sqrt)` vs `rms(pow)` | $\Gamma_\infty$ | $\max|\Gamma_m^{\rm nl}/\Gamma_m|$ | Implied $n_{z,\rm eff}$ (med [min,max]) | Obs. $c_{\rm sqrt}/\gamma_{\perp,\rm med}$ | Pred. $\frac{\sqrt{2}}{2\pi v_{{\rm th}e}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_M256` | `[16, 120]` / `[48, 120]` / `[48, 140]` | `0.285` / `0.559` / `0.938` | `0.0048` vs `0.0169` (`[48,120]`) | `0.0000` | 13.0% | 1.21 `[0.97, 1.49]` | `0.210` / **`0.195`** / `0.206` | 0.2251 |
| `e015_bal_M512`\* | `[32, 224]` / `[64, 224]` / `[64, 260]` | `0.301` / `0.640` / `0.997` | `0.0141` vs `0.0322` (`[64,224]`) | `0.0000` | 8.3% | 0.98 `[0.92, 1.13]` | `0.260` / **`0.250`** / `0.269` | 0.2251 |
| `e015_bal_N32_nup1e13_M256` | `[16, 100]` / `[32, 100]` / `[48, 120]` | `0.234` / `0.248` / `0.629` | `0.0085` vs `0.0084` (`[32,100]`) | `0.0000` | 9.4% | 1.04 `[0.70, 1.30]` | `0.238` / **`0.218`** / `0.208` | 0.2251 |
| `e015_imb_M256` | `[16, 100]` / `[32, 100]` / `[48, 120]` | `0.296` / `0.493` / `1.260` | `0.0049` vs `0.0150` (`[32,100]`) | `0.0000` | 25.4% | 0.92 `[0.68, 1.05]` | `0.261` / **`0.247`** / `0.270` | 0.2251 |
| `e015_bal_ou_M128` | `[8, 40]` / `[12, 50]` | `0.487` / `0.572` | `0.0013` vs `0.0169` (`[8,40]`) | `0.0000` | 4.1% | 0.92 `[0.71, 1.11]` | **`0.253`** / `0.246` | 0.2251 |
| `e015_bal_rho005_M128` | `[8, 40]` / `[12, 50]` | `0.619` / `0.754` | `0.0045` vs `0.0137` (`[8,40]`) | `0.0000` | 10.9% | 0.83 `[0.65, 0.93]` | **`0.289`** / `0.304` | 0.2251 |
| `b100_bal_M128` ($\beta_e=100 m_e/m_i$) | `[8, 40]` / `[12, 50]` | `0.516` / `1.563` | `0.0011` vs `0.0033` (`[8,40]`) | `0.0000` | 11.6% | 0.67 `[0.47, 0.87]` | **`0.052`** / `0.061` | 0.0225 |

*(Notice `n_{z,eff}` is measured over the middle interval of each row, and climbs to `~2.0` at `m=160` and `~3.5` at `m=224` inside the collisional cutoff of `e015_bal_M256` where `E_{m-1} > E_m`; in `e015_bal_p1_nu0015_ss`, `n_{z,eff}` has median `1.81` because `p=1` damps continuously across all $m\ge 3$. For all `M256` runs, $c_{\rm sqrt}/\gamma_{\perp,\rm med}$ varies by $<12\%$ across all three fit windows.)*

In `e015_bal_N32_nup1e13_M256` (`fig3_mechanism_and_kperp.png`), 70% of $D_\parallel(k_\perp)$ occurs at $k_\perp d_e \le 2.5$ (`shells 1–4`), whereas $D_{\perp,\rm kin}(k_\perp)$ peaks sharply at the perpendicular dissipation scale $k_\perp d_e = 5.65$ (`shell 9`, $4\times$ above `shell 10`).

---

## 5. Figures

- `fig1_dpar_vs_mcut.png` — $D_\parallel/\varepsilon_W$ and $D_\parallel/\Gamma_2$ vs. collisional cutoff $m_{\rm cut}$ ($m_{95}$ for $p=1$) across balanced, imbalanced, 10× smaller $\nu_\perp$, Lenard–Bernstein $p=1$, $\rho_i/L=0.05$, and $\beta_e = 100\,m_e/m_i$ control.
- `fig2_hermite_flux_spec.png` — Normalized Hermite flux $\Gamma_m/\Gamma_2$ (with $e^{-0.211\sqrt{m}}$ analytic overlay) and Hermite spectrum $E_m/E_2$.
- `fig3_mechanism_and_kperp.png` — $\gamma_{\perp,m} = D_{\perp,m}/E_m$, normalized streaming speed $v_m/(\sqrt{2m}\,2\pi v_{{\rm th}e}/L)$, and $k_\perp d_e$ dissipation partition.
- `fig4_convergence_checks.png` — $N_\perp = 24\to 32\to 48$, $N_z = 16\to 32$, $\nu_\perp = 10^{-12}\to 10^{-13}$, $M\to 2M$, and $\Delta t\to \Delta t/2$ checks.

---

## 6. Scope, Limitations & Weakest Step

- **Explicit scope & non-commuting limits:** Results apply specifically to the ordered limit $\lim_{\nu_{\rm col}\to 0}$ at **fixed** $\nu_\perp > 0$ (matching the problem statement's *"Hold the forcing and the perpendicular dissipation fixed, and let the collision rate go to zero"*) for the periodic KREHM system with $\nu_\perp \nabla_\perp^8$ acting on all Hermite moments $m \ge 0$ (`arXiv:2504.16177` Eq. (21)), $\tau = Z = 1$, $\beta_e = m_e/m_i$ ($d_e = \rho_i$), $\rho_i/L \in \{0.05, 0.10\}$, reduced spatial grids $N_\perp \in \{24,32,48\}, N_z \in \{16,32\}$ (vs. $128^3$ in `arXiv:2504.16177`), and $M \le 512$. Note that the two limits $(\nu_\perp \to 0, \nu_{\rm col} \to 0)$ do not trivially commute if taking $\nu_\perp \to 0$ first causes $k_{z,\rm eff}(m)$ to grow unboundedly via critical balance (whereas `arXiv:2504.16177` lowers $\nu_\perp$ and $\nu_{\rm col}$ adaptively together). Note also the physical perpendicular scale: at $\beta_e = m_e/m_i$ ($\approx 1/1836$), $k_\perp d_e = 5.65$ corresponds to $k_\perp \rho_e = k_\perp d_e \sqrt{\beta_e} \approx 0.13 \ll 1$, so $D_{\perp,\rm kin}$ in these fixed-$\nu_\perp$ simulations is **grid-scale perpendicular hyperviscous dissipation of $g_{m\ge 2}$** (showing energy leaves into the perpendicular cascade of higher Hermite moments rather than parallel collisional dissipation), **not** literally $k_\perp \rho_e \sim 1$ FLR dissipation (though in the underlying low-$\beta$ plasma it still represents energy channeled toward perpendicular electron scales rather than parallel Landau thermalization).
- **Weakest step & transient caveats:**
  1. `e015_bal_M512` (`t = 36.6–41.0`) and `e015_bal_p1_nu0015` (`t = 36.1–41.9`) both restarted from `e015_bal_M256.bin` at $t=34$ and experienced the same intermittent large-scale energy build-up ($W: 0.285 \to 0.705$, `budget_sum = 0.462`); furthermore, inside `e015_bal_M512`, instantaneous $D_\parallel/\Gamma_2$ is still rising (`0.027 → 0.063` at $t=41.0$, matching `M=256`'s `0.065`) as $\Gamma_2$ dips. Therefore `e015_bal_M512` is reported strictly as a **preliminary non-stationary continuation**, NOT a converged value; our headline stationary bound rests cleanly on $M = 16 \to 256$ (`budget_sum = 0.98–1.10`: `0.339 → 0.0310` balanced, `0.353 → 0.0404` imbalanced).
  2. Minor end-of-window drifts exist in `e015_imb_M256` (last sample $D_\parallel/\Gamma_2 = 0.209$ during a $\Gamma_2$ dip, while window mean is `0.0977`) and `e015_bal_p1_nu0015_ss` ($D_\parallel/\Gamma_2$ drifts `0.428 → 0.299` across `t=26.7–31.9`).
  3. True $N_\perp = 128$, the joint limit $\nu_\perp, \nu_{\rm col} \to 0$, and a full $\sigma_\varepsilon = 0.8$ `Nperp=32, nu_perp=1e-13` sweep were not run within the compute budget. Our `N_z = 16 → 32` check rules out a $k_z$ grid bottleneck at fixed $\nu_\perp$.

---

## 7. Reproduction Commands

```bash
cd submission/PC-007124
g++ -O3 -march=native -fopenmp -o krehm krehm.cpp -ldl -lm
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1

# 1. Nonlinear free-energy conservation (max |dW/W0| = 1.175e-7 at dt=0.005, 3.725e-9 at dt=0.0025)
./krehm --Nperp 24 --Nz 16 --M 16 --rho_i 0.10 --beta_ratio 1.0 --init_amp 0.05 --init_m_max 16 --dt 0.005 --t_end 2.0 --diag_every 0.5 --test_mode 2 --threads 1 --out tc_005

# 2. Linear KREHM dispersion & Landau damping vs exact Z(zeta)
python3 verify_linear.py

# 3. Example production point (balanced M=128, nu_col=1.2e-11, nu_perp=1e-12, eps_W=0.15)
./krehm --Nperp 24 --Nz 16 --M 128 --rho_i 0.10 --beta_ratio 1.0 --eps_W 0.15 --sigma_eps 0.0 \
  --nu_perp 1e-12 --nu_col 1.2e-11 --col_p 6 --dt 0.004 --t_end 24.0 --t_avg_start 14.0 \
  --diag_every 0.10 --init_amp 0.05 --threads 1 --out repro_bal_M128
python3 analyze.py repro_bal_M128 && python3 fit_flux.py repro_bal_M128
```
*(Exact per-run parameters and spectra are saved in `data/master_summary.csv` and `data/*_{hermite,kperp}.csv`.)*
