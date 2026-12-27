# PC-007124 — Electron Velocity-Space Dissipation in the Collisionless Limit at Very Low Beta

**Scope:** Partial result — bounded numerical evidence plus conditional analytical bounds for continuously driven KREHM Alfvénic turbulence at $\tau = Z = 1$, $\beta_e = m_e/m_i$, fixed $\nu_\perp > 0$, stationary $M \le 256$ (plus a preliminary non-stationary continuation at $M = 512$), and reduced spatial grids $N_\perp \in \{24,32,48\}, N_z \in \{16,32\}$ (see **Scope & Limitations** below).  
**Primary source:** Adkins, Meyrand & Squire (2025), *ApJ* 990, 138 (`arXiv:2504.16177v3`), Eqs. (4)–(15), (18)–(25), (41)–(45), §III.1.4, and Appendix A.

---

## Executive Answer

**In continuously driven KREHM turbulence at $\tau = Z = 1$, $\beta_e = m_e/m_i$ ($d_e = \rho_i$), holding the forcing ($\varepsilon_W, \sigma_\varepsilon$) and perpendicular hyperviscosity $\nu_\perp > 0$ fixed while lowering $\nu_{\rm col}$ and increasing $M$ to match, the velocity-space (collisional) dissipation fraction $D_\parallel/\varepsilon_W$ decreases monotonically across our stationary hypercollision ($p = 6$) sweeps ($M = 16 \to 256$ for both balanced $\sigma_\varepsilon = 0.0$ and imbalanced $\sigma_\varepsilon = 0.8$ forcing at $\nu_\perp = 10^{-12}$, and $M = 64 \to 256$ for balanced forcing at $\nu_\perp = 10^{-13}$) and across our balanced Lenard–Bernstein ($p = 1$) sweep ($\nu_{\rm col} = 0.15 \to 0.05 \to 0.015$). By contrast, our two imbalanced Lenard–Bernstein ($p = 1$) runs—which started from different turbulence-amplitude checkpoints—rise from $0.1637 \pm 0.0122$ ($\nu_{\rm col} = 0.15$) to $0.2976 \pm 0.0252$ ($\nu_{\rm col} = 0.05$), and $p = 2$ was tested at only a single balanced point ($0.0933 \pm 0.0074$ at $\nu_{\rm col} = 2\times 10^{-4}$), so monotone decline is not established by these data for imbalanced $p = 1$ or for $p = 2$.**

Specifically, at $\varepsilon_W = 0.15$ ($\chi_o \approx 0.75\text{–}1.0$, critical balance), $\rho_i/L = d_e/L = 0.10$, fixed $\nu_\perp = 10^{-12}$ ($24^2 \times 16$), and hypercollisions $C[g_m] = \nu_{\rm col} m^6 g_m$ ($m \ge 3$), branched from equilibrated $M = 64$ checkpoints at $t = 14$ (with higher-$M$ continuations chained at $t = 24, 28, 34$; see **§3.1** for exact restart lineage and averaging windows):

- **Balanced ($\sigma_\varepsilon = 0.0$, $p = 6$):** $D_\parallel/\varepsilon_W$ falls by **11×** across stationary $M = 16 \to 256$ ($\text{budget sum} = 0.98\text{–}1.10$):
  $$0.3389 \pm 0.0327 \;(M{=}16) \;\to\; 0.2539 \pm 0.0236 \;(32) \;\to\; 0.1500 \pm 0.0106 \;(64) \;\to\; 0.0872 \pm 0.0043 \;(128) \;\to\; 0.0310 \pm 0.0013 \;(256),$$
  with $D_\parallel/\Gamma_2$ falling monotonically $0.5065 \to 0.3944 \to 0.2338 \to 0.1374 \to 0.0592$ (excluding the $2\,t_A$ post-restart transient gives the same monotone decline: $0.3234 \to 0.2380 \to 0.1485 \to 0.0905 \to 0.0309$). A preliminary $M = 512$ continuation (`e015_bal_M512`, $m_{\rm cut} = 290, m_{95} = 402$) drops further to $D_\parallel/\varepsilon_W = 0.0060 \pm 0.0003$ (0.60%), **but is non-stationary** (`budget_sum = 0.462`, $W: 0.285 \to 0.705$, and instantaneous $D_\parallel/\Gamma_2$ climbs $0.027 \to 0.063$ at $t=41.0$ as $\Gamma_2$ dips), so our primary stationary conclusion rests on $M = 16 \to 256$.
- **Imbalanced ($\sigma_\varepsilon = 0.8$, $p = 6$):** $D_\parallel/\varepsilon_W$ falls by **9×** across $M = 16 \to 256$:
  $$0.3531 \pm 0.0224 \;(M{=}16) \;\to\; 0.2520 \pm 0.0204 \;(32) \;\to\; 0.1312 \pm 0.0064 \;(64) \;\to\; 0.0536 \pm 0.0137 \;(128) \;\to\; 0.0404 \pm 0.0035 \;(256),$$
  with matched-$W$ $D_\parallel/\Gamma_2$ dropping $0.5303 \to 0.3981 \to 0.2323 \to 0.1756 \to 0.0977$ (and post-transient spectra giving $0.3341 \to 0.2337 \to 0.1268 \to 0.0451 \to 0.0404$; near $\beta_e^{\rm crit} = 1.56\,m_e/m_i$, intermittent amplitude surges also lower $\Gamma_2/\varepsilon_W$, and the final snapshot of `e015_imb_M256` spikes to $D_\parallel/\Gamma_2 = 0.209$ on a dipping $\Gamma_2$).
- **Error-bar scope & IC/window/grid sensitivity:** All quoted `±` uncertainties are **single-window** autocorrelation/block-ratio standard errors and do **not** cover sensitivity to initial condition (`init_amp`, random seed), restart state, slow outer-scale drifts, or averaging-window choice. Direct sensitivity tests (§3.3) show that in this compact box, finite-window ($12\,t_A$) realization/IC scatter is $\sim 0.04\text{–}0.06$ at $M = 64$ (and up to $\sim 0.16$ at $M = 16$ when a small initial amplitude delays turbulence spin-up) — well above single-window `±` bars, though still far smaller than the $9\times\text{–}11\times$ decline across $M = 16 \to 256$. Matched late-window ($t = 14\text{–}26$) $M = 64$ grid checks confirm full $N_\perp$ convergence between $32^2\times 16$ ($0.2057 \pm 0.0196$) and $48^2\times 16$ ($0.2071 \pm 0.0189$) and $N_z$ convergence between $24^2\times 16$ ($0.1503 \pm 0.0104$) and $24^2\times 32$ ($0.1580 \pm 0.0052$), with the offset between $N_\perp = 24$ (`seed=42`) and $N_\perp = 32, 48$ comparable to seed-to-seed variance on $24^2\times 16$ itself (`seed=101`: $0.1930 \pm 0.0259$).
- **Mechanism (NOT plasma-echo suppression of Landau damping):** In balanced runs, the fluid-to-kinetic entry flux $\Gamma_2/\varepsilon_W$ remains $O(0.52\text{–}0.68)$ (no fluidization at $m=2$), and the linear part $\Gamma_m^{\rm lin}$ dominates $\Gamma_m$ ($\max|\Gamma_m^{\rm nl}/\Gamma_m| \le 13.0\%$ in balanced runs for $m\ge 4$, $\le 25.4\%$ in imbalanced `e015_imb_M256`). Instead, energy entering velocity space at $m=2$ is **diverted continuously at every Hermite moment $m$ into perpendicular hyperviscous dissipation** $D_{\perp,\rm kin} = \sum_{m \ge 2} D_{\perp,m}$ (which climbs $0.345 \to 0.591$ as $D_\parallel$ falls $0.339 \to 0.0310$).
- **Conditional Cauchy–Schwarz bounds (vanishing flux vs. stretched-exponential rate):** From the exact time-averaged steady-state balance $\overline{\Gamma}_m - \overline{\Gamma}_{m+1} = \overline{D}_{\perp,m} + \overline{D}_{\parallel,m} \ge \gamma_{\perp,m}\overline{E}_m$, Cauchy–Schwarz $|\overline{\Gamma}_m^{\rm lin}| \le \sqrt{2m}\,v_{{\rm th}e}\,k_{z,\rm eff}(m)\sqrt{\overline{E}_m\overline{E}_{m-1}}$, and AM–GM $\sqrt{\overline{E}_m\overline{E}_{m-1}} \le \frac{1}{2}(\overline{E}_m+\overline{E}_{m-1})$, assume uniformly for $m \ge m_0 \ge 2$: (i) $\gamma_{\perp,m} \equiv \overline{D}_{\perp,m}/\overline{E}_m \ge \gamma_{\perp,\min} > 0$, and (ii) a nonlinear Hermite-flux fraction **uniformly below 1**, $\overline{\Gamma}_m^{\rm nl}/\overline{\Gamma}_m \le \eta_{\max} < 1$.
  1. **Vanishing flux ($\overline{\Gamma}_m \to 0$ and $D_\parallel/\varepsilon_W \to 0$):** If in addition (iii) $k_{z,\rm eff}(m) = O(m^{1/2})$ (in particular $k_{z,\rm eff}(m) = o(m^{1/2})$), the exact two-step inequality $\overline{\Gamma}_{m+1} \le (1 + 2\gamma_{\perp,\min}/A_m)^{-1}\overline{\Gamma}_{m-1}$ forces $\overline{\Gamma}_m \to 0$ as $m \to \infty$ uniformly in $\nu_{\rm col}, M$, and hence $D_\parallel/\varepsilon_W \to 0$ as $\nu_{\rm col} \to 0$ ($M \to \infty$) for every collision order $p > 0$. However, $k_{z,\rm eff}(m) = o(m^{1/2})$ alone does **not** imply $\exp(-c\sqrt{m})$: for example, $k_{z,\rm eff}(m) \sim k_0 m^\alpha$ with $0 < \alpha < 1/2$ yields only $\sim \exp(-c\, m^{\frac{1}{2}-\alpha})$ (e.g., $\sim \exp(-c\, m^{0.1})$ for $\alpha = 0.4$).
  2. **Stretched-exponential $\exp(-c_{\rm eff}\sqrt{m})$ rate:** Obtaining the $\exp(-c\sqrt{m})$ decay rate requires the **stronger** assumption of **uniformly bounded** $k_{z,\rm eff}(m) \le k_{z,\max}$ (together with (i) and (ii)). Under that stronger hypothesis, the exact two-step AM–GM bound yields (for $m = m_0 + 2K$, without requiring $\overline{E}_{m-1} \approx \overline{E}_m$)
     $$\overline{\Gamma}_m \le \overline{\Gamma}_{m_0} \exp\!\left[-c_{\rm eff}\left(\sqrt{m+1} - \sqrt{m_0+1}\right)\right], \qquad c = \frac{\sqrt{2}\,(1-\eta_{\max})\,\gamma_{\perp,\min}}{v_{{\rm th}e}\,k_{z,\max}}, \quad c_{\rm eff} = c\,\frac{\ln(1+c/\sqrt{m_0+1})}{c/\sqrt{m_0+1}} \xrightarrow{m_0\to\infty} c,$$
     and the single-step heuristic $\overline{\Gamma}_{m+1} = \overline{\Gamma}_m(1+\gamma_{\perp,m}/v_m)^{-1}$ gives the same asymptotic rate under bounded $k_{z,\rm eff}$ plus comparable neighbouring energies $\overline{E}_{m-1}\approx \overline{E}_m$ (empirically $\overline{E}_{m-1}/\overline{E}_m \in [0.995, 1.058]$ in `e015_bal_M256` on $m \in [48,120]$). For $n_{z,\rm eff} \approx 1$, constant $\gamma_\perp$, and $\eta_{\max} \ll 1$, this yields the parameter-free benchmark $c_{\rm sqrt}/\gamma_\perp = \sqrt{2}/(2\pi v_{{\rm th}e}) = 0.2251\,v_{{\rm th}e}^{-1}$. Across all 6 $\beta_e = m_e/m_i$ runs tested in §4, unconstrained constant-plus-power-law fits hit $\Gamma_\infty = 0.0000$ and the measured $c_{\rm sqrt}/\gamma_{\perp,\rm med} \in [0.195, 0.304]$ matches $0.2251$ to within $0.87\times\text{–}1.35\times$, whereas a positive control at $\beta_e = 100\,m_e/m_i$ ($v_{{\rm th}e} = 10\,v_A$) lowers $c_{\rm sqrt}$ by $\sim 6\times\text{–}8\times$ and keeps $D_\parallel/\varepsilon_W$ high ($0.783 \to 0.735 \to 0.669$ at $M = 32, 64, 128$).

---

## 1. Exact Equations & Connection to `arXiv:2504.16177`

From Adkins, Meyrand & Squire (2025), Eqs. (4)–(11), (21)–(22), and (44)–(45):
- $\bar{\tau}^{-1}(k_\perp) = (Z/\tau)\big(1 - \Gamma_0(\alpha_i)\big)$, $\Gamma_0(\alpha_i) = I_0(\alpha_i)e^{-\alpha_i}$, $\alpha_i = (k_\perp\rho_i)^2/2$, with $\rho_s = \sqrt{Z/2\tau}\,\rho_i$, $d_e/\rho_i = (\tau\,\beta_e m_i/m_e)^{-1/2}$, and $v_{{\rm th}e}/v_A = \sqrt{(\beta_e/Z)(m_i/m_e)}$ (all runs here use $\tau = Z = 1$).
- At $\tau = Z = 1, \beta_e = m_e/m_i$: $d_e = \rho_i = \sqrt{2}\,\rho_s$ and $v_{{\rm th}e} = v_A$.
- Setting $L_x = L_y = L_z = L = 1$, $v_A = 1$ (so $t_A = L_z/v_A = 1$), $\Phi = (c/B_0)\phi$, $\Psi = A_\parallel/\sqrt{4\pi n_{0i} m_i}$, and $\tilde{g}_m = c_s g_m^{\rm(paper)}$ (giving $\tilde{g}_0 = -\bar{\tau}^{-1}\Phi/\rho_s$, $\tilde{g}_1 = d_e\nabla_\perp^2\Psi$, $\nabla_\parallel f = \partial_z f - \{\Psi, f\}$, $\{f,g\} = \partial_x f\,\partial_y g - \partial_y f\,\partial_x g$):
  $$\frac{d}{dt}(\bar{\tau}^{-1}\Phi) - \rho_s^2 \nabla_\parallel \nabla_\perp^2 \Psi = -\nu_\perp \nabla_\perp^8(\bar{\tau}^{-1}\Phi),$$
  $$\frac{d}{dt}(\Psi - d_e^2\nabla_\perp^2\Psi) + \partial_z\Phi + \nabla_\parallel(\bar{\tau}^{-1}\Phi - \sqrt{2}\rho_s\tilde{g}_2) = -\nu_\perp \nabla_\perp^8(\Psi - d_e^2\nabla_\perp^2\Psi),$$
  $$\frac{d\tilde{g}_m}{dt} + \frac{v_{{\rm th}e}}{\sqrt{2}}\nabla_\parallel\!\left(\sqrt{m+1}\,\tilde{g}_{m+1} + \sqrt{m}\,\tilde{g}_{m-1}\right) = -\nu_\perp\nabla_\perp^8\tilde{g}_m - \nu_{\rm col} m^p \tilde{g}_m \mathbf{1}_{m \ge 3}\qquad (m \ge 2).$$
- **Free energy & exact Hermite balance:** Defining energy-normalized variables $y_0 = \sqrt{1+\bar{\tau}}\,\tilde{g}_0$, $y_1 = k_\perp\sqrt{1+k_\perp^2 d_e^2}\,\Psi$, $y_m = \tilde{g}_m$ ($m \ge 2$), the conserved free energy is $\mathcal{W} = \frac{1}{2}\sum_{\mathbf{k},m} w_z |y_{m,\mathbf{k}}|^2$ and the generalized Elsässer potentials satisfy $k_\perp\Theta_{\mathbf{k}}^\pm = -y_{0,\mathbf{k}} \mp y_{1,\mathbf{k}}$. For every $m \ge 2$, defining the Hermite flux from $m-1$ to $m$,
  $$\Gamma_m \equiv -\frac{v_{{\rm th}e}}{\sqrt{2}}\sqrt{m}\left\langle \tilde{g}_m \nabla_\parallel \tilde{g}_{m-1}\right\rangle = \Gamma_m^{\rm lin} + \Gamma_m^{\rm nl},$$
  gives the exact mode-by-mode and global budgets:
  $$\frac{dE_m}{dt} = \Gamma_m - \Gamma_{m+1} - D_{\perp,m} - D_{\parallel,m}, \qquad \frac{d\mathcal{W}}{dt} = \varepsilon_W - D_{\perp,\rm fl} - D_{\perp,\rm kin} - D_\parallel,$$
  where $D_{\perp,\rm fl} = D_{\perp,0} + D_{\perp,1}$, $D_{\perp,\rm kin} = \sum_{m=2}^M D_{\perp,m}$, and $D_\parallel = \sum_{m=3}^M D_{\parallel,m}$. Thus in steady state ($\Gamma_{M+1} = 0$), $\overline{\Gamma}_2 = \overline{D}_{\perp,\rm kin} + \overline{D}_\parallel$ and $\overline{\Gamma}_m = \sum_{j=m}^M (\overline{D}_{\perp,j} + \overline{D}_{\parallel,j})$.
- **Relation to the open caveat in `arXiv:2504.16177`:** §III.1.4 notes that the steepening of $\Gamma_m$ at $\beta_e(m_e/m_i)^{-1}=1.0$ (their Fig. 4c) *"suggests the possibility that in the truly collisionless limit ($M\to\infty$), only a small fraction of the energy may ultimately be dissipated at small scales in velocity space."* Appendix A cautions that their $M = 12$ sufficiency test *"could change if the steepening of the Hermite flux $\Gamma_m$ observed at low beta [see fig. 4(c), red curve] meant that it became zero for some $m\le M$."* Our solver directly holds $\nu_\perp$ and forcing fixed while decreasing $\nu_{\rm col}$ in step with $M = 16 \to 256$ (plus preliminary $M = 512$).
- **Forcing:** Exact Meyrand et al. (2021) negative damping on $\Theta^\pm$ at $|n_z| = 1$, $1.5 \le \sqrt{n_x^2+n_y^2} \le 2.5$ ($k_\perp^o \approx 4\pi/L$, 12 modes in `iz=1`), injecting exact constant $\varepsilon_W$ with $\varepsilon^\pm = \frac{1\pm\sigma_\varepsilon}{2}\varepsilon_W$; cross-checked against Ornstein–Uhlenbeck stochastic forcing (`forc_mode=2`, `ou_tau=0.2`).

---

## 2. Numerical Method & Verification Benchmarks

[`krehm.cpp`](file://krehm.cpp) is a dealiased (circular 2/3 rule in $k_\perp$, 2/3 in $k_z$) 4D Fourier–Hermite pseudo-spectral solver using runtime `libfftw3.so.3` and symmetric Strang splitting $D(\Delta t/2)\,L(\Delta t/2)\,N(\Delta t)\,L(\Delta t/2)\,D(\Delta t/2)$:
- $D$: exact analytic exponential damping $\exp[-\Delta t(\nu_\perp k_\perp^8 + \nu_{\rm col} m^p \mathbf{1}_{m\ge 3})]$, accumulating exact discrete per-mode energy losses $D_{\perp,m}, D_{\parallel,m}$.
- $L$: exact unitary Crank–Nicolson Thomas tridiagonal solve for the skew-Hermitian linear parallel streaming matrix $-i k_z v_{{\rm th}e} S$ (all real pivots $\ge 1$, unconditionally stable for arbitrary $M$).
- $N$: 4-stage classical RK4 for the $k_z$-free Poisson brackets and forcing (3 FFTs per moment per RHS via a 3-slot ring buffer).

**Verification checks** (`data/validation_summary.json`, [`verify_linear.py`](file://verify_linear.py), [`verify_bound.py`](file://verify_bound.py)):
1. **Discrete nonlinear skew-symmetry:** $\langle y, \mathrm{NL}(y)\rangle / \mathcal{W}_0 = -3.594 \times 10^{-17}$ initially, $+1.856 \times 10^{-17}$ after 5 nonlinear steps (`max Hermitian err = 1.94e-18`).
2. **Linear CN unitarity:** $\Delta \mathcal{W}/\mathcal{W}_0 = 0.000 \times 10^0$ (machine precision).
3. **Nonlinear free-energy conservation** ($\nu_\perp = \nu_{\rm col} = 0$, forcing $=0$, 3D random initial condition with $m=0\dots 16$, $24^2\times 16, M=16$, $t\in[0,2.0]$): $\max |\Delta\mathcal{W}/\mathcal{W}_0| = 1.175 \times 10^{-7}$ at $\Delta t = 0.0050$ and $3.725 \times 10^{-9}$ at $\Delta t = 0.0025$ (**ratio $31.5\times \approx 2^5$**, exact RK4 scaling).
4. **Linear dispersion relation & collisionless Landau damping vs. exact $Z(\zeta)$** (`verify_linear.py`, solving $\big(2\zeta^2/(k_\perp d_e)^2 - \bar{\tau}\big)(1 + \zeta Z(\zeta)) = 1$):
   - $(1,0,1), \rho_i=0.04$ ($k_\perp\rho_i=0.2513, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=6.33771$, $\omega_{\rm num}=6.33763$ ($1.34\times 10^{-5}$); $\gamma_{\rm ex}=0.14415$, $\gamma_{\rm num}=0.14414$ ($3.95\times 10^{-5}$).
   - $(1,0,1), \rho_i=0.10$ ($k_\perp\rho_i=0.6283, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=6.56931$, $\omega_{\rm num}=6.56920$ ($1.74\times 10^{-5}$); $\gamma_{\rm ex}=0.74908$, $\gamma_{\rm num}=0.74902$ ($8.90\times 10^{-5}$).
   - $(2,0,1), \rho_i=0.10$ ($k_\perp\rho_i=1.2566, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=7.10126$, $\omega_{\rm num}=7.10133$ ($1.03\times 10^{-5}$); $\gamma_{\rm ex}=1.90623$, $\gamma_{\rm num}=1.90761$ ($7.23\times 10^{-4}$).
   - $(3,0,1), \rho_i=0.10$ ($k_\perp\rho_i=1.8850, \beta_e m_i/m_e=1$): $\omega_{\rm ex}=7.65779$, $\omega_{\rm num}=7.67375$ ($2.08\times 10^{-3}$); $\gamma_{\rm ex}=2.67849$, $\gamma_{\rm num}=2.67890$ ($1.53\times 10^{-4}$).
5. **Exact Hermite balance** (`herm_bud_maxerr` $= \max_{m\ge 2}|\Gamma_m - \sum_{j=m}^M(D_{\perp,j}+D_{\parallel,j})|/\varepsilon_W$): $0.003\text{–}0.025$ for stationary runs (slightly larger $0.05\text{–}0.096$ where $W$ fluctuates during finite windows).

---

## 3. Production Results ($\tau = Z = 1$, $\beta_e = m_e/m_i$, $\varepsilon_W = 0.15$, fixed $\nu_\perp = 10^{-12}$)

**Error-bar definition & scope:** Quoted `±` uncertainties in all tables are the maximum of the Sokal-window autocorrelation-adjusted standard error and a 6-block non-overlapping ratio standard error computed via **ratio-of-means** $\langle D \rangle / \langle \varepsilon_W \rangle$ over $[t_{\rm start}, t_{\rm end}]$ ([`analyze.py`](file://analyze.py); full tables in [`data/master_summary.csv`](file://data/master_summary.csv) and [`data/revision_checks.csv`](file://data/revision_checks.csv)). **These `±` bars quantify only temporal variability within a single finite averaging window; they do not cover dependence on initial condition (`init_amp`, random seed), restart state, slow outer-scale energy drifts/surges, or averaging-window selection**, which we measure explicitly in §3.3.

### 3.1 Hypercollisions ($p = 6$, $C[g_m] = \nu_{\rm col} m^6 g_m$, $m \ge 3$), $24^2\times 16$ — with Restart History & Averaging Windows

**Provenance of the headline sweeps:**
- **Balanced ($\sigma_\varepsilon = 0.0$):** An initial spin-up run `b1_e015_bal_M64` ($M=64, \nu_{\rm col}=7\times 10^{-10}$, fresh random IC `init_amp=0.05`, `seed=42`, $\Delta t = 0.004$) was integrated over $t = 0 \to 14.0$ (early-stage average $t = 5.7\text{–}14.0$: $D_\parallel/\varepsilon_W = 0.2134 \pm 0.0119$). From its $t = 14.0$ checkpoint, `e015_bal_M16`, `M32`, `M64_eq` ($t = 14 \to 26$, $\Delta t = 0.004$) and `M64_2xM`, `M128` ($t = 14 \to 24$, $\Delta t = 0.004$) were branched. From `e015_bal_M128`'s $t = 24.0$ checkpoint, `M128_dt2` ($\Delta t = 0.002, t=24\to 28$), `M128_2xM` ($\Delta t = 0.003, t=24\to 30$), and `M256` ($\Delta t = 0.003, t=24\to 34$) were branched; finally, `M512` was branched from `M256` at $t = 34.0$. Note that for the five $t=14$ restarts (`M16`, `M32`, `M64_eq`, `M64_2xM`, `M128`), `analyze.py`'s default $0.4\,t_{\rm end} < 14$ averaged time series over the full post-restart span $[14, t_{\rm end}]$, whereas `krehm.cpp` accumulated Hermite spectra after a $2\,t_A$ burn-in ($[16, t_{\rm end}]$). Both windows show the exact same monotone decline: $D_\parallel/\varepsilon_W$ from $[16, t_{\rm end}]$ spectra is `0.3234 → 0.2380 → 0.1485 → 0.0905 → 0.0309` (vs. `0.3389 → 0.2539 → 0.1500 → 0.0872 → 0.0310` on $[14, t_{\rm end}]$).
- **Imbalanced ($\sigma_\varepsilon = 0.8$):** Analogously, `e015_imb_M16`, `M32`, and `M64_eq` were branched at $t = 14.0$ from an $M = 64$ imbalanced spin-up (fresh `init_amp=0.05`, `seed=42`, $\Delta t = 0.004$, $t = 0\to 14$; directly verified by reproducing `e015_imb_M16` at $D_\parallel/\varepsilon_W = 0.3546 \pm 0.0229$, $W = 0.4759$, $\sigma_c = 0.7089$ vs. original $0.3531 \pm 0.0224$, $W = 0.4757$, $\sigma_c = 0.7090$; spectra averaged after $2\,t_A$ burn-in at $t \ge 16$ give `0.3341 → 0.2337 → 0.1268`). From `e015_imb_M64_eq`'s $t = 28.0$ checkpoint, `e015_imb_M128_eq` ($t = 28\to 46$, averaged $30\text{–}46$) and `e015_imb_M256` ($\Delta t = 0.003$, $t = 28\to 39$, averaged $31.07\text{–}38.99$) were branched; `e015_imb_M128_cont` continued `e015_imb_M128_eq` from $t = 46$ ($t = 46\to 58$, averaged $48\text{–}58$).

**Balanced ($\sigma_\varepsilon = 0.0$):**

| Run | $M$ | $\nu_{\rm col}$ | Origin / IC ($\Delta t$) | $t$-avg | $m_{\rm cut}$ / $m_{95}$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_M16` | 16 | `6e-7` | restart `b1_M64` $t{=}14$ (`0.004`) | 14–26 | 16 / 16 | **`0.3389 ± 0.0327`** | 0.3446 | 0.3523 | 0.6690 | 0.5065 | 1.036 |
| `e015_bal_M32` | 32 | `3e-8` | restart `b1_M64` $t{=}14$ (`0.004`) | 14–26 | 23 / 30 | **`0.2539 ± 0.0236`** | 0.3977 | 0.3575 | 0.6438 | 0.3944 | 1.009 |
| `e015_bal_M64_eq` | 64 | `7e-10` | restart `b1_M64` $t{=}14$ (`0.004`) | 14–26 | 41 / 54 | **`0.1500 ± 0.0106`** | 0.4704 | 0.3570 | 0.6415 | 0.2338 | 0.977 |
| `e015_bal_M64_2xM` | **128** | `7e-10` | restart `b1_M64` $t{=}14$ (`0.004`) | 14–24 | 41 / 54 | **`0.1561 ± 0.0065`** | 0.4779 | 0.3628 | 0.6386 | 0.2445 | 0.997 |
| `e015_bal_M128` | 128 | `1.2e-11` | restart `b1_M64` $t{=}14$ (`0.004`) | 14–24 | 78 / 104 | **`0.0872 ± 0.0043`** | 0.5344 | 0.3622 | 0.6350 | 0.1374 | 0.984 |
| `e015_bal_M128_dt2` | 128 | `1.2e-11` | restart `M128` $t{=}24$ (`0.002`) | 24–28 | 79 / 105 | **`0.0703 ± 0.0016`** | 0.5143 | 0.3621 | 0.6073 | 0.1158 | 0.947 |
| `e015_bal_M128_2xM` | **256** | `1.2e-11` | restart `M128` $t{=}24$ (`0.003`) | 26.1–29.9 | 78 / 105 | **`0.0689 ± 0.0027`** | 0.5667 | 0.4769 | 0.5662 | 0.1217 | 1.113 |
| `e015_bal_M256` | 256 | `1.3e-13` | restart `M128` $t{=}24$ (`0.003`) | 27.1–34.0 | 162 / 216 | **`0.0310 ± 0.0013`** | 0.5909 | 0.4764 | 0.5245 | 0.0592 | 1.098 |
| `e015_bal_M512`\* | 512 | `2.0e-15` | restart `M256` $t{=}34$ (`0.0025`) | 36.6–41.0 | 290 / 402 | **`0.0060 ± 0.0003`** | 0.1565 | 0.2991 | 0.1440 | 0.0415 | **0.462**\* |

\*Non-stationary energy build-up shared with `e015_bal_p1_nu0015` after restarting from `e015_bal_M256` at $t=34$ ($W: 0.285 \to 0.705$, $u_{\rm rms}: 0.60 \to 1.26$); see §6.

**Imbalanced ($\sigma_\varepsilon = 0.8$):**

| Run | $M$ | $\nu_{\rm col}$ | Origin / IC ($\Delta t$) | $t$-avg | $\sigma_c$ | $m_{\rm cut}$ / $m_{95}$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_imb_M16` | 16 | `6e-7` | restart imb $M{=}64$ $t{=}14$ (`0.004`) | 14–26 | 0.709 | 16 / 16 | **`0.3531 ± 0.0224`** | 0.3395 | 0.3483 | 0.6659 | 0.5303 | 1.041 |
| `e015_imb_M32` | 32 | `3e-8` | restart imb $M{=}64$ $t{=}14$ (`0.004`) | 14–26 | 0.689 | 23 / 30 | **`0.2520 ± 0.0204`** | 0.3793 | 0.3389 | 0.6330 | 0.3981 | 0.970 |
| `e015_imb_M64_eq` | 64 | `7e-10` | restart imb $M{=}64$ $t{=}14$ (`0.004`) | 14–28 | 0.678 | 42 / 56 | **`0.1312 ± 0.0064`** | 0.4127 | 0.3720 | 0.5648 | 0.2323 | 0.916 |
| `e015_imb_M128_eq` | 128 | `1.2e-11` | restart `imb_M64_eq` $t{=}28$ (`0.004`) | 30–46 | 0.659 | 75 / 104 | **`0.0536 ± 0.0137`** | 0.2848 | 0.4089 | 0.3055 | 0.1756 | 0.747 |
| `e015_imb_M128_cont` | 128 | `1.2e-11` | restart `imb_M128_eq` $t{=}46$ (`0.004`) | 48–58 | 0.682 | 80 / 105 | **`0.0442 ± 0.0037`** | 0.2692 | 0.6409 | 0.3725 | 0.1186 | 0.954 |
| `e015_imb_M256` | 256 | `1.3e-13` | restart `imb_M64_eq` $t{=}28$ (`0.003`) | 31.1–39.0 | 0.619 | 154 / 217 | **`0.0404 ± 0.0035`** | 0.4218 | 0.5163 | 0.4130 | 0.0977 | 0.978 |

*(Note: At $\sigma_\varepsilon = 0.8$, $\beta_e^{\rm crit} = 1.56\,m_e/m_i$ from Eq. (25) lies close to $\beta_e = m_e/m_i$, causing intermittent high-$W$ surges: `e015_imb_M128_cont` sits around $W \approx 1.41$, whereas `e015_imb_M256` sits around $W \approx 0.62$. Comparing at matched $W \approx 0.62$, $D_\parallel/\Gamma_2$ drops from $0.176$ at $M=128$ to $0.098$ at $M=256$.)*

### 3.2 Physical Lenard–Bernstein ($p = 1$) and $p = 2$ Collisions ($24^2 \times 16$, $\nu_\perp = 10^{-12}$)

| Run | $\sigma_\varepsilon$ | $p$ | $M$ | $\nu_{\rm col}$ | Origin / $t$-avg | $W$ | $m_{95}$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_p1_nu015` | 0.0 | 1 | 128 | `0.15` | restart `bal_M128` $t{=}24$ / 26–32 | 0.221 | 21 | **`0.4415 ± 0.0364`** | 0.2551 | 0.6746 | 0.6546 | 1.018 |
| `e015_bal_p1_nu005` | 0.0 | 1 | 128 | `0.05` | restart `bal_M128` $t{=}24$ / 26–32 | 0.261 | 42 | **`0.3281 ± 0.0293`** | 0.3558 | 0.6495 | 0.5052 | 1.064 |
| `e015_bal_p1_nu0015_ss` | 0.0 | 1 | 256 | `0.015` | restart `bal_M128` $t{=}24$ / 26.1–31.9 | 0.303 | 94 | **`0.1946 ± 0.0193`** | 0.4627 | 0.5985 | 0.3252 | 1.091 |
| `e015_bal_p1_nu0015`\* | 0.0 | 1 | 256 | `0.015` | restart `bal_M256` $t{=}34$ / 36.1–41.9 | 0.523 | 106 | **`0.0380 ± 0.0053`**\* | 0.1232 | 0.1422 | 0.2670 | 0.462\* |
| `e015_bal_p2_nu2e4` | 0.0 | 2 | 128 | `2e-4` | restart `bal_M128` $t{=}24$ / 26–32 | 0.331 | 116 | **`0.0933 ± 0.0074`** | 0.5524 | 0.5626 | 0.1658 | 1.121 |
| `e015_imb_p1_nu015` | 0.8 | 1 | 128 | `0.15` | restart `imb_M128_eq` $t{=}46$ / 48–54 | 1.289 | 25 | **`0.1637 ± 0.0122`** | 0.1511 | 0.3379 | 0.4844 | 0.891 |
| `e015_imb_p1_nu005` | 0.8 | 1 | 128 | `0.05` | restart `imb_M64_eq` $t{=}28$ / 30–36 | 0.486 | 45 | **`0.2976 ± 0.0252`** | 0.2756 | 0.5222 | 0.5699 | 1.084 |

- **Balanced $p = 1$:** Across the three stationary runs branched from the same `bal_M128` ($t=24$) checkpoint, $D_\parallel/\varepsilon_W$ falls monotonically with decreasing $\nu_{\rm col}$ (`0.4415 → 0.3281 → 0.1946`, and $D_\parallel/\Gamma_2$: `0.6546 → 0.5052 → 0.3252`) with negligible truncation flux ($\Gamma_M/\varepsilon_W \le 5.7\times 10^{-5}$). It decays more gradually vs. $\nu_{\rm col}$ than $p=6$ because $p=1$ spreads dissipation across all $m \ge 3$ (peaking at $m = 3\text{–}5$).
- **Imbalanced $p = 1$ and $p = 2$ caveats:** Our two original **imbalanced** Lenard–Bernstein ($p = 1$) runs **rise** from $0.1637 \pm 0.0122$ ($\nu_{\rm col} = 0.15$) to $0.2976 \pm 0.0252$ ($\nu_{\rm col} = 0.05$), with $D_\parallel/\Gamma_2$ also rising ($0.4844 \to 0.5699$). As the origin column shows, those two runs were restarted from very different turbulence states: `e015_imb_p1_nu015` started from the surged $t=46$ checkpoint of `imb_M128_eq` ($W \approx 1.29, \Gamma_2/\varepsilon_W = 0.338$), whereas `e015_imb_p1_nu005` started from the lower-amplitude $t=28$ checkpoint of `imb_M64_eq` ($W \approx 0.49, \Gamma_2/\varepsilon_W = 0.522$). As a matched-checkpoint diagnostic (`data/revision_checks.csv`), branching both $\nu_{\rm col} = 0.15$ ($M = 64, m_{95}=24$) and $\nu_{\rm col} = 0.05$ ($M = 80, m_{95}=46$) from the **same** $t = 14$ imbalanced $M=64$ checkpoint over $t = 16\text{–}22$ ($\sigma_c = 0.71$, $\Gamma_M/\varepsilon_W \le 9\times 10^{-4}$) reverses that rise: $D_\parallel/\varepsilon_W$ falls from $0.5871 \pm 0.0137$ ($D_\parallel/\Gamma_2 = 0.6968$) to $0.4329 \pm 0.0083$ ($D_\parallel/\Gamma_2 = 0.5647$). Nevertheless, because we still only have two $\nu_{\rm col}$ values for matched imbalanced $p = 1$ and a single balanced run for $p = 2$ (`e015_bal_p2_nu2e4`, $0.0933 \pm 0.0074$), our data do **not** establish a full monotone $\nu_{\rm col} \to 0$ sweep for imbalanced $p = 1$ or for $p = 2$.

### 3.3 Initial-Condition, Seed & Window Sensitivity ($M = 16$) and Matched Late-Window Grid Checks ($M = 64$)

#### A. Initial-condition, timestep, seed, and window sensitivity at $M = 16$ ($24^2\times 16$, $\nu_\perp = 10^{-12}$, $\nu_{\rm col} = 6\times 10^{-7}$, $\sigma_\varepsilon = 0$)

To quantify the dependence on initial amplitude, restart state, random seed, timestep, and averaging window (not captured by single-window `±` bars), we ran dedicated fresh-start and restart comparisons (`data/revision_checks.csv`):

| Case | Origin / IC | $\Delta t$ | $t$-avg | $W$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Restart repro (`14–26`) | restart `b1_M64` $t{=}14$ | 0.004 | 14–26 | 0.275 | **`0.3386 ± 0.0330`** | 0.3442 | 0.3529 | 0.5064 | 1.036 |
| Restart repro (`16–26`) | restart `b1_M64` $t{=}14$ | 0.004 | 16–26 | 0.269 | **`0.3235 ± 0.0305`** | 0.3527 | 0.3606 | 0.4829 | 1.037 |
| Fresh default (`a=0.08, dt=0.005`) | fresh `init_amp=0.08`, `seed=42` | 0.005 | 14–26 | 0.272 | **`0.3541 ± 0.0087`** | 0.3330 | 0.3000 | 0.5165 | 0.987 |
| Fresh (`a=0.08, dt=0.004`) | fresh `init_amp=0.08`, `seed=42` | 0.004 | 14–26 | 0.274 | **`0.3402 ± 0.0128`** | 0.3250 | 0.3074 | 0.5138 | 0.973 |
| Fresh (`a=0.08, seed=101`) | fresh `init_amp=0.08`, `seed=101` | 0.004 | 14–26 | 0.218 | **`0.3983 ± 0.0515`** | 0.3090 | 0.2806 | 0.5676 | 0.988 |
| Fresh (`a=0.05, dt=0.004`) | fresh `init_amp=0.05`, `seed=42` | 0.004 | 14–26 | 0.203 | **`0.4982 ± 0.0417`** | 0.2854 | 0.1942 | 0.6329 | 0.978 |
| Fresh (`a=0.05, dt=0.005`) | fresh `init_amp=0.05`, `seed=42` | 0.005 | 14–26 | 0.206 | **`0.4965 ± 0.0491`** | 0.2820 | 0.2008 | 0.6343 | 0.979 |
| Fresh (`a=0.05`, later window) | fresh `init_amp=0.05`, `seed=42` | 0.004 | 26–38 | 0.237 | **`0.3201 ± 0.0258`** | 0.3585 | 0.3067 | 0.4706 | 0.985 |
| Fresh (`a=0.05`, long window) | fresh `init_amp=0.05`, `seed=42` | 0.004 | 14–50 | 0.246 | **`0.3333 ± 0.0856`** | 0.3103 | 0.2932 | 0.5298 | 0.937 |

Two findings stand out: (1) Changing $\Delta t = 0.005 \to 0.004$ changes $D_\parallel/\varepsilon_W$ by only $0.002\text{–}0.014$; the large shift from $\sim 0.35$ (`init_amp=0.08`) to $\sim 0.50$ (`init_amp=0.05`) on $t = 14\text{–}26$ is driven by **delayed outer-scale spin-up** ($W$ stays at $\approx 0.20$ through $t \approx 22$ for `init_amp=0.05`, vs. $W \approx 0.27$ for `init_amp=0.08` and the `b1_M64` restart). Continuing `init_amp=0.05` past $t = 26$ relaxes $D_\parallel/\varepsilon_W$ to $0.3201 \pm 0.0258$ on $t = 26\text{–}38$ (and $0.3333 \pm 0.0856$ over $t = 14\text{–}50$, with an intermittent surge to $W = 0.53$ during $t = 38\text{–}50$). (2) Changing the random seed at `init_amp=0.08` shifts $t = 14\text{–}26$ from $0.3402 \pm 0.0128$ (`seed=42`) to $0.3983 \pm 0.0515$ (`seed=101`). Thus single-window `±` bars do not reflect IC/seed/window spread, though across all starts and windows $D_\parallel/\varepsilon_W$ at $M = 16$ stays $\sim 0.32\text{–}0.50$, an order of magnitude above $M = 256$ ($0.0310$).

#### B. Matched early-window ($t = 6\text{–}14$) vs. matched late-window ($t = 14\text{–}26$) grid & seed checks at $M = 64$ ($\nu_\perp = 10^{-12}, \nu_{\rm col} = 7\times 10^{-10}, \sigma_\varepsilon = 0$)

In the initial submission, the finer-grid $M = 64$ checks (`N32`, `N48`, `Nz32`) were integrated only over early windows ($t \approx 5\text{–}18$) and compared against the early $24^2\times 16$ run `b1_e015_bal_M64` ($0.2134 \pm 0.0119$), whereas the late-window headline `e015_bal_M64_eq` ($t = 14\text{–}26$) gave $0.1500 \pm 0.0106$. We have now integrated all four grids identically from $t = 0 \to 26.0$ (fresh `init_amp=0.05`, $\Delta t = 0.004$, `seed=42`, plus a second `seed=101` realization on $24^2\times 16$), enabling exact matched comparisons on **both** the early ($t = 6\text{–}14$) and late ($t = 14\text{–}26$) windows (`data/revision_checks.csv`, `fig4_convergence_checks.png`):

| Grid & seed (`init_amp=0.05, dt=0.004`) | Early $t=6\text{–}14$ $D_\parallel/\varepsilon_W$ ($W$) | Matched late $t=14\text{–}26$ $D_\parallel/\varepsilon_W$ ($W$) | Late $D_{\perp,\rm kin}/\varepsilon_W$ | Late $D_{\perp,\rm fl}/\varepsilon_W$ | Late $D_\parallel/\Gamma_2$ | Late Sum |
|---|---:|---:|---:|---:|---:|---:|
| $24^2\times 16$, `seed=42` (baseline repro) | `0.2142 ± 0.0121` (0.293) | **`0.1503 ± 0.0104`** (0.343) | 0.4704 | 0.3570 | 0.2336 | 0.978 |
| $24^2\times 16$, `seed=101` (realization check) | `0.2140 ± 0.0045` (0.307) | **`0.1930 ± 0.0259`** (0.297) | 0.4679 | 0.3031 | 0.2884 | 0.964 |
| $24^2\times 32$, `seed=42` ($2\times N_z$) | `0.2136 ± 0.0118` (0.294) | **`0.1580 ± 0.0052`** (0.319) | 0.5026 | 0.3808 | 0.2466 | 1.042 |
| $32^2\times 16$, `seed=42` ($N_\perp = 32$) | `0.2192 ± 0.0203` (0.291) | **`0.2057 ± 0.0196`** (0.340) | 0.5045 | 0.3061 | 0.2960 | 1.016 |
| $48^2\times 16$, `seed=42` ($N_\perp = 48$) | `0.2193 ± 0.0203` (0.291) | **`0.2071 ± 0.0189`** (0.342) | 0.5077 | 0.3018 | 0.2959 | 1.017 |

*(On the original early windows `5.7–14`, `7–18`, `5–12`, `6–16`, these exact trajectories reproduce the original `0.2134`, `0.2299`, `0.2102`, `0.2029` to $\le 4\times 10^{-4}$.)* Key conclusions from the matched late-window checks:
- **$N_\perp = 32 \to 48$:** Identical to `0.0014` ($0.05\sigma$) across both early (`0.2192` vs. `0.2193`) and matched late (`0.2057` vs. `0.2071`) windows, with $< 0.05\%$ of total dissipation in shells $k_\perp/(2\pi) \ge 11$, confirming full perpendicular grid convergence at $N_\perp = 32$ for $\nu_\perp = 10^{-12}$.
- **$N_z = 16 \to 32$:** Agrees closely on both early (`0.2142` vs. `0.2136`) and matched late (`0.1503 ± 0.0104` vs. `0.1580 ± 0.0052`, $0.66\sigma$) windows, ruling out a $k_z$ resolution bottleneck.
- **$N_\perp = 24$ vs. $32, 48$ on $t = 14\text{–}26$:** Whereas all grids agree to $0.005$ on the early window (`0.214–0.219`), on the matched late window $24^2\times 16$ (`seed=42`: `0.1503`) sits $\approx 0.056$ below $32^2\times 16$ (`0.2057`) and $48^2\times 16$ (`0.2071`). Two factors account for this: (i) on $N_\perp = 32, 48$, shells $8\text{–}10$ carry $\sim 13\%$ of $D_{\perp,\rm kin}$ and $\sim 7.5\%$ of $D_{\perp,\rm fl}$ that $N_\perp = 24$ ($n_{\max,p}=7$) truncates; and (ii) finite-window realization scatter is comparable in magnitude, as demonstrated directly by changing only the random seed on $24^2\times 16$ (`seed=101` gives `0.1930 ± 0.0259` on $t = 14\text{–}26$, within $0.4\sigma$ of `N32/N48`), while both `N32` and `N48` drop to `0.1602` and `0.1634` during the final sub-window $t = 22\text{–}26$. Importantly, our $N_\perp$-converged $32^2\times 16$ sweep at $10\times$ smaller $\nu_\perp = 10^{-13}$ (Table 3.3C below) still collapses strongly from `0.2510 → 0.1464 → 0.0793` across $M = 64 \to 128 \to 256$.

#### C. Additional $\nu_\perp$, forcing, outer-scale, and high-$\beta_e$ positive-control checks

| Check | Run | Grid / $\nu_\perp$ / Variant (Origin, $t$-avg) | $M$ | $D_\parallel/\varepsilon_W$ | $D_{\perp,\rm kin}/\varepsilon_W$ | $D_{\perp,\rm fl}/\varepsilon_W$ | $\Gamma_2/\varepsilon_W$ | $D_\parallel/\Gamma_2$ | Sum |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M64` | $32^2\times 16, \nu_\perp=10^{-13}$ (fresh, 7–18) | 64 | `0.2510 ± 0.0080` | 0.4769 | 0.2560 | 0.7353 | 0.3413 | 0.984 |
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M128` | $32^2\times 16, \nu_\perp=10^{-13}$ (rest. $t{=}18$, 20–26) | 128 | **`0.1464 ± 0.0134`** | 0.5223 | 0.2491 | 0.6871 | 0.2131 | 0.918 |
| $10\times$ smaller $\nu_\perp$ | `e015_bal_N32_nup1e13_M256` | $32^2\times 16, \nu_\perp=10^{-13}$ (rest. $t{=}18$, 21.1–26.9) | 256 | **`0.0793 ± 0.0070`** | 0.5947 | 0.2751 | 0.6733 | 0.1178 | 0.949 |
| Stronger $\varepsilon_W=1.0$ | `p_bal_M32_p6` / `p_bal_M64_p6` | $24^2\times 16, \nu_\perp=2\times 10^{-12}$ (fresh, 4–10) | 32 / 64 | `0.0561` / `0.0356` | `0.262` / `0.301` | `0.616` / `0.626` | `0.328` / `0.348` | `0.171` / `0.102` | `0.934` / `0.963` |
| $\varepsilon_W=1.0, 20\times$ smaller $\nu_\perp$ | `b1_e10_N32_bal_M64` | $32^2\times 16, \nu_\perp=10^{-13}$ (fresh, 4–10) | 64 | `0.0460 ± 0.0020` | 0.3242 | 0.5289 | 0.4082 | 0.1127 | 0.899 |
| OU forcing (`ou_tau=0.2`) | `e015_bal_ou_M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ (fresh 6–16 / rest. 18–24) | 64 / 128 | `0.4742` / **`0.2834`** | `0.448` / `0.554` | `0.112` / `0.106` | `0.889` / `0.840` | `0.534` / `0.337` | `1.034` / `0.943` |
| $\rho_i/L=0.05$ ($k_\perp^o d_e=0.63$) | `e015_bal_rho005_M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ (fresh 8–18 / rest. 20–26) | 64 / 128 | `0.6190` / **`0.4908`** | `0.307` / `0.431` | `0.062` / `0.069` | `0.936` / `0.929` | `0.661` / `0.529` | `0.988` / `0.992` |
| **Pos. control ($\beta_e=100\,m_e/m_i$)** | `b100_bal_M32` / `M64` / `M128` | $24^2\times 16, \nu_\perp=10^{-12}$ (fresh 3–8 / rest. 9–12) | 32 / 64 / 128 | `0.7835` / `0.7345` / `0.6688` | `0.063` / `0.090` / `0.107` | `0.171` / `0.183` / `0.168` | `0.847` / `0.833` / `0.799` | `0.925` / `0.882` / `0.837` | `1.017` / `1.008` / `0.943` |

- **$M \to 2M$ Hermite truncation checks** (matched restarts from Table 3.1): `0.1500 ± 0.0106` vs `0.1561 ± 0.0065` at $\nu_{\rm col}=7\times 10^{-10}$ ($0.49\sigma$, $\Gamma_{128}=1.2\times 10^{-54}$); `0.0703 ± 0.0016` vs `0.0689 ± 0.0027` at $\nu_{\rm col}=1.2\times 10^{-11}$ ($0.45\sigma$, $\Gamma_{256}=1.9\times 10^{-86}$).
- **$\Delta t \to \Delta t/2$:** `e015_bal_M128_dt2` ($\Delta t=0.002$) agrees with `e015_bal_M128_2xM` ($\Delta t=0.003$) to $0.45\sigma$ (`0.0703` vs. `0.0689`).
- **$\nu_\perp$ reduced $10\times\text{–}20\times$:** At $\varepsilon_W = 0.15, \nu_\perp = 10^{-13}$ ($32^2\times 16$), $D_\parallel/\varepsilon_W$ falls monotonically (`0.251 → 0.146 → 0.0793`) while $D_{\perp,\rm fl}$ stays flat (`0.25–0.28`) and $D_{\perp,\rm kin}$ absorbs the difference (`0.477 → 0.522 → 0.595`). At $\varepsilon_W = 1.0$, dropping $\nu_\perp$ by $20\times$ leaves $\gamma_{\perp,\rm med} = D_{\perp,m}/E_m$ unchanged (`2.23` vs `2.21`).

---

## 4. Analytical Bounds & Parameter-Free Scaling Test

### 4.1 Exact Time-Averaged Two-Step Cauchy–Schwarz + AM–GM Bound

Consider a statistically stationary state ($\overline{\Gamma}_m - \overline{\Gamma}_{m+1} = \overline{D}_{\perp,m} + \overline{D}_{\parallel,m}$ for $m \ge 2$, with $\overline{D}_{\perp,m} \ge 0$, $\overline{D}_{\parallel,m} \ge 0$, and $\overline{\Gamma}_{M+1} = 0$). Since $\overline{D}_{\perp,m} + \overline{D}_{\parallel,m} \ge 0$, the steady-state flux is non-negative and monotonically non-increasing: $\overline{\Gamma}_2 \ge \overline{\Gamma}_3 \ge \dots \ge \overline{\Gamma}_M \ge 0$. For $m \ge 3$, applying Cauchy–Schwarz jointly over wavevector $\mathbf{k}$ and time $t$ to the linear Hermite flux $\overline{\Gamma}_m^{\rm lin} = -\frac{v_{{\rm th}e}}{\sqrt{2}}\sqrt{m}\,\overline{\sum_{\mathbf{k}} w_z k_z \operatorname{Im}(g_{m,\mathbf{k}}^* g_{m-1,\mathbf{k}})}$ yields
$$|\overline{\Gamma}_m^{\rm lin}| \le \sqrt{2m}\, v_{{\rm th}e}\, k_{z,\rm eff}(m) \sqrt{\overline{E}_m \overline{E}_{m-1}}, \qquad k_{z,\rm eff}(m) \equiv \min\!\big(k_{z,\rm rms}(m),\, k_{z,\rm rms}(m-1)\big),$$
where $k_{z,\rm rms}(m) \equiv \big(\overline{\sum_{\mathbf{k}} w_z k_z^2 |g_{m,\mathbf{k}}|^2} / (2\overline{E}_m)\big)^{1/2}$.

Assume uniformly for all $m \ge m_0$ ($m_0 \ge 2$, whenever $\overline{\Gamma}_m > 0$):
1. **(A1) Uniform positive perpendicular damping rate:** $\gamma_{\perp,m} \equiv \overline{D}_{\perp,m}/\overline{E}_m \ge \gamma_{\perp,\min} > 0$;
2. **(A2) Nonlinear flux fraction uniformly below 1:** $\overline{\Gamma}_m^{\rm nl}/\overline{\Gamma}_m \le \eta_{\max} < 1$, so that $\overline{\Gamma}_m^{\rm lin} = \overline{\Gamma}_m - \overline{\Gamma}_m^{\rm nl} \ge (1 - \eta_{\max})\overline{\Gamma}_m$.

Using AM–GM, $\sqrt{\overline{E}_m \overline{E}_{m-1}} \le \frac{1}{2}(\overline{E}_m + \overline{E}_{m-1})$ (which requires **no** assumption on the ratio $\overline{E}_{m-1}/\overline{E}_m$), together with $\overline{E}_j \le \overline{D}_{\perp,j}/\gamma_{\perp,\min} \le (\overline{\Gamma}_j - \overline{\Gamma}_{j+1})/\gamma_{\perp,\min}$, gives for every $m \ge m_0 + 1$:
$$\overline{\Gamma}_m \le \frac{A_m}{2}\big(\overline{E}_m + \overline{E}_{m-1}\big) \le \frac{A_m}{2\gamma_{\perp,\min}}\big(\overline{\Gamma}_{m-1} - \overline{\Gamma}_{m+1}\big), \qquad A_m \equiv \frac{\sqrt{2m}\, v_{{\rm th}e}\, k_{z,\rm eff}(m)}{1 - \eta_{\max}}.$$
Since $\overline{\Gamma}_{m+1} \le \overline{\Gamma}_m$, rearranging yields the **exact two-step contraction**:
$$\overline{\Gamma}_{m+1} \le \left(1 + \frac{2\gamma_{\perp,\min}}{A_m}\right)^{-1} \overline{\Gamma}_{m-1} \implies \overline{\Gamma}_{m_0 + 2K} \le \overline{\Gamma}_{m_0} \exp\!\left[-\sum_{r=0}^{K-1} \ln\!\left(1 + \frac{2\gamma_{\perp,\min}}{A_{m_0 + 2r + 1}}\right)\right]$$
(and for odd $m - m_0$, $\overline{\Gamma}_m \le \overline{\Gamma}_{m-1}$). Notice this upper bound is independent of $\nu_{\rm col}$ and $M$ (we dropped $\overline{D}_{\parallel,j} \ge 0$). Furthermore, splitting $D_\parallel$ at any $m_* \in [3, M]$ gives
$$\overline{D}_\parallel = \sum_{m=3}^{m_*-1} 2\nu_{\rm col} m^p \overline{E}_m + \sum_{m=m_*}^M \overline{D}_{\parallel,m} \le \frac{2\nu_{\rm col} m_*^p}{\gamma_{\perp,\min}} \overline{\Gamma}_2 + \overline{\Gamma}_{m_*}.$$
Two distinct conditional consequences follow immediately:

- **Consequence 1 (Vanishing flux & vanishing $D_\parallel/\varepsilon_W$ under $k_{z,\rm eff}(m) = O(m^{1/2})$, in particular $o(m^{1/2})$):** If $\sum_{r=0}^\infty A_{m_0+2r+1}^{-1} = \infty$ — which holds whenever $k_{z,\rm eff}(m) = O(m^{1/2})$, and in particular whenever $k_{z,\rm eff}(m) = o(m^{1/2})$ — then $\overline{\Gamma}_m \to 0$ as $m \to \infty$ uniformly in $\nu_{\rm col}, M$. Choosing $m_*(\nu_{\rm col}) \to \infty$ with $\nu_{\rm col} m_*^p \to 0$ then proves $\overline{D}_\parallel/\varepsilon_W \to 0$ as $\nu_{\rm col} \to 0$ ($M \to \infty$) for every collision order $p > 0$. **Crucially, $k_{z,\rm eff}(m) = o(m^{1/2})$ does not yield $\exp(-c\sqrt{m})$:** if $k_{z,\rm eff}(m) \sim k_0 m^\alpha$ with $0 < \alpha < 1/2$, the sum grows only as $\sim m^{\frac{1}{2}-\alpha}$, giving $\sim \exp(-c\, m^{\frac{1}{2}-\alpha})$ (for example, $\alpha = 0.4$ gives only $\sim \exp(-c\, m^{0.1})$), and $\alpha = 1/2$ gives only power-law decay.
- **Consequence 2 (Stretched-exponential $\exp(-c_{\rm eff}\sqrt{m})$ rate under uniformly bounded $k_{z,\rm eff}$):** If in addition **(A3)** $k_{z,\rm eff}(m) \le k_{z,\max}$ uniformly for $m \ge m_0$, then $2\gamma_{\perp,\min}/A_j \ge c/\sqrt{j}$ with $c \equiv \frac{\sqrt{2}\,(1-\eta_{\max})\,\gamma_{\perp,\min}}{v_{{\rm th}e}\, k_{z,\max}}$. Using monotonicity of $x \mapsto \ln(1 + c/\sqrt{x})$ and $\ln(1+x) \ge (\ln(1+x_0)/x_0)\,x$ for $0 \le x \le x_0 \equiv c/\sqrt{m_0+1}$ gives the exact non-asymptotic stretched-exponential bound (for $m = m_0 + 2K$, without assuming $\overline{E}_{m-1} \approx \overline{E}_m$):
  $$\overline{\Gamma}_m \le \overline{\Gamma}_{m_0} \exp\!\left[-c_{\rm eff}\left(\sqrt{m+1} - \sqrt{m_0+1}\right)\right], \qquad c_{\rm eff} = c\,\frac{\ln(1 + c/\sqrt{m_0+1})}{c/\sqrt{m_0+1}} \xrightarrow{m_0 \to \infty} c.$$
  Equivalently, in the single-step heuristic $\overline{\Gamma}_{m+1} = \overline{\Gamma}_m (1 + \gamma_{\perp,m}/v_m)^{-1}$ (with $v_m \equiv \overline{\Gamma}_m/\overline{E}_m$), bounding $v_m^{\rm lin} \le \sqrt{2m}\,v_{{\rm th}e}\,k_{z,\rm eff}(m)\sqrt{\overline{E}_{m-1}/\overline{E}_m}$ yields the same $\exp(-c\sqrt{m})$ rate under **both** uniformly bounded $k_{z,\rm eff}(m)$ and comparable neighbouring energies $\overline{E}_{m-1} \approx \overline{E}_m$. For $n_{z,\rm eff} \approx 1$ ($k_{z,\rm eff} = 2\pi/L$), constant $\gamma_{\perp,m} \approx \gamma_\perp$, and $\eta_{\max} \ll 1$, both give the **parameter-free slope ratio**
  $$\frac{c_{\rm sqrt}}{\gamma_\perp} = \frac{\sqrt{2}}{2\pi\,v_{{\rm th}e}} = 0.2251\,v_{{\rm th}e}^{-1}.$$

Both the exact two-step inequality (on 200 adversarial sequences including $10^8$-oscillating $E_m$, plus the $\alpha \in \{0, 0.2, 0.4\}$ exponent test) and its empirical satisfaction across all seven staged simulation spectra are verified in [`verify_bound.py`](file://verify_bound.py).

### 4.2 Empirical Fit-Range & Scaling Diagnostics

*(The free stretched-exponential exponent $b$ in $e^{-cm^b}$ is sensitive to the fit interval — especially near the onset of collisional damping — whereas $\Gamma_\infty = 0.0000$ and $c_{\rm sqrt}/\gamma_{\perp,\rm med}$ are stable across windows; `E_{m-1}/E_m` and implied $n_{z,\rm eff} \equiv (\Gamma_m/\sqrt{E_m E_{m-1}})/(\sqrt{2m}\,2\pi v_{{\rm th}e})$ are reported over the middle interval for 3-window runs and the second interval `[12, 50]` for 2-window runs.)*

| Run | Fit range $[m_{\rm lo}, m_{\rm hi}]$ | Free $b$ in $e^{-cm^b}$ | `rms(sqrt)` vs `rms(pow)` | $\Gamma_\infty$ | $\max|\Gamma_m^{\rm nl}/\Gamma_m|$ ($m{\ge}4$) | $\overline{E}_{m-1}/\overline{E}_m$ med `[min,max]` | Implied $n_{z,\rm eff}$ med `[min,max]` | Obs. $c_{\rm sqrt}/\gamma_{\perp,\rm med}$ | Pred. $\frac{\sqrt{2}}{2\pi v_{{\rm th}e}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `e015_bal_M256` | `[16, 120]` / `[48, 120]` / `[48, 140]` | `0.285` / `0.559` / `0.938` | `0.0048` vs `0.0169` (`[48,120]`) | `0.0000` | 13.0% | 1.024 `[0.995, 1.058]` | 1.21 `[0.97, 1.49]` | `0.210` / **`0.195`** / `0.206` | 0.2251 |
| `e015_bal_M512`\* | `[32, 224]` / `[64, 224]` / `[64, 260]` | `0.301` / `0.640` / `0.997` | `0.0141` vs `0.0322` (`[64,224]`) | `0.0000` | 8.3% | 1.013 `[0.982, 1.054]` | 0.98 `[0.92, 1.13]` | `0.260` / **`0.250`** / `0.269` | 0.2251 |
| `e015_bal_N32_nup1e13_M256` | `[16, 100]` / `[32, 100]` / `[48, 120]` | `0.234` / `0.248` / `0.629` | `0.0085` vs `0.0084` (`[32,100]`) | `0.0000` | 9.4% | 1.025 `[0.820, 1.361]` | 1.04 `[0.70, 1.30]` | `0.238` / **`0.218`** / `0.208` | 0.2251 |
| `e015_imb_M256` | `[16, 100]` / `[32, 100]` / `[48, 120]` | `0.296` / `0.493` / `1.260` | `0.0049` vs `0.0150` (`[32,100]`) | `0.0000` | 25.4% | 1.020 `[0.933, 1.157]` | 0.92 `[0.68, 1.05]` | `0.261` / **`0.247`** / `0.270` | 0.2251 |
| `e015_bal_ou_M128` | `[8, 40]` / `[12, 50]` | `0.487` / `0.572` | `0.0013` vs `0.0169` (`[8,40]`) | `0.0000` | 4.1% | 1.042 `[0.999, 1.172]` | 0.92 `[0.71, 1.11]` | **`0.253`** / `0.246` | 0.2251 |
| `e015_bal_rho005_M128` | `[8, 40]` / `[12, 50]` | `0.619` / `0.754` | `0.0045` vs `0.0137` (`[8,40]`) | `0.0000` | 10.9% | 1.019 `[0.721, 1.585]` | 0.83 `[0.65, 0.93]` | **`0.289`** / `0.304` | 0.2251 |
| `b100_bal_M128` ($\beta_e=100 m_e/m_i$) | `[8, 40]` / `[12, 50]` | `0.516` / `1.563` | `0.0011` vs `0.0033` (`[8,40]`) | `0.0000` | 11.6% | 1.081 `[0.690, 1.616]` | 0.67 `[0.47, 0.87]` | **`0.052`** / `0.061` | 0.0225 |

In `e015_bal_N32_nup1e13_M256` (`fig3_mechanism_and_kperp.png`), 70% of $D_\parallel(k_\perp)$ occurs at $k_\perp d_e \le 2.5$ (`shells 1–4`), whereas $D_{\perp,\rm kin}(k_\perp)$ peaks sharply at the perpendicular dissipation scale $k_\perp d_e = 5.65$ (`shell 9`, $4\times$ above `shell 10`).

---

## 5. Figures

- `fig1_dpar_vs_mcut.png` — $D_\parallel/\varepsilon_W$ and $D_\parallel/\Gamma_2$ vs. collisional cutoff $m_{\rm cut}$ ($m_{95}$ for $p=1$) across balanced, imbalanced, $10\times$ smaller $\nu_\perp$, balanced Lenard–Bernstein $p=1$, $\rho_i/L=0.05$, and $\beta_e = 100\,m_e/m_i$ control.
- `fig2_hermite_flux_spec.png` — Normalized Hermite flux $\Gamma_m/\Gamma_2$ (with $e^{-0.211\sqrt{m}}$ analytic overlay) and Hermite spectrum $E_m/E_2$.
- `fig3_mechanism_and_kperp.png` — $\gamma_{\perp,m} = D_{\perp,m}/E_m$, normalized streaming speed $v_m/(\sqrt{2m}\,2\pi v_{{\rm th}e}/L)$, and $k_\perp d_e$ dissipation partition.
- `fig4_convergence_checks.png` (regenerated by [`make_fig4.py`](file://make_fig4.py)) — (a) matched early ($t=6\text{–}14$) vs. matched late ($t=14\text{–}26$) $M=64$ grid & seed checks ($24^2\times 16$ `s=42`/`101`, $24^2\times 32$, $32^2\times 16$, $48^2\times 16$); (b) $M=16$ IC, seed, $\Delta t$, and window sensitivity; (c) Hermite truncation ($M\to 2M$) and $\Delta t \to \Delta t/2$ checks.

---

## 6. Scope, Limitations & Weakest Step

- **Explicit scope & non-commuting limits:** Results apply specifically to the ordered limit $\lim_{\nu_{\rm col}\to 0}$ at **fixed** $\nu_\perp > 0$ (matching the problem statement's *"Hold the forcing and the perpendicular dissipation fixed, and let the collision rate go to zero"*) for periodic KREHM with $\nu_\perp \nabla_\perp^8$ acting on all Hermite moments $m \ge 0$ (`arXiv:2504.16177` Eq. (21)), $\tau = Z = 1$, $\beta_e = m_e/m_i$ ($d_e = \rho_i$), $\rho_i/L \in \{0.05, 0.10\}$, reduced spatial grids $N_\perp \in \{24,32,48\}, N_z \in \{16,32\}$ (vs. $128^3$ in `arXiv:2504.16177`), and stationary $M \le 256$ (plus preliminary $M = 512$). The two limits $(\nu_\perp \to 0, \nu_{\rm col} \to 0)$ do not trivially commute if taking $\nu_\perp \to 0$ first causes $k_{z,\rm eff}(m)$ to grow unboundedly via critical balance. Furthermore, at $\beta_e = m_e/m_i \approx 1/1836$, $k_\perp d_e = 5.65$ corresponds to $k_\perp \rho_e \approx 0.13 \ll 1$, so $D_{\perp,\rm kin}$ here is **grid-scale perpendicular hyperviscous dissipation of $g_{m\ge 2}$**, not kinetic $k_\perp \rho_e \sim 1$ FLR dissipation.
- **Weakest steps & caveats:**
  1. **IC, restart, seed, and window sensitivity:** Single-window `±` bars omit dependence on initial amplitude, restart state, random seed, and averaging window. As §3.3 quantifies, finite-window ($12\,t_A$) realization/IC scatter is $\sim 0.04\text{–}0.06$ at $M = 64$ (and up to $\sim 0.16$ during delayed spin-up at $M = 16$), and $N_\perp = 24$ truncates $\sim 10\%$ of high-$k_\perp$ dissipation shells compared to $N_\perp = 32, 48$ at $\nu_\perp = 10^{-12}$.
  2. **Imbalanced $p = 1$ and $p = 2$:** The two imbalanced Lenard–Bernstein ($p = 1$) runs rise from $0.164$ to $0.298$ across different restart amplitudes ($W = 1.29$ vs. $0.49$), and $p = 2$ has only a single balanced point, leaving their $\nu_{\rm col} \to 0$ scaling untested here.
  3. **Non-stationary $M = 512$ continuation & drifts:** `e015_bal_M512` (`t = 36.6–41.0`, `budget_sum = 0.462`) and `e015_bal_p1_nu0015` (`t = 36.1–41.9`, `budget_sum = 0.462`) share an intermittent energy build-up ($W: 0.285 \to 0.705$) after restarting from `e015_bal_M256` at $t=34$, with instantaneous $D_\parallel/\Gamma_2$ still rising inside `M512` (`0.027 → 0.063`), so our headline stationary claim rests on $M \le 256$. Minor end-of-window drifts also appear in `e015_imb_M256` and `e015_bal_p1_nu0015_ss`.
  4. **Unexplored regimes:** True $N_\perp = 128$, the joint limit $\nu_\perp, \nu_{\rm col} \to 0$, an imbalanced sweep at $N_\perp = 32, \nu_\perp = 10^{-13}$, and a rigorous unconditional proof of $\gamma_{\perp,\min} > 0$, $\sup_m \Gamma_m^{\rm nl}/\Gamma_m < 1$, and bounded $k_{z,\rm eff}(m)$ as $M \to \infty$ remain open.

---

## 7. Reproduction Commands

Run all commands from the directory containing `krehm.cpp`:

```bash
g++ -O3 -march=native -fopenmp -o krehm krehm.cpp -ldl -lm
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1

# 1. Nonlinear free-energy conservation (max |dW/W0| = 1.175e-7 at dt=0.005, 3.725e-9 at dt=0.0025)
./krehm --Nperp 24 --Nz 16 --M 16 --rho_i 0.10 --beta_ratio 1.0 --init_amp 0.05 --init_m_max 16 \
  --dt 0.005 --t_end 2.0 --diag_every 0.5 --test_mode 2 --threads 1 --out tc_005

# 2. Linear KREHM dispersion & Landau damping vs exact Z(zeta), and analytical bound verification
python3 verify_linear.py
python3 verify_bound.py

# 3. Reproduce balanced spin-up (b1_e015_bal_M64, t=0..14) and t=14 restarts (e015_bal_M16, e015_bal_M64_eq)
./krehm --Nperp 24 --Nz 16 --M 64 --rho_i 0.10 --beta_ratio 1.0 --eps_W 0.15 --sigma_eps 0.0 \
  --nu_perp 1e-12 --nu_col 7e-10 --col_p 6 --dt 0.004 --t_end 14.0 --t_avg_start 5.6 \
  --diag_every 0.10 --init_amp 0.05 --threads 1 --save_restart ckpt_bal_M64_t14.bin --out repro_b1_M64
./krehm --Nperp 24 --Nz 16 --M 16 --rho_i 0.10 --beta_ratio 1.0 --eps_W 0.15 --sigma_eps 0.0 \
  --nu_perp 1e-12 --nu_col 6e-7 --col_p 6 --dt 0.004 --t_end 26.0 --t_avg_start 16.0 \
  --diag_every 0.10 --load_restart ckpt_bal_M64_t14.bin --threads 1 --out repro_bal_M16
./krehm --Nperp 24 --Nz 16 --M 64 --rho_i 0.10 --beta_ratio 1.0 --eps_W 0.15 --sigma_eps 0.0 \
  --nu_perp 1e-12 --nu_col 7e-10 --col_p 6 --dt 0.004 --t_end 26.0 --t_avg_start 16.0 \
  --diag_every 0.10 --load_restart ckpt_bal_M64_t14.bin --threads 1 --out repro_bal_M64_eq
python3 analyze.py --t_avg_start 14.0 --t_avg_end 26.0 repro_bal_M16 repro_bal_M64_eq

# 4. Matched late-window M=64 grid check (replace Nperp/Nz with 32/16, 48/16, or 24/32)
./krehm --Nperp 32 --Nz 16 --M 64 --rho_i 0.10 --beta_ratio 1.0 --eps_W 0.15 --sigma_eps 0.0 \
  --nu_perp 1e-12 --nu_col 7e-10 --col_p 6 --dt 0.004 --t_end 26.0 --t_avg_start 14.0 \
  --diag_every 0.10 --init_amp 0.05 --threads 1 --out repro_N32_M64_late
python3 analyze.py --t_avg_start 6.0 --t_avg_end 14.0 repro_N32_M64_late
python3 analyze.py --t_avg_start 14.0 --t_avg_end 26.0 repro_N32_M64_late

# 5. Regenerate Fig. 4 and inspect Hermite flux fits from staged data
python3 make_fig4.py
python3 fit_flux.py data/e015_bal_M256 data/e015_imb_M256 data/b100_bal_M128
```
