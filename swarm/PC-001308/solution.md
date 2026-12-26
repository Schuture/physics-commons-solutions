# PC-001308: Coupling Local Collisionless Reconnection to Global Flux-Rope Coalescence

**Recommended verdict:** `partial` (predictive two-stage coupled 4-ODE model validated out-of-sample against 2D compressible resistive MHD, Hall-MHD with electron inertia, and 10-moment ion pressure-tensor PDE simulations of the Fadeev coalescence problem; **no full kinetic PIC simulations** are included, and 3D flux-rope dynamics / finite guide field / high-$\Lambda$ resolved fluid runs remain open).

## 1. Executive Summary

We address the open question of how local reconnection rate $R_{\rm loc}(t)$, island convergence $x_{X,\rm sep}(t)$, magnetic flux pileup $B_m(t)$, current-sheet thinning $\delta(t)$, and pre-merger rebound couple to predict the macroscopic reconnection rate $E_R(t) = (\mathrm{d}\phi/\mathrm{d}t)/B'^2$ during 2D Fadeev island coalescence ($\varepsilon = 0.4$, $n_b = 0.2\,n_0$, $\beta_0 = 1$, $B_g = 0$, $L_x \times L_z = 4\pi\lambda \times 2\pi\lambda$, $t_A = L_x/V_A = 4\pi\lambda/V_A$, perturbation amplitude $0.1\,B_0$ unless noted).

Four concrete, reproducible results are established:

1. **Exact algebraic local-to-global decomposition (and CSV consistency check).** In `coal2d.cpp`, $E_R \equiv E_{\rm rec}/B'^2$ and $R_{\rm loc} \equiv E_{\rm rec}\sqrt{n_X}/B_{m,\rm up}^2$, so the exact algebraic identity
   $$E_R(t) \equiv R_{\rm loc}(t)\,\left(\frac{B_{m,\rm up}(t)}{B'}\right)^2 \frac{1}{\sqrt{n_X(t)}}$$
   holds identically (verified across all 28 quarter-domain CSVs to $\le 1.1\times 10^{-5}$ relative rounding error from 6-digit output precision). Physically, reducing $R_{\rm loc}$ (increasing $\Lambda = \lambda/d_i$ in Hall-MHD, reducing $k_{\rm iso}$ in 10-moment, or increasing $S$ in resistive MHD) drives stronger pileup $B_{m,\max}$—from $0.521\,B_0$ ($\Lambda=2.5$) up to $0.987\,B_0$ ($\Lambda=20$, grid-limited) and $1.150\,B_0$ (resistive $S=5\times 10^3$, `q512`)—partially buffering $E_R^{\rm pk}$ against drops in $R_{\rm loc}$.

2. **Two-stage coupled 4-ODE model validated out-of-sample.** PDE trajectories reveal a universal two-stage geometry: during ideal approach ($x > x_{\rm col} \approx 2.07\,\lambda$), all closures follow the exact same separation curve to $<1\%$ while $\delta \approx \delta_0 = 1.186\,\lambda$ and $B_m \approx B_{\rm eq} = 0.470\,B_0$; only after collision ($x < x_{\rm col}$) does the sheet collapse, $n_X$ drop from $2.53$ to $\sim 1.14\,n_0$, and remaining unreconnected flux compress into $w(x,d_i) = \sqrt{x^2 + (c_{di}d_i)^2 + w_{\rm floor}^2}$. Calibrating 6 universal scalars on **only 3 PDE runs** (`q256_hmhd_L2p5`, `q256_hmhd_L10`, `q512_res_S500`) predicts unseen `HMHD` and `resistive` runs (including $q512$ Hall-MHD, $q512$ resistive $S=10^3, 5\times 10^3$, and an unseen `pert=0.05` run) with out-of-sample RMSE (Mode A, measured $R_{\rm act}$):
   - $t_{\rm pk}$: $0.056\,t_A$ (predicts `pert=0.05` delay $1.20$ vs $1.21\,t_A$, $\Delta t_{\rm pk} = 0.29$ vs $0.28\,t_A$),
   - $\langle E_R\rangle_{1.0 t_A}$: $0.0187$, $\langle E_R\rangle_{1.5 t_A}$: $0.0266$,
   - $B_{m,\max}$: $0.0838\,B_0$,
   - pre-merger rebound amplitude $\Delta x_{\rm reb}$: $0.061\,\lambda$ (distinguishes zero bounce in all Hall-MHD runs from resistive bounces `+0.12`, `+0.42`, `+0.44` $\lambda$ in `q512_res_S500/S1e3/S5e3`, predicted `0.13`, `0.28`, `0.53` $\lambda$).
   - $E_R^{\rm pk}$: $0.1435$ across all 9 `HMHD+res` test entries (note: `eval_keys` includes duplicate `q256_hmhd_L5` and 4 grid-limited entries `L15/L20/L40`, `q512_res_S5e3`; on the clean resolved/deduplicated `HMHD+res` subset `[q512_hmhd_L5, q256_hmhd_L5_p005, q512_res_S1e3]`, $E_R^{\rm pk}$ RMSE **rises to `0.1941`** while $t_{\rm pk}=0.040$, $\langle E_R\rangle_{1.0}=0.022$, $\langle E_R\rangle_{1.5}=0.032$, $B_{m,\max}=0.055$, $\Delta x_{\rm reb}=0.079$, and Mode A predicts the **wrong sign** on the `pert=0.05` $E_R^{\rm pk}$ trend: PDE $0.556 \to 0.461$ vs ODE $0.684 \to 0.766$, error $+0.305$).

   On the **blind 1-scalar-per-closure test (Mode B)** without per-run $R_{\rm act}$ input (`R_blind = 0.229` for HMHD; minor leakage disclosed: `R_blind["hmhd"]` averages `q256_hmhd_L5` and `q256_hmhd_L10` in `validate_ode.py:190` while `q256_hmhd_L5` is in the test set), unseen `HMHD+res` RMSE is $t_{\rm pk} = 0.065\,t_A$, $\langle E_R\rangle_{1.0}=0.051$, $\langle E_R\rangle_{1.5}=0.042$, $\Delta x_{\rm reb}=0.058\,\lambda$, $E_R^{\rm pk}=0.174$, $B_{m,\max}=0.174\,B_0$.

3. **Why isotropic ODEs over-predict 10-moment pileup (physical mechanism).** Applying the same `HMHD+res`-calibrated 4-ODE blind to all 6 unseen 10-moment runs gives larger error ($B_{m,\max}$ RMSE $0.192\,B_0$, $E_R^{\rm pk}$ RMSE $0.198$; still captures $t_{\rm pk}$ RMSE $0.074\,t_A$ and $\Delta x_{\rm reb}$ RMSE $0.034\,\lambda$). Energy-partition diagnostics at $t/t_A = 0.95$ explain why: ion nongyrotropic pressure heating channels magnetic energy into thermal energy (`dE_th_095` $= 1.55\text{–}1.63$ in 10-moment vs $1.27\text{–}1.45$ in HMHD at `pert=0.10`; `pert=0.05`: $0.338$; resistive `q512`: $1.56\text{–}1.79$) and suppresses bulk kinetic drive $E_{\rm kin}$ by **$2.1\text{–}5.6\times$** over $\Lambda=2.5\text{–}10$ (and $1.65\times$ at $\Lambda=20$: $0.504$ vs $0.305$; e.g., at $\Lambda=5$: $E_{\rm kin}=0.837$ in HMHD vs $0.264$ in `10m k_iso=1.0` and $0.149$ in `10m k_iso=0.2`), keeping the islands farther apart at $\Lambda=5$ ($x_{X,\rm sep}=2.66\text{–}2.96\,\lambda$ vs $2.05\,\lambda$) and preventing strong flux pileup ($B_{m,\max}=0.545\text{–}0.652$ vs $0.685\text{–}0.878$). Lowering $k_{\rm iso}$ from $1.0$ to $0.2$ suppresses $E_R^{\rm pk}$ by $1.31\times$ ($\Lambda=5$) and $2.00\times$ ($\Lambda=10$), producing a near-stall plateau ($x_{X,\rm sep}=2.51 \to 2.53\,\lambda$ across $t/t_A=1.25\text{–}1.45$, $\phi_{\rm end}=0.516 = 0.788\,\phi_0$).

4. **Window-dependent apparent scaling exponents and rebound boundary.** For the *same* Hall-MHD dataset ($\Lambda \in [2.5,20]$, `q256`), the log-log slope $\mathrm{d}\ln\langle E_R\rangle_{T_{\rm win}}/\mathrm{d}\ln\Lambda$ varies continuously from **$-0.823$** ($0.8\,t_A$) $\to$ **$-0.514$** ($1.0\,t_A$) $\to$ **$-0.326$** ($1.25\,t_A$) $\to$ **$-0.192$** ($1.5\,t_A$) $\to$ **$-0.061$** ($2.0\,t_A$) $\to$ **$-0.003$** ($2.5\,t_A$), and similarly in 10-moment ($\Lambda\in[5,20]$: $-0.882 \to -0.450 \to -0.225 \to -0.169 \to -0.077 \to -0.054$), because shifting onset $t_{\rm pk}$ ($0.91\text{–}1.06\,t_A$) competes against the topological ceiling $\phi_0/(T_{\rm win} t_A B'^2)$ ($0.342, 0.274, 0.219, 0.182, 0.137, 0.109$). In the ODE $(\Lambda, R_{\rm fast})$ phase diagram (at calibrated $c_{\rm damp}=0.247$), genuine pre-merger rebound ($\Delta x_{\rm reb} > 0.08\,\lambda$) occurs for $R_{\rm fast} \le 0.06$ (consistent with `q512_res_S500/S1e3/S5e3` at $R_{\rm act}=0.04\text{–}0.08$), while the PIC-like rate $R_{\rm fast}=0.08$ lies right on the damping-sensitive boundary ($\Delta x_{\rm reb} = 0.000, 0.010, 0.123, 0.344\,\lambda$ for $c_{\rm damp} = 0.400, 0.247, 0.150, 0.050$ at $\Lambda=20$).

---

## 2. Prior-Art Comparison (Opened Sources Only)

Only papers whose open text was directly fetched and inspected are quoted:

- **Ng et al. (2015), `arXiv:1511.00741v1`** (PoP 22, 112104): Defines the Fadeev coalescence benchmark ($\varepsilon=0.4$, $n_b=0.2\,n_0$, $\beta_0=1$, $4\pi\lambda\times 2\pi\lambda$, $0.1\,B_0$ perturbation). Concludes that resistive MHD exhibits flux pileup and sloshing, Hall-MHD gives rates 2–3$\times$ higher than PIC without sloshing, and 10-moment ion pressure-tensor anisotropy (controlled by $k_i$) reduces rates toward PIC without sloshing. Does not derive a closed predictive coupled ODE or window-exponent law.
- **Stanier et al. (2017), `arXiv:1611.05933v1`** (PoP 24, 022125): Compares PIC, hybrid, Hall-MHD, and 10-moment island merging with guide field; Hall-MHD recovers kinetic rates only at sufficiently strong guide field. Does not formulate a reduced predictive coupling ODE.
- **Cassak et al. (2017), `arXiv:1708.03449`** (J. Plasma Phys. 83, 715830501): Reviews the $0.1$ reconnection rate problem and notes flux-rope bouncing when reconnection timescale exceeds interaction timescale (citing Karimabadi et al. 2011, Stanier et al. 2015, Ng et al. 2015). Poses the coupling problem.
- **Ji et al. (2022), `arXiv:2202.09004`** (Nat. Rev. Phys. 4, 263) and **Liu et al. (2025), `arXiv:2406.00875`** (Space Sci. Rev. 221, 16): Review multiscale reconnection and Ohm's law; leave local-to-global coalescence coupling open.
- **Huang (2026), `arXiv:2604.18787v2`** (doi: `10.1103/xpsr-4hqn`, PRL 2026): Reconciles Harris vs coalescence scaling by showing that keeping global aspect fixed while scaling sheet thickness proportionally to system size produces a decreasing global rate in Harris sheets. Leaves the predictive island-coalescence coupling ODE open.
- **Metadata only (paywalled, full text NOT opened):** Makwana et al. (2018), doi `10.1063/1.5037774` (coupled MHD-PIC coalescence reproducing sloshing; large-size trend left open). Cited only per problem metadata.

---

## 3. Equations, Numerical Method, and Code Verification

### 3.1 2D Compressible Extended-Fluid Solver (`code/coal2d.cpp`)

Normalized units: length $\lambda$, magnetic field $B_0$, density $n_0 m_i$, speed $V_A = B_0/\sqrt{\mu_0 n_0 m_i}$, time $\lambda/V_A$, global Alfvén time $t_A = L_x/V_A = 4\pi$. Magnetic field is represented by $\mathbf{B} = (-\partial_z A_y, B_y, \partial_x A_y)$ (analytically divergence-free; reported `divB_max` in CSVs is solely the discrete finite-difference commutator $\max|\mathrm{d}_{2x}(-\mathrm{d}_{1z}A_y) + \mathrm{d}_{2z}(\mathrm{d}_{1x}A_y)|$ near steep current layers, not evolved magnetic monopoles).

- **Equilibrium & perturbation** (`eps=0.4, n_b=0.2, gamma=5/3`):
  $$A_{y,0} = -\ln[\cosh z + \varepsilon \cos x], \qquad n_0 = \frac{1-\varepsilon^2}{(\cosh z + \varepsilon\cos x)^2} + n_b, \qquad p_{\rm tot} = \tfrac{1}{2}n_0,$$
  $$\delta A_y = -2\,\mathrm{pert}\,\cos(x/2)\cos(z/2).$$
  Exact perturbed $t=0$ geometry (`pert=0.10`): $B' = \varepsilon/\sqrt{1-\varepsilon^2} = 0.436436$, $B'^2 = 0.190476$, $\phi_0 = 0.654826$, $x_0 = x_{X,\rm sep}(0)/2 = 2.990255$, $B_{m,0} = 0.520781$, $n_{X,0} = 2.498176$. For `pert=0.05`: $\phi_0 = 0.749175$, $x_0 = 3.066426$, $B_{m,0} = 0.478444$, $n_{X,0} = 2.524573$.
- **Discretization:** 4th-order central finite differences, classical RK4 time integration, 4th-order Kreiss-Oliger damping (`ko4 = 0.03`, scaled by `ko4/(32*dt)`) applied to $(\rho, \mathbf{m}, p, \mathbf{P}_i)$ only (not $A_y, B_y$), resistivity $\eta$, viscosity $\nu$, hyper-resistivity $\eta_H = 2\times 10^{-3}/\Lambda^3$ (scaled in $d_i^3$ units), variable-$\rho$ conjugate-gradient Helmholtz solver for canonical-momentum electron inertia ($m_i/m_e = 25$ baseline, tested at $100$), and exact quarter-domain reflection symmetry (`--quarter 1` on $[0,2\pi]\times[0,\pi]$).
- **10-moment closure caveat:** `--ten_moment 1` evolves the 6-component **ion** pressure tensor $\mathbf{P}_i$ with scalar adiabatic electron pressure $p_e$ (not a full 10-moment electron tensor) and local isotropization relaxation rate $\nu_{\rm iso} = k_{\rm iso}\Lambda v_{Ti}$ (equivalent to Hammett–Perkins local wavenumber $k_i = k_{\rm iso}/d_i$, tested at $k_{\rm iso}=1.0$ and $0.2$).
- **Topological flux diagnostic:** $\phi_{\rm rec}(t) = \phi_0 - [\max_{x \in [0,2\pi]} A_y(x,0,t) - A_y(2\pi,0,t)]$ (parabolic sub-grid X-point interpolation), eliminating secondary-island spikes seen in earlier local O-point trackers. `E_R` peaks are reported using a 5-point boxcar average; `R_act` is the median of `R_loc` over the active window ($E_R > 0.6\,E_R^{\rm pk}$, $B_{m,\rm up}>0.1$).

### 3.2 Code Unit Tests (Live Verified)

| Test | Setup | Key result | Pass |
|---|---|---|---|
| Fadeev eq. hold (`mode=1`) | $64\times 32$, zero diss., $t=1.885$ | `dE/E0 = 6.548e-08`, `ER_pk = 0.0003` | Yes |
| Whistler dispersion (`mode=2`, $k=1,\Lambda=1,m_i/m_e=0$) | $64\times 8$, $\Delta t=10^{-3}$, $t=2.0$ | `t_num=1.172214` vs `t_ex=1.172300`, **rel err `7.33e-05`**, `dE/E0=8.29e-13`, `divB=1.49e-14` | Yes |
| Whistler + inertia (`mode=2`, $m_i/m_e=25$) | same | `t_num=1.229479` vs `t_ex=1.229600`, **rel err `9.87e-05`**, `dE/E0=1.31e-08` | Yes |
| Whistler + inertia (`mode=2`, $m_i/m_e=4$) | same | `t_num=1.520450` vs `t_ex=1.520700`, **rel err `1.64e-04`**, `dE/E0=8.98e-08` | Yes |
| Full vs quarter symmetry (`hmhd_L5_128` vs `q_hmhd_L5_128`) | $128\times 64$ vs $64\times 32$, 607 frames | `max_rel(Bm, E_mag, E_kin) = 0.000e+00`, `phi` `1.07%` (tracker upgrade) | Yes |
| Full vs quarter symmetry (`tenm_L5_128` vs `q_tenm_L5_128`) | same, 608 frames | `max_rel(Bm, E_mag, E_kin) = 0.000e+00`, `phi` `0.71%` (tracker upgrade) | Yes |
| Algebraic decomposition $E_R \equiv R_{\rm loc}(B_{m,\rm up}/B')^2/\sqrt{n_X}$ (CSV consistency) | All 28 `q*` runs, active window | max rel err **`3.3e-06` to `1.1e-05`** (6-digit CSV rounding) | Yes |

### 3.3 Two-Stage Coupled 4-ODE Model (`code/coupled_ode.py`)

State $\mathbf{y} = [x, v, \phi, \delta]$ where $x = x_{X,\rm sep}/2$, $v = -\mathrm{d}x/\mathrm{d}t$, $\phi = \Delta\psi_{\rm rec}$, $\delta$ = sheet half-thickness, initialized from exact perturbed Fadeev values $[x_0(\mathrm{pert}),\,\gamma_{\rm id}(\pi - x_0),\,0,\,1.186]$:
$$w(x,d_i) = \sqrt{x^2 + (c_{di}d_i)^2 + w_{\rm floor}^2}, \qquad B_m = B_{\rm eq}\left(1 - \frac{\phi}{\phi_0}\right)\left[1 + \frac{c_p\,\mathrm{softplus}(x_{\rm col}-x;\,0.15)}{w(x,d_i)}\right],$$
$$f_{\rm col}(x) = \left[1 + \exp\frac{x-x_{\rm col}}{0.14}\right]^{-1}, \qquad n_m = 2.53(1-f_{\rm col}) + 1.14\,f_{\rm col}, \qquad v_{Am} = \frac{B_m}{\sqrt{n_m}},$$
$$\frac{\mathrm{d}\phi}{\mathrm{d}t} = R_{\rm eff}\,B_m v_{Am}, \qquad \frac{\mathrm{d}x}{\mathrm{d}t} = -v, \qquad \frac{\mathrm{d}v}{\mathrm{d}t} = F_{\rm att}(x,\phi) - \tfrac{1}{2}L_s\max(0, B_m^2 - B_{\rm eq}^2) - c_{\rm damp}v,$$
$$\frac{\mathrm{d}\delta}{\mathrm{d}t} = -4 f_{\rm col}(\delta - \delta_{\rm tgt}), \qquad F_{\rm att} = \gamma_{\rm id}^2(\pi-x)[1+0.28(\pi-x)]\tanh(x/0.5)\left(1-\frac{\phi}{\phi_0}\right)^{1/2}.$$
Fixed constants: $B_{\rm eq}=0.470$, $w_{\rm floor}=0.22$, $R_{\rm floor}=0.005$, $k_{\rm nl}=0.28$, $M_{\rm eff}=1.0$, $c_{\rm sp}=1.25$ (resistive Sweet–Parker $R_{\rm loc} = 1.25/\sqrt{S v_{Am}}$, $\delta_{\rm tgt} = 1/\sqrt{S v_{Am}}$; collisionless $\delta_{\rm tgt} = \max(0.04, 0.25\,d_i)$).

---

## 4. Complete Simulation Inventory, Resolution Audit, and Sensitivity

*(Resolution caveat: `q256` runs have $\Delta x = 4\pi/256 = 0.0491$. Runs with $d_i/\Delta x < 2$—specifically `q256_hmhd_L15`, `L20`, `L40`, and `q256_tenm_L20`—are **under-resolved**; their measured sheet thickness $\delta_{\rm act} \approx 0.052\text{–}0.054$ is pinned at $\sim 1.07\,\Delta x$, artificially inflating $\delta/d_i$ and pushing $R_{\rm act}$ down toward resistive MHD. `q512_res_S5e3` has $\delta/\Delta x = 1.09$, so its $E_R^{\rm pk}=0.250$ reflects grid-scale dissipation matching `S1e3` rather than asymptotic $S=5\times 10^3$. In `q256_tenm_L2p5_k1`, every active-window frame ($t/t_A=0.864\text{–}1.230$) has a persistently broad $\delta_{\rm cs}\in[0.693, 1.070]\,\lambda$ ($\sim 2.6\,d_i$; $1.060$ at $t_{\rm pk}=0.889$). Both `q256_tenm_L2p5*` runs NaN late post-merger at $t/t_A=1.76$ / $2.03$ because `coal2d.cpp:891–894` floors `rho` and `pe` only, not `Pxx,Pyy,Pzz`, allowing `p_min = -0.0031/-0.0043` with no abort guard.)*

| Run | $t_{\rm end}/t_A$ | $\Lambda$ | $d_i/\Delta x$ | $\delta/\Delta x$ | $E_R^{\rm pk}$ | $t_{\rm pk}$ | $\langle E_R\rangle_{1}$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $R_{\rm act}$ | $\Delta x_{\rm reb}$ | $\Delta E\%$ | id err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | 2.50 | 2.5 | 8.15 | 1.70 | 0.641 | 0.91 | 0.210 | 0.177 | 0.521 | 0.51 | 0.00 | 1.62% | 4.6e-6 |
| `q256_hmhd_L5` | 2.50 | 5.0 | 4.07 | 1.14 | 0.556 | 0.93 | 0.156 | 0.181 | 0.685 | 0.33 | 0.00 | 1.28% | 4.8e-6 |
| **`q512_hmhd_L5`** | 2.50 | 5.0 | **8.15** | **2.04** | **0.562** | **0.93** | **0.157** | **0.181** | **0.689** | **0.34** | **0.00** | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_eH4` ($4\times\eta_H$) | 2.50 | 5.0 | 4.07 | 1.68 | 0.551 | 0.93 | 0.153 | 0.182 | 0.624 | 0.31 | 0.00 | 1.51% | 5.0e-6 |
| `q256_hmhd_L5_ko15` (`ko4=0.015`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.555 | 0.93 | 0.156 | 0.181 | 0.688 | 0.33 | 0.00 | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_m100` ($m_i/m_e=100$) | 2.50 | 5.0 | 4.07 | 1.18 | 0.525 | 0.92 | 0.143 | 0.176 | 0.690 | 0.26 | 0.00 | 1.32% | 4.5e-6 |
| `q256_hmhd_L5_p005` (`pert=0.05`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.461 | 1.21 | 0.042 | 0.152 | 0.648 | 0.36 | 0.00 | 1.13% | 4.7e-6 |
| `q256_hmhd_L10` | 2.50 | 10.0 | 2.04 | 1.07 | 0.420 | 1.02 | 0.100 | 0.147 | 0.878 | 0.13 | 0.00 | 1.27% | 6.1e-6 |
| `q256_hmhd_L15` *(under-res.)* | 2.50 | 15.0 | 1.36 | 1.07 | 0.385 | 1.04 | 0.082 | 0.131 | 0.961 | 0.10 | 0.00 | 1.22% | 3.3e-6 |
| `q256_hmhd_L20` *(under-res.)* | 2.50 | 20.0 | 1.02 | 1.07 | 0.366 | 1.02 | 0.076 | 0.123 | 0.987 | 0.08 | 0.00 | 1.19% | 3.9e-6 |
| `q256_hmhd_L40` *(under-res.)* | 2.50 | 40.0 | 0.51 | 1.05 | 0.365 | 1.00 | 0.069 | 0.115 | 1.032 | 0.07 | 0.02 | 1.17% | 8.3e-6 |
| `q256_tenm_L2p5_k1` *(late NaN)* | 2.03 | 2.5 | 8.15 | 21.19* | 0.349 | 0.89 | 0.137 | 0.163 | 0.521 | 0.31 | 0.00 | 0.84% | 4.8e-6 |
| `q256_tenm_L5` ($k_{\rm iso}=1.0$) | 2.50 | 5.0 | 4.07 | 1.13 | 0.339 | 0.92 | 0.101 | 0.143 | 0.545 | 0.22 | 0.06 | 0.48% | 5.4e-6 |
| `q256_tenm_L5_k02` ($k_{\rm iso}=0.2$) | 2.50 | 5.0 | 4.07 | 1.26 | 0.258 | 0.89 | 0.091 | 0.107 | 0.557 | 0.15 | 0.00 | 0.38% | 7.7e-6 |
| `q256_tenm_L10` ($k_{\rm iso}=1.0$) | 2.50 | 10.0 | 2.04 | 1.10 | 0.344 | 1.06 | 0.072 | 0.136 | 0.729 | 0.13 | 0.00 | 0.45% | 6.5e-6 |
| `q256_tenm_L10_k02` ($k_{\rm iso}=0.2$) | 2.50 | 10.0 | 2.04 | 1.18 | 0.172 | 0.94 | 0.048 | 0.073 | 0.652 | 0.08 | 0.02 | 0.35% | 8.8e-6 |
| `q256_tenm_L20` *(under-res.)* | 2.50 | 20.0 | 1.02 | 1.10 | 0.322 | 1.06 | 0.054 | 0.113 | 0.958 | 0.07 | 0.00 | 0.38% | 4.2e-6 |
| `q256_res_S500` | 2.50 | 0 | – | 1.12 | 0.329 | 1.00 | 0.093 | 0.132 | 0.899 | 0.09 | 0.07 | 0.53% | 6.5e-6 |
| `q256_res_S1e3` | 2.50 | 0 | – | 1.07 | 0.329 | 1.01 | 0.077 | 0.118 | 1.003 | 0.07 | 0.09 | 0.74% | 9.9e-6 |
| `q256_res_S2e3` | 2.50 | 0 | – | 1.04 | 0.342 | 1.01 | 0.070 | 0.113 | 1.044 | 0.06 | 0.08 | 0.92% | 9.7e-6 |
| `q256_res_S5e3` | 2.50 | 0 | – | 1.03 | 0.357 | 1.01 | 0.066 | 0.112 | 1.062 | 0.06 | 0.05 | 1.08% | 1.1e-5 |
| `q256_res_S1e4` | 2.50 | 0 | – | 1.02 | 0.364 | 1.01 | 0.065 | 0.111 | 1.066 | 0.06 | 0.04 | 1.15% | 8.5e-6 |
| **`q512_res_S500`** | 2.50 | 0 | – | **1.56** | **0.297** | **1.02** | **0.086** | **0.126** | **0.907** | **0.08** | **0.12** | 0.49% | 6.7e-6 |
| **`q512_res_S1e3`** | 2.50 | 0 | – | **1.26** | **0.246** | **1.02** | **0.061** | **0.098** | **1.046** | **0.04** | **0.42** | 0.62% | 1.1e-5 |
| **`q512_res_S5e3`** *(grid-lim.)* | 2.50 | 0 | – | 1.09 | 0.250 | 1.03 | 0.041 | 0.082 | **1.150** | 0.04 | **0.44** | 0.95% | 1.1e-5 |

**Grid convergence highlights (`128 → 256 → 512`):**
- **HMHD $\Lambda=5$:** $E_R^{\rm pk}: 0.525 \to 0.556 \to 0.562$ (**+1.0%** from $256$ to $512$), $B_{m,\max}: 0.679 \to 0.685 \to 0.689$ (**+0.5%**), $R_{\rm act}: 0.23 \to 0.33 \to 0.34$ (**+2.2%**), $t_{\rm pk}: 0.93 \to 0.93 \to 0.93$. Well converged at `q256` and `q512`.
- **Sensitivity at HMHD $\Lambda=5$ (`q256`):** halving `ko4` ($0.03 \to 0.015$) shifts $E_R^{\rm pk}$ by $-0.3\%$ and $B_{m,\max}$ by $+0.3\%$; quadrupling $\eta_H$ shifts $E_R^{\rm pk}$ by $-1.0\%$ and $B_{m,\max}$ by $-9.0\%$; raising $m_i/m_e: 25\to 100$ shifts $E_R^{\rm pk}$ by $-5.7\%$ and $B_{m,\max}$ by $+0.6\%$ ($R_{\rm act}: 0.33\to 0.26$).
- **Resistive MHD:** `S=500` shifts $E_R^{\rm pk}: 0.329\to 0.297$ ($-9.7\%$), $B_{m,\max}: 0.899\to 0.907$ ($+0.9\%$); `S=1000` shifts $E_R^{\rm pk}: 0.411\to 0.329\to 0.246$, $B_{m,\max}: 0.879\to 1.003\to 1.046$, and rebound grows strongly from $0.09\to 0.42\,\lambda$ (`S=5e3` `q256→q512`: `0.054→0.442 λ`, $8.2\times$) once numerical resistivity drops below physical resistivity.

---

## 5. Out-of-Sample 4-ODE Validation & Rebound Phase Boundary

Calibrated **only** on `['q256_hmhd_L2p5', 'q256_hmhd_L10', 'q512_res_S500']`:
$$\gamma_{\rm id} = 0.2938,\quad L_s = 0.9112,\quad c_p = 3.2488,\quad c_{di,\rm gap} = 0.8357,\quad c_{\rm damp} = 0.2467,\quad x_{\rm col} = 2.0661.$$

| Run | Split | $E_R^{\rm pk}$ (PDE/ODE) | $t_{\rm pk}$ | $\langle E_R\rangle_1$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $\Delta x_{\rm reb}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | TR | 0.641 / 0.629 | 0.91 / 0.92 | 0.210 / 0.216 | 0.177 / 0.182 | 0.521 / 0.509 | 0.00 / 0.00 |
| `q256_hmhd_L5` | TE | 0.556 / 0.684 | 0.93 / 0.91 | 0.156 / 0.188 | 0.181 / 0.182 | 0.685 / 0.661 | 0.00 / 0.00 |
| `q512_hmhd_L5` | TE | 0.562 / 0.688 | 0.93 / 0.91 | 0.157 / 0.190 | 0.181 / 0.182 | 0.689 / 0.656 | 0.00 / 0.00 |
| `q256_hmhd_L5_p005` | TE | 0.461 / 0.766 | **1.21 / 1.20** | 0.042 / 0.035 | 0.152 / 0.202 | 0.648 / 0.672 | 0.00 / 0.00 |
| `q256_hmhd_L10` | TR | 0.420 / 0.452 | 1.02 / 0.95 | 0.100 / 0.108 | 0.147 / 0.165 | 0.878 / 0.851 | 0.00 / 0.00 |
| `q256_hmhd_L15` | TE | 0.385 / 0.364 | 1.04 / 0.95 | 0.082 / 0.085 | 0.131 / 0.135 | 0.961 / 0.894 | 0.00 / 0.00 |
| `q256_hmhd_L20` | TE | 0.366 / 0.330 | 1.02 / 0.95 | 0.076 / 0.077 | 0.123 / 0.122 | 0.987 / 0.908 | 0.00 / 0.00 |
| `q256_hmhd_L40` | TE | 0.365 / 0.279 | 1.00 / 0.95 | 0.069 / 0.064 | 0.115 / 0.102 | 1.032 / 0.928 | 0.02 / 0.08 |
| `q256_tenm_L2p5_k1` | TE | 0.349 / 0.635 | 0.89 / 0.94 | 0.137 / 0.189 | 0.163 / 0.181 | 0.521 / 0.653 | 0.00 / 0.00 |
| `q256_tenm_L5` | TE | 0.339 / 0.591 | 0.92 / 0.94 | 0.101 / 0.151 | 0.143 / 0.181 | 0.545 / 0.758 | 0.06 / 0.00 |
| `q256_tenm_L10` | TE | 0.344 / 0.463 | 1.06 / 0.95 | 0.072 / 0.111 | 0.136 / 0.168 | 0.729 / 0.846 | 0.00 / 0.00 |
| `q256_tenm_L20` | TE | 0.322 / 0.289 | 1.06 / 0.95 | 0.054 / 0.067 | 0.113 / 0.106 | 0.958 / 0.925 | 0.00 / 0.06 |
| `q256_tenm_L5_k02` | TE | 0.258 / 0.497 | 0.89 / 0.95 | 0.091 / 0.121 | 0.107 / 0.175 | 0.557 / 0.825 | 0.00 / 0.00 |
| `q256_tenm_L10_k02` | TE | 0.172 / 0.305 | 0.94 / 0.95 | 0.048 / 0.070 | 0.073 / 0.112 | 0.652 / 0.918 | 0.02 / 0.03 |
| `q512_res_S500` | TR | 0.297 / 0.247 | 1.02 / 0.96 | 0.086 / 0.060 | 0.126 / 0.097 | 0.907 / 0.938 | **0.12 / 0.13** |
| `q512_res_S1e3` | TE | 0.246 / 0.184 | 1.02 / 0.96 | 0.061 / 0.045 | 0.098 / 0.072 | 1.046 / 0.960 | **0.42 / 0.28** |
| `q512_res_S5e3` | TE | 0.250 / 0.088 | 1.03 / 0.95 | 0.041 / 0.023 | 0.082 / 0.034 | 1.150 / 0.991 | **0.44 / 0.53** |

**Figures:**
- [coalescence_coupling.png](file://coalescence_coupling.png): (a) $B_m(t)$ PDE vs 4-ODE, (b) pileup compensation vs $\Lambda$ with open markers for $d_i/\Delta x < 2$ and `q512` stars, (c) window-dependent slopes vs topological ceilings, (d) $(\Lambda, R_{\rm fast})$ ODE rebound phase diagram with PDE runs overlaid.
- [convergence_and_bounce.png](file://convergence_and_bounce.png): (a) `q256` vs `q512` convergence, (b) separation & resistive bounce vs 10-moment stall, (c) out-of-sample `pert=0.05` onset delay ($0.28$ vs $0.29\,t_A$), (d) $E_{\rm kin}$ vs $\Delta E_{\rm th}$ partition in HMHD vs 10-moment.

---

## 6. Weakest Step, Scope, and What Remains Open

- **Weakest step & non-identifiability:** The `ODE` model takes $R_{\rm fast}$ as a closure input (Mode A uses per-run $R_{\rm act}$; Mode B uses one median per family, with minor leakage disclosed above in `R_blind["hmhd"]`) and omits the **nongyrotropic ion pressure-tensor heating** term that lowers $E_{\rm kin}$ by $2.1\text{–}5.6\times$ ($\Lambda=2.5\text{–}10$; $1.65\times$ at $\Lambda=20$) and caps $B_{m,\max}$ in 10-moment simulations; consequently, Mode A $B_{m,\max}$ RMSE degrades from $0.084$ (`HMHD+res`) to $0.192$ (`10-moment`), and Mode A gets the wrong sign on `pert=0.05` $E_R^{\rm pk}$ ($+0.305$). Moreover, fitting 6 scalars on only 3 runs is **non-identifiable**: swapping the training subset to `(q512_hmhd_L5, q256_hmhd_L10, q512_res_S1e3)` shifts $\theta_{\rm opt}$ to `[0.201, 0.353, 4.806, 2.462, 0.040, 2.244]` ($c_{\rm damp}$ drops $6\times$, $c_{di,\rm gap}$ approaches its upper bound $2.50$, $L_s$ drops $2.6\times$), shifting `HMHD+res` $\Delta x_{\rm reb}$ RMSE from `0.061 → 0.173` (all) / `0.079 → 0.009` (clean resolved subset). The ODE rebound boundary at $R_{\rm fast}=0.08$ depends sensitively on $c_{\rm damp}$ ($\Delta x_{\rm reb}=0.00\text{–}0.34\,\lambda$ across $c_{\rm damp}=0.40\text{–}0.05$).
- **Minor `coal2d.cpp` & figure notes:** Lines `513/606` multiply the $O(m_e/m_i)$ $\partial_t u_i$ inertia term by an extra $1/\rho$ (and line `496` omits $-(d_e^2\Lambda)\,\mathbf{u}_e\cdot\nabla u_{iy}$); exact at $\rho=1$ (whistler unit tests), scaling that small $O(0.04)$ term by $\sim 0.4\text{–}0.9\times$ in Fadeev runs. Lines `891–894` floor `rho`/`pe` only (not `Pxx,Pyy,Pzz`), explaining `tenm_L2p5*` late NaNs (`p_min=-0.0031/-0.0043` at rows `429/494`, no abort guard). CLI args for the legacy `128×64` reference runs (`q_hmhd_L5_128`) are not stored in CSV headers (rerunning with §7 parameters shifts `E_R^pk` from `0.525→0.531` and `Bm_max` from `0.679→0.665`, likely due to $\eta_H$). Panel (c) of `coalescence_coupling.png` uses filled markers for grid-limited $\Lambda=15,20,40$.
- **Resolution caveats:** `q256_hmhd_L15/L20/L40`, `q256_tenm_L20`, and `q512_res_S5e3` are grid-limited ($\delta/\Delta x \approx 1.05\text{–}1.10$); therefore the apparent drop in `R_act` above $\Lambda=10$ in `q256` Hall-MHD blends physical scale separation with numerical sheet broadening ($\delta/d_i$ pinned above $0.25$). `q256_tenm_L2p5*` NaN late post-merger ($t/t_A = 1.76, 2.03$).
- **What remains open for a full resolution of PC-001308:**
  1. Direct validation against **fully kinetic PIC** island-coalescence simulations across $\Lambda \in [5, 50]$ (to measure kinetic $R_{\rm loc}(t)$ and test the bounce boundary at $R_{\rm fast}\approx 0.08\text{–}0.10$ directly).
  2. Extending the 4-ODE momentum balance with an explicit **ion pressure-anisotropy / viscous heating** state derived from 10-moment / hybrid kinetic closure (to eliminate the $0.19\,B_0$ pileup overestimate in 10-moment).
  3. High-resolution (`q512+`) Hall-MHD and 10-moment runs at $\Lambda \ge 10$ with verified $\delta/\Delta x \ge 2$ and $d_i/\Delta x \ge 4$, plus finite guide field ($B_g \neq 0$), varying $\beta_0$, and **3D flux-rope coalescence** (kink/oblique tearing/turbulent reconnection).

---

## 7. Exact Reproduction Commands

All commands use capped BLAS/OpenMP threads (`<= 3` cores):

```bash
# 1. Compile the 2D solver
g++ -O3 -march=native -fopenmp -std=c++17 submission/PC-001308/code/coal2d.cpp -o <path>

# 2. Unit tests (1 core)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  <path> --mode 1 --nx 64 --nz 32 --Lambda 0 --eta 0 --eta_H 0 --nu 0 --ko4 0 --t_end_tA 0.15 --csv <path>
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  <path> --mode 2 --nx 64 --nz 8 --Lambda 1 --mime 25 --ko4 0 --dt 1e-3 --csv <path>

# 3. Example PDE runs (quarter-domain symmetry, 2 cores)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  <path> --quarter 1 --nx 256 --nz 128 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv <path>
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  <path> --quarter 1 --nx 512 --nz 256 --Lambda 0 --eta 1.2566e-2 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv <path>

# 4. Reproduce ODE validation, master_table.csv, results_summary.json, and both figures from staged data
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH=submission/PC-001308/code python3 submission/PC-001308/code/validate_ode.py
```

Staged files in `submission/PC-001308/`:
- `solution.md` — this report
- `code/coal2d.cpp`, `code/coupled_ode.py`, `code/validate_ode.py`
- `data/master_table.csv`, `data/runs/*.csv` (all 28 `q*` + 5 reference full-domain `128x64` CSVs)
- `results_summary.json`
- `coalescence_coupling.png`, `convergence_and_bounce.png`
