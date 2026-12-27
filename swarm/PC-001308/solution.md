# PC-001308: Coupling Local Collisionless Reconnection to Global Flux-Rope Coalescence

**Recommended verdict:** `partial` (reduced two-stage coupled 4-ODE model tested out-of-sample against 2D compressible resistive MHD, Hall-MHD with electron inertia, and 10-moment ion pressure-tensor PDE simulations of the Fadeev coalescence problem; improves over a simple interpolation/copy baseline on onset timing, early-window mean rate, peak pileup, and resistive rebound, while the simple baseline outperforms the 4-ODE on peak rate and $1.5\,t_A$ mean rate; **no full kinetic PIC simulations** are included, and 3D flux-rope dynamics / finite guide field / high-$\Lambda$ resolved fluid runs remain open).

## 1. Executive Summary

We address the open question of how local reconnection rate $R_{\rm loc}(t)$, island convergence $x_{X,\rm sep}(t)$, magnetic flux pileup $B_m(t)$, current-sheet thinning $\delta(t)$, and pre-merger rebound couple to predict the macroscopic reconnection rate $E_R(t) = (\mathrm{d}\phi/\mathrm{d}t)/B'^2$ during 2D Fadeev island coalescence ($\varepsilon = 0.4$, $n_b = 0.2\,n_0$, $\beta_0 = 1$, $B_g = 0$, $L_x \times L_z = 4\pi\lambda \times 2\pi\lambda$, $t_A = L_x/V_A = 4\pi\lambda/V_A$, perturbation amplitude $0.1\,B_0$ unless noted).

Four concrete, reproducible results are established:

1. **Exact algebraic local-to-global decomposition (and CSV consistency check).** In `coal2d.cpp`, $E_R \equiv E_{\rm rec}/B'^2$ and $R_{\rm loc} \equiv E_{\rm rec}\sqrt{n_X}/B_{m,\rm up}^2$, so the exact algebraic identity
   $$E_R(t) \equiv R_{\rm loc}(t)\,\left(\frac{B_{m,\rm up}(t)}{B'}\right)^2 \frac{1}{\sqrt{n_X(t)}}$$
   holds identically (verified across all 31 quarter-domain CSVs to $\le 1.16\times 10^{-5}$ relative rounding error from 6-digit output precision). Physically, reducing $R_{\rm loc}$ (increasing $\Lambda = \lambda/d_i$ in Hall-MHD, reducing $k_{\rm iso}$ in 10-moment, or increasing $S_\lambda$ in resistive MHD) drives stronger pileup $B_{m,\max}$—from $0.521\,B_0$ ($\Lambda=2.5$) to $0.689\,B_0$ (`q512`, $\Lambda=5$), $0.826\,B_0$ (`q512`, $\Lambda=10$), $0.987\,B_0$ (`q256`, $\Lambda=20$, grid-limited), $1.043\,B_0$ (`q1024`, resistive $S_\lambda=10^3$), and $1.150\,B_0$ (`q512`, resistive $S_\lambda=5\times 10^3$, grid-limited)—partially buffering $E_R^{\rm pk}$ against drops in $R_{\rm loc}$.

2. **Two-stage coupled 4-ODE model: closure modes, resolution audit, and baseline comparison.** PDE trajectories reveal a two-stage geometry: during ideal approach ($x > x_{\rm col} \approx 2.02\,\lambda$), all closures follow the same separation curve while $\delta \approx \delta_0 = 1.186\,\lambda$ and $B_m \approx B_{\rm eq} = 0.470\,B_0$; only after collision ($x < x_{\rm col}$) does the sheet collapse, $n_X$ drop from $2.53$ to $\sim 1.14\,n_0$, and remaining unreconnected flux compress into $w(x,d_i) = \sqrt{x^2 + (c_{di}d_i)^2 + w_{\rm floor}^2}$. We calibrate 6 scalars on **3 PDE runs** (`q256_hmhd_L2p5`, `q512_hmhd_L10`, `q512_res_S500`) and explicitly distinguish three input modes:
   - **Mode A (measured $R_{\rm act}$ for all runs, including resistive):** `coupled_ode.py` supplies each run's measured active-window local rate $R_{\rm act}$ uniformly to Hall-MHD, 10-moment, and resistive MHD runs (fixing the earlier resistive Sweet–Parker override).
   - **Mode A-SP (hybrid closure):** measured $R_{\rm act}$ for Hall/10-moment runs, and the analytic Sweet–Parker formula $R_{\rm loc} = 1.25/\sqrt{\max(10, S_\lambda\max(v_{Am},0.25))}$ for resistive runs.
   - **Mode B (blind closure, zero HMHD test leakage):** single training-only Hall constant $R_{\rm blind}^{\rm hmhd} = 0.326$ (median of the two Hall training runs `q256_hmhd_L2p5` and `q512_hmhd_L10`, eliminating prior leakage from `q256_hmhd_L5`) and Sweet–Parker for resistive runs.

   On the 3-run highest-resolution held-out set `[q512_hmhd_L5, q256_hmhd_L5_p005, q1024_res_S1e3]` (with `q1024_res_S1e3` replacing marginal `q512_res_S1e3`, see §4), **Mode A** outperforms a simple reference baseline (linear interpolation in $\ln\Lambda$ of the two Hall training runs, copying `q512_res_S500` for resistive) on **four** quantities, while the simple baseline outperforms the 4-ODE on **peak rate $E_R^{\rm pk}$ and $1.5\,t_A$ mean rate $\langle E_R\rangle_{1.5 t_A}$**:
   - $t_{\rm pk}$: **0.037** vs baseline $0.144\,t_A$ (Mode A-SP $0.045$, Mode B $0.044$; predicts `pert=0.05` onset delay $0.29$ vs $0.29\,t_A$),
   - $\langle E_R\rangle_{1.0 t_A}$: **0.020** vs baseline $0.068$ (Mode A-SP $0.020$, Mode B $0.019$),
   - $B_{m,\max}$: **0.065** vs baseline $0.081\,B_0$ (Mode A-SP $0.066$, Mode B $0.068$),
   - pre-merger rebound $\Delta x_{\rm reb}$: **0.051** vs baseline $0.211\,\lambda$ (Mode A-SP $0.128$, Mode B $0.128$; distinguishes zero bounce in Hall runs from `+0.48` $\lambda$ in `q1024_res_S1e3`, Mode A `0.40` $\lambda$, Mode A-SP `0.26` $\lambda$),
   - $\langle E_R\rangle_{1.5 t_A}$: $0.036$ vs baseline **0.022** (Mode A-SP $0.031$, Mode B $0.029$) — **baseline is better**,
   - $E_R^{\rm pk}$: $0.200$ vs baseline **0.057** (Mode A-SP $0.183$, Mode B $0.171$) — **baseline is better**, and the 4-ODE predicts the **wrong sign** on the `pert=0.05` $E_R^{\rm pk}$ shift (PDE $0.562 \to 0.461$ vs Mode A $0.695 \to 0.773$, error $+0.312$).

   On the Hall-only resolved held-out subset `[q512_hmhd_L5, q256_hmhd_L5_p005]` (where neither run rebounds, so **pre-merger rebound is untested**), Mode A beats the simple baseline on $t_{\rm pk}$ ($0.003$ vs $0.176\,t_A$) and $\langle E_R\rangle_{1.0 t_A}$ ($0.018$ vs $0.081$), whereas the baseline is slightly better on $B_{m,\max}$ ($0.021$ vs $0.028\,B_0$) and substantially better on $\langle E_R\rangle_{1.5 t_A}$ ($0.015$ vs $0.032$) and $E_R^{\rm pk}$ ($0.052$ vs $0.240$). Thus we explicitly limit the predictive claim of the 4-ODE to onset timing, early-window mean rate, and—when tested on the resistive `q1024_res_S1e3` run—pileup and rebound amplitude, and do **not** claim predictive skill over simple interpolation for peak rate $E_R^{\rm pk}$ or $\langle E_R\rangle_{1.5 t_A}$.

3. **Why isotropic ODEs over-predict 10-moment pileup (physical mechanism).** Applying the same `HMHD+res`-calibrated Mode A 4-ODE blind to all 6 unseen 10-moment runs gives larger error ($B_{m,\max}$ RMSE $0.184\,B_0$, $E_R^{\rm pk}$ RMSE $0.194$; $t_{\rm pk}$ RMSE $0.073\,t_A$, $\Delta x_{\rm reb}$ RMSE $0.063\,\lambda$). Energy-partition diagnostics at $t/t_A = 0.95$ explain why: ion nongyrotropic pressure heating channels magnetic energy into thermal energy (`dE_th_095` $= 1.55\text{–}1.63$ in 10-moment vs $1.27\text{–}1.45$ in HMHD at `pert=0.10`; `pert=0.05`: $0.338$; resistive `q512/q1024`: $1.56\text{–}1.79$) and suppresses bulk kinetic drive $E_{\rm kin}$ by **$2.1\text{–}5.6\times$** over $\Lambda=2.5\text{–}10$ (`q512_hmhd_L10` $0.650$ vs `q256_tenm_L10` $0.286$ and `k02` $0.156$; `q512_hmhd_L5` $0.843$ vs `q256_tenm_L5` $0.264$ and `k02` $0.149$; $1.65\times$ at $\Lambda=20$: $0.504$ vs $0.305$), keeping islands farther apart at $\Lambda=5$ ($x_{X,\rm sep}=2.66\text{–}2.96\,\lambda$ vs $2.05\,\lambda$) and preventing strong flux pileup ($B_{m,\max}=0.545\text{–}0.652$ vs $0.689\text{–}0.826$). Lowering $k_{\rm iso}$ from $1.0$ to $0.2$ suppresses $E_R^{\rm pk}$ by $1.31\times$ ($\Lambda=5$) and $2.00\times$ ($\Lambda=10$), producing a near-stall plateau ($x_{X,\rm sep}=2.51 \to 2.53\,\lambda$ across $t/t_A=1.25\text{–}1.45$, $\phi_{\rm end}=0.516 = 0.788\,\phi_0$).

4. **Window-dependent apparent scaling exponents and rebound boundary.** For the *same* Hall-MHD dataset ($\Lambda \in [2.5,20]$, `q256`, upper values under-resolved), the log-log slope $\mathrm{d}\ln\langle E_R\rangle_{T_{\rm win}}/\mathrm{d}\ln\Lambda$ varies continuously from **$-0.823$** ($0.8\,t_A$) $\to$ **$-0.514$** ($1.0\,t_A$) $\to$ **$-0.326$** ($1.25\,t_A$) $\to$ **$-0.192$** ($1.5\,t_A$) $\to$ **$-0.061$** ($2.0\,t_A$) $\to$ **$-0.003$** ($2.5\,t_A$). The same continuous drift holds on the best-resolved Hall subset (`q256_hmhd_L2p5`, `q512_hmhd_L5`, `q512_hmhd_L10`, $\Lambda\in[2.5,10]$): **$-0.846 \to -0.506 \to -0.308 \to -0.125 \to -0.025 \to +0.003$**, and in 10-moment ($\Lambda\in[5,20]$: $-0.882 \to -0.450 \to -0.225 \to -0.169 \to -0.077 \to -0.054$), because shifting onset $t_{\rm pk}$ ($0.91\text{–}1.06\,t_A$) competes against the topological ceiling $\phi_0/(T_{\rm win} t_A B'^2)$ ($0.342, 0.274, 0.219, 0.182, 0.137, 0.109$). In the Mode A ODE $(\Lambda, R_{\rm fast})$ phase diagram (at calibrated $c_{\rm damp}=0.231$), genuine pre-merger rebound ($\Delta x_{\rm reb} > 0.08\,\lambda$) occurs for $R_{\rm fast} \le 0.06$ (consistent with `q512_res_S500`, `q1024_res_S1e3`, `q512_res_S5e3` at $R_{\rm act}=0.036\text{–}0.075$), while the PIC-like rate $R_{\rm fast}=0.08$ lies right on the damping-sensitive boundary ($\Delta x_{\rm reb} = 0.000, 0.061, 0.189, 0.443\,\lambda$ for $c_{\rm damp} = 0.400, 0.231, 0.150, 0.050$ at $\Lambda=20$).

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
- **Discretization:** 4th-order central finite differences, classical RK4 time integration, 4th-order Kreiss-Oliger damping (`ko4 = 0.03`, scaled by `ko4/(32*dt)`) applied to $(\rho, \mathbf{m}, p, \mathbf{P}_i)$ only (not $A_y, B_y$), resistivity $\eta = 1/S_\lambda$ (so $S_\lambda = \lambda V_A/\eta$; $S_\lambda=500 \Rightarrow \eta=2\times 10^{-3}$, $S_\lambda=1000 \Rightarrow \eta=10^{-3}$), viscosity $\nu = 10^{-3}$, hyper-resistivity $\eta_H = 2\times 10^{-3}/\Lambda^3$ (scaled in $d_i^3$ units), variable-$\rho$ conjugate-gradient Helmholtz solver for canonical-momentum electron inertia ($m_i/m_e = 25$ baseline, tested at $100$), and exact quarter-domain reflection symmetry (`--quarter 1` on $[0,2\pi]\times[0,\pi]$).
- **10-moment closure caveat:** `--ten_moment 1` evolves the 6-component **ion** pressure tensor $\mathbf{P}_i$ with scalar adiabatic electron pressure $p_e$ (not a full 10-moment electron tensor) and local isotropization relaxation rate $\nu_{\rm iso} = k_{\rm iso}\Lambda v_{Ti}$ (equivalent to Hammett–Perkins local wavenumber $k_i = k_{\rm iso}/d_i$, tested at $k_{\rm iso}=1.0$ and $0.2$).
- **Topological flux diagnostic:** $\phi_{\rm rec}(t) = \phi_0 - [\max_{x \in [0,2\pi]} A_y(x,0,t) - A_y(2\pi,0,t)]$ (parabolic sub-grid X-point interpolation), eliminating secondary-island spikes seen in earlier local O-point trackers. `E_R` peaks are reported using a 5-point boxcar average; `R_act` is the median of `R_loc` over the active window ($E_R > 0.6\,E_R^{\rm pk}$, $B_{m,\rm up}>0.1$).

### 3.2 Code Unit Tests

| Test | Setup | Key result | Pass |
|---|---|---|---|
| Fadeev eq. hold (`mode=1`) | $64\times 32$, zero diss., $t=1.885$ | `dE/E0 = 6.548e-08`, `ER_pk = 0.0003` | Yes |
| Whistler dispersion (`mode=2`, $k=1,\Lambda=1,m_i/m_e=0$) | $64\times 8$, $\Delta t=10^{-3}$, $t=2.0$ | `t_num=1.172214` vs `t_ex=1.172300`, **rel err `7.33e-05`**, `dE/E0=8.29e-13`, `divB=1.49e-14` | Yes |
| Whistler + inertia (`mode=2`, $m_i/m_e=25$) | same | `t_num=1.229479` vs `t_ex=1.229600`, **rel err `9.87e-05`**, `dE/E0=1.31e-08` | Yes |
| Whistler + inertia (`mode=2`, $m_i/m_e=4$) | same | `t_num=1.520450` vs `t_ex=1.520700`, **rel err `1.64e-04`**, `dE/E0=8.98e-08` | Yes |
| Full vs quarter symmetry (`hmhd_L5_128` vs `q_hmhd_L5_128`) | $128\times 64$ vs $64\times 32$, 607 frames | `max_rel(Bm, E_mag, E_kin) = 0.000e+00`, `phi` `1.07%` (tracker upgrade) | Yes |
| Full vs quarter symmetry (`tenm_L5_128` vs `q_tenm_L5_128`) | same, 608 frames | `max_rel(Bm, E_mag, E_kin) = 0.000e+00`, `phi` `0.71%` (tracker upgrade) | Yes |
| Algebraic decomposition $E_R \equiv R_{\rm loc}(B_{m,\rm up}/B')^2/\sqrt{n_X}$ (CSV consistency) | All 31 `q*` runs, active window | max rel err **`3.3e-06` to `1.16e-05`** (6-digit CSV rounding) | Yes |

### 3.3 Two-Stage Coupled 4-ODE Model (`code/coupled_ode.py`)

State $\mathbf{y} = [x, v, \phi, \delta]$ where $x = x_{X,\rm sep}/2$, $v = -\mathrm{d}x/\mathrm{d}t$, $\phi = \Delta\psi_{\rm rec}$, $\delta$ = sheet half-thickness, initialized from exact perturbed Fadeev values $[x_0(\mathrm{pert}),\,\gamma_{\rm id}(\pi - x_0),\,0,\,1.186]$:
$$w(x,d_i) = \sqrt{x^2 + (c_{di}d_i)^2 + w_{\rm floor}^2}, \qquad B_m = B_{\rm eq}\left(1 - \frac{\phi}{\phi_0}\right)\left[1 + \frac{c_p\,\mathrm{softplus}(x_{\rm col}-x;\,0.15)}{w(x,d_i)}\right],$$
$$f_{\rm col}(x) = \left[1 + \exp\frac{x-x_{\rm col}}{0.14}\right]^{-1}, \qquad n_m = 2.53(1-f_{\rm col}) + 1.14\,f_{\rm col}, \qquad v_{Am} = \frac{B_m}{\sqrt{n_m}},$$
$$\frac{\mathrm{d}\phi}{\mathrm{d}t} = R_{\rm eff}\,B_m v_{Am}, \qquad \frac{\mathrm{d}x}{\mathrm{d}t} = -v, \qquad \frac{\mathrm{d}v}{\mathrm{d}t} = F_{\rm att}(x,\phi) - \tfrac{1}{2}L_s\max(0, B_m^2 - B_{\rm eq}^2) - c_{\rm damp}v,$$
$$\frac{\mathrm{d}\delta}{\mathrm{d}t} = -4 f_{\rm col}(\delta - \delta_{\rm tgt}), \qquad F_{\rm att} = \gamma_{\rm id}^2(\pi-x)[1+0.28(\pi-x)]\tanh(x/0.5)\left(1-\frac{\phi}{\phi_0}\right)^{1/2}.$$
Fixed constants: $B_{\rm eq}=0.470$, $w_{\rm floor}=0.22$, $R_{\rm floor}=0.005$, $k_{\rm nl}=0.28$, $M_{\rm eff}=1.0$, $c_{\rm sp}=1.25$. Target thickness is $\delta_{\rm tgt} = \max(0.04, 0.25\,d_i)$ for $\Lambda > 0$ (with switching scale $\max(0.28, 1.5\,d_i)$) and $\delta_{\rm tgt} = 1/\sqrt{\max(1, S_\lambda\max(v_{Am},0.25))}$ for $\Lambda \le 0$ (switching scale $0.22$).

**Local-rate closure modes (`coupled_ode.py`):**
- **Mode A (measured $R_{\rm act}$ for all runs, including resistive):** Passing a numeric `R_fast` sets $R_{\rm loc} = R_{\rm fast}$ for **both** $\Lambda > 0$ and $\Lambda \le 0$. Direct verification at $\Lambda = 0$, $S_\lambda = 1000$ (at calibrated Mode A parameters): `R_fast=0.01` gives $E_R^{\rm pk}=0.045$, $\Delta x_{\rm reb}=0.687\,\lambda$; `R_fast=0.044` gives $E_R^{\rm pk}=0.182$, $\Delta x_{\rm reb}=0.345\,\lambda$; `R_fast=0.50` gives $E_R^{\rm pk}=0.793$, $\Delta x_{\rm reb}=0.000\,\lambda$.
- **Mode A-SP (hybrid closure):** Measured $R_{\rm act}$ is supplied for Hall/10-moment ($\Lambda > 0$), while `R_fast=None` is passed for resistive runs ($\Lambda \le 0$), activating the analytic Sweet–Parker formula $R_{\rm loc} = 1.25/\sqrt{\max(10, S_\lambda\max(v_{Am},0.25))}$ ($E_R^{\rm pk}=0.177$, $\Delta x_{\rm reb}=0.344\,\lambda$ at $S_\lambda=1000$).
- **Mode B (blind closure):** Uses `theta_modeA_SP`, Sweet–Parker (`R_fast=None`) for resistive runs, and a single constant $R_{\rm blind}$ per collisionless family—computed strictly from training runs for Hall-MHD (`R_blind["hmhd"] = 0.326`, the median of `q256_hmhd_L2p5` and `q512_hmhd_L10`, with zero test-set leakage; for 10-moment, which is absent from the 3-run training set, `R_blind["tenm_k1"] = 0.215` and `R_blind["tenm_k02"] = 0.153` use one $\Lambda=5$ reference run per $k_{\rm iso}$).

---

## 4. Complete Simulation Inventory, Resolution Audit, and Sensitivity

*(Resolution audit: `q256` runs have $\Delta x = 4\pi/256 = 0.0491$, `q512` has $0.0245$, `q1024` has $0.0123$. Runs with $\delta/\Delta x \lesssim 1.10$ or $d_i/\Delta x < 2$ are **grid-limited**—specifically **`q256_hmhd_L10`** ($\delta/\Delta x = 1.07$, flagged and checked below against `q512_hmhd_L10`), `q256_hmhd_L15/L20/L40`, `q256_tenm_L10/L20`, `q256_res_*`, and `q512_res_S5e3` ($\delta/\Delta x = 1.09$). **`q512_res_S1e3`** ($\delta/\Delta x = 1.26$) is **marginal / not fully converged**—we withdraw calling it resolved and verify convergence directly with **`q1024_res_S1e3`** ($\delta/\Delta x = 2.18$). In `q256_tenm_L2p5_k1`, every active-window frame ($t/t_A=0.864\text{–}1.230$) has a persistently broad $\delta_{\rm cs}\in[0.693, 1.070]\,\lambda$ ($\sim 2.6\,d_i$; $1.060$ at $t_{\rm pk}=0.889$). Both `q256_tenm_L2p5*` runs NaN late post-merger at $t/t_A=1.76$ / $2.03$ because `coal2d.cpp:891–894` floors `rho` and `pe` only, not `Pxx,Pyy,Pzz`, allowing `p_min = -0.0031/-0.0043` with no abort guard.)*

| Run | $t_{\rm end}/t_A$ | $\Lambda$ | $d_i/\Delta x$ | $\delta/\Delta x$ | $E_R^{\rm pk}$ | $t_{\rm pk}$ | $\langle E_R\rangle_{1}$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $R_{\rm act}$ | $\Delta x_{\rm reb}$ | $\Delta E\%$ | id err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | 2.50 | 2.5 | 8.15 | 1.70 | 0.641 | 0.91 | 0.210 | 0.177 | 0.521 | 0.51 | 0.00 | 1.62% | 4.6e-6 |
| `q256_hmhd_L5` | 2.50 | 5.0 | 4.07 | 1.14 | 0.556 | 0.93 | 0.156 | 0.181 | 0.685 | 0.33 | 0.00 | 1.28% | 4.8e-6 |
| **`q512_hmhd_L5`** | 2.50 | 5.0 | **8.15** | **2.04** | **0.562** | **0.93** | **0.157** | **0.181** | **0.689** | **0.34** | **0.00** | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_eH4` ($4\times\eta_H$) | 2.50 | 5.0 | 4.07 | 1.68 | 0.551 | 0.93 | 0.153 | 0.182 | 0.624 | 0.31 | 0.00 | 1.51% | 5.0e-6 |
| `q256_hmhd_L5_ko15` (`ko4=0.015`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.555 | 0.93 | 0.156 | 0.181 | 0.688 | 0.33 | 0.00 | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_m100` ($m_i/m_e=100$) | 2.50 | 5.0 | 4.07 | 1.18 | 0.525 | 0.92 | 0.143 | 0.176 | 0.690 | 0.26 | 0.00 | 1.32% | 4.5e-6 |
| `q256_hmhd_L5_p005` (`pert=0.05`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.461 | 1.21 | 0.042 | 0.152 | 0.648 | 0.36 | 0.00 | 1.13% | 4.7e-6 |
| `q256_hmhd_L10` *(grid-broad.)* | 2.50 | 10.0 | 2.04 | 1.07 | 0.420 | 1.02 | 0.100 | 0.147 | 0.878 | 0.13 | 0.00 | 1.27% | 6.1e-6 |
| **`q512_hmhd_L10`** | 2.50 | 10.0 | **4.07** | **1.30** | **0.407** | **1.02** | **0.104** | **0.149** | **0.826** | **0.14** | **0.00** | 1.35% | 6.0e-6 |
| `q256_hmhd_L15` *(under-res.)* | 2.50 | 15.0 | 1.36 | 1.07 | 0.385 | 1.04 | 0.082 | 0.131 | 0.961 | 0.10 | 0.00 | 1.22% | 3.3e-6 |
| `q256_hmhd_L20` *(under-res.)* | 2.50 | 20.0 | 1.02 | 1.07 | 0.366 | 1.02 | 0.076 | 0.123 | 0.987 | 0.08 | 0.00 | 1.19% | 3.9e-6 |
| `q256_hmhd_L40` *(under-res.)* | 2.50 | 40.0 | 0.51 | 1.05 | 0.365 | 1.00 | 0.069 | 0.115 | 1.032 | 0.07 | 0.02 | 1.17% | 8.3e-6 |
| `q256_tenm_L2p5_k1` *(late NaN)* | 2.03 | 2.5 | 8.15 | 21.19* | 0.349 | 0.89 | 0.137 | 0.163 | 0.521 | 0.31 | 0.00 | 0.84% | 4.8e-6 |
| `q256_tenm_L5` ($k_{\rm iso}=1.0$) | 2.50 | 5.0 | 4.07 | 1.13 | 0.339 | 0.92 | 0.101 | 0.143 | 0.545 | 0.22 | 0.06 | 0.48% | 5.4e-6 |
| `q256_tenm_L5_k02` ($k_{\rm iso}=0.2$) | 2.50 | 5.0 | 4.07 | 1.26 | 0.258 | 0.89 | 0.091 | 0.107 | 0.557 | 0.15 | 0.00 | 0.38% | 7.7e-6 |
| `q256_tenm_L10` *(grid-broad.)* | 2.50 | 10.0 | 2.04 | 1.10 | 0.344 | 1.06 | 0.072 | 0.136 | 0.729 | 0.13 | 0.00 | 0.45% | 6.5e-6 |
| `q256_tenm_L10_k02` ($k_{\rm iso}=0.2$) | 2.50 | 10.0 | 2.04 | 1.18 | 0.172 | 0.94 | 0.048 | 0.073 | 0.652 | 0.08 | 0.02 | 0.35% | 8.8e-6 |
| `q256_tenm_L20` *(under-res.)* | 2.50 | 20.0 | 1.02 | 1.10 | 0.322 | 1.06 | 0.054 | 0.113 | 0.958 | 0.07 | 0.00 | 0.38% | 4.2e-6 |
| `q256_res_S500` *(grid-broad.)* | 2.50 | 0 | – | 1.12 | 0.329 | 1.00 | 0.093 | 0.132 | 0.899 | 0.09 | 0.07 | 0.53% | 6.5e-6 |
| `q256_res_S1e3` *(under-res.)* | 2.50 | 0 | – | 1.07 | 0.329 | 1.01 | 0.077 | 0.118 | 1.003 | 0.07 | 0.09 | 0.74% | 9.9e-6 |
| `q256_res_S2e3` *(under-res.)* | 2.50 | 0 | – | 1.04 | 0.342 | 1.01 | 0.070 | 0.113 | 1.044 | 0.06 | 0.08 | 0.92% | 9.7e-6 |
| `q256_res_S5e3` *(under-res.)* | 2.50 | 0 | – | 1.03 | 0.357 | 1.01 | 0.066 | 0.112 | 1.062 | 0.06 | 0.05 | 1.08% | 1.1e-5 |
| `q256_res_S1e4` *(under-res.)* | 2.50 | 0 | – | 1.02 | 0.364 | 1.01 | 0.065 | 0.111 | 1.066 | 0.06 | 0.04 | 1.15% | 8.5e-6 |
| **`q512_res_S500`** | 2.50 | 0 | – | **1.56** | **0.297** | **1.02** | **0.086** | **0.126** | **0.907** | **0.08** | **0.12** | 0.49% | 6.7e-6 |
| **`q768_res_S500`** | 2.50 | 0 | – | **2.25** | **0.297** | **1.02** | **0.086** | **0.126** | **0.913** | **0.07** | **0.12** | 0.48% | 6.8e-6 |
| `q512_res_S1e3` *(marginal)* | 2.50 | 0 | – | 1.26 | 0.246 | 1.02 | 0.061 | 0.098 | 1.046 | 0.04 | 0.42 | 0.62% | 1.1e-5 |
| **`q1024_res_S1e3`** | 2.50 | 0 | – | **2.18** | **0.231** | **1.03** | **0.059** | **0.095** | **1.043** | **0.04** | **0.48** | 0.60% | 1.2e-5 |
| `q512_res_S5e3` *(grid-lim.)* | 2.50 | 0 | – | 1.09 | 0.250 | 1.03 | 0.041 | 0.082 | **1.150** | 0.04 | **0.44** | 0.95% | 1.1e-5 |

**Direct grid-convergence sequences (all reproduced in `results_summary.json`):**
- **HMHD $\Lambda=5$ (`128 → 256 → 512`):** $d_i/\Delta x = 2.04 \to 4.07 \to 8.15$, $\delta/\Delta x = 1.05 \to 1.14 \to 2.04$; $E_R^{\rm pk}: 0.525 \to 0.556 \to 0.562$ (**$+1.0\%$** from $256 \to 512$), $B_{m,\max}: 0.679 \to 0.685 \to 0.689$ (**$+0.5\%$**), $R_{\rm act}: 0.233 \to 0.328 \to 0.335$ (**$+2.2\%$**), $t_{\rm pk}: 0.931 \to 0.926 \to 0.926$. Well converged at `q256` and `q512` (supporting `q256_hmhd_L5_p005` at the same $\Lambda=5$ grid, $\delta/\Delta x = 1.15$).
- **HMHD $\Lambda=10$ (`256 → 512`, newly checked):** $d_i/\Delta x = 2.04 \to 4.07$, $\delta/\Delta x = 1.07 \to 1.30$ ($\delta/d_i = 0.524 \to 0.319$, unpinned from the $1.07\,\Delta x$ grid floor); $E_R^{\rm pk}: 0.420 \to 0.407$ (**$-3.0\%$**), $t_{\rm pk}: 1.019 \to 1.018$ ($0.0\%$), $\langle E_R\rangle_{1.0}: 0.100 \to 0.104$ ($+4.7\%$), $\langle E_R\rangle_{1.5}: 0.147 \to 0.149$ ($+0.8\%$), $B_{m,\max}: 0.878 \to 0.826$ (**$-5.8\%$**), $R_{\rm act}: 0.130 \to 0.144$ (**$+10.8\%$**), $\Delta x_{\rm reb}: 0.00 \to 0.00$. Thus `q256_hmhd_L10` was grid-broadened in $\delta$, $R_{\rm act}$, and $B_{m,\max}$ and is replaced by `q512_hmhd_L10` in the calibration set (while flagging that `q512_hmhd_L10` still has $\delta/\Delta x = 1.30 < 2$, matching `q256_hmhd_L5`'s $d_i/\Delta x = 4.07$).
- **Resistive MHD $S_\lambda=1000$ (`128 → 256 → 512 → 1024`, newly extended to `q1024`):**
  - $\delta/\Delta x: 1.01 \to 1.07 \to 1.26 \to \mathbf{2.18}$ ($\delta_{\rm act} = 0.0268\,\lambda$, resolved above $2\,\Delta x$ on `q1024`).
  - $E_R^{\rm pk}: 0.4106 \to 0.3295 \to 0.2459 \to \mathbf{0.2306}$ ($-6.2\%$ on `512→1024`; grid increment drops **$5.5\times$** from $-0.0836$ to $-0.0153$).
  - $t_{\rm pk}: 0.988 \to 1.005 \to 1.021 \to \mathbf{1.025}$ ($+0.4\%$).
  - $\langle E_R\rangle_{1.0}: 0.1034 \to 0.0774 \to 0.0613 \to \mathbf{0.0588}$ ($-4.0\%$; increment drops **$6.4\times$**).
  - $\langle E_R\rangle_{1.5}: 0.1440 \to 0.1184 \to 0.0983 \to \mathbf{0.0953}$ ($-3.1\%$; increment drops **$6.7\times$**).
  - $B_{m,\max}: 0.8789 \to 1.0028 \to 1.0456 \to \mathbf{1.0430}$ ($-0.25\%$).
  - $R_{\rm act}: 0.1129 \to 0.0679 \to 0.0442 \to \mathbf{0.0386}$ ($-12.7\%$, approaching $1.25/\sqrt{1000\cdot 1.0} \approx 0.0395$).
  - $\Delta x_{\rm reb}: 0.000 \to 0.094 \to 0.419 \to \mathbf{0.484\,\lambda}$ ($+15.5\%$; increment drops **$5.0\times$** from $+0.325$ to $+0.065\,\lambda$).
  This confirms `q512_res_S1e3` was marginal rather than converged, while `q1024_res_S1e3` resolves the sheet ($\delta/\Delta x = 2.18$) with 5–6.7$\times$ smaller grid increments (retaining a modest residual drift of $6\%$ in $E_R^{\rm pk}$ and $15\%$ in rebound relative to `q512`).
- **Resistive MHD $S_\lambda=500$ (`256 → 512 → 768`, newly verified at `q768`):** $\delta/\Delta x: 1.12 \to 1.56 \to \mathbf{2.25}$, $E_R^{\rm pk}: 0.3293 \to 0.2974 \to \mathbf{0.2966}$ (**$-0.3\%$** on `512→768`), $t_{\rm pk}: 1.005 \to 1.017 \to \mathbf{1.018}$ ($+0.1\%$), $\langle E_R\rangle_{1.0}: 0.0935 \to 0.0862 \to \mathbf{0.0857}$ ($-0.6\%$), $\langle E_R\rangle_{1.5}: 0.1322 \to 0.1261 \to \mathbf{0.1259}$ ($-0.2\%$), $B_{m,\max}: 0.8988 \to 0.9070 \to \mathbf{0.9131}$ ($+0.7\%$), $R_{\rm act}: 0.0894 \to 0.0751 \to \mathbf{0.0719}$ ($-4.3\%$), $\Delta x_{\rm reb}: 0.0689 \to 0.1177 \to \mathbf{0.1194\,\lambda}$ (**$+1.4\%$**). This directly verifies that the resistive training run `q512_res_S500` is grid-converged to $<1.5\%$ on all global and rebound metrics.
- **Sensitivity at HMHD $\Lambda=5$ (`q256`):** halving `ko4` ($0.03 \to 0.015$) shifts $E_R^{\rm pk}$ by $-0.3\%$ and $B_{m,\max}$ by $+0.3\%$; quadrupling $\eta_H$ shifts $E_R^{\rm pk}$ by $-1.0\%$ and $B_{m,\max}$ by $-9.0\%$; raising $m_i/m_e: 25\to 100$ shifts $E_R^{\rm pk}$ by $-5.7\%$ and $B_{m,\max}$ by $+0.6\%$ ($R_{\rm act}: 0.33\to 0.26$).

---

## 5. Out-of-Sample 4-ODE Validation, Baseline Comparison, and Rebound Phase Boundary

Calibrated **only** on `['q256_hmhd_L2p5', 'q512_hmhd_L10', 'q512_res_S500']`:
- **Mode A** (measured $R_{\rm act}$ for all runs, including resistive):
  $$\gamma_{\rm id} = 0.2867,\quad L_s = 0.9993,\quad c_p = 3.1757,\quad c_{di,\rm gap} = 0.9716,\quad c_{\rm damp} = 0.2308,\quad x_{\rm col} = 2.0223.$$
- **Mode A-SP** (measured $R_{\rm act}$ for Hall/10m; Sweet–Parker for resistive; also used in leakage-free Mode B with $R_{\rm blind}^{\rm hmhd}=0.326$):
  $$\gamma_{\rm id} = 0.2911,\quad L_s = 0.8882,\quad c_p = 3.7029,\quad c_{di,\rm gap} = 0.5347,\quad c_{\rm damp} = 0.2512,\quad x_{\rm col} = 2.0853.$$

### 5.1 Out-of-Sample RMSE vs Simple Reference Baseline

The simple reference baseline interpolates the two Hall training runs (`q256_hmhd_L2p5`, `q512_hmhd_L10`) linearly in $\ln\Lambda$ for Hall test runs and copies `q512_res_S500` directly for resistive test runs. Boldface marks the lowest RMSE in each column on the primary test subsets.

| Test subset | Method | $t_{\rm pk}$ ($t_A$) | $\langle E_R\rangle_{1.0}$ | $B_{m,\max}$ ($B_0$) | $\Delta x_{\rm reb}$ ($\lambda$) | $\langle E_R\rangle_{1.5}$ | $E_R^{\rm pk}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| **`clean3_best`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`, `q1024_res_S1e3`) | **Mode A** (meas. $R_{\rm act}$ all) | **0.037** | 0.020 | **0.065** | **0.051** | 0.036 | 0.200 |
| | Mode A-SP (SP for res) | 0.045 | 0.020 | 0.066 | 0.128 | 0.031 | 0.183 |
| | Mode B (blind, no leakage) | 0.044 | **0.019** | 0.068 | 0.128 | 0.029 | 0.171 |
| | Simple Reference Baseline | 0.144 | 0.068 | 0.081 | 0.211 | **0.022** | **0.057** |
| **`hall_resolved_2`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`; **rebound untested**) | **Mode A** (meas. $R_{\rm act}$ all) | **0.003** | **0.018** | 0.028 | 0.000* | 0.032 | 0.240 |
| | Mode A-SP | 0.020 | 0.022 | 0.030 | 0.000* | 0.033 | 0.220 |
| | Mode B (blind) | 0.015 | 0.021 | 0.035 | 0.000* | 0.030 | 0.206 |
| | Simple Reference Baseline | 0.176 | 0.081 | **0.021** | 0.000* | **0.015** | **0.052** |
| **`clean3_q512`** *(prior-round subset, `q512_res_S1e3`)* | Mode A (new train) | **0.034** | **0.020** | **0.069** | **0.044** | 0.034 | 0.199 |
| | Mode A-SP (orig. `q256_L10` train) | 0.040 | 0.022 | 0.055 | 0.079 | 0.032 | 0.194 |
| | Simple Baseline (orig. train) | 0.144 | 0.067 | 0.086 | 0.174 | **0.020** | **0.053** |
| **`mhd_res_dedup_7`** *(incl. 4 grid-limited runs)* | Mode A (meas. $R_{\rm act}$ all) | **0.052** | **0.015** | 0.112 | **0.060** | 0.028 | 0.143 |
| | Mode A-SP (SP for res) | 0.061 | 0.015 | **0.106** | 0.089 | 0.028 | 0.142 |
| | Mode B (blind) | 0.087 | 0.073 | 0.236 | 0.086 | 0.047 | 0.236 |
| | Simple Reference Baseline | 0.107 | 0.056 | 0.114 | 0.185 | **0.023** | **0.090** |
| **`tenm_6`** *(all 6 unseen 10-moment runs)* | Mode A (meas. $R_{\rm act}$ all) | 0.073 | 0.027 | 0.184 | 0.063 | 0.035 | 0.194 |
| | Mode A-SP | 0.072 | 0.035 | 0.181 | 0.035 | 0.037 | 0.186 |

*\*On `hall_resolved_2`, both Hall test runs have zero rebound ($\Delta x_{\rm reb} = 0.00$), so pre-merger rebound is untested without the resistive `q1024_res_S1e3` test run.*

### 5.2 Per-Run Predictions (Mode A: Measured $R_{\rm act}$ for All Runs)

| Run | Split | $E_R^{\rm pk}$ (PDE/ODE) | $t_{\rm pk}$ | $\langle E_R\rangle_1$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $\Delta x_{\rm reb}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | TR | 0.641 / 0.645 | 0.91 / 0.94 | 0.210 / 0.206 | 0.177 / 0.181 | 0.521 / 0.516 | 0.00 / 0.00 |
| `q256_hmhd_L5` | TE | 0.556 / 0.691 | 0.93 / 0.93 | 0.156 / 0.175 | 0.181 / 0.181 | 0.685 / 0.664 | 0.00 / 0.00 |
| `q512_hmhd_L5` | TE | 0.562 / 0.695 | 0.93 / 0.92 | 0.157 / 0.177 | 0.181 / 0.181 | 0.689 / 0.660 | 0.00 / 0.00 |
| `q256_hmhd_L5_p005` | TE | 0.461 / 0.773 | **1.21 / 1.21** | 0.042 / 0.027 | 0.152 / 0.198 | 0.648 / 0.675 | 0.00 / 0.00 |
| `q256_hmhd_L10` *(grid-broad.)* | TE | 0.420 / 0.439 | 1.02 / 0.96 | 0.100 / 0.097 | 0.147 / 0.157 | 0.878 / 0.839 | 0.00 / 0.00 |
| `q512_hmhd_L10` | TR | 0.407 / 0.470 | 1.02 / 0.96 | 0.104 / 0.105 | 0.149 / 0.166 | 0.826 / 0.824 | 0.00 / 0.00 |
| `q256_hmhd_L15` *(under-res.)* | TE | 0.385 / 0.350 | 1.04 / 0.96 | 0.082 / 0.076 | 0.131 / 0.126 | 0.961 / 0.877 | 0.00 / 0.00 |
| `q256_hmhd_L20` *(under-res.)* | TE | 0.366 / 0.316 | 1.02 / 0.96 | 0.076 / 0.069 | 0.123 / 0.113 | 0.987 / 0.890 | 0.00 / 0.04 |
| `q256_hmhd_L40` *(under-res.)* | TE | 0.365 / 0.266 | 1.00 / 0.96 | 0.069 / 0.057 | 0.115 / 0.093 | 1.032 / 0.907 | 0.02 / 0.15 |
| `q256_tenm_L2p5_k1` | TE | 0.349 / 0.641 | 0.89 / 0.95 | 0.137 / 0.177 | 0.163 / 0.180 | 0.521 / 0.656 | 0.00 / 0.00 |
| `q256_tenm_L5` | TE | 0.339 / 0.586 | 0.92 / 0.95 | 0.101 / 0.139 | 0.143 / 0.180 | 0.545 / 0.755 | 0.06 / 0.00 |
| `q256_tenm_L10` | TE | 0.344 / 0.450 | 1.06 / 0.96 | 0.072 / 0.100 | 0.136 / 0.160 | 0.729 / 0.834 | 0.00 / 0.00 |
| `q256_tenm_L20` | TE | 0.322 / 0.276 | 1.06 / 0.96 | 0.054 / 0.060 | 0.113 / 0.097 | 0.958 / 0.904 | 0.00 / 0.12 |
| `q256_tenm_L5_k02` | TE | 0.258 / 0.485 | 0.89 / 0.96 | 0.091 / 0.110 | 0.107 / 0.169 | 0.557 / 0.816 | 0.00 / 0.00 |
| `q256_tenm_L10_k02` | TE | 0.172 / 0.291 | 0.94 / 0.96 | 0.048 / 0.063 | 0.073 / 0.103 | 0.652 / 0.898 | 0.02 / 0.09 |
| `q512_res_S500` | TR | 0.297 / 0.283 | 1.02 / 0.96 | 0.086 / 0.059 | 0.126 / 0.098 | 0.907 / 0.900 | **0.12 / 0.11** |
| `q512_res_S1e3` *(marginal)* | TE | 0.246 / 0.183 | 1.02 / 0.96 | 0.061 / 0.039 | 0.098 / 0.061 | 1.046 / 0.932 | **0.42 / 0.34** |
| **`q1024_res_S1e3`** | TE | 0.231 / 0.162 | 1.03 / 0.96 | 0.059 / 0.034 | 0.095 / 0.054 | 1.043 / 0.939 | **0.48 / 0.40** |
| `q512_res_S5e3` *(grid-lim.)* | TE | 0.250 / 0.155 | 1.03 / 0.96 | 0.041 / 0.033 | 0.082 / 0.052 | 1.150 / 0.941 | **0.44 / 0.41** |

**Figures:**
- [coalescence_coupling.png](file://coalescence_coupling.png): (a) $B_m(t)$ PDE vs 4-ODE Mode A, (b) pileup compensation vs $\Lambda$ with open markers for grid-limited `q256` runs (including `q256_hmhd_L10`) and `q512` stars at $\Lambda=5,10$, (c) window-dependent slopes vs topological ceilings with consistent open markers for grid-limited `q256` runs, (d) $(\Lambda, R_{\rm fast})$ ODE rebound phase diagram with PDE runs overlaid.
- [convergence_and_bounce.png](file://convergence_and_bounce.png): (a) resolution convergence for HMHD $\Lambda=5,10$ (`q256` vs `q512`) and resistive $S_\lambda=10^3$ (`128 → 256 → 512 → 1024`), (b) separation & resistive bounce (`q512` and `q1024`) vs 10-moment stall, (c) out-of-sample `pert=0.05` onset delay ($\Delta t_{\rm pk} = 0.29$ vs $0.29\,t_A$) showing the $E_R^{\rm pk}$ overprediction, (d) $E_{\rm kin}$ vs $\Delta E_{\rm th}$ partition in HMHD vs 10-moment.

---

## 6. Weakest Step, Scope, and What Remains Open

- **Peak-rate ($E_R^{\rm pk}$) and $\langle E_R\rangle_{1.5 t_A}$ failure vs simple reference:** The 4-ODE does **not** beat log-$\Lambda$ interpolation / resistive copy on $E_R^{\rm pk}$ (`0.200` vs `0.057` on `clean3_best`; `0.240` vs `0.052` on `hall_resolved_2`) or $\langle E_R\rangle_{1.5 t_A}$ (`0.036` vs `0.022`; `0.032` vs `0.015`), and predicts the wrong sign for the `pert=0.05` $E_R^{\rm pk}$ change ($0.695 \to 0.773$ vs PDE $0.562 \to 0.461$). Physically, the ODE evaluates $\mathrm{d}\phi/\mathrm{d}t = R_{\rm eff} B_m^2/\sqrt{n_m}$ using the **global** peak pileup field $B_m$ and a fixed post-collision density $n_m = 1.14$, whereas the exact PDE identity uses the smaller local upstream field $B_{m,\rm up} \approx 0.78\text{–}0.83\,B_m$ and higher X-point density $n_X$ (`1.34` in `q512_hmhd_L5`, rising to `1.56` in `q256_hmhd_L5_p005`); combined with larger initial $\phi_0 = 0.749$ and $R_{\rm act} = 0.356$ at `pert=0.05`, this inflates ODE $E_R^{\rm pk}$ and drives reconnection to complete too early (raising ODE $\langle E_R\rangle_{1.5 t_A}$ from `0.152` to `0.198`).
- **Missing ion pressure-tensor heating & non-identifiability:** The 4-ODE takes $R_{\rm act}$ as input (Mode A) or relies on a closure formula (Mode A-SP / Mode B) and omits the **nongyrotropic ion pressure-tensor heating** term that lowers $E_{\rm kin}$ by $2.1\text{–}5.6\times$ ($\Lambda=2.5\text{–}10$; $1.65\times$ at $\Lambda=20$) and caps $B_{m,\max}$ in 10-moment simulations; Mode A $B_{m,\max}$ RMSE degrades from $0.065$ (`clean3_best`) to $0.184$ (`tenm_6`). Moreover, fitting 6 scalars on 3 runs is **non-identifiable**: swapping the training set to `['q512_hmhd_L5', 'q512_hmhd_L10', 'q1024_res_S1e3']` shifts $\theta_{\rm ModeA}$ to `[0.191, 0.300, 5.734, 2.410, 0.029, 2.282]` ($c_{\rm damp}$ drops $8\times$, $c_{di,\rm gap}$ approaches its upper bound $2.50$, $L_s$ drops $3.3\times$), with held-out RMSE on `['q256_hmhd_L2p5', 'q256_hmhd_L5_p005', 'q512_res_S500']` of `ER_pk=0.150, t_pk=0.050, <ER>_1=0.022, <ER>_1.5=0.019, Bm=0.049, reb=0.068`. The ODE rebound boundary at $R_{\rm fast}=0.08$ depends sensitively on $c_{\rm damp}$ ($\Delta x_{\rm reb}=0.00\text{–}0.44\,\lambda$ across $c_{\rm damp}=0.40\text{–}0.05$).
- **Resolution caveats:** `q256_hmhd_L10` ($\delta/\Delta x=1.07$), `q256_hmhd_L15/L20/L40`, `q256_tenm_L10/L20`, and `q512_res_S5e3` ($\delta/\Delta x=1.09$) are grid-limited. While `q512_res_S500` is directly verified against `q768_res_S500` ($\delta/\Delta x=2.25$, within $0.3\%$ in $E_R^{\rm pk}$ and $1.4\%$ in rebound), `q512_hmhd_L10` ($\delta/\Delta x=1.30$) remains below $\delta/\Delta x = 2$, and `q1024_res_S1e3` ($\delta/\Delta x=2.18$) still shows a residual $6\%$ ($E_R^{\rm pk}$) / $15\%$ (rebound) shift from `q512_res_S1e3`. Rebound testing rests on this single resistive test run because neither Hall test run rebounds. `q256_tenm_L2p5*` NaN late post-merger ($t/t_A = 1.76, 2.03$).
- **Minor `coal2d.cpp` notes:** Lines `513/606` multiply the $O(m_e/m_i)$ $\partial_t u_i$ inertia term by an extra $1/\rho$ (and line `496` omits $-(d_e^2\Lambda)\,\mathbf{u}_e\cdot\nabla u_{iy}$); exact at $\rho=1$ (whistler unit tests), scaling that small $O(0.04)$ term by $\sim 0.4\text{–}0.9\times$ in Fadeev runs. Lines `891–894` floor `rho`/`pe` only (not `Pxx,Pyy,Pzz`), explaining `tenm_L2p5*` late NaNs (`p_min=-0.0031/-0.0043`, no abort guard). CLI args for the legacy `128×64` reference runs (`q_hmhd_L5_128`) are not stored in CSV headers.
- **What remains open for a full resolution of PC-001308:**
  1. Direct validation against **fully kinetic PIC** island-coalescence simulations across $\Lambda \in [5, 50]$ (to measure kinetic $R_{\rm loc}(t)$ and test the bounce boundary at $R_{\rm fast}\approx 0.08\text{–}0.10$ directly).
  2. Modeling local $B_{m,\rm up}/B_m$ and $n_X$ compression (to fix the $E_R^{\rm pk}$ and `pert=0.05` sign error) and adding an explicit **ion pressure-anisotropy / viscous heating** state to the 4-ODE momentum balance (to remove the $0.18\,B_0$ pileup overestimate in 10-moment).
  3. High-resolution (`q1024+`) Hall-MHD, 10-moment, and resistive runs at $\Lambda \ge 10$ and $S_\lambda \ge 500$ with verified $\delta/\Delta x \ge 2$, plus finite guide field ($B_g \neq 0$), varying $\beta_0$, and **3D flux-rope coalescence** (kink/oblique tearing/turbulent reconnection).

---

## 7. Exact Reproduction Commands

All commands run from the submission directory with capped BLAS/OpenMP threads (`<= 2` cores):

```bash
# 1. Compile the 2D solver
g++ -O3 -march=native -fopenmp -std=c++17 code/coal2d.cpp -o coal2d

# 2. Unit tests (1 core)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --mode 1 --nx 64 --nz 32 --Lambda 0 --eta 0 --eta_H 0 --nu 0 --ko4 0 --t_end_tA 0.15 --csv eq_hold.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --mode 2 --nx 64 --nz 8 --Lambda 1 --mime 25 --ko4 0 --dt 1e-3 --csv whistler.csv

# 3. Example PDE runs (quarter-domain symmetry, 2 cores; S_lam = 1/eta, eta_H = 2e-3/Lambda^3)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q512_hmhd_L5.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 10 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 2e-6 --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q512_hmhd_L10.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 0 --eta 2e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q512_res_S500.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 1024 --nz 512 --Lambda 0 --eta 1e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q1024_res_S1e3.csv

# 4. Reproduce all ODE modes, baseline comparisons, master_table.csv, results_summary.json, and both figures
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/validate_ode.py
```

Staged files:
- `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`
- `code/coal2d.cpp`, `code/coupled_ode.py`, `code/validate_ode.py`
- `data/master_table.csv`, `data/runs/*.csv` (all 31 `q*` + 5 reference full-domain `128x64` CSVs)
- `results_summary.json`
- `coalescence_coupling.png`, `convergence_and_bounce.png`
