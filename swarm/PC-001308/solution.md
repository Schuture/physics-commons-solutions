# PC-001308: Coupling Local Collisionless Reconnection to Global Flux-Rope Coalescence

**Recommended verdict:** `partial` (reduced two-stage coupled 4-ODE model tested out-of-sample against 2D compressible resistive MHD, Hall-MHD with electron inertia, and 10-moment ion pressure-tensor PDE simulations of the Fadeev coalescence problem. At fixed perturbation amplitude `pert = 0.10`, Mode A improves over a simple interpolation/copy reference only on resistive $S_\lambda$-dependent peak pileup and pre-merger rebound via `q1024_res_S1e3`—and closer $t_{\rm pk}$ and $\langle E_R\rangle_{1.5 t_A}$ on `q512_hmhd_L5` alone—whereas the simple reference has lower RMSE across `[q512_hmhd_L5, q1024_res_S1e3]` on onset time, $1.0\,t_A$ mean rate, peak rate, and $1.5\,t_A$ mean rate [vs Mode A]. Across 7 changed-amplitude runs spanning `pert` $\in \{0.02, 0.05, 0.20\}$, the 4-ODE tracks the qualitative direction of amplitude-induced onset delays but does not robustly beat an amplitude-aware linear-shift reference built strictly from the `pert = 0.10` training runs, and predicts the wrong sign for amplitude trends in $B_{m,\max}$, $E_R^{\rm pk}$, and resistive rebound. **No full kinetic PIC simulations** are included, and 3D flux-rope dynamics / finite guide field / high-$\Lambda$ resolved fluid runs remain open).

## 1. Executive Summary

We address the open question of how local reconnection rate $R_{\rm loc}(t)$, island convergence $x_{X,\rm sep}(t)$, magnetic flux pileup $B_m(t)$, current-sheet thinning $\delta(t)$, and pre-merger rebound couple to predict the macroscopic reconnection rate $E_R(t) = (\mathrm{d}\phi/\mathrm{d}t)/B'^2$ during 2D Fadeev island coalescence ($\varepsilon = 0.4$, $n_b = 0.2\,n_0$, $\beta_0 = 1$, $B_g = 0$, $L_x \times L_z = 4\pi\lambda \times 2\pi\lambda$, $t_A = L_x/V_A = 4\pi\lambda/V_A$, perturbation amplitude $0.1\,B_0$ unless noted).

Four concrete, reproducible results are established:

1. **Exact algebraic local-to-global decomposition (and CSV consistency check).** In `coal2d.cpp`, $E_R \equiv E_{\rm rec}/B'^2$ and $R_{\rm loc} \equiv E_{\rm rec}\sqrt{n_X}/B_{m,\rm up}^2$, so the exact algebraic identity
   $$E_R(t) \equiv R_{\rm loc}(t)\,\left(\frac{B_{m,\rm up}(t)}{B'}\right)^2 \frac{1}{\sqrt{n_X(t)}}$$
   holds identically (verified across all 40 quarter-domain CSVs to $\le 1.16\times 10^{-5}$ relative rounding error from 6-digit output precision). Physically, reducing $R_{\rm loc}$ (increasing $\Lambda = \lambda/d_i$ in Hall-MHD, reducing $k_{\rm iso}$ in 10-moment, or increasing $S_\lambda$ in resistive MHD) drives stronger pileup $B_{m,\max}$—from $0.521\,B_0$ ($\Lambda=2.5$) to $0.689\,B_0$ (`q512`, $\Lambda=5$), $0.826\,B_0$ (`q512`, $\Lambda=10$), $0.987\,B_0$ (`q256`, $\Lambda=20$, grid-limited), $1.043\,B_0$ (`q1024`, resistive $S_\lambda=10^3$), and $1.150\,B_0$ (`q512`, resistive $S_\lambda=5\times 10^3$, grid-limited)—partially buffering $E_R^{\rm pk}$ against drops in $R_{\rm loc}$.

2. **Two-stage coupled 4-ODE model: closure modes, resolution audit, fixed-amplitude and multi-amplitude baseline comparisons.** PDE trajectories reveal a two-stage geometry: during ideal approach ($x > x_{\rm col} \approx 2.02\,\lambda$), all closures follow the same separation curve while $\delta \approx \delta_0 = 1.186\,\lambda$ and $B_m \approx B_{\rm eq} = 0.470\,B_0$; only after collision ($x < x_{\rm col}$) does the sheet collapse, $n_X$ drop from $2.53$ to $\sim 1.14\,n_0$, and remaining unreconnected flux compress into $w(x,d_i) = \sqrt{x^2 + (c_{di}d_i)^2 + w_{\rm floor}^2}$. We calibrate 6 scalars on **3 PDE runs** (`q256_hmhd_L2p5`, `q512_hmhd_L10`, `q512_res_S500`, all at `pert = 0.10`) and explicitly distinguish three input modes:
   - **Mode A (measured $R_{\rm act}$ for all runs, including resistive):** `coupled_ode.py` supplies each run's measured active-window local rate $R_{\rm act}$ uniformly to Hall-MHD, 10-moment, and resistive MHD runs (fixing the earlier resistive Sweet–Parker override).
   - **Mode A-SP (hybrid closure):** measured $R_{\rm act}$ for Hall/10-moment runs, and the analytic Sweet–Parker formula $R_{\rm loc} = 1.25/\sqrt{\max(10, S_\lambda\max(v_{Am},0.25))}$ for resistive runs.
   - **Mode B (blind closure, zero HMHD test leakage):** single training-only Hall constant $R_{\rm blind}^{\rm hmhd} = 0.326$ (median of `q256_hmhd_L2p5` and `q512_hmhd_L10`) and Sweet–Parker for resistive runs.

   We compare all three modes against **two** training-only reference baselines: (i) **`Ref-Base`**, the `pert`-blind simple reference (linear interpolation in $\ln\Lambda$ of `q256_hmhd_L2p5` and `q512_hmhd_L10` for Hall runs; direct copy of `q512_res_S500` for resistive runs), and (ii) **`Ref-LinShift`**, a leakage-free amplitude-aware reference that reduces identically to `Ref-Base` at `pert = 0.10` and for `pert != 0.10` shifts $t_{\rm pk}$ and the interpolated/copied $\phi_{\rm base}(t)$ curve by $\Delta t_{\rm lin} = -\ln(\mathrm{pert}/0.10)/(\gamma_{\rm tr}t_A)$ with exact geometric flux scaling $\phi_0(\mathrm{pert})/\phi_0(0.10)$ using the displacement growth rate $\gamma_{\rm tr}$ measured strictly on the three `pert = 0.10` training runs.

   - **Fixed perturbation amplitude (`pert = 0.10`, `pert010_2 = [q512_hmhd_L5, q1024_res_S1e3]`):** Here `Ref-Base` and `Ref-LinShift` are identical, and **`Ref-Base` has the lower RMSE than Mode A** in onset time $t_{\rm pk}$ (**$0.029$** vs Mode A $0.045\,t_A$, Mode A-SP $0.054$, Mode B $0.053$; although Mode A is closer on `q512_hmhd_L5` alone: $0.004$ vs $0.040\,t_A$, while on `q1024_res_S1e3` `Ref-Base` is $0.009$ vs $0.063\,t_A$), $1.0\,t_A$ mean rate $\langle E_R\rangle_{1.0 t_A}$ (**$0.019$** vs Mode A $0.023$, Mode A-SP $0.024$, Mode B $0.022$; on `q512_hmhd_L5` alone `Ref-Base` $0.001$ vs $0.021$), peak rate $E_R^{\rm pk}$ (**$0.054$** vs Mode A $0.106$, Mode A-SP $0.089$, Mode B $0.086$), and $1.5\,t_A$ mean rate $\langle E_R\rangle_{1.5 t_A}$ ($0.025$ vs Mode A $0.029$; while Mode A-SP/B achieve **$0.018$**, and on `q512_hmhd_L5` alone Mode A is $0.0003$ vs `Ref-Base` $0.0185$). Mode A beats `Ref-Base` on `pert010_2` **only** on peak pileup $B_{m,\max}$ (**$0.077$** vs $0.097\,B_0$) and resistive rebound $\Delta x_{\rm reb}$ (**$0.062$** vs $0.259\,\lambda$; Mode A-SP/B $0.157$), both driven by the single resistive test run `q1024_res_S1e3` (on `q512_hmhd_L5` alone, `Ref-Base` beats Mode A on $B_{m,\max}$, $0.016$ vs $0.030\,B_0$, and rebound is untested).
   - **Qualification of `clean3_best` and `hall_resolved_2` vs `Ref-Base`:** On `clean3_best = [q512_hmhd_L5, q256_hmhd_L5_p005, q1024_res_S1e3]` ($t_{\rm pk}$: $0.037$ vs $0.144\,t_A$; $\langle E_R\rangle_{1.0 t_A}$: $0.020$ vs $0.068$; $B_{m,\max}$: $0.065$ vs $0.081\,B_0$; $\Delta x_{\rm reb}$: $0.051$ vs $0.211\,\lambda$; while `Ref-Base` wins on $\langle E_R\rangle_{1.5}$ $0.022$ vs $0.036$ and $E_R^{\rm pk}$ $0.057$ vs $0.200$) and on the Hall-only subset `hall_resolved_2 = [q512_hmhd_L5, q256_hmhd_L5_p005]` ($t_{\rm pk}$: $0.003$ vs $0.176\,t_A$; $\langle E_R\rangle_{1.0}$: $0.018$ vs $0.081$; while `Ref-Base` wins on $B_{m,\max}$ $0.021$ vs $0.028$, $\langle E_R\rangle_{1.5}$ $0.015$ vs $0.032$, and $E_R^{\rm pk}$ $0.052$ vs $0.240$; rebound untested), **the gain over `Ref-Base` in $t_{\rm pk}$ and $\langle E_R\rangle_{1.0 t_A}$ comes from `q256_hmhd_L5_p005`, whose changed amplitude `Ref-Base` cannot take as input.** Once `Ref-LinShift` accounts for amplitude with the full pre-collision training rate $\gamma_{\rm tr}[0.15\text{–}0.75\,t_A] = 0.237$, `Ref-LinShift` already beats Mode A on `clean3_best` in $t_{\rm pk}$ ($0.025$ vs $0.037\,t_A$), $\langle E_R\rangle_{1.0}$ ($0.020$ vs $0.020$), $\langle E_R\rangle_{1.5}$ ($0.024$ vs $0.036$), and $E_R^{\rm pk}$ ($0.057$ vs $0.200$), and on `hall_resolved_2` in $\langle E_R\rangle_{1.0}$ ($0.015$ vs $0.018$), $B_{m,\max}$ ($0.021$ vs $0.028$), $\langle E_R\rangle_{1.5}$ ($0.020$ vs $0.032$), and $E_R^{\rm pk}$ ($0.052$ vs $0.240$) (Mode A remains closer only in `hall_resolved_2` $t_{\rm pk}$, $0.003$ vs $0.030\,t_A$).
   - **Multi-run changed-amplitude test (`amp_all_7`, 6 new PDE runs + `q256_hmhd_L5_p005`):** To test amplitude dependence beyond the single `pert = 0.05` case, we ran six additional changed-amplitude simulations spanning `pert` $\in \{0.02, 0.05, 0.20\}$ across Hall $\Lambda = 5$ (`q256_hmhd_L5_p002`, `q256_hmhd_L5_p020`), Hall $\Lambda = 2.5$ (`q256_hmhd_L2p5_p005`, `q256_hmhd_L2p5_p020`), and resistive $S_\lambda = 500$ (`q512_res_S500_p005`, `q512_res_S500_p020`). On `amp_all_7`, Mode A beats `Ref-Base` ($t_{\rm pk}$ $0.085$ vs $0.415\,t_A$, $\langle E_R\rangle_{1.0}$ $0.016$ vs $0.090$) and `Ref-LinShift` with the transient-weighted early rate $\gamma_{\rm tr}[0.15\text{–}0.45] = 0.287$ ($t_{\rm pk}$ $0.173$, $\langle E_R\rangle_{1.0}$ $0.024$), **but loses across all six metrics to `Ref-LinShift` using the late pre-collision training rate $\gamma_{\rm tr}[0.45\text{–}0.75] = 0.186$** ($t_{\rm pk}$ **$0.056$** vs $0.085\,t_A$, $\langle E_R\rangle_{1.0}$ **$0.010$** vs $0.016$, $\langle E_R\rangle_{1.5}$ **$0.011$** vs $0.020$, $B_{m,\max}$ **$0.093$** vs $0.119\,B_0$, $E_R^{\rm pk}$ **$0.083$** vs $0.234$, $\Delta x_{\rm reb}$ **$0.265$** vs $0.308\,\lambda$). Moreover, the 7 changed-amplitude runs reveal that `q256_hmhd_L5_p005` ($+0.001\,t_A$ error) was a fortuitous cancellation and that the 4-ODE predicts the **wrong sign** for the amplitude dependence of $B_{m,\max}$, $E_R^{\rm pk}$, and resistive rebound (§5.3). We therefore withdraw any general claim of timing or $1.0\,t_A$ mean-rate superiority over simple references, limiting the 4-ODE's demonstrated out-of-sample gain over both simple references to resistive $S_\lambda$-dependent pileup and rebound at fixed `pert = 0.10` (`q1024_res_S1e3`).

3. **Why isotropic ODEs over-predict 10-moment pileup (physical mechanism).** Applying the same `HMHD+res`-calibrated Mode A 4-ODE blind to all 6 unseen 10-moment runs gives larger error ($B_{m,\max}$ RMSE $0.184\,B_0$, $E_R^{\rm pk}$ RMSE $0.194$; $t_{\rm pk}$ RMSE $0.073\,t_A$, $\Delta x_{\rm reb}$ RMSE $0.063\,\lambda$). Energy-partition diagnostics at $t/t_A = 0.95$ explain why: ion nongyrotropic pressure heating channels magnetic energy into thermal energy (`dE_th_095` $= 1.55\text{–}1.63$ in 10-moment vs $1.27\text{–}1.45$ in HMHD at `pert=0.10`; `pert=0.05`: $0.338$; resistive `q512/q1024`: $1.56\text{–}1.79$) and suppresses bulk kinetic drive $E_{\rm kin}$ by **$2.1\text{–}5.6\times$** over $\Lambda=2.5\text{–}10$ (`q512_hmhd_L10` $0.650$ vs `q256_tenm_L10` $0.286$ and `k02` $0.156$; `q512_hmhd_L5` $0.843$ vs `q256_tenm_L5` $0.264$ and `k02` $0.149$; $1.65\times$ at $\Lambda=20$: $0.504$ vs $0.305$), keeping islands farther apart at $\Lambda=5$ ($x_{X,\rm sep}=2.66\text{–}2.96\,\lambda$ vs $2.05\,\lambda$) and preventing strong flux pileup ($B_{m,\max}=0.545\text{–}0.652$ vs $0.689\text{–}0.826$). Lowering $k_{\rm iso}$ from $1.0$ to $0.2$ suppresses $E_R^{\rm pk}$ by $1.31\times$ ($\Lambda=5$) and $2.00\times$ ($\Lambda=10$), producing a near-stall plateau ($x_{X,\rm sep}=2.51 \to 2.53\,\lambda$ across $t/t_A=1.25\text{–}1.45$, $\phi_{\rm end}=0.516 = 0.788\,\phi_0$).

4. **Window-dependent apparent scaling exponents and rebound boundary.** For the *same* Hall-MHD dataset ($\Lambda \in [2.5,20]$, `q256`, upper values under-resolved), the log-log slope $\mathrm{d}\ln\langle E_R\rangle_{T_{\rm win}}/\mathrm{d}\ln\Lambda$ varies continuously from **$-0.823$** ($0.8\,t_A$) $\to$ **$-0.514$** ($1.0\,t_A$) $\to$ **$-0.326$** ($1.25\,t_A$) $\to$ **$-0.192$** ($1.5\,t_A$) $\to$ **$-0.061$** ($2.0\,t_A$) $\to$ **$-0.003$** ($2.5\,t_A$). The same continuous drift holds on the best-resolved Hall subset (`q256_hmhd_L2p5`, `q512_hmhd_L5`, `q512_hmhd_L10`, $\Lambda\in[2.5,10]$): **$-0.846 \to -0.506 \to -0.308 \to -0.125 \to -0.025 \to +0.003$**, and in 10-moment ($\Lambda\in[5,20]$: $-0.882 \to -0.450 \to -0.225 \to -0.169 \to -0.077 \to -0.054$), because shifting onset $t_{\rm pk}$ ($0.91\text{–}1.06\,t_A$) competes against the topological ceiling $\phi_0/(T_{\rm win} t_A B'^2)$ ($0.342, 0.274, 0.219, 0.182, 0.137, 0.109$). In the Mode A ODE $(\Lambda, R_{\rm fast})$ phase diagram (at calibrated $c_{\rm damp}=0.231$, `pert = 0.10`), genuine pre-merger rebound ($\Delta x_{\rm reb} > 0.08\,\lambda$) occurs for $R_{\rm fast} \le 0.06$ (consistent with `q512_res_S500`, `q1024_res_S1e3`, `q512_res_S5e3` at $R_{\rm act}=0.036\text{–}0.075$), while the PIC-like rate $R_{\rm fast}=0.08$ lies right on the damping-sensitive boundary ($\Delta x_{\rm reb} = 0.000, 0.061, 0.189, 0.443\,\lambda$ for $c_{\rm damp} = 0.400, 0.231, 0.150, 0.050$ at $\Lambda=20$).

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
  Exact perturbed $t=0$ geometry ($B' = \varepsilon/\sqrt{1-\varepsilon^2} = 0.436436$, $B'^2 = 0.190476$):
  - `pert = 0.02`: $\phi_0 = 0.807598$, $x_0 = 3.111558$, $B_{m,0} = 0.453197$, $n_{X,0} = 2.531931$;
  - `pert = 0.05`: $\phi_0 = 0.749175$, $x_0 = 3.066426$, $B_{m,0} = 0.478444$, $n_{X,0} = 2.524573$;
  - `pert = 0.10`: $\phi_0 = 0.654826$, $x_0 = 2.990255$, $B_{m,0} = 0.520781$, $n_{X,0} = 2.498176$;
  - `pert = 0.20`: $\phi_0 = 0.477767$, $x_0 = 2.830764$, $B_{m,0} = 0.606341$, $n_{X,0} = 2.391101$.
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
| Algebraic decomposition $E_R \equiv R_{\rm loc}(B_{m,\rm up}/B')^2/\sqrt{n_X}$ (CSV consistency) | All 40 `q*` runs, active window | max rel err **`3.3e-06` to `1.16e-05`** (6-digit CSV rounding) | Yes |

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

*(Resolution audit: `q256` runs have $\Delta x = 4\pi/256 = 0.0491$, `q512` has $0.0245$, `q768` has $0.0164$, `q1024` has $0.0123$. Runs with $\delta/\Delta x \lesssim 1.10$ or $d_i/\Delta x < 2$ are **grid-limited**—specifically **`q256_hmhd_L10`** ($\delta/\Delta x = 1.07$, flagged and checked below against `q512_hmhd_L10`), `q256_hmhd_L15/L20/L40`, `q256_tenm_L10/L20`, `q256_res_*`, and `q512_res_S5e3` ($\delta/\Delta x = 1.09$). **`q512_res_S1e3`** ($\delta/\Delta x = 1.26$) is **marginal / not fully converged**—we withdraw calling it resolved and verify convergence directly with **`q1024_res_S1e3`** ($\delta/\Delta x = 2.18$). In `q256_tenm_L2p5_k1`, every active-window frame ($t/t_A=0.864\text{–}1.230$) has a persistently broad $\delta_{\rm cs}\in[0.693, 1.070]\,\lambda$ ($\sim 2.6\,d_i$; $1.060$ at $t_{\rm pk}=0.889$). Both `q256_tenm_L2p5*` runs NaN late post-merger at $t/t_A=1.76$ / $2.03$ because `coal2d.cpp:891–894` floors `rho` and `pe` only, not `Pxx,Pyy,Pzz`, allowing `p_min = -0.0031/-0.0043` with no abort guard.)*

| Run | $t_{\rm end}/t_A$ | $\Lambda$ | $d_i/\Delta x$ | $\delta/\Delta x$ | $E_R^{\rm pk}$ | $t_{\rm pk}$ | $\langle E_R\rangle_{1}$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $R_{\rm act}$ | $\Delta x_{\rm reb}$ | $\Delta E\%$ | id err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | 2.50 | 2.5 | 8.15 | 1.70 | 0.641 | 0.91 | 0.210 | 0.177 | 0.521 | 0.51 | 0.00 | 1.62% | 4.6e-6 |
| `q256_hmhd_L2p5_p005` (`pert=0.05`) | 2.50 | 2.5 | 8.15 | 1.73 | 0.539 | 1.21 | 0.080 | 0.194 | 0.494 | 0.54 | 0.00 | 1.60% | 4.2e-6 |
| `q256_hmhd_L2p5_p020` (`pert=0.20`) | 2.50 | 2.5 | 8.15 | 1.61 | 0.717 | 0.62 | 0.199 | 0.133 | 0.606 | 0.63 | 0.00 | 2.52% | 3.8e-6 |
| `q256_hmhd_L5` | 2.50 | 5.0 | 4.07 | 1.14 | 0.556 | 0.93 | 0.156 | 0.181 | 0.685 | 0.33 | 0.00 | 1.28% | 4.8e-6 |
| **`q512_hmhd_L5`** | 2.50 | 5.0 | **8.15** | **2.04** | **0.562** | **0.93** | **0.157** | **0.181** | **0.689** | **0.34** | **0.00** | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_eH4` ($4\times\eta_H$) | 2.50 | 5.0 | 4.07 | 1.68 | 0.551 | 0.93 | 0.153 | 0.182 | 0.624 | 0.31 | 0.00 | 1.51% | 5.0e-6 |
| `q256_hmhd_L5_ko15` (`ko4=0.015`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.555 | 0.93 | 0.156 | 0.181 | 0.688 | 0.33 | 0.00 | 1.29% | 4.9e-6 |
| `q256_hmhd_L5_m100` ($m_i/m_e=100$) | 2.50 | 5.0 | 4.07 | 1.18 | 0.525 | 0.92 | 0.143 | 0.176 | 0.690 | 0.26 | 0.00 | 1.32% | 4.5e-6 |
| `q256_hmhd_L5_p002` (`pert=0.02`) | 2.50 | 5.0 | 4.07 | 1.17 | 0.373 | 1.78 | 0.009 | 0.041 | 0.595 | 0.35 | 0.00 | 0.82% | 5.4e-6 |
| `q256_hmhd_L5_p005` (`pert=0.05`) | 2.50 | 5.0 | 4.07 | 1.15 | 0.461 | 1.21 | 0.042 | 0.152 | 0.648 | 0.36 | 0.00 | 1.13% | 4.7e-6 |
| **`q512_hmhd_L5_p005`** (`pert=0.05`) | 2.50 | 5.0 | **8.15** | **2.12** | **0.466** | **1.21** | **0.042** | **0.152** | **0.649** | **0.36** | **0.00** | 1.13% | 4.7e-6 |
| `q256_hmhd_L5_p020` (`pert=0.20`) | 2.50 | 5.0 | 4.07 | 1.16 | 0.543 | 0.67 | 0.183 | 0.123 | 0.810 | 0.30 | 0.00 | 2.06% | 3.9e-6 |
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
| **`q512_res_S500_p005`** (`pert=0.05`) | 2.50 | 0 | – | **1.56** | **0.243** | **1.36** | **0.037** | **0.094** | **0.775** | **0.09** | **0.00** | 0.37% | 7.9e-6 |
| **`q512_res_S500_p020`** (`pert=0.20`) | 2.50 | 0 | – | **1.58** | **0.344** | **0.69** | **0.125** | **0.107** | **1.007** | **0.08** | **0.81** | 1.04% | 7.0e-6 |
| **`q768_res_S500`** | 2.50 | 0 | – | **2.25** | **0.297** | **1.02** | **0.086** | **0.126** | **0.913** | **0.07** | **0.12** | 0.48% | 6.8e-6 |
| **`q768_res_S500_p005`** (`pert=0.05`) | 2.50 | 0 | – | **2.24** | **0.243** | **1.36** | **0.037** | **0.093** | **0.776** | **0.09** | **0.00** | 0.36% | 9.9e-6 |
| **`q768_res_S500_p020`** (`pert=0.20`) | 2.50 | 0 | – | **2.27** | **0.343** | **0.70** | **0.125** | **0.107** | **1.008** | **0.07** | **0.81** | 1.04% | 1.1e-5 |
| `q512_res_S1e3` *(marginal)* | 2.50 | 0 | – | 1.26 | 0.246 | 1.02 | 0.061 | 0.098 | 1.046 | 0.04 | 0.42 | 0.62% | 1.1e-5 |
| **`q1024_res_S1e3`** | 2.50 | 0 | – | **2.18** | **0.231** | **1.03** | **0.059** | **0.095** | **1.043** | **0.04** | **0.48** | 0.60% | 1.2e-5 |
| `q512_res_S5e3` *(grid-lim.)* | 2.50 | 0 | – | 1.09 | 0.250 | 1.03 | 0.041 | 0.082 | **1.150** | 0.04 | **0.44** | 0.95% | 1.1e-5 |

**Direct grid-convergence sequences (all reproduced in `results_summary.json`):**
- **HMHD $\Lambda=5$ (`128 → 256 → 512` at `pert=0.10` and `256 → 512` at `pert=0.05`):** At `pert=0.10`, $d_i/\Delta x = 2.04 \to 4.07 \to 8.15$, $\delta/\Delta x = 1.05 \to 1.14 \to 2.04$; $E_R^{\rm pk}: 0.525 \to 0.556 \to 0.562$ (**$+1.0\%$** from $256 \to 512$), $B_{m,\max}: 0.679 \to 0.685 \to 0.689$ (**$+0.5\%$**), $R_{\rm act}: 0.233 \to 0.328 \to 0.335$ (**$+2.2\%$**), $t_{\rm pk}: 0.931 \to 0.926 \to 0.926$. Directly verifying `pert=0.05` (`q256_hmhd_L5_p005 → q512_hmhd_L5_p005`): $d_i/\Delta x = 4.07 \to 8.15$, $\delta/\Delta x = 1.15 \to \mathbf{2.12}$; $E_R^{\rm pk}: 0.4611 \to 0.4658$ (**$+1.0\%$**), $t_{\rm pk}: 1.2113 \to 1.2060$ ($-0.4\%$), $\langle E_R\rangle_{1.0}: 0.0421 \to 0.0417$ ($-1.0\%$), $\langle E_R\rangle_{1.5}: 0.1522 \to 0.1524$ ($+0.1\%$), $B_{m,\max}: 0.6477 \to 0.6486$ (**$+0.14\%$**), $R_{\rm act}: 0.3562 \to 0.3623$ ($+1.7\%$), $\Delta x_{\rm reb}: 0.00 \to 0.00$. Substituting `q512_hmhd_L5_p005` into `clean3_best` changes all RMSEs by $\le 0.003$ (`clean3_best_q512p005` in `results_summary.json`).
- **HMHD $\Lambda=10$ (`256 → 512`):** $d_i/\Delta x = 2.04 \to 4.07$, $\delta/\Delta x = 1.07 \to 1.30$ ($\delta/d_i = 0.524 \to 0.319$, unpinned from the $1.07\,\Delta x$ grid floor); $E_R^{\rm pk}: 0.420 \to 0.407$ (**$-3.0\%$**), $t_{\rm pk}: 1.019 \to 1.018$ ($0.0\%$), $\langle E_R\rangle_{1.0}: 0.100 \to 0.104$ ($+4.7\%$), $\langle E_R\rangle_{1.5}: 0.147 \to 0.149$ ($+0.8\%$), $B_{m,\max}: 0.878 \to 0.826$ (**$-5.8\%$**), $R_{\rm act}: 0.130 \to 0.144$ (**$+10.8\%$**), $\Delta x_{\rm reb}: 0.00 \to 0.00$. Thus `q256_hmhd_L10` was grid-broadened in $\delta$, $R_{\rm act}$, and $B_{m,\max}$ and is replaced by `q512_hmhd_L10` in the calibration set (while flagging that `q512_hmhd_L10` still has $\delta/\Delta x = 1.30 < 2$, matching `q256_hmhd_L5`'s $d_i/\Delta x = 4.07$).
- **Resistive MHD $S_\lambda=1000$ (`128 → 256 → 512 → 1024`):**
  - $\delta/\Delta x: 1.01 \to 1.07 \to 1.26 \to \mathbf{2.18}$ ($\delta_{\rm act} = 0.0268\,\lambda$, resolved above $2\,\Delta x$ on `q1024`).
  - $E_R^{\rm pk}: 0.4106 \to 0.3295 \to 0.2459 \to \mathbf{0.2306}$ ($-6.2\%$ on `512→1024`; grid increment drops **$5.5\times$** from $-0.0836$ to $-0.0153$).
  - $t_{\rm pk}: 0.988 \to 1.005 \to 1.021 \to \mathbf{1.025}$ ($+0.4\%$).
  - $\langle E_R\rangle_{1.0}: 0.1034 \to 0.0774 \to 0.0613 \to \mathbf{0.0588}$ ($-4.0\%$; increment drops **$6.4\times$**).
  - $\langle E_R\rangle_{1.5}: 0.1440 \to 0.1184 \to 0.0983 \to \mathbf{0.0953}$ ($-3.1\%$; increment drops **$6.7\times$**).
  - $B_{m,\max}: 0.8789 \to 1.0028 \to 1.0456 \to \mathbf{1.0430}$ ($-0.25\%$).
  - $R_{\rm act}: 0.1129 \to 0.0679 \to 0.0442 \to \mathbf{0.0386}$ ($-12.7\%$, approaching $1.25/\sqrt{1000\cdot 1.0} \approx 0.0395$).
  - $\Delta x_{\rm reb}: 0.000 \to 0.094 \to 0.419 \to \mathbf{0.484\,\lambda}$ ($+15.5\%$; increment drops **$5.0\times$** from $+0.325$ to $+0.065\,\lambda$).
  This confirms `q512_res_S1e3` was marginal rather than converged, while `q1024_res_S1e3` resolves the sheet ($\delta/\Delta x = 2.18$) with 5–6.7$\times$ smaller grid increments (retaining a modest residual drift of $6\%$ in $E_R^{\rm pk}$ and $15\%$ in rebound relative to `q512`).
- **Resistive MHD $S_\lambda=500$ (`256 → 512 → 768` at `pert=0.10`, plus `512 → 768` at both `pert=0.05` and `pert=0.20`):** At `pert=0.10`, $\delta/\Delta x: 1.12 \to 1.56 \to \mathbf{2.25}$, $E_R^{\rm pk}: 0.3293 \to 0.2974 \to \mathbf{0.2966}$ (**$-0.3\%$** on `512→768`), $t_{\rm pk}: 1.005 \to 1.017 \to \mathbf{1.018}$ ($+0.1\%$), $\langle E_R\rangle_{1.0}: 0.0935 \to 0.0862 \to \mathbf{0.0857}$ ($-0.6\%$), $\langle E_R\rangle_{1.5}: 0.1322 \to 0.1261 \to \mathbf{0.1259}$ ($-0.2\%$), $B_{m,\max}: 0.8988 \to 0.9070 \to \mathbf{0.9131}$ ($+0.7\%$), $R_{\rm act}: 0.0894 \to 0.0751 \to \mathbf{0.0719}$ ($-4.3\%$), $\Delta x_{\rm reb}: 0.0689 \to 0.1177 \to \mathbf{0.1194\,\lambda}$ (**$+1.4\%$**). At `pert=0.05` (`q512_res_S500_p005 → q768_res_S500_p005`), $\delta/\Delta x: 1.56 \to \mathbf{2.24}$, $E_R^{\rm pk}: 0.2434 \to \mathbf{0.2430}$ (**$-0.2\%$**), $t_{\rm pk}: 1.3592 \to \mathbf{1.3617}$ ($+0.2\%$), $\langle E_R\rangle_{1.0}: 0.0373 \to \mathbf{0.0371}$ ($-0.5\%$), $\langle E_R\rangle_{1.5}: 0.0935 \to \mathbf{0.0932}$ ($-0.3\%$), $B_{m,\max}: 0.7750 \to \mathbf{0.7757}$ ($+0.1\%$), $\Delta x_{\rm reb}: 0.000 \to \mathbf{0.000\,\lambda}$. At `pert=0.20` (`q512_res_S500_p020 → q768_res_S500_p020`), $\delta/\Delta x: 1.58 \to \mathbf{2.27}$, $E_R^{\rm pk}: 0.3440 \to \mathbf{0.3426}$ (**$-0.4\%$**), $t_{\rm pk}: 0.6912 \to \mathbf{0.6957}$ ($+0.6\%$), $\langle E_R\rangle_{1.0}: 0.1255 \to \mathbf{0.1251}$ ($-0.3\%$), $\langle E_R\rangle_{1.5}: 0.1075 \to \mathbf{0.1074}$ ($-0.1\%$), $B_{m,\max}: 1.0065 \to \mathbf{1.0078}$ (**$+0.13\%$**), $R_{\rm act}: 0.0752 \to \mathbf{0.0722}$ ($-4.0\%$), $\Delta x_{\rm reb}: 0.8089 \to \mathbf{0.8129\,\lambda}$ (**$+0.5\%$**). Thus all three amplitudes of the resistive rebound transition ($0.000 \to 0.119 \to 0.813\,\lambda$) are directly verified at `q768` ($\delta/\Delta x \ge 2.24$) to $<1.5\%$.
- **Sensitivity at HMHD $\Lambda=5$ (`q256`):** halving `ko4` ($0.03 \to 0.015$) shifts $E_R^{\rm pk}$ by $-0.3\%$ and $B_{m,\max}$ by $+0.3\%$; quadrupling $\eta_H$ shifts $E_R^{\rm pk}$ by $-1.0\%$ and $B_{m,\max}$ by $-9.0\%$; raising $m_i/m_e: 25\to 100$ shifts $E_R^{\rm pk}$ by $-5.7\%$ and $B_{m,\max}$ by $+0.6\%$ ($R_{\rm act}: 0.33\to 0.26$).

---

## 5. Out-of-Sample 4-ODE Validation, Baseline Comparisons, and Multi-Amplitude Test

Calibrated **only** on `['q256_hmhd_L2p5', 'q512_hmhd_L10', 'q512_res_S500']` (all `pert = 0.10`):
- **Mode A** (measured $R_{\rm act}$ for all runs, including resistive):
  $$\gamma_{\rm id} = 0.2867,\quad L_s = 0.9993,\quad c_p = 3.1757,\quad c_{di,\rm gap} = 0.9716,\quad c_{\rm damp} = 0.2308,\quad x_{\rm col} = 2.0223.$$
- **Mode A-SP** (measured $R_{\rm act}$ for Hall/10m; Sweet–Parker for resistive; also used in leakage-free Mode B with $R_{\rm blind}^{\rm hmhd}=0.326$):
  $$\gamma_{\rm id} = 0.2911,\quad L_s = 0.8882,\quad c_p = 3.7029,\quad c_{di,\rm gap} = 0.5347,\quad c_{\rm damp} = 0.2512,\quad x_{\rm col} = 2.0853.$$

### 5.1 Out-of-Sample RMSE vs Simple (`Ref-Base`) and Amplitude-Aware (`Ref-LinShift`) References

We compare against two leakage-free references constructed strictly from the three `pert = 0.10` training runs:
1. **`Ref-Base` (`pert`-blind):** interpolates `q256_hmhd_L2p5` and `q512_hmhd_L10` linearly in $\ln\Lambda$ for Hall test runs and copies `q512_res_S500` directly for resistive test runs.
2. **`Ref-LinShift` (amplitude-aware):** reduces identically to `Ref-Base` on `pert = 0.10`; for `pert != 0.10`, shifts $t_{\rm pk}$ and the interpolated/copied $\phi_{\rm base}(t)$ curve by $\Delta t_{\rm lin} = -\ln(\mathrm{pert}/0.10)/(\gamma_{\rm tr} t_A)$ with exact geometric flux scaling $\phi_0(\mathrm{pert})/\phi_0(0.10)$ while keeping $E_R^{\rm pk}$, $B_{m,\max}$, and $\Delta x_{\rm reb}$ at their `pert = 0.10` reference values. Because the Fadeev cosine perturbation is not a pure eigenmode, the displacement growth rate $\mathrm{d}\ln(\pi - x_{X,\rm sep}/2)/\mathrm{d}t$ measured on the three training runs decays during approach: $\gamma_{\rm early}[0.15\text{–}0.45\,t_A] = 0.2866$, $\gamma_{\rm full}[0.15\text{–}0.75\,t_A] = 0.2372$, $\gamma_{\rm mid}[0.30\text{–}0.70\,t_A] = 0.2205$, and $\gamma_{\rm late}[0.45\text{–}0.75\,t_A] = 0.1864$ (for reference, the Mode A 4-ODE's own damped linear growth rate is $\sigma_+ = (-c_{\rm damp}+\sqrt{c_{\rm damp}^2+4\gamma_{\rm id}^2})/2 = 0.1936$).

Boldface marks the lowest RMSE in each column on the primary test subsets.

| Test subset | Method | $t_{\rm pk}$ ($t_A$) | $\langle E_R\rangle_{1.0}$ | $B_{m,\max}$ ($B_0$) | $\Delta x_{\rm reb}$ ($\lambda$) | $\langle E_R\rangle_{1.5}$ | $E_R^{\rm pk}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| **`pert010_2`** (`q512_hmhd_L5`, `q1024_res_S1e3`; fixed `pert=0.10`) | Mode A (meas. $R_{\rm act}$ all) | 0.045 | 0.023 | **0.077** | **0.062** | 0.029 | 0.106 |
| | Mode A-SP (SP for res) | 0.054 | 0.024 | 0.080 | 0.157 | **0.018** | 0.089 |
| | Mode B (blind, no leakage) | 0.053 | 0.022 | 0.078 | 0.157 | **0.018** | 0.086 |
| | `Ref-Base` (= `Ref-LinShift`) | **0.029** | **0.019** | 0.097 | 0.259 | 0.025 | **0.054** |
| **`hall_pert010_1`** (`q512_hmhd_L5` alone; rebound untested) | Mode A | **0.004** | 0.021 | 0.030 | 0.000* | **0.0003** | 0.134 |
| | `Ref-Base` | 0.040 | **0.001** | **0.016** | 0.000* | 0.0185 | **0.037** |
| **`res_pert010_1`** (`q1024_res_S1e3` alone) | Mode A | 0.063 | 0.024 | **0.104** | **0.088** | 0.042 | 0.069 |
| | Mode A-SP / Mode B | 0.073 | **0.015** | 0.106 | 0.222 | **0.026** | **0.053** |
| | `Ref-Base` | **0.009** | 0.027 | 0.136 | 0.366 | 0.031 | 0.067 |
| **`clean3_best`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`, `q1024_res_S1e3`) | Mode A | 0.037 | 0.020 | **0.065** | **0.051** | 0.036 | 0.200 |
| | Mode A-SP | 0.045 | 0.020 | 0.066 | 0.128 | 0.031 | 0.182 |
| | Mode B | 0.044 | 0.019 | 0.068 | 0.128 | 0.029 | 0.171 |
| | `Ref-Base` (`pert`-blind) | 0.144 | 0.068 | 0.081 | 0.211 | **0.022** | **0.057** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | **0.025** | 0.020 | 0.081 | 0.211 | 0.024 | **0.057** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | 0.038 | **0.016** | 0.081 | 0.211 | 0.023 | **0.057** |
| **`hall_resolved_2`** (`q512_hmhd_L5`, `q256_hmhd_L5_p005`; rebound untested) | Mode A | **0.003** | 0.018 | 0.028 | 0.000* | 0.032 | 0.240 |
| | Mode A-SP | 0.019 | 0.022 | 0.030 | 0.000* | 0.033 | 0.220 |
| | Mode B | 0.015 | 0.021 | 0.035 | 0.000* | 0.030 | 0.206 |
| | `Ref-Base` (`pert`-blind) | 0.176 | 0.081 | **0.021** | 0.000* | **0.015** | **0.052** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.030 | 0.015 | **0.021** | 0.000* | 0.020 | **0.052** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | 0.046 | **0.001** | **0.021** | 0.000* | 0.017 | **0.052** |
| **`amp_all_7`** (all 7 changed-amplitude runs: 5 Hall + 2 Res) | Mode A | 0.085 | 0.016 | 0.119 | 0.308 | 0.020 | 0.234 |
| | Mode A-SP | 0.094 | 0.016 | 0.121 | 0.313 | 0.023 | 0.222 |
| | Mode B | 0.091 | 0.018 | 0.135 | 0.313 | 0.021 | 0.209 |
| | `Ref-Base` (`pert`-blind) | 0.415 | 0.090 | **0.093** | **0.265** | 0.054 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm early}=0.287$) | 0.173 | 0.024 | **0.093** | **0.265** | 0.043 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.124 | 0.015 | **0.093** | **0.265** | 0.031 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm mid}=0.220$) | 0.103 | 0.012 | **0.093** | **0.265** | 0.025 | **0.083** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | **0.056** | **0.010** | **0.093** | **0.265** | **0.011** | **0.083** |
| **`amp_hall_5`** (5 changed-amplitude Hall runs; rebound untested) | Mode A | 0.086 | 0.010 | 0.114 | 0.000* | 0.022 | 0.272 |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.132 | 0.015 | **0.082** | 0.000* | 0.035 | **0.093** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | **0.061** | **0.009** | **0.082** | 0.000* | **0.012** | **0.093** |
| **`amp_res_2`** (`q512_res_S500_p005`, `q512_res_S500_p020`) | Mode A | 0.083 | 0.025 | 0.131 | 0.577 | 0.013 | 0.081 |
| | `Ref-LinShift` ($\gamma_{\rm full}=0.237$) | 0.102 | 0.015 | **0.117** | **0.496** | 0.015 | **0.050** |
| | `Ref-LinShift` ($\gamma_{\rm late}=0.186$) | **0.039** | **0.011** | **0.117** | **0.496** | **0.008** | **0.050** |
| **`clean3_q512`** *(prior-round subset, `q512_res_S1e3`)* | Mode A (new train) | **0.034** | **0.020** | **0.069** | **0.044** | 0.034 | 0.199 |
| | Mode A-SP (orig. `q256_L10` train) | 0.040 | 0.022 | 0.055 | 0.079 | 0.032 | 0.194 |
| | `Ref-Base` (orig. train) | 0.144 | 0.067 | 0.086 | 0.174 | **0.020** | **0.053** |
| **`mhd_res_dedup_7`** *(incl. 4 grid-limited runs)* | Mode A (meas. $R_{\rm act}$ all) | **0.052** | **0.015** | 0.112 | **0.060** | 0.028 | 0.143 |
| | Mode A-SP (SP for res) | 0.061 | 0.015 | **0.106** | 0.089 | 0.028 | 0.142 |
| | Mode B (blind) | 0.087 | 0.073 | 0.236 | 0.086 | 0.047 | 0.236 |
| | `Ref-Base` (`pert`-blind) | 0.107 | 0.056 | 0.114 | 0.185 | **0.023** | **0.090** |
| **`tenm_6`** *(all 6 unseen 10-moment runs)* | Mode A (meas. $R_{\rm act}$ all) | 0.073 | 0.027 | 0.184 | 0.063 | 0.035 | 0.194 |
| | Mode A-SP | 0.072 | 0.035 | 0.181 | 0.035 | 0.037 | 0.186 |

*\*On Hall-only subsets, no run exhibits pre-merger rebound ($\Delta x_{\rm reb} = 0.00$), so pre-merger rebound is untested without the resistive runs.*

### 5.2 Per-Run Predictions (Mode A: Measured $R_{\rm act}$ for All Runs)

| Run | Split | $E_R^{\rm pk}$ (PDE/ODE) | $t_{\rm pk}$ | $\langle E_R\rangle_1$ | $\langle E_R\rangle_{1.5}$ | $B_{m,\max}$ | $\Delta x_{\rm reb}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `q256_hmhd_L2p5` | TR | 0.641 / 0.645 | 0.91 / 0.94 | 0.210 / 0.206 | 0.177 / 0.181 | 0.521 / 0.516 | 0.00 / 0.00 |
| `q256_hmhd_L2p5_p005` (`pert=0.05`) | TE | 0.539 / 0.695 | 1.21 / 1.25 | 0.080 / 0.079 | 0.194 / 0.204 | 0.494 / 0.518 | 0.00 / 0.00 |
| `q256_hmhd_L2p5_p020` (`pert=0.20`) | TE | 0.717 / 0.474 | 0.62 / 0.58 | 0.199 / 0.198 | 0.133 / 0.133 | 0.606 / 0.470 | 0.00 / 0.00 |
| `q256_hmhd_L5` | TE | 0.556 / 0.691 | 0.93 / 0.93 | 0.156 / 0.175 | 0.181 / 0.181 | 0.685 / 0.664 | 0.00 / 0.00 |
| `q512_hmhd_L5` | TE | 0.562 / 0.695 | 0.93 / 0.92 | 0.157 / 0.177 | 0.181 / 0.181 | 0.689 / 0.660 | 0.00 / 0.00 |
| `q256_hmhd_L5_p002` (`pert=0.02`) | TE | 0.373 / 0.806 | 1.78 / 1.60 | 0.009 / 0.018 | 0.041 / 0.056 | 0.595 / 0.691 | 0.00 / 0.00 |
| `q256_hmhd_L5_p005` (`pert=0.05`) | TE | 0.461 / 0.773 | 1.21 / 1.21 | 0.042 / 0.027 | 0.152 / 0.198 | 0.648 / 0.675 | 0.00 / 0.00 |
| `q512_hmhd_L5_p005` (`pert=0.05`) | TE | 0.466 / 0.777 | 1.21 / 1.21 | 0.042 / 0.028 | 0.152 / 0.198 | 0.649 / 0.671 | 0.00 / 0.00 |
| `q256_hmhd_L5_p020` (`pert=0.20`) | TE | 0.543 / 0.540 | 0.67 / 0.62 | 0.183 / 0.197 | 0.123 / 0.133 | 0.810 / 0.620 | 0.00 / 0.00 |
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
| `q512_res_S500_p005` (`pert=0.05`) | TE | 0.243 / 0.326 | 1.36 / 1.24 | 0.037 / 0.007 | 0.094 / 0.080 | 0.775 / 0.901 | **0.00 / 0.11** |
| `q768_res_S500_p005` (`pert=0.05`) | TE | 0.243 / 0.322 | 1.36 / 1.24 | 0.037 / 0.007 | 0.093 / 0.079 | 0.776 / 0.902 | **0.00 / 0.11** |
| `q512_res_S500_p020` (`pert=0.20`) | TE | 0.344 / 0.265 | 0.69 / 0.68 | 0.125 / 0.106 | 0.107 / 0.120 | 1.007 / 0.870 | **0.81 / 0.00** |
| `q768_res_S500_p020` (`pert=0.20`) | TE | 0.343 / 0.257 | 0.70 / 0.68 | 0.125 / 0.103 | 0.107 / 0.117 | 1.008 / 0.874 | **0.81 / 0.00** |
| `q512_res_S1e3` *(marginal)* | TE | 0.246 / 0.183 | 1.02 / 0.96 | 0.061 / 0.039 | 0.098 / 0.061 | 1.046 / 0.932 | **0.42 / 0.34** |
| **`q1024_res_S1e3`** | TE | 0.231 / 0.162 | 1.03 / 0.96 | 0.059 / 0.034 | 0.095 / 0.054 | 1.043 / 0.939 | **0.48 / 0.40** |
| `q512_res_S5e3` *(grid-lim.)* | TE | 0.250 / 0.155 | 1.03 / 0.96 | 0.041 / 0.033 | 0.082 / 0.052 | 1.150 / 0.941 | **0.44 / 0.41** |

### 5.3 Multi-Amplitude Scaling Test and Physical Failure Diagnosis

Evaluating the unchanged `pert = 0.10`-calibrated 4-ODE on the 7 changed-amplitude runs (`amp_all_7`) reveals three physical effects that were hidden by the single `q256_hmhd_L5_p005` test case:

1. **Why `q256_hmhd_L5_p005` ($+0.001\,t_A$ error) was a fortuitous cancellation:** Because the cosine perturbation $\delta A_y = -2\,\mathrm{pert}\,\cos(x/2)\cos(z/2)$ is not a pure ideal eigenmode, the logarithmic displacement growth rate $\mathrm{d}\ln(\pi - x_{X,\rm sep}/2)/\mathrm{d}t$ decays in time from $0.28\text{–}0.29$ ($t/t_A=0.2$) to $0.26$ ($0.4$) to $0.19$ ($0.6$) and relaxes to the true Fadeev linear eigenmode rate $\approx 0.13\text{–}0.14$ for $t/t_A \gtrsim 0.8$ (verified directly on `q256_hmhd_L5_p002`, where $g = 0.140 \to 0.135 \to 0.122$ across $t/t_A = 1.0\text{–}1.5$). The 4-ODE's constant damped linear growth rate $\sigma_+ = 0.1936$ happens to match the mean shift from `pert = 0.10` to `0.05` ($\ln 2/(0.286\times 4\pi) = 0.193$), but is too fast for small amplitude (`q256_hmhd_L5_p002`: Mode A $1.60$ vs PDE $1.78\,t_A$, error $-0.176\,t_A$; `q512_res_S500_p005`: $1.24$ vs $1.36\,t_A$, error $-0.117\,t_A$). Consequently, `Ref-LinShift` using the late pre-collision training rate $\gamma_{\rm late} = 0.1864$ (or even the 4-ODE's own $\sigma_+ = 0.1936$, giving $t_{\rm pk}$ RMSE $0.065$, $\langle E_R\rangle_{1.0}$ $0.009$, $\langle E_R\rangle_{1.5}$ $0.014$ on `amp_all_7`) outperforms the 4-ODE across all six metrics on `amp_all_7`.
2. **Opposite-sign amplitude trends in $B_{m,\max}$ and $E_R^{\rm pk}$, and exact excess magnetic energy mechanism:** Across all three PDE families, larger `pert` increases both $B_{m,\max}$ (`0.595 → 0.648 → 0.689 → 0.810` at $\Lambda=5$; `0.494 → 0.521 → 0.606` at $\Lambda=2.5$; `0.775 → 0.907 → 1.007` at $S_\lambda=500$) and $E_R^{\rm pk}$ (`0.373 → 0.461 → 0.562 → 0.543` at $\Lambda=5$; `0.539 → 0.641 → 0.717` at $\Lambda=2.5$; `0.243 → 0.297 → 0.344` at $S_\lambda=500$). Analytically, the cosine perturbation $\delta A_y = -2\,\mathrm{pert}\,\cos(x/2)\cos(z/2)$ is orthogonal to the symmetric Fadeev equilibrium and injects exact excess initial magnetic energy $\Delta E_{\rm mag}(0) = 2\pi^2\,\mathrm{pert}^2$ ($0.0079, 0.0493, 0.1974, 0.7896$ at `pert` $= 0.02, 0.05, 0.10, 0.20$; verified to 4 decimals in `E_mag_0`: $29.1428 \to 29.1843 \to 29.3323 \to 29.9245$), raising both $B_{m,0}$ ($0.453 \to 0.606\,B_0$) and pre-merger collision kinetic energy ($E_{\rm kin,pre}^{\rm pk}: 0.345 \to 0.647 \to 1.466$ at $S_\lambda=500$, $4.2\times$; $0.624 \to 0.693 \to 0.856 \to 1.558$ at $\Lambda=5$, $2.5\times$) and peak approach speed ($v_{\rm app}^{\rm pk}: 0.150 \to 0.216 \to 0.347$ at $S_\lambda=500$, $2.3\times$; $0.202 \to 0.206 \to 0.232 \to 0.363$ at $\Lambda=5$, $1.8\times$). The 4-ODE fixes $B_{\rm eq} = 0.470$ independent of `pert`, uses a 1D quasi-static potential $F_{\rm att}(x,\phi)$ without this $2\pi^2\,\mathrm{pert}^2$ excess drive (so smaller `pert` actually accelerates over a longer distance before $x_{\rm col}$), and depletes $(1 - \phi/\phi_0)$ faster when $\phi_0(\mathrm{pert})$ is smaller ($0.478$ vs $0.808$), producing the **opposite sign** in both $B_{m,\max}$ (`0.691 → 0.620` at $\Lambda=5$; `0.901 → 0.870` at $S_\lambda=500$) and $E_R^{\rm pk}$ (`0.806 → 0.540` at $\Lambda=5$; `0.326 → 0.265` at $S_\lambda=500$). Diagnostic ablations replacing $B_{\rm eq} \to B_{m,0}(\mathrm{pert})$, $v(0) \to 0$, and global $(B_m, n_m) \to (0.865\,B_m, 1.36)$ under the same 3-run `pert=0.10` fit still retain the wrong amplitude sign in $B_{m,\max}$ and resistive rebound (while the local upstream factor cuts `clean3_best` $E_R^{\rm pk}$ RMSE from $0.200$ to $0.141$, confirming the local-field diagnosis), showing that an explicit perturbation-energy / dynamic impact-compression term is structurally required.
3. **Opposite-sign resistive rebound dependence on `pert`:** In `q512_res_S500`, reducing `pert` from $0.10$ to $0.05$ lowers pileup ($0.907 \to 0.775\,B_0$) and **eliminates pre-merger rebound** ($0.118 \to 0.000\,\lambda$; verified at `q768_res_S500_p005`, $\delta/\Delta x = 2.24$, $\Delta x_{\rm reb} = 0.000\,\lambda$), whereas doubling `pert` to $0.20$ drives stronger impact pileup ($1.007\,B_0$) and a dramatic **$0.809\,\lambda$ pre-merger bounce** ($x_{X,\rm sep} = 1.149 \to 1.934\,\lambda$ across $t/t_A = 0.82\text{–}1.39$ at $\phi/\phi_0 = 0.46 \to 0.80$; verified to $0.5\%$ at `q768_res_S500_p020`, $\delta/\Delta x = 2.27$, $\Delta x_{\rm reb} = 0.813\,\lambda$). Because the 4-ODE predicts decreasing $B_{m,\max}$ with `pert`, it gets the exact opposite rebound trend ($0.106 \to 0.107 \to 0.000\,\lambda$). Substituting the higher-resolution checks (`q512_hmhd_L5_p005`, `q768_res_S500_p020`) into `amp_all_7` (`amp_all_7_hi`) shifts all RMSEs by $\le 0.0015$.

**Figures:**
- [coalescence_coupling.png](file://coalescence_coupling.png): (a) $B_m(t)$ PDE vs 4-ODE Mode A, (b) pileup compensation vs $\Lambda$ with open markers for grid-limited `q256` runs (including `q256_hmhd_L10`) and `q512` stars at $\Lambda=5,10$, (c) window-dependent slopes vs topological ceilings with consistent open markers for grid-limited `q256` runs, (d) $(\Lambda, R_{\rm fast})$ ODE rebound phase diagram (`pert=0.10`) with PDE runs overlaid.
- [convergence_and_bounce.png](file://convergence_and_bounce.png): (a) resolution convergence for HMHD $\Lambda=5,10$ (`q256` vs `q512`) and resistive $S_\lambda=10^3$ (`128 → 256 → 512 → 1024`), (b) separation & resistive bounce (`q512` and `q1024`) vs 10-moment stall, (c) multi-amplitude $E_R(t)$ sweep at $\Lambda=5$ (`pert = 0.02, 0.05, 0.10, 0.20`, PDE vs 4-ODE), (d) $E_{\rm kin}$ vs $\Delta E_{\rm th}$ partition in HMHD vs 10-moment.
- [amplitude_scaling.png](file://amplitude_scaling.png): (a) $t_{\rm pk}(\mathrm{pert})$ PDE vs 4-ODE vs `Ref-LinShift` across $\Lambda=5, 2.5$ and $S_\lambda=500$, (b–c) opposite-sign $B_{m,\max}(\mathrm{pert})$ and $E_R^{\rm pk}(\mathrm{pert})$ trends in PDE vs 4-ODE, (d) resistive $S_\lambda=500$ separation $x_{X,\rm sep}(t)$ across `pert = 0.05, 0.10, 0.20` showing rebound growing $0.00 \to 0.12 \to 0.81\,\lambda$ in PDE while dropping $0.11 \to 0.11 \to 0.00\,\lambda$ in 4-ODE.

---

## 6. Weakest Step, Scope, and What Remains Open

- **Baseline limitations on both fixed-amplitude and changed-amplitude tests:** On fixed `pert = 0.10` (`pert010_2 = [q512_hmhd_L5, q1024_res_S1e3]`), the simple reference `Ref-Base` beats Mode A on $t_{\rm pk}$ (`0.029` vs `0.045`), $\langle E_R\rangle_{1.0}$ (`0.019` vs `0.023`), $E_R^{\rm pk}$ (`0.054` vs `0.106`), and $\langle E_R\rangle_{1.5}$ (`0.025` vs `0.029`, while Mode A-SP/B achieve `0.018`); Mode A wins on fixed `pert = 0.10` only on $B_{m,\max}$ (`0.077` vs `0.097`) and resistive rebound (`0.062` vs `0.259`) via `q1024_res_S1e3` (and on `q512_hmhd_L5` alone in $t_{\rm pk}$ `0.004` vs `0.040` and $\langle E_R\rangle_{1.5}$ `0.0003` vs `0.0185`). On `clean3_best` and `hall_resolved_2`, the apparent gain over `Ref-Base` in $t_{\rm pk}$ and $\langle E_R\rangle_{1.0}$ comes from `q256_hmhd_L5_p005`, whose amplitude `Ref-Base` omits; against an amplitude-aware linear-shift reference (`Ref-LinShift`), the 4-ODE loses across all six metrics on the 7 changed-amplitude runs when `Ref-LinShift` uses the late pre-collision training growth rate $\gamma_{\rm late} = 0.186$, and predicts the wrong sign for amplitude trends in $B_{m,\max}$, $E_R^{\rm pk}$, and resistive rebound (§5.3).
- **Peak-rate ($E_R^{\rm pk}$) overshoot mechanism:** Physically, the ODE evaluates $\mathrm{d}\phi/\mathrm{d}t = R_{\rm eff} B_m^2/\sqrt{n_m}$ using the **global** peak pileup field $B_m$ and a fixed post-collision density $n_m = 1.14$, whereas the exact PDE identity uses the smaller local upstream field $B_{m,\rm up} \approx 0.78\text{–}0.83\,B_m$ and higher X-point density $n_X$ (`1.34` in `q512_hmhd_L5`, rising to `1.56` in `q256_hmhd_L5_p005`); combined with larger $\phi_0$ and fixed $B_{\rm eq}=0.470$ at smaller `pert`, this inflates ODE $E_R^{\rm pk}$ and drives reconnection to complete too early.
- **Missing ion pressure-tensor heating & non-identifiability:** The 4-ODE takes $R_{\rm act}$ as input (Mode A) or relies on a closure formula (Mode A-SP / Mode B) and omits the **nongyrotropic ion pressure-tensor heating** term that lowers $E_{\rm kin}$ by $2.1\text{–}5.6\times$ ($\Lambda=2.5\text{–}10$; $1.65\times$ at $\Lambda=20$) and caps $B_{m,\max}$ in 10-moment simulations; Mode A $B_{m,\max}$ RMSE degrades from $0.065$ (`clean3_best`) to $0.184$ (`tenm_6`). Moreover, fitting 6 scalars on 3 runs is **non-identifiable**: swapping the training set to `['q512_hmhd_L5', 'q512_hmhd_L10', 'q1024_res_S1e3']` shifts $\theta_{\rm ModeA}$ to `[0.191, 0.300, 5.734, 2.410, 0.029, 2.282]` ($c_{\rm damp}$ drops $8\times$, $c_{di,\rm gap}$ approaches its upper bound $2.50$, $L_s$ drops $3.3\times$), with held-out RMSE on `['q256_hmhd_L2p5', 'q256_hmhd_L5_p005', 'q512_res_S500']` of `ER_pk=0.150, t_pk=0.050, <ER>_1=0.022, <ER>_1.5=0.019, Bm=0.049, reb=0.068`. The ODE rebound boundary at $R_{\rm fast}=0.08$ depends sensitively on $c_{\rm damp}$ ($\Delta x_{\rm reb}=0.00\text{–}0.44\,\lambda$ across $c_{\rm damp}=0.40\text{–}0.05$).
- **Resolution caveats:** `q256_hmhd_L10` ($\delta/\Delta x=1.07$), `q256_hmhd_L15/L20/L40`, `q256_tenm_L10/L20`, and `q512_res_S5e3` ($\delta/\Delta x=1.09$) are grid-limited. While `q512_res_S500` is directly verified against `q768_res_S500` ($\delta/\Delta x=2.25$, within $0.3\%$ in $E_R^{\rm pk}$ and $1.4\%$ in rebound), `q512_hmhd_L10` ($\delta/\Delta x=1.30$) remains below $\delta/\Delta x = 2$, and `q1024_res_S1e3` ($\delta/\Delta x=2.18$) still shows a residual $6\%$ ($E_R^{\rm pk}$) / $15\%$ (rebound) shift from `q512_res_S1e3`. At fixed `pert=0.10`, rebound testing rests on `q1024_res_S1e3` because neither Hall test run rebounds (`q512_res_S500_p005` and `q512_res_S500_p020` add two changed-amplitude resistive rebound tests). `q256_tenm_L2p5*` NaN late post-merger ($t/t_A = 1.76, 2.03$).
- **Minor `coal2d.cpp` notes:** Lines `513/606` multiply the $O(m_e/m_i)$ $\partial_t u_i$ inertia term by an extra $1/\rho$ (and line `496` omits $-(d_e^2\Lambda)\,\mathbf{u}_e\cdot\nabla u_{iy}$); exact at $\rho=1$ (whistler unit tests), scaling that small $O(0.04)$ term by $\sim 0.4\text{–}0.9\times$ in Fadeev runs. Lines `891–894` floor `rho`/`pe` only (not `Pxx,Pyy,Pzz`), explaining `tenm_L2p5*` late NaNs (`p_min=-0.0031/-0.0043`, no abort guard). CLI args for the legacy `128×64` reference runs (`q_hmhd_L5_128`) are not stored in CSV headers.
- **What remains open for a full resolution of PC-001308:**
  1. Direct validation against **fully kinetic PIC** island-coalescence simulations across $\Lambda \in [5, 50]$ (to measure kinetic $R_{\rm loc}(t)$ and test the bounce boundary at $R_{\rm fast}\approx 0.08\text{–}0.10$ directly).
  2. Modeling local $B_{m,\rm up}/B_m$, $n_X$ compression, and initial-perturbation / impact-kinetic-energy coupling in $B_m$ and momentum balance (to fix the $E_R^{\rm pk}$ overshoot and wrong-sign amplitude trends in $B_{m,\max}$, $E_R^{\rm pk}$, and resistive rebound), plus adding an explicit **ion pressure-anisotropy / viscous heating** state (to remove the $0.18\,B_0$ pileup overestimate in 10-moment).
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

# 3. Example PDE runs (quarter-domain symmetry, <=2 cores; S_lam = 1/eta, eta_H = 2e-3/Lambda^3)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q512_hmhd_L5.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 10 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 2e-6 --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q512_hmhd_L10.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 1024 --nz 512 --Lambda 0 --eta 1e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --t_end_tA 2.5 --csv data/runs/q1024_res_S1e3.csv

# 4. Changed-amplitude PDE runs (pert in {0.02, 0.05, 0.20})
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 256 --nz 128 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --pert 0.02 --t_end_tA 2.5 --csv data/runs/q256_hmhd_L5_p002.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 256 --nz 128 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --pert 0.20 --t_end_tA 2.5 --csv data/runs/q256_hmhd_L5_p020.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 256 --nz 128 --Lambda 2.5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.28e-4 --nu 1e-3 --ko4 0.03 --pert 0.05 --t_end_tA 2.5 --csv data/runs/q256_hmhd_L2p5_p005.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 256 --nz 128 --Lambda 2.5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.28e-4 --nu 1e-3 --ko4 0.03 --pert 0.20 --t_end_tA 2.5 --csv data/runs/q256_hmhd_L2p5_p020.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 0 --eta 2e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --pert 0.05 --t_end_tA 2.5 --csv data/runs/q512_res_S500_p005.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 0 --eta 2e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --pert 0.20 --t_end_tA 2.5 --csv data/runs/q512_res_S500_p020.csv
# High-resolution checks of pert=0.05 (Lambda=5, S=500) and pert=0.20 (S=500)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 512 --nz 256 --Lambda 5 --mime 25 --ten_moment 0 \
  --eta 1e-5 --eta_H 1.6e-5 --nu 1e-3 --ko4 0.03 --pert 0.05 --t_end_tA 2.5 --csv data/runs/q512_hmhd_L5_p005.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 \
  ./coal2d --quarter 1 --nx 768 --nz 384 --Lambda 0 --eta 2e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --pert 0.05 --t_end_tA 2.5 --csv data/runs/q768_res_S500_p005.csv
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  ./coal2d --quarter 1 --nx 768 --nz 384 --Lambda 0 --eta 2e-3 --eta_H 0 \
  --nu 1e-3 --ko4 0.03 --pert 0.20 --t_end_tA 2.5 --csv data/runs/q768_res_S500_p020.csv

# 5. Reproduce all ODE modes, baseline comparisons, master_table.csv, results_summary.json, and all figures
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/validate_ode.py
```

Staged files:
- `README.md`, `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`
- `code/coal2d.cpp`, `code/coupled_ode.py`, `code/validate_ode.py`
- `data/master_table.csv`, `data/runs/*.csv` (all quarter-domain `q*` + 5 reference full-domain `128x64` CSVs)
- `results_summary.json`
- `coalescence_coupling.png`, `convergence_and_bounce.png`, `amplitude_scaling.png`
