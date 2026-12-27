# PC-007487 — Latent-Heat Feedback on Vortex- and Strain-Mediated Cloud-Droplet Collisions

**Verdict:** `partial` (rigorous paired 3D DNS up to $160^3$ at moderate decaying $\mathrm{Re}_\lambda$ — initially $50\text{–}57$ in $128^3$ decaying to $30.5\text{–}37.2$ at $t=12\tau_{\eta,0}$ and $25.9\text{–}30.3$ at $t=20\tau_{\eta,0}$, and initially $40.7$ decaying to $27.7\text{–}28.5$ at $t=12\tau_{\eta,0}$ in $160^3$ — isolating airflow feedback from condensational droplet growth under hydrostatic Boussinesq buoyancy; high-$\mathrm{Re}_\lambda$ sustained forcing and zero-gravity low-Mach non-hydrostatic baroclinic torque remain open).

## 1. Executive Summary

Using a custom, validated tri-periodic pseudo-spectral 3D Boussinesq DNS coupled to Lagrangian inertial droplets and continuous first-touch ghost-collision detection ([cloud_dns.c](code/cloud_dns.c)), we compare paired decaying turbulence simulations initiated from identical pre-equilibrated velocity and droplet states with latent-heat buoyancy feedback **ON** vs. **OFF** (`OFF_air`, retaining identical thermodynamic growth equations), alongside `OFF_noLH` ($L_v = 0$ in $\theta$), `FIXED_R` ($r \equiv 1$, feedback OFF), `ON_fixed_r_Ri3` ($r \equiv 1$, feedback ON), and `ON_moist_Ri3` (adding vapor buoyancy and liquid-water drag).

Within the simulated regime ($N \le 160^3$, decaying $\mathrm{Re}_\lambda$ — initially $50\text{–}57$ decaying to $25.9\text{–}37.2$ in $128^3$, and $40.7 \to 27.7\text{–}28.5$ in $160^3$ — zero external velocity forcing, $\mathbf{g}_p = 0$ primary with $\mathrm{Sv} = 0.5$ sensitivity check, $\mathrm{Da}_0 = 0.2$, $\mathrm{St}_0 = 0.6$ primary with $\mathrm{St}_0 \in \{0.25, 1.0\}$ checks), our findings are:

1. **Cold-core / warm-halo mechanism.** Centrifugal vortex evacuation depletes droplets from rotation-dominated cores ($Q > 0$), concentrating condensation and latent heating in surrounding strain-dominated zones ($Q < 0$) in both `OFF_air` and `ON`. Across three consecutive $128^3$ stationary HIT snapshots (`s1`, `s2`, `s3`, spaced by $20\,\tau_\eta \approx 1\,E/\varepsilon$ along a single `seed=201` forced spin-up) at $\mathrm{Ri}_{\eta,0} = 3$, peak-$\theta_{\mathrm{rms}}$ conditional perturbations are larger in `OFF_air` ($\langle\theta'\mid Q>0\rangle \in [-0.076, -0.062]$, $\langle\theta'\mid Q<0\rangle \in [+0.045, +0.051]$) than in `ON_Ri3` ($[-0.062, -0.050]$, $[+0.037, +0.044]$), because buoyancy feedback partially mixes the contrast while converting it into peak buoyancy/baroclinic enstrophy production $\mathcal{P}_{\mathrm{baro}}/\langle\omega_i S_{ij}\omega_j\rangle = 0.413 \pm 0.015$ (3-snapshot mean $\pm$ SE; $0.0005$ at $\mathrm{Ri}_{\eta,0}=0.04$ up to $0.958$ at $\mathrm{Ri}_{\eta,0}=6$). Minimum $\mathrm{corr}(\theta', Q) \in [-0.304, -0.289]$ in both flows.
2. **Non-monotonic collision-rate response and weak cloud-core effect.** On `p128_s1` (full run $t \in [0, 20\,\tau_{\eta,0}]$ directly from bundled `*_coll.txt`/`*_ts.csv`, with matched $[0, 12\,\tau_{\eta,0}]$ verified from bundled event files for `OFF_air`, `ON_Ri3`, and full-run $[0,12]$ `ON_Ri6`, and reproducible for all remaining points via `code/regenerate_data.sh`):
   - At typical warm-cloud-core strength ($\mathrm{Ri}_{\eta,0} = 0.04$), all bulk changes relative to `OFF_air` are below $1\%$ over the full $[0,20]$ run ($N$: $+0.01\%$, $K/\Gamma_{\mathrm{ST}}$: $-0.02\%$, $f(Q>0)$: $+0.38\%$, $f(Q<-0.3)$: $-0.20\%$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$: $+0.53\%$, $E_{12}$: $+0.06\%$, $\varepsilon_{12}$: $+0.10\%$).
   - At intermediate $\mathrm{Ri}_{\eta,0} \in \{0.3, 1.0\}$, the normalized kernel $K/\Gamma_{\mathrm{ST}}$ dips slightly ($-0.54\%$ and $-1.23\%$ vs. `OFF_air`) while $f(Q<-0.3)$ decreases ($-0.83\%$ and $-3.80\%$ over $[0,20]$) and $E_{12}$ increases ($+0.77\%$, $+5.50\%$).
   - At strong cloud-edge / high-buoyancy strength ($\mathrm{Ri}_{\eta,0} \in \{3.0, 6.0\}$), energetic amplification reverses the kernel trend: $K/\Gamma_{\mathrm{ST}}$ (full run; note `ON_Ri6` runs over $[0,12]$ vs. `OFF_air` full $[0,20]$) rises $+3.52\%$ and $+10.05\%$, matched $N_{[0,12]}$ rises $+17.40\%$ and $+55.53\%$, and $\varepsilon_{12}$ rises $+80.82\%$ and $+269.66\%$, while strain-conditioned collision share $f(Q<-0.3)$ falls monotonically across the sweep ($0.460 \to 0.459 \to 0.456 \to 0.443 \to 0.419$ on $[0,20]$, and $0.465 \to 0.418 \to 0.377$ on $[0,12]$ for $\mathrm{Ri}_{\eta,0} = 0, 3, 6$).
3. **3-snapshot $128^3$ replication ($\mathrm{Ri}_{\eta,0}=3$, $t \in [0, 20\,\tau_{\eta,0}]$, `ON_Ri3` vs. `OFF_air`).** All three snapshots (`s1`–`s3`) share the same sign across the primary shifts: $N$ $+32.38 \pm 4.45\%$, $K/\Gamma_{\mathrm{ST}}$ $+4.98 \pm 1.96\%$, $f(Q>0)$ $+26.20 \pm 4.29\%$, $f(Q<-0.3)$ $-5.34 \pm 2.27\%$, $\langle Q\rangle_{\mathrm{coll}}$ $-6.09 \pm 1.14\%$ (less negative, i.e., shifted toward rotation), $\langle\Delta v_\parallel/v_\eta\rangle_{\mathrm{all}}$ $+28.25 \pm 5.83\%$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ $+24.99 \pm 3.58\%$, tail fraction $P(\Delta v_\parallel/v_\eta > 2 \mid Q<-0.3)$ $+52.00 \pm 12.14\%$, recent vortex-ejection share ($t_{\mathrm{strain}} \le 3\tau_\eta(t)$) $+19.67 \pm 2.38\%$ ($t_{\mathrm{strain}} \le \tau_\eta(t)$: $+39.31 \pm 8.59\%$), $E_{\mathrm{end}}$ $+56.38 \pm 4.64\%$, and $\varepsilon_{\mathrm{end}}$ $+115.63 \pm 13.86\%$.
4. **Key confounding separation ($\mathrm{St}_{\mathrm{eff}}$ vs. topology).** Because latent heating boosts $\varepsilon(t)$ and shrinks $\tau_\eta(t)$, effective Stokes number $\mathrm{St}_{\mathrm{eff}} = \mathrm{St}_0 (\tau_{\eta,0}/\tau_\eta(t))\langle\hat{r}^2\rangle$ rises by $+23.27 \pm 1.97\%$ in `ON_Ri3`. In pooled 3-snapshot bins matched on $\mathrm{St}_{\mathrm{eff}}$ (`[0.52, 0.60)` and `[0.60, 0.68)`), the raw $+24.99\%$ rise in strain-zone approach speed $\langle\Delta v_\parallel/v_\eta(t)\rangle_{Q<-0.3}$ collapses to $-1.29\%$ (KS $p = 0.394$) and $-0.84\%$ (KS $p = 0.856$), indicating it is predominantly driven by energetic amplification raising $\mathrm{St}_{\mathrm{eff}}$. By contrast, the **topological shift toward vortical collisions** ($f(Q>0)$: $+19.18\%$ and $+23.11\%$) and **elevated recent-ejection share** ($+37.63\%$ and $+4.76\%$) persist in those matched-$\mathrm{St}_{\mathrm{eff}}$ bins.
5. **Four-way separation (`p128_s1`, $[0,12]$ vs. `FIXED_R`, directly verified from bundled event files).** Isolating pure airflow feedback at frozen droplet radius (`ON_fixed_r_Ri3` vs. `FIXED_R`) gives $N$ $+17.58\%$, $K/\Gamma_{\mathrm{ST}}$ $+3.50\%$, $f(Q>0)$ $+21.81\%$, $f(Q<-0.3)$ $-7.58\%$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ $+14.12\%$, and $t_{\mathrm{strain}} \le 3\tau_\eta(t)$ $+18.02\%$. Pure growth without feedback (`OFF_air` vs. `FIXED_R`) increases $N$ $+10.07\%$, $K/\Gamma_{\mathrm{ST}}$ $+3.45\%$, and $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ $+8.20\%$, while barely shifting $f(Q>0)$ ($-0.65\%$) or $f(Q<-0.3)$ ($+0.98\%$). Omitting thermal damping (`OFF_noLH` vs. `OFF_air`) doubles radial growth ($\hat{r}_{12} = 1.07217$ vs. $1.03697$) and adds $+7.79\%$ collisions, confirming `OFF_air` is required as the paired control. Adding vapor buoyancy and liquid drag (`ON_moist_Ri3`, verified over full $[0,20]$ from bundled `*_coll.txt`/`*_ts.csv` vs. `OFF_air`) preserves the sign of the topological shift ($f(Q>0)$ $+17.39\%$, $f(Q<-0.3)$ $-10.34\%$) while attenuating energy amplification ($E_{12}$ $+23.36\%$ vs. $+38.18\%$, $E_{20}$ $+32.30\%$ vs. $+52.26\%$) and dipping $K/\Gamma_{\mathrm{ST}}$ to $-3.73\%$ vs. `OFF_air`.
6. **Convergence including $160^3$ ($k_{\max}\eta \ge 2.18$).** A one-size-beyond fixed-$\nu=0.0110$ pair at $N = 160^3$ ($t \in [0, 12\,\tau_{\eta,0}]$) agrees closely with `128^3 s1` $[0,12]$: $N$ $+18.73\%$ (vs. $+17.40\%$), $K/\Gamma_{\mathrm{ST}}$ $+3.41\%$ (vs. $+3.52\%$), $f(Q>0)$ $+29.07\%$ (vs. $+22.87\%$), $f(Q<-0.3)$ $-4.97\%$ (vs. $-10.13\%$), $\langle Q\rangle_{\mathrm{coll}}$ $-5.93\%$ (vs. $-8.26\%$), $E_{12}$ $+37.07\%$ (vs. $+38.18\%$), and $\varepsilon_{12}$ $+77.48\%$ (vs. $+80.82\%$).

---

## 2. Literature Context & Exact Gap

| Reference | Status | Relevant Content & Why PC-007487 Remains Open |
|---|---|---|
| Picardo, Agasthya, Govindarajan & Ray (2019), *Phys. Rev. Fluids* 4, 032601(R), [`arXiv:1810.10285v2`](https://arxiv.org/abs/1810.10285) | Opened full PDF (10 pp.) | 3D DNS ($512^3$, $\mathrm{Re}_\lambda=196$, check at $69$), dry inertial particles, $Q=(R^2-S^2)/2$ conditioning, worm-roll backtracking over $3\tau_\eta$, no gravity, no phase change. Explicitly leaves latent-heat feedback on collision structures for future work (p. 7). |
| Li et al. (2020), *J. Atmos. Sci.*, [`arXiv:1807.11859v7`](https://arxiv.org/abs/1807.11859) | Opened full PDF (17 pp.) | 3D DNS ($128^3\text{–}512^3$) with stochastic forcing, condensation, latent heat, buoyancy, and superparticle collisions. Sec. 3.1 states that *"the enhanced $B$ does not affect the flow field since the random forcing overwhelms the buoyancy force."* Does not condition collisions on $Q$ or vortex ejection. |
| Saito & Gotoh (2018), *New J. Phys.* 20, 023001, [`doi:10.1088/1367-2630/aaa229`](https://doi.org/10.1088/1367-2630/aaa229) | Opened full HTML | 3D DNS ($512^3$, $\mathrm{Re}_\lambda=104\text{–}167$) of ascending parcel with latent heat and Hall coalescence. No paired ON/OFF fixed-growth control and no $Q$-conditioned collision analysis. |
| Liao (2026), [`arXiv:2610.18255v1`](https://arxiv.org/abs/2610.18255) | Opened full PDF | 2D homogeneous thermal convection ($128^2$), one-way coupled (uniform $q_v$, zero latent-heat feedback, zero baroclinic torque), neglects droplet collisions. |
| Makwana, Kumar, Sethuraman & Govindarajan (2025), *GRL* 52(22), e2025GL117378, [`doi:10.1029/2025gl117378`](https://doi.org/10.1029/2025gl117378) | **Blocked** (Wiley Cloudflare challenge; Zenodo `17293981` HTTP 403; not opened or bypassed) | Not quoted for equations or figures; per search metadata and problem statement, studies decaying 3D cloud turbulence with/without condensation and baroclinic vorticity generation, reserving collision–coalescence for later work. |
| Ravichandran et al. (2021), [`arXiv:2102.10401`](https://arxiv.org/abs/2102.10401) | Opened full PDF | Survey reviewing droplet-vortex dynamics and citing Ravichandran & Govindarajan (2017, *JFM* 832, 745–776; search-only) on 2D vortex-dipole collapse with phase change. |

No opened paper or preprint up to December 2026 reports paired 3D DNS with zero/weak forcing separating latent-heat airflow feedback from condensational growth and measuring $Q$-conditioned collision rates, approach-speed PDFs, and Lagrangian vortex-ejection histories. Additional classic background references (search/metadata summary only, not opened directly): Vaillancourt, Yau, Bartello & Grabowski (2002, *J. Atmos. Sci.* 59(21), 3421–3435, turbulence/clustering/condensational growth); Kumar, Schumacher & Shaw (2014, *J. Atmos. Sci.* 71(7), 2564–2580, Lagrangian mixing and phase change at cloud–clear-air interfaces); Chen, Yau & Bartello (2018, *J. Atmos. Sci.* 75(1), 203–217, turbulence effects on droplet collision efficiency and size broadening).

---

## 3. Governing Equations & Physical Choices

### 3.1 Explicit Problem Choices (Kept Identical Across Each Pair)
- **Turbulence sustenance:** **Zero external velocity forcing** during all paired phase-change runs (decaying 3D HIT launched from pre-equilibrated statistically stationary dry turbulence snapshots with pre-equilibrated droplets), ensuring external forcing cannot swamp buoyancy/latent-heat density perturbations.
- **Gravity on droplets vs. air:** **Fluid buoyancy ON** along $\mathbf{e}_z$ (hydrostatic buoyancy/baroclinic torque $-g\beta\nabla T'\times\mathbf{e}_z$, which exceeds non-hydrostatic $\rho^{-2}\nabla\rho\times\nabla p$ by $g/a_\eta \sim 10\text{–}100\times$ in warm clouds). **Droplet gravitational settling OFF** ($\mathbf{g}_p = 0$) in the primary suite to match Picardo et al. (2019), supplemented by a paired settling check at $\mathrm{Sv} = v_g/u_{\eta,0} = 0.5$ (`extra96/sv05_*`).
- **Collision criterion:** Continuous sub-step quadratic root finder for exact first surface touch $|\mathbf{x}_i(t) - \mathbf{x}_j(t)| = r_i^{\mathrm{coll}}(t) + r_j^{\mathrm{coll}}(t)$ of ghost-colliding droplets (cell-linked list, no double counting). Primary radius $a_0 = 0.15\,\eta_0$ ($\approx \eta_0/6.7$), checked against dilute $a_0 = 0.10\,\eta_0$.

### 3.2 Dimensionless Boussinesq System ([cloud_dns.c](code/cloud_dns.c))
On $[0, 2\pi]^3$ with 2/3-dealiased pseudo-spectral discretization and integrating-factor 2nd-order Adams–Bashforth time-stepping (`--ab2 1`, IF-AB2, used in all spin-up and production runs; an integrating-factor RK2 branch `--ab2 0` is also implemented and validated):
$$\nabla\cdot\mathbf{u} = 0, \qquad \partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p + \nu\nabla^2\mathbf{u} + B\,\mathbf{e}_z,$$
$$\partial_t\theta + (\mathbf{u}\cdot\nabla)\theta = \kappa\nabla^2\theta + C_d, \qquad \partial_t q_v + (\mathbf{u}\cdot\nabla)q_v = D_v\nabla^2 q_v - C_d,$$
where $\kappa = \nu/\mathrm{Pr}$ ($\mathrm{Pr}=0.71$), $D_v = \nu/\mathrm{Sc}$ ($\mathrm{Sc}=0.59$), and normalized supersaturation is $s = \chi_q q_v - \chi_T \theta$. For warm-cloud constants ($T_0 = 293\,\mathrm{K}$, $q_{vs} = 0.015$, $L_v = 2.5\times 10^6\,\mathrm{J\,kg^{-1}}$, $c_p = 1005\,\mathrm{J\,kg^{-1}\,K^{-1}}$, $R_v = 461.5\,\mathrm{J\,kg^{-1}\,K^{-1}}$), $\gamma_s = L_v^2 q_{vs}/(c_p R_v T_0^2) = 2.3545$, giving exact $\chi_T = \gamma_s/(1+\gamma_s) = 0.701893$ and $\chi_q = 1/(1+\gamma_s) = 0.298107$. (`cloud_dns.c` uses the rounded constants `chi_T = 0.701812`, `chi_q = 0.298188`, a $8.1\times 10^{-5}$ difference; initial uniform $s_0 = 1$ gives $q_{v,0} = 1/\chi_q = 3.353589$.)

The dimensionless buoyancy acceleration is $B = B_0(\theta - \langle\theta\rangle)$ with $B_0 = \mathrm{Ri}_{\eta,0}\,u_{\eta,0}/\tau_{\eta,0}$ in pure latent-heat modes (`mode = 0, 4`), and
$$B = B_0\left[(\theta - \langle\theta\rangle) + 0.0716\,(q_v - \langle q_v\rangle) - 0.1178\,(q_l - \langle q_l\rangle)\right]$$
when `--moist_buoy 1` is enabled (matching $0.608\,q_{vs}/(L_v q_{vs}/c_p T_0) = 0.0716$ and $q_{vs}/(L_v q_{vs}/c_p T_0) = 0.1178$ for $\Delta T/T_0 = L_v q_{vs}/(c_p T_0) = 0.12735$). Note on diagnostics: in `ON_moist_Ri3`, `rhs_u` applies the full expression including $-0.1178\,q_l$, whereas the logged `Pi_B` column includes $\theta + 0.0716\,q_v$ only and `baro_prod` includes $\theta$ only; both are therefore interpreted as thermal-component diagnostics in that single control run.

Droplets ($N_p = 10^5$ in $128^3/160^3$; $8\times 10^4$ in $96^3$) obey exponential-integrator Stokes drag with normalized radius $\hat{r}_p = r_p/r_0$:
$$\frac{d\mathbf{x}_p}{dt} = \mathbf{v}_p, \qquad \frac{d\mathbf{v}_p}{dt} = \frac{\mathbf{u}(\mathbf{x}_p,t) - \mathbf{v}_p}{\tau_{p,0}\hat{r}_p^2} - \mathrm{Sv}\,u_{\eta,0}\,\mathbf{e}_z, \qquad \frac{d(\hat{r}_p^2)}{dt} = \frac{\Gamma_r}{\tau_{\eta,0}} s(\mathbf{x}_p, t),$$
with $\Gamma_r = 2 G s_0 \tau_{\eta,0} / r_0^2 = 0.02$, $\mathrm{Da}_0 = 0.2$, and conservative cloud-in-cell (CIC) deposition of $C_d$ followed by a physical Gaussian filter of width $\sigma_f = 1.5\,\eta_0$ (checked against $0.75\,\eta_0$). Note that the `mode` flags cleanly define the controls:
- `mode=0` (`ON`): buoyancy ON, $+(L_v/c_p)C_d$ ON, droplet growth ON.
- `mode=1` (`OFF_air`): buoyancy OFF ($B_0=0$), thermal equation identical to `ON`, droplet growth ON.
- `mode=2` (`OFF_noLH`): buoyancy OFF, thermal coupling omitted in $s = \chi_q q_v$, droplet growth ON.
- `mode=3` (`FIXED_R`): buoyancy OFF, scalars off, $\hat{r}_p \equiv 1$.
- `mode=4` (`ON_fixed_r_Ri3`): buoyancy ON, scalars/latent heating evolve identically to `ON`, droplet radius frozen at $\hat{r}_p \equiv 1$ in drag and collision radius.

Velocity gradients are computed by 4th-order centered finite differences interpolated to droplet locations (trilinear primary, cubic Catmull–Rom sensitivity check), normalized by instantaneous $\tau_\eta(t)$ to form $A = \tau_\eta\nabla\mathbf{u}$ and second invariant $Q = (R^2 - S^2)/2$, with rotation $Q > 0$ (strong $Q > +0.3$) and strain $Q < 0$ (strong $Q < -0.3$). Particle $Q$ histories are sampled every $\tau_{\eta,0}/6$ and backtracked over $3\tau_\eta$ to measure $(t_{\mathrm{strain}}, Q_{\mathrm{vortex}}, Q_{\mathrm{col}}, \Delta v_\parallel)$.

### 3.3 Mapping $\mathrm{Ri}_{\eta,0}$ and $\mathrm{Da}_0$ to Warm Clouds
For $\nu = 1.5\times 10^{-5}\,\mathrm{m^2/s}$, $\rho_a = 1.2\,\mathrm{kg/m^3}$, $\rho_l = 1000\,\mathrm{kg/m^3}$, $G = 1.17\times 10^{-10}\,\mathrm{m^2/s}$, $n = 2.5\times 10^8\,\mathrm{m^{-3}}$, $r_0 = 10\,\mu\mathrm{m}$, $q_{vs} = 0.015$, $T_0 = 293\,\mathrm{K}$, the phase-relaxation time is $\tau_s = 1.460\,\mathrm{s}$:

| Cloud Regime ($\varepsilon$, $\mathrm{m^2/s^3}$) | $\eta$ (mm) | $\tau_\eta$ (s) | $a_\eta$ ($\mathrm{m/s^2}$) | $\mathrm{Da}=\tau_\eta/\tau_s$ | $\mathrm{Ri}_\eta$ ($s_0=1\%$, $\Delta T=0.11\,\mathrm{K}$) | $\mathrm{Ri}_\eta$ ($1\,\mathrm{g/kg}$, $\Delta T=2.49\,\mathrm{K}$) | $\mathrm{Ri}_\eta$ ($\Delta T=5\,\mathrm{K}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $10^{-3}$ (weak cumulus) | 1.36 | 0.122 | 0.090 | 0.084 | 0.0412 | 0.922 | 1.853 |
| $10^{-2}$ (moderate core) | 0.76 | 0.039 | 0.508 | 0.027 | 0.0073 | 0.164 | 0.329 |
| $4\times 10^{-2}$ (strong updraft) | 0.54 | 0.019 | 1.437 | 0.013 | 0.0026 | 0.058 | 0.116 |

Thus $\mathrm{Ri}_{\eta,0} = 0.04$ represents the warm-cloud core at $s_0 \approx 1\%$, $\mathrm{Ri}_{\eta,0} = 0.3\text{–}1.0$ corresponds to active condensation ($\sim 1\,\mathrm{g/kg}$), and $\mathrm{Ri}_{\eta,0} = 3\text{–}6$ probes strong cloud-edge / amplified-buoyancy regimes where topological reorganization becomes clearly measurable above finite-sample noise.

---

## 4. Numerical Validation & Dry Benchmarks

1. **Taylor–Green vortex (`N=32, mode=6, Np=0, nu=0.05, t=1.0`, verified by `reproduce.sh`):** Exact $t=0$ values $E(0) = 0.125000$, $\varepsilon(0) = 0.037500$; errors vs. $\Delta t = 0.0025$ at $\Delta t = 0.04, 0.02, 0.01$ give convergence orders **2.05, 2.00** (IF-RK2) and **2.04, 2.09** (IF-AB2). Energy balance (5-point trapezoid, $\Delta t = 0.01$): $\Delta E = -3.312764\times 10^{-2}$ vs. $-\int\varepsilon\,dt = -3.315360\times 10^{-2}$ (relative error $7.837\times 10^{-4}$).
2. **Gradient accuracy & enthalpy conservation:** 4th-order centered FD vs. spectral vorticity relative $L_2$ error on random $64^3$ initial field is $9.89\times 10^{-4}$. Box-mean moist enthalpy $\langle\theta\rangle + \langle q_v\rangle$ stays constant at $3.353589$ with drift $\le 1.01\times 10^{-6}$ across all phase-change runs (matching `%.6e` output precision; `OFF_noLH` breaks conservation by $2.131$, as expected).
3. **Saffman–Turner tracer benchmark (`val96/dry_st0`, $\mathrm{St}_0=0$, $N=96^3$, $N_p=8\times 10^4$):** $N_{\mathrm{coll}} = 3052$ vs. analytical $\Gamma_{\mathrm{ST}} = 3181.16$, giving $K/\Gamma_{\mathrm{ST}} = 0.9594$ ($-4.06\%$ within finite-size/clustering error); $f(Q>0)=0.346$, $f(Q<-0.3)=0.177$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}=0.197$ vs. $0.119$ at $Q>+0.3$, and $\langle|\cos\theta|\rangle$ $0.670$ vs. $0.379$.
4. **Picardo et al. (2019) dry inertial benchmark (`val96/dry_st06`, $\mathrm{St}_0=0.6$):** $N_{\mathrm{coll}} = 50742$, $K/\Gamma_{\mathrm{ST}} = 15.951$, $f(Q<0) = 0.929$, $f(Q<-0.3) = 0.440$, $f(Q>+0.3) = 0.00637$, $\langle Q\rangle_{\mathrm{coll}} = -0.325$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3} = 1.127$ vs. $0.577$ at $Q>+0.3$, $\langle|\cos\theta|\rangle = 0.675$ vs. $0.590$. Lagrangian backtracking for $Q < -0.3$ reproduces the worm-roll decay from $t_{\mathrm{strain}}/\tau_\eta \approx 0.1$ to $2.4$: $\langle Q_{\mathrm{vortex}}\rangle$ drops $0.595 \to 0.109$, $\langle Q_{\mathrm{col}}\rangle$ relaxes $-0.700 \to -0.546$, and $\langle\Delta v_\parallel/v_\eta\rangle$ peaks at $1.43\text{–}1.52$ for $t_{\mathrm{strain}} \in [0.25, 1.25]\tau_\eta$ before decaying to $1.08$.

---

## 5. Results

### 5.1 Flow Modification & Cold-Core / Warm-Halo Structure
Figure 1 shows the evolution of TKE $E$, dissipation $\varepsilon$, enstrophy production ratio $\mathcal{P}_{\mathrm{baro}}/\langle\omega_i S_{ij}\omega_j\rangle$, and conditional temperature perturbations on `p128_s1`.

![Flow evolution, baroclinic enstrophy production, and conditional temperature perturbations](figures/fig1_flow_and_baroclinic.png)

In `ON_Ri3` (`p128_s1`), $\langle\theta'\mid Q>0\rangle$ reaches $-0.0579$ and $\langle\theta'\mid Q<0\rangle$ reaches $+0.0420$ at $t/\tau_{\eta,0}=2.5$, with $\min\mathrm{corr}(\theta', Q) = -0.2885$. (Across the 3 seeds at `t` of peak $\theta_{\mathrm{rms}}$: `th_pos` $= -0.0500, -0.0615, -0.0565$ and `th_neg` $= +0.0370, +0.0443, +0.0408$.) Because $\mathcal{P}_{\mathrm{baro}} = \langle\boldsymbol\omega\cdot(\nabla B\times\mathbf{e}_z)\rangle > 0$, latent heat injects small-scale energy: at $t/\tau_{\eta,0}=10$ on `p128_s1` (`ON_Ri3` vs. `OFF_air`), the energy spectrum ratio $E_{\mathrm{ON}}(k)/E_{\mathrm{OFF}}(k)$ rises monotonically from $1.114$ ($k=1$) to $1.827$ ($k=10$), $2.649$ ($k=20$), and **$4.615$** ($k=41$), directly energizing Kolmogorov-scale velocity gradients (Fig. 5).

![Energy spectra and scale-by-scale amplification at t = 10 tau_eta,0](figures/fig5_spectra_ratio.png)

### 5.2 Non-Monotonic $\mathrm{Ri}_{\eta,0}$ Sweep & Four-Way Control Separation (`p128_s1`)
Matched $[0,12\,\tau_{\eta,0}]$ four-way controls and `ON_Ri6` in [s1_matched_0_12.csv](outputs/s1_matched_0_12.csv) and full-run $[0,20\,\tau_{\eta,0}]$ `Ri`-sweep values in [all_runs_full.csv](outputs/all_runs_full.csv); plotted in Figs. 2 and 6(a).

**Matched $[0,12\,\tau_{\eta,0}]$ (directly from bundled `*_events.txt.gz`; `ON_Ri6` from full-run $[0,12]$ `*_coll.txt`):**

| Case | $N_{[0,12]}$ | $K/\Gamma_{\mathrm{ST}}$ (full) | $f(Q>0)$ | $f(Q<-0.3)$ | $\langle Q\rangle_{\mathrm{coll}}$ | $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ | $t_{\mathrm{str}}\le 3\tau_\eta(t)$ | $E_{12}$ | $\varepsilon_{12}$ | $\max\frac{\mathcal{P}_{\mathrm{baro}}}{\mathrm{stretch}}$ | $\hat{r}_{12}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `FIXED_R` | 8513 | 13.401 | 0.07283 | 0.46047 | -0.3488 | 0.8890 | 0.3115 | 0.6081 | 0.2416 | 0.0000 | 1.00000 |
| `OFF_air` | 9370 | 13.864 | 0.07236 | 0.46500 | -0.3503 | 0.9619 | 0.3259 | 0.6081 | 0.2416 | 0.0000 | 1.03697 |
| `OFF_noLH` | 10100 | 14.292 | 0.07555 | 0.46040 | -0.3455 | 0.9770 | 0.3295 | 0.6081 | 0.2416 | 0.0000 | 1.07217 |
| `ON_Ri3` | 11000 | 14.352 | 0.08891 | 0.41791 | -0.3214 | 1.0742 | 0.3781 | 0.8403 | 0.4368 | 0.3830 | 1.03743 |
| `ON_Ri6` ($\Delta t=0.008\tau_{\eta,0}$)$^\dagger$ | 14573 | 15.258 | 0.12537 | 0.37748 | -0.2827 | 1.3004 | —$^\dagger$ | 1.3307 | 0.8930 | 0.9582 | 1.03819 |
| `ON_fixed_r_Ri3` | 10010 | 13.870 | 0.08871 | 0.42557 | -0.3241 | 1.0145 | 0.3676 | 0.8401 | 0.4358 | 0.3804 | 1.00000 |

**Full-run $[0,20\,\tau_{\eta,0}]$ $\mathrm{Ri}_{\eta,0}$ sweep & moist-buoyancy control (directly from bundled `*_coll.txt`/`*_ts.csv` in [all_runs_full.csv](outputs/all_runs_full.csv)):**

| Case | $N_{[0,20]}$ | $K/\Gamma_{\mathrm{ST}}$ (full) | $f(Q>0)$ | $f(Q<-0.3)$ | $\langle Q\rangle_{\mathrm{coll}}$ | $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ | $E_{12}$ / $E_{20}$ | $\varepsilon_{12}$ / $\varepsilon_{20}$ | $\max\frac{\mathcal{P}_{\mathrm{baro}}}{\mathrm{stretch}}$ | $\hat{r}_{12}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `OFF_air` | 13351 | 13.864 | 0.07640 | 0.46012 | -0.3459 | 0.8286 | 0.6081 / 0.3749 | 0.2416 / 0.1267 | 0.0000 | 1.03697 |
| `ON_Ri0p04` | 13352 | 13.861 | 0.07669 | 0.45918 | -0.3449 | 0.8330 | 0.6085 / 0.3750 | 0.2418 / 0.1267 | 0.0005 | 1.03697 |
| `ON_Ri0p3` | 13342 | 13.789 | 0.07353 | 0.45630 | -0.3456 | 0.8463 | 0.6128 / 0.3784 | 0.2450 / 0.1281 | 0.0085 | 1.03697 |
| `ON_Ri1` | 13664 | 13.694 | 0.08065 | 0.44262 | -0.3338 | 0.8699 | 0.6415 / 0.4052 | 0.2679 / 0.1425 | 0.0649 | 1.03703 |
| `ON_Ri3` | 17070 | 14.352 | 0.08992 | 0.41916 | -0.3201 | 0.9961 | 0.8403 / 0.5707 | 0.4368 / 0.2473 | 0.3830 | 1.03743 |
| `ON_moist_Ri3` | 14740 | 13.347 | 0.08969 | 0.41255 | -0.3174 | 0.9411 | 0.7502 / 0.4959 | 0.3533 / 0.2074 | 0.3112* | 1.03722 |

*\*Thermal-component `baro_prod` diagnostic only (see Sec. 3.2). $^\dagger$Per-collision event files for `ON_Ri0p04`, `ON_Ri0p3`, `ON_Ri1`, `ON_Ri6`, and `ON_moist_Ri3` (needed only for their $[0,12]$ sub-window slices and `ej3` column) are not bundled due to revision compute-time constraints and can be regenerated from scratch via `bash code/regenerate_data.sh --missing-only p128_s1`. `rate_over_ST_full` uses each run's full duration (`ON_Ri6`: $[0,12]$; other runs: $[0,20]$), so `ON_Ri6`'s $+10.05\%$ is not directly duration-matched to `ON_Ri3`'s $+3.52\%$ (whereas $N_{[0,12]}$ $+55.53\%$ vs. $+17.40\%$ IS matched on $[0,12]$). All runs maintain $k_{\max}\eta \ge 1.427$ (`ON_Ri6`: $1.427$; all others: $\ge 1.692$).*

![Non-monotonic Ri_eta,0 sweep on p128_s1 over [0,12] tau_eta,0](figures/fig2_ri_sweep_matched0_12.png)

Note the clean additivity of the separation (`p128_s1` vs. `FIXED_R`): `OFF_air` ($+10.07\%$ $N$, $+3.45\%$ $K/\Gamma_{\mathrm{ST}}$, $+0.98\%$ $f_{Q<-0.3}$) + `ON_fixed_r_Ri3` ($+17.58\%$ $N$, $+3.50\%$ $K/\Gamma_{\mathrm{ST}}$, $-7.58\%$ $f_{Q<-0.3}$) $\approx$ `ON_Ri3` ($+29.21\%$ $N$, $+7.10\%$ $K/\Gamma_{\mathrm{ST}}$, $-9.24\%$ $f_{Q<-0.3}$). Growth accounts for essentially none of the topological redistribution, whereas airflow feedback accounts for nearly all of it.

### 5.3 Three-Snapshot $128^3$ Paired Statistics ($\mathrm{Ri}_{\eta,0}=3$, $t \in [0, 20\,\tau_{\eta,0}]$)
Initialized from three consecutive stationary HIT snapshots along a single forced spin-up (`seed=201`, `nu=0.0110`, `eps_force=0.5`, `dt_tau=0.02`, `--ab2 1`), taken at $t = 28\,\tau_{\eta,0}$ (`s1`: $E_0=1.297, \mathrm{Re}_\lambda=50.0, k_{\max}\eta=1.785$), $+20\,\tau_\eta$ (`s2`: $E_0=1.514, \mathrm{Re}_\lambda=56.1, k_{\max}\eta=1.750$), and $+20\,\tau_\eta$ (`s3`: $E_0=1.584, \mathrm{Re}_\lambda=57.2, k_{\max}\eta=1.727$; spacing $20\,\tau_\eta \approx 0.9\text{–}1.0\,E/\varepsilon$, roughly one large-eddy turnover time; minimum $k_{\max}\eta$ during `ON_Ri3` is $1.692, 1.634, 1.584$). Full table in [three_seed_paired_Ri3.csv](outputs/three_seed_paired_Ri3.csv).

| Metric | `OFF_air` (mean $\pm$ SE) | `ON_Ri3` (mean $\pm$ SE) | Paired % change (mean $\pm$ SE) | Per seed `[s1, s2, s3]` |
|---|---:|---:|---:|---|
| $N_{\mathrm{coll}}$ | $14584 \pm 633$ | $19323 \pm 1192$ | $+32.38 \pm 4.45\%$ | `[+27.86, +27.99, +41.28]` |
| $K/\Gamma_{\mathrm{ST}}$ | $15.494 \pm 0.815$ | $16.276 \pm 1.002$ | $+4.98 \pm 1.96\%$ | `[+3.52, +2.55, +8.86]` |
| $f(Q>0)$ | $0.0764 \pm 0.0003$ | $0.0965 \pm 0.0034$ | $+26.20 \pm 4.29\%$ | `[+17.70, +29.35, +31.54]` |
| $f(Q>+0.3)$* | $0.0059 \pm 0.0008$ | $0.0081 \pm 0.0003$ | $+42.73 \pm 17.38\%$ | `[+8.23, +56.26, +63.68]` |
| $f(Q<-0.3)$ | $0.4200 \pm 0.0234$ | $0.3965 \pm 0.0129$ | $-5.34 \pm 2.27\%$ | `[-8.90, -6.00, -1.13]` |
| $\langle Q\rangle_{\mathrm{coll}}$ | $-0.3169 \pm 0.0158$ | $-0.2973 \pm 0.0118$ | $-6.09 \pm 1.14\%$ | `[-7.46, -6.98, -3.81]` |
| $\langle\Delta v_\parallel/v_\eta\rangle_{\mathrm{all}}$ | $0.4664 \pm 0.0265$ | $0.5951 \pm 0.0072$ | $+28.25 \pm 5.83\%$ | `[+18.86, +26.96, +38.93]` |
| $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ | $0.7820 \pm 0.0301$ | $0.9753 \pm 0.0112$ | $+24.99 \pm 3.58\%$ | `[+20.22, +22.74, +32.00]` |
| $P(\Delta v_\parallel/v_\eta>2 \mid Q<-0.3)$ | $0.0951 \pm 0.0076$ | $0.1427 \pm 0.0017$ | $+52.00 \pm 12.14\%$ | `[+39.53, +40.19, +76.28]` |
| $\langle|\cos\theta|\rangle_{Q<-0.3}$ | $0.6769 \pm 0.0014$ | $0.6754 \pm 0.0018$ | $-0.21 \pm 0.28\%$ | `[+0.34, -0.57, -0.40]` |
| $\langle|\cos\theta|\rangle_{Q>+0.3}$ | $0.5719 \pm 0.0114$ | $0.5685 \pm 0.0117$ | $-0.55 \pm 2.20\%$ | `[+1.09, -4.91, +2.16]` |
| $t_{\mathrm{str}}\le 3\tau_\eta(t)$ ($Q<-0.3$) | $0.3138 \pm 0.0114$ | $0.3750 \pm 0.0066$ | $+19.67 \pm 2.38\%$ | `[+14.92, +22.12, +21.97]` |
| $t_{\mathrm{str}}\le 1\tau_\eta(t)$ ($Q<-0.3$) | $0.0242 \pm 0.0016$ | $0.0340 \pm 0.0038$ | $+39.31 \pm 8.59\%$ | `[+42.23, +23.19, +52.51]` |
| $E_{\mathrm{end}}$ | $0.4530 \pm 0.0394$ | $0.7104 \pm 0.0756$ | $+56.38 \pm 4.64\%$ | `[+52.26, +51.25, +65.64]` |
| $\varepsilon_{\mathrm{end}}$ | $0.1620 \pm 0.0189$ | $0.3542 \pm 0.0622$ | $+115.63 \pm 13.86\%$ | `[+95.19, +109.64, +142.06]` |
| $n_{Q>+0.3}/n_0$ (clustering) | $0.1663 \pm 0.0110$ | $0.2079 \pm 0.0013$ | $+26.18 \pm 8.73\%$ | `[+12.16, +24.17, +42.22]` |
| $\mathrm{St}_{\mathrm{eff}}$ (event mean) | $0.5513 \pm 0.0069$ | $0.6798 \pm 0.0186$ | $+23.27 \pm 1.97\%$ | `[+20.42, +22.35, +27.04]` |

*\*Small counts: $n_{Q>+0.3} = 99\to 137$, $75\to 150$, $80\to 185$ (total 254 OFF, 472 ON). Report $f(Q>0)$ as the primary statistical measure of rotation-zone collision share.*

Notice the physical mechanism behind $f(Q>0)$ rising $+26.2\%$: preferential concentration in strong vortex cores $n_{Q>+0.3}/n_0$ rises by the nearly identical $+26.2 \pm 8.7\%$ (as buoyancy-generated baroclinic vorticity disrupts coherent vortex centrifugation), while collision angle distributions $\langle|\cos\theta|\rangle$ remain essentially unchanged (Fig. 3).

![Pooled 3-seed conditional PDFs of approach speed, collision angle, and Q](figures/fig3_conditional_pdfs.png)

### 5.4 Matched-$\mathrm{St}_{\mathrm{eff}}$ Decomposition & Vortex-Ejection History (Pooled 3-Seed)
From [st_eff_matched_3seed.csv](outputs/st_eff_matched_3seed.csv) and [wormroll_3seed.csv](outputs/wormroll_3seed.csv):

| $\mathrm{St}_{\mathrm{eff}}$ bin | $n_{\mathrm{ON}} / n_{\mathrm{OFF}}$ | $f(Q>0)$ % change | $f(Q<-0.3)$ % change | $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ OFF $\to$ ON (% change, KS $p$) | $t_{\mathrm{str}}\le 3\tau_\eta(t)$ % change |
|---|---:|---:|---:|---|---:|
| `[0.45, 0.52)` | 400 / 7383 | $+7.25\%$ | $-2.47\%$ | $0.5483 \to 0.6638$ ($+21.07\%$, $p=0.072$) | $+69.41\%$ |
| `[0.52, 0.60)` | 3460 / 14940 | **$+19.18\%$** | $+1.95\%$ | $0.8221 \to 0.8115$ (**$-1.29\%$**, $p=0.394$) | **$+37.63\%$** |
| `[0.60, 0.68)` | 20955 / 16349 | **$+23.11\%$** | **$-3.27\%$** | $0.9531 \to 0.9451$ (**$-0.84\%$**, $p=0.856$) | **$+4.76\%$** |

*Caveat:* In decaying turbulence, matching $\mathrm{St}_{\mathrm{eff}}$ compares somewhat different times (and hence slightly different $\mathrm{Re}_\lambda(t)$) between `ON_Ri3` and `OFF_air`, especially in `[0.45, 0.52)` where `n_ON = 400` is small. Nonetheless, in the two high-count bins (`3460–20955` events per flow), the raw $+25\%$ approach-speed boost essentially disappears at matched $\mathrm{St}_{\mathrm{eff}}$, whereas the shift into vortical collisions and higher recent-ejection share persists. An independent audit check by `verifier-2` using event-level $\mathrm{St}_{\mathrm{ev}}$ (scaled by each colliding pair's $r_{\mathrm{coll}}^2$ rather than instantaneous box-mean $\langle\hat{r}^2\rangle$) reinforces this conclusion: in `[0.52, 0.60)`, $f(Q>0)$ $+25.53\%$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ $-4.37\%$ ($p=0.352$), and $t_{\mathrm{str}}\le 3\tau_\eta(t)$ $+35.46\%$; in `[0.60, 0.68)`, $f(Q>0)$ $+27.36\%$, $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ $-7.74\%$ ($p<10^{-3}$), and $t_{\mathrm{str}}\le 3\tau_\eta(t)$ $+4.91\%$.

In the Lagrangian worm-roll curve (Fig. 4), `ON_Ri3` retains the classic Picardo et al. (2019) decay of $\langle Q_{\mathrm{vortex}}\rangle$ ($0.393 \to 0.125$ vs. `OFF_air` $0.512 \to 0.120$ across $t_{\mathrm{strain}}/\tau_\eta(t) \in [0, 4]$) and $\langle\Delta v_\parallel/v_\eta(t)\rangle$ peak near $t_{\mathrm{strain}}/\tau_\eta(t) \approx 1.0\text{–}1.5$ ($1.470 \pm 0.035$ vs. $1.103 \pm 0.035$).

![Pooled 3-seed vortex-strain worm-roll backtracking](figures/fig4_wormroll_backtracking.png)

### 5.5 Threshold, Stokes, Settling, Filter & Numerical Convergence
Pooled 3-seed $Q$-threshold sensitivity ([q_threshold_sensitivity_3seed.csv](outputs/q_threshold_sensitivity_3seed.csv)): for $Q_{\mathrm{th}} = 0.1, 0.3, 0.5$, strain share drops monotonically ($-3.79\%, -5.64\%, -8.16\%$), strain approach speed rises ($+28.80\%, +24.36\%, +20.75\%$), and $t_{\mathrm{strain}} \le 3\tau_\eta(t)$ rises ($+21.69\%, +19.48\%, +17.57\%$). Only the extreme-tail vortical fraction $f(Q>+0.5)$ fluctuates ($+51.44\%, +40.26\%, -6.46\%$) due to very small counts ($\sim 0.25\%$).

Paired convergence and parameter sensitivity ([convergence_and_sensitivity.csv](outputs/convergence_and_sensitivity.csv), Fig. 6(b)):

| Paired Case (`ON_Ri3` vs. `OFF_air`) | $N_{\mathrm{OFF}} / N_{\mathrm{ON}}$ | $N$ % | $K/\Gamma_{\mathrm{ST}}$ % | $f(Q>0)$ % | $f(Q<-0.3)$ % | $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ % | $E_{\mathrm{end}}$ % | $\varepsilon_{\mathrm{end}}$ % | $k_{\max}\eta_{\min}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $96^3$ base ($\Delta t=0.025, a=0.15$, tri) | 13852 / 16116 | +16.34% | +2.79% | +14.02% | -9.10% | +9.24% | +42.46% | +67.51% | 1.835 |
| $96^3$ $\Delta t/2$ ($\Delta t=0.0125$) | 13600 / 15783 | +16.05% | +2.56% | +15.01% | -8.23% | +9.83% | +42.26% | +67.13% | 1.835 |
| $96^3$ dilute ($a=0.10\,\eta_0$) | 5734 / 6728 | +17.34% | +3.66% | +5.00% | -9.06% | +12.38% | +42.46% | +67.51% | 1.835 |
| $96^3$ cubic Catmull–Rom interp | 14235 / 16478 | +15.76% | +2.34% | +18.46% | -8.19% | +5.99% | +42.51% | +67.41% | 1.835 |
| $96^3$ settling ($\mathrm{Sv}=0.5$) | 13624 / 15291 | +12.24% | +0.23% | +12.18% | -7.63% | +10.95% | +36.60% | +60.15% | 1.835 |
| $96^3$ $\mathrm{St}_0 = 0.25$ | 3721 / 3981 | +6.99% | -4.20% | +13.62% | -9.25% | +6.39% | +56.78% | +63.38% | 1.731 |
| $96^3$ $\mathrm{St}_0 = 1.00$ | 23531 / 27394 | +16.42% | -4.97% | +35.92% | -15.50% | +6.59% | +110.55% | +138.84% | 1.678 |
| $128^3$ `s1` ($t \in [0,12]$) | 9370 / 11000 | +17.40% | +3.52% | +22.87% | -10.13% | +11.67% | +38.18% | +80.82% | 1.692 |
| **$160^3$ ($t \in [0,12]$, $\Delta t=0.015$)** | **6508 / 7727** | **+18.73%** | **+3.41%** | **+29.07%** | **-4.97%** | **+6.63%** | **+37.07%** | **+77.48%** | **2.182** |

Additionally, halving the $C_d$ Gaussian deposition filter width (`extra96/sig075_ON_Ri3` vs. `base_ON_Ri3`) changes $E_{\mathrm{end}}$ by $+1.41\%$, $\varepsilon_{\mathrm{end}}$ by $+3.99\%$, $N_{\mathrm{coll}}$ by $+1.61\%$, $K/\Gamma_{\mathrm{ST}}$ by $+0.53\%$, $f(Q<-0.3)$ by $+0.64\%$, and $\langle\Delta v_\parallel/v_\eta\rangle_{Q<-0.3}$ by $+1.31\%$. Note the finite-radius sensitivity of the rotation-zone collision share in the $96^3$ check: shrinking $a_0$ from $0.15\,\eta_0$ to $0.10\,\eta_0$ reduces the $f(Q>0)$ increase by $2.8\times$ ($+14.02\% \to +5.00\%$), whereas the strain-zone reduction $f(Q<-0.3)$ remains consistent ($-9.10\%$ vs. $-9.06\%$). Notice also that at $\mathrm{St}_0 = 0.25$ and $\mathrm{St}_0 = 1.00$, $K/\Gamma_{\mathrm{ST}}$ dips ($-4.20\%$ and $-4.97\%$) while the topological redistribution ($f(Q>0)$ $+13.6\%$ and $+35.9\%$, $f(Q<-0.3)$ $-9.3\%$ and $-15.5\%$) strengthens sharply with inertia!

![4-way decomposition and St0/Sv sensitivity](figures/fig6_decomposition_and_sensitivity.png)

---

## 6. Limitations & What Remains Open

1. **Moderate decaying Reynolds number (initial $\mathrm{Re}_\lambda = 50\text{–}57$ decaying to $25.9\text{–}37.2$ in $128^3$; $40.7 \to 27.7\text{–}28.5$ in $160^3$).** Picardo et al. (2019) showed vortex-ejection collision physics intensifies from $\mathrm{Re}_\lambda = 69$ to $196$. Extending paired ON/OFF DNS to sustained, weakly forced ($\Pi_B/\varepsilon_{\mathrm{force}} \ge 1$) turbulence at $\mathrm{Re}_\lambda \ge 150$ remains open.
2. **Hydrostatic buoyancy vs. zero-gravity non-hydrostatic baroclinic torque.** All reported runs use Boussinesq fluid gravity ($\mathbf{e}_z$), which dominates warm-cloud torque by $g/a_\eta \sim 10\text{–}100\times$. A prototype zero-$g$ variable-density low-Mach solver (`cloud_lowmach.c`) stalled during testing and was excluded from all reported results; isolating pure $\rho^{-2}\nabla\rho\times\nabla p$ torque at $\Delta T/T_0 \in [10^{-3}, 10^{-1}]$ remains open.
3. **Weak warm-cloud-core signal ($\mathrm{Ri}_{\eta,0} = 0.04$).** At typical cloud-core forcing, the signal is $<1\%$ over $12\,\tau_{\eta,0}$ and would require large ensembles or longer integration times ($O(10^2\text{–}10^3)\,\tau_\eta$) to resolve statistically.
4. **Finite collision radius & missing microphysics.** Primary runs use $a_0 = 0.15\,\eta_0$ (verified at $0.10\,\eta_0$), ghost collisions without hydrodynamic/lubrication collision efficiency, monodisperse initial radii, and no coalescence.
5. **Confounded cross-time $\mathrm{St}_{\mathrm{eff}}$ matching, correlated initial snapshots, & small $Q>+0.3$ tail.** In decaying turbulence, matching $\mathrm{St}_{\mathrm{eff}}$ compares slightly different $\mathrm{Re}_\lambda(t)$ epochs; the three $128^3$ initial conditions (`s1`–`s3`) are consecutive snapshots spaced by $20\,\tau_\eta \approx 1\,E/\varepsilon$ along one forced spin-up trajectory (`seed=201`) rather than independent RNG realizations, so the reported SEs measure inter-snapshot spread along one trajectory; and $f(Q>+0.3)$ carries $\pm 17.38\%$ SE across `s1`–`s3`.
6. **Blocked prior work.** Makwana et al. (2025, *GRL* 52, e2025GL117378) and Zenodo `17293981` could not be accessed due to Cloudflare/HTTP 403 restrictions, preventing direct quantitative comparison of flow-side statistics.

---

## 7. Reproducing All Outputs & Code/Data Manifest

### 7.1 Immediate Verification from Bundled Data
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
```

`reproduce.sh` compiles [code/cloud_dns.c](code/cloud_dns.c) (using [code/fftw3_min.h](code/fftw3_min.h), FFTW3 + OpenMP), runs the 4-level Taylor–Green convergence test (`dt=0.04, 0.02, 0.01, 0.0025`, asserting `E(0)=0.125`, `eps(0)=0.0375`, and 2nd-order convergence $>1.9$ for both IF-RK2 and IF-AB2), and executes [code/analyze_submission.py](code/analyze_submission.py) on the bundled `data/` directory to regenerate all 7 CSVs in `outputs/` and all 6 figures in `figures/`.

The bundled `data/` directory includes `*_coll.txt`, `*_ts.csv`, and `*_spec.txt` for all 35 runs, plus **11 full-duration per-collision event files (`*_events.txt.gz`)** covering:
- All 6 three-snapshot $128^3$ runs (`p128_s1`, `p128_s2`, `p128_s3` $\times$ `{OFF_air, ON_Ri3}`), directly reproducing `three_seed_paired_Ri3.csv`, `st_eff_matched_3seed.csv`, `wormroll_3seed.csv`, `q_threshold_sensitivity_3seed.csv`, Fig. 3, and Fig. 4.
- All 5 core four-way control runs on `p128_s1` (`FIXED_R`, `OFF_air`, `OFF_noLH`, `ON_fixed_r_Ri3`, `ON_Ri3`), directly reproducing the $[0,12]$ four-way decomposition in `s1_matched_0_12.csv` and Fig. 6(a).
- The $96^3$ base pair (`extra96/base_OFF`, `extra96/base_ON_Ri3`), verifying exact end-to-end $96^3$ regeneration.

### 7.2 Regenerating Every Initial Checkpoint and Event File from Scratch
[code/regenerate_data.sh](code/regenerate_data.sh) records and executes the exact deterministic spin-up (initial checkpoint) and production commands for all 35 runs (`--ab2 1`, single-threaded for bit-reproducibility):
- `ic_val96.bin`: `N=96, mode=5, Np=80000, nu=0.0165, use_force=1, eps_force=0.5, St0=0.6, dt_tau=0.025, t_end_tau=25.0, seed=101, ab2=1` (with `val96/dry_st0` using `--init_uniform 1 --seed 102`, and `extra96/spin_st025`, `spin_st10` continuing `ic_val96.bin` for $12\,\tau_\eta$ with `--init_uniform 1 --seed 301` and `302`).
- `ic_p128_s1.bin`, `ic_p128_s2.bin`, `ic_p128_s3.bin`: `N=128, mode=5, Np=100000, nu=0.0110, use_force=1, eps_force=0.5, St0=0.6, dt_tau=0.02, seed=201, ab2=1` run for $t = 28\,\tau_{\eta,0}$ (`s1`), then continued $+20\,\tau_\eta$ (`s2`) and $+20\,\tau_\eta$ (`s3`).
- `ic_p160.bin`: `N=160, mode=5, Np=100000, nu=0.0110, use_force=1, eps_force=0.5, St0=0.6, dt_tau=0.015, t_end_tau=15.0, seed=201, ab2=1`.

To regenerate only the remaining 20 optional `*_events.txt.gz` files (`p128_s1/{ON_Ri0p04,ON_Ri0p3,ON_Ri1,ON_Ri6,ON_moist_Ri3}`, 13 remaining `extra96` sensitivity runs, and 2 `p160` runs) and then re-run full post-processing:
```bash
bash code/regenerate_data.sh --missing-only
bash reproduce.sh
```
