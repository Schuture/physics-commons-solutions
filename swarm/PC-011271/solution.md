# Extra First-Wall Heating by 3.52 MeV Fusion Alpha Particles during Parameterized ITER Q = 10 Thermal-Quench Disruptions (PC-011271)

## 1. Executive Summary & Scope

We construct a self-consistent, lower-single-null Grad–Shafranov equilibrium for the ITER $Q=10$ Scenario #2 D–T plasma ($R_{\rm geo} = 6.203\text{ m}$, $a_{\rm geo} = 2.023\text{ m}$, $B_0 = 5.26\text{ T}$, $I_p = 14.91\text{--}15.00\text{ MA}$, $\kappa = 1.686$, $\delta_u = 0.332$, $\delta_l = 0.362$, $q_0 = 1.030$, $q_{95} = 3.056$, $V = 884.6\text{ m}^3$, $W_{\rm th} = 351.5\text{ MJ}$, $P_\alpha = 102.0\text{ MW}$, standing slowing-down alpha inventory $W_\alpha = 30.88\text{ MJ} = 8.78\%\,W_{\rm th}$) surrounded by a realistic ITER-like first-wall and divertor polygon ($A_{\rm FW} = 676.3\text{ m}^2$, $A_{\rm div} = 135.5\text{ m}^2$, $A_{\rm tot} = 811.8\text{ m}^2$). Using three pushers in one C++17/OpenMP code ([alpha_tq.cpp](file://alpha_tq.cpp)) — **Guiding-Center RK4** (GC), **Relativistic Full-Orbit Boris** ($\Delta t = 1\text{ ns}$), and **Zero-Orbit-Width field-line streaming** (ZOW) — we trace isotropic slowing-down fusion alphas through strictly divergence-free ($\nabla\cdot\mathbf{B}=0$), time-evolving 3D synthetic stochastic thermal-quench (TQ) magnetic fields with Faraday 3D inductive $\mathbf{E}_{\rm 3D}$, optional axisymmetric TQ/CQ inductive $E_{\varphi,0}$, and exact Chandrasekhar/Stix time-dependent electron+ion drag and pitch-angle deflection through the collapsing $T_e(r,t)$ and mitigated $n_e(t)$.

**Scope boundary (no overclaim):** No public 3D nonlinear MHD (JOREK/NIMROD/M3D-C1) ITER disruption field snapshot was available. All results are strictly scoped to the **parameterized divergence-free synthetic TQ field families** specified in §3 (broadband $n=1\text{--}5$ global stochasticity, core-only Izzo-2011-like stochasticity, partial edge barrier at $\rho>0.85$, dominant low-$n$ helical + stochastic sea, and pure $n=1$ coherent islands) at smooth axisymmetric wall geometry, excluding self-consistent alpha-driven Alfvén eigenmodes (covered by Lier et al. 2023), 3D blanket-module castellation/tile shadowing, and bound-electron stopping in partially ionized impurities. We recommend verdict **`partial`**.

### Headline Quantitative Findings ($W_\alpha = 30.88\text{ MJ}$, $t_{\rm TQ} = 1.5\text{ ms}$, $t_{\rm end} = 6.0\text{ ms}$, $T_f = 10\text{ eV}$, $n_{e,\rm post} = 10^{20}\text{ m}^{-3}$)

1. **Sharp topology & amplitude threshold:**
   - **Axisymmetric ($\delta B_r/B_0 = 0$) and weak global ($\le 10^{-3}$):** $f_{E,\rm loss} = 0.00\%$ ($N = 10{,}000$ GC, $N = 400$ full-orbit Boris) due to the core-peaked ITER Scenario #2 alpha birth profile and $\sim 12\text{--}14\text{ cm}$ outer blanket gap ($\approx 2.7\,\rho_\alpha$), in stark contrast to TFTR ($I_p \sim 2\text{ MA}$, $3.25\%$ quiescent first-orbit loss).
   - **Core-only stochasticity (Izzo 2011-like, $\delta B_r/B_0 \to 10^{-6}$ for $\rho > 0.8$):** $f_{E,\rm loss} = 0.00\%$ even at **2%** core perturbation! Intact outer flux surfaces completely shield the wall while outward redistribution *increases* collisional slowing-down from $46.7\%$ to $53.7\%$.
   - **Partial outer barrier ($\rho > 0.85$ attenuated $\times 0.15$, converged $\Delta t = 50\text{ ns}$):** suppresses wall loss by **51×** at $\delta B_r/B_0 = 10^{-2}$ ($0.52\%$, $0.16\text{ MJ}$, $99\%$ to divertor) and **2.9×** at $2\times 10^{-2}$ ($19.22\%$, $6.06\text{ MJ}$).
   - **Global broadband stochasticity ($n=1\text{--}5$, 24 modes):** rises sharply above Chirikov overlap ($\delta B_r/B_0 \approx 3\times 10^{-3}$):
     - $3\times 10^{-3}$: $0.71\pm 0.16\%$ ($0.22\text{ MJ}$), peak power $0.71\text{ GW}$ at $1.17\text{ ms}$,
     - $6\times 10^{-3}$: $6.32\pm 0.44\%$ ($1.99\text{ MJ}$), peak power $2.88\text{ GW}$ at $0.51\text{ ms}$,
     - **$10^{-2}$ (headline):** **$26.44\pm 0.74\%$** ($8.25\text{ MJ}$ at $N=4000$, seed 42; $26.38\pm 0.53\%$ at $N=8000$; **5-seed MHD phase ensemble: $32.3\pm 5.1\%$**, $10.2\pm 1.6\text{ MJ}$), peak power **$7.79\text{ GW}$ at $0.57\text{ ms}$** ($\sim 3.3\%$ of mean bulk TQ power $351.5/1.5 = 234\text{ GW}$),
     - $1.5\times 10^{-2}$: $46.50\pm 1.08\%$ ($14.70\text{ MJ}$), peak power $19.9\text{ GW}$ at $0.39\text{ ms}$,
     - $2\times 10^{-2}$: $55.24\pm 0.96\%$ ($17.37\text{ MJ}$), peak power $39.3\text{ GW}$ at $0.27\text{ ms}$ ($\sim 16.8\%$ of mean bulk TQ power).
   - **Pure coherent $n=1$ islands ($1/1,2/1,3/1$):** only $0.88\%$ ($0.28\text{ MJ}$) at $10^{-2}$ (**30× lower** than broadband) and $31.2\%$ ($9.84\text{ MJ}$) at $2\times 10^{-2}$.
   - **Low-$n$ helical + secondary sea ($1/1,2/1,3/2$ dominant):** $20.63\pm 0.75\%$ ($6.49\text{ MJ}$, 5-seed ensemble $21.9\pm 3.3\%$) at $10^{-2}$, $52.00\%$ ($16.45\text{ MJ}$) at $2\times 10^{-2}$.

2. **Time scale relative to TQ/CQ & impact energy:** In global $\delta B_r/B_0 = 10^{-2}$ ($t_{\rm TQ}=1.5\text{ ms}$), **79.5%** of lost alpha energy arrives *before* $t_{\rm TQ}$ (energy-weighted quantiles $t_{10}=0.326\text{ ms}$, $t_{50}=0.971\text{ ms}$, $t_{90}=1.830\text{ ms}$; number-weighted: $75.7\%$ by $t_{\rm TQ}$, $t_{10}=0.353$, $t_{50}=1.016$, $t_{90}=1.951\text{ ms}$), carrying **97% of birth energy** ($\langle E_{\rm hit}\rangle = 1.57\text{ MeV}$ vs $\langle E_0\rangle = 1.62\text{ MeV}$; median $1.46\text{ MeV}$). Consequently, **10× mitigation density** ($n_{e,\rm post} = 10^{21}\text{ m}^{-3}$ pure D or $\text{Ne}^{6+}$) thermalizes the *confined* alphas completely within $6\text{ ms}$ ($f_{E,\rm rem}: 36.6\%\to 0.02\text{--}0.04\%$) **but barely reduces prompt TQ alpha wall loss** ($26.44\% \to 23.65\%$ D / $23.23\%$ $\text{Ne}^{6+}$)! Conversely, TQ duration is the dominant temporal lever ($t_{\rm TQ}=0.5\to 5.0\text{ ms}$ shifts $f_{E,\rm loss}$ from $12.77\%$ to $46.11\%$).

3. **Wall partitioning, local fluence & peaking vs bulk TQ load:** At $\delta B_r/B_0 \ge 6\times 10^{-3}$, **82–88% of lost alpha energy strikes the main-chamber first wall** (not the divertor!), e.g. at global $10^{-2}$: `OUTBOARD_FW` $8.61\%$, `INBOARD_FW` $9.77\%$, `TOP_FW` $3.20\%$, `DIVERTOR` $4.86\%$. Helical strike ribbons concentrate the load onto **$47.9\text{ m}^2$** ($5.9\%$ of total wall at $\ge 10\%$ of peak; $78.7\text{ m}^2$ at $2\times 10^{-2}$). On the `72×36` grid ($\Delta\varphi = 10^\circ$, $\Delta s \approx 0.30\text{ m}$), global $10^{-2}$ yields peak fluence **$0.58\text{ MJ/m}^2$** ($N=4000$, seed 42, $\mathrm{PF}_{\rm all} = 57.29 = \mathrm{PF}_{\rm pol}\times(u_{\rm peak}/\max_{i_b}\bar{u}_{\rm pol}) = 9.92\times 5.77$; $0.50\text{ MJ/m}^2$ at $N=8000$; 5-seed mean **$0.76\pm 0.22\text{ MJ/m}^2$**, $\mathrm{PF}_{\rm all} = 59.9\pm 9.1$), rising to $0.71\text{ MJ/m}^2$ ($2\times 10^{-2}$) and $1.21\text{--}1.31\text{ MJ/m}^2$ for slow $3\text{--}5\text{ ms}$ quenches. By comparison, the uniform-wall bulk TQ fluence is $351.5/811.8 = 0.43\text{ MJ/m}^2$ (so **localized alpha hot spots exceed the uniform-wall bulk TQ average by $1.2\text{--}3.0\times$**, while remaining far below unmitigated divertor TQ loads of $\sim 10\text{--}20\text{ MJ/m}^2$, and are delivered directly to main-chamber Be/W first-wall panels). On the finer `144×72` grid, $u_{\rm peak} = 0.99\text{ MJ/m}^2$ ($N=8000$, $\mathrm{PF}=98.6$), reflecting genuinely narrow helical ribbons plus residual finite-$N$ bin noise (fully documented in §6).

4. **Finite-orbit-width (FOW) vs gyroradius (FLR) separation:** Across global $\delta B_r/B_0 = 3\times 10^{-3}\text{--}2\times 10^{-2}$ and low-$n$ $10^{-2}$, **GC banana-orbit/drift averaging suppresses total lost energy by 23–42%** relative to ZOW field-line streaming ($\mathrm{GC}/\mathrm{ZOW} = 0.58\text{--}0.77$) and shifts hits from `TOP_FW` to `OUTBOARD_FW`. Adding full gyromotion ($\rho_\alpha = 5.14\text{ cm}$ via **relativistic full-orbit Boris**, matched seed, $t_{\rm end}=1.0\text{ ms}$) changes $f_{E,\rm loss}$ by only **$-3.3\%$ to $+1.3\%$** ($\mathrm{Boris}/\mathrm{GC} = 0.967, 0.969, 1.013, 0.986$), **confirming GC accuracy for energy loss**, while steepening the **median wall incidence angle nearly 2×** ($20.7^\circ$ Boris vs $11.8^\circ$ GC at global $10^{-2}$; mean $27.0^\circ$ vs $18.2^\circ$).

---

## 2. Prior Literature & What Is New Here

Only papers directly opened and verified during this work are cited:

- **Lier et al. (2023)**, *arXiv:2301.07470v2* (also A. Lier 2023 TUM PhD thesis, `mediatum.ub.tum.de/doc/1693085/document.pdf`): kinetic CODION+HAGIS study of 3.5 MeV alpha slowing-down and alpha-driven TAEs in ITER 15 MA Scenario #2 thermal quenches (source of Table 1 parameters: $R_0=6.195\text{ m}, a=2.06\text{ m}, B_0=5.26\text{ T}, I_{p0}=15\text{ MA}, n_{e0}=10^{20}\text{ m}^{-3}, T_{e0}=24.7\text{ keV}, T_{i0}=21.2\text{ keV}, Z_{\rm eff}\approx 1$). Reports thermalization in $\approx 6\,t_{\rm TQ}$ ($10^{20}\text{ m}^{-3}$) and $\approx 4.5\,t_{\rm TQ}$ ($10^{21}\text{ m}^{-3}$) for $t_{\rm TQ}=1\text{ ms}$, and explicitly treats post-disruption alpha transport as an **unquantified parameter** (no wall heat load).
- **Zweben et al. (1999)**, *Nucl. Fusion* **39**, 1097–1109: TFTR lost-alpha scintillator measurements finding up to $1000\times$ transient surges during major disruptions at fixed edge detectors, without total lost energy fraction or global wall footprint.
- **Izzo et al. (2011)**, *Nucl. Fusion* **51**, 063032 (ref. [79] in Lier 2023): NIMROD Ar-mitigated shutdown simulation for runaway electrons (not alphas), reporting ITER edge $\delta B_r/B \sim 10^{-4}$ ($1/R$ scaling) peaked inside $q=1$ with zero RE loss during 5.5 ms.
- **Campbell et al. (2025)**, *Nucl. Fusion* **65**, 093002 (51 pp): burning-plasma special-issue overview; Sec. 8 surveys energetic-particle physics qualitatively with zero quantitative estimate of disruption alpha wall heating.

**New contribution:** First quantitative ITER $Q=10$ disruption alpha-wall-heating regime map computing $f_{E,\rm loss}$, $W_{\alpha,\rm wall}$ [MJ], $P_{\alpha,\rm wall}(t)$ [GW], 2D wall/divertor fluence footprints $[\text{MJ/m}^2]$, poloidal/toroidal peaking factors, mitigation-density / $E_\phi$ / rotation sensitivity, and explicit ZOW vs GC vs full-orbit Boris FOW/FLR separation across controlled divergence-free stochastic TQ topologies.

---

## 3. Equilibrium, 3D Field Model, Collisions & Numerical Method

### 3.1 ITER Q = 10 Grad–Shafranov Equilibrium & First Wall ([build_equilibrium.py](file://build_equilibrium.py))

We solve the nonlinear Grad–Shafranov equation $\Delta^*\psi = -\mu_0 R^2 p'(\psi) - F F'(\psi)$ on a $161\times 225$ grid ($R\in[3.70, 8.70]\text{ m}$, $Z\in[-4.65, 4.10]\text{ m}$), pinning a lower-single-null separatrix & X-point via 12 homogeneous Cerfon–Freidberg (2010) harmonic modes ($\Delta^*\phi_k = 0$, conditioning $\kappa = 6.83\times 10^4$, Picard convergence $6.41\times 10^{-10}$, interior max residual $4.29\times 10^{-3}$, RMS $1.21\times 10^{-3}$). With right-handed cylindrical $(R,\varphi,Z)$ and $\mathbf{B}_0 = \nabla\psi\times\nabla\varphi + F(\psi)\nabla\varphi$ ($F<0, I_p<0$, so ion $\nabla B$-drift points **downward** toward the lower X-point):

| Parameter | Value | Target / Reference |
|---|---|---|
| $R_{\rm geo}, a_{\rm geo}$ | $6.203\text{ m}, 2.023\text{ m}$ | $6.195, 2.06\text{ m}$ (Lier 2023) |
| Axis / X-point $(R,Z)$ | $(6.468, 0.0045)$ / $(5.390, -3.821)\text{ m}$ | ITER LSN |
| $\kappa, \delta_u, \delta_l$ ($\rho_{\rm pol}=0.985$) | $1.686, 0.332, 0.362$ | $1.70, 0.33$ |
| $I_p, B_0, V$ | $14.905\text{ MA}$ (at $0.985$; $15.0\text{ MA}$ LCFS), $5.26\text{ T}$, $884.6\text{ m}^3$ | $15\text{ MA}, 5.26\text{ T}$ |
| $q_0, q_{95}$ | $1.030, 3.056$ ($3/2$ at $\rho\approx 0.72$, $2/1$ at $0.87$, $3/1$ at $0.97$) | ITER baseline |
| $W_{\rm GS}, \beta_t, \beta_N$ | $355.5\text{ MJ}, 2.43\%, 1.76$ | $\sim 350\text{ MJ}, \beta_N\approx 1.8$ |
| Kinetic $W_{\rm th}, P_\alpha$ ($f_{\rm DT}=0.85, \alpha_T=1.22$) | $351.5\text{ MJ}, 102.0\text{ MW}$ ($P_{\rm fus}=510\text{ MW}$) | $350\text{ MJ}, 100\text{ MW}$ |
| Standing $W_\alpha$ (Bosch–Hale + slowing-down) | **$30.88\text{ MJ}$** ($8.78\%\,W_{\rm th}$, $\tau_{s0}=1.278\text{ s}$) | $\sim 25\text{--}35\text{ MJ}$ |
| Wall areas: OUT / TOP / IN / DIV | $278.9 / 223.6 / 173.8$ (FW $676.3$) / $135.5\text{ m}^2$ (total $811.8\text{ m}^2$) | $\sim 680 / 150\text{ m}^2$ |

Pre-disruption kinetic profiles use $T_{e0}=24.7\text{ keV}$, $T_{i0}=21.2\text{ keV}$, $n_{e0}=1.0\times 10^{20}\text{ m}^{-3}$ ($n_{e,\rm ped}=0.78\times 10^{20}\text{ m}^{-3}$, $u=1-\rho_{\rm pol}^2$, $n_e\propto u^{0.35}$, $T\propto u^{1.22}$), Bosch–Hale (1992) D–T reactivity, and exact steady-state slowing-down velocity sampling $f_0(v) \propto (v^3+v_c^3)^{-1} U(v_{\alpha 0}-v)$ ($E_{\alpha 0}=3.52\text{ MeV}$, $v_{\alpha 0}=1.303\times 10^7\text{ m/s}$, $\rho_\alpha=5.14\text{ cm}$, $\Omega_\alpha=2.52\times 10^8\text{ rad/s}$, $T_g=24.94\text{ ns}$). Note: finite-marker sampled run inventory $W_{\rm init,run}$ is $31.19\text{ MJ}$ at $N=4000$ ($+1.0\%$) and $30.94\text{ MJ}$ at $N=8000$ ($+0.2\%$), and `iter_eq_meta.json` retains the earlier $\alpha_T=1.05$ diagnostic integrals ($W_{\rm th}=383.4\text{ MJ}, P_\alpha=114.3\text{ MW}, W_\alpha=34.98\text{ MJ}$), whereas `alpha_tq.cpp` (all 103 run JSONs and this report) uses $\alpha_T=1.22$ ($351.5\text{ MJ}, 102.0\text{ MW}, 30.88\text{ MJ}$).

### 3.2 Strictly Divergence-Free 3D Stochastic Field & Faraday Electric Field

Using a branchless ghost-padded 2D natural cubic B-spline representation for $\psi(R,Z)$ (max node error $7.11\times 10^{-15}\text{ Wb/rad}$) and precomputed 2D toroidal-harmonic potentials $C_n(R,Z), S_n(R,Z)$ ($n=1\ldots N_{\rm tor}$):
$$\tilde{\psi}(R,\varphi,Z,t) = g(t)\sum_{n}\bigl[C_n(R,Z)\cos(n\varphi+\omega_n t) + S_n(R,Z)\sin(n\varphi+\omega_n t)\bigr],$$
with $\delta\mathbf{A} = (\tilde{\psi}/R)\hat{\varphi}$, $\delta B_R = -\frac{1}{R}\partial_Z\tilde{\psi}$, $\delta B_Z = +\frac{1}{R}\partial_R\tilde{\psi}$, $\delta B_\varphi = 0$, and exact Faraday inductive field $\mathbf{E}_{\rm 3D} = -\frac{1}{R}\partial_t\tilde{\psi}\hat{\varphi}$ (plus optional $E_{\varphi,0}(t) = -E_{\max}(1-e^{-t/t_{\rm TQ}})$ parallel to $I_p<0$). Because $B_\varphi<0$ and $B_Z>0$ at the outer midplane, field lines obey $d\theta/d\varphi = -1/q$, so resonant modes at $q=m/n$ take the form $\cos(m\theta_{\rm ell} + n\varphi + \chi_{mn})$ with $\theta_{\rm ell} = \mathrm{atan2}((Z-Z_{\rm ax})/(1.69\,a), R-R_{\rm ax})$ and $r_{\rm res}/m$ potential weighting so every resonant surface receives comparable radial $\delta B_r/B_0$. Amplitudes are auto-calibrated at plateau ($g=1$) to the true RMS radial field $\sqrt{\langle (\delta\mathbf{B}\cdot\nabla\psi / (|\nabla\psi| B_0))^2\rangle}$. The TQ pulse rises as $\sin(\frac{\pi}{2} t/(0.2t_{\rm TQ}))$, holds $g=1$ until $t_{\rm TQ}$, and decays as $e^{-(t-t_{\rm TQ})/t_{\rm TQ}}$.

### 3.3 Collisions & Integrators

Background plasma cools as $T_e(r,t)=T_f+[T_{e0}(r)-T_f]e^{-t/t_{\rm TQ}}$ (Lier 2023 Eq. 15) and optional mitigated density ramps as $n_e(r,t)=n_{e0}(r)+\max(0,n_{e,\rm post}-n_{e0})(1-e^{-t/(0.3t_{\rm TQ})})$. Importantly, we use the **exact Chandrasekhar function** $\psi(x)=\mathrm{erf}(x)-\frac{2}{\sqrt{\pi}}xe^{-x^2}$ ($x=v/v_{te}$), which is essential in cold post-TQ plasmas ($T_e=10\text{ eV}\implies v_{te}=1.87\times 10^6\text{ m/s}\ll v_{\alpha 0}$, so $\psi\to 1$ rather than $x^3$, avoiding a $\sim 300\times$ drag overestimate), dynamic classical/quantum Coulomb logarithms $\ln\Lambda_{ae}, \ln\Lambda_{ai}$, ion drag, and isotropic pitch-angle deflection $\nu_D(v)$. Alphas thermalizing below $2 v_{\rm th,\alpha}$ ($v_{\rm th,\alpha}=\sqrt{3T_e/m_\alpha}$, corresponding to $60\text{ eV}$ at $T_e=10\text{ eV}$, negligible vs $3.52\text{ MeV}$; for $t>0.5\,t_{\rm TQ}$) are booked cleanly as `fE_therm`.

- **GC:** Exact relativistic Littlejohn/Cary–Brizard guiding-center RK4 ($\Delta t = 200\text{ ns}$ headline; $50\text{ ns}$ for `barrier`).
- **Boris:** Relativistic Cartesian full-orbit Boris pusher ($\Delta t = 1.0\text{ ns}$, $\approx 25$ steps/$T_g$, collisions operator-split every $20\text{ ns}$).
- **ZOW:** Pure field-line streaming at constant speed $v_\parallel$ (with collisions), giving the exact zero-orbit-width / Rechester–Rosenbluth reference.

![ITER Q=10 equilibrium, q profile, and Poincaré maps](figures/fig1_equilibrium_poincare.png)

---

## 4. Verification & Benchmark Suite

All built-in checks (`./alpha_tq --test_limits`) and benchmarks pass:

| Check | Result | Reference / Expectation |
|---|---|---|
| Cubic B-spline max node error | $7.11\times 10^{-15}\text{ Wb/rad}$ | Machine precision |
| Max normalized $\|\nabla\cdot\mathbf{B}\|a/B$ (3D FD $h=10^{-4}\text{ m}$) | $3.83\times 10^{-9}$ (`global`), $1.17\times 10^{-8}$ (`core`) | Exact 0 (FD truncation) |
| Radial $\delta B_r/B_0$ profile (`[0–0.2..0.8–1.0]`, target $3\times 10^{-3}$) | `global`: $1.34, 1.66, 2.47, 3.70, 4.10\times 10^{-3}$ (`CHK 1b` box RMS $3.48\times 10^{-3}$, $+15.9\%$)<br>`core`: $2.15, 2.56, 3.17, 0.95, 0.0011\times 10^{-3}$ (box RMS $1.93\times 10^{-3}$) | Outward-rising ($3.1\times$ across $\rho=0\text{--}1$) global; shielded edge for `core` (calibrates on $\rho\in[0.18,0.60]$ vs box $[0.18,0.96]$) |
| Faraday $\|\nabla\times\mathbf{E}_{\rm 3D}+\partial_t\mathbf{B}\|/\|\partial_t\mathbf{B}\|$ (during ramp) | $7.94\times 10^{-5}$ | Exact 0 (FD truncation) |
| GC axisymmetric static ($0.1\text{ ms}, \Delta t=50\text{ ns}$) | $\|\Delta E\|/E_0=6.13\times 10^{-8}$, $\|\Delta P_\varphi\|/\|P_{\varphi 0}\|=7.66\times 10^{-8}$ | Exact invariant |
| Boris axisymmetric static ($50\ \mu\text{s}, \Delta t=0.5\text{ ns}$) | $\|\Delta E\|/E_0=3.36\times 10^{-14}$, $\|\Delta P_\varphi\|/\|P_{\varphi 0}\|=2.65\times 10^{-6}$ | Exact invariant |
| Ion $\nabla B$-drift sign (outer midplane) | $v_Z = -25{,}143\text{ m/s}$ | $<0$ (toward lower X-point) |
| Hot core $\tau_s$ ($24.7\text{ keV}, 10^{20}\text{ m}^{-3}$) | Analytic $1.278\text{ s}$ ($\ln\Lambda=19.06$); code $1/\nu_v(0.5v_{\alpha 0})=0.659\text{ s}$ | $1.278/(1+0.89)=0.676\text{ s}$ |
| Cold post-TQ thermalization ($E\to 1\%, t_{\rm TQ}=1\text{ ms}, T_f=10\text{ eV}$) | $6.15\text{ ms}$ ($10^{20}$), $4.28\text{ ms}$ ($10^{21}$) | Lier 2023 Sec. 5: $\approx 6.0\text{ ms}, 4.5\text{ ms}$ |
| Global energy balance `bal_err` (all converged ITER headline runs) | `ZOW`: $\le 5\times 10^{-16}$; `Boris`: $\le 8\times 10^{-8}$; `GC`: $\le 7.4\times 10^{-4}$ (barrier `dt=50ns`; note `f_tftr_1e-2` $1.29\times 10^{-3}$, superseded `b_barrier_2e-2` `dt=200ns` $-2.29\times 10^{-2}$, unconverged `e_dt_gc_4e-7` $-1.50\times 10^{-3}$) | Exact 0 |

**Cylindrical Rechester–Rosenbluth benchmark (`rr_cyl`, $t=0.02\text{ ms}$, isotropic `mono_35`, $\rho_0=0.5$, $q=1.575$):** subtracting the pure banana-excursion oscillation variance at $\delta B=0$ ($D_{\rm GC,0}=383.5\text{ m}^2/\text{s}$, $D_{\rm ZOW,0}=0$), excess guiding-center diffusivity $D_{\rm GC}-D_{\rm GC,0}$ matches ZOW across nearly two decades ($67.6$ vs $61.8$, $307.9$ vs $259.3$, $774.9$ vs $673.7$, $2477$ vs $2941$, $3520$ vs $4649\text{ m}^2/\text{s}$ for $\delta B_r/B_0 = 1,2,3,5,8\times 10^{-3}$; ratio $0.76\text{--}1.19$), scaling as $(\delta B_r/B_0)^2$ at $0.31\text{--}0.59\times D_{\rm RR,iso}$ ($D_{\rm RR,iso}=\frac{1}{2}\pi q R v_{\alpha 0}(\delta B_r/B_0)^2$; Fig. 5d).

**TFTR machine-size check (Zweben et al. 1999, $R_0=2.52\text{ m}, a=0.87\text{ m}, B_0=5\text{ T}, q_0=1.0, q_a=3.5$, $N=2500$):** quiescent axisymmetric first-orbit loss is **$3.25\pm 0.50\%$** ($f_N=1.64\%$), jumping to **$49.2\%$** at $\delta B_r/B_0=3\times 10^{-3}$ (**69×** larger than ITER's $0.71\%$ at identical $\delta B_r/B_0$!) and **$96.7\%$** at $10^{-2}$ (vs ITER's $26.4\%$), qualitatively reproducing TFTR's huge disruption loss surge and strong $1/R$–$I_p$ size scaling.

---

## 5. Main Results

![Lost alpha energy fraction vs dB/B0 and Boris vs GC vs ZOW](figures/fig2_loss_vs_dB_topology.png)

### 5.1 Amplitude & Topology Sweep (Suite B, GC, $t_{\rm TQ}=1.5\text{ ms}$, $t_{\rm end}=6\text{ ms}$)

Full numbers are in [results_tables.md](file://results_tables.md). Key cases (binomial SE scaled by $\langle E_{\rm hit}\rangle/\langle E_0\rangle$):

| Case | $\delta B_r/B_0$ | $N$ | $f_{E,\rm loss}$ [%] | $W_{\rm loss}$ [MJ] | $f_{E,\rm coll}$ [%] | OUT / TOP / IN / DIV [%] | $u_{\rm peak}^{72\times 36}$ [MJ/m²] | $\mathrm{PF}_{\rm all}^{72\times 36}$ | `bal_err` |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `b_axisym` | 0 | 10000 | 0.00 | 0.00 | 46.70 | 0 / 0 / 0 / 0 | 0.00 | — | $-7.7\times 10^{-5}$ |
| `b_global_1e-3` | $10^{-3}$ | 1500 | 0.00 | 0.00 | 46.66 | 0 / 0 / 0 / 0 | 0.00 | — | $-8.0\times 10^{-5}$ |
| `b_global_3e-3` | $3\times 10^{-3}$ | 2500 | $0.71\pm 0.16$ | 0.22 | 46.76 | 0.07 / 0.05 / 0.42 / 0.18 | 0.11 | 396 | $-8.7\times 10^{-5}$ |
| `b_global_6e-3` | $6\times 10^{-3}$ | 3000 | $6.32\pm 0.44$ | 1.99 | 44.36 | 2.09 / 0.56 / 2.52 / 1.15 | 0.28 | 115 | $-4.2\times 10^{-5}$ |
| `b_global_1e-2` | $10^{-2}$ | 4000 | $26.44\pm 0.74$ | 8.25 | 36.96 | 8.61 / 3.20 / 9.77 / 4.86 | 0.58 | 57.3 | $+1.8\times 10^{-5}$ |
| `b_global_1.5e-2` | $1.5\times 10^{-2}$ | 2500 | $46.50\pm 1.08$ | 14.70 | 28.30 | 20.81 / 3.61 / 16.36 / 5.72 | 0.70 | 38.6 | $+1.3\times 10^{-4}$ |
| `b_global_2e-2` | $2\times 10^{-2}$ | 3000 | $55.24\pm 0.96$ | 17.37 | 24.34 | 24.24 / 3.75 / 20.90 / 6.35 | 0.71 | 33.2 | $+3.6\times 10^{-4}$ |
| `b_core_2e-2` | $2\times 10^{-2}$ | 1500 | 0.00 | 0.00 | 53.73 | 0 / 0 / 0 / 0 | 0.00 | — | $-3.8\times 10^{-4}$ |
| `b_barrier_1e-2_dt50` | $10^{-2}$ | 1500 | $0.52\pm 0.20$ | 0.16 | 60.40 | 0.00 / 0.00 / 0.01 / 0.51 | 0.17 | 824 | $-2.2\times 10^{-5}$ |
| `b_barrier_2e-2_dt50` | $2\times 10^{-2}$ | 1500 | $19.22\pm 1.17$ | 6.06 | 55.31 | 4.89 / 1.35 / 6.10 / 6.89 | 1.16 | 155 | $-7.4\times 10^{-4}$ |
| `b_lown_1e-2` | $10^{-2}$ | 3000 | $20.63\pm 0.75$ | 6.49 | 37.42 | 4.55 / 4.46 / 8.42 / 3.20 | 0.58 | 73.0 | $-2.5\times 10^{-4}$ |
| `b_lown_2e-2` | $2\times 10^{-2}$ | 2000 | $52.00\pm 1.14$ | 16.45 | 26.12 | 21.94 / 7.86 / 14.65 / 7.56 | 0.76 | 37.8 | $-5.7\times 10^{-6}$ |
| `b_n1_1e-2` | $10^{-2}$ | 1500 | $0.88\pm 0.25$ | 0.28 | 46.62 | 0.36 / 0.00 / 0.16 / 0.36 | 0.15 | 439 | $-1.2\times 10^{-4}$ |
| `b_n1_2e-2` | $2\times 10^{-2}$ | 1500 | $31.20\pm 1.27$ | 9.84 | 34.22 | 12.20 / 1.52 / 12.51 / 4.97 | 0.78 | 64.4 | $-2.4\times 10^{-4}$ |
| `b_rot1k_1e-2` | $10^{-2}$ | 1500 | $23.67\pm 1.14$ | 7.46 | 37.69 | 7.25 / 4.14 / 8.31 / 3.97 | 0.50 | 54.8 | $-5.1\times 10^{-5}$ |

### 5.2 Time Scale, Spectrum & 2D Wall Footprint

![Time-resolved alpha power, cumulative loss, and energy spectrum](figures/fig3_time_and_energy.png)
![2D wall fluence maps and regional partitioning](figures/fig4_wall_footprint_2d.png)

- **Origin of lost alphas:** At global $10^{-2}$, lost markers originate from $\rho_0$: $p_{10}=0.22$, median $0.48$, $p_{90}=0.69$ ($\min=0.01$); at $3\times 10^{-3}$, only outer-mid-radius alphas ($\rho_0\in[0.62,0.81]$) escape.
- **Strike geometry & peaking decomposition (`72×36`):**
  - `b_global_1e-2` ($n_{\rm hits}=964$): `wetted(>=10% peak) = 47.9 m²` ($5.9\%$ of wall), peak pixel `(ib=57, jb=17)` $u_{\rm peak}=0.5819\text{ MJ/m}^2$ ($\mathrm{PF}_{\rm all}=57.29$), adjacent to max toroidally averaged row `ib=58` ($\bar{u}_{\rm pol}=0.1008\text{ MJ/m}^2$, $\mathrm{PF}_{\rm pol}=9.92$, same-row $\mathrm{PF}_{\rm tor}=4.49$, effective $u_{\rm peak}/\bar{u}_{\rm pol}=5.77$, so $9.92\times 5.77 = 57.29$).
  - `b_lown_1e-2` ($n_{\rm hits}=608$): `wetted = 39.5 m²` ($4.9\%$), $\mathrm{PF}_{\rm pol}=9.73$, same-row $\mathrm{PF}_{\rm tor}=7.50$ (`ib=0`, $9.73\times 7.50 = 73.00$; stronger toroidal peaking from dominant $n=1,2$ helical structure).
  - `b_global_2e-2` ($n_{\rm hits}=1579$): `wetted = 78.7 m²` ($9.7\%$), peak pixel `(ib=54, jb=12)` vs max row `ib=2` ($\mathrm{PF}_{\rm pol}=4.54$, same-row $\mathrm{PF}_{\rm tor}=5.88$, effective $u_{\rm peak}/\bar{u}_{\rm pol}=7.30$, so $4.54\times 7.30 = 33.16$).
- **Ohmic acceleration at large $E_{\varphi,0}$:** At $E_{\varphi,0}=30\text{ V/m}$ (`c_Ephi0_30`), $f_{E,\rm elec}=+28.9\%$ net positive work (second-order acceleration $\langle(v+\Delta v)^2-v^2\rangle/v^2 = (q E t/(m_\alpha v))^2$), raising $f_{E,\rm rem}$ from $36.6\%$ to $55.5\%$ while raising wall loss only from $26.44\%$ to $29.78\%$. At realistic TQ fields ($5\text{--}15\text{ V/m}$), $f_{E,\rm loss}=28.0\text{--}28.1\%$.
- **Other sensitivities around global $10^{-2}$:** `Tf = 5 eV` ($28.37\%$) and `50 eV` ($28.39\%$) match $10\text{ eV}$ within $2\text{ pp}$ (Chandrasekhar $\psi\to 1$); removing Faraday `E_3D` gives $27.39\%$; collisionless gives $29.03\%$; mono-energetic $3.52\text{ MeV}$ overestimates loss at $32.56\%$ ($+6.1\text{ pp}$).

### 5.3 Full-Orbit Boris vs GC vs ZOW (Suite D, matched `seed=12345`, $t_{\rm end}=1.0\text{ ms}$)

| Case | $N$ | ZOW $f_E$ [%] | GC $f_E$ [%] | Boris $f_E$ [%] | Boris/GC | Boris $\langle\theta_{\rm inc}\rangle$ | GC $\langle\theta_{\rm inc}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `axisym 0` | 400 | 0.00 | 0.00 | 0.00 | — | — | — |
| `global 6e-3` | 200 | 8.59 | $6.68\pm 1.54$ | $6.46\pm 1.61$ | **0.967** | $37.4^\circ$ | $20.2^\circ$ |
| `global 1e-2` | 250 | 23.56 | $15.51\pm 2.20$ | $15.03\pm 2.08$ | **0.969** | $27.0^\circ$ (med $20.7^\circ$) | $18.2^\circ$ (med $11.8^\circ$) |
| `global 2e-2` | 200 | 66.82 | $48.39\pm 3.51$ | $49.02\pm 3.52$ | **1.013** | $31.2^\circ$ | $18.2^\circ$ |
| `lown 1e-2` | 200 | 29.20 | $17.49\pm 2.49$ | $17.24\pm 2.56$ | **0.986** | $25.3^\circ$ | $15.6^\circ$ |

(Full $t_{\rm end}=6\text{ ms}$ GC/ZOW ratios across 8 cases in `results_tables.md` span `0.578–0.767`.)

---

## 6. Convergence, Ensemble Variance & Limitations

![Sensitivity, convergence in N and dt, and cylindrical RR benchmark](figures/fig5_sensitivity_convergence.png)

- **Particle count $N$ (global $10^{-2}$, GC, $6\text{ ms}$):** $N=500\to 1000\to 2000\to 4000\to 8000$ yields $f_{E,\rm loss} = 27.53\pm 2.11,\; 28.84\pm 1.53,\; 27.65\pm 1.06,\; 26.44\pm 0.74,\; \mathbf{26.38\pm 0.53\%}$. Meanwhile $u_{\rm peak}^{36\times 18} = 0.36\to 0.26$, $u_{\rm peak}^{72\times 36} = 0.92\to 0.50$, and $u_{\rm peak}^{144\times 72} = 3.44\to 1.03\to 0.99\text{ MJ/m}^2$ ($N=500\to 4000\to 8000$), showing both real narrow helical ribbons ($\mathrm{PF}$ grows with finer bins) and finite-$N$ shot-noise convergence between $N=4000$ and $N=8000$.
- **GC time step $\Delta t$ (global $10^{-2}$, $t_{\rm end}=3\text{ ms}$, $N=1500$):** $400\text{ ns}\to 21.19\%$ (unconverged, `bal=-1.5e-3`); **$200\text{ ns}\to 29.08\%$** (`bal=+2.0e-4`); $100\text{ ns}\to 29.36\%$; **$50\text{ ns}\to 29.22\%$** (`bal=+4.5e-5`). At the steeper `barrier` tanh edge, $\Delta t=200\text{ ns}$ gave `bal=-2.3e-2` ($17.20\%$), motivating the reported $\Delta t=50\text{ ns}$ runs (`bal=-2.2e-5` at $10^{-2}$, $-7.4\times 10^{-4}$ at $2\times 10^{-2}$).
- **Boris time step $\Delta t$ (global $10^{-2}$, $0.5\text{ ms}$, $N=100$):** $2\text{ ns}\to 10.55\%$ (unconverged); **$1\text{ ns}\to 5.94\%$** (`bal=1.3e-10`); **$0.5\text{ ns}\to 6.04\%$** (`bal=4.3e-9`).
- **Mode truncation (global $10^{-2}$):** `global_narrow` ($n=1\text{--}3$, 10 modes): $28.37\pm 1.07\%$; `global` ($n=1\text{--}5$, 24 modes): $26.44\pm 0.74\%$; `global_wide` ($n=1\text{--}6$, 35 modes): $34.29\pm 1.16\%$ (modest sensitivity to edge $q\approx 3$ mode overlap, comparable to 5-seed phase variance!).
- **MHD phase ensemble (5 independent seeds at $10^{-2}$):** `global`: **$32.33\pm 5.12\%$** ($10.18\pm 1.64\text{ MJ}$, $u_{\rm peak}^{72\times 36}=0.76\pm 0.22\text{ MJ/m}^2$, $\mathrm{PF}_{72}=59.9\pm 9.1$); `lown`: **$21.91\pm 3.28\%$** ($6.91\pm 1.04\text{ MJ}$, $u_{\rm peak}^{72\times 36}=0.55\pm 0.13\text{ MJ/m}^2$, $\mathrm{PF}_{72}=64.6\pm 12.1$). Phase realization dominates over marker-count noise! Independent verification with 6 additional phase seeds (`111,222,555,777,888,999`, $N=600\text{--}1000$) yielded `[37.07, 39.14, 13.11, 36.81, 27.61, 37.73]%` ($31.9\pm 10.1\%$; combined 11-seed $32.1\pm 7.8\%$, median $36.4\%$, range $13.1\text{--}39.1\%$), confirming the $\sim 32\%$ mean while showing occasional sticky-phase realizations (e.g., `seed=555`: $13.1\%$, $D_{\rm eff}=8.6\text{ m}^2/\text{s}$) fall well below the 5-seed $\pm 5.1\%$ band.
- **Key limitations:** (1) Synthetic divergence-free TQ fields (not self-consistent 3D JOREK/NIMROD MHD dumps) — field topology (`core` vs `barrier` vs `global`) drives the largest uncertainty ($0\text{--}55\%$); (2) no self-consistent alpha-driven TAE/wave-particle transport; (3) smooth axisymmetric 2D wall contour (no 3D blanket-module castellation, leading edges, or port recesses, which would locally raise $\mathrm{PF}$); (4) no bound-electron stopping in partially ionized Ne/Ar mitigation plumes; (5) fixed `q` profile during the TQ (no current-profile flattening spike); (6) modest `N=200–250` in full-orbit Boris checks (sufficient for `±2–3.5 pp` $f_{E,\rm loss}$ agreement, not for Boris `u_peak`).

---

## 7. Reproduction Command

From `submission/PC-011271`:
```bash
bash reproduce.sh
```
This rebuilds `iter_eq.bin`, compiles `alpha_tq.cpp` (`g++ -O3 -march=native -fopenmp -std=c++17`), runs the built-in verification suite (`--test_limits`) on `global` and `core`, executes `run_suite.py` on 3 cores (resume-safe; skips existing JSONs — total runtime from scratch ~70 min; delete `data/*_summary.json` for a clean rerun), and runs `analyze.py` to regenerate `results_tables.json`, `results_tables.md`, and all 5 figures in `figures/`. To regenerate only tables and figures from the saved compact data in `<5 s`:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze.py
```
