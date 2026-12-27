# PC-002298: Magnetic Field Strength, Multipole Geometry, and Accretion Regime of Ultraluminous X-Ray Pulsars

## 1. Executive Summary & Main Claim

We construct a self-consistent, 4-module coupled physical feasibility and necessity-bound framework unifying:
1. **Supercritical disk–magnetosphere boundary & multi-torque envelope** (`src/disk_magnetosphere.py`): exact numerical solution of the Chashkina et al. (2019, arXiv:1902.04609) 5-ODE radiation-pressure + heat-advection + disk-wind boundary-value eigenvalue problem for $R_M(B_{\rm dip}, \dot{M}_0, P)$, $\dot{M}_{\rm in}/\dot{M}_0$, and $R_{\rm sph}$, coupled to a 5-model accretion torque envelope (Ghosh & Lamb 1979; Wang 1995; Kluźniak & Rappaport 2007; conservative min/max envelopes) plus propeller transition and off-state spin-down bounds (Davies & Pringle 1981; Parfrey et al. 2016; Fürst et al. 2023).
2. **Multipolar supercritical accretion-column solver** (`src/multipole_column.py`): exact cold-plasma magnetized Thomson X/O-mode Rosseland mean opacities $\kappa_{\parallel,\perp}(B, T)$ (Kaminker et al. 1982; Mushtukov et al. 2015, arXiv:1506.03600; Brice et al. 2021, arXiv:2104.06138), exact axisymmetric flux-function geometry $\Psi(r,\theta)$ for aligned dipole + octupole ($l=3$) and dipole + quadrupole ($l=2$) fields ($\nabla\cdot\mathbf{B}=0$ to $<7\times 10^{-10}$), and iterative 2D sinking-column radiative transfer yielding $L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$.
3. **3D Monte Carlo wind-funnel radiative transfer** (`src/funnel_mc.py`): single-pass multi-$\tau_{\rm lt}$ Numba ray-tracing through cylindrical and conical optically thick outflow funnels ($H_f/R_M \in [0, 80]$, $v_w \in [0, 0.15c]$, GR light-bending $u_{\rm GR} = r_s/r_{\rm em} = 0.25$, fan and pencil beams $n=2,4$, exact log-polar binning down to $1-\mu = 5\times 10^{-4}$ / $1.8^\circ$, and shot-noise-debiased Fourier pulsed fractions) with exact photon path-length arrival-time phase smearing $\tau_{\rm lt} = H_f/(cP_{\rm spin})$, producing the joint beaming–pulsed-fraction Pareto frontier $\text{PF}_{\rm max}(a_{\rm beam}, \tau_{\rm lt})$ and maximum funnel beaming $a_{\rm max}(H_f/R_M)$.
4. **Coupled 2D $(B_{\rm dip}, a_{\rm beam})$ feasibility & exclusion mapping** (`src/joint_analysis.py`) across all 7 confirmed PULXs (**NGC 5907 ULX-1**, **M82 X-2**, **NGC 7793 P13**, **M51 ULX-7**, **NGC 300 ULX1**, **NGC 1313 X-2**, and empirical blind validation anchor **Swift J0243.6+6124**) across **12 systematic sensitivity scenarios** (fan-beam, 95th-percentile PF, mixed polarization $f_X=0.7$, thin penetration wall $\zeta=0.1$, quadrupole $l=2$, strong Shakura–Sunyaev wind, no-propeller, M82 X-2 with/without contested $\dot{P}_{\rm orb}$, exact QED relativistic Landau levels $B_Q=4.414\times 10^{13}\text{ G}$, and massive $2.0\,M_\odot$, $12\text{ km}$ NS).

**Key Quantitative Findings (exact numbers from `results/pulx_bounds.json`):**
- **Self-consistent beaming ceiling & refutation of strong beaming ($a \sim 20\text{--}100$):** Because the beaming amplification factor $a_{\rm beam} = L_{\rm iso}/L_{\rm int} = 1/b$ enters simultaneously in $L_{\rm int}$, $\dot{M}_{\rm in}$, $R_M$, $R_{\rm sph}$, torque $|\dot{P}_{\rm on}|$, and funnel $\text{PF}_{\rm max}$, strong beaming ($a \gtrsim 15\text{--}100$, Lasota & King 2023, arXiv:2309.00034) is ruled out in every rapidly spinning-up or strongly pulsed ULXP. Spin-up torque alone enforces $a_{\rm beam} \le 6.14$ (NGC 7793 P13), $\le 8.11$ (NGC 300 ULX1), $\le 31.3$ (NGC 5907 ULX-1), and $\le 1.10$ (Swift J0243.6+6124). The 3D MC funnel PF bound (even allowing unconstrained funnel depths up to $H_f/R_M=80$) restricts $a_{\rm beam} \le 11.8$ (NGC 5907 ULX-1), $\le 12.9$ (M82 X-2), $\le 6.1$ (NGC 7793 P13), $\le 13.5$ (M51 ULX-7), $\le 3.05$ (NGC 300 ULX1), and $\le 14.2$ (NGC 1313 X-2). Crucially, inside the Chashkina+19 advection-stabilized disk, high-$B_{\rm dip}$ systems ($\mu_{30} \gtrsim 5$) satisfy $\dot{m}_{\rm in} < \dot{m}_{\rm cr} \approx 2000\,\mu_{30}^{4/9}$, so $R_M > R_{\rm sph}$ and no supercritical disk-wind funnel launches ($a_{\rm beam} \le 2.9$ across all beams, $\le 1.3$ for GR fan beams).
- **Source-by-source classification of multipole vs. beaming requirements:**
  1. **NGC 5907 ULX-1 — Strong surface multipoles REQUIRED (pure dipole excluded in 10/10 self-consistent `FULL` scenarios and 7/10 unconstrained-funnel `PF_ONLY` scenarios):** Fiducial `FULL` pure-dipole deficit $\mathcal{D}_{\rm dip} = 4.18$, $B_{\rm dip} \in [1.40, 3.07]\times 10^{13}\text{ G}$ (tightly anchored by the 2017–2020 propeller spin-down of Fürst et al. 2023, arXiv:2302.03425), $a_{\rm beam} \in [1.0, 2.9]$, requiring $(B_{\rm surf}/B_{\rm dip})_{\rm min} = 6.09$ ($B_{\rm surf,min} = 1.87\times 10^{14}\text{ G}$). Across all 10 `FULL` sensitivity variants (including strong SS73 wind, thin wall $\zeta=0.1$, no-propeller, quadrupole $l=2$, $2.0\,M_\odot$ NS, and QED Landau $B_Q$), $\mathcal{D}_{\rm dip} \in [2.39, 8.83]$, $(B_{\rm surf}/B_{\rm dip})_{\rm min} \in [3.28, 13.60]$, and $B_{\rm surf,min} \in [1.16, 4.17]\times 10^{14}\text{ G}$. Even dropping disk-funnel self-consistency (`PF_ONLY`), fiducial, fan-beam, p95, $f_X=0.7$, $l=2$, QED $B_Q$, and $2\,M_\odot$ still exclude pure dipoles ($\mathcal{D}_{\rm dip} \in [1.02, 1.30]$, $(B_{\rm surf}/B_{\rm dip})_{\rm min} \in [1.03, 1.64]$).
  2. **Swift J0243.6+6124 — Blind validation PASSED (146 keV CRSF held out):** Using only $P, \dot{P}, L_{\rm iso}, \text{PF}$, and non-propeller $L_{\rm min}=6\times 10^{35}\text{ erg s}^{-1}$, the fiducial solver excludes a pure dipole ($\mathcal{D}_{\rm dip}=1.18$, $a_{\rm beam} \in [1.0, 1.1]$), infers $B_{\rm dip} \in [4.13, 5.91]\times 10^{12}\text{ G}$ and $(B_{\rm surf}/B_{\rm dip})_{\rm min} = 2.20$ ($2.48$ with QED Landau), predicting $B_{\rm surf,min} = 1.30\times 10^{13}\text{ G}$ ($1.47\times 10^{13}\text{ G}$ with QED Landau)—matching Kong et al. (2022, arXiv:2206.04283)'s held-out Insight-HXMT 146 keV CRSF ($B_{\rm surf} \ge 1.6\times 10^{13}\text{ G}$) to within 8–19%.
  3. **NGC 7793 P13 — Multipoles required under self-consistent disk-funnel coupling (9/10 `FULL` scenarios), degenerate with moderate beaming ($a \approx 3.5\text{--}6.1$) if unconstrained funnel or $\zeta=0.1$ allowed:** Fast spin $P=0.417\text{ s}$ caps $B_{\rm dip} \le 9.08\times 10^{12}\text{ G}$ ($[3.90\times 10^{11}, 9.08\times 10^{12}]\text{ G}$), yielding fiducial `FULL` $\mathcal{D}_{\rm dip}=1.15$, $(B_{\rm surf}/B_{\rm dip})_{\rm min}=2.86$, $B_{\rm surf,min}=2.02\times 10^{13}\text{ G}$ (fan-beam: $\mathcal{D}_{\rm dip}=2.54$, $(B_{\rm surf}/B_{\rm dip})_{\rm min}=5.66$, $B_{\rm surf,min}=5.14\times 10^{13}\text{ G}$; $2\,M_\odot$ excludes pure dipoles even in `PF_ONLY` with $(B_{\rm surf}/B_{\rm dip})_{\rm min}=1.97$). Its flux-independent spin-up ($\dot{P}=-3.8\times 10^{-11}\text{ s s}^{-1}$) and rising PF at lower flux (Fürst et al. 2021, arXiv:2105.04229) independently diagnose geometric/wind occultation rather than a propeller $\dot{M}$ drop.
  4. **M82 X-2, M51 ULX-7, NGC 300 ULX1, NGC 1313 X-2 — Pure dipoles remain feasible (multipoles optional, strong beaming excluded in NGC 300 ULX1):**
     - **M82 X-2:** Without contested $\dot{P}_{\rm orb}$, pure dipoles are viable for $B_{\rm dip} \in [2.02, 4.71]\times 10^{13}\text{ G}$ ($a_{\rm beam} \in [1.0, 2.9]$ in `FULL`, $\mathcal{D}_{\rm dip}=0.48$; multipolar range $B_{\rm dip} \in [8.46\times 10^{12}, 4.71\times 10^{13}]\text{ G}$, consistent with Liu 2023's $1.2\times 10^{13}\text{ G}$ with mild multipoles or $a\sim 2\text{--}4$). Imposing Bachetti et al. (2022, arXiv:2112.00339)'s conservative orbital-decay rate $\dot{M}_0 \ge 100\,\dot{M}_{\rm Edd,acc}$ renders BOTH `chashkina` and `strong_wind_ss73` infeasible at $L_{\rm iso}=10^{40}\text{ erg s}^{-1}$, showing that either $>70\%$ of $\dot{M}_0$ is expelled outside $R_M$ or orbital decay includes non-conservative magnetic braking (Chen 2024) / period noise (King & Lasota 2021, arXiv:2112.03779).
     - **M51 ULX-7:** Long $P=2.798\text{ s}$ admits pure dipoles across all 10 scenarios at $B_{\rm dip} \in [1.73, 6.74]\times 10^{13}\text{ G}$ ($\mathcal{D}_{\rm dip}=0.14$).
     - **NGC 300 ULX1:** High $\text{PF}=60\%$ excludes strong beaming ($a_{\rm max}(\text{PF})=3.05$; $1.4$ at p95) and even rules out pure GR fan beams ($\text{PF}_{\rm fan,max}=45.8\%$), confirming a pencil/hybrid beam; long $P=31.6\text{ s}$ permits pure dipoles ($\mathcal{D}_{\rm dip}=0.01$, $B_{\rm dip}\gtrsim 5.5\times 10^{12}\text{ G}$).
     - **NGC 1313 X-2:** Weak $\text{PF}=5\%$ and orbital-dominated $\dot{P}$ (Sathyaprakash et al. 2019, arXiv:1906.00640) allow both moderate beaming ($a \le 14.2$, $B_{\rm dip} \sim 10^{12}\text{ G}$) and pure high dipoles ($B_{\rm dip} \in [2.38, 5.44]\times 10^{13}\text{ G}$, $a \le 2.9$).

---

## 2. Observational Catalog & Verified Inputs (`data/pulx_catalog.json`)

Every observational input was verified directly against opened primary arXiv papers (resolving two literature pitfalls: King et al. 2023 Table 2 mixes $\dot{\nu}=2.2\times 10^{-10}\text{ Hz s}^{-1}$ into the $\dot{P}$ column for Swift J0243.6+6124 where true $\dot{P}=-P^2\dot{\nu}=-2.2\times 10^{-8}\text{ s s}^{-1}$, and NGC 1313 X-2's instantaneous $\dot{f}\sim 10^{-8}\text{ Hz s}^{-1}$ is orbital-acceleration dominated per Sathyaprakash+19 so its spin torque is left unconstrained).

| Source | $P$ (s) | $\dot{P}_{\rm on}$ ($\text{s s}^{-1}$) | $L_{\rm iso,on}$ [$L_{\rm range}$] ($10^{39}$ erg/s) | $\text{PF}_{\rm obs}$ [min] | High-to-Low / Off-State Data | Primary Opened Refs |
|---|---:|---:|---:|---:|---|---|
| **NGC 5907 ULX-1** | 1.137 | $-2.0\times 10^{-9}$ [$[-5,-0.8]\times 10^{-9}$] | 100 [60–200] | 20% [15%] | Confirmed propeller spin-down $\dot{P}_{\rm off}=+1.2\times 10^{-9}$, $L_{\rm prop}\in[1.0,2.5]\times 10^{39}$ | Fürst+23 (`2302.03425`), Erkut+20 (`2007.08102`), King+23 (`2302.10605`) |
| **M82 X-2** | 1.372 | $-2.0\times 10^{-10}$ [$[-3,-0.5]\times 10^{-10}$] | 10 [8–20] | 15% [10%] | Bimodal $40\times$ drop ($0.25\text{--}10\times 10^{39}$); secular spin-down $+3.8\times 10^{-12}$; optional $\dot{P}_{\rm orb}/P_{\rm orb}=-8\times 10^{-6}\text{ yr}^{-1}$ | Tsygankov+16 (`1507.08288`), Bachetti+22 (`2112.00339`), Liu 23 (`2312.16770`) |
| **NGC 7793 P13** | 0.417 | $-3.8\times 10^{-11}$ [$[-4.5,-2.0]\times 10^{-11}$] | 7 [5–10] | 20% [18%] | Flux-independent spin-up across $>10\times$ drop; PF rises to $\sim 35\text{--}40\%$ at low flux | Fürst+21 (`2105.04229`), King+23 (`2302.10605`) |
| **M51 ULX-7** | 2.798 | $-2.4\times 10^{-10}$ [$[-10,-2.0]\times 10^{-10}$] | 7 [5–10] | 15% [5%] | Extended off-state ($L_{\rm prop}\in[0.2,1.0]\times 10^{39}$), 2 d orbit dips | Rodríguez Castillo+20 (`1906.04791`), Vasilopoulos+21 (`2102.07996`) |
| **NGC 300 ULX1** | 31.6 | $-5.56\times 10^{-7}$ [$[-6.0,-1.75]\times 10^{-7}$] | 4.7 [3–5] | 60% [50%] | Transient decay to $\sim 10^{37}$ erg/s (no propeller, far from $R_{\rm co}$) | Chashkina+19 (`1902.04609`), Erkut+20 (`2007.08102`), King+23 (`2302.10605`) |
| **NGC 1313 X-2** | 1.458 | Unconstrained (orbital) | 15 [10–20] | 5% [4%] | No sharp propeller step detected | Sathyaprakash+19 (`1906.00640`), King+23 (`2302.10605`) |
| **Swift J0243.6+6124** *(anchor)* | 9.833 | $-2.2\times 10^{-8}$ [$[-2.5,-1.8]\times 10^{-8}$] | 2.0 [1.5–2.2] | 35% [25%] | Non-propeller down to $6\times 10^{35}$ erg/s; **HELD-OUT CRSF:** 146 keV ($B_{\rm surf}\ge 1.6\times 10^{13}$ G) | Kong+22 (`2206.04283`), Poutanen+24 (`2405.08107`), Erkut+20 (`2007.08102`) |

---

## 3. Physical Model & Mathematical Formulation

### 3.1 Module 1: Supercritical Disk–Magnetosphere 5-ODE & Multi-Torque Envelope (`src/disk_magnetosphere.py`)
We solve the dimensionless 5-ODE system of Chashkina et al. (2019, arXiv:1902.04609, Eqs. C.15–C.26) for $y(r) = [w_{r\phi}, \dot{m}, \omega, t_c, \ln\tau]$ (with $r=R/R_g$, $\mu_{30}=\mu/10^{30}\text{ G cm}^3$, $\mu = B_{\rm dip} R_*^3/2$, $\dot{m}_{\rm Ch}=\dot{M}/(4\pi G M / c\kappa_T)$, $\alpha=0.1$, $k_t=0.5$, $\epsilon_w=0.5$, $n=1$, $\psi=1$), replacing the discontinuous step at $H/R=1$ with a $C^\infty$ switch $\epsilon_w(H/R) = \frac{1}{2}\epsilon_w[1+\tanh((H/R-1)/0.03)]$. Shooting inward from an exact sub-Keplerian Shakura–Sunyaev outer boundary ($w_{r\phi}^{\rm out} = 2\dot{m}_0 r_{\rm out}^{-3/2} f_{\rm wrf}$, $\omega_{\rm out}$ solving $d\omega/dr|_{r_{\rm out}}=0$) to $r_{\rm in}=\xi r_A$ satisfies the two inner magnetic-balance BCs (Eqs. C.15–C.16) to residual $<10^{-5}$ with 100.0% convergence across the entire $6\times 7$ grid $\mu_{30}\in[0.05, 300]$, $\dot{m}_0\in[5, 10^5]$ (and fastness boost $\xi_{\rm eff}(\omega_s) = \xi_{\rm slow}(1 + 0.38\omega_s^2)$ per Chashkina+19 Fig. 5).

To ensure torque-model independence, the spin-up torque $N = n(\omega_s)\dot{M}_{\rm in}\sqrt{GM R_M}$ ($\omega_s=(R_M/R_{\rm co})^{3/2}$) is evaluated across the full envelope of 5 prescriptions: Ghosh & Lamb (1979), Wang (1995), Kluźniak & Rappaport (2007), $n_{\rm min} = 1 - \omega_s/0.95$, and $n_{\rm max} = 1.4(1 - \omega_s/0.98)$. For NGC 5907 ULX-1's off-state spin-down ($\dot{P}_{\rm off}=+1.2\times 10^{-9}\text{ s s}^{-1}$), Davies & Pringle (1981) subsonic propeller ($N_{\rm SSP}=\mu^2/R_{\rm co}^3$) yields $B_{\rm dip,pole}=1.38\times 10^{13}\text{ G}$ ($B_{\rm eq}=6.90\times 10^{12}\text{ G}$) and Parfrey et al. (2016) open-flux wind ($N_{\rm PSB}=\mu^2/(R_{\rm co}^2 R_{\rm lc})$) yields $B_{\rm dip,pole}=7.52\times 10^{13}\text{ G}$.

### 3.2 Module 2: Magnetized Rosseland Opacity & Multipolar Accretion Column (`src/multipole_column.py`)
We compute the exact cold-plasma X-mode ($j=1$) and O-mode ($j=2$) magnetic Thomson scattering cross-sections $\sigma_j(E,\mu)$ (Kaminker et al. 1982; Harding & Lai 2006) with thermal Doppler resonance damping $\gamma_{\rm eff} = \max(\gamma_{\rm nat}, 0.25\sqrt{2kT/m_e c^2})$, integrated by composite Gauss–Legendre quadrature ($N_E=96, N_\mu=32$) for $\kappa_{\parallel,\perp}^{(1,2)}(B, T)$ and mixed via $\kappa^{-1} = f_X/\kappa^{(1)} + (1-f_X)/\kappa^{(2)}$ ($f_X=1.0$ fiducial, $0.7$ sensitivity; non-relativistic $E_{\rm cyc}=11.577 B_{12}\text{ keV}$ fiducial and relativistic Landau $E_{\rm cyc}=m_e c^2(\sqrt{1+2B/B_Q}-1)$ sensitivity).

For aligned dipole + multipole ($l=3$ octupole or $l=2$ quadrupole, $B_{\rm surf}=B_{\rm dip}+B_{\rm mult}$), exact flux conservation uses the analytic flux function:
$$\Psi(r,\theta) = \frac{1}{2} B_{\rm dip} R_*^2 \left(\frac{R_*}{r}\right)\sin^2\theta + \begin{cases} \frac{1}{8} B_{\rm oct} R_*^2 \left(\frac{R_*}{r}\right)^3 \sin^2\theta(5\cos^2\theta - 1), & l=3, \\ \frac{1}{2} B_{\rm quad} R_*^2 \left(\frac{R_*}{r}\right)^2 \sin^2\theta\cos\theta, & l=2, \end{cases}$$
determining exact column dimensions $(l(h), d(h), S_D(h))$ and $B(h)$ between $R_M$ and $R_M(1-\zeta)$ ($\zeta=0.2$ fiducial, $0.1$ sensitivity) to $10^{-14}$ precision. The iterative 2D sinking-column BVP (Mushtukov+15 Eqs. 11–17; Brice+21 Eqs. 12–16, 37) integrates the exact $x$-dependent opacity $\int_0^{d_h/2}\kappa_\perp(T(z,h)) z\,dz$ across the parabolic shock width $d_h(h)$ and solves $L_{\rm out}(H=R_*, L_{\rm acc}) = L_{\rm acc}$ for $L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$.

### 3.3 Module 3: 3D Monte Carlo Wind-Funnel Radiative Transfer (`src/funnel_mc.py`)
Photons emitted from antipodal magnetic poles (fan beam $\sin^2\theta$ with Beloborodov 2002 GR bending $u_{\rm GR}=0.25$ and pencil beams $\cos^n\theta$, $n=2,4$) are ray-traced in 3D inside cylindrical ($\tan\theta_f=0$) and conical ($\tan\theta_f=0.20\text{--}0.25$) funnels of depth $H_f/R_M \in [0, 80]$ with diffuse Chandrasekhar wall reflection Lorentz-boosted to/from an outflowing wind ($v_w \in [0, 0.15c]$). A single photon pass accumulates all 5 light-travel-time phase-smearing ratios $\tau_{\rm lt} = H_f/(cP_{\rm spin}) \in \{0, 0.1, 0.3, 1.0, 3.0\}$ using non-uniform log-polar bins down to $1-\mu = 5\times 10^{-4}$ ($\theta=1.8^\circ$) and exact shot-noise-debiased 2-harmonic Fourier pulsed fractions ($\hat{A}_k^2 = \max(0, A_{k,\rm raw}^2 - 4/N_{\rm raw})$, requiring $N_{\rm raw}\ge 600$).

### 3.4 Module 4: Coupled 2D Feasibility & Exclusion Mapping (`src/joint_analysis.py`)
On a $120\times 100$ log-spaced grid in $(B_{\rm dip}, a_{\rm beam}) \in [10^{11}, 5\times 10^{14}]\text{ G}\times [1, 100]$, every point is tested against: (C1) corotation $\omega_s < 0.98$; (C2) spin-up torque envelope overlap with observed $\dot{P}_{\rm on}$ and $L_{\rm iso}$ ranges; (C3) 3D MC Pareto PF bound $\text{PF}_{\rm max}(a_{\rm beam}, \tau_{\rm lt}) \ge \text{PF}_{\rm min}$ AND (`FULL` mode) self-consistent disk-funnel beaming capacity $a_{\rm beam} \le a_{\rm max}(1.5\,H_f/R_M)$; (C4) propeller/off-state constraints; and (C5) column capacity $L_{\rm int,cons} = L_{\rm iso,lo}/a_{\rm beam} \le L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$, giving exact pure-dipole deficit $\mathcal{D}_{\rm dip} = \min_{\rm C1..C4}(L_{\rm int,cons}/L_{\rm col,dip})$ and minimum multipolarity $(B_{\rm surf}/B_{\rm dip})_{\rm min}$.

---

## 4. Limiting-Case Benchmarks & Resolution Convergence (`results/verification_benchmarks.json`, `results/convergence_tables.json`)

### 4.1 Analytic & Published Limiting-Case Benchmarks
| Test | Quantity | Our Value | Benchmark / Analytic Exact | Rel. Diff / Ratio |
|---|---|---:|---:|---:|
| Chashkina+19 rad-pressure plateau ($\mu_{30}=1, \dot{m}_0=100, 300$) | $r_{\rm in}/R_g$ | 160.17, 158.89 | Eq. (29): 170.0 (plateau invariant to 0.8%) | 0.94 / EOS err $3.4\times 10^{-9}$ |
| Chashkina+19 Fig. 2 & 11 ($\mu_{30}=1, \dot{m}_0=3000$) | $\xi_{\rm eff}$, $\dot{M}_{\rm in}/\dot{M}_0$ | 1.113, 0.901 | Fig. 2: $\sim 1.1$, Fig. 11: $\sim 0.89$ | 1.2% |
| Paczyński (1992) low-$T$ X-mode Rosseland ($10^{14}$ G, 1 keV) | $\kappa_{\perp,1}/\kappa_T$, $\kappa_{\parallel,1}/\kappa_T$ | $7.526\times 10^{-6}$, $1.498\times 10^{-5}$ | $\pi^2(kT/E_{\rm cyc})^2 = 7.364\times 10^{-6}$, $2\pi^2 = 1.473\times 10^{-5}$ | 2.2%, 1.7% (finite $kT/E_{\rm cyc}$) |
| Zero-field Thomson limit ($10^9$ G, 1 keV) | $\kappa_{\parallel,\perp}^{(1,2)}/\kappa_T$ | 0.9952–1.0047 | 1.0000 | $<0.48\%$ |
| Multipolar $\nabla\cdot\mathbf{B}=0$ (finite diff) | $r|\nabla\cdot\mathbf{B}|/|\mathbf{B}|$ | $3.36\times 10^{-10}$ ($l=2$), $6.58\times 10^{-10}$ ($l=3$) | 0 | $<7\times 10^{-10}$ |
| Mushtukov+15 Fig. 4 pure-dipole $L_{\rm max}$ ($10^{12}, 10^{14}$ G) | $L_{\rm max}$ (erg/s) | $1.52\times 10^{39}$, $2.44\times 10^{40}$ | Fig. 4: $1.3\times 10^{39}$, $2.5\times 10^{40}$ | ratio 1.17, 0.97 |
| Open-funnel analytic PF ($H=0$, pencil $n=2$, $\alpha=45^\circ$, $\mu=0.86$) | PF | 0.87646 | $2\mu\sqrt{1-\mu^2} = 0.87771$ | $1.42\times 10^{-3}$ |

### 4.2 Resolution Convergence Tables (Including One Size Beyond Relied-Upon Resolution)

**Module 1 — Chashkina+19 5-ODE ($\mu_{30}=10, \dot{m}_0=5000, P=1.137\text{ s}$; table relies on `rtol=1e-6`, verified to `1e-10`):**
| $N_r$ | `rtol` | $r_{\rm in}$ ($R_g$) | $\xi_{\rm eff}$ | $\dot{M}_{\rm in}/\dot{M}_0$ | Max EOS Rel. Err |
|---:|---:|---:|---:|---:|---:|
| 64 | $10^{-5}$ | 351.764818 | 1.111612 | 0.99983383 | $4.81\times 10^{-6}$ |
| 128 | $10^{-6}$ | 351.764556 | 1.111611 | 0.99983385 | $6.03\times 10^{-7}$ |
| 256 | $10^{-8}$ | 351.764530 | 1.111611 | 0.99983385 | $2.94\times 10^{-9}$ |
| **512** *(beyond)* | $10^{-10}$ | **351.764529** | **1.111611** | **0.99983385** | **$3.69\times 10^{-11}$** |

**Module 2 — Opacity Quadrature & Sinking-Column BVP ($B_{\rm dip}=10^{13}$ G, $B_{\rm oct}=10^{14}$ G, $\zeta=0.2$; table relies on $N_z=100, N_x=16$ / $N_E=96, N_\mu=32$, verified to $N_z=400, N_x=48$ and $N_E=192, N_\mu=64$):**
| $(N_E, N_\mu)$ | $\kappa_{\perp,1}(10^{14}, 1\text{ keV})/\kappa_T$ | $\kappa_{\perp,1}(3\times 10^{13}, 30\text{ keV})/\kappa_T$ | $(N_z, N_x)$ | $L_{\rm max}$ ($10^{39}$ erg/s) | $T_{\rm base}$ (keV) |
|---|---:|---:|---|---:|---:|
| (48, 16) | $7.52768\times 10^{-6}$ | 0.083983 | (50, 16) | 9.27687 | 134.465 |
| (96, 32) | $7.52636\times 10^{-6}$ | 0.083983 | (100, 24) | 9.23754 | 134.182 |
| **(192, 64)** *(beyond)* | **$7.52651\times 10^{-6}$** | **0.084006** | (200, 32) | 9.23862 | 134.140 |
| — | (rel shift $1.9\times 10^{-5}$) | (rel shift $2.7\times 10^{-4}$) | **(400, 48)** *(beyond)* | **9.24581** (0.08% vs 100) | **134.148** |

**Module 3 — 3D Funnel MC Convergence ($N_\gamma = 10^5 \to 6.4\times 10^6$, fan $n=2$, $\alpha=60^\circ$, $v_w=0.15c$):**
| $N_\gamma$ | $a_{\rm faceon}$ ($H/R=2$) | $\text{PF}_{\rm faceon}$ ($H/R=2$) | $a_{\rm mid}$ ($H/R=2$) | $\text{PF}_{\rm mid}$ ($H/R=2$) | $a_{\rm faceon}$ ($H/R=10$) | $\text{PF}_{\rm faceon}$ ($H/R=10$) |
|---:|---:|---:|---:|---:|---:|---:|
| $1.0\times 10^5$ | 1.7245 | 0.0898 | 1.7178 | 0.0727 | 2.2931 | 0.0329 |
| $4.0\times 10^5$ | 1.7288 | 0.0832 | 1.7116 | 0.0707 | 2.3044 | 0.0168 |
| $1.6\times 10^6$ | 1.7342 | 0.0705 | 1.7220 | 0.0590 | 2.3037 | 0.0078 |
| **$6.4\times 10^6$** *(beyond)* | **1.7410** | **0.0732** | **1.7244** | **0.0578** | **2.3010** | **0.0029** |

---

## 5. Complete 7-PULX Results & 12-Scenario Sensitivity Matrix

### 5.1 Fiducial Strict Bounds (`fiducial_strict`: Chashkina+19, $f_X=1$, $\zeta=0.2$, $l=3$, all-beam strict MC PF)
| Source | $a_{\rm max}$ (torque) | $a_{\rm max}$ (PF) | Pure Dip Feas (`FULL` / `PF_ONLY`) | $\mathcal{D}_{\rm dip}$ (`FULL` / `PF_ONLY`) | $B_{\rm dip}$ (`FULL`, $10^{13}$ G) | $(B_{\rm surf}/B_{\rm dip})_{\rm min}$ (`FULL` / `PF_ONLY`) | $B_{\rm surf,min}$ (`FULL`, $10^{13}$ G) | $a_{\rm beam}$ (`FULL`) |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|
| **NGC 5907 ULX-1** | 31.3 | 11.8 | **False / False** | **4.18 / 1.09** | 1.40–3.07 | **6.09 / 1.13** | **18.7** | 1.0–2.9 |
| **M82 X-2** *(no $\dot{P}_{\rm orb}$)* | 79.2 | 12.9 | True / True | 0.48 / 0.23 | 0.85–4.71 | 1.00 / 1.00 | 2.02 | 1.0–2.9 |
| **NGC 7793 P13** | 6.1 | 6.1 | **False** / True | **1.15** / 0.70 | 0.039–0.908 | **2.86** / 1.00 | **2.02** | 1.0–2.9 |
| **M51 ULX-7** | 52.1 | 13.5 | True / True | 0.14 / 0.06 | 1.73–6.74 | 1.00 / 1.00 | 1.73 | 1.0–2.9 |
| **NGC 300 ULX1** | 8.1 | 3.1 | True / True | 0.01 / 0.01 | 0.048–50.0 | 1.00 / 1.00 | 0.55 | 1.0–2.9 |
| **NGC 1313 X-2** | 100.0 | 14.2 | True / True | 0.44 / 0.20 | 0.080–5.44 | 1.00 / 1.00 | 2.38 | 1.0–2.9 |
| **Swift J0243.6+6124** *(blind)* | 1.1 | 1.1 | **False / False** | **1.18 / 1.18** | 0.413–0.591 | **2.20 / 2.20** | **1.30** *(truth $\ge 1.6$)* | 1.0–1.1 |

### 5.2 Systematic Sensitivity Matrix for Pure-Dipole Exclusion (`FULL` / `PF_ONLY`: $\mathcal{D}_{\rm dip}$ and $(B_{\rm surf}/B_{\rm dip})_{\rm min}$)
| Scenario | NGC 5907 ULX-1 | NGC 7793 P13 | Swift J0243.6+6124 *(anchor)* | M82 X-2 |
|---|---|---|---|---|
| `fiducial_strict` | **EXCL** (4.18, $R_m\ge 6.09$) / **EXCL** (1.09, $1.13$) | **EXCL** (1.15, $2.86$) / Feas (0.70) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.48) |
| `fiducial_fan` (GR fan beam) | **EXCL** (8.83, $13.26$) / **EXCL** (1.30, $1.49$) | **EXCL** (2.54, $5.66$) / Feas (0.76) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.78) |
| `fiducial_p95` (95% PF) | **EXCL** (4.18, $6.09$) / **EXCL** (1.19, $1.30$) | **EXCL** (1.15, $2.86$) / Feas (0.70) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.48) |
| `mixed_pol_f07` ($f_X=0.7$) | **EXCL** (4.46, $7.48$) / **EXCL** (1.15, $1.27$) | **EXCL** (1.11, $2.35$) / Feas (0.56) | Marginal Feas (0.94, O-mode dip) | Feas (0.52) |
| `thin_wall_z01` ($\zeta=0.1$) | **EXCL** (3.34, $4.97$) / Feas (0.86) | Feas (0.52) / Feas (0.31) | Feas (0.57) | Feas (0.39) |
| `quadrupole_l2` ($l=2$) | **EXCL** (4.18, $4.76$) / **EXCL** (1.09, $1.10$) | **EXCL** (1.15, $2.41$) / Feas (0.70) | **EXCL** (1.18, $1.73$, $1.02\times 10^{13}$) / **EXCL** | Feas (0.48) |
| `strong_wind_ss73` (SS73 wind) | **EXCL** (2.39, $3.28$) / Feas (0.88) | **EXCL** (1.08, $2.40$) / Feas (0.67) | **EXCL** (1.07, $1.57$, $9.28\times 10^{12}$) / **EXCL** | Feas (0.41) |
| `no_propeller` (drop C4) | **EXCL** (2.76, $3.86$) / Feas (0.97) | **EXCL** (1.15, $2.86$) / Feas (0.70) | Feas (0.01; needs $L_{\rm min}$) | Feas (0.48) |
| `rel_landau_BQ` (QED $B_Q$) | **EXCL** (5.00, $13.60$) / **EXCL** (1.30, $1.64$) | **EXCL** (1.15, $3.42$) / Feas (0.70) | **EXCL** (1.20, $2.48$, $1.47\times 10^{13}$) / **EXCL** | Feas (0.59) |
| `massive_2Msun` ($2\,M_\odot, 12$ km) | **EXCL** (3.82, $5.49$) / **EXCL** (1.02, $1.03$) | **EXCL** (1.08, $1.97$) / **EXCL** (1.08, $1.97$) | Infeasible (torque exceeds $L_{\rm iso}$ cap) | Feas (0.47) |
| `m82_with_porb` / `m82_porb_ss73` | — | — | — | **INFEASIBLE** (requires $>70\%$ wind loss or non-conservative $\dot{P}_{\rm orb}$) |

Visualizations are saved in `results/fig1_funnel_pareto.png` (3D MC Pareto frontier & funnel-depth vs. $a_{\rm max}$) and `results/fig2_flagship_feasibility.png` (2D $(B_{\rm dip}, a_{\rm beam})$ feasibility maps for NGC 5907 ULX-1, M82 X-2, NGC 7793 P13, and Swift J0243.6+6124).

---

## 6. Exact Scope, Assumptions & Weakest Steps

- **Scope:** Applies to steady or quasi-steady disk-fed magnetized neutron-star accretion columns ($H \le R_*$) with axisymmetric aligned dipole + quadrupole/octupole magnetic fields and optically thick axisymmetric cylindrical/conical wind funnels ($H_f/R_M \le 80$, MC cell threshold $N_{\rm raw} \ge 600$, resolving beaming up to $a \approx 14$; Mushtukov+21's $N=10^8$ study independently shows $<1\%$ of systems with $a>10$ achieve $\text{PF}>10\%$).
- **Weakest steps & caveats:**
  1. The accretion-column maximum luminosity $L_{\rm col,max}$ scales sensitively with the magnetospheric penetration parameter $\zeta = \Delta R_M/R_M$ ($l_0/d_0 \approx 4\pi/\zeta$, Brice+21 Fig. 9): reducing $\zeta$ from $0.2$ to $0.1$ raises $L_{\rm col,max}$ by $\sim 1.3\text{--}2\times$, which is why we explicitly evaluate `thin_wall_z01` (showing NGC 5907 ULX-1 still excludes pure dipoles in `FULL` with $\mathcal{D}_{\rm dip}=3.34$, whereas NGC 7793 P13 and Swift J0243 cross the boundary).
  2. The 2D sinking-column BVP neglects QED vacuum-resonance mode conversion, pair creation at $kT \gtrsim 100\text{ keV}$, and non-axisymmetric/off-centered multipoles; pair creation would *increase* opacity and thus *strengthen* our pure-dipole exclusion bounds. Likewise, trilinear interpolation on the $11\times 7\times 4$ column table introduces a small conservative positive bias on pure-dipole $L_{\rm col,max}$ ($+1.8\%$ at NGC 5907 ULX-1, $+8.2\%$ at Swift J0243, $+10.5\%$ at NGC 7793 P13) across the $\sim 10^{13}\text{ G}$ cyclotron trough, so exact direct solves strengthen pure-dipole exclusion further.
  3. The funnel MC treats walls as sharp, conservatively scattering axisymmetric surfaces without clumping or precessing warps; clumpy/precessing winds explain flux-independent off-states (NGC 7793 P13) and transient pulsation dropout but generally *reduce* coherent pulsed fractions further.

---

## 7. Exact Reproduction Command

Run from the workspace root `` (~7 min full run including all benchmarks & convergence tables up to $N_r=512, N_z=400, N_\gamma=6.4\times 10^6$; ~6 min with `SKIP_BENCH=1`, strictly $\le 2$ CPU cores):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  PYTHONPATH=submission/PC-002298 python3 -u -m src.run_all
```

Outputs generated in `submission/PC-002298/results/`: `verification_benchmarks.json`, `convergence_tables.json`, `pulx_bounds.json`, `fig1_funnel_pareto.png`, `fig2_flagship_feasibility.png`.

---

## 8. References
*(22 primary arXiv PDFs directly opened and extracted locally in `./.tmp/PC-002298/papers/`; `arXiv:2302.10605` verified bibliographically.)*
- Bachetti et al. (2022), ApJ 937, 125 (`arXiv:2112.00339`)
- Brice, Zane, Turolla & Wu (2021), MNRAS 504, 701 (`arXiv:2104.06138`)
- Chashkina, Lipunova, Abolmasov & Poutanen (2019), A&A 626, A18 (`arXiv:1902.04609`)
- Erkut, Türkoğlu, Ekşi & Alpar (2020), ApJ 899, 97 (`arXiv:2007.08102`)
- Fürst et al. (2021), A&A 651, A75 (`arXiv:2105.04229`)
- Fürst et al. (2023), A&A (`arXiv:2302.03425`)
- Kaaret, Feng & Roberts (2017), ARA&A 55, 303 (`arXiv:1703.10728`)
- King & Lasota (2021), MNRAS (`arXiv:2112.03779`)
- King, Lasota & Middleton (2023), NewAR 96, 101672 (`arXiv:2302.10605`; bibliographic ref)
- Kong et al. (2022), ApJL 933, L3 (`arXiv:2206.04283`)
- Lasota & King (2023), MNRAS (`arXiv:2309.00034`)
- Liu (2023), (`arXiv:2312.16770`)
- Mushtukov, Suleimanov, Tsygankov & Poutanen (2015), MNRAS 454, 2539 (`arXiv:1506.03600`)
- Mushtukov, Portegies Zwart, Tsygankov, Nagirner & Poutanen (2021), MNRAS 501, 2424 (`arXiv:2011.09710`)
- Mushtukov & Tsygankov (2022), Handbook of X-ray and Gamma-ray Astrophysics (`arXiv:2204.14185`)
- Mushtukov & Portegies Zwart (2023), MNRAS 518, 5457 (`arXiv:2211.08952`)
- Pinto & Walton (2023), (`arXiv:2302.00006`)
- Pintore et al. (2025), A&A (`arXiv:2502.10246`)
- Poutanen et al. (2024), A&A (`arXiv:2405.08107`)
- Rodríguez Castillo et al. (2020), ApJ 895, 60 (`arXiv:1906.04791`)
- Sathyaprakash et al. (2019), MNRASL 488, L35 (`arXiv:1906.00640`)
- Tsygankov, Mushtukov, Suleimanov & Poutanen (2016), MNRAS 457, 1101 (`arXiv:1507.08288`)
- Vasilopoulos et al. (2021), ApJ 909, 50 (`arXiv:2102.07996`)
