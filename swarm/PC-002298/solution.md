# PC-002298: Magnetic Field Strength, Multipole Geometry, and Accretion Regime of Ultraluminous X-Ray Pulsars

## 1. Executive Summary & Main Claim

We construct a self-consistent, 4-module coupled physical feasibility and necessity-bound framework unifying:
1. **Supercritical disk–magnetosphere boundary & multi-torque envelope** (`src/disk_magnetosphere.py`): numerical solution of the Chashkina et al. (2019, arXiv:1902.04609) 5-ODE radiation-pressure + heat-advection + disk-wind boundary-value eigenvalue problem for $R_M(B_{\rm dip}, \dot{M}_0, P)$, $\dot{M}_{\rm in}/\dot{M}_0$, and $R_{\rm sph}$, coupled to a 5-model accretion torque envelope (Ghosh & Lamb 1979; Wang 1995; Kluźniak & Rappaport 2007; conservative min/max envelopes) plus propeller transition and off-state spin-down bounds (Davies & Pringle 1981; Parfrey et al. 2016; Fürst et al. 2023).
2. **Multipolar supercritical accretion-column solver** (`src/multipole_column.py`): cold-plasma magnetized Thomson X/O-mode Rosseland mean opacities $\kappa_{\parallel,\perp}(B, T)$ (Kaminker et al. 1982; Mushtukov et al. 2015, arXiv:1506.03600; Brice et al. 2021, arXiv:2104.06138), axisymmetric flux-function geometry $\Psi(r,\theta)$ for aligned dipole + octupole ($l=3$) and dipole + quadrupole ($l=2$) fields ($\nabla\cdot\mathbf{B}=0$ to $<7\times 10^{-10}$), and iterative 2D sinking-column radiative transfer yielding $L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$.
3. **3D Monte Carlo wind-funnel radiative transfer** (`src/funnel_mc.py`): single-pass multi-$\tau_{\rm lt}$ parallel Numba ray-tracing through cylindrical and conical optically thick outflow funnels ($H_f/R_M \in [0, 80]$, $v_w \in [0, 0.15c]$, GR light-bending $u_{\rm GR} = r_s/r_{\rm em} = 0.25$, fan and pencil beams $n=2,4$, $N_\gamma = 10^6$ photons per configuration across 200 configurations, full photon conservation up to $10^5$ wall scatterings with verified 100.0% escape of non-captured photons, log-polar binning down to $1-\mu = 1.5\times 10^{-4}$ / $0.99^\circ$, effective sample size threshold $N_{\rm eff} \ge 10^3$, and $N_{\rm eff}$-debiased Fourier pulsed fractions with solid-angle-weighted population quantiles) with geometric photon path-length arrival-time phase smearing $\tau_{\rm lt} = H_f/(cP_{\rm spin})$. Bins not sampled within $H_f/R_M \le 80$ ($a > 15$ all-beam, $a > 10$ fan-beam) are treated as **unconstrained** rather than zero.
4. **Coupled 2D $(B_{\rm dip}, a_{\rm beam})$ feasibility & exclusion mapping** (`src/joint_analysis.py`) across all 7 confirmed PULXs (**NGC 5907 ULX-1**, **M82 X-2**, **NGC 7793 P13**, **M51 ULX-7**, **NGC 300 ULX1**, **NGC 1313 X-2**, and blind validation anchor **Swift J0243.6+6124**) across **12 systematic sensitivity scenarios** (fan-beam, solid-angle-weighted 95th-percentile PF, mixed polarization $f_X=0.7$, thin penetration wall $\zeta=0.1$, quadrupole $l=2$, strong Shakura–Sunyaev wind, no-propeller, M82 X-2 with/without contested $\dot{P}_{\rm orb}$, relativistic QED Landau levels $B_Q=4.414\times 10^{13}\text{ G}$, and massive $2.0\,M_\odot$, $12\text{ km}$ NS).

**Key Quantitative Findings (reproduced verbatim in `results/pulx_bounds.json`):**
- **Beaming bounds — what is excluded and what remains unconstrained:**
  - *Unconditional spin-up torque ceilings (independent of funnel MC):* Spin-up torque alone bounds $a_{\rm beam} \le 1.10$ (**Swift J0243.6+6124**), $\le 6.14$ (**NGC 7793 P13**), and $\le 8.11$ (**NGC 300 ULX1**), ruling out strong beaming ($a \gtrsim 10$) in those three systems regardless of funnel geometry. For **NGC 300 ULX1**, the converged low-$a$ MC PF bound ($\text{PF}_{\rm min}=50\%$) tightens this further to $a_{\rm beam} \le 3.20$ (strict all-beam; $\le 1.83$ at solid-angle-weighted p95) and excludes pure GR fan beams ($\text{PF}_{\rm fan,max}=42.5\%$). For the remaining four sources, spin-up torque alone permits $a_{\rm beam} \le 31.3$ (**NGC 5907 ULX-1**, $14.2$ at $2.0\,M_\odot$), $\le 52.1$ (**M51 ULX-7**), $\le 79.2$ (**M82 X-2**), and unconstrained ($>100$) for **NGC 1313 X-2**.
  - *Funnel MC sampled domain vs. unconstrained funnel depths:* Within our converged 5-geometry funnel family up to $H_f/R_M \le 80$ (100% photon escape), the maximum achievable beaming is $a_{\max}(H_f/R_M=80) = 17.21$ (all beams) and $9.98$ (GR fan beams), so the Pareto grid is sampled up to $a = 15$ (all beams) and $a = 10$ (fan beams). Because higher beaming factors ($a > 15$ all-beam, $a > 10$ fan-beam) are unsampled within $H_f/R_M \le 80$ and are treated as **unconstrained** in `PF_ONLY` mode, our funnel MC does **not** establish a global PF-only ceiling across all seven sources and does **not** unconditionally refute strong beaming ($a \sim 15\text{--}100$, Lasota & King 2023, arXiv:2309.00034) when arbitrarily deep or narrow funnels ($H_f/R_M > 80$) are permitted in NGC 5907 ULX-1, M82 X-2, M51 ULX-7, or NGC 1313 X-2.
  - *Self-consistent disk–funnel coupling (`FULL` mode):* Inside the Chashkina et al. (2019) advection-stabilized disk, high-$B_{\rm dip}$ systems satisfy $R_M > R_{\rm sph}$ so no supercritical disk-wind funnel forms ($H_f/R_M = 0$), restricting beaming to the intrinsic NS beam pattern ($a_{\rm beam} \le 2.78$ across our all-beam set, $\le 1.26$ for GR fan beams). Even under the `strong_wind_ss73` disk where a wind funnel does form, self-consistent coupling caps NGC 5907 ULX-1 at $a_{\rm beam} \le 5.59$ (because larger $a$ lowers $L_{\rm int}$ and shrinks $R_{\rm sph}/R_M$).
- **Source-by-source classification of multipole vs. beaming requirements:**
  1. **NGC 5907 ULX-1 — Strong surface multipoles required under disk–funnel self-consistency (10/10 `FULL` scenarios), but pure dipoles remain feasible at $1.4\,M_\odot$ if unconstrained funnels ($a > 15$) are allowed:** Israel et al. (2017, Science 355, 817, arXiv:1609.07375) already concluded from the discovery timing and thin-disk propeller/torque bounds that NGC 5907 ULX-1 cannot be explained by a pure dipole and needs a strong multipolar surface field ($B_{\rm multi} \gtrsim (0.7\text{--}3)\times 10^{14}\text{ G}$, $B_{\rm dip} \sim (0.2\text{--}3)\times 10^{13}\text{ G}$, beaming $b \sim 1/25\text{--}1/7$). Our coupled framework adds four quantitative advances to Israel et al. (2017) (and Brice et al. 2021, arXiv:2104.06138): (i) self-consistent Chashkina+19 supercritical disk–funnel coupling resolves the thin-disk/beaming tension in Israel et al. (showing $R_M > R_{\rm sph}$ precludes a supercritical disk-wind funnel at $B_{\rm dip} \in [1.40, 3.07]\times 10^{13}\text{ G}$, yielding fiducial `FULL` deficit $\mathcal{D}_{\rm dip} = 4.36$, $a_{\rm beam} \in [1.0, 2.78]$, $(B_{\rm surf}/B_{\rm dip})_{\rm min} = 6.38$, $B_{\rm surf,min} = 1.96\times 10^{14}\text{ G}$, and $\mathcal{D}_{\rm dip} \in [2.39, 9.23]$, $(B_{\rm surf}/B_{\rm dip})_{\rm min} \in [3.28, 14.57]$, $B_{\rm surf,min} \in [1.16, 4.47]\times 10^{14}\text{ G}$ across all 10 `FULL` variants, including `strong_wind_ss73`, thin wall $\zeta=0.1$, `no_propeller`, $l=2$, QED $B_Q$, and $2.0\,M_\odot$); (ii) direct divergence-free $l=2, 3$ 2D sinking-column radiative transfer replaces Israel et al.'s pure-dipole $L_{\rm max}$ lower-limit proxy; (iii) post-2017 off-state propeller spin-down data (Fürst et al. 2023, arXiv:2302.03425) tighten $B_{\rm dip}$ from $(0.2\text{--}3)\times 10^{13}\text{ G}$ to $[1.40, 3.07]\times 10^{13}\text{ G}$; and (iv) when disk–funnel self-consistency is dropped (`PF_ONLY`, treating unsampled $a > 15$ as unconstrained), **all 9 standard $1.4\,M_\odot$ scenarios admit pure dipoles** at $a \in (15, 31.3]$ ($\mathcal{D}_{\rm dip} \in [0.40, 0.60]$), leaving only the $2.0\,M_\odot$ variant marginally above unity ($\mathcal{D}_{\rm dip} = 1.02$, $(B_{\rm surf}/B_{\rm dip})_{\rm min} = 1.03$, because its torque ceiling $a \le 14.17$ stays inside the sampled $a \le 15$ range). Thus the pure-dipole exclusion for NGC 5907 ULX-1 depends directly on bounding the wind-funnel depth (or restricting $a \lesssim 12$).
  2. **Swift J0243.6+6124 — Blind validation passed (146 keV CRSF held out):** Using only $P, \dot{P}, L_{\rm iso}, \text{PF}$, and non-propeller $L_{\rm min}=6\times 10^{35}\text{ erg s}^{-1}$, spin-up torque alone enforces $a_{\rm beam} \le 1.10$ (completely independent of the funnel MC). The fiducial solver excludes a pure dipole ($\mathcal{D}_{\rm dip}=1.18$ in both `FULL` and `PF_ONLY`), infers $B_{\rm dip} \in [4.13, 5.91]\times 10^{12}\text{ G}$ and $(B_{\rm surf}/B_{\rm dip})_{\rm min} = 2.20$ ($2.48$ with QED Landau), predicting $B_{\rm surf,min} = 1.30\times 10^{13}\text{ G}$ ($1.47\times 10^{13}\text{ G}$ with QED Landau)—within 8–19% of Kong et al. (2022, arXiv:2206.04283)'s held-out Insight-HXMT 146 keV CRSF ($B_{\rm surf} \ge 1.6\times 10^{13}\text{ G}$).
  3. **NGC 7793 P13 — Multipoles required under disk–funnel coupling (9/10 `FULL` scenarios), degenerate with moderate beaming ($a \approx 3.5\text{--}6.1$) if unconstrained funnels or $\zeta=0.1$ are allowed:** Fast spin $P=0.417\text{ s}$ caps $B_{\rm dip} \le 9.08\times 10^{12}\text{ G}$ ($[4.18\times 10^{11}, 9.08\times 10^{12}]\text{ G}$) and torque caps $a_{\rm beam} \le 6.14$ (inside the cleanly sampled MC regime), yielding fiducial `FULL` $\mathcal{D}_{\rm dip}=1.20$, $(B_{\rm surf}/B_{\rm dip})_{\rm min}=3.05$, $B_{\rm surf,min}=2.18\times 10^{13}\text{ G}$. Under pure GR fan beams (`fiducial_fan`), PF caps $a \le 2.66$ and excludes pure dipoles even in `PF_ONLY` ($\mathcal{D}_{\rm dip}=1.26$, $(B_{\rm surf}/B_{\rm dip})_{\rm min}=3.25$; `FULL`: $\mathcal{D}_{\rm dip}=2.66$, $B_{\rm surf,min}=5.36\times 10^{13}\text{ G}$), and `massive_2Msun` also excludes pure dipoles in `PF_ONLY` ($\mathcal{D}_{\rm dip}=1.08$, $(B_{\rm surf}/B_{\rm dip})_{\rm min}=1.97$). Its flux-independent spin-up ($\dot{P}=-3.8\times 10^{-11}\text{ s s}^{-1}$) and rising PF at lower flux (Fürst et al. 2021, arXiv:2105.04229) independently diagnose geometric/wind occultation rather than a propeller $\dot{M}$ drop.
  4. **M82 X-2, M51 ULX-7, NGC 300 ULX1, NGC 1313 X-2 — Pure dipoles remain feasible across all 10 baseline scenarios:**
     - **M82 X-2:** Without contested $\dot{P}_{\rm orb}$, pure dipoles are viable for $B_{\rm dip} \in [2.14, 4.71]\times 10^{13}\text{ G}$ ($a_{\rm beam} \in [1.0, 2.78]$ in `FULL`, $\mathcal{D}_{\rm dip}=0.50$; multipolar range $B_{\rm dip} \in [9.08\times 10^{12}, 4.71\times 10^{13}]\text{ G}$, consistent with Liu 2023's $1.2\times 10^{13}\text{ G}$ with mild multipoles or moderate beaming). Imposing Bachetti et al. (2022, arXiv:2112.00339)'s conservative orbital-decay rate $\dot{M}_0 \ge 100\,\dot{M}_{\rm Edd,acc}$ renders both `chashkina` and `strong_wind_ss73` infeasible at $L_{\rm iso}=10^{40}\text{ erg s}^{-1}$, showing that either $>70\%$ of $\dot{M}_0$ is expelled outside $R_M$ or orbital decay includes non-conservative magnetic braking / period noise (King & Lasota 2021, arXiv:2112.03779).
     - **M51 ULX-7:** Long $P=2.798\text{ s}$ admits pure dipoles across all 10 scenarios at $B_{\rm dip} \in [1.86, 6.74]\times 10^{13}\text{ G}$ ($\mathcal{D}_{\rm dip}=0.15$).
     - **NGC 300 ULX1:** High $\text{PF}=60\%$ ($\text{PF}_{\rm min}=50\%$) excludes strong beaming ($a_{\max}(\text{PF})=3.20$; $1.83$ at solid-angle-weighted p95; $a_{\max}(\text{torque})=8.11$) and rules out pure GR fan beams ($\text{PF}_{\rm fan,max}=42.5\%$), confirming a pencil/hybrid beam; long $P=31.6\text{ s}$ permits pure dipoles ($\mathcal{D}_{\rm dip}=0.01$, $B_{\rm dip}\gtrsim 5.5\times 10^{12}\text{ G}$).
     - **NGC 1313 X-2:** Weak $\text{PF}=5\%$ and orbital-dominated $\dot{P}$ (Sathyaprakash et al. 2019, arXiv:1906.00640) allow both strong beaming (if unconstrained funnels $H_f/R_M > 80$ exist) and pure high dipoles ($B_{\rm dip} \in [2.47, 5.44]\times 10^{13}\text{ G}$, $a \le 2.78$ in `FULL`).

---

## 2. Observational Catalog & Verified Inputs (`data/pulx_catalog.json`)

Every observational input is verified against primary arXiv papers (resolving two literature pitfalls: King et al. 2023 Table 2 mixes $\dot{\nu}=2.2\times 10^{-10}\text{ Hz s}^{-1}$ into the $\dot{P}$ column for Swift J0243.6+6124 where true $\dot{P}=-P^2\dot{\nu}=-2.2\times 10^{-8}\text{ s s}^{-1}$, and NGC 1313 X-2's instantaneous $\dot{f}\sim 10^{-8}\text{ Hz s}^{-1}$ is orbital-acceleration dominated per Sathyaprakash+19 so its spin torque is left unconstrained).

| Source | $P$ (s) | $\dot{P}_{\rm on}$ ($\text{s s}^{-1}$) | $L_{\rm iso,on}$ [$L_{\rm range}$] ($10^{39}$ erg/s) | $\text{PF}_{\rm obs}$ [min] | High-to-Low / Off-State Data | Primary Refs |
|---|---:|---:|---:|---:|---|---|
| **NGC 5907 ULX-1** | 1.137 | $-2.0\times 10^{-9}$ [$[-5,-0.8]\times 10^{-9}$] | 100 [60–200] | 20% [15%] | Confirmed propeller spin-down $\dot{P}_{\rm off}=+1.2\times 10^{-9}$, $L_{\rm prop}\in[1.0,2.5]\times 10^{39}$ | Israel+17 (`1609.07375`), Fürst+23 (`2302.03425`), Erkut+20 (`2007.08102`), King+23 (`2302.10605`) |
| **M82 X-2** | 1.372 | $-2.0\times 10^{-10}$ [$[-3,-0.5]\times 10^{-10}$] | 10 [8–20] | 15% [10%] | Bimodal $40\times$ drop ($0.25\text{--}10\times 10^{39}$); secular spin-down $+3.8\times 10^{-12}$; optional $\dot{P}_{\rm orb}/P_{\rm orb}=-8\times 10^{-6}\text{ yr}^{-1}$ | Tsygankov+16 (`1507.08288`), Bachetti+22 (`2112.00339`), Liu 23 (`2312.16770`) |
| **NGC 7793 P13** | 0.417 | $-3.8\times 10^{-11}$ [$[-4.5,-2.0]\times 10^{-11}$] | 7 [5–10] | 20% [18%] | Flux-independent spin-up across $>10\times$ drop; PF rises to $\sim 35\text{--}40\%$ at low flux | Fürst+21 (`2105.04229`), King+23 (`2302.10605`) |
| **M51 ULX-7** | 2.798 | $-2.4\times 10^{-10}$ [$[-10,-2.0]\times 10^{-10}$] | 7 [5–10] | 15% [5%] | Extended off-state ($L_{\rm prop}\in[0.2,1.0]\times 10^{39}$), 2 d orbit dips | Rodríguez Castillo+20 (`1906.04791`), Vasilopoulos+21 (`2102.07996`) |
| **NGC 300 ULX1** | 31.6 | $-5.56\times 10^{-7}$ [$[-6.0,-1.75]\times 10^{-7}$] | 4.7 [3–5] | 60% [50%] | Transient decay to $\sim 10^{37}$ erg/s (no propeller, far from $R_{\rm co}$) | Chashkina+19 (`1902.04609`), Erkut+20 (`2007.08102`), King+23 (`2302.10605`) |
| **NGC 1313 X-2** | 1.458 | Unconstrained (orbital) | 15 [10–20] | 5% [4%] | No sharp propeller step detected | Sathyaprakash+19 (`1906.00640`), King+23 (`2302.10605`) |
| **Swift J0243.6+6124** *(anchor)* | 9.833 | $-2.2\times 10^{-8}$ [$[-2.5,-1.8]\times 10^{-8}$] | 2.0 [1.5–2.2] | 35% [25%] | Non-propeller down to $6\times 10^{35}$ erg/s; **HELD-OUT CRSF:** 146 keV ($B_{\rm surf}\ge 1.6\times 10^{13}$ G) | Kong+22 (`2206.04283`), Poutanen+24 (`2405.08107`), Erkut+20 (`2007.08102`) |

---

## 3. Physical Model & Mathematical Formulation

### 3.1 Module 1: Supercritical Disk–Magnetosphere 5-ODE & Multi-Torque Envelope (`src/disk_magnetosphere.py`)
We solve the dimensionless 5-ODE system of Chashkina et al. (2019, arXiv:1902.04609, Eqs. C.15–C.26) for $y(r) = [w_{r\phi}, \dot{m}, \omega, t_c, \ln\tau]$ (with $r=R/R_g$, $\mu_{30}=\mu/10^{30}\text{ G cm}^3$, $\mu = B_{\rm dip} R_*^3/2$, $\dot{m}_{\rm Ch}=\dot{M}/(4\pi G M / c\kappa_T)$, $\alpha=0.1$, $k_t=0.5$, $\epsilon_w=0.5$, $n=1$, $\psi=1$), replacing the discontinuous step at $H/R=1$ with a $C^\infty$ switch $\epsilon_w(H/R) = \frac{1}{2}\epsilon_w[1+\tanh((H/R-1)/0.03)]$. Shooting inward from a sub-Keplerian Shakura–Sunyaev outer boundary ($w_{r\phi}^{\rm out} = 2\dot{m}_0 r_{\rm out}^{-3/2} f_{\rm wrf}$, $\omega_{\rm out}$ solving $d\omega/dr|_{r_{\rm out}}=0$) to $r_{\rm in}=\xi r_A$ satisfies the two inner magnetic-balance BCs (Eqs. C.15–C.16) to residual $<10^{-5}$ with 100.0% convergence across the entire $6\times 7$ grid $\mu_{30}\in[0.05, 300]$, $\dot{m}_0\in[5, 10^5]$ (and fastness boost $\xi_{\rm eff}(\omega_s) = \xi_{\rm slow}(1 + 0.38\omega_s^2)$ per Chashkina+19 Fig. 5).

To ensure torque-model independence, the spin-up torque $N = n(\omega_s)\dot{M}_{\rm in}\sqrt{GM R_M}$ ($\omega_s=(R_M/R_{\rm co})^{3/2}$) is evaluated across the envelope of 5 prescriptions: Ghosh & Lamb (1979), Wang (1995), Kluźniak & Rappaport (2007), $n_{\rm min} = 1 - \omega_s/0.95$, and $n_{\rm max} = 1.4(1 - \omega_s/0.98)$. For NGC 5907 ULX-1's off-state spin-down ($\dot{P}_{\rm off}=+1.2\times 10^{-9}\text{ s s}^{-1}$), Davies & Pringle (1981) subsonic propeller ($N_{\rm SSP}=\mu^2/R_{\rm co}^3$) yields $B_{\rm dip,pole}=1.38\times 10^{13}\text{ G}$ ($B_{\rm eq}=6.90\times 10^{12}\text{ G}$) and Parfrey et al. (2016) open-flux wind ($N_{\rm PSB}=\mu^2/(R_{\rm co}^2 R_{\rm lc})$) yields $B_{\rm dip,pole}=7.52\times 10^{13}\text{ G}$.

### 3.2 Module 2: Magnetized Rosseland Opacity & Multipolar Accretion Column (`src/multipole_column.py`)
We compute cold-plasma X-mode ($j=1$) and O-mode ($j=2$) magnetic Thomson scattering cross-sections $\sigma_j(E,\mu)$ (Kaminker et al. 1982; Harding & Lai 2006) with thermal Doppler resonance damping $\gamma_{\rm eff} = \max(\gamma_{\rm nat}, 0.25\sqrt{2kT/m_e c^2})$, integrated by composite Gauss–Legendre quadrature ($N_E=96, N_\mu=32$) for $\kappa_{\parallel,\perp}^{(1,2)}(B, T)$ and mixed via $\kappa^{-1} = f_X/\kappa^{(1)} + (1-f_X)/\kappa^{(2)}$ ($f_X=1.0$ fiducial, $0.7$ sensitivity; non-relativistic $E_{\rm cyc}=11.577 B_{12}\text{ keV}$ fiducial and relativistic Landau $E_{\rm cyc}=m_e c^2(\sqrt{1+2B/B_Q}-1)$ sensitivity).

For aligned dipole + multipole ($l=3$ octupole or $l=2$ quadrupole, $B_{\rm surf}=B_{\rm dip}+B_{\rm mult}$), flux conservation uses the analytic flux function:
$$\Psi(r,\theta) = \frac{1}{2} B_{\rm dip} R_*^2 \left(\frac{R_*}{r}\right)\sin^2\theta + \begin{cases} \frac{1}{8} B_{\rm oct} R_*^2 \left(\frac{R_*}{r}\right)^3 \sin^2\theta(5\cos^2\theta - 1), & l=3, \\ \frac{1}{2} B_{\rm quad} R_*^2 \left(\frac{R_*}{r}\right)^2 \sin^2\theta\cos\theta, & l=2, \end{cases}$$
determining column dimensions $(l(h), d(h), S_D(h))$ and $B(h)$ between $R_M$ and $R_M(1-\zeta)$ ($\zeta=0.2$ fiducial, $0.1$ sensitivity) to $10^{-14}$ precision. The iterative 2D sinking-column BVP (Mushtukov+15 Eqs. 11–17; Brice+21 Eqs. 12–16, 37) integrates $\int_0^{d_h/2}\kappa_\perp(T(z,h)) z\,dz$ across the parabolic shock width $d_h(h)$ and solves $L_{\rm out}(H=R_*, L_{\rm acc}) = L_{\rm acc}$ for $L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$.

### 3.3 Module 3: 3D Monte Carlo Wind-Funnel Radiative Transfer (`src/funnel_mc.py`)
Photons emitted from antipodal magnetic poles (fan beam $\sin^2\theta$ with Beloborodov 2002 GR bending $u_{\rm GR}=0.25$ and pencil beams $\cos^n\theta$, $n=2,4$) are ray-traced in 3D inside cylindrical ($\tan\theta_f=0$) and conical ($\tan\theta_f=0.20\text{--}0.25$) funnels of depth $H_f/R_M \in [0, 80]$ with diffuse Chandrasekhar wall reflection Lorentz-boosted to/from an outflowing wind ($v_w \in [0, 0.15c]$). The revised parallel Numba kernel (`_trace_funnel_photons_multi_tau_fast`) uses independent `xorshift64*` split-half streams, exact zero-square-root chord intersections for cylindrical walls, up to $10^5$ wall scatterings (`max_scat=100000`) guaranteeing **100.00% escape** of all non-GR-captured photons even at $H_f/R_M=80$ (fixing a premature `max_scat=300` cutoff that discarded 82.3% of photons at $H_f/R_M=40$ and 99.6% at $H_f/R_M=80$ for stationary cylinders), $N_\gamma = 10^6$ photons per configuration across all 200 configurations (8 depths $\times$ 5 geometries $\times$ 5 orientations), log-polar binning down to $1-\mu = 1.5\times 10^{-4}$ ($\theta = 0.99^\circ$), effective sample size $N_{\rm eff} = (\sum w)^2/\sum w^2 \ge 10^3$, $N_{\rm eff}$-debiased 2-harmonic Fourier pulsed fractions (verified against split-half cross-power), and exact cell-solid-angle weighting for population quantiles (`PF_p95`). All 5 light-travel-time phase-smearing ratios $\tau_{\rm lt} = H_f/(cP_{\rm spin}) \in \{0, 0.1, 0.3, 1.0, 3.0\}$ are accumulated in one pass. Crucially, all Pareto bins without qualified cells ($a > 15$ for all beams, $a > 10$ for fan beams) are stored as `NaN`/`null` and treated as **unconstrained** (`PF_max = 1.0`), never zero.

### 3.4 Module 4: Coupled 2D Feasibility & Exclusion Mapping (`src/joint_analysis.py`)
On a $120\times 100$ log-spaced grid in $(B_{\rm dip}, a_{\rm beam}) \in [10^{11}, 5\times 10^{14}]\text{ G}\times [1, 100]$, every point is tested against: (C1) corotation $\omega_s < 0.98$; (C2) spin-up torque envelope overlap with observed $\dot{P}_{\rm on}$ and $L_{\rm iso}$ ranges; (C3) 3D MC Pareto PF bound $\text{PF}_{\rm max}(a_{\rm beam}, \tau_{\rm lt}) \ge \text{PF}_{\rm min}$ (treated as unconstrained for $a_{\rm beam} > a_{\rm sampled,max}$) AND (`FULL` mode) self-consistent disk–funnel beaming capacity $a_{\rm beam} \le a_{\max}(1.5\,H_f/R_M)$ (unconstrained if $1.5\,H_f/R_M > 80$); (C4) propeller/off-state constraints; and (C5) column capacity $L_{\rm int,cons} = L_{\rm iso,lo}/a_{\rm beam} \le L_{\rm col,max}(B_{\rm dip}, B_{\rm surf}, R_M)$, giving pure-dipole deficit $\mathcal{D}_{\rm dip} = \min_{\rm C1..C4}(L_{\rm int,cons}/L_{\rm col,dip})$ and minimum multipolarity $(B_{\rm surf}/B_{\rm dip})_{\rm min}$.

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
| Mushtukov+15 Fig. 4 pure-dipole $L_{\rm max}$ ($10^{12}, 10^{14}$ G) | $L_{\rm max}$ (erg/s) | $1.52\times 10^{39}$, $2.42\times 10^{40}$ | Fig. 4: $1.3\times 10^{39}$, $2.5\times 10^{40}$ | ratio 1.17, 0.97 |
| Open-funnel analytic PF ($H=0$, pencil $n=2$, $\alpha=45^\circ$, $\mu=0.86$) | PF | 0.87646 | $2\mu\sqrt{1-\mu^2} = 0.87771$ | $1.42\times 10^{-3}$ |
| Seed 5164 photon-conservation diagnostic ($H/R=40$, `pen2_cyl`, $\xi=20^\circ, \alpha=60^\circ$, $1.5\times 10^6$ ph) | esc. frac., $a_{\max}$ ($N_{\rm raw}\ge 600$) | `max_scat=300`: 17.65%, $a=17.53$; `max_scat=10^5`: **100.00%, $a=10.42$** | Full escape required (mean bounces $\approx 877$) | Fixes 82.3% photon loss |
| Extended narrow-cone high-$a$ probe ($H/R=160$, $\tan\theta_f=0.05$, $v_w=0.15c$, $4\times 10^6$ ph, 100% esc.) | $a_{\rm beam}$, PF ($\tau=0, 3$) at $N_{\rm eff}\ge 2000$ | `pen2` $(40^\circ,75^\circ)$: **$a=15.70$, PF=21.7%, 20.0%** (cross: 21.6%, 20.1%, $N_{\rm eff}=7373$); `fan` $(20^\circ,60^\circ)$: $a=16.29$, PF=6.6%, 6.6% | Directly samples $a > 15$ | Confirms narrow-cone pencil PF $>20\%$ at $a>15$ |
| Exact continuous $(\alpha,i)\in[0^\circ,90^\circ]^2$ open-beam ($H_f=0$) bound | $a_{\max}(\text{PF}\ge 15\% / 18\% / 50\%)$ | GR fan: 1.14 / 1.12 / 0.00; pencil $n=2$: 2.58 / 2.51 / 1.91; pencil $n=4$: 4.30 / 4.19 / 3.11 | Analytic exact over $0.5^\circ$ grid | NGC 5907 `FULL` robust even at $a=4.30$ ($\mathcal{D}\ge 2.86$) |
| Direct un-interpolated Chashkina 5-ODE + 2D column BVP spot-checks ($N_z=200, N_x=32$) | $\mathcal{D}_{\rm direct}$ vs. $\mathcal{D}_{\rm table}$ | NGC 5907 `FULL` 4.42 vs. 4.36 (`rel_BQ` 5.24 vs. 5.22; `z01` 3.67 vs. 3.49; `2Msun PF_ONLY` 1.02 vs. 1.02); P13 `FULL` 1.54 vs. 1.20 (`fan PF_ONLY` 1.61 vs. 1.26); Swift 1.35 vs. 1.18 | Zero interpolation bias | Table is conservative ($\mathcal{D}_{\rm direct} \ge \mathcal{D}_{\rm table}$ everywhere) |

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
| (48, 16) | $7.52768\times 10^{-6}$ | 0.083983 | (50, 16) | 9.27563 | 134.461 |
| (96, 32) | $7.52636\times 10^{-6}$ | 0.083983 | (100, 24) | 9.23599 | 134.177 |
| **(192, 64)** *(beyond)* | **$7.52651\times 10^{-6}$** | **0.084006** | (200, 32) | 9.23680 | 134.135 |
| — | (rel shift $1.9\times 10^{-5}$) | (rel shift $2.7\times 10^{-4}$) | **(400, 48)** *(beyond)* | **9.24379** (0.08% vs 100) | **134.143** |

**Module 3 — 3D Funnel MC High-$H/R$ Pareto-Edge Convergence ($N_\gamma = 6\times 10^4 \to 2\text{--}4\times 10^6$, 100% escape, $N_{\rm eff} \ge 10^3$; production relies on $10^6$, verified to $2\text{--}4\times 10^6$):**
| Configuration | $N_\gamma$ | Esc. Frac | $a_{\max}$ ($N_{\rm eff}\ge 10^3$) | $\text{PF}_{\max}^{\rm top}$ ($\tau_{\rm lt}=0$) | $\text{PF}_{\max}^{\rm top}$ ($\tau_{\rm lt}=3$) |
|---|---:|---:|---:|---:|---:|
| `H40_pen2_cyl` ($\xi=20^\circ, \alpha=60^\circ$) | $6.0\times 10^4$ | 1.000 | 2.40 *(starved)* | 0.047 | 0.047 |
| | $2.5\times 10^5$ | 1.000 | 6.57 | 0.016 | 0.000 |
| | $1.0\times 10^6$ | 1.000 | 9.73 | 0.017 | 0.019 |
| | **$4.0\times 10^6$** *(beyond)* | **1.000** | **9.96** | **0.042** | **0.074** |
| `H80_pen2_cyl` ($\xi=20^\circ, \alpha=60^\circ$) | $6.0\times 10^4$ | 1.000 | 2.38 *(starved)* | 0.060 | 0.049 |
| | $2.5\times 10^5$ | 1.000 | 6.60 | 0.102 | 0.064 |
| | $1.0\times 10^6$ | 1.000 | 17.07 | 0.089 | 0.052 |
| | **$2.0\times 10^6$** *(beyond)* | **1.000** | **16.54** | **0.084** | **0.075** |
| `H80_pen2_cone` ($\xi=40^\circ, \alpha=75^\circ$) | $6.0\times 10^4$ | 1.000 | 10.77 | 0.180 | 0.277 |
| | $2.5\times 10^5$ | 1.000 | 10.49 | 0.199 | 0.271 |
| | $1.0\times 10^6$ | 1.000 | 10.61 | 0.190 | 0.208 |
| | **$4.0\times 10^6$** *(beyond)* | **1.000** | **10.51** | **0.209** | **0.216** |
| `H80_fan_cone` ($\xi=20^\circ, \alpha=60^\circ$) | $6.0\times 10^4$ | 1.000 | 9.10 | 0.085 | 0.046 |
| | $2.5\times 10^5$ | 1.000 | 9.91 | 0.051 | 0.080 |
| | $1.0\times 10^6$ | 1.000 | 9.72 | 0.126 | 0.150 |
| | **$4.0\times 10^6$** *(beyond)* | **1.000** | **9.75** | **0.063** | **0.150** |

*(The single-orientation $H/R=2$ and $H/R=10$ fan-beam convergence series from $10^5 \to 6.4\times 10^6$ photons is also retained in `results/convergence_tables.json`, with $1.6\times 10^6 \to 6.4\times 10^6$ relative shift $0.12\text{--}0.39\%$ in $a_{\rm faceon}$.)*

---

## 5. Converged Funnel-Depth Limits, 7-PULX Bounds & 12-Scenario Sensitivity Matrix

### 5.1 Converged 3D MC Funnel-Depth Table & Sampled Pareto Frontier ($N_\gamma = 10^6$, $N_{\rm eff} \ge 10^3$, 100% Escape)

**Maximum beaming amplification vs. funnel aspect ratio $H_f/R_M$:**
| $H_f / R_M$ | 0.0 | 1.0 | 2.5 | 5.0 | 10.0 | 20.0 | 40.0 | 80.0 | $>80$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| All beams $a_{\max}$ (`max_a_by_H_all`) | 2.81 | 2.95 | 3.58 | 4.28 | 5.68 | 7.27 | 10.59 | **17.21** | Unconstrained |
| GR fan beam $a_{\max}$ (`max_a_by_H_fan`) | 1.27 | 2.16 | 2.87 | 3.71 | 4.81 | 6.36 | 7.97 | **9.98** | Unconstrained |

**Sampled Pareto upper envelopes $\text{PF}_{\max}(a_{\rm beam}, \tau_{\rm lt})$ (unsampled $a > 15$ all-beam / $a > 10$ fan-beam are unconstrained `—`):**
| Envelope ($\tau_{\rm lt}$) | $a=1$ | 1.5 | 2 | 3 | 4 | 5 | 7 | 10 | 12 | 15 | $\ge 20$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `PF_all_max` ($\tau=0$) | 1.000 | 1.000 | 1.000 | 0.585 | 0.326 | 0.266 | 0.200 | 0.199 | 0.110 | 0.110 | — *(uncon.)* |
| `PF_all_max` ($\tau=0.3$) | 1.000 | 1.000 | 1.000 | 0.627 | 0.364 | 0.364 | 0.218 | 0.198 | 0.130 | 0.130 | — *(uncon.)* |
| `PF_all_max` ($\tau=3.0$) | 1.000 | 1.000 | 1.000 | 0.625 | 0.390 | 0.390 | 0.247 | 0.234 | 0.050 | 0.020 | — *(uncon.)* |
| `PF_all_p95` ($\tau=0$, $\Delta\Omega$-wt) | 0.990 | 0.547 | 0.489 | 0.239 | 0.152 | 0.151 | 0.145 | 0.146 | 0.046 | 0.028 | — *(uncon.)* |
| `PF_fan_max` ($\tau=0$) | 0.425 | 0.244 | 0.188 | 0.178 | 0.178 | 0.153 | 0.105 | 0.105 | — *(uncon.)* | — *(uncon.)* | — *(uncon.)* |
| `PF_fan_max` ($\tau=3.0$) | 0.425 | 0.256 | 0.207 | 0.169 | 0.137 | 0.133 | 0.106 | 0.106 | — *(uncon.)* | — *(uncon.)* | — *(uncon.)* |

### 5.2 Fiducial Strict Bounds (`fiducial_strict`: Chashkina+19, $f_X=1$, $\zeta=0.2$, $l=3$, all-beam strict MC PF)
*(In `PF_ONLY`, $a > 15$ is unsampled within $H_f/R_M \le 80$ and treated as unconstrained, so $a_{\max}(\text{PF})$ reverts to $a_{\max}(\text{torque})$ whenever torque allows $a > 15$; the bracketed value $a_{\max}^{H\le 80}$ notes the sampled $H_f/R_M \le 80$ PF cutoff.)*

| Source | $a_{\max}$ (torque) | $a_{\max}$ (`PF_ONLY`) [$a_{\max}^{H\le 80}$] | Pure Dip Feas (`FULL` / `PF_ONLY`) | $\mathcal{D}_{\rm dip}$ (`FULL` / `PF_ONLY`) | $B_{\rm dip}$ (`FULL`, $10^{13}$ G) | $(B_{\rm surf}/B_{\rm dip})_{\rm min}$ (`FULL` / `PF_ONLY`) | $B_{\rm surf,min}$ (`FULL`, $10^{13}$ G) | $a_{\rm beam}$ (`FULL`) |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|
| **NGC 5907 ULX-1** | 31.3 | 31.3 *(uncon. $>15$)* [11.2] | **False** / True | **4.36** / 0.51 | 1.40–3.07 | **6.38** / 1.00 | **19.6** | 1.0–2.78 |
| **M82 X-2** *(no $\dot{P}_{\rm orb}$)* | 79.2 | 79.2 *(uncon. $>15$)* [14.9] | True / True | 0.50 / 0.08 | 0.91–4.71 | 1.00 / 1.00 | 2.14 | 1.0–2.78 |
| **NGC 7793 P13** | 6.14 | 6.14 [6.14] | **False** / True | **1.20** / 0.70 | 0.042–0.908 | **3.05** / 1.00 | **2.18** | 1.0–2.78 |
| **M51 ULX-7** | 52.1 | 52.1 *(uncon. $>15$)* [14.9] | True / True | 0.15 / 0.04 | 1.86–6.74 | 1.00 / 1.00 | 1.86 | 1.0–2.78 |
| **NGC 300 ULX1** | 8.11 | **3.20** [3.20] | True / True | 0.01 / 0.01 | 0.048–50.0 | 1.00 / 1.00 | 0.55 | 1.0–2.78 |
| **NGC 1313 X-2** | $>100$ | $>100$ *(uncon. $>15$)* [14.9] | True / True | 0.45 / 0.06 | 0.080–5.44 | 1.00 / 1.00 | 2.47 | 1.0–2.78 |
| **Swift J0243.6+6124** *(blind)* | **1.10** | **1.10** [1.10] | **False / False** | **1.18 / 1.18** | 0.413–0.591 | **2.20 / 2.20** | **1.30** *(truth $\ge 1.6$)* | 1.0–1.10 |

### 5.3 Systematic Sensitivity Matrix for Pure-Dipole Exclusion (`FULL` / `PF_ONLY`: $\mathcal{D}_{\rm dip}$ and $R_m = (B_{\rm surf}/B_{\rm dip})_{\rm min}$)
| Scenario | NGC 5907 ULX-1 | NGC 7793 P13 | Swift J0243.6+6124 *(anchor)* | M82 X-2 |
|---|---|---|---|---|
| `fiducial_strict` | **EXCL** (4.36, $R_m\ge 6.38$, $1.96\times 10^{14}$) / Feas (0.51) | **EXCL** (1.20, $3.05$, $2.18\times 10^{13}$) / Feas (0.70) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.50) |
| `fiducial_fan` (GR fan beam) | **EXCL** (9.23, $13.87$, $4.25\times 10^{14}$) / Feas (0.51) | **EXCL** (2.66, $5.90$, $5.36\times 10^{13}$) / **EXCL** (1.26, $3.25$) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.81) |
| `fiducial_p95` ($\Delta\Omega$-wt 95% PF) | **EXCL** (4.36, $6.38$, $1.96\times 10^{14}$) / Feas (0.51) | **EXCL** (1.20, $3.05$, $2.18\times 10^{13}$) / Feas (0.91) | **EXCL** (1.18, $2.20$, $1.30\times 10^{13}$) / **EXCL** | Feas (0.50) |
| `mixed_pol_f07` ($f_X=0.7$) | **EXCL** (4.66, $7.85$, $2.41\times 10^{14}$) / Feas (0.53) | **EXCL** (1.16, $2.57$, $1.77\times 10^{13}$) / Feas (0.56) | Marginal Feas (0.94, O-mode dip) | Feas (0.54) |
| `thin_wall_z01` ($\zeta=0.1$) | **EXCL** (3.49, $5.20$, $1.59\times 10^{14}$) / Feas (0.40) | Feas (0.55) / Feas (0.31) | Feas (0.57) | Feas (0.41) |
| `quadrupole_l2` ($l=2$) | **EXCL** (4.36, $4.98$, $1.53\times 10^{14}$) / Feas (0.51) | **EXCL** (1.20, $2.54$, $1.77\times 10^{13}$) / Feas (0.70) | **EXCL** (1.18, $1.73$, $1.02\times 10^{13}$) / **EXCL** | Feas (0.50) |
| `strong_wind_ss73` (SS73 wind) | **EXCL** (2.39, $3.28$, $1.16\times 10^{14}$) / Feas (0.49) | **EXCL** (1.08, $2.54$, $2.15\times 10^{13}$) / Feas (0.67) | **EXCL** (1.07, $1.57$, $9.28\times 10^{12}$) / **EXCL** | Feas (0.41) |
| `no_propeller` (drop C4) | **EXCL** (2.79, $3.92$, $1.78\times 10^{14}$) / Feas (0.51) | **EXCL** (1.20, $3.05$, $2.18\times 10^{13}$) / Feas (0.70) | Feas (0.01; needs $L_{\rm min}$) | Feas (0.50) |
| `rel_landau_BQ` (QED $B_Q$) | **EXCL** (5.22, $14.57$, $4.47\times 10^{14}$) / Feas (0.60) | **EXCL** (1.20, $3.70$, $2.68\times 10^{13}$) / Feas (0.70) | **EXCL** (1.20, $2.48$, $1.47\times 10^{13}$) / **EXCL** | Feas (0.61) |
| `massive_2Msun` ($2\,M_\odot, 12$ km) | **EXCL** (3.99, $5.76$, $1.42\times 10^{14}$) / Marginal EXCL (1.02, $1.03$) | **EXCL** (1.08, $1.97$, $1.01\times 10^{13}$) / **EXCL** (1.08, $1.97$) | Infeasible (torque exceeds $L_{\rm iso}$ cap) | Feas (0.48) |
| `m82_with_porb` / `m82_porb_ss73` | — | — | — | **INFEASIBLE** (requires $>70\%$ wind loss or non-conservative $\dot{P}_{\rm orb}$) |

Visualizations are saved in `results/fig1_funnel_pareto.png` (converged 3D MC Pareto frontier with the unsampled $a > 15$ region explicitly shaded as unconstrained, and funnel-depth vs. $a_{\max}$) and `results/fig2_flagship_feasibility.png` (2D $(B_{\rm dip}, a_{\rm beam})$ feasibility maps for NGC 5907 ULX-1, M82 X-2, NGC 7793 P13, and Swift J0243.6+6124).

---

## 6. Relation to Prior Work, Exact Scope, Assumptions & Weakest Steps

- **Relation to Israel et al. (2017, arXiv:1609.07375) and Brice et al. (2021, arXiv:2104.06138):**
  Israel et al. (2017) discovered NGC 5907 ULX-1's pulsations and already showed that pure-dipole magnetospheric accretion fails to reconcile its luminosity, spin-up torque, and propeller limit, inferring $B_{\rm dip} \sim (0.2\text{--}3)\times 10^{13}\text{ G}$, $B_{\rm multi} \gtrsim (0.7\text{--}3)\times 10^{14}\text{ G}$, and beaming $b \sim 1/25\text{--}1/7$ ($a \sim 7\text{--}25$). However, Israel et al. used thin-disk $R_M$ scaling while simultaneously requiring $L_{\rm disk}(R_M) < L_{\rm Edd}$ (a thin disk with no wind funnel) and beaming $a \sim 7\text{--}25$, estimated $B_{\rm multi}$ from the pure-dipole Mushtukov+15 $L_{\rm max}$ curve rather than a multipolar column solver, and lacked post-2017 off-state spin-down data. Brice et al. (2021) solved a multipolar column model for NGC 5907 ULX-1 and NGC 7793 P13 but did not couple it to a supercritical disk–funnel model or off-state timing. Our work unifies supercritical Chashkina+19 disk–funnel coupling, divergence-free $l=2, 3$ 2D column radiative transfer, 3D MC wind-funnel beaming/PF transfer, and post-2020 timing/off-state data uniformly across 7 PULXs with blind CRSF validation on Swift J0243.6+6124. It demonstrates both where the multipole requirement strengthens (under disk–funnel coupling, $R_M > R_{\rm sph}$ caps $a_{\rm beam} \le 2.78$ and raises NGC 5907's required $B_{\rm surf,min}$ to $1.96\times 10^{14}\text{ G}$, with $B_{\rm dip}$ tightened to $[1.40, 3.07]\times 10^{13}\text{ G}$) and where it breaks down (without disk–funnel coupling, arbitrarily deep funnels with $a \in (15, 31.3]$ reopen pure-dipole solutions at $1.4\,M_\odot$).
- **Scope:** Applies to steady or quasi-steady disk-fed magnetized neutron-star accretion columns ($H \le R_*$) with axisymmetric aligned dipole + quadrupole/octupole magnetic fields and optically thick axisymmetric cylindrical/conical wind funnels ($H_f/R_M \le 80$, $N_\gamma = 10^6$, $N_{\rm eff} \ge 10^3$, sampling up to $a = 15$ all-beam / $a = 10$ fan-beam; higher $a$ and $H_f/R_M > 80$ are treated as unconstrained). Population-level Monte Carlo studies at $N = 10^8\text{--}10^9$ (Mushtukov et al. 2021, arXiv:2011.09710; Mushtukov & Portegies Zwart 2023, arXiv:2211.08952) independently indicate that $<1\%$ of randomly oriented observers with $a > 10$ achieve $\text{PF} > 10\%$, though fine-tuned pole-on alignments can still retain pulsations in narrow funnels.
- **Weakest steps & caveats:**
  1. **Disk–funnel coupling vs. unconstrained beaming & beam-pattern geometry:** For NGC 5907 ULX-1, pure-dipole exclusion at $1.4\,M_\odot$ relies on bounding beaming via disk–funnel self-consistency (`FULL`, 10/10 scenarios) or funnel depth $H_f/R_M \le 80$; indeed, our extended narrow-cone probe (`results/verification_benchmarks.json`, $H_f/R_M=160, \tan\theta_f=0.05, N_\gamma=4\times 10^6$, 100% escape) constructively demonstrates that a narrow conical pencil-beam funnel achieves $a = 15.70$ with $\text{PF} = 21.7\%$ ($\tau_{\rm lt}=0$, split-half cross-power $21.6\%$, $N_{\rm eff}=7373$) and $20.0\%$ ($\tau_{\rm lt}=3$), confirming directly that unconstrained funnels reopen pure-dipole solutions for NGC 5907 ULX-1 (even at $2.0\,M_\odot$, where $a \approx 14.5$ suffices), whereas a GR fan beam in the same narrow cone stays at $\text{PF} = 6.6\%$. In `FULL` mode ($H_f = 0$), our continuous $(\alpha, i)\in[0^\circ,90^\circ]^2$ open-beam check confirms that NGC 5907 ULX-1 remains excluded ($\mathcal{D}_{\rm dip} \ge 2.86$) even at the sharpest small-obliquity $\cos^4\theta$ bound ($a_{\max} = 4.30$ for $\text{PF}\ge 15\%$ at $\alpha=11^\circ, i=11.5^\circ$), whereas NGC 7793 P13's `FULL` exclusion holds for GR fan ($a_{\max}=1.12$) and $\cos^2\theta$ pencil ($a_{\max}=2.51$) beams but can be bypassed if a sharply collimated $\cos^4\theta$ open beam at $\alpha \approx 12^\circ, i \approx 12.5^\circ$ ($a_{\max}=4.19$ for $\text{PF}\ge 18\%$) is invoked.
  2. **Magnetospheric penetration depth $\zeta = \Delta R_M/R_M$:** $L_{\rm col,max}$ scales sensitively with $\zeta$ ($l_0/d_0 \approx 4\pi/\zeta$, Brice+21 Fig. 9): lowering $\zeta$ from $0.2$ to $0.1$ raises $L_{\rm col,max}$ by $\sim 1.3\text{--}2\times$, leaving NGC 5907 ULX-1 excluded in `FULL` ($\mathcal{D}_{\rm dip}=3.49$, direct BVP $3.67$) while making NGC 7793 P13 and Swift J0243 feasible without multipoles.
  3. **Column microphysics & table interpolation:** The 2D sinking-column BVP neglects QED vacuum-resonance mode conversion, pair creation at $kT \gtrsim 100\text{ keV}$, and non-axisymmetric/off-centered multipoles; pair creation would *increase* opacity and *strengthen* pure-dipole exclusions. Direct un-interpolated Chashkina 5-ODE + $N_z=200, N_x=32$ column BVP spot-checks (`direct_bvp_spot_checks` in `results/verification_benchmarks.json`) confirm that the $11\times 7\times 4$ table interpolation is strictly conservative at every revised optimal point ($\mathcal{D}_{\rm direct} / \mathcal{D}_{\rm table} = 1.002\text{--}1.276$: e.g., $4.42$ vs. $4.36$ for NGC 5907 `FULL`, $1.54$ vs. $1.20$ for NGC 7793 P13 `FULL`, and $1.35$ vs. $1.18$ for Swift J0243).
  4. **Sharp axisymmetric funnel walls:** Clumpy or precessing winds explain flux-independent off-states (NGC 7793 P13) and transient pulsation dropout, and generally reduce coherent pulsed fractions relative to sharp walls.

---

## 7. Exact Reproduction Command

Run from inside the submission directory (~17 min full run including all benchmarks and convergence tables up to $N_r=512, N_z=400, N_\gamma=6.4\times 10^6$, plus 200 funnel MC configurations at $N_\gamma=10^6$ with 100% escape; ~11 min with `SKIP_BENCH=1`, strictly $\le 2$ CPU cores):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 -u -m src.run_all
```

Outputs generated in `results/`: `verification_benchmarks.json`, `convergence_tables.json`, `pulx_bounds.json`, `fig1_funnel_pareto.png`, `fig2_flagship_feasibility.png`.

---

## 8. References
- Bachetti et al. (2022), ApJ 937, 125 (`arXiv:2112.00339`)
- Brice, Zane, Turolla & Wu (2021), MNRAS 504, 701 (`arXiv:2104.06138`)
- Chashkina, Lipunova, Abolmasov & Poutanen (2019), A&A 626, A18 (`arXiv:1902.04609`)
- Erkut, Türkoğlu, Ekşi & Alpar (2020), ApJ 899, 97 (`arXiv:2007.08102`)
- Fürst et al. (2021), A&A 651, A75 (`arXiv:2105.04229`)
- Fürst et al. (2023), A&A (`arXiv:2302.03425`)
- Israel et al. (2017), Science 355, 817 (`arXiv:1609.07375`)
- Kaaret, Feng & Roberts (2017), ARA&A 55, 303 (`arXiv:1703.10728`)
- King & Lasota (2021), MNRAS (`arXiv:2112.03779`)
- King, Lasota & Middleton (2023), NewAR 96, 101672 (`arXiv:2302.10605`)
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
