# PC-015422: Angular-Momentum Loss Through a Magnetized Wind from the Earth–Protolunar Disk Boundary Layer

**Draft status:** Ready for independent verification (`submission/PC-015422/result.json` not yet written).  
**Exact reproduction command:**
```bash
python3 -W ignore::DeprecationWarning -u work/PC-015422/run_all.py && python3 -W ignore::DeprecationWarning work/PC-015422/make_figures.py
```
**Runtime & hardware:** ~100 s on 1 CPU core (`numpy 2.2.6`, `scipy 1.15.3`, `pandas 2.3.3`, `matplotlib 3.10.8`; total folder size ~2 MB).

---

## Executive Summary & Main Claim

Within a steady, axisymmetric 1D polytropic Weber–Davis / Sakurai flux-tube ($B_r\propto r^{-s}$, $s\in[2,3]$) and Matt & Pudritz (2008) dipolar/quadrupolar boundary-layer wind model coupled to (i) real Stewart M-ANEOS forsterite vapor thermodynamics, (ii) gas-phase chemical-equilibrium thermal ionization and dissociation (including polar-SiO electron–neutral scattering and full Ohmic/Hall/ambipolar diffusivities evaluated continuously along the wind streamline), (iii) a strict boundary-layer dissipation power cap, and (iv) an adaptive Filippov sliding-mode disk–Earth angular-momentum integrator extending Gammie et al. (2016) Eqs. (25)–(28):

1. **Realistic shear-amplified fields ($B_{p,0}\le 8\text{ kG}$) fail to shed the excess angular momentum of high-$L$ impacts during the MRI-active phase ($\alpha=0.05$):** Even if 100% of Mullen & Gammie's (2020) predominantly toroidal $B_\phi \simeq 8\text{ kG}$ boundary-layer field were converted into open poloidal flux with $T_{\rm BL}=10{,}000\text{ K}$ and no adiabatic freeze-out, a boundary-layer wind removes only **$\Delta L = 0.042\,L_{\rm EM}$ ($1.9\%$ of $L_{\rm tot}$)** for Ćuk–Stewart ($L_0=2.2\,L_{\rm EM}$), **$0.042\,L_{\rm EM}$ ($1.8\%$)** for Half-Earths ($2.3\,L_{\rm EM}$), **$0.065\text{–}0.067\,L_{\rm EM}$ ($2.4\text{–}2.5\%$)** for Synestia ($2.7\,L_{\rm EM}$), and **$0.000\,L_{\rm EM}$** for Canonical ($1.0\,L_{\rm EM}$, quenched below the launching barrier). Moreover, for Ćuk–Stewart ($\gamma=1.15, T_{\rm BL}=10\text{ kK}$), the unmagnetized pure mass-loss baseline ($B_{p,0}=10^{-3}\text{ G}$, $r_A=1.00$, $M_w=0.633\,M_L$) already accounts for $0.0396\,L_{\rm EM}$ of the $0.0419\,L_{\rm EM}$ removed at $8\text{ kG}$, so the *magnetic* torque boost above $B=0$ is only **$0.0023\,L_{\rm EM}$ ($0.11\%$ of $L_{\rm tot}$)**.
2. **Exact self-quenching spin-equilibrium bound ($B_{p,0}\to\infty$ floor, sub-Keplerian BL winds):** For a sub-Keplerian boundary-layer wind ($f_{\rm rot}=\Omega_\oplus/\Omega_K(R_{\rm BL})<1$) with any polytropic index $\gamma>1$, spinning down the proto-Earth lowers $f_{\rm rot}$ and raises the corotation potential barrier $\Delta\tilde\Phi_{\rm co}(f_{\rm rot}) = 1 + \frac{1}{2}f_{\rm rot}^2 - \frac{3}{2}f_{\rm rot}^{2/3}$ until it meets the dimensionless base enthalpy $h_0 = \frac{\gamma}{\gamma-1}\frac{k_B T_{\rm BL}}{\mu v_{K0}^2}$. (Inclined non-monopole launch angles $\theta_B<90^\circ$ from the sub-Keplerian BL only *raise* $\Delta\tilde\Phi_{\rm co}$ further, whereas a **Keplerian disk wind** at $f_{\rm rot}=1, \theta_B>30^\circ$ has $\Delta\tilde\Phi_{\rm co}=0$ and is NOT subject to this floor.) The BL wind locks into a Filippov sliding-mode spin equilibrium at $f_{\rm quench}(T_{\rm BL},\gamma,\mu)$, imposing a hard, $B_{p,0}$-independent lower bound $L_{\rm floor} = I_\oplus f_{\rm quench}\Omega_K(R_{\rm BL}) + J_D(t_{\rm dec})$.
   - For silicate vapor ($\mu=28\,m_p$) with Stewart M-ANEOS pure-vapor $\Gamma_{\rm ad}\simeq 1.20$ or nominal $\gamma=1.15$, **no finite field strength ($B_{p,0}\to\infty$)** lowers $L_{\rm tot}$ to $1.0\,L_{\rm EM}$ unless $T_{\rm BL}\gtrsim 13\text{–}17\text{ kK}$ (or $\gamma\le 1.116$ at $10\text{ kK}$ for Ćuk–Stewart, where $L_{\rm floor}=0.919\,L_{\rm EM}$; Half-Earths and Synestia remain $>1.0\,L_{\rm EM}$ even at $\gamma=1.116, T_{\rm BL}=10\text{ kK}$).
   - At $T_{\rm BL}=10\text{ kK}, \gamma=1.15$, Filippov-RK4 integrations reproduce the closed-form floor to $\le 0.001\,L_{\rm EM}$ across all $\alpha\in[10^{-4},0.1]$ and all geometries: **`L_floor = 1.172` (RK4: `1.171`) $L_{\rm EM}$** for Ćuk–Stewart, **`1.405` (RK4: `1.405`)** for Half-Earths, and **`1.409` (RK4: `1.408`)** for Synestia.
3. **Near-isothermal escape hatch ($\gamma=1.05, T_{\rm BL}=10\text{ kK}$):** When $h_0 > 1$ removes the barrier ($f_{\rm quench}=0$), $L_{\rm end}\le L_{\rm EM}$ becomes achievable, with exact scaling $B_{p,\rm crit}\propto\alpha^{1/2}$:
   - For Ćuk–Stewart ($s=2$ split-monopole, $f_w=0.5$, $\epsilon_w=1.0$): $B_{p,\rm crit}=5.4\text{ kG}$ ($\alpha=10^{-4}$), $17.1\text{ kG}$ ($10^{-3}$), $54.2\text{ kG}$ ($10^{-2}$), $121.0\text{ kG}$ ($0.05$), and $170.9\text{ kG}$ ($0.10$). (Note: at $B_{p,0}=121\text{ kG}, \gamma=1.05, T_{\rm BL}=10\text{ kK}$, the wind stays ambipolar-coupled at realistic BL densities $\rho_0\in[10^{-6},10^{-4}]\text{ g cm}^{-3}$ with $\mathrm{Re}_{M,A}=7.83\times 10^4\text{–}5.89\times 10^8$, though it decouples at tenuous $\rho_0=10^{-8}\text{ g cm}^{-3}$ where $\mathrm{Re}_{M,A}=8.11$.)
   - **Geometry penalty** relative to split-monopole at $\alpha=0.05$: dipolar (Matt & Pudritz 2008) raises $B_{p,\rm crit}$ by **$2.2\times$** ($264.0\text{ kG}$), super-radial $s=3$ by **$3.2\times$** ($383.3\text{ kG}$), and quadrupolar by **$16.3\times$** ($1{,}975.8\text{ kG}$). Extending the bracket to $10^{6.9}\text{ G}=7{,}943\text{ kG}$ resolves all 15 quadrupole $\gamma=1.05$ cases (`0` capped/unresolved). Only at ultra-low viscosity $\alpha\sim 10^{-4}$ (disk lifetime $\sim 8.5\text{ yr}$, incompatible with rapid MRI spreading) does $B_{p,\rm crit}\le 8\text{ kG}$ (and only for $s=2$ monopole: $5.4\text{ kG}$ CS, $5.5\text{ kG}$ HE, $4.8\text{ kG}$ Synestia).
4. **Non-ideal MHD breakdown along the streamline (Hall & ambipolar dominate over Ohmic):** Evaluating exact chemical-equilibrium ionization and collisions along 108 Weber–Davis streamlines (`77` converged trans-magnetosonic solutions; `16` `base_not_subslow` where base flow exceeds the local slow magnetosonic speed, `0` below the corotation barrier; `11` super-Alfvénic hydro-dominated; `4` solver failures), only **`23/77` (`30%`) remain magnetically coupled ($\mathrm{Re}_{M,\rm eff}\ge 10$) continuously to $r_A$**. Crucially, among all 23 coupled solutions, **$\eta_H/\eta_O \in [3.95,\,4.34\times 10^3]$** and **$\eta_A/\eta_O \in [1.38,\,2.65\times 10^6]$ at $r_A$**. Even if condensation latent heat buffers $T\ge 2{,}000\text{ K}$ (keeping Ohmic $\mathrm{Re}_{M,O}=4.71\times 10^8$), **ambipolar diffusion** ($\eta_A/\eta_O=6.12\times 10^8$) still decouples neutrals from ions before $r_A$ ($r_{\rm dec}=1.91 < r_A=28.83\,R_{\rm BL}$).
5. **Toroidal magnetic-tower bound ($B_\phi=8\text{ kG}$, Mullen & Gammie 2020):** A purely toroidal boundary-layer field carries **zero** net angular-momentum torque. Even across the full boundary-layer annulus $A=4\pi R_{\rm BL} H_{\rm BL}$ ($H_{\rm BL}=0.25 R_{\rm BL}$), shedding $1\,L_{\rm EM}$ in $200\text{ hr}$ is impossible even at $B_p/B_\phi=1$ ($\Delta L_{200\,\rm hr}=0.0131\,L_{\rm EM}$); over $1\text{ yr}$ at $B_p/B_\phi=0.1$, $\Delta L_{1\,\rm yr}=0.0575\,L_{\rm EM}$ (requiring $B_p/B_\phi \gtrsim 1$ for $\sim 0.57\,L_{\rm EM}$). Combined with Sossi et al.'s (2024) thermal-stratification caveat delaying a core geodynamo past Moon formation, these results disfavor a boundary-layer magnetized wind as the primary angular-momentum sink for high-$L$ impacts unless an external/amplified open poloidal field reaches tens to hundreds of kG and maintains a nearly isothermal ($\gamma\lesssim 1.05\text{–}1.10$) or volatile-light ($\mu\lesssim 12\,m_p$) ionized wind out to $r_A$.

---

## 1. Prior Literature & What Is New Here

Opened sources cited in this report (no unopened paper is cited for numerical claims):
- **Gammie, Liao & Ricker (2016), *ApJ* 828, 58** ([arXiv:1607.02132](https://arxiv.org/abs/1607.02132), full 22-page PDF opened): Established optically thick disk runaway heating, pure-atomic Saha $\mathrm{Re}_M$ (Eqs. 20–24, noting in §3 that full chemical equilibrium and non-midplane Hall/ambipolar terms remain to be evaluated), disk similarity solution (Eqs. 25–28), and speculated on a boundary-layer magnetized wind by T Tauri analogy ($l_w/l_{\rm acc}\simeq (r_A/r_*)^2$).
- **Mullen & Gammie (2020), *ApJL* 903, L15** ([arXiv:2010.04798](https://arxiv.org/abs/2010.04798), DOI `10.3847/2041-8213/abbffd`, full PDF opened): 3D ideal-MHD Athena++ hit-and-run simulation (Tillotson granite, $\Delta x=175, 350\text{ km}$, $t=240\text{ hr}$) finding shear-amplified predominantly toroidal $B_\phi\sim 8\text{ kG}$ ($\beta\simeq 600$) in the MRI-stable boundary layer and disk MRI $\alpha\simeq 5\times 10^{-2}$ for $B_0=1\text{ kG}$ (unresolved for $1\;\mu\text{G}$). Did not model winds, non-ideal MHD, or $\Delta L/L_{\rm tot}$.
- **Canup et al. (2021/2023), *Rev. Mineral. Geochem.* 89** ([arXiv:2103.02045](https://arxiv.org/abs/2103.02045), §4.3, §4.7.3, p. 43 opened): Explicitly lists boundary-layer magnetized wind angular-momentum loss as requiring further study.
- **Sossi, Nakajima & Khan (2024/2025), *Treatise on Geochemistry* 3rd ed.** ([arXiv:2408.16840](https://arxiv.org/abs/2408.16840), p. 48 opened): Notes post-impact thermal stratification of Earth's core and mantle delays convection beyond the 10–100 yr lunar accretion timescale, suppressing an Earth-driven dynamo field.
- **Hull et al. (2023/2024), *PSJ* 5** ([arXiv:2310.14476](https://arxiv.org/abs/2310.14476), Tables 2–3 opened): Canonical SPH post-impact equatorial/polar proto-Earth radii reach $a\simeq 11{,}263\text{ km}\approx 1.77\,R_\oplus$, motivating our inflated $R_{\rm BL}\in[1.0,1.75]\,R_\oplus$ sweep.
- **Matt & Pudritz (2008), *ApJ* 678, 1109** ([arXiv:0801.0436](https://arxiv.org/abs/0801.0436), Eqs. 14–15, §4.2, Fig. 5 opened): Provides 2D MHD dipolar ($K=2.11, m=0.223$ at $f=0.1$; solar-spin $K=3.0, m=0.19$) and quadrupolar ($K=1.7, m=0.15$) lever-arm fits $r_A/R_* = K[B_*^2 R_*^2/(\dot M_w v_{\rm esc})]^m$ (cgs-Gaussian without $4\pi$).
- **Pahlevan, Youdin & Sossi (2026), v1 5 Mar / v3 16 Dec 2026** ([arXiv:2603.05322](https://arxiv.org/abs/2603.05322), §1–2.6, §5, Appendices A–C, Table B1, Table C2 opened): Models *unmagnetized* C–O–H+Na hydrodynamic outflows from a late-stage (~2,800–3,000 K) disk for volatile depletion. Provides JANAF $\text{O}_2$ dissociation regression (Table B1) and rotating-disk Parker benchmark (Table C2).
- **Stewart M-ANEOS forsterite table** (`github.com/ststewart/aneos-forsterite-2019`, `NEW-SESAME-STD-NOTENSION.TXT`, extracted to compact 1.06 MB `forsterite_vapor_cache.npz`).

**What is new here:** To our knowledge, no prior opened paper combines (a) exact trans-magnetosonic Weber–Davis + super-radial flux-tube critical-point solutions, (b) Stewart M-ANEOS forsterite vapor thermodynamics ($\Gamma_{\rm ad}, T_{\rm BL}(\Omega_\oplus)$), (c) chemical-equilibrium dissociation + polar-SiO electron scattering + Ohmic/Hall/ambipolar decoupling along the expanding wind streamline, (d) the strict boundary-layer dissipation cap + exact Filippov sliding-mode self-quenching floor theorem $L_{\rm floor}$, and (e) geometry comparisons across monopole, super-radial, dipolar, quadrupolar, and toroidal magnetic-tower limits for all four leading Moon-forming impact classes.

*(Standard textbook formulations referenced via Gammie+2016/Matt & Pudritz 2008/Pahlevan+2026 without claiming direct opening of the original papers: Weber & Davis 1967, Parker 1958, Draine et al. 1983, Melosh 2007, Sakurai 1985.)*

---

## 2. Methods & Equations

### 2.1 Stewart M-ANEOS Forsterite Vapor Thermodynamics (`eos_vapor.py`)
We extract SESAME Record 301 ($\rho\in[1.19\times 10^{-12}, 10.0]\text{ g cm}^{-3}$, $T\in[1503, 37233]\text{ K}$, subsampled to $279\times 250$ with **full raw $\rho$ resolution across $10^{-5}\text{–}2\times 10^{-2}\text{ g cm}^{-3}$** to resolve the saturation plateau kink) using $S=(U-A)/T$. Central finite differences at $\rho=10^{-3}\text{ g cm}^{-3}$ yield $P=10.344\text{ bar}, \Gamma_{\rm ad}=1.128$ across the $4{,}000\text{ K}$ liquid–vapor transition, and $\Gamma_{\rm ad}=(\partial\ln P/\partial\ln\rho)_S \in [1.202, 1.212]$ in the pure vapor regime ($T=6\text{–}10\text{ kK}$, $\mu_{\rm eff}=24.2\text{–}27.7\,m_p$, $c_s=1.47\text{–}2.02\text{ km s}^{-1}$). Tracing exact isentropes from $\rho_0=10^{-3}\text{ g cm}^{-3}$ down to $10^{-9}\text{ g cm}^{-3}$ gives effective polytropic exponents **$\Gamma_{\rm eff}=1.116$ ($6{,}000\text{ K}$)** and **$1.138$ ($8{,}000\text{ K}$)** (softened by dissociation/condensation latent heat). Boundary-layer dissipation $\Delta u_{\rm BL} = \frac{1}{2} R_{\rm BL}^2(\Omega_K - \Omega_\oplus)^2$ sets $T_{\rm BL}$ via $U(\rho, T_{\rm BL}) = U(\rho, T_{\rm in}) + \Delta u_{\rm BL}$:

| $R_{\rm BL}/R_\oplus$ | $P_K$ (hr) | $P_\oplus$ (hr) | $f_{\rm rot}$ | $\Delta u_{\rm BL}$ (MJ/kg) | $\Delta u_{\rm BL}$ (eV/nuc) | $T_{\rm BL}$ from 3.5 kK | $T_{\rm BL}$ from 5.0 kK | $\Delta\tilde\Phi_{\rm co}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 1.41 | 2.30 | 0.611 | 4.73 | 0.049 | 3,754 K | 7,381 K | 0.1065 |
| 1.00 | 1.41 | 4.05 | 0.347 | 13.33 | 0.139 | 5,003 K | 10,476 K | 0.3194 |
| 1.15 | 1.73 | 2.30 | 0.754 | 1.65 | 0.017 | 3,611 K | 5,802 K | 0.0417 |
| 1.15 | 1.73 | 4.05 | 0.428 | 8.90 | 0.093 | 3,893 K | 9,070 K | 0.2396 |
| 1.15 | 1.73 | 5.00 | 0.347 | 11.61 | 0.121 | 4,307 K | 9,955 K | 0.3198 |
| 1.30 | 2.08 | 2.30 | 0.906 | 0.21 | 0.002 | 3,516 K | 5,097 K | 0.0060 |
| 1.30 | 2.08 | 4.05 | 0.514 | 5.67 | 0.059 | 3,783 K | 7,808 K | 0.1692 |
| 1.50 | 2.58 | 3.00 | 0.861 | 0.40 | 0.004 | 3,531 K | 5,186 K | 0.0131 |
| 1.50 | 2.58 | 4.05 | 0.638 | 2.74 | 0.029 | 3,663 K | 6,375 K | 0.0920 |
| 1.75 | 3.25 | 4.05 | 0.804 | 0.69 | 0.007 | 3,550 K | 5,323 K | 0.0264 |

*(All exact values are saved in `results.json` under `eos_diagnostics.bl_heating_table`. Crucial physical insight: fast-spinning high-$L$ proto-Earths have tiny $(\Omega_K-\Omega_\oplus)^2$, so BL shock heating is weak initially, then grows as Earth spins down!)*

### 2.2 Multi-Species Ionization, Molecular Dissociation & Non-Ideal MHD (`ionization_nimhd.py`)
- Composition: Lunar soil (Gammie+2016 Table 1: O 61, Na 0.29, Mg 5.1, Al 7.5, Si 17, K 0.058, Ca 4.8, Ti 0.71, Fe 4.0, normalized to 1), with NIST first ionization potentials (K 4.3407, Na 5.1391, Al 5.9858, Ca 6.1132, Ti 6.8281, Mg 7.6462, Fe 7.9025, Si 8.1517, O 13.6181, SiO 11.49 eV).
- Coupled neutral molecular dissociation solved globally via monotonic `brentq` in $\log_{10} n_{\rm O}$: $\text{SiO}$ ($D_0=8.26\text{ eV}$), $\text{O}_2$ (Pahlevan+2026 Table B1 JANAF fit; cross-checked against rigid-rotor/harmonic-oscillator stat-mech within ratio $1.28\text{–}1.71$ across $3\text{–}6\text{ kK}$), $\text{MgO}$ ($3.90\text{ eV}$), $\text{FeO}$ ($4.20\text{ eV}$).
- Exact global charge neutrality solved via `brentq` in $\log_{10} n_e$.
- Electron–neutral scattering: atomic $\sigma_{en}=10^{-15}\text{ cm}^2$ (Gammie+2016) plus thermal-averaged Born dipole cross section for polar $\text{SiO}$ ($d=3.10\text{ D}$): $\sigma_{m,\rm SiO}(T)=\frac{4\pi}{3}(e d/\hbar)^2 \frac{m_e}{k_B T} = 1.38\times 10^{-14}\text{ cm}^2$ at $4{,}000\text{ K}$ ($9.18\times 10^{-15}$ at $6{,}000\text{ K}$; note the exact Lorentz conductivity integral for $\nu\propto v^{-1}$ adds $\sim 1.18\times$ relative to Drude).
- Electron–ion Coulomb collision frequency with dynamic Spitzer $\ln\Lambda$ (clamped $\ge 2.0$; fixed $\ln\Lambda=4.0$ for the Gammie+2016 benchmark; note Gammie+2016's $\nu_{ei}$ prefactor $8\pi/v_e^3$ is $1.851\times$ standard Spitzer $4\sqrt{2\pi}/3$).
- Diffusivities (cgs-Gaussian): $\eta_O = c^2 m_e(\nu_{en}+\nu_{ei})/(4\pi n_e e^2)$, $\eta_H = c B/(4\pi e n_e)$, and exact two-fluid $\eta_A = B^2\rho_n/(4\pi \gamma_d \rho_i \rho_{\rm gas}^2)$ ($\gamma_d = 1.7\times 10^{13}\text{ cm}^3\text{ s}^{-1}\text{ g}^{-1}$, valid at arbitrary ionization fraction). Along the wind streamline, $\mathrm{Re}_{M,O}=v_{\rm ch}r/\eta_O$, $\mathrm{Re}_{M,H}=v_{\rm ch}r/\eta_H$, $\mathrm{Am}_w=v_{\rm ch}r/\eta_A$ ($v_{\rm ch}=\max(v_{A,r}, u)$), and $\mathrm{Re}_{M,\rm eff}=(\mathrm{Re}_{M,O}^{-1}+\mathrm{Am}_w^{-1})^{-1}$.
- *Note on refractory oxides:* Keeping Al and Ca atomic at $T\gtrsim 4{,}000\text{ K}$ provides a conservative **upper bound** on $n_e$ (making our decoupling finding even more robust!); below $3{,}000\text{ K}$, K and Na supply $>85\%$ of free electrons, and optional freeze-out at $T_{\rm freeze}=1{,}600\text{ K}$ brackets grain/alkali condensation.

### 2.3 Exact 1D Weber–Davis + Flux-Tube Wind Solver (`weber_davis.py`)
For steady axisymmetric equatorial MHD with $A(r)\propto r^s$ ($B_r(r)=B_0(r_0/r)^s$, $\rho u r^s=\text{const}$), normalized to the Alfvén point ($x=r/r_A$, $y=u/u_A$, $M^2=yx^s=\rho_A/\rho$), the co-rotating Bernoulli function is:
$$H_{\rm eff}(x,y)=\frac{1}{2}y^2+\frac{1}{2}\omega_A^2\left[\frac{M^2(x^{-1}-x)}{M^2-1}\right]^2-\frac{1}{2}\omega_A^2 x^2+\tilde h(M^{-2})-\frac{g_A}{x}.$$
Given physical dimensionless inputs $(\gamma, s, f_{\rm rot}, \Theta_0, \sigma_0)$ with $f_{\rm rot}=\Omega r_0/v_{K0}$, $\Theta_0=a_0^2/v_{K0}^2$, $\sigma_0=v_{A0}^2/v_{K0}^2$, the exact Alfvén identities
$$g_A = M_0^2 x_0^{1-2s}/\sigma_0,\qquad \omega_A = f_{\rm rot}\sqrt{g_A}\,x_0^{-3/2},\qquad \beta_A = \Theta_0(g_A/x_0)M_0^{2(\gamma-1)}$$
reduce the 7D critical-point problem to a **2D root-find** $H_s(x_0,M_0)=H_0$, $H_f(x_0,M_0)=H_0$, followed by exact pointwise `brentq` inversion of $H_{\rm eff}(x,y)=H_0$ along the physical branch.

**Exact rigid-field ($B\to\infty$) launching & self-quenching barrier:**
$$\frac{\Theta_0}{\gamma-1} > \Delta\tilde\Phi_{\rm co}(f_{\rm rot}) \equiv 1 + \frac{1}{2}f_{\rm rot}^2 - \frac{3}{2}f_{\rm rot}^{2/3}.$$
When violated, even infinitely rigid magnetic field lines cannot launch a steady sub-slow-to-supersonic polytropic wind.

### 2.4 Coupled Disk–Earth Evolution & Filippov Sliding Mode (`disk_wind_evolution.py`)
Extending Gammie+2016 Eqs. (25)–(26) with physical inner-edge accretion angular momentum $\ell_{\rm in}=\sqrt{GM_\oplus R_{\rm BL}}$:
$$\dot M_D = -\dot M_{\rm acc},\quad \dot J_D = -\dot M_{\rm acc}\ell_{\rm in},\quad \dot J_\oplus = +\dot M_{\rm acc}\ell_{\rm in} - \tau_w,$$
with $\dot M_{\rm acc}=\alpha h^2\Omega(r_D) M_D$ ($h=0.5$), $\dot M_w \le \min\bigl(f_w \dot M_{\rm acc},\; \epsilon_w L_{\rm BL}/E_{\rm lift}\bigr)$ where $L_{\rm BL}=\frac{1}{2}\dot M_{\rm acc} R_{\rm BL}^2(\Omega_K-\Omega_\oplus)^2$ and $E_{\rm lift}=\max(\Delta\tilde\Phi_{\rm co},0.5\Theta_0)v_{K0}^2$, and $\tau_w = \dot M_w \Omega_\oplus r_A^2$. (Also tested: `wind_origin="disk"`, a **BL-gated wind draining disk AM** directly rather than a Keplerian Blandford–Payne disk wind — it still gates on Earth's sub-Keplerian $f_{\rm rot}, \Delta\tilde\Phi_{\rm co}(f_{\rm rot}), L_{\rm BL}$, and $R_{\rm BL}$.)
- **Lever-arm geometries:** Exact flux-tube relation $x^s u_A = B_{p,0}^2 R_{\rm BL}^2/\dot M_w$ (calibrated against exact `weber_davis.py` to ratios $0.934\text{–}0.993$ for $s=2.0$, $0.947\text{–}1.027$ for $s=2.5$, and $0.916\text{–}1.001$ for $s=3.0$ across $\sigma_0\in[0.5,50]$; full table in `results.json` `lever_arm_calibration`), and Matt & Pudritz (2008) Eq. (14) dipolar ($K=2.11, m=0.223$, fit originally at $f=0.1$) and quadrupolar ($K=1.70, m=0.150$) fits capped by the split-monopole ceiling (since dipole lines open out when $\Upsilon\lesssim 1$).
- **Exact Filippov sliding mode:** Once $J_\oplus$ reaches $J_{\oplus,\rm quench} = I_\oplus f_{\rm quench}\Omega_K(R_{\rm BL})$ from above (and $k_\epsilon[2]\le 0$), the wind pins $\dot J_\oplus=0$ by removing $\tau_w=\dot M_{\rm acc}\ell_{\rm in}$. For $J_\oplus < J_{\oplus,\rm quench}$ strictly (e.g. `canonical`), the wind stays off ($\tau_w=0$).
- **Exact analytic disk angular momentum at decoupling ($T_D = h^2 T_{\rm vir}(r_D) = 4{,}000\text{ K}$):** Since $d(M_D\sqrt{r_D})=\sqrt{R_{\rm BL}}\,dM_D$, $M_D(\sqrt{r_D}-\sqrt{R_{\rm BL}})=\text{const}$ gives $M_{D,\rm dec}=1.232\,M_L$ and $J_{D,\rm dec}=0.278\,L_{\rm EM}$ for Ćuk–Stewart ($0.554$ HE, $0.651$ Synestia).
- **Constants & initial scenarios:** $L_{\rm EM}=3.4543\times 10^{41}\text{ g cm}^2\text{ s}^{-1}$, $R_{\rm Hill}=234.9\,R_\oplus$. Scenarios (`IMPACT_SCENARIOS`): `canonical` ($L_0=1.0\,L_{\rm EM}, M_{D0}=2.0\,M_L, r_{D0}=2.5\,R_\oplus, R_{\rm BL}=1.15\,R_\oplus, I/MR^2=0.34$), `cuk_stewart` ($2.2, 2.5, 2.5, 1.15, 0.36$), `half_earths` ($2.3, 4.0, 3.0, 1.30, 0.38$), `synestia` ($2.7, 5.0, 3.0, 1.50, 0.40$).

---

## 3. Verification, Benchmarks & Convergence

| Benchmark / Check | Result | Reference / Exact | Error / Status |
|---|---|---|---|
| **Pahlevan+2026 (`2603.05322`) Table C2**, $\Gamma=1.192$ | $r_c=281.0\,R_\oplus$, $v_0=0.656\text{ m/s}$ | $273\,R_\oplus$, $0.67\text{ m/s}$ | $2.9\%$, $2.1\%$ (Note: pub $M_0=4\times 10^{-5}$ is a missing-zero typo vs $0.67/1320=5.1\times 10^{-4}$) |
| Pahlevan+2026 Table C2, $\Gamma=1.182$ | $r_c=134.0\,R_\oplus$, $v_0=5.321\text{ m/s}$, $M_0=0.00403$ | $136\,R_\oplus$, $5.23\text{ m/s}$, $0.004$ | $1.5\%$, $1.7\%$, $0.8\%$ |
| Pahlevan+2026 Table C2, $\Gamma=1.172$ | $r_c=88.3\,R_\oplus$, $v_0=15.49\text{ m/s}$, $M_0=0.0117$ | $88\,R_\oplus$, $15.8\text{ m/s}$, $0.011$ | $0.4\%$, $1.9\%$, $6.4\%$ |
| **Weber–Davis solar iso** ($1.5\times 10^6\text{ K}, 2\text{ G}$) | $r_s=4.61$, $r_A=20.35$, $r_f=20.45\,R_\odot$, $u_0=1.33\text{ km/s}$, $u_{1\rm AU}=560\text{ km/s}$ | $\Delta\mathcal{L}, \Delta\Omega_F, \Delta k, \Delta H$ & `solve_ivp` | $\Delta\mathcal{L}=3.9\times 10^{-15}$, $\Delta\Omega_F=3.8\times 10^{-15}$, $\Delta k=2.2\times 10^{-16}$, $\Delta H=4.2\times 10^{-13}$, **ODE $=1.0\times 10^{-11}$** |
| **Parker limit** ($\gamma=1.15, \Theta_0=0.25, f=10^{-4}, \sigma_0=0.1$) | $u_0=0.06674719$ | $u_{0,\rm Parker}=0.06674718$ | **$1.52\times 10^{-7}$** |
| **Rigid-field / Michel limit** ($\sigma_0=0.1\to 10^4$) | $u_0: 0.004319\to 0.0050999$; $r_A: 38.18\to 176.97$ | $u_{0,\rm rig}=0.0051004$; $100^{1/3}\times 38.18=177.2$ | **$9.3\times 10^{-5}$**; **$0.13\%$** |
| **Gammie+2016 Eqs. (27)–(28)** ($t=160\text{ hr}$) | $r_D=10.08215837$, $M_D=2.72743164$ | Exact similarity | **$1.72\times 10^{-12}$**, **$8.59\times 10^{-13}$** |
| **Gammie+2016 Eq. (24)** ($\mathrm{Re}_M=10^4$, pure atomic) | $1\,R_\oplus$: $2236/2684/2967\text{ K}$ ($\rho=10^{-6}/10^{-4}/10^{-3}$) | Eq. (24): $2272/2757/3086\text{ K}$ | $-36$ to $-119\text{ K}$ at $1\,R_\oplus$; $-165$ to $-512\text{ K}$ at $2\text{–}8\,R_\oplus$ (note Eq. 24 uses $0.091\ln x$ vs Saha $1.5/5.96=0.252\ln x$; mol+Born-SiO raises $T_{\rm crit}$ by $+272$ to $+345\text{ K}$ at $1\,R_\oplus$) |
| **RK4 angular-momentum conservation** (all 168 grid runs) | $\max |(\Delta L - \int\tau_w dt)/L_0|$ | $0$ | **$1.01\times 10^{-15}$** |
| **RK4 time-step convergence** (`dt = 4, 2, 1, 0.5, 0.25 hr`) | $\Delta L = 0.9605, 0.9605, 0.9608, 0.9636, 0.9614\,L_{\rm EM}$ | Finest $0.25\text{ hr}$ | **$0.06\%$** at `1 hr` ($0.23\%$ $O(\Delta t)$ exit-check jitter at `0.5 hr`) |
| **Streamline grid convergence** (`n_pts = 50, 100, 200, 400`) | $r_{\rm dec} = 1.850, 1.909, 1.903, 1.900\,R_{\rm BL}$ | Finest `400` | **$0.16\%$** from `200→400` |

*(Also checked: `O2` stat-mech vs Pahlevan+2026 Table B1 JANAF agrees within $1.28\text{–}1.71\times$ across $3\text{–}6\text{ kK}$. All `lever_arm_calibration` entries are stored in `results.json`.)*

---

## 4. Key Results

![Launching barrier and non-ideal MHD streamline](fig1_launching_and_decoupling.png)

### 4.1 Sub-question A: Streamline Non-Ideal MHD Coupling & Microphysics Sensitivity
In the 108-case Weber–Davis sweep (`streamline_sweep.csv`; $P_\oplus\in\{2.3,2.5,4.05\}\text{ hr}$, $R_{\rm BL}\in\{1.0,1.3\}\,R_\oplus$, $T_0\in[4,12]\text{ kK}$, $\rho_0\in[10^{-10},10^{-6}]\text{ g cm}^{-3}$, $B_0\in[10,8000]\text{ G}$, $\gamma=1.15, \mu=28$):
- **77/108 converged** (`16` `base_not_subslow` where the base flow exceeds the local slow magnetosonic speed, `0` below the corotation barrier; `11` super-Alfvénic hydro-dominated where $u_{0,\rm rig} \ge v_{A,0}$; `4` root-finder non-convergence).
- **Only 23/77 (30%) stay coupled ($\mathrm{Re}_{M,\rm eff}\ge 10$) out to $r_A$** (identical count with and without the $1{,}600\text{ K}$ freeze-out cutoff because ambipolar diffusion decouples the wind at or above $1{,}600\text{ K}$).
- Among all 23 coupled runs, **Hall and ambipolar ALWAYS exceed Ohmic at $r_A$**: $\eta_H/\eta_O\in[3.95, 4.34\times 10^3]$ and $\eta_A/\eta_O\in[1.38, 2.65\times 10^6]$.
- Peak ideal lever arm drops from **$1.74\times 10^5$** to **$202.9$** once non-ideal decoupling is imposed (e.g., at $P=4.05\text{ h}, R_{\rm BL}=1.0\,R_\oplus, T_0=10\text{ kK}, \rho_0=10^{-6}, B_0=100\text{ G}$: ideal $r_A=39.5\,R_\oplus$ collapses to $r_{\rm dec}=1.71\,R_\oplus$, shrinking $\ell_w/\ell_{K0}$ from $541$ to $1.01$).

**Microphysics sensitivity** (fixed $P=2.3\text{ h}, R_{\rm BL}=1.0\,R_\oplus, T_0=6\text{ kK}, \rho_0=10^{-8}\text{ g cm}^{-3}, B_0=1\text{ kG}$, `microphysics_sensitivity.csv`):

| Case | $r_A/R_{\rm BL}$ | $T(r_A)$ (K) | $\mathrm{Re}_{M,O}(r_A)$ | $\eta_H/\eta_O(r_A)$ | $\eta_A/\eta_O(r_A)$ | $r_{\rm dec,eff10}$ | Coupled? | $q_{\rm Ohm}/q_{\rm ad}(r_A)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline (mol+BornSiO, freeze 1600 K) | 28.83 | 594 | $0$ | — | — | 1.91 | No | — |
| Pure gas eq (no freeze-out) | 28.83 | 594 | $1.6\times 10^{-2}$ | $2.9\times 10^6$ | $4.7\times 10^{10}$ | 1.91 | No | $5.2\times 10^6$ |
| Pure atomic Saha (Gammie+2016) | 28.83 | 594 | $0.26$ | $4.7\times 10^7$ | $7.5\times 10^{11}$ | 1.91 | No | $3.3\times 10^5$ |
| $0.1\times$ Na/K (gas eq) | 28.83 | 594 | $5.0\times 10^{-3}$ | $2.9\times 10^6$ | $4.6\times 10^{10}$ | 1.77 | No | $1.7\times 10^7$ |
| $10\times$ Na/K (gas eq) | 28.83 | 594 | $5.1\times 10^{-2}$ | $3.0\times 10^6$ | $4.8\times 10^{10}$ | 2.31 | No | $1.6\times 10^6$ |
| High $\sigma_{\rm SiO}=3\times 10^{-14}\text{ cm}^2$ | 28.83 | 594 | $4.7\times 10^{-2}$ | $8.7\times 10^6$ | $1.4\times 10^{11}$ | 1.91 | No | $1.8\times 10^6$ |
| Droplet scavenging $10^{-3}$ | 28.83 | 594 | $1.6\times 10^{-5}$ | $2.9\times 10^6$ | $4.7\times 10^{10}$ | 1.26 | No | $5.2\times 10^9$ |
| Droplet scavenging $10^{-6}$ | 28.83 | 594 | $1.6\times 10^{-8}$ | $2.9\times 10^6$ | $4.7\times 10^{10}$ | 1.00 | No | $5.2\times 10^{12}$ |
| Latent-heat floor $T\ge 2{,}000\text{ K}$ | 28.83 | 2,000 | $4.7\times 10^8$ | $3.6\times 10^4$ | $6.1\times 10^8$ | 1.91 | No | $4.9\times 10^{-5}$ |
| $\gamma=1.116$ (M-ANEOS adiabat) | 26.11 | 1,076 | $3.2\times 10^6$ | $2.5\times 10^6$ | $2.7\times 10^{10}$ | 3.15 | No | $1.1\times 10^{-2}$ |
| $\gamma=1.20$ (M-ANEOS vapor) | 34.86 | 219 | $1.5\times 10^{-20}$ | $4.5\times 10^6$ | $1.5\times 10^{11}$ | 1.43 | No | $2.1\times 10^{25}$ |
| $\gamma=1.05$ (near-isothermal) | 22.48 | 2,992 | $5.8\times 10^8$ | $2.4\times 10^3$ | $1.1\times 10^7$ | 33.72 | **Yes** | $1.6\times 10^{-5}$ |
| H-rich volatile ($\mu=12, \gamma=1.16$) | 8.99 | 1,575 | $1.8\times 10^7$ | $2.0\times 10^4$ | $2.9\times 10^6$ | 8.19 | No | $6.8\times 10^{-5}$ |

*(Notice the physical subtlety revealed by $q_{\rm Ohm}/q_{\rm ad}$: for $\gamma\ge 1.15$, Ohmic/ambipolar dissipation becomes huge as $T$ drops below $\sim 1{,}500\text{ K}$, which can self-heat the gas toward $\sim 2{,}000\text{ K}$ — yet even at a $2{,}000\text{ K}$ latent-heat/dissipation floor, **ambipolar diffusion alone** still cuts off coupling at $1.91\,R_{\rm BL}$!)*

### 4.2 Coupled Evolution, Hard Self-Quenching Floor & Impact-Class Bounds

![Delta L and self-quenching wall](fig2_deltaL_and_selfquench.png)

At $\alpha=0.05$, $f_w=0.5$, $\epsilon_w=1.0$, $\gamma=1.15$ (EOS-derived $T_{\rm BL}$ + freeze-out cutoff):
- **Canonical ($L_0=1.0\,L_{\rm EM}$):** $\Delta L = 0.000\,L_{\rm EM}$ for all $B_{p,0}\in[0.1,1000]\text{ kG}$ (earth starts below $f_{\rm quench}$ and exits at $M_D=1.0\,M_L, P_\oplus=7.10\text{ hr}$).
- **Ćuk–Stewart ($2.2\,L_{\rm EM}$, $M_{D,\rm end}=1.23\,M_L$):** $B_{p,0}=8\text{ kG}\to\Delta L=0.042\,L_{\rm EM}$ ($1.9\%$); $30\text{ kG}\to 0.210$ ($9.5\%$); $100\text{ kG}\to 0.961$ ($43.7\%$); $300\text{–}1{,}000\text{ kG}$ saturate at **$\Delta L=1.013\,L_{\rm EM}$ ($L_{\rm end}=1.187\,L_{\rm EM}$, $P_\oplus=6.41\text{ hr}$)**.
- **Half-Earths ($2.3\,L_{\rm EM}$, $M_{D,\rm end}=2.45\,M_L$):** $8\text{ kG}\to 0.042\,L_{\rm EM}$ ($1.8\%$); $100\text{–}1{,}000\text{ kG}$ saturate at **$0.862\,L_{\rm EM}$ ($L_{\rm end}=1.438\,L_{\rm EM}$)**.
- **Synestia ($2.7\,L_{\rm EM}$, $M_{D,\rm end}=2.88\,M_L$):** $8\text{ kG}\to 0.067\,L_{\rm EM}$ ($2.5\%$); $100\text{–}1{,}000\text{ kG}$ saturate at **$1.230\,L_{\rm EM}$ ($L_{\rm end}=1.470\,L_{\rm EM}$)**.

*(Evolution sensitivity at CS, $\alpha=0.05, B_{p,0}=100\text{ kG}, s=2$ in `evolution_sensitivity.csv`: $f_w=0.1\to 0.590\,L_{\rm EM}$, $f_w=1.0\to 1.029$, $\epsilon_w=0.1\to 0.525$, $\gamma=1.20\to 0.772$, BL-gated wind draining disk AM `wind_origin=disk` $\to 0.261$ exhausting $M_D$ to $1.00\,M_L$ [NOT a Keplerian Blandford–Payne disk wind], `T_disk_dec=3000 K` $\to 1.055$ exhausting $M_D$ to $1.00\,M_L$ — **none** reaches $1.0\,L_{\rm EM}$!)*

### 4.3 Sub-question B: Critical Field $B_{p,\rm crit}$, Geometry Penalty & Toroidal Tower Bound

![B_crit phase diagram and analytic L_floor](fig3_bcrit_phase_diagram.png)

Selected rows from `b_crit_table.csv` ($f_w=0.5, \epsilon_w=1.0$; `inf` means $L_{\rm floor} > 1.0\,L_{\rm EM}$ so **no** field suffices):

| Scenario | $\alpha$ | Geometry | $\Delta L_{8\rm kG,10kK}$ ($L_{\rm EM}$) | $L_{\rm end,1MG,10kK}$ ($\gamma=1.15$) | $L_{\rm end,1MG,10kK}$ ($\gamma=1.05$) | $B_{p,\rm crit}$ ($\gamma=1.15$, kG) | $B_{p,\rm crit}$ ($\gamma=1.05$, kG) |
|---|---:|---|---:|---:|---:|---:|---:|
| Ćuk–Stewart | $10^{-4}$ | monopole ($s=2$) | 1.0286 | 1.171 | 0.278 | $\infty$ | **5.4** |
| Ćuk–Stewart | $10^{-4}$ | dipole (MP08) | 0.9628 | 1.171 | 0.280 | $\infty$ | **11.8** |
| Ćuk–Stewart | $10^{-4}$ | super-radial ($s=3$) | 0.6329 | 1.171 | 0.278 | $\infty$ | **17.2** |
| Ćuk–Stewart | $10^{-4}$ | quadrupole (MP08) | 0.3994 | 1.171 | 0.328 | $\infty$ | **89.3** |
| Ćuk–Stewart | $10^{-2}$ | monopole ($s=2$) | 0.1041 | 1.171 | 0.278 | $\infty$ | **54.2** |
| Ćuk–Stewart | $0.05$ | monopole ($s=2$) | 0.0419 | 1.171 | 0.278 | $\infty$ | **121.0** |
| Ćuk–Stewart | $0.05$ | dipole (MP08) | 0.0419 | 1.171 | 0.374 | $\infty$ | **264.0** |
| Ćuk–Stewart | $0.05$ | super-radial ($s=3$) | 0.0399 | 1.171 | 0.289 | $\infty$ | **383.3** |
| Ćuk–Stewart | $0.05$ | quadrupole (MP08) | 0.0419 | 1.282 | 1.282 | $\infty$ | **1,975.8** |
| Half-Earths | $10^{-4}$ | monopole ($s=2$) | 0.8948 | 1.405 | 0.554 | $\infty$ | **5.5** |
| Half-Earths | $0.05$ | monopole ($s=2$) | 0.0417 | 1.404 | 0.554 | $\infty$ | **123.3** |
| Synestia | $10^{-4}$ | monopole ($s=2$) | 1.2917 | 1.409 | 0.651 | $\infty$ | **4.8** |
| Synestia | $0.05$ | monopole ($s=2$) | 0.0647 | 1.408 | 0.651 | $\infty$ | **107.4** |
| Synestia | $0.05$ | dipole (MP08) | 0.0647 | 1.404 | 0.704 | $\infty$ | **342.3** |

*(Full 60-row table in `b_crit_table.csv`; with the bracket raised to $10^{6.9}\text{ G}=7{,}943\text{ kG}$, all 15 quadrupole $\gamma=1.05$ rows converge cleanly — e.g. HE $\alpha=0.05,0.10 \to 3{,}027.0, 4{,}277.7\text{ kG}$ and Syn $\alpha=0.05,0.10 \to 2{,}981.6, 4{,}217.1\text{ kG}$ — while every $\gamma=1.15, T_{\rm BL}=10\text{ kK}$ row truly has $L_{\rm floor}>1.0\,L_{\rm EM}$.)* **Exact analytic $L_{\rm floor}(T_{\rm BL},\gamma,\mu)$** (`l_floor_table.csv`) confirms that at $T_{\rm BL}=10\text{ kK}, \mu=28$, reaching $L_{\rm floor}\le 1.0\,L_{\rm EM}$ requires $\gamma\lesssim 1.12$ (CS), $\lesssim 1.10$ (HE/Syn), or at $\gamma=1.15$, $T_{\rm BL}\gtrsim 13\text{ kK}$ (CS) / $16\text{ kK}$ (HE/Syn). For H-rich $\mu=12, \gamma=1.16, T_{\rm BL}=6\text{ kK}$, CS just clears ($0.858\,L_{\rm EM}$), while HE ($1.048$) and Synestia ($1.006$) remain marginally above $1.0\,L_{\rm EM}$.

**Toroidal magnetic-tower bound ($B_\phi=8\text{ kG}$, $R_{\rm BL}=1.15\,R_\oplus$, $H_{\rm BL}=0.25\,R_{\rm BL}$):**
- $B_p/B_\phi=0$: $\tau=0$, $\Delta L=0$.
- $B_p/B_\phi=0.01$: $\tau=6.29\times 10^{31}\text{ dyn cm}$, $\Delta L_{200\rm hr}=1.3\times 10^{-4}\,L_{\rm EM}$, $\Delta L_{1\rm yr}=0.0057\,L_{\rm EM}$.
- $B_p/B_\phi=0.1$: $\tau=6.29\times 10^{32}\text{ dyn cm}$, $\Delta L_{200\rm hr}=0.0013\,L_{\rm EM}$, $\Delta L_{1\rm yr}=0.0575\,L_{\rm EM}$.
- $B_p/B_\phi=1.0$: $\tau=6.29\times 10^{33}\text{ dyn cm}$, $\Delta L_{200\rm hr}=0.0131\,L_{\rm EM}$, $\Delta L_{1\rm yr}=0.5749\,L_{\rm EM}$.

*(Check complete: all values verified directly against `b_crit_table.csv` and `results.json`.)*

---

## 5. Weakest Steps, Scope & What Remains Open

- **Weakest step:** The model is **1D steady axisymmetric** with a constant effective polytropic index $\gamma$, omitting (i) **2D/3D non-steady MHD** (magnetic-tower eruptions driven by wound-up toroidal pressure $B_\phi^2/8\pi$, reconnection, dead-zone pinching, and self-consistent non-ideal MHD back-reaction where **ambipolar heating** itself alters $\gamma$ and $T(r)$), (ii) radiative cooling/heating and condensation rain-out inside the wind, (iii) realistic **non-uniform boundary-layer radial/latitudinal structure** (mixing/accretion onto Earth at the equator vs. wind launching at higher latitudes where disk screening does not intercept field lines with $r_A < r_D$), and (iv) **volatile H-rich chemistry** coupled to self-consistent $f_{O_2}$ and alkali vapor-pressure equilibrium (as in Pahlevan+2026 for the cooler disk).
- **Exact scope:** Quantitative bounds apply strictly to **sub-Keplerian boundary-layer** winds in the tested 1D steady axisymmetric parameter grid ($R_{\rm BL}\in[1.0,1.75]\,R_\oplus$, $T_{\rm BL}\in[3.5,20]\text{ kK}$, $\alpha\in[10^{-4},0.1]$, $B_{p,0}\in[0.01,7943]\text{ kG}$, $\gamma\in[1.05,1.20]$, $f_w\in[0.1,1.0]$, $\epsilon_w\in[0.1,1.0]$, $s\in[2,3]$, MP08 dipole/quadrupole, four nominal impact-class states). They do **not** rule out (a) a **Keplerian Blandford–Payne disk wind** ($f_{\rm rot}=1, \theta_B>30^\circ$, where $\Delta\tilde\Phi_{\rm co}=0$ identically so no $L_{\rm floor}$ barrier applies) or (b) 3D unsteady toroidal magnetic-tower eruptions.
- **What remains open:** 3D global non-ideal MHD (explicit Ohmic + Hall + ambipolar, multi-phase EOS, radiative/latent-heat transport) simulations of the post-impact boundary layer, hot disk, and corona, specifically tracking (1) whether turbulent shear dynamos sustain coherent open poloidal flux $B_{p,0}\gtrsim 50\text{–}300\text{ kG}$ despite post-impact core/mantle thermal stratification, (2) whether ambipolar/Ohmic heating drives a self-heated near-isothermal ($\gamma_{\rm eff}\approx 1.05$) outflow, (3) whether a **Keplerian Blandford–Payne disk wind** sheds excess AM without facing the sub-Keplerian BL barrier, and (4) whether episodic toroidal magnetic-tower ejections bypass steady Weber–Davis constraints.

## Files in `work/PC-015422/`
- Code: `eos_vapor.py`, `ionization_nimhd.py`, `weber_davis.py`, `disk_wind_evolution.py`, `run_all.py`, `make_figures.py`
- Compact data: `forsterite_vapor_cache.npz` (1.06 MB), `results.json`, `streamline_sweep.csv`, `evolution_grid.csv`, `b_crit_table.csv`, `l_floor_table.csv`, `microphysics_sensitivity.csv`, `evolution_sensitivity.csv`
- Figures: `fig1_launching_and_decoupling.png`, `fig2_deltaL_and_selfquench.png`, `fig3_bcrit_phase_diagram.png`
