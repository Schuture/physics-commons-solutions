# Coupled Ion and Carrier Transport Across Protective Photoelectrode Coatings (`PC-012739`)

**Verdict:** `partial` — Establishes a validated, dimensionally consistent, coupled continuum framework (1D semiconductor Poisson–drift–diffusion + mixed ionic–electronic protective oxide with WKB tunneling, defect-band hopping, steric modified Nernst–Planck ion migration, charge-conserving defect passivation, and ALE moving-boundary dissolution + 2D axisymmetric pinhole transport/shunting) parameterized strictly from independent published data for `n-Si / a-TiO2 / NiFe-OER` in `1.0 M KOH` (`298.15 K`, `AM1.5G`), yielding closed-form scaling laws—including an exact self-similar Bikerman–Stefan–Wagner passivation speed theorem—and a 5-regime operating/failure map linking $(V_{\mathrm{ph}}, J_{\mathrm{ph}}, r_{\mathrm{corr}}, t_{\mathrm{fail}})$ to $(L_0, D_{\mathrm{ion}}, \sigma_{e,0}, \sigma_p/\sigma_{e,0}, f_{\mathrm{Cl}}, \chi, a, \rho_{\mathrm{pin}}, n)$. Marked `partial` (not `result`) because key solid-state ionic/corrosion rate constants ($D_{\mathrm{ion}}, k_{\mathrm{pass}}, \beta_{\mathrm{Cl}}, \alpha_{\mathrm{diss}}, c_{\max}$) are not uniquely pinned by existing independent experiments or ab initio calculations and are therefore swept explicitly; mechanical swelling/delamination (Palmolahti et al., 2024) and experimental validation on a controlled thickness/permeability sample series remain open.

---

## 1. Prior Literature Audit (through late 2026) and Gap

All cited papers were inspected during triage via bibliographic/abstract/full-text search:

1. **Mills, Lin, & Boettcher, *Phys. Rev. Lett.* 112, 148304 (2014)** (`10.1103/physrevlett.112.148304`) and **Lin, Bachman, & Boettcher, *J. Phys. Chem. Lett.* 6, 2427–2433 (2015)** (`10.1021/acs.jpclett.5b00904`): coupled semiconductor Poisson–drift–diffusion with ion-permeable redox electrocatalysts ("adaptive" vs "buried" junctions). **Gap:** no protective oxide layer with finite ionic/electronic transport, defect passivation, moving-boundary dissolution, or pinhole shunting.
2. **Hu et al., *Science* 344, 1005–1009 (2014)**: demonstrated defect-mediated "leaky" ALD `a-TiO2` protecting `n-p+-Si`, `GaAs`, and `GaP` in `1.0 M KOH` up to `143 nm` with `>30 mA cm^-2`. **Gap:** experimental; no coupled ionic–corrosion continuum law.
3. **Scheuermann et al., *Nat. Mater.* 15, 99–105 (2016)**: electronic MIS photovoltage design rules for thin `TiO2/Si` photoanodes (`V_oc` up to `630 mV`). **Gap:** static electronic-only; no ion permeation or degradation.
4. **Nunez et al., *J. Phys. Chem. C* 123(33), 20116–20129 (2019)** (`10.1021/acs.jpcc.9b04434`): measured dry ALD `a-TiO2` hopping transport via $\mathrm{Ti}^{3+}$ defect band (`N_d ~ 10^{19} cm^{-3}`, band width `0.83 eV` centered `1.47 eV` below CBM, free-electron density `~10^{16} cm^{-3}`, AC conductivity plateau `3.0 x 10^{-6} S cm^{-1}` for $f \le 10^5$ Hz). **Gap:** dry MIM only; no electrolyte, ions, or corrosion.
5. **Ros et al., *ACS Appl. Mater. Interfaces* 11(33), 29725–29735 (2019)** (`10.1021/acsami.9b05724`): `~100 nm` ALD `TiO2` with `5 nm` NiFe on Si in KOH; fully anatase layers (`300 °C`) conduct via grain boundaries/defects and undergo continuous current decay over `480 h` by a **self-passivation** mechanism ($\mathrm{OH}^-$ diffuses in under anodic field and passivates defective conduction pathways).
6. **Kriegel et al., *J. Mater. Chem. A* 8, 18173–18179 (2020)** (`10.1039/D0TA04878J`): ellipsometry showed linear `a-TiO2` dissolution of `0.2–2.2 nm h^{-1}` in acid, and inhomogeneous/pinhole-dominated failure in `1 M KOH`.
7. **Buabthong et al., *Energy Environ. Sci.* 13(11), 4269–4279 (2020)** (`10.1039/d0ee02032j`): quantified extrinsic pinholes in ALD `a-TiO2` on GaAs in `1.0 M KOH`; density drops strongly above `45 nm` and approaches zero above `~112 nm`, with stepwise pitting and thickness-dependent long-term failure.
8. **Dong et al., *Nat. Commun.* 14, 1865 (2023)** (`10.1038/s41467-023-37154-z`): residual Cl ligands in ALD `a-TiO2` accelerate alkaline dissolution/corrosion; in-situ water treatment lowers Cl, preserves amorphous uniformity, and extends Si photoanode lifetime to `~600 h` at `>30 mA cm^-2`.
9. **Palmolahti et al., *Surf. Coat. Technol.* 494, 131546 (2024)** (`10.1016/j.surfcoat.2024.131546`): in `1.0 M NaOH`, $\mathrm{Ti}^{3+}$-rich nanocrystalline rutile remained stable, microcrystalline anatase failed suddenly within `<10 h` via grain-boundary penetration, and amorphous `TiO2` failed gradually after swelling up to `3x` initial thickness.
10. **Zhou et al., *Nat. Commun.* 17, 1871 (2026)** (`10.1038/s41467-026-68665-0`): repeating `(O/M)_n` multilayer tunneling barriers (`(TiO2/Fe)_n`, etc.) on a **Si-based photocathode** decouple resistance from thickness; lifetime extrapolation relies on short dissolution measurements and geometric/rate assumptions.
11. **Moehl et al., *ACS Appl. Mater. Interfaces* 9(50), 43614–43622 (2017)** (`10.1021/acsami.7b12564`): experimental characterization of leaky ALD `a-TiO2` protection layers for water-splitting photoelectrodes (no coupled ionic–corrosion continuum PDE).
12. **Vargas-Arana & Leal-Perez, *J. Mater. Sci.: Mater. Energy* 2, 26 (2026)** (`10.1007/s44308-026-00041-2`): qualitative operando review emphasizing coupled ionic–electronic pathways. (No closed continuum corrosion–transport law.)

**Gap addressed here:** No published continuum model through late 2026 simultaneously couples (i) semiconductor Poisson–drift–diffusion, (ii) finite-thickness protective-oxide defect-band hopping + WKB direct tunneling + steric Bikerman ion migration + charge-conserving defect passivation, (iii) catalyst ion-permeability screening (buried-to-adaptive interpolation), (iv) moving-boundary chemical/Cl/field-assisted dissolution and interfacial Si corrosion, and (v) 2D axisymmetric pinhole current crowding, shunt collapse, and local $\mathrm{OH}^-$ depletion.

---

## 2. Mathematical Formulation (SI Units)

### 2.1 Domain and Quasi-Steady-State (QSS) Separation
Let $x = 0$ be the `n-Si` ohmic back contact (with passivated BSF $J_p(0) = 0$), $x = L_{\mathrm{Si}}$ the Si/oxide interface (optional thin $\mathrm{SiO}_x$ interlayer $\delta_{\mathrm{int}}$), and $x = L_{\mathrm{Si}} + L(t)$ the oxide/catalyst interface facing `1.0 M KOH` ($\psi_{\mathrm{el}} = 0$, $E_{\mathrm{OER}}^0 = 0$).

For baseline parameters ($L_0 = 50$ nm, $\sigma_{e,0} = 3\times 10^{-4}$ S m$^{-1}$, $N_{d,0} = 10^{25}$ m$^{-3}$, $\epsilon_{\mathrm{ox}} = 30$), the electronic transit and dielectric RC timescales are $\tau_{e,\mathrm{tr}} = 5.20\times 10^{-4}$ s and $\tau_{e,\mathrm{RC}} = \epsilon_{\mathrm{ox}}\epsilon_0 / \sigma_{e,0} = 8.85\times 10^{-7}$ s, while even at fast $D_{\mathrm{ion}} = 10^{-16}$ m$^2$ s$^{-1}$ ($\mathrm{Pe} \approx 40$), $\tau_{\mathrm{ion}} = 0.625$ s (and $6.25\times 10^4$ s at $D_{\mathrm{ion}} = 10^{-21}$ m$^2$ s$^{-1}$). Thus $\max(\tau_e)/\tau_{\mathrm{ion}} \le 8.31\times 10^{-4}$ (`verification_convergence.json`), rigorously justifying the adiabatic QSS electronic solve at each degradation step.

### 2.2 Coupled 1D Electronic Model (`model1d_electronic.py`)
- **n-Si absorber** ($0 \le x \le L_{\mathrm{Si}}$): steady 1D Poisson + Scharfetter–Gummel electron/hole drift–diffusion with Beer–Lambert photogeneration ($q\int G\,dx = J_L = 350$ A m$^{-2}$), midgap SRH recombination ($\tau_n = \tau_p = 10\,\mu\mathrm{s}$), and thermionic-recombination interface BCs ($S_n = S_p = 10^2$ m s$^{-1}$). Both non-buried MOS `n-Si` and buried homojunction `n-p+-Si` ($J = J_L - J_{0,b}[\exp(V_d/(n_{\mathrm{id}} V_T)) - 1]$) modes are implemented. *(Note: in `buried_junction=True`, `mott_schottky_analytical(0.85 - V_d, p)["E_s"]` is used as an unscreened depletion-field proxy for the oxide background field $\psi_{\mathrm{bg}}$; setting $\psi_{\mathrm{bg}}=0$ for a heavily doped $p^+$ emitter screening the field is quantified directly in §5.2.)*
- **Protective oxide** ($L_{\mathrm{Si}} \le x \le L_{\mathrm{Si}} + L$): hole-polaron defect-band hopping in parallel with direct WKB tunneling:
  $$R_{\mathrm{ox}} = \left(\frac{1}{L\int_0^1 \sigma_e(N_d(\xi))^{-1}\,d\xi} + A_{\mathrm{tun}} e^{-\beta_{\mathrm{ox}} L}\right)^{-1} + A_{\mathrm{tun}}^{-1} e^{\beta_{\mathrm{SiO}_x} d_{\mathrm{SiO}_x}}, \qquad \beta_{\mathrm{ox}} = \frac{2\sqrt{2 m_t^* \Phi_t}}{\hbar}.$$
  Two hopping laws are tested: linear $\sigma_e = \sigma_{\min} + (\sigma_{e,0} - \sigma_{\min})(N_d/N_{d,0})$ and Miller–Abrahams percolation $\sigma_{\min} + (\sigma_{e,0} - \sigma_{\min})(N_d/N_{d,0})\exp[-\gamma((N_{d,0}/N_d)^{1/3} - 1)]$ ($\gamma = 6$, $\sigma_{\min}/\sigma_{e,0} = \sigma_{p,\mathrm{ratio}}$).
- **Catalyst/electrolyte electrostatics (Mills–Lin–Boettcher generalization):** From linearized Poisson–Boltzmann + volumetric redox capacitance $C_v$ on a porous catalyst $[0, L_{\mathrm{cat}}]$ with $-\epsilon\psi'' + (\epsilon/\lambda_{\mathrm{ion}}^2 + C_v)\psi = C_v\eta_{\mathrm{cat}}$, $\psi'(0)=0$, $\psi(L_{\mathrm{cat}})=0$, the exact adaptive screening factor is
  $$\chi(L_{\mathrm{cat}}) = 1 - \frac{C_v}{C_v + C_{\mathrm{ion}}}\!\left(1 - \frac{1}{\cosh(\kappa_{\mathrm{eff}} L_{\mathrm{cat}})}\right), \quad C_{\mathrm{ion}} = \frac{\epsilon_{\mathrm{cat}}}{\lambda_{\mathrm{ion}}^2},\quad \kappa_{\mathrm{eff}} = \sqrt{\frac{C_v + C_{\mathrm{ion}}}{\epsilon_{\mathrm{cat}}}},$$
  recovering $\chi \to 0$ (buried Schottky barrier) for dense thick metal ($\lambda_{\mathrm{ion}}\to\infty$) and $\chi \to 1$ (adaptive barrier $\Phi_{B,\mathrm{eff}} = \Phi_{B,0} + \eta_{\mathrm{cat}} - \Delta\psi_{\mathrm{ox}} - \Delta\psi_{\mathrm{SiO}_x} - Q_{\mathrm{tot}}/C_H$) for hydrated ion-permeable catalysts ($\lambda_{\mathrm{ion}}\ll \lambda_{\mathrm{red}}$).
- **Exact quasi-Fermi / circuit voltage balance** ($E_{\mathrm{OER}}^0 = 0$, $V_{\mathrm{app}} = E_{\mathrm{app}} - 1.23$ V vs RHE, positive anodic):
  $$V_d = \eta_{\mathrm{cat}}(J) - V_{\mathrm{app}} + J R_{\mathrm{ox}}, \qquad V_{\mathrm{ph}} = \eta_{\mathrm{cat}}(J) - V_{\mathrm{app}},$$
  with Butler–Volmer OER kinetics $J = J_{0,\mathrm{OER}}[\exp(\alpha_a \eta_{\mathrm{cat}}/V_T) - \exp(-\alpha_c \eta_{\mathrm{cat}}/V_T)]$ ($\alpha_a = 1.48$ for 40 mV dec$^{-1}$ NiFe Tafel slope, $J_{0,\mathrm{OER}} = 5.56\times 10^{-5}$ A m$^{-2}$ giving $\eta = 0.25$ V at 10 mA cm$^{-2}$).

### 2.3 Transient ALE Moving-Boundary Ionic–Electronic PDE (`model1d_transient.py`)
On the Landau coordinate $\xi = (x - L_{\mathrm{Si}})/L(t) \in [0, 1]$ with shrinking boundary
$$\frac{dL}{dt} = -v_{\mathrm{diss}} = -v_{\mathrm{diss},0}\exp(\beta_{\mathrm{Cl}} f_{\mathrm{Cl}})\exp\!\left(\alpha_{\mathrm{diss}}\frac{\max(\Delta\psi_H, 0)}{V_T}\right),$$
we solve the conservative ALE finite-volume system using Scharfetter–Gummel fluxes with Borukhov–Andelman–Orland / Bazant–Kilic–Ajdari steric exclusion:
$$\frac{\partial(L c_s)}{\partial t}\Big|_\xi + \frac{\partial}{\partial \xi}\!\left(J_s - \xi \dot{L} c_s\right) = L R_s, \qquad J_s = -D_s\!\left[\frac{\partial c_s}{\partial x} + \frac{z_s}{V_T} c_s\!\left(1 - \frac{c_+ + c_-}{c_{\max}}\right)\frac{\partial\psi}{\partial x}\right],$$
coupled to charge-conserving defect passivation ($D^+ + \mathrm{OH}^- \to P^0$):
$$\frac{\partial N_d}{\partial t} = -k_{\mathrm{pass}} c_- N_d + k_{\mathrm{act}}(N_{d,0} - N_d),$$
and interfacial Si corrosion at $\xi = 0$: $J_{\mathrm{OH}^-}(0) = -k_{\mathrm{Si}}\, c_-(0)\exp(\alpha_{\mathrm{Si}}\max(\Delta\psi_H,0)/V_T)$, $r_{\mathrm{corr,Si}} = (V_{m,\mathrm{Si}}/4N_A)|J_{\mathrm{OH}^-}(0)|$.
The electrolyte edge $\xi = 1$ enforces Bikerman partitioning $\frac{c_s(1)}{c_{\max}-c_s(1)} = \frac{c_{\mathrm{eq}}}{c_{\max}-c_{\mathrm{eq}}}\exp(-z_s \Delta\psi_H / V_T)$. Two screening limits are solved:
1. **`miec` (Wagner/Maier mixed-conductor limit):** fast electronic hopping carriers enforce local neutrality (both unpassivated defects and the $D^+ + \mathrm{OH}^- \to P^0$ product are electroneutral, so $\rho_{\mathrm{ox}} = 0$); in single-species `miec` ($c_+ \equiv 0$), the Bikerman entropic-diffusion factor cancels identically leaving pure Fickian diffusion $-D_-\partial_x c_-$ plus steric drift, with $\mathrm{OH}^-$ moving in $\psi_{\mathrm{total}} = \psi_{\mathrm{bg}} + J L\int_\xi^1 \sigma_e(\xi')^{-1}\,d\xi'$, integrated via implicit coupled Picard iteration (25 max, tol $10^{-5}$).
2. **`mpnp` (two-species coupled Newton Poisson–Bikerman mPNP):** solves $(c_-, c_+, \tilde\psi)$ simultaneously via 9-color sparse Newton–Raphson with $-\partial_x(\epsilon_{\mathrm{ox}}\partial_x\tilde\psi) = q(c_+ - c_-)$ (electroneutral reaction compensation) and cation diffusivity ratio $\gamma_+ = D_{K^+}/D_{\mathrm{OH}^-}$. *Approximations noted explicitly:* (i) in two-species `mpnp` with $\gamma_+ > 0$ (`mpnp_hyd`), the cross-steric term $c_s\nabla c_{\mathrm{other}} - c_{\mathrm{other}}\nabla c_s$ and the coupled two-species BC denominator $c_{\max} - c_+ - c_-$ are omitted (zero effect at $\gamma_+ = 0$, and in `mpnp_hyd` $\Delta\psi_H = 0$ except for $Q_{\mathrm{sc}}/C_H \approx 2.5$ mV kept when $\chi_{\mathrm{adapt}}=1$); (ii) the reversible term $k_{\mathrm{act}}(N_{d,0}-N_d)$ models external redox-cycling defect reactivation and does **not** return $\mathrm{OH}^-$ to the pore.

### 2.4 2D Axisymmetric Pinhole Model (`model2d_pinhole.py`)
Cylinder of radius $R_{\mathrm{cell}} = (\pi\rho_{\mathrm{pin}})^{-1/2}$ with central pinhole of radius $a$ piercing oxide thickness $L$ beneath electrolyte reservoir $z \in [L, L+H_{\mathrm{el}}]$. Cell-centered finite volumes with harmonic face conductivities solve $\nabla\cdot(\sigma\nabla\phi)=0$ for exact 2D pinhole resistance $R_{\mathrm{pin},2D}(a, L, R_{\mathrm{cell}}, \kappa_{\mathrm{el}})$, coupled in parallel to the intact diode area $(1 - \rho_{\mathrm{pin}}\pi a^2)$ in series with $R_{\mathrm{ox}}$. Local $\mathrm{OH}^-$ depletion at the pinhole base uses the exact same harmonic diffusive resistance $R_{\mathrm{geom}} = L/(\pi a^2) + 1/(4a)$.

### 2.5 Dimensionless Control Groups
Six dimensionless numbers organize the entire coupled response:
$$\Pi_{\mathrm{ohm}} = \frac{J_L L}{\sigma_{e,0} V_T}, \quad \Pi_{\mathrm{tun}} = \beta_{\mathrm{ox}} L, \quad \Pi_{\mathrm{cap}} = \frac{\epsilon_{\mathrm{Si}} L}{\epsilon_{\mathrm{ox}} W_d}, \quad \mathrm{Pe}_{\mathrm{ox}} = \frac{\Delta\psi_{\mathrm{ox}}}{V_T}, \quad \nu = \frac{N_{d,0}}{c_{\max}}, \quad \Pi_{\mathrm{pin}} = \frac{\rho_{\mathrm{pin}} V_{\mathrm{oc}}}{J_L R_{\mathrm{pin}}(a, L)}.$$

### 2.6 Independent Parameter Provenance (`params.py`)
| Parameter | Value | Independent source / status |
|---|---|---|
| $T$, $V_T$ | $298.15$ K, $25.693$ mV | CODATA 2018 |
| $J_L$ | $350$ A m$^{-2}$ ($35$ mA cm$^{-2}$) | 1-sun Si benchmark (Hu 2014; Dong 2023) |
| $\epsilon_{\mathrm{Si}}, E_g, N_C, N_V, N_D, \mu_n, \mu_p, \tau_{n,p}$ | $11.7, 1.12$ eV, $2.86/3.10\times 10^{25}$ m$^{-3}$, $10^{22}$ m$^{-3}$, $0.135/0.048$ m$^2$V$^{-1}$s$^{-1}$, $10\,\mu$s | Standard c-Si (298 K) |
| $\Phi_{B,0}$ | $0.85$ eV (swept $0.75$–$0.95$) | Representative `n-Si/TiO2/NiFe` (Scheuermann 2016 range) |
| $\epsilon_{\mathrm{ox}}, E_{g,\mathrm{ox}}, \Delta E_C, \Delta E_V$ | $30$, $3.25$, $0.05$, $2.08$ eV | ALD `a-TiO2`/Si literature (swept $\epsilon_{\mathrm{ox}}=15$–$60$) |
| $N_{d,0}, \sigma_{e,0}$ | $10^{25}$ m$^{-3}$, $3.0\times 10^{-4}$ S m$^{-1}$ | Nunez et al., *JPCC* 123, 20116 (2019) |
| $\Phi_{t,\mathrm{ox}}, m_t^*$ | $1.50$ eV, $0.40 m_0$ ($\beta = 7.94$ nm$^{-1}$) | Effective WKB hole barrier (swept range) |
| $\rho_{\mathrm{ox}}, V_{m,\mathrm{ox}}, V_{m,\mathrm{Si}}$ | $3900$ kg m$^{-3}$, $2.048\times 10^{-5}$, $1.206\times 10^{-5}$ m$^3$mol$^{-1}$ | Standard density / molar mass |
| $\kappa_{\mathrm{el}}, D_{\mathrm{OH}^-,\mathrm{aq}}, c_b, C_H$ | $21.0$ S m$^{-1}$, $5.3\times 10^{-9}$ m$^2$s$^{-1}$, $1000$ mol m$^{-3}$, $0.20$ F m$^{-2}$ | `1.0 M KOH` at $25^\circ$C |
| $J_{0,\mathrm{OER}}, \alpha_a$ | $5.56\times 10^{-5}$ A m$^{-2}$, $1.48$ | NiFe OER (40 mV dec$^{-1}$, $\eta=0.25$ V at 10 mA cm$^{-2}$) |
| $D_{\mathrm{ion}}, k_{\mathrm{pass}}, c_{\max}, \sigma_p/\sigma_0, v_{\mathrm{diss},0}, f_{\mathrm{Cl}}, \beta_{\mathrm{Cl}}, \alpha_{\mathrm{diss}}$ | Swept explicitly | Not uniquely pinned; see §4–§5 |

---

## 3. Exact Analytical Result: Bikerman–Stefan–Wagner Self-Passivation Theorem

In Stage 2 ($\Delta\psi_{\mathrm{ox}} \simeq \Delta V_{\mathrm{avail}}$, $\mathrm{Pe}_{\mathrm{ox}} \gg 1$, fast passivation $k_{\mathrm{pass}} N_{d,0} \ell_p^2 / D_{\mathrm{ion}} \gg 1$), let $y = L - x \in [0, \ell_p(t)]$, $u = c_- / c_{\max}$, and $K_{\mathrm{dr}} = D_{\mathrm{ion}}\Delta\psi_{\mathrm{ox}}/V_T$. The high-Péclet steric drift PDE is
$$\frac{\partial u}{\partial t} + \frac{K_{\mathrm{dr}}}{\ell_p(t)}\frac{\partial}{\partial y}\!\left[u(1 - u)\right] = 0, \qquad u(0,t) = 1, \quad u(\ell_p^+, t) = 0.$$
Because $f(u) = u(1-u)$ has a sonic maximum $f_{\max} = \frac{1}{4}$ at $u = \frac{1}{2}$ (and $f'(1) = -1 < 0$), a thin diffusion boundary layer ($\delta_{\mathrm{BL}} \sim \ell_p/\mathrm{Pe}_{\mathrm{ox}}$) drops $u$ from $1$ to $\frac{1}{2}$ at $y = 0^+$, feeding a self-similar rarefaction fan in $s = y/\ell_p(t)$ with $\ell_p(t) = \sqrt{2 K t}$ and $\lambda \equiv K/K_{\mathrm{dr}}$:
$$\left[(1 - 2U) - \lambda s\right] U'(s) = 0 \implies U(s) = \frac{1}{2}(1 - \lambda s), \qquad s \in (0, 1].$$
Matching the shock jump $u_f = U(1^-) = \frac{1}{2}(1 - \lambda)$ to the Rankine–Hugoniot balance $(u_f + \nu)\dot\ell_p = (K_{\mathrm{dr}}/\ell_p) u_f(1 - u_f)$ with $\nu \equiv N_{d,0}/c_{\max}$ gives $\lambda^2 - (2 + 4\nu)\lambda + 1 = 0$, whose unique root in $(0,1]$ is:
$$\boxed{\lambda(\nu) = (1 + 2\nu) - 2\sqrt{\nu + \nu^2}, \qquad u_f(\nu) = \sqrt{\nu + \nu^2} - \nu.}$$
**Global mass conservation check:** $\lambda\left(\int_0^1 U(s)\,ds + \nu\right) = \lambda(\frac{1}{2} - \frac{\lambda}{4} + \nu) = \frac{2\lambda - \lambda^2 + 4\nu\lambda}{4} = \frac{1}{4} = f_{\max}$ **identically for all $\nu \ge 0$**.
- As $\nu \to 0$: $\lambda \to 1$, $\ell_p(t) = \sqrt{2 D_{\mathrm{ion}} \mathrm{Pe}_{\mathrm{ox}}\, t}$.
- As $\nu \gg 1$: $\lambda \sim \frac{1}{4\nu} = \frac{c_{\max}}{4 N_{d,0}}$ — **exactly $4\times$ slower in time ($2\times$ in depth)** than naive non-steric Nernst–Planck!
- In Stage 1 ($t < t_c$, photocurrent-limited $J = J_L$): $E_p = J_L/\sigma_p$ is constant, so $\ell_p(t)$ advances **linearly** ($\dot\ell_p = D_{\mathrm{ion}}\lambda(\nu) J_L / (\sigma_p V_T)$), switching at $t_c$ to Stage 2 parabolic growth $\ell_p \propto \sqrt{t}$ and **universal $J(t) \propto t^{-1/2}$ decay**. *(In `analytic_passivation_ode`, the factor $1 + \mathrm{Pe}_{\mathrm{avail}}$ is a smooth interpolation between the $\mathrm{Pe}\gg 1$ drift theorem and the $\mathrm{Pe}\to 0$ diffusion limit.)*

**Direct PDE verification (`transient_mechanisms.json`, Fig. 6):** Across $\nu \in [0.05, 2.0]$ (two decades), the full 1D ALE PDE matches $\lambda(\nu)$ with **zero free parameters** to **1.8%–9.9%** (`0.693 vs 0.642`, `0.567 vs 0.537`, `0.375 vs 0.382`, `0.259 vs 0.268`, `0.159 vs 0.172`, `0.091 vs 0.101`). The Stage 2 log–log slope of $J(t)$ over $2$–$40$ h is **$-0.5023$** (exact: $-0.500$). At $t = 25$ h, $J_{\mathrm{PDE}} = 3.53$ vs $J_{\mathrm{Bikerman}} = 3.85$ (naive linear NP: $2.97$) mA cm$^{-2}$, and $\ell_{p,\mathrm{PDE}} = 55.3$ vs $\ell_{p,\mathrm{Bikerman}} = 50.2$ (naive: $65.4$) nm (remaining ~8% offset arises from finite $\mathrm{Pe}_{\mathrm{ox}} \approx 29$ and Stage-1/Ohmic drop differences).

![Exact Bikerman-Stefan-Wagner theorem and rarefaction-shock profile](figs/fig6_bikerman_stefan_theorem.png)

---

## 4. Verification and Convergence Tables (`data/verification_convergence.json`)

- **Mott–Schottky (dark 1D Si DD vs analytic):** across $V_d \in [-1.5, +0.2]$ V, max relative error in $E_s$ is $2.60\times 10^{-3}$ (at $V_d = +0.2$ V; $5.75\times 10^{-4}$ at $-1.5$ V), converging in 5 damped Gummel iterations with current conservation error $3.71\times 10^{-7}$ to $5.55\times 10^{-6}$.
- **Full 1D DD vs analytical Schottky/MS across $L = 1$–$143$ nm:** relative difference in $J$ is $1.41\times 10^{-3}$ to $2.21\times 10^{-3}$ (`0.14%–0.22%`).
- **Exact Stefan moving boundary** ($D_{\mathrm{ion}}=k_{\mathrm{pass}}=0$, $v_{\mathrm{diss}}=0.2$ nm h$^{-1}$, 200 h): max relative error in $L(t)$ is $2.78\times 10^{-15}$.
- **Mass conservation** (fixed $L = 100$ nm, 60 h): `rel_err_oh = 4.93e-4` (Picard tol $10^{-5}$), `rel_err_nd = 3.40e-16` (machine precision).

### 1D Si DD mesh convergence (+ one refinement beyond relied-upon $N_{\mathrm{Si}}=160$)
| $N_{\mathrm{Si}}$ | $E_s$ (V m$^{-1}$) | $J_{\mathrm{op}}$ at 50 nm (mA cm$^{-2}$) | rel. err $E_s$ vs 640 | rel. err $J_{\mathrm{op}}$ vs 640 |
|---:|---:|---:|---:|---:|
| 80 | $4.3889\times 10^6$ | $34.3392$ | $5.58\times 10^{-4}$ | $1.49\times 10^{-5}$ |
| **160** | $4.3868\times 10^6$ | $34.3396$ | $9.47\times 10^{-5}$ | $1.99\times 10^{-6}$ |
| 320 | $4.3864\times 10^6$ | $34.3397$ | $7.88\times 10^{-6}$ | $5.40\times 10^{-8}$ |
| 640 | $4.3864\times 10^6$ | $34.3397$ | 0 | 0 |

Domain independence $L_{\mathrm{Si}} = 5, 10, 20, 40\,\mu\mathrm{m}$: $E_s = 4.3868, 4.3866, 4.3862, 4.3853\times 10^6$ V m$^{-1}$ ($0.03\%$ shift over $8\times$ domain).

### 1D ALE transient $N_{\mathrm{ox}}$ and $\Delta t_{\max}$ convergence (mid-passivation, $t = 25$ h, $\mathrm{pass} \approx 0.55$)
| $N_{\mathrm{ox}}$ | $J(25\text{ h})$ (mA cm$^{-2}$) | $\mathrm{pass}(25\text{ h})$ | rel. err $J$ vs 481 | $\Delta t_{\max}$ (h, $N_{\mathrm{ox}}=121$) | $J(25\text{ h})$ | rel. err vs 0.5 h |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | $3.5462$ | $0.5656$ | $1.01\times 10^{-2}$ | 10.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| 61 | $3.5757$ | $0.5585$ | $1.91\times 10^{-3}$ | 5.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| **121** | $3.5769$ | $0.5546$ | $1.55\times 10^{-3}$ | **2.5** | $3.5778$ | $1.24\times 10^{-3}$ |
| 241 | $3.5811$ | $0.5535$ | $3.92\times 10^{-4}$ | 1.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| 481 | $3.5825$ | $0.5532$ | 0 | 0.5 | $3.5734$ | 0 |

*Note on `dt_max` table:* With `dt_init <= 20 s` and `growth_factor = 1.04` over `60 h`, the geometric ramp reaches `max(diff(t)) = 2.243 h`, so `dt_max = 10.0, 5.0, 2.5 h` execute the identical 155-step grid (`J(25 h) = 3.577826 mA cm^-2`). One extra refinement at `dt_max = 0.25 h` (313 steps, `regime_map_5regime.json`) yields `J(25 h) = 3.574937 mA cm^-2` (`4.32e-4` relative difference vs `0.5 h`).

### 2D axisymmetric Holm/Newman pinhole convergence ($L=0$, $a=50$ nm, $R_{\mathrm{cell}}=H_{\mathrm{el}}=5\,\mu\mathrm{m}$, exact $R_{\mathrm{Holm}} = 238{,}095\,\Omega$)
| $n_r = n_z$ | $R_{2D}$ ($\Omega$) | $(R_{2D} - R_{\mathrm{Holm}})/R_{\mathrm{Holm}}$ | flux cons. err |
|---:|---:|---:|---:|
| 24 | $248{,}023$ | $+4.17\times 10^{-2}$ | $9.47\times 10^{-14}$ |
| 48 | $240{,}774$ | $+1.13\times 10^{-2}$ | $1.70\times 10^{-12}$ |
| **72** | $239{,}262$ | $+4.90\times 10^{-3}$ | $2.74\times 10^{-12}$ |
| 96 | $238{,}718$ | $+2.62\times 10^{-3}$ | $6.81\times 10^{-12}$ |

Reservoir size $R_{\mathrm{cell}}/a = H_{\mathrm{el}}/a = 25, 50, 100, 200$ (fixed $n=60$): error vs $R_{\mathrm{Holm}}$ is $-0.04\%, +0.37\%, +0.72\%, +1.16\%$ (slight rise at $200$ reflects fixed grid count coarsening near $r=a$).

---

## 5. Key Results and Testable Predictions

### 5.1 Electronic Limits: Adaptive vs Buried Junctions & Thickness Scaling (Fig. 1)
- **Mills–Lin–Boettcher limit recovered** ($L=10$ nm, $J_{0,\mathrm{OER}}=10^{-7}$ A m$^{-2}$): at $10$ mA cm$^{-2}$, shifting $\chi = 0 \to 0.5 \to 1.0$ shifts the operating potential from $1.123 \to 0.943 \to 0.764$ V vs RHE ($-359$ mV shift!) as $\Phi_{B,\mathrm{eff}}$ at $1.2$ V adapts from $0.839 \to 1.026 \to 1.213$ eV.
- **Thickness independence threshold (Hu 2014 vs Nunez 2019 vs Scheuermann 2016):** For stoichiometric insulating `a-TiO2` ($\sigma_{e,0} = 10^{-8}$ S m$^{-1}$), WKB tunneling collapses $J_{\mathrm{ph}}(1.23\text{ V})$ from $14.18$ mA cm$^{-2}$ at $1$ nm to $0.14$ mA cm$^{-2}$ at $3$ nm. For Nunez 2019's $\sigma_{e,0} = 3.0\times 10^{-4}$ S m$^{-1}$ ($3\times 10^{-6}$ S cm$^{-1}$), $J_{\mathrm{ph}}$ holds at $34.98$ ($100$ nm) and $34.86$ mA cm$^{-2}$ ($143$ nm) in buried `n-p+-Si`, sitting just below the conservative 100-mV-loss threshold $\sigma_{\mathrm{crit}} = J_L L / 0.10 = 5.01\times 10^{-4}$ S m$^{-1}$ ($5.01\times 10^{-6}$ S cm$^{-1}$) at $143$ nm.
- **Unscreened dielectric voltage division ($\Pi_{\mathrm{cap}}$):** For non-buried MOS `n-Si`, $V_{\mathrm{oc}}$ drops from $0.486$ V ($1$ nm) to $0.408$ V ($100$ nm) and $\sim 0.33$ V ($200$ nm), whereas buried `n-p+-Si` remains pinned at $0.582$ V.

![Electronic limits](figs/fig1_electronic_limits.png)

### 5.2 Coupled Transient Degradation, Non-Monotonic Recovery & Space-Charge Self-Limitation (Fig. 2)
- **Non-monotonic current signature ($t_{\mathrm{pass}} < t_{\mathrm{diss}}$):** For $L_0 = 100$ nm, $D_{\mathrm{ion}} = 10^{-21}$ m$^2$ s$^{-1}$, $v_{\mathrm{diss},0} = 0.05$ nm h$^{-1}$, $\sigma_p/\sigma_0 = 10^{-2}$, `MIEC` $J_{\mathrm{ph}}(t)$ decays via Stage 2 ($t^{-1/2}$) to a **minimum of $2.06$ mA cm$^{-2}$ at $80.8$ h**, then **rises $2.34\times$ to $4.81$ mA cm$^{-2}$ by $1200$ h** ($L = 40$ nm) as chemical dissolution thins the passivated skin right before failure! This gives an experimentally falsifiable transient fingerprint distinguishing passivation-then-dissolution from monotonic ohmic aging.
- **Anodic cation exclusion / redox-cycling mechanism (MIEC vs coupled Newton mPNP):** Under continuous anodic bias (`dpsi_H > 0`), `mpnp` ($\gamma_+ = 0$, anion-only) builds a repulsive negative space-charge layer that drops $\Delta\psi_{\mathrm{ox}}$ to $0.135$ V at $500$ h, slowing passivation ($0.755$ vs $1.000$ in `MIEC`), keeping $J = 3.56$ vs $2.61$ mA cm$^{-2}$, and **preventing breakthrough** ($t_{\mathrm{bt}} = \text{none}$ vs $231.2$ h in `MIEC`). When $\chi=1$ ($\Delta\psi_H = Q_{\mathrm{sc}}/C_H \approx 2.5$ mV, hydrated interface) with $\gamma_+=0.37$ (`K+`), co-cations partially screen space charge ($\Delta\psi_{\mathrm{ox}} = 0.223$ V, passivation $0.869$, $J = 3.02$ mA cm$^{-2}$). *Buried-junction $E_s$ sensitivity check (`regime_map_5regime.json`):* zeroing the unscreened `n-Si` background field ($\psi_{\mathrm{bg}}=0$, modeling a heavily doped $p^+$ emitter) leaves `mpnp_g0` unchanged (`0.7546`, `3.561 mA cm^-2`, `0.1350 V`) and `MIEC` `J_min` nearly unchanged (`2.058 -> 2.065 mA cm^-2`, `J_end = 4.810 mA cm^-2`), **but delays `MIEC` $t_{\mathrm{bt}}$ from $231.2$ h to $431.2$ h ($+86.5\%$)**. Thus dark/cathodic redox excursions are predicted to admit $\mathrm{K}^+$ and accelerate subsequent anodic degradation.
- **Residual Cl sensitivity (Dong et al. 2023 parameterization, illustrative $\beta_{\mathrm{Cl}} = 80$):** Raising $f_{\mathrm{Cl}}$ from $0$ to $1.5$ to $3.0$ at% shrinks $t_{\mathrm{diss}}$ from $995.0 \to 299.7 \to 90.3$ h and $Q_{\mathrm{fuel}}$ from $98{,}150 \to 37{,}760 \to 11{,}373$ C cm$^{-2}$ ($8.6\times$ reduction).
- **Reversible defect reactivation (`k_act > 0`, redox cycling):** For $k_{\mathrm{act}} = 10^{-4}$ s$^{-1}$, the oxide locks into a partially passivated dynamic steady state (`pass = 0.315`, $J = 6.62$ mA cm$^{-2}$) rather than full deactivation ($1.98$ mA cm$^{-2}$ at $k_{\mathrm{act}}=0$).
- **Linear vs Miller–Abrahams hopping:** Both reach identical fully passivated limits at $100$ h ($1.977$ mA cm$^{-2}$), with MA dropping slightly earlier during Stage 1/2 transition (Fig. 2a).
- **Voltage acceleration:** Raising $V_{\mathrm{app}}$ from $0.0 \to 1.0$ V ($1.23 \to 2.23$ V vs RHE) boosts Stage 2 driving voltage $\Delta V_{\mathrm{avail}}$ (so $J(50\text{ h})$ rises $1.72 \to 4.04$ mA cm$^{-2}$) **while accelerating bulk passivation** (`pass(50 h)` rises $0.635 \to 1.000$).

![Transient mechanisms](figs/fig2_transient_mechanisms.png)

### 5.3 Five-Regime Operating Map, Sacrificial Self-Renewal & Delivered Fuel Charge $Q_{\mathrm{fuel}}$ (Fig. 3)
When dissolution strips the passivated skin at rate $v_{\mathrm{diss}}$, the skin thickness obeys $d\ell_p/dt = K/\ell_p - v_{\mathrm{diss}}$ ($K = D_{\mathrm{ion}}\lambda(\nu)(1+\mathrm{Pe}_{\mathrm{av}})$), giving steady-state skin $\ell_{p,\mathrm{ss}} = K/v_{\mathrm{diss}}$ and exact time to reach $\ell_{p,50}$ (for $\ell_{p,\mathrm{ss}} > \ell_{p,50}$):
$$t_{p50}(K, v_{\mathrm{diss}}) = \frac{\ell_{p,50}}{v_{\mathrm{diss}}}\!\left[-1 - \frac{\ln(1 - x)}{x}\right], \qquad x \equiv \frac{v_{\mathrm{diss}}\ell_{p,50}}{K} \in (0, 1).$$
Whenever $\ell_{p,\mathrm{ss}} \le \ell_{p,50}$, dissolution prevents 50% deactivation indefinitely (**sacrificial self-renewal**), lifting the critical $D_{\mathrm{pass}}$ at $t_* = 1000$ h from $8.81\times 10^{-25}$ m$^2$ s$^{-1}$ ($v_{\mathrm{diss}}=0$ limit, black dotted curve) to **$9.52\times 10^{-24}$ m$^2$ s$^{-1}$ at $L_0 = 150$ nm** ($1.06\times 10^{-23}$ m$^2$ s$^{-1}$ at $L_0 = 50$ nm; **$10.8\times$ higher $D_{\mathrm{ion}}$ tolerance**!).

At $t_* = 1000$ h, $v_{\mathrm{diss},0} = 0.05$ nm h$^{-1}$, $\sigma_{e,0} = 3\times 10^{-4}$ S m$^{-1}$, $\rho_0 = 10^5$ cm$^{-2}$, $a = 50$ nm, all 5 regimes separate cleanly (`regime_map_5regime.json`; key `{0: stable_window, 1: ohmic_limited, 2: self_passivation, 3: dissolution, 4: pinhole_shunt}`, `counts = {0: 3957, 1: 3200, 2: 8530, 3: 793, 4: 12320}`):
1. **Pinhole shunt (`4`)** ($L_0 < 29.0$ nm at $\rho_0 = 10^5$ cm$^{-2}$),
2. **Uniform dissolution (`3`)** ($29.0 < L_0 < 50.0$ nm, low/moderate $D_{\mathrm{ion}}$),
3. **1000-h stable window (`0`, including sacrificial self-renewal)** ($50.0 < L_0 < 1067.5$ nm, below the coupled $K/\ell_p - v_{\mathrm{diss}}$ curve),
4. **Self-passivation (`2`)** (above the coupled $K/\ell_p - v_{\mathrm{diss}}$ curve),
5. **Ohmic limited (`1`)** ($L_0 \ge 1067.5$ nm).

All 5 direct 1D ALE PDE spot-checks (`white circles` in Fig. 3a, run at $N_{\mathrm{ox}} = 241$, $\Delta t_{\max} = 5$ h) land strictly inside their predicted regimes:
- `stable_window` `(100 nm, 1e-25)`: $J = 35.00 \to 35.00$ mA cm$^{-2}$, $L_{\mathrm{end}} = 50.0$ nm, $t_{p50} = t_{\mathrm{diss}} = \text{none}$;
- `sacrificial_renewal` `(150 nm, 3e-24)`: $J = 35.00 \to 27.93$ mA cm$^{-2}$, $L_{\mathrm{end}} = 100.0$ nm, $t_{p50} = \text{none}$ (would have passivated in $307.3$ h at $v_{\mathrm{diss}}=0$!);
- `dissolution_dom` `(40 nm, 1e-25)`: $L_{\mathrm{end}} = 0.5$ nm, $t_{\mathrm{diss}} = 790.0$ h, $t_{p50} = \text{none}$;
- `passivation_dom` `(150 nm, 1e-23)`: $J_{\mathrm{end}} = 11.86$ mA cm$^{-2}$, $t_{p50} = 153.0$ h (note: because $\ell_{p,50} = 9.27$ nm is very close to $\ell_{p,\mathrm{ss}} = 9.75$ nm, $t_{p50}$ is sensitive to thin-skin resolution; finer `N_ox=481, dt=2.5 h` shifts $t_{p50} \to 176.1$ h, $J_{\mathrm{end}} \to 12.09$ mA cm$^{-2}$, as verified independently by `@ver-2`);
- `ohmic_limited` `(1500 nm, 1e-25)`: $J_0 = 12.35 \to J_{\mathrm{end}} = 10.66$ mA cm$^{-2}$ ($<0.5 J_L$ from $t=0$).

On the 240-point full-PDE `Q_fuel` map without pinholes (Fig. 3b), delivered charge peaks at $L_0 \approx 40$–$60$ nm for $D_{\mathrm{ion}} \le 10^{-22}$ m$^2$ s$^{-1}$ ($\sim 6.0\times 10^4$ C cm$^{-2}$). In the defect-coupled sweep (Fig. 3c, fixed $\sigma_p/\sigma_0=10^{-2}$), $Q_{\mathrm{fuel}}$ increases monotonically up to the 2000-h ceiling $2.52\times 10^5$ C cm$^{-2}$ because $\sigma_p$ scales with $N_d$, while coupling $D_{\mathrm{ion}} \propto N_d^\alpha$ ($\alpha = 1, 2$) lowers $Q_{\mathrm{fuel}}$ at intermediate $N_d/N_{d,0} \in [2, 10]$.

![5-regime map and Pareto](figs/fig3_regime_map_pareto.png)

### 5.4 2D Axisymmetric Pinhole Shunting, Crowding & Local pH (Fig. 4)
- **Exact finite-aspect crowding factor** $R_{2D}/(R_{\mathrm{pore}} + R_{\mathrm{Holm}})$ for $L/a = 0, 0.25, 0.5, 1, 2, 4, 8$: `1.0079, 1.0367, 1.0318, 1.0238, 1.0162, 1.0103, 1.0062` (flux conservation $8.8\times 10^{-14}$ to $2.3\times 10^{-12}$).
- **Critical pinhole shunt collapse** (ohmic metal-shorted limit, $L = 100$ nm): the analytic 50% $V_{\mathrm{oc}}$ threshold $\rho_{\mathrm{crit}} = J_L R_{\mathrm{pin}} / (0.5 V_{\mathrm{oc},0})$ drops from $7.57\times 10^6$ cm$^{-2}$ ($a=5$ nm) to $3.59\times 10^3$ cm$^{-2}$ ($a=500$ nm), slicing cleanly through the $V_{\mathrm{oc}} = 0.29$ V contour of the full parallel map (Fig. 4b). In `low_barrier_diode` mode ($\Phi_{B,\mathrm{pin}}=0.35$ eV), collapse is substantially gentler (e.g., $V_{\mathrm{oc}} = 0.315$ V vs $0.070$ V at $a=121$ nm, $\rho=10^5$ cm$^{-2}$).
- **Non-monotonic thickness optimum (Buabthong 2020 decay $\rho = 10^5 e^{-L/25\text{ nm}}$ cm$^{-2}$):** $J_{\mathrm{ph}}(1.23\text{ V})$ rises from $0.004$ mA cm$^{-2}$ ($5$ nm) to a peak of **$34.80$ mA cm$^{-2}$ at $L_{\mathrm{opt}} = 140.0$ nm** before declining to $34.70$ mA cm$^{-2}$ at $160$ nm (Fig. 4c).
- **Local $\mathrm{OH}^-$ depletion in `1.0 M KOH`:** Even at a violent $100$ mA cm$^{-2}$ local Si corrosion current inside a $L = 100$ nm pinhole, $\Delta c/c_b$ is only $5.3\times 10^{-5}$ ($a=10$ nm) to $2.4\times 10^{-4}$ ($a=500$ nm) — **alkaline pinhole pitting is reaction-limited, NOT diffusion-limited** (diffusion limit $J_{\mathrm{corr,lim}} = 4.15\times 10^2$ to $1.90\times 10^3$ A cm$^{-2}$). By contrast, in unbuffered neutral pH 7 ($c_{\mathrm{OH}^-} = 10^{-7}$ M), depletion is immediate ($10^7\times$ lower $c_b$).

![2D pinhole results](figs/fig4_pinhole_2d.png)

### 5.5 Multilayer `(O/M)_n` vs Single-Layer Criterion (Zhou et al. 2026 Si-based photocathode; Fig. 5)
- **Tunneling resistance gain** (modeling sequential **incoherent** barriers separated by metallic interlayers) occurs *only* when sublayer thickness $L_{\mathrm{sub}} = L_{\mathrm{tot}}/n \lesssim 1.5$ nm AND the oxide is tunneling-dominated ($\sigma_{e,0} = 10^{-8}$ S m$^{-1}$): at $L_{\mathrm{tot}} = 4$ nm, $R_{\mathrm{single}}/R_{\mathrm{multi}} = 43.9$ ($n=4$, break-even $R_c = 1303\,\Omega$ cm$^2$) and $1135$ ($n=8$, $R_c = 571\,\Omega$ cm$^2$). At $L_{\mathrm{tot}} \ge 20$ nm (or for Nunez-like leaky oxides $\sigma_{e,0} = 3\times 10^{-4}$ S m$^{-1}$), the tunneling gain collapses to **$1.000$**.
- **Geometric pinhole misalignment gain:** independent overlap across $n$ layers suppresses aligned through-pinholes by $f_0^{n-1}$ ($7.85\times 10^{-7}$ for $n=2$, $4.84\times 10^{-19}$ for $n=4$ at $f_0 = 7.85\times 10^{-7}$).
- **Critical caveat on dissolution lifetime extrapolation:** sequential lifetime gain requires the metal interlayers to dissolve *slower* than the oxide ($v_{\mathrm{diss,M}} < v_{\mathrm{diss,ox}}$); otherwise, once exposed, a dissolving metal interlayer adds zero lifetime and can undercut the underlying oxide.

![Multilayer comparison](figs/fig5_multilayer_zhou2026.png)

### 5.6 Independent Literature Benchmarks & Sensitivity (`literature_benchmarks.json`)
- **Ros et al. (2019) (`~100 nm`, `480 h` decay):** inverting the exact Bikerman–Stefan–Wagner law for $t_{p50} \in [50, 480]$ h and $c_{\max}/N_{d,0} \in [1, 100]$ yields an effective diffusivity window $D_{\mathrm{ion}}^{\mathrm{eff}} \in [1.34\times 10^{-24},\; 6.13\times 10^{-23}]$ m$^2$ s$^{-1}$ ($1.34\times 10^{-20}$ to $6.13\times 10^{-19}$ cm$^2$ s$^{-1}$).
- **Palmolahti et al. (2024) microstructure archetypes** ($L_0 = 100$ nm, 500 h): $\mathrm{Ti}^{3+}$-rich rutile ($\sigma=3\times 10^{-3}, D=10^{-24}, v=0.005$ nm h$^{-1}$) stays completely stable ($t_{\mathrm{bt}} = t_{p50} = \text{none}$); amorphous `a-TiO2` ($D=10^{-21}$) self-passivates ($t_{p50}=1.30$ h) with gradual breakthrough ($t_{\mathrm{bt}}=224.4$ h); grain-boundary-leaky anatase ($D=10^{-17}$) suffers near-instant breakthrough ($t_{\mathrm{bt}}=0.0087$ h $= 31$ s).
- **MOS sensitivity** ($L_0 = 50$ nm, $D_{\mathrm{ion}} = 10^{-21}$, $200$ h): baseline $Q_{\mathrm{fuel}} = 2774$ C cm$^{-2}$, $t_{\mathrm{bt}} = 38.3$ h. Varying $\epsilon_{\mathrm{ox}} \in [15, 60]$ shifts $Q_{\mathrm{fuel}}$ only $\pm 6\%$ ($2597$–$2862$). Raising $\Phi_{B,0}$ ($0.75 \to 0.95$ eV) or $\chi$ ($0 \to 1$) **increases $Q_{\mathrm{fuel}}$** ($2297 \to 3250$ and $2774 \to 4037$) **but shortens $t_{\mathrm{bt}}$** ($54.5 \to 29.1$ h and $38.3 \to 23.9$ h) due to stronger anodic drift field! Varying $\sigma_p/\sigma_0$ ($10^{-3} \to 10^{-1}$) swings $Q_{\mathrm{fuel}}$ by $70\times$ ($308 \to 21{,}554$ C cm$^{-2}$). Setting $\alpha_{\mathrm{diss}} = 0.5$ cuts $t_{\mathrm{bt}}$ to $4.95$ h ($Q_{\mathrm{fuel}} = 511$ C cm$^{-2}$).

---

## 6. Falsifiable Experimental Tests (Addressing the Entry Point)
1. **Stage-2 slope & non-monotonic recovery:** Run constant-potential chronoamperometry on `n-p+-Si/a-TiO2(50-100 nm)/NiFe` in `1.0 M KOH` while tracking $L(t)$ by in-situ ellipsometry/ICP-MS. Predict: $J(t) \propto t^{-1/2}$ during passivation, followed by a hyperbolic rise $J \propto (L_0 - v_{\mathrm{diss}} t)^{-1}$ prior to substrate failure whenever $t_{\mathrm{pass}} < t_{\mathrm{diss}}$.
2. **Steric bottleneck scaling:** Vary $\mathrm{Ti}^{3+}$ defect density $N_{d,0}$ (ALD temperature/$\mathrm{O}_2$ plasma) at fixed thickness; Stage 2 front speed should follow $\lambda(\nu) = (1+2\nu) - 2\sqrt{\nu+\nu^2}$, slowing $4\times$ in time per decade of $\nu$ once $\nu \gg 1$.
3. **Anodic vs redox-cycled permeability:** Compare continuous anodic hold vs dark/cathodic pulsing on identical `a-TiO2` films; `mpnp` predicts cyclic excursions admit $\mathrm{K}^+$ and accelerate subsequent anodic passivation/breakthrough relative to steady anodic hold.
4. **Voltage–lifetime inversion:** On high-$\Phi_{B,0}$ or adaptive-catalyst MOS `n-Si`, test whether higher $V_{\mathrm{ph}}$ accelerates $\mathrm{OH}^-$ breakthrough ($t_{\mathrm{bt}}$ falls as $\Phi_{B,0}$ or $\chi$ rises) while raising initial $J_{\mathrm{ph}}$.

---

## 7. Honest Scope, Limitations & Weakest Step
- **Weakest step:** The quantitative lifetimes and regime boundaries depend linearly/exponentially on solid-state oxide transport and corrosion parameters ($D_{\mathrm{ion}}$, $c_{\max}$, $k_{\mathrm{pass}}$, $\sigma_p/\sigma_{e,0}$, $\beta_{\mathrm{Cl}}$, $\alpha_{\mathrm{diss}}$) that are **not** independently measured in a single controlled ALD `a-TiO2` series; our Ros 2019 $D_{\mathrm{ion}}^{\mathrm{eff}}$ spans 1.7 decades, and `beta_Cl=80` is an illustrative sensitivity value.
- **Not modeled:** Mechanical swelling/fracture mechanics (the $3\times$ amorphous swelling in Palmolahti 2024), dynamic 2D lateral pit undercutting coupled to transient 1D oxide thinning, gas-bubble ohmic/mass-transfer occlusion, multi-electron $\mathrm{CO}_2$RR / $\mathrm{NO}_3^-$RR selectivity, and wet-lab validation.
- **What remains open:** Independent measurement of $D_{\mathrm{OH}^-}$, $D_{K^+}$, $c_{\max}$, and $k_{\mathrm{pass}}$ in operando ALD `a-TiO2`, plus chemo-mechanical coupling for swelling/delamination and full transient 2D moving-boundary pit-growth PDEs.

---

## 8. Reproduction Command and Key Files
Files inside `submission/PC-012739/`:
- `params.py`, `model1d_electronic.py`, `model1d_transient.py`, `model2d_pinhole.py`
- `run_all.py` (full suite; ~22 min on 1 CPU core due to 480 transient runs in `[4/7]` + 9 MOS runs in `[7/7]`)
- `generate_fig3_extended.py` (~34 s; reads `data/regime_map.json` & `data/multilayer_zhou2026.json`, computes the coupled `K/l_p - v_diss` 5-regime boundary, runs 5 `N_ox=241` PDE spot-checks + `dt_max=0.25 h` + buried `E_s=0` sensitivity + QSS `tau_e_RC` update, outputs clean `figs/fig3_regime_map_pareto.png` and `figs/fig5_multilayer_zhou2026.png`)
- `data/{verification_convergence,electronic_study,transient_mechanisms,regime_map,regime_map_5regime,pinhole_2d,multilayer_zhou2026,literature_benchmarks}.json` *(note: stored `data/regime_map.json`'s `D_pass_bound_m2s` field predates the `run_all.py` coupled-boundary patch; `run_all.py`, `generate_fig3_extended.py`, `data/regime_map_5regime.json`, and `figs/fig3_regime_map_pareto.png` all use the exact coupled `K/l_p - v_diss` boundary)*
- `figs/fig1..fig6_*.png`

Exact reproduction command (1 CPU process, `<3 GB` RAM, no `/tmp` writes):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=.tmp \
python3 -u submission/PC-012739/run_all.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=.tmp \
python3 -u submission/PC-012739/generate_fig3_extended.py
```
