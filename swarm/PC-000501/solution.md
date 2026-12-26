# Unified Kinetic–Thermomechanical–Hydrodynamic (UKTH) Theory of Low Sliding Friction on Ice

## 1. Executive Summary & Main Claim

We formulate, solve, and verify a **Unified Kinetic–Thermomechanical–Hydrodynamic (UKTH)** continuum–molecular model for the sliding friction of rigid solids on hexagonal ice ($\text{I}_h$) across temperature $T_0 \in [100, 273.15]\text{ K}$, sliding speed $v \in [10^{-6}, 10^2]\text{ m s}^{-1}$, contact pressure $p \le 210\text{ MPa}$ (below the ice $\text{I}_h$–III triple point), slider wettability $\theta \in [0^\circ, 120^\circ]$, slider thermal conductivity $\kappa_s \in [0.04, 10^2]\text{ W m}^{-1}\text{K}^{-1}$, and both canonical contact geometries (**Geometry A**: slider moving over flat ice; **Geometry B**: flat slider moving over stationary ice pebbles).

The UKTH framework reconciles five mechanistic regimes studied separately in the recent experimental and atomistic literature—spontaneous and Clausius–Clapeyron pressure-enhanced interfacial premelting [Baran et al., PNAS 2022 (`arXiv:2206.01313`); Baran, Llombart, MacDowell, JPCC 2025 (`arXiv:2410.21893`)], cold displacement-driven shear amorphization [Atila, Sukhomlinov, Müser, PRL 2025 (`arXiv:2402.10843`)], confinement-enhanced Eyring shear thinning and Navier wall slip [Baran & MacDowell, JCP 2024 (`arXiv:2402.04700`); Canale et al., PRX 2019 (`arXiv:1907.01316`)], sub-melting frictional heating without phase change [Bore, Persson, Sveinsson, PRL 2026 (`arXiv:2603.11539`)], and cold Arrhenius/piezo-viscous shear plus plastic ploughing [Liefferink, Hsia, Weber, Bonn, PRX 2021 (`10.1103/PhysRevX.11.011025`)]—together with multi-material slider thermal-conductivity experiments [Kietzig, Hatzikiriakos, Englezos, J. Glaciol. 2010 (`10.3189/002214310792447752`)].

Our four concrete, verified results are:

1. **Continuous closed 6-equation UKTH system & limiting-case reductions (Theorem 1):** Solving the identical unified mass-balance Eq. (6) across both sub-melting ($T < T_m(p) - \Delta T_{\text{reg}}, \dot{h}_{\text{melt}} = 0$) and Stefan melting ($T = T_m(p) - \Delta T_{\text{reg}}, \dot{h}_{\text{melt}} > 0$) regimes with a $C^\infty$ boundary-shear soft-minimum and strict monolayer clamp $h_{\text{eq}} \ge a_w = 0.31\text{ nm}$ eliminates branch discontinuities (verified across all transitions: $h(v)$ strictly monotone, $\le 0.41\%$ max step in $\mu$ across glass-pebble Stefan onset, $\le 0.26\%$ per $0.05\text{ K}$ across $-25^\circ\text{C}$) and recovers each published physical limit cleanly.
2. **Resolution of Bore–Persson–Sveinsson's (2026) high-speed $\mu \to 0$ artifact & lumped-patch Stefan asymptotics (Theorem 2):** Bore et al.'s zero-latent-heat Eq. (4) decays unphysically as $\mu \propto v^{-1/2} \to 0$ as $v \to \infty$. Clamping contact temperature at $T_m(p)$ once frictional power exceeds conductive heat loss and balancing Stefan melting against advective sweep-out and slip-enhanced Reynolds squeeze-out produces a finite friction-minimum speed $v_{\min}$ ($15.80\text{ m/s}$, $\mu_{\min} = 0.00526$ at $-10^\circ\text{C}$; $6.14\text{ m/s}$, $\mu_{\min} = 0.00297$ at $-4^\circ\text{C}$ for glass pebbles) followed by a hydrodynamic upturn $\sigma_f \propto v^{+1/2}$ ($d\ln\mu/d\ln v = 0.4839 \to 1/2$). Within the lumped uniform-$h$ patch equations (6)–(12), closed-form advection-dominated ($\sigma_f^{\text{adv}} = \sqrt{\rho_w L_f \eta_m v / (4 R_p)}$, verified to $1.97\%$) and squeeze-out-dominated ($\sigma_f^{\text{sq}} = (\frac{2}{3}\rho_w L_f p \eta_m^2)^{1/4} R_p^{-1/2} v^{1/2}$, verified to $4.20\%$) asymptotics hold exactly (up to the known $\sqrt{2}$ spatial-averaging factor relative to a 1D spatially growing boundary-layer PDE $h(x) \propto \sqrt{x}$).
3. **Exact implicit-function contact-geometry duality in slider thermal conductivity $\kappa_s$ (Theorem 3):** In the sub-melting thermal regime, differentiating $T = T_0 + \sigma_f(T)v/\alpha_{\text{tot}}(\kappa_s)$ gives the exact identity $\partial\ln\mu/\partial\ln\kappa_s = \frac{\chi_T}{1+\chi_T}\frac{\partial\ln\alpha_{\text{tot}}}{\partial\ln\kappa_s}$ (verified against finite differences to 5 decimal places across $v \in [10^{-3}, 10]\text{ m/s}$), where $\frac{\partial\ln\alpha_{\text{tot}}}{\partial\ln\kappa_s}$ equals $s(v)$ in **Geometry A** (decaying as $O(\text{Pe}_{\text{ice}}^{-1/2}) \to 0$ at high $v$) versus $\frac{1 + \frac{1}{2}\text{Pe}_s}{1 + \text{Pe}_s} s(v)$ at fixed $\rho_s C_{p,s}$ in **Geometry B** (approaching $+1/2$ via thermal effusivity $e_s = \sqrt{\kappa_s \rho_s C_{p,s}}$ prior to Stefan onset, and decaying toward $0$ once Stefan melting dominates in both geometries).
4. **Six dimensionless regime control numbers & transparent multi-benchmark validation (Theorem 4):** $(\Pi_{\text{CC}}, \mathcal{A}, \Theta_{\text{th}}, \mathcal{S}, \Sigma_{\text{slip}}, \Pi_{\text{pl}})$ partition $(T_0, v, p, \kappa_s, \theta)$ into six regimes, tested transparently across all five benchmark datasets (explicitly separating constitutive vs. end-to-end predictions and disclosing every phenomenological parameter and discrepancy).

**Reproduction command (~2.7 min on $\le 3$ CPU cores):**
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 python3 submission/PC-000501/ukth_ice_friction.py
```
Outputs are written to `submission/PC-000501/results_summary.json`.

---

## 2. Governing Equations & Complete Parameter Provenance

### 2.1 Fixed Physical Constants & Disclosed Phenomenological Parameters
Every parameter entering `ukth_ice_friction.py` is classified explicitly below:

| Symbol | Value | Provenance / Role |
|---|---|---|
| $T_{m0}, L_f, \rho_i, \rho_w$ | $273.15\text{ K}$ ($270.0\text{ K}$ TIP4P/Ice), $3.335\times 10^5\text{ J/kg}$, $917, 1000\text{ kg/m}^3$ | Standard ice $\text{I}_h$/water constants (Bore 2026 Table 1; Baran 2022) |
| $\kappa_{\text{ice}}, C_{p,\text{ice}}, P_{\text{CC}}, a_w$ | $2.2\text{ W/(m K)}$, $2100\text{ J/(kg K)}$, $13.5\text{ MPa/K}$, $0.31\text{ nm}$ | Bore 2026 Table 1; Liefferink 2021 Eq. (A3) |
| $\eta_0(T)$ (real / TIP4P) | Dehaoui et al. (PNAS 2015, Ref. [56] of Bore 2026) / VFT to Baran 2022 Table II | Bulk supercooled water viscosity (Arrhenius continuation $B=4500\text{ K}$ below $238\text{ K}$) |
| $C(\theta), \kappa(\theta), A(\theta)$ | Table 2 of Baran & MacDowell 2025 (`arXiv:2410.21893`, p. 33) | Interfacial premelting disjoining pressure ($A=-0.5\text{ zJ}$ complete wetting for $\theta \le 45^\circ$) |
| $f_{\text{conf}}, \tau_0/T$ | $2.10$, $9.13\times 10^4\text{ Pa/K}$ | Baran & MacDowell 2024 (`arXiv:2402.04700`, p. 3) |
| $\lambda_w(\theta)$ | $1.58, 12.20, 65.52\text{ MPa}\cdot\text{s/m}$ ($\theta=120^\circ, 107^\circ, 91^\circ$); stick $\theta \le 55^\circ$ | Anchored solely to Baran 2022 Table I at $T=262\text{ K}, p=1\text{ atm}, U=5\text{ m/s}$ |
| $P_h(T, v_{\text{ind}}), E_{\text{ice}}, \Delta E, \sigma_0, b_p$ | Liefferink 2021 Eqs. (1), (5), (A2), Sec. II ($E_{\text{ice}}=0.75\text{ GPa}$, $E^*=0.831\text{ GPa}$, $\Delta E=11.5\text{ kJ/mol}$, $\sigma_0=2.1\text{ kPa}$, $b_p=3.4$) | Imported directly from Liefferink et al. (PRX 2021) |
| $\sigma_c, \beta$ | $59.0\text{ MPa}, 0.61$ | Bore, Persson, Sveinsson 2026 (`arXiv:2603.11539`, Eq. 2, Miyashita low-$v$ anchor) |
| $\alpha_{\text{am}}, c_{\text{WF}}$ | $0.35\text{ \AA}$ (default; $0.87\text{ \AA}$ at $100\text{ K}$, $0.40/0.08\text{ \AA}$ in B2), $2.0$ | Atila et al. 2025 Fig. S7; $O(1)$ Stokes–Einstein Wilson–Frenkel prefactor |
| $h_{\text{conf}}, h_{\text{mono}}, h_0, m$ | $3.0\text{ nm}, 0.5\text{ nm}, 1.0\text{ nm}, 6$ | **Phenomenological crossover scales** (confinement decay, sub-2-monolayer piezo cutoff, Bore Fig. S7e–f zero-$v$ film offset, $C^\infty$ soft-min exponent) |
| $\tau_{\text{eyr}}/T$ | $5.75\times 10^3\text{ Pa/K}$ ($v_{\text{surf}} = 2.4\times 10^{-27}\text{ m}^3$) | **Phenomenological cold surface-hopping Eyring scale** (chosen for Liefferink Fig. 5b slope order of magnitude) |
| $h_r, \sigma_{m0}, h_{\text{asp}}, \Delta T_{\text{reg}}$ | $h_r = 3.5\text{ nm}$ (smooth glass) / $R_a = 600\text{ nm}$ (Kietzig rings); $\sigma_{m0}=1.0\text{ MPa}, h_{\text{asp}}=100\text{ nm}, \Delta T_{\text{reg}}=10^{-4}\text{ K}$ | **Phenomenological roughness/bridge scales** (glass $h_r=3.5\text{ nm}$ controls low-$v$ Bore floor; $\sigma_{m0}$ represents near-$T_m$ polycrystalline ice asperity shear yield on rough contacts) |
| Kietzig effective geometry | $R_{p,\text{th}} = 1.8\text{ mm}$, $A_{\text{flood}}/A_{\text{app}} = 0.10$, $\kappa_{\text{eff,ins}} = 0.5\text{ W/(m K)}$ | **Disclosed effective parameters** for Kietzig 2010 ring width ($2\text{ mm}$), partially flooded track area, and fiberglass-backed 1 mm metal ring |

### 2.2 Thermodynamics & Interfacial Premelting
Under normal contact pressure $p$, Clausius–Clapeyron shifts the melting temperature to
$$T_m(p) = T_{m0} - \frac{p}{P_{\text{CC}}}, \qquad \Delta p_{\text{bulk}}(T, p) = \rho_w L_f \frac{\max(T_m(p) - T, \Delta T_{\text{reg}})}{T_{m0}}. \tag{1}$$
From Baran, Llombart, and MacDowell (`arXiv:2410.21893`, Eqs. 2 & 21 and Table 2), the disjoining pressure of an interfacial water film of thickness $h$ against a substrate with contact angle $\theta$ is
$$g(h; \theta) = C(\theta) e^{-\kappa(\theta) h} - \frac{A(\theta)}{12\pi h^2}, \qquad \Pi(h; \theta) \equiv -\frac{dg}{dh} = C(\theta)\kappa(\theta) e^{-\kappa(\theta) h} - \frac{A(\theta)}{6\pi h^3}. \tag{2}$$
The equilibrium premelting thickness $h_{\text{eq}}(T, p, \theta)$ is the unique stable root ($d\Pi/dh < 0$) of
$$\Pi(h_{\text{eq}}; \theta) = \Delta p_{\text{bulk}}(T, p), \tag{3}$$
strictly clamped below at the water monolayer scale $a_w = 0.31\text{ nm}$ (so $h_{\text{eq}}$ is strictly monotonic non-increasing in $\Delta T_p$). Compression reduces $\Delta p_{\text{bulk}}$ and thickens $h_{\text{eq}}$ by Le Chatelier's principle [Baran et al. 2022, p. 6].

### 2.3 Contact Mechanics, Penetration Hardness, and Spherical Ploughing
The limiting contact pressure combines Liefferink et al. (PRX 2021, Eqs. A2–A3):
$$P_{\text{lim}}(T, v_{\text{ind}}) = \min\!\left[P_h(T, v_{\text{ind}}), \; P_{\text{CC}}\max(T_{m0} - T, 0)\right], \qquad p = \min(p_{\text{el}}, P_{\text{lim}}), \qquad A_{\text{real}} = \frac{F_N}{p}. \tag{4}$$
Equating $P_h(T, 3.8\ \mu\text{m/s}) = P_{\text{CC}}(T_{m0}-T)$ yields the pressure-melting crossover $T_{\text{CC}}^* = -1.5409^\circ\text{C}$ (Liefferink p. 9 reports $-1.5^\circ\text{C}$). For a spherical slider of radius $R$ under normal force $F_N$, Liefferink Eq. (B5) implicitly sets $v_{\text{ind}}/v = \sqrt{F_N/(2\pi R^2 P_h(T, v_{\text{ind}}))}$, and plastic ploughing adds [Liefferink Eq. (6)]:
$$\mu_P = \frac{4\sqrt{2 F_N}}{3\pi^{3/2} R}\frac{P_h(T, v)}{P_h(T, v_{\text{ind}})^{3/2}}. \tag{5}$$

### 2.4 Unified Film-Thickness Kinetics & Mass Balance (Consistent Across All Regimes)
The disordered/liquid-like interfacial thickness $h(t)$ obeys a **single** balance across both sub-melting ($\dot{h}_{\text{melt}} = 0$) and Stefan melting ($\dot{h}_{\text{melt}} > 0$) regimes:
$$\frac{dh}{dt} = \underbrace{\frac{\alpha_{\text{am}} v}{2(h + a_w)}}_{\text{cold amorphization}} + \underbrace{K_{\text{WF}}(T)\left[\Pi(h; \theta) - \Delta p_{\text{bulk}}(T, p)\right]}_{\text{premelting \& Wilson-Frenkel recrystallization}} + \dot{h}_{\text{melt}} - \underbrace{\left[\frac{h_{\text{ex}} v_{\text{adv}}(h, b)}{2 R_p} + \frac{2 p_{\text{eff}} h_{\text{ex}}^3}{3 \eta_0(T) R_p^2}\Phi_{\text{slip}}\!\left(\frac{b}{h}\right)\right]}_{\text{advection + slip-enhanced Reynolds squeeze-out}}, \tag{6}$$
where $h_{\text{ex}} = (h - h_{\text{eq}})_+$, $K_{\text{WF}}(T) = c_{\text{WF}} a_w / (6\pi \eta_0(T))$, $p_{\text{eff}} = p A_{\text{real}}/A_{\text{wet}}$, $\Phi_{\text{slip}}(\xi) = (1 + 4\xi)/(1 + \xi)$ is the exact one-sided Navier-slip squeeze-out enhancement, and the frame-consistent Couette advective velocity is
$$v_{\text{adv}}(h, b) = \begin{cases} \dfrac{v}{2}\dfrac{h + 2b}{h + b}, & \text{Geometry A (slider moving on flat ice)}, \\[8pt] \dfrac{v}{2}\dfrac{h}{h + b}, & \text{Geometry B (flat slider on stationary ice pebbles)}. \end{cases} \tag{7}$$

### 2.5 Interfacial Rheology: Piezo-Viscous Confinement, Series Eyring–Slip, and Mixed Lubrication
The zero-shear confined film viscosity is
$$\eta_{\text{film}}(T, p, h) = \eta_0(T, p)\left[1 + (f_{\text{conf}} - 1)e^{-h/h_{\text{conf}}}\right]\exp\!\left(b_p \frac{p}{P_h(T)} e^{-h/h_{\text{mono}}}\right). \tag{8}$$
Placing Eyring shear-thinning Couette flow in series with slider-wall Navier slip $\lambda_w(\theta)$ yields the strictly monotonic constitutive equation for $\tau_{\text{lub}}$ and effective slip length $b_{\text{eff}}$:
$$v = d_C \frac{\tau_0(T)}{\eta_{\text{film}}}\sinh\!\left(\frac{\tau_{\text{lub}}}{\tau_0(T)}\right) + \frac{\tau_{\text{lub}}}{\lambda_w(\theta)}, \qquad b_{\text{eff}} = d_C \frac{\tau_{\text{lub}}/\lambda_w(\theta)}{v - \tau_{\text{lub}}/\lambda_w(\theta)}, \tag{9}$$
with $d_C = \max(h, a_w)$ and $\tau_0(T) = 9.13\times 10^4\,T\text{ Pa}$. For real contacts of micro-roughness/pinning scale $h_r$ ($h_r = 0$ for atomically smooth MD), the solid-bridge fraction $\phi_b(h) = \exp[-(h-h_0)_+/h_r]$ and flooded wetted area $A_{\text{wet}}(h)$ satisfy
$$A_{\text{wet}}(h) = A_{\text{real}} + (A_{\text{flood}} - A_{\text{real}})\left(1 - e^{-h_{\text{ex}}/h_r}\right), \qquad F_{\text{int}} = A_{\text{real}}\,\phi_b(h)\,\sigma_{\text{bnd}} + \left[A_{\text{wet}}(h) - A_{\text{real}}\,\phi_b(h)\right]\tau_{\text{lub}}, \tag{10}$$
where $\sigma_{\text{bnd}}(v, T, p, \theta) = \left(\sigma_{\text{soft}}^{-m} + \sigma_{\text{Arrh}}^{-m}\right)^{-1/m}$ ($m = 6$) is a $C^\infty$ harmonic soft-minimum between the cold Arrhenius–Eyring hopping stress $\sigma_{\text{Arrh}} = \mathcal{W}(\theta)\tau_{\text{eyr}}(T)\operatorname{arcsinh}\!\left[\frac{v}{2 v_{\text{ref}}}\exp\!\left(\frac{\sigma_0 e^{\Delta E/RT + b_p p/P_h}}{\tau_{\text{eyr}}(T)}\right)\right]$ and the near-melting softening stress $\sigma_{\text{soft}} = \mathcal{W}(\theta)\left[\sigma_c(\Delta T/T_{m0})^\beta + \sigma_{m0}(1 - e^{-h_r/h_{\text{asp}}})\right]$, with $\mathcal{W}(\theta) = (1+\cos\theta)/(1+\cos 30^\circ)$.

### 2.6 Coupled Moving-Contact Thermal Balance & Area-Conserving Stefan Switch
Carslaw–Jaeger moving-disk heat transfer in both geometries gives
$$\begin{aligned}
\text{Geometry A (slider on flat ice):}\quad & \alpha_{\text{ice}}(v) = \frac{\kappa_{\text{ice}}}{R_p}\sqrt{1 + \text{Pe}_{\text{ice}}}, \quad \alpha_{\text{slider}} = \frac{\kappa_s}{R_p}, \quad \text{Pe}_{\text{ice}} = \frac{\pi R_p v}{8 D_{\text{ice}}}, \\
\text{Geometry B (flat slider on pebbles):}\quad & \alpha_{\text{ice}} = \frac{\kappa_{\text{ice}}}{R_p}, \quad \alpha_{\text{slider}}(v) = \frac{\kappa_s}{R_p}\sqrt{1 + \text{Pe}_s}, \quad \text{Pe}_s = \frac{\pi R_p v}{8 D_s}.
\end{aligned} \tag{11}$$
With $\alpha_{\text{tot}}(v) = \alpha_{\text{ice}} + \alpha_{\text{slider}}$, conductive heat loss is $Q_{\text{cond}}(h, T) = A_{\text{real}}\alpha_{\text{tot}}(v)\max(T - T_0, 0)\,(A_{\text{wet}}/A_{\text{real}})^{1/4}$ (where the $(A_{\text{wet}}/A_{\text{real}})^{1/4}$ factor equals $1$ whenever $A_{\text{wet}} = A_{\text{real}}$, and models the weaker sublinear spreading-conductance growth $G \propto A_{\text{wet}}^{1/2}/L_{\text{th}} \sim A_{\text{wet}}^{1/4}$ when meltwater floods rough valleys around hot asperities).
- **Sub-melting ($F_{\text{int}}(h_{\text{sub}}(T_{\text{hi}}), T_{\text{hi}})\,v \le Q_{\text{cond}}(h_{\text{sub}}(T_{\text{hi}}), T_{\text{hi}})$):** $\dot{h}_{\text{melt}} = 0$, $h(T)$ solves Eq. (6), and $T \in [T_0, T_{\text{hi}}]$ solves $Q_{\text{cond}}(h(T), T) = F_{\text{int}}(h(T), T)\,v$.
- **Stefan melting (otherwise):** $T = T_{\text{hi}} \equiv T_m(p) - \Delta T_{\text{reg}}$ and $h \ge h_{\text{sub}}(T_{\text{hi}})$ solves the **identical** Eq. (6) with
$$\dot{h}_{\text{melt}} = \frac{\max\!\left(F_{\text{int}} v - Q_{\text{cond}}(h, T_{\text{hi}}), \, 0\right)}{\rho_w L_f A_{\text{wet}}}. \tag{12}$$
Because $\dot{h}_{\text{melt}} = 0^+$ continuously at the switch point where $F_{\text{int}} v = Q_{\text{cond}}$, $(T, h, \mu)$ are strictly $C^0$ continuous across Stefan onset.

---

## 3. Analytical Theorems & Dimensionless Regime Classification

### Theorem 1 (Limiting-Case Reductions)
1. **Baran & MacDowell (2025) equilibrium premelting:** At $v = 0$, Eq. (6) reduces identically to Eq. (3), yielding coexistence thicknesses $h_e = 31.51, 44.43, 45.50, 100.80\text{ \AA}$ vs. Baran & MacDowell (2025) Table 2's $31, 44, 45, 100\text{ \AA}$ ($\le 1.6\%$).
2. **Baran & MacDowell (2022, 2024) Eyring–Couette + Navier slip:** Setting $h_r = 0$ ($\phi_b \equiv 0$) and isothermal $T = T_0$ reduces Eq. (9) to $\tau = \tau_0\operatorname{arcsinh}(f_{\text{conf}}\eta_0 v / (\tau_0 d_C))$ at hydrophilic walls ($\lambda_w \to \infty$) and caps $\tau \le \lambda_w v$ at hydrophobic walls even when $\eta_0(T)$ grows $152\times$ ($266 \to 230\text{ K}$).
3. **Atila, Sukhomlinov, Müser (2025) cold amorphization:** For $T \ll T_m$ where $K_{\text{WF}}\Delta p_{\text{bulk}} \to 0$ and $h_{\text{ex}} \ll R_p$, integrating Eq. (6) from $h(0) = a_w$ yields the exact closed form $h(d) = \sqrt{4 a_w^2 + \alpha_{\text{am}} d} - a_w \sim \sqrt{\alpha_{\text{am}} d}$ (verified to $1.68\times 10^{-15}$ against RK45 at $100\text{ K}, d = 100\text{ nm}$). In warm steady sliding, Eq. (6) gives $h_{\text{am}}^{\text{ss}} \sim \frac{\alpha_{\text{am}} v}{2 K_{\text{WF}}(T)\Delta p_{\text{bulk}}} \propto \frac{v\,\eta_0(T)}{T_m(p) - T}$, deriving Bore et al.'s (2026) linear-in-$v$ thickening and near-$T_m$ divergence from first principles.
4. **Liefferink et al. (2021) cold piezo-viscosity & warm ploughing:** For $\Theta_{\text{th}} \ll 1$ and $h \ll h_{\text{mono}}$, $\sigma_{\text{bnd}}$ recovers Liefferink Eq. (5) at $v_{\text{ref}}$ and logarithmic velocity strengthening at $-90^\circ\text{C}$, while Eqs. (4)–(5) recover $T_{\text{CC}}^* = -1.5409^\circ\text{C}$ and non-monotonic ploughing at $-20^\circ\text{C}$.
5. **Bore, Persson, Sveinsson (2026) sub-melting heating:** In Geometry B with $\theta = 30^\circ, \kappa_s = 3.2\text{ W/(m K)}, R_p = 0.5\text{ mm}, h_r = 3.5\text{ nm}$, sub-melting UKTH matches Bore's curve across 28 points ($T_0 \in [-40, -5]^\circ\text{C}, v \in [10^{-4}, 3]\text{ m/s}$) with $R^2_{\log} = 0.9083$ without Clausius–Clapeyron ($0.7848$ with Clausius–Clapeyron). Setting $h_r = 0$ collapses $R^2_{\log}$ to $-11.0874$ because pure Newtonian/Eyring liquid shear vanishes as $v \to 0$ whereas real ice–glass contacts exhibit a finite low-$v$ solid-bridge floor (Bore/Miyashita $\sigma_c = 59\text{ MPa}$).

### Theorem 2 (Breakdown of Zero-Latent-Heat Heating & Lumped-Patch Stefan Asymptotics)
In Bore et al.'s (2026) zero-latent-heat Eq. (4), $T \to T_m^-$ drives $\sigma_f \propto (1-T/T_m)^\beta \to 0$, so high-Péclet energy balance $\sigma_f v \approx \alpha_{\text{tot}}(v)\Delta T_0 \propto v^{1/2}$ forces $\mu_{\text{Bore}}(v) \propto v^{-1/2} \to 0$ as $v \to \infty$.

Within the lumped uniform-$h$ patch approximation of Eqs. (6)–(12) at $T = T_m(p)$ ($F_{\text{int}} v \gg Q_{\text{cond}}$, Newtonian bulk water $\tau_{\text{lub}} = \eta_m v / h$, no-slip $b \ll h$, $A_{\text{wet}} = A_{\text{real}}$), balancing $\dot{h}_{\text{melt}} = \eta_m v^2 / (\rho_w L_f h)$ against loss yields two closed-form high-speed asymptotics governed by the **exact squeeze-to-advection ratio**
$$\mathcal{S} \equiv \frac{\dot{h}_{\text{sq}}}{\dot{h}_{\text{adv}}} = \frac{4 p_{\text{eff}} h_{\text{ex}}^2}{3 \eta_m R_p v_{\text{adv}}}\Phi_{\text{slip}}\!\left(\frac{b}{h}\right) = \frac{8 p_{\text{eff}} h_{\text{ex}}^2}{3 \eta_m R_p v}\Phi_{\text{slip}}\!\left(\frac{b}{h}\right)\frac{v}{2 v_{\text{adv}}}. \tag{13}$$
- **Advection-dominated wet limit ($\mathcal{S} \ll 1$, $v_{\text{adv}} = v/2$):**
  $$\frac{\eta_m v^2}{\rho_w L_f h} = \frac{h v}{4 R_p} \implies h_{\text{adv}} = \sqrt{\frac{4 \eta_m R_p v}{\rho_w L_f}}, \qquad \sigma_f^{\text{adv}} = \sqrt{\frac{\rho_w L_f \eta_m v}{4 R_p}} \propto v^{+1/2}. \tag{14a}$$
  *(Note on spatial averaging: in a 1D spatially growing boundary-layer PDE $\frac{v}{2}\frac{dh}{dx} = \frac{\eta_m v^2}{\rho_w L_f h}$ over $x \in [0, 2 R_p]$, $h(x) = \sqrt{4\eta_m v x / (\rho_w L_f)}$ and the contact-averaged shear stress $\bar{\sigma}_f = \frac{1}{2 R_p}\int_0^{2 R_p}\frac{\eta_m v}{h(x)}\,dx = \sqrt{2}\,\sigma_f^{\text{adv}}$, differing solely by an $O(1)$ geometric factor $\sqrt{2}$ while preserving exact scaling exponents.)*
  Numerical check against the full solver ($T_0 = T_{m0}, p = 10^4\text{ Pa}, R_p = 0.5\text{ mm}, v = 100\text{ m/s}$): $\sigma_{\text{num}} = 168.79\text{ kPa}$ vs. Eq. (14a) $172.18\text{ kPa}$ ($1.97\%$ residual from finite $h_{\text{eq}}$ and squeeze-out).
- **Squeeze-out-dominated wet limit ($\mathcal{S} \gg 1$):**
  $$\frac{\eta_m v^2}{\rho_w L_f h} = \frac{2 p h^3}{3 \eta_m R_p^2} \implies h_{\text{sq}} = \left(\frac{3 \eta_m^2 R_p^2 v^2}{2 \rho_w L_f p}\right)^{1/4}, \qquad \sigma_f^{\text{sq}} = \left(\frac{2}{3}\rho_w L_f p \eta_m^2\right)^{1/4} R_p^{-1/2} v^{1/2} \propto p^{1/4} v^{+1/2}. \tag{14b}$$
  Numerical check ($T_0 = T_{m0}, p = 500\text{ MPa}$ [CC off to isolate squeeze-out], $R_p = 0.5\text{ mm}, v = 100\text{ m/s}$): $\sigma_{\text{num}} = 358.80\text{ kPa}$ vs. Eq. (14b) $344.32\text{ kPa}$ ($4.20\%$ residual from finite advection).

Equating the downward sub-melting branch $\sigma_f^{\text{sub}} \approx \alpha_{\text{tot}}(v)\Delta T_p / v$ to the upward wet branch $\sigma_f^{\text{wet}} = C_{\text{wet}} v^{1/2}$ predicts that $v_{\min}$ shrinks with lower undercooling $\Delta T_p$, lower $\kappa_s$, and larger flooded-area amplification $A_{\text{wet}}/A_{\text{real}}$.

### Theorem 3 (Exact Implicit-Function Contact-Geometry Duality in Slider Thermal Conductivity $\kappa_s$)
In the sub-melting regime ($T = T_0 + \sigma_f(T)v/\alpha_{\text{tot}}(\kappa_s)$, $A_{\text{wet}} = A_{\text{real}}$), implicit differentiation at fixed volumetric heat capacity $\rho_s C_{p,s}$ yields the **exact identity**
$$\frac{\partial \ln \mu}{\partial \ln \kappa_s} = \left(\frac{\chi_T}{1 + \chi_T}\right)\frac{\partial \ln \alpha_{\text{tot}}}{\partial \ln \kappa_s}, \qquad \chi_T \equiv -\frac{T - T_0}{\sigma_f}\frac{\partial \sigma_f}{\partial T}, \tag{15a}$$
with exact conductance log-derivative in each geometry:
$$\frac{\partial \ln \alpha_{\text{tot}}}{\partial \ln \kappa_s} = \begin{cases} s(v) = \dfrac{\kappa_s}{\kappa_s + \kappa_{\text{ice}}\sqrt{1 + \text{Pe}_{\text{ice}}(v)}} \xrightarrow{v \to \infty} O(\text{Pe}_{\text{ice}}^{-1/2}) \to 0 & (\text{Geometry A: slider on flat ice}), \\[12pt] \dfrac{1 + \frac{1}{2}\text{Pe}_s(v)}{1 + \text{Pe}_s(v)}\,s(v) = \dfrac{1 + \frac{1}{2}\text{Pe}_s}{1 + \text{Pe}_s}\dfrac{\kappa_s\sqrt{1 + \text{Pe}_s}}{\kappa_{\text{ice}} + \kappa_s\sqrt{1 + \text{Pe}_s}} \xrightarrow{\text{Pe}_s \gg 1} \dfrac{1}{2} & (\text{Geometry B: flat slider on pebbles}). \end{cases} \tag{15b}$$
Note three consequences verified quantitatively below ($T_0 = -10^\circ\text{C}, p = 20\text{ MPa}, \kappa_s = 15\text{ W/(m K)}$): (i) at low $v$, $T - T_0 \to 0 \implies \chi_T \to 0$ suppresses $\partial\ln\mu/\partial\ln\kappa_s$ in both geometries; (ii) in the sub-melting thermal regime ($\chi_T \gg 1$), Geometry A peaks and decays as $O(\text{Pe}_{\text{ice}}^{-1/2})$, whereas Geometry B rises toward the effusivity limit $+1/2$; and (iii) once Stefan melting dominates ($F_{\text{int}} v \gg Q_{\text{cond}}$), $\partial\ln\mu/\partial\ln\kappa_s \to 0$ in **both** geometries:

| $v$ (m/s) | Geom A num | Geom A Eq. (15) | Geom A $\partial\ln\alpha/\partial\ln\kappa_s$ | Geom B num | Geom B Eq. (15) | Geom B $\partial\ln\alpha/\partial\ln\kappa_s$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | $-0.00084$ | $-0.00084$ | 0.86298 | $-0.00082$ | $-0.00082$ | 0.85337 |
| 0.01 | $+0.06553$ | $+0.06553$ | 0.80526 | $+0.05407$ | $+0.05407$ | 0.74131 |
| 0.1 | $+0.30292$ | $+0.30292$ | 0.61520 | $+0.19478$ | $+0.19478$ | 0.54864 |
| 0.5 | $+0.35062$ | $+0.35062$ | 0.42239 | $+0.31237$ | $+0.31237$ | 0.50435 |
| 2.0 | $+0.26342$ | $+0.26342$ | 0.26859 | $+0.44416$ | $+0.44416$ | 0.49765 |
| 10.0 | $+0.13945$ | $+0.13945$ | 0.14120 | $+0.48310$ | $+0.48310$ | 0.49776 |
| 50.0 (Stefan) | $+0.01426$ | $0$ (asymp.) | 0.06851 | $+0.33616$ | $0$ (asymp.) | 0.49875 |

*(At $v=0.001\text{ m/s}$, the tiny negative value $-0.00084$ reflects mild Eyring-prefactor $\tau_{\text{eyr}} \propto T$ sensitivity when $\chi_T < 0$ at very low heating; Eq. (15a) matches finite differences to all 5 digits everywhere in the sub-melting regime.)*

### Theorem 4 (Six Dimensionless Regime Control Numbers)

| # | Dimensionless Group | Exact Definition | Crossover & Dominant Regime |
|---|---|---|---|
| 1 | Clausius–Clapeyron pressure number | $\Pi_{\text{CC}} = \dfrac{p}{P_{\text{CC}}(T_{m0}-T_0)}$ | $\Pi_{\text{CC}} \ge 1$ ($T_0 > -1.54^\circ\text{C}$): bulk pressure melting; $0.2 \lesssim \Pi_{\text{CC}} < 1$: pressure-enhanced premelting |
| 2 | Kinetic amorphization number | $\mathcal{A} = \dfrac{\alpha_{\text{am}} v}{2\,h_{\text{eq}}\,K_{\text{WF}}(T)\Delta p_{\text{bulk}}}$ | $\mathcal{A} > 1$ ($\Theta_{\text{th}} < 1$): cold displacement-driven amorphization (Atila–Müser) |
| 3 | Frictional-heating / Stefan number | $\Theta_{\text{th}} = \dfrac{\sigma_f v}{\alpha_{\text{tot}}(v)(T_m(p) - T_0)}$ | $\Theta_{\text{th}} \ll 1$: cold isothermal; $\Theta_{\text{th}} \sim 1, T < T_m(p)$: sub-melting thermal premelting (Bore); $F_{\text{int}} v > Q_{\text{cond}}$: Stefan melting |
| 4 | Squeeze-to-advection number | $\mathcal{S} = \dfrac{8 p_{\text{eff}} h_{\text{ex}}^2}{3 \eta_m R_p v}\Phi_{\text{slip}}\dfrac{v}{2 v_{\text{adv}}}$ | $\mathcal{S} \ll 1$: advection-limited wet film Eq. (14a); $\mathcal{S} \gg 1$: squeeze-out-limited wet film Eq. (14b) |
| 5 | Wettability slip number | $\Sigma_{\text{slip}} = \dfrac{b_{\text{eff}}(\theta, T)}{h}$ | $\Sigma_{\text{slip}} \gg 1$: hydrophobic slip-dominated lubrication (Baran $\theta=120^\circ$, PTFE, silanized glass) |
| 6 | Plastic ploughing index | $\Pi_{\text{pl}} = \dfrac{p_{\text{el}}}{P_{\text{lim}}(T, v_{\text{ind}})}$ | $\Pi_{\text{pl}} < 1$: elastic contact ($\mu_P = 0$); $\Pi_{\text{pl}} \ge 1$ & small $R$: plastic ploughing (Liefferink) |

---

## 4. Quantitative Benchmark Validation Against Opened Literature

### Benchmark 1: Baran et al. (PNAS 2022) Tables I–IV & Baran–MacDowell (JCP 2024; JPCC 2025)
Anchoring $\lambda_w(\theta)$ exclusively at the 4 reference states ($T=262\text{ K}, p=1\text{ atm}, U=5\text{ m/s}$), we report **both** tests strictly out-of-sample on all $n=16$ remaining MD states ($T=230\text{–}266\text{ K}, p=1\text{–}600\text{ atm}, \theta=50^\circ\text{–}120^\circ, U=0.5\text{–}5\text{ m/s}$):
- **(A) Constitutive Eq. (9) test** (using Baran's published MD Couette thickness $d_C$ where available and MD $\eta_0(T,p)$ with constant $f_{\text{conf}} = 2.10$): **$R^2_{\log} = 0.8837$**, median rel. err. **$20.54\%$**, hydrophilic ($f=3, 4$) mean rel. err. **$10.51\%$**.
- **(B) Fully end-to-end UKTH prediction** (using UKTH-predicted $h_{\text{eq}}(T,p,\theta)$ from Eq. (3) and Eq. (8)'s $1+(f_{\text{conf}}-1)e^{-h/h_{\text{conf}}}$ with zero MD $d_C$ input): **$R^2_{\log} = 0.8486$**, median rel. err. **$37.55\%$**, hydrophilic mean rel. err. **$25.82\%$**.
- **Physical diagnostic of largest errors:** Constant $\lambda_w(120^\circ) = 1.58\text{ MPa}\cdot\text{s/m}$ underpredicts compressed $600\text{ atm}$ ($69.0$ vs. $118\text{ atm}$) and overpredicts cold $230\text{ K}$ ($77.8$ vs. $36.0\text{ atm}$), directly mirroring wall-distance $z_w$ compression ($-1.89 \to -1.35\text{ \AA}$) at $600\text{ atm}$ and depletion-layer retreat ($-1.89 \to -2.33\text{ \AA}$) at $230\text{ K}$ in Baran Tables I–II.

### Benchmark 2: Atila, Sukhomlinov, Müser (PRL 135, 066204, 2025)
- **Cold transient ($T=100\text{ K}, v=5\text{ m/s}, \alpha_{\text{am}}=0.87\text{ \AA}$ from Fig. S7):** Full Eq. (6) ODE (including $\Pi(h)$) over $d=100\text{ nm}$ gives $h = 2.704034\text{ nm}$ vs. exact analytical $\sqrt{4 a_w^2 + \alpha_{\text{am}} d} - a_w = 2.704034\text{ nm}$ (rel. diff. $1.68\times 10^{-15}$).
- **Warm steady-state continuation runs (full Eq. (6) including $\Pi(h)$ and Eq. (8)):** Atila et al. (`2402.10843` pp. 12–13) bracket steady-state values at $(-10^\circ\text{C}, 5\text{ m/s})$ as $1.5\text{ nm} \le w_p \le 2.6\text{ nm}$ and **$10\text{ MPa} \le \tau_{\text{ss}} \le 25\text{ MPa}$** ($25\text{ MPa}$ is an upper bound), and report $w_p \approx 4\text{ nm}, \tau \approx 6\text{ MPa}$ at $(-5^\circ\text{C}, 5\text{ m/s})$ (Fig. S8).
  - With Fig. S7's $20\text{ m/s}$ diffusivity $\alpha_{\text{am}} = 0.40\text{ \AA}$: UKTH predicts $h_{\text{ss}} = 2.39\text{ nm}, \tau = 25.53\text{ MPa}$ at $(-10^\circ\text{C}, 5\text{ m/s})$ (inside Atila's thickness bracket and at the upper stress bound), $9.37\text{ nm}, 19.67\text{ MPa}$ at $(-10^\circ\text{C}, 20\text{ m/s})$, and $3.26\text{ nm}, 13.75\text{ MPa}$ at $(-5^\circ\text{C}, 5\text{ m/s})$ (correctly capturing thickening and $\sim 46\%$ stress drop upon warming, while overpredicting Atila's $\sim 6\text{ MPa}$ by $\sim 2.3\times$ because Atila's ice–ice interface lacks Baran's rigid-wall confinement factor $f_{\text{conf}} = 2.10$).
  - With Fig. S7's $5\text{ m/s}$ diffusivity $\alpha_{\text{am}} = 0.08\text{ \AA}$: UKTH predicts thinner films ($1.25\text{ nm}$ at $-10^\circ\text{C}$, $1.70\text{ nm}$ at $-5^\circ\text{C}$) and higher stress ($42.0\text{ MPa}, 27.1\text{ MPa}$), demonstrating quantitative sensitivity to the velocity dependence of $\alpha_{\text{am}}$ reported in Atila Fig. S7.

### Benchmark 3: Bore, Persson, Sveinsson (PRL 2026) & High-$v$ Stefan Upturn
Ice–glass/granite comparison at $T_0 = -10^\circ\text{C}$ ($p = 29.38\text{ MPa} = P_h(-10^\circ\text{C})$, $R_p = 0.5\text{ mm}$, Geometry B):

| $v$ (m/s) | Bore Eq. (1)+(4) $\mu$ | Bore $T$ ($^\circ$C) | UKTH $\mu$ | UKTH $T$ ($^\circ$C) | UKTH $h$ (nm) | UKTH Regime |
|---:|---:|---:|---:|---:|---:|---|
| $10^{-4}$ | 0.22342 | $-9.93$ | 0.21488 | $-9.94$ | 1.19 | `COLD_BOUNDARY` |
| $10^{-2}$ | 0.17524 | $-5.67$ | 0.14855 | $-6.92$ | 1.49 | `THERM_PREMELT` |
| $0.1$ | 0.07695 | $-0.57$ | 0.06159 | $-3.66$ | 2.20 | `THERM_PREMELT` |
| $1.0$ | 0.02236 | $-0.01$ | 0.02034 | $-2.37$ | 4.63 | `THERM_PREMELT` |
| $10.0$ | 0.00678 | $0.00$ | 0.00628 | $-2.23$ | 104.27 | `THERM_PREMELT` |
| $30.0$ | 0.00389 | $0.00$ | **0.00561** | $-2.18$ | 349.68 | `STEFAN_HYDRO` |
| $100.0$ | 0.00212 ($\to 0$) | $0.00$ | **0.00831** | $-2.18$ | 786.01 | `STEFAN_HYDRO` |

Across 28 sub-melting states ($T_0 \in [-40, -5]^\circ\text{C}, v \in [10^{-4}, 3]\text{ m/s}$), UKTH agrees with Bore with $R^2_{\log} = 0.9083$ (no CC) and $0.7848$ (with CC, quantifying the $2.18\text{ K}$ pressure-melting shift). At high $v$, UKTH reaches $v_{\min} = 15.804\text{ m/s}$ ($\mu_{\min} = 0.00526$) at $-10^\circ\text{C}$ and $v_{\min} = 6.139\text{ m/s}$ ($\mu_{\min} = 0.00297$) at $-4^\circ\text{C}$, with high-$v$ exponent $d\ln\mu/d\ln v = 0.4839$ ($50 \to 200\text{ m/s}$).

### Benchmark 4: Kietzig, Hatzikiriakos, Englezos (J. Glaciol. 2010) — Qualitative/Semi-Quantitative Trend Benchmark
In Kietzig et al. (2010) Fig. 5 ($T_0 = -7^\circ\text{C}, F_N = 3\text{ N}, R_a = 600\text{ nm}$, 13 alloys in Table 1 excluding shape-memory Nitinol; note Table 2 is omitted from the published PDF), $d\mu/dk$ decreases from positive ($\sim +3\times 10^{-3}\text{ (W/mK)}^{-1}$) at $v = 0.004\text{ m/s}$ to near zero at $v = 0.361\text{ m/s}$ where most alloys hit a minimum $\mu_{\min} \approx 0.04\text{–}0.05$ before rising toward $1.45\text{ m/s}$. With disclosed effective ring parameters ($R_{p,\text{th}} = 1.8\text{ mm}, A_{\text{flood}} = 0.10 A_{\text{app}}, \sigma_{m0} = 1.0\text{ MPa}, \kappa_{\text{eff,ins}} = 0.5\text{ W/(m K)}$), UKTH captures the exact qualitative trends across all five velocities:

| $v$ (m/s) | $\mu(\kappa_s=6)$ | $\mu(\kappa_s=14)$ | $\mu(\kappa_s=32)$ | $d\mu/d\kappa_s$ (fixed $\theta=80^\circ$) | $R$ (fixed $\theta$) | $d\mu/d\kappa_s$ (Table 1 $\theta$) | $R$ (Table 1 $\theta$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.004 | 0.1125 | 0.1263 | 0.1362 | $+0.000846$ | $+0.9245$ | $+0.000700$ | $+0.2632$ |
| 0.036 | 0.0462 | 0.0621 | 0.0855 | $+0.001500$ | $+0.9897$ | $+0.001505$ | $+0.9243$ |
| 0.108 | 0.0275 | 0.0317 | 0.0465 | $+0.000763$ | $+0.9937$ | $+0.000685$ | $+0.9019$ |
| 0.361 | 0.0253 | 0.0274 | 0.0302 | $+0.000186$ | $+0.9855$ | $+0.000172$ | $+0.4451$ |
| 1.450 | 0.0284 | 0.0286 | 0.0290 | $+0.000025$ | $+1.0000$ | $-0.000001$ | $-0.0021$ |

For fiberglass-insulated Stellite 6B ($\kappa_s = 14 \to 0.5\text{ W/(m K)}$), UKTH predicts a $31.5\text{–}46.7\%$ friction drop for $v = 0.004\text{–}0.036\text{ m/s}$, a leftward shift of $v_{\min}$ from $0.8279\text{ m/s}$ ($\mu_{\min} = 0.0224$) to $0.6247\text{ m/s}$ ($\mu_{\min} = 0.0203$), and convergence of bare and insulated curves at $1.45\text{ m/s}$ ($0.0278$ vs. $0.0275$). Quantitatively, UKTH predicts roughly $2\times$ higher $v_{\min}$ ($0.83$ vs. $\sim 0.36\text{ m/s}$) and $2\times$ lower $\mu_{\min}$ ($0.022$ vs. $\sim 0.04\text{–}0.05$) than Kietzig Fig. 4, and does not produce the higher insulated minimum seen on Stellite 6B/P20 (Fig. 3a–b; absent on 304L, Fig. 3c), which Kietzig et al. attribute to unmodeled capillary-bridge drag in partially flooded valleys.

### Benchmark 5: Liefferink, Hsia, Weber, Bonn (PRX 11, 011025, 2021)
Using Liefferink's exact experimental parameters ($F_N = 2.5\text{ N}$ [Fig. 7 caption], $R = 1.84\text{ mm}$, $E_{\text{ice}} = 0.75\text{ GPa} \implies E^* = 0.831\text{ GPa}$, Eq. (B5) for $v_{\text{ind}}$, and Hertz-capped contact pressure $p = \min(p_{\text{Hertz}}, P_{\text{lim}}) \le 30.81\text{ MPa} \ll 210\text{ MPa}$):
- **Pressure-melting crossover:** $T_{\text{CC}}^* = -1.5409^\circ\text{C}$ (published: $-1.5^\circ\text{C}$).
- **Ploughing at $-20^\circ\text{C}$ ($F_N = 2.5\text{ N}$):** Pure Liefferink Eq. (6)+Eq. (B5) peaks at $\mu_P^{\text{Eq.(6)}} = 0.1055$ at $v_s = 10^{-4}\text{ m/s}$ ($0.0934 \to 0.1048 \to 0.1055 \to 0.0978 \to 0.0852 \to 0.0616 \to 0.0442$, matching Fig. 5a's red curve peak $\sim 0.11$). Under a smooth-sphere macroscopic Hertz pressure gate ($p_{\text{Hertz}} = 30.81\text{ MPa}$), UKTH activates $\mu_P = 0.0934$ at $10^{-5}\text{ m/s}$ ($P_h = 29.31\text{ MPa}$) and shifts to elastic contact at $\ge 3\times 10^{-5}\text{ m/s}$ (whereas real rough spheres with $S_q = 98\text{ nm}$ sustain local asperity pressures exceeding $P_h$ across all speeds in Fig. 5a). Moreover, UKTH's total friction $\mu_{\text{tot}}$ rises from $0.1339$ ($10^{-5}\text{ m/s}$) to $0.3193$ ($10^{-2}\text{ m/s}$) before heating drops it to $0.1780$ ($10^{-1}\text{ m/s}$), exceeding Fig. 5a's measured $\sim 0.04\text{–}0.10$ because UKTH's cold Eyring scale $\tau_{\text{eyr}}/T = 5.75\times 10^3\text{ Pa/K}$ gives stronger velocity strengthening at $-20^\circ\text{C}$ than observed in the plastic regime.
- **Confinement piezo-viscosity at $-50^\circ\text{C}, v=0.38\text{ mm/s}$:** Matches Liefferink Eq. (5) within $0.02\text{–}2.9\%$ for $P_c/P_h \in [0.2, 0.8]$ (overall mean error $8.20\%$ including $P_c/P_h = 1.0$, where UKTH caps shear at $19.93\text{ MPa}$ via the thermal-softening envelope vs. Eq. (5)'s $30.95\text{ MPa}$).
- **Cold Eyring velocity strengthening at $-90^\circ\text{C}$ ($P_c = 35\text{ MPa}$):** UKTH rises logarithmically from $\mu = 0.1566$ ($10^{-6}\text{ m/s}$) through $0.3330$ ($0.38\text{ mm/s}$, matching Liefferink Eq. (1)'s $0.286$ in Fig. 1) to $0.3867$ ($10^{-2}\text{ m/s}$) and $0.3683$ ($10^{-1}\text{ m/s}$)—qualitatively matching the logarithmic strengthening in Fig. 5(b), though lower in absolute magnitude than Fig. 5(b)'s $\mu \approx 0.55 \to 0.90$ (consistent with Liefferink's own factor-of-2 difference between Fig. 1 and Fig. 5b).

### Slider Material Comparison & Canale et al. (PRX 2019) Comparison
At $T_0 = -10^\circ\text{C}, p = 20\text{ MPa}, R_p = 0.5\text{ mm}$ (Geometry A, $h_r = 3.5\text{ nm}$):
- At $v = 10^{-3}\text{ m/s}$: hydrophobic PTFE ($\mu = 0.0835$, `HYDROPHOB_SLIP`) and silanized glass ($\mu = 0.0951$, $2.71\times$ lower than bare glass $\mu = 0.2578$) show strong wettability-driven reduction (consistent in sign with Canale et al. 2019 Fig. 4a, though Canale's reciprocating bead additionally generates a 100–500 nm ice-debris/slush suspension whose effective viscosity is outside our pure-water rheology).
- At $v = 0.1\text{ m/s}$: insulating PTFE ($0.0550$) and bare glass ($0.0767$) warm significantly, whereas high-$\kappa$ stainless 304L ($0.1118$) and carbon steel P20 ($0.1318$) stay colder and exhibit up to $2.4\times$ higher friction.
- At $v = 50\text{ m/s}$ (`STEFAN_HYDRO`): all five materials collapse to $\mu = 0.0087\text{–}0.0090$ ($h = 520\text{–}536\text{ nm}$).

Over the $(T_0 \in [-90, -0.5]^\circ\text{C}, v \in [10^{-5}, 50]\text{ m/s})$ phase plane ($80\times 80$ grid): hydrophilic glass pebbles occupy $38.6\%$ `COLD_BOUNDARY`, $56.8\%$ `THERM_PREMELT`, $4.7\%$ `STEFAN_HYDRO` ($\langle\log_{10}\mu\rangle = -1.083$); hydrophobic PTFE occupies $41.8\%$ `HYDROPHOB_SLIP`, $51.6\%$ `THERM_PREMELT`, $5.9\%$ `STEFAN_HYDRO`, $0.8\%$ `COLD_BOUNDARY` ($\langle\log_{10}\mu\rangle = -1.424$, $2.2\times$ lower geometric-mean friction).

---

## 5. Continuity Audits, Numerical Convergence & Ablation

### 5.1 Continuity Audits (Zero Unphysical Jumps)
- `solve_heq` monotonicity ($\theta=120^\circ, T=230\text{–}269\text{ K}$): **PASS** (`True`, strictly $\ge 3.10\text{ \AA}$).
- Smoothness across $-26^\circ\text{C} \to -24^\circ\text{C}$ ($0.05\text{ K}$ steps, $v=10^{-4}\text{ m/s}, 35\text{ MPa}$): max step change in $\mu$ = **$0.257\%$**.
- Glass pebble Stefan onset ($-10^\circ\text{C}, v=12\text{–}18\text{ m/s}$, $0.1\text{ m/s}$ steps): $h(v)$ strictly monotone (`True`), max step change in $\mu$ = **$0.405\%$**.
- Kietzig Stellite 6B Stefan onset ($-7^\circ\text{C}, v=0.05\text{–}1.5\text{ m/s}$, 80 log-steps): $h(v)$ strictly monotone (`True`), max step change in $\mu$ = **$2.702\%$**.

### 5.2 Solver Tolerance Convergence (4 Regimes; `L4_ultra` One Level Finer Than Production `L3_prod`)

| Level | `xtol_h` (m) | `xtol_T` (K) | Max rel. err. in $\mu$ vs `L4_ultra` | Max rel. err. in $h$ vs `L4_ultra` |
|---|---:|---:|---:|---:|
| `L1_coarse` | $10^{-9}$ | $10^{-5}$ | $2.97\times 10^{-3}$ | $3.11\times 10^{-1}$ |
| `L2_medium` | $10^{-11}$ | $10^{-7}$ | $5.57\times 10^{-5}$ | $8.43\times 10^{-4}$ |
| **`L3_prod`** | **$10^{-13}$** | **$10^{-9}$** | **$1.12\times 10^{-7}$** | **$3.59\times 10^{-5}$** |
| `L4_ultra` | $10^{-15}$ | $10^{-12}$ | $0$ (ref) | $0$ (ref) |

### 5.3 Transient Amorphization ODE Convergence ($T = 100\text{ K}, d = 100\text{ nm}$, with $\Pi(h)$)

| `rtol` | `max_step` (s) | $h(100\text{ nm})$ (nm) | Rel. err. vs `1e-12` |
|---:|---:|---:|---:|
| $10^{-4}$ | $5\times 10^{-10}$ | 2.70403374 | $3.94\times 10^{-8}$ |
| $10^{-6}$ | $1\times 10^{-10}$ | 2.70403384 | $6.29\times 10^{-13}$ |
| $10^{-8}$ | $2\times 10^{-11}$ | 2.70403384 | $7.88\times 10^{-15}$ |
| $10^{-10}$ | $5\times 10^{-12}$ | 2.70403384 | $9.20\times 10^{-15}$ |
| $10^{-12}$ | $1\times 10^{-12}$ | 2.70403384 | $0$ (ref) |

### 5.4 Regime-Map Grid Convergence (Hydrophilic Glass Pebble, $[-90, -0.5]^\circ\text{C} \times [10^{-5}, 50]\text{ m/s}$)
Production maps rely on $80\times 80$; we verify one full factor of two finer at $160\times 160$:

| Grid | $\langle\log_{10}\mu\rangle$ | `STEFAN_HYDRO` area fraction |
|---|---:|---:|
| $20\times 20$ | $-1.149308$ | 0.09250 |
| $40\times 40$ | $-1.100791$ | 0.06062 |
| **$80\times 80$ (prod)** | **$-1.083424$** | **0.04656** |
| $160\times 160$ (check) | $-1.077794$ | 0.04340 |

### 5.5 Mechanism Ablation ($T_0 = -10^\circ\text{C}, p = 35\text{ MPa}$, Glass Pebble)
- **Dropping Stefan latent heat (`no_latent_heat_Bore`):** Unchanged for $v \le 3\text{ m/s}$, but at $v = 30\text{–}100\text{ m/s}$ film thickness saturates at $183\text{–}188\text{ nm}$ instead of melting to $356\text{–}781\text{ nm}$, inflating $\mu$ to $0.00915\text{–}0.02958$ vs. $0.00470\text{–}0.00714$ (whereas Bore's empirical fit plunges to $0.00389\text{–}0.00212 \to 0$).
- **Dropping Clausius–Clapeyron (`no_clausius_clapeyron`):** Raises contact $T$ from $-2.59^\circ\text{C}$ to $0.00^\circ\text{C}$ and increases friction by $29\text{–}35\%$ over $v = 0.01\text{–}3\text{ m/s}$ ($0.1537$ vs. $0.1190$ at $0.01\text{ m/s}$; $0.01237$ vs. $0.00915$ at $3\text{ m/s}$).
- **Dropping cold amorphization (`no_cold_amorphization`):** Changes warm $-10^\circ\text{C}$ macroscale friction by $\le 0.3\%$ for $v \le 0.3\text{ m/s}$ and by $+2.5\%$ at $v = 3\text{ m/s}$ ($0.00938$ vs. $0.00915$) and $+5.7\%$ at $v = 30\text{ m/s}$ ($0.00497$ vs. $0.00470$), confirming cold amorphization is dominant at ultra-cold/nanoscale sliding while thermal premelting + Stefan heating govern warm macroscale contacts.

---

## 6. Scope, Limitations, and Weakest Step

- **Exact scope:** Smooth and moderately rough rigid sliders on ice $\text{I}_h$ for $T_0 \in [100, 273.15]\text{ K}$, $p \le 210\text{ MPa}$ (ice $\text{I}_h$–III triple point), $v \in [10^{-6}, 10^2]\text{ m/s}$, steady sliding (plus 1D transient cold amorphization). Porous snow, viscoelastic rubber hysteresis, and saline brine layers are outside scope.
- **Weakest step:** The phenomenological solid-bridge mixed-lubrication closure $\phi_b(h) = \exp[-(h-h_0)_+/h_r]$ (including $h_r = 3.5\text{ nm}$ for smooth glass, without which low-$v$ friction vs. Bore fails with $R^2_{\log} = -11.09$), the flooded wetted-area law $A_{\text{wet}}(h)$ with $(A_{\text{wet}}/A_{\text{real}})^{1/4}$ thermal conductance scaling, and treating wall slip friction $\lambda_w(\theta)$ as independent of pressure and temperature (driving the largest hydrophobic MD errors on Baran's $f=1$ wall at $600\text{ atm}$ and $230\text{ K}$). Additionally, unmodeled capillary-bridge drag in rough valleys (Kietzig 2010), 100–500 nm viscoelastic ice-debris/slush suspensions in reciprocating contacts (Canale 2019), velocity dependence of $\alpha_{\text{am}}$ (Atila Fig. S7), and multi-scale rough-surface asperity distributions (replacing a single effective $R_p$) remain outside this lumped-patch closure.

---

## 7. Opened Literature References
1. L. Canale et al., *Nanorheology of interfacial water during ice gliding*, Phys. Rev. X **9**, 041025 (2019), `arXiv:1907.01316`.
2. R. W. Liefferink, F.-C. Hsia, B. Weber, and D. Bonn, *Friction on ice: How temperature, pressure, and speed control the slipperiness of ice*, Phys. Rev. X **11**, 011025 (2021), `10.1103/PhysRevX.11.011025`.
3. Ł. Baran, P. Llombart, W. Rżysko, and L. G. MacDowell, *Ice friction at the nanoscale*, PNAS **119**(49), e2209545119 (2022), `arXiv:2206.01313`.
4. Ł. Baran and L. G. MacDowell, *Confinement-enhanced viscosity vs. shear thinning in lubricated ice friction*, J. Chem. Phys. (2024), `arXiv:2402.04700`.
5. A. Atila, S. V. Sukhomlinov, and M. H. Müser, *Cold self-lubrication of sliding ice*, Phys. Rev. Lett. **135**, 066204 (2025), `arXiv:2402.10843`.
6. Ł. Baran, P. Llombart, and L. G. MacDowell, *Understanding interfacial ice premelting: Structure, adhesion, and nucleation*, J. Phys. Chem. C (2025), `arXiv:2410.21893`.
7. L. G. MacDowell, *The key physics of ice premelting*, J. Chem. Phys. Perspective (2026), `arXiv:2509.13221`.
8. S. L. Bore, B. N. J. Persson, and H. A. Sveinsson, *Why ice is so slippery*, Phys. Rev. Lett. (Nov 2026), `10.1103/9wv5-ypdm`, `arXiv:2603.11539`.
9. A.-M. Kietzig, S. G. Hatzikiriakos, and P. Englezos, *Ice friction: the effect of thermal conductivity*, J. Glaciol. **56**(197), 473–479 (2010), `10.3189/002214310792447752`.
