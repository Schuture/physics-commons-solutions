# PC-008990: Partition of Switchback Wave Energy into Heating and Acceleration of the Fast Solar Wind

**Verdict candidate:** `partial` (analytical wave-action partition + observational Monte Carlo envelopes + 1D compressible resistive+viscous expanding-box MHD parametric decay study; omits 3D anisotropic Alfvénic turbulence/reconnection, $>90^\circ$ radial $B_r$ reversal, and kinetic ion/electron heating partition).

---

## 1. Headline Answer

For outward-propagating, spherically polarized Alfvénic waves / switchbacks (SPAWs) losing energy flux $\Delta F_w$ across the inner heliosphere ($9.86\text{–}215\,R_\odot$), the partition between direct mechanical work by wave pressure on the radial flow ($f_{\rm work}$) and irreversible plasma heating ($f_{\rm heat} = 1 - f_{\rm work}$ in steady state) is governed quantitatively by two coupled calculations:

1. **Exact 1D WKB + SPAW wave-action partition & PSP/SolO observational envelopes** ([spaw_wkb_budget.py](file://spaw_wkb_budget.py), [fig1_spaw_wkb_regime_and_obs.png](file://fig1_spaw_wkb_regime_and_obs.png)):
   - For constant mean wind speed $u$, radial flux tube $A\propto r^2$, $v_A\propto r^{-1}$, and local wave-energy-density decay $\mathcal{E}_w \propto r^{-\alpha}$ ($\alpha \ge \alpha_{\rm WKB} \equiv \frac{3M_A+1}{M_A+1}$), the exact local mechanical-work fraction is
     $$f_{\rm work}(M_A, \alpha) = \frac{\tfrac{1}{2}\alpha M_A}{\alpha\!\left(\tfrac{3}{2}M_A + 1\right) - (3M_A + 1)}, \qquad f_{\rm heat} = 1 - f_{\rm work}.$$
   - Exact asymptotics: undamped WKB $\alpha=\alpha_{\rm WKB} \Rightarrow f_{\rm work}=1$; sub-Alfvénic ($M_A\ll 1$, $\alpha>1$) $\Rightarrow f_{\rm work}\simeq \frac{\alpha}{2(\alpha-1)}M_A\to 0$ (nearly all loss heats plasma: at $M_A=0.01,\alpha=4$, $f_{\rm heat}=99.34\%$); Alfvén point ($M_A=1$) $\Rightarrow f_{\rm work}=\frac{\alpha}{5\alpha-8}\to \frac{1}{5}$ as $\alpha\to\infty$ (`0.3333` at $\alpha=4$); super-Alfvénic ($M_A\gg 1$, $\alpha>2$) $\Rightarrow f_{\rm work}\to \frac{\alpha}{3\alpha-6}\to \frac{1}{3}$ as $\alpha\to\infty$ (`0.6601` at $M_A=100,\alpha=4$; **`f_heat` bounded above by $2/3$** in the super-Alfvénic WKB-flux regime with steady $\alpha\gg 1$, though radial acceleration $u'(r)>0$ or non-WKB reflection modifies this bound).
   - **Rivera et al. (2024, `arXiv:2409.00267`) fast stream** ($13.3\to 127.7\,R_\odot$, $N=10^5$ MC, physical constraint $\Delta W_{\rm wave}\ge W_{\rm wp}>0$, acceptance `77.2%`): **$f_{\rm work} = 0.399\,[0.256,\,0.656]$** (16–84th pct; 5–95th `[0.199, 0.850]`, mean `0.445`) and **$f_{\rm heat} = 0.601\,[0.344,\,0.744]$** (using printed uncertainty `2.7 W m^-2`; `2.9 W m^-2` yields `f_work = 0.388 [0.248, 0.651]`).
   - **Badman et al. (2026, `arXiv:2609.00318`) PCH-like stream** ($9.86\to 215\,R_\odot$, $M_{A0}=0.60$, $u_0=468^{+26}_{-41}$, $u_1=763\pm 11\text{ km s}^{-1}$, $U_W/U_{K,p}\approx 0.45$): radial wave-action ODE with power-law damping $\Gamma_0 \sim U[0.5,2.5]$ gives **$f_{\rm work}=0.398\,[0.328,\,0.521]$**, $f_{\rm heat}=0.602\,[0.479,\,0.672]$, $\Delta u_{\rm wave}=39.9\,[32.7,\,50.1]\text{ km s}^{-1}$ (out of $295\text{ km s}^{-1}$ total acceleration; `du_if_100% = 95.5 km s^-1`); exponential damping $L_d\sim U[20,100]\,R_\odot$ shifts damping outward into $M_A>1$, raising **$f_{\rm work}=0.669\,[0.566,\,0.727]$**, $\Delta u_{\rm wave}=63.4\,[53.8,\,71.6]\text{ km s}^{-1}$; Kolmogorov turbulent cascade (`C=0.5`) yields **`f_work = 0.409`** (at $E_{w0}/(\rho_0 u_0^2)=0.20$), **`0.437`** (at `0.1421`, Badman+2026 printed formula $U_W/U_{K,p}=0.45$), and **`0.498`** (at `0.07105`, exact $F_w/U_{K,p}=0.45$).
   - **Ding et al. (2026, `arXiv:2608.05091`) SPAW corrections:** using total $\delta B^2$ instead of transverse $\delta B_\perp^2$ in $p_w$ and $\mathbf{S}_w$ overestimates wave pressure/flux by **`+0.3%`, `+2.5%`, `+11.2%`, `+25.0%`** for uniform spherical-cap switchbacks with $\theta_{\max}=16.4^\circ, 43.5^\circ, 85.7^\circ, 120.0^\circ$ ($\delta B_{\perp,\rm rms}/B_0 = 0.20, 0.50, 0.80, 0.866$). A post-hoc Gosling-boost velocity shift $u_{\rm eff}=u+\mathcal{E}_w/(2\rho v_A)$ moves Badman `power_Ld=1.5` from `0.3895` to `0.3933` (`+0.39 pp` at $E_{w0}/(\rho_0 u_0^2)=0.20$; `+0.28 pp` at `0.1421`, `+0.14 pp` at `0.07105`).

2. **1D compressible resistive+viscous expanding-box MHD parametric decay (PDI)** ([ebm_pdi_mhd.py](file://ebm_pdi_mhd.py), [fig2_ebm_derby_and_timeseries.png](file://fig2_ebm_derby_and_timeseries.png), [fig3_ebm_partition_sweeps.png](file://fig3_ebm_partition_sweeps.png)):
   - Benchmarked against Derby (1978) Eq. (17) linear PDI peak growth rates to **`3.04%–4.04%`** (with finite viscosity/resistivity $\mu_v=\eta_{\rm res}=5\times 10^{-5}$, $N=256, M=10, \text{noise}=10^{-5}$ slightly below ideal).
   - Across our expanding baseline ($\eta_0=0.60, \beta_p=0.20, \tau_{\rm exp}\omega_0=80, a:1\to 2.50, \mu_v=\eta_{\rm res}=4\times 10^{-3}$), **$f_{\rm work}=0.481$**, **$f_{\rm heat}=0.480$** ($0.433$ perpendicular + $0.047$ parallel shock/acoustic), leaving **`0.039`** in undissolved compressive energy (`f_comp_path = 0.087`, i.e., `8.7%` of wave loss routes through the longitudinal ponderomotive-to-compressive channel, with `peak_rho_rms = 0.272`).
   - **Controlling knobs:** Expansion strongly shifts energy from compressive heating to mechanical work (**`noexp` → `τ=200` → `τ=80` → `τ=30`**: $f_{\rm work}$ `0.000 → 0.285 → 0.481 → 0.694`; $f_{\rm comp,path}$ `0.353 → 0.195 → 0.087 → 0.004`). Plasma $\beta_p$ suppresses PDI above $\beta_p \gtrsim 0.60$ (`f_comp,path`: `0.112` at $\beta_p=0.05$ to `0.000` at $\beta_p=1.00$). Breaking constant-$|B|$ (`linear` polarization, matched energy, $\mu_v=\eta_{\rm res}=8\times 10^{-3}$) boosts $f_{\rm comp,path}$ to `0.200` and $f_{\rm heat}$ to `0.796` (`f_work=0.159`), whereas non-monotone constant-$|B|$ arc polarization (`arc_sb`, $\phi=1.6\sin x$, $\mu_v=\eta_{\rm res}=8\times 10^{-3}$) suppresses PDI completely (`f_comp,path = 0.0005`, `peak_rho_rms = 0.022`).
   - **Dissipation sensitivity (crucial caveat):** At fixed expanding parameters ($\eta_0=0.6,\beta_p=0.2,\tau=80$), lowering $\mu_v=\eta_{\rm res}$ from `8e-3 → 4e-3 → 2e-3` shifts **$f_{\rm work}$ `0.366 → 0.481 → 0.536`**, **$f_{\rm heat}$ `0.633 → 0.480 → 0.383`**, and **$f_{\rm comp,path}$ `0.0019 → 0.0867 → 0.1887`** (`peak_rho_rms` `0.043 → 0.272 → 0.373`). Thus, **compressive modes carry a modest share (`~5–19%` of $\Delta \mathcal{E}_w$, up to `35%` without expansion or `20%` for linear $\delta|B|\neq 0$) at low $\beta_p \lesssim 0.3$ and low diffusivity**, while direct perpendicular dissipation dominates at high $\mu_v/\eta_{\rm res}$ or $\beta_p \gtrsim 0.6$.

---

## 2. Exact Analytical SPAW Wave-Action Partition & Benchmarks

### 2.1 Governing Equations & Exact Identity

For steady radial propagation of an equipartitioned, outward, transverse Alfvén wave packet ($\mathcal{E}_w = \frac{1}{2}\rho\delta v_\perp^2 + \frac{\delta B_\perp^2}{2\mu_0} = \frac{\delta B_\perp^2}{\mu_0}$) in a flux tube of cross-section $A(r)$ with conserved mass flux ($\rho u A = \text{const}$) and magnetic flux ($B_r A = \text{const}$, hence $v_A^2 A / u = \text{const}$), the Ding et al. (2026, `arXiv:2608.05091`) Eq. (7) and Appendix B (B2) wave pressure and Poynting flux use transverse $\delta B_\perp^2$ only:
$$p_w = \frac{\delta B_\perp^2}{2\mu_0} = \frac{1}{2}\mathcal{E}_w, \qquad \mathbf{S}_w = (u + v_A)\frac{\delta B_\perp^2}{\mu_0} = (u + v_A)\mathcal{E}_w,$$
and the total wave energy flux including advected wave kinetic energy ($\frac{1}{2}u\rho\delta v_\perp^2 = \frac{1}{2}u\mathcal{E}_w$) is
$$F_w = \left(\tfrac{3}{2}u + v_A\right)\mathcal{E}_w.$$
The damped wave-action equation in terms of $Y(r) \equiv A(r)\frac{(u+v_A)^2}{v_A}\mathcal{E}_w(r)$ is
$$\frac{dY}{dr} = -\frac{u+v_A}{v_A} A(r) Q_h(r),$$
where $Q_h(r)\ge 0$ is the volumetric heating rate. Eliminating $Y$ gives the exact local mechanical energy identity
$$-\frac{d(A F_w)}{dr} = -u A \frac{dp_w}{dr} + A Q_h(r) \equiv \dot{W}_w(r) + \dot{H}_w(r).$$
Checked numerically on an arbitrary accelerating super-exponential flux tube ($r: 2\,R_\odot\to 1\text{ au}$, $N_r=4000$, undamped $Q_h=0$), the maximum relative residual $|d(AF_w)/dr - u A dp_w/dr|/|u A dp_w/dr|$ is **`3.042e-6`** (second-order finite-difference truncation error).

### 2.2 Closed-Form Local Partition $f_{\rm work}(M_A,\alpha)$ & Asymptotics

Setting $u = \text{const}$, $A \propto r^2$, $v_A \propto r^{-1}$ (so $M_A = u/v_A \propto r$), and local decay $\mathcal{E}_w \propto r^{-\alpha}$ yields exact closed forms:
$$f_{\rm work}(M_A, \alpha) = \frac{\dot{W}_w}{\dot{W}_w + \dot{H}_w} = \frac{\tfrac{1}{2}\alpha M_A}{\alpha\!\left(\tfrac{3}{2}M_A + 1\right) - (3M_A + 1)}, \qquad f_{\rm heat}(M_A, \alpha) = \frac{\alpha(M_A + 1) - (3M_A + 1)}{\alpha\!\left(\tfrac{3}{2}M_A + 1\right) - (3M_A + 1)}.$$
Positivity of heating ($Q_h\ge 0$) requires $\alpha \ge \alpha_{\rm WKB}(M_A) = \frac{3M_A+1}{M_A+1}$ (spanning $1$ at $M_A\to 0$, $2$ at $M_A=1$, and $3$ at $M_A\to\infty$). Verification against centered finite differences across $\alpha\in\{1.5,2.5,3.5,4.0,5.0,10.0\}$ yields max absolute error **`4.83e-7` to `7.51e-6`**.

| Regime | Condition | Asymptotic Formula | Numerical Verification (`spaw_wkb_results.json`) |
|---|---|---|---|
| Undamped WKB | $\alpha = \frac{3M_A+1}{M_A+1}$ | $f_{\rm work} = 1,\; f_{\rm heat}=0$ | `1.000000000000004` ($M_A=0.1$), `1.000000` ($1.0$), `1.000000` ($10$) |
| Sub-Alfvénic | $M_A \ll 1,\; \alpha > 1$ | $f_{\rm work}\simeq \frac{\alpha}{2(\alpha-1)}M_A \to 0$ | $M_A=0.01,\alpha=4$: exact `0.006601` vs. asym. `0.006667` ($f_{\rm heat}=99.34\%$) |
| Alfvén point | $M_A = 1,\; \alpha \ge 2$ | $f_{\rm work} = \frac{\alpha}{5\alpha-8}\to \frac{1}{5}$ | $\alpha=4$: **`0.333333`**; $\alpha=1000$: **`0.200321`** |
| Super-Alfvénic | $M_A \gg 1,\; \alpha \ge 3$ | $f_{\rm work}\to \frac{\alpha}{3\alpha-6}\to \frac{1}{3}$ | $M_A=100,\alpha=4$: **`0.660066`**; $\alpha=1000$: **`0.331787`** ($f_{\rm heat}\to 2/3$) |

### 2.3 Observational Monte Carlo Envelopes & Damping-Law Sweeps

Empirical radial profiles $u(r) = u_0 + (u_1 - u_0)x^{0.7}$ with $x = \ln(r/r_0)/\ln(r_1/r_0)$ are integrated via `scipy.integrate.solve_ivp` (`RK45`, `rtol=1e-9, atol=1e-12*Y0`) using three damping laws: exponential $Q_h = (u+v_A)\mathcal{E}_w / L_d$ (`exp_Ld`, $L_d$ in $R_\odot$), power-law $Q_h = \Gamma_0 (u+v_A)\mathcal{E}_w / r$ (`power_Ld`), and Kolmogorov cascade $Q_h = C\rho \delta v^3 / \ell_\perp(r)$ with $\ell_\perp = 0.05\,r_0\sqrt{A/A_0}$ (`kolmogorov`).

**Table 1 — Observational Monte Carlo Envelopes (`spaw_wkb_results.json`):**

| Stream / Case | Observable / Prior | $f_{\rm work}$ Med [16–84th] (5–95th) | $f_{\rm heat}$ Med [16–84th] | Notes |
|---|---|---|---|---|
| Rivera+2024 fast ($13.3\to 127.7\,R_\odot$) | $W_{\rm wp}=1.88\pm 0.31$, $\Delta W_w=3.9\pm 2.7$ (`2.7` err; $\Delta W_w\ge W_{\rm wp}>0$) | **`0.399 [0.256, 0.656]`** (`[0.199, 0.850]`, mean `0.445`) | **`0.601 [0.344, 0.744]`** | Accept `77.2%`; unconstrained ($\Delta W_w>0.5$): `0.441 [0.267, 0.922]` |
| Rivera+2024 fast (`2.9` err variant) | $\Delta W_w=3.9\pm 2.9$, $\Delta W_w\ge W_{\rm wp}>0$ | `0.388 [0.248, 0.651]` (`[0.192, 0.846]`) | `0.612 [0.349, 0.752]` | Matches alternate printed uncertainty |
| Rivera+2024 thermal comparison | $W_{\rm wp}/(W_{\rm wp}+W_{\rm th})$, $W_{\rm th}=1.76\pm 0.25$ | `0.516 [0.461, 0.570]` (`[0.422, 0.604]`) | — | Wave work $\approx$ polytropic thermal work |
| Badman+2026 PCH ($9.86\to 215\,R_\odot$) | 400 ODE draws, $M_{A0}=0.60\pm 0.08$, $\Gamma_0\sim U[0.5,2.5]$ | **`0.398 [0.328, 0.521]`** (`[0.308, 0.596]`) | **`0.602 [0.479, 0.672]`** | $\Delta u_w = 39.9\,[32.7,\,50.1]\text{ km s}^{-1}$ (of $295\text{ km s}^{-1}$) |
| Badman+2026 PCH | 400 ODE draws, $L_d\sim U[20,100]\,R_\odot$ | **`0.669 [0.566, 0.727]`** (`[0.513, 0.743]`) | `0.331 [0.273, 0.434]` | $\Delta u_w = 63.4\,[53.8,\,71.6]\text{ km s}^{-1}$ ($\Delta u_{100\%}=95.5$) |
| Rivera+2025 Alfvénic slow | $(-\Delta W_w)/\Delta W_K$, $\Delta W_w=-0.91\pm 1.19$, $\Delta W_K=5.76\pm 2.77$ | — | — | Ratio med `0.153 [-0.047, 0.415]` (subdominant wave loss) |

*(Note: Rivera+2024's raw ratio `1.88/3.9 = 0.482` shifts down to median `0.399` under the physical constraint $\Delta W_w \ge W_{\rm wp}$ because the unphysical $f_{\rm work}>1$ tail is truncated.)*

**Table 2 — Deterministic Radial ODE Damping Sweeps (exact integral budget error `8.16e-5` to `1.58e-4`):**

| Stream | Mode & Parameter | $f_{\rm work}$ | $f_{\rm heat}$ | $f_{\rm lost}=\Delta(AF_w)/(AF_{w0})$ | Budget Err |
|---|---|---|---|---|---|
| Rivera+2024 | `power_Ld` `0.0 / 0.3 / 0.6 / 1.0` | `1.000 / 0.761 / 0.629 / 0.524` | `0.000 / 0.239 / 0.371 / 0.476` | `0.806 / 0.902 / 0.950 / 0.980` | `8.16e-5` (at `1.0`) |
| Rivera+2024 | `power_Ld` `1.5 / 2.0 / 3.0` | `0.446 / 0.397 / 0.340` | `0.554 / 0.603 / 0.660` | `0.993 / 0.998 / 1.000` | — |
| Badman+2026 | `wkb` (`0.0`) | `1.0001` | `0.0000` | `0.8880` | `1.28e-4` |
| Badman+2026 | `exp_Ld` `15 / 30 / 60 / 120` $R_\odot$ | `0.441 / 0.553 / 0.666 / 0.770` | `0.560 / 0.447 / 0.334 / 0.230` | `1.000 / 1.000 / 0.996 / 0.980` | `1.08–1.14e-4` |
| Badman+2026 | `power_Ld` `0.5 / 1.0 / 1.5 / 2.0 / 4.0` | `0.626 / 0.471 / 0.389 / 0.340 / 0.255` | `0.374 / 0.529 / 0.611 / 0.660 / 0.745` | `0.976 / 0.995 / 0.999 / 1.000 / 1.000` | `1.14–1.58e-4` |
| Badman+2026 | `kolmogorov` `C=0.5` ($E_{w0}/(\rho_0u_0^2)=0.20$)* | **`0.4091`** | **`0.5911`** | `0.9927` | `1.28e-4` |

*(The `0.0001` overshoot of `f_work` in `wkb` equals the trapezoidal quadrature truncation error `budget_rel_err = 1.28e-4` at $N_r=800$; see Section 4 for $N_r\to 3200$ convergence. \*Note on Badman+2026 `E_w0` normalization: `2609.00318` p. 12 prints $U_W/U_{K,p} = (\frac{3}{2} + \frac{1}{M_A})\delta v^2/u^2 \approx 0.45$ (`3.167` at $M_{A0}=0.60$), whereas our baseline JSON run `E_w0/(ρ_0 u_0^2)=0.20` ($\delta v/u_0=0.447$) gives `0.633` under Badman's printed formula (`+41%`) and `1.267` under exact $F_w/(\frac{1}{2}\rho u^3)$ (`2.8×`). Exact `E_w0` sensitivity for `kolmogorov C=0.5`: `f_work = 0.4091` (`0.20`), **`0.4370`** (`0.1421`, Badman printed formula $=0.45$), and **`0.4982`** (`0.07105`, exact $F_w/U_{K,p}=0.45$); corresponding `f_heat = 0.5911 / 0.5631 / 0.5019`.)*

**Ding+2026 transverse-only variance check (uniform spherical cap $\theta\in[0,\theta_{\max}]$):**
Because constant $|B|$ forces $\delta B_r = B_0(\cos\theta - \langle\cos\theta\rangle)$, $\langle\delta B_r^2\rangle/B_0^2 = (1-\cos\theta_{\max})^2/12$ and $\langle\delta B_\perp^2\rangle/B_0^2 = 1-(1+\cos\theta_{\max}+\cos^2\theta_{\max})/3$. Thus naive total $\delta B^2/\delta B_\perp^2 - 1$ equals:
- $\theta_{\max}=16.4^\circ$ ($\delta B_{\perp,\rm rms}/B_0=0.200$): **`+0.34%`**
- $\theta_{\max}=43.5^\circ$ ($0.500$): **`+2.52%`**
- $\theta_{\max}=85.7^\circ$ ($0.800$): **`+11.16%`**
- $\theta_{\max}=120.0^\circ$ ($0.866$, maximum $\delta B_{\perp,\rm rms}/B_0$ of uniform spherical cap; targets `1.0` and `1.3` clamp here, duplicating the final JSON entry): **`+24.99%`**

*(And Gosling-boost post-hoc diagnostic on `badman_pow15`, $u_{\rm eff}=u+\mathcal{E}_w/(2\rho v_A)$ applied inside $W_w$ and $F_w$ without re-integrating the background ODE: `f_work = 0.3895 → 0.3933` (`+0.39 pp`) at $E_{w0}/(\rho_0 u_0^2)=0.20$, `0.3895 → 0.3922` (`+0.28 pp`) at `0.1421`, and `0.3895 → 0.3909` (`+0.14 pp`) at `0.07105`.)*

---

## 3. 1D Compressible Expanding-Box MHD Parametric Decay (EBM PDI)

### 3.1 Model Formulation & Exact Comoving Energy Accounting

[ebm_pdi_mhd.py](file://ebm_pdi_mhd.py) solves the 1D compressible resistive+viscous pseudospectral MHD Expanding-Box Model (Grappin & Velli 1996) in dimensionless initial units ($\rho_0(0)=1, B_x(0)=1, v_{A0}(0)=1, k_0=1, \omega_0=1, \gamma=5/3$, periodic box of $M=4$ pump wavelengths, RK4 with $2/3$-rule dealiasing):
$$a(t) = 1 + \frac{t}{\tau_{\rm exp}}, \qquad h(t) = \frac{\dot{a}}{a} = \frac{1}{\tau_{\rm exp} a}, \qquad V(t) = a^2, \qquad B_x(t) = a^{-2}.$$
Dynamic viscosity scales as $\mu_t = \mu_v / a^2$, so the background kinematic viscosity $\nu_0 = \mu_t / \rho_0 = (\mu_v / a^2) / a^{-2} = \mu_v$ stays **constant** (preventing the viscous Reynolds number from collapsing by $a^2$), and resistivity $\eta_{\rm res}$ is likewise held constant in comoving radial coordinates (so magnetic Prandtl number $\mathrm{Pm} = \nu_0 / \eta_{\rm res} = \mu_v / \eta_{\rm res} = 1.0$ stays constant; note that the radial viscous/resistive decay rate $\nu_0 k_x^2 = \eta_{\rm res} k_x^2$ stays constant while $v_A \propto a^{-1}$ drops, so the Alfvénic Lundquist number $S \propto a^{-1}$ decreases slightly over $a:1\to 2.5$).

The exact comoving-volume wave-energy partition tracked in-situ at every RK4 substep is:
$$\Delta(V\mathcal{E}_w) = W_{{\rm exp},\perp} + W_{{\rm wp}\to x} + Q_\perp, \qquad W_{{\rm wp}\to x} = \Delta(V E_{kx}) + W_{{\rm comp}\to{\rm th}} + Q_\parallel,$$
where $W_{{\rm exp},\perp}=\int V h \langle\rho v_\perp^2\rangle\,dt$ (exact mechanical work transferring transverse wave energy to the expanding mean flow; recovers $V\mathcal{E}_w\propto a^{-1}$ and $f_{\rm work}=1$ for an ideal undamped equipartitioned Alfvén wave, matching the super-Alfvénic WKB scaling), $W_{{\rm wp}\to x} = \int V\langle -v_x \partial_x(\frac{1}{2}B_\perp^2)\rangle\,dt$ (ponderomotive-to-longitudinal/compressive energy path), $W_{{\rm comp}\to{\rm th}} = \int V\langle -p\partial_x v_x\rangle\,dt$ (reversible compressional $p\,dV$ work), $Q_\perp = \int V\langle \mu_t |\partial_x\mathbf{v}_\perp|^2 + \eta_{\rm res}|\partial_x\mathbf{B}_\perp|^2\rangle\,dt$, and $Q_\parallel = \int V\langle \frac{4}{3}\mu_t(\partial_x v_x)^2\rangle\,dt$. We report:
$$f_{\rm work} = \frac{W_{{\rm exp},\perp}}{\Delta(V\mathcal{E}_w)}, \quad f_{\rm heat} = \frac{Q_\perp + Q_\parallel}{\Delta(V\mathcal{E}_w)}, \quad f_{\rm comp,path} = \frac{W_{{\rm wp}\to x}}{\Delta(V\mathcal{E}_w)},$$
with the undissolved compressive remainder $1 - f_{\rm work} - f_{\rm heat} = [\Delta(V E_{kx}) + W_{{\rm comp}\to{\rm th}}]/\Delta(V\mathcal{E}_w)$ shown as purple bars in [fig3_ebm_partition_sweeps.png](file://fig3_ebm_partition_sweeps.png).

### 3.2 Derby (1978) Linear PDI Benchmark

The exact 6×6 linearized 1D ideal MHD eigenmatrix in `ebm_pdi_mhd.py` matches Derby (1978, *ApJ* 224, 1013) Eq. (17) polynomial residual to machine precision. Non-expanding EBM runs ($\mu_v=\eta_{\rm res}=5\times 10^{-5}$, $N=256, M=10, \text{noise\_amp}=10^{-5}$, broadband density seed covering $K\in(0,2.5]$) reproduce analytical peak growth rates within **`3.0%–4.0%`** (slight downward offset from finite $\mu_v,\eta_{\rm res}$ and $K_{\rm snap}$ grid quantization):

| $\eta_0$ | $\beta_p$ | $K_{\rm peak}$ | $K_{\rm snap}$ | $\gamma_{\rm exact}$ | $\gamma_{\rm snap}$ | $\gamma_{\rm MHD}$ | Rel. Err | Max $E_{\rm tot}$ Err |
|---|---|---|---|---|---|---|---|---|
| `0.30` | `0.10` | `1.645` | `1.60` | `0.17251` | `0.17043` | `0.16516` | **`3.09%`** | `1.07e-7` |
| `0.50` | `0.20` | `1.575` | `1.60` | `0.20037` | `0.19975` | `0.19169` | **`4.04%`** | `8.71e-7` |
| `0.50` | `0.50` | `1.325` | `1.30` | `0.11453` | `0.11326` | `0.10983` | **`3.04%`** | `1.08e-7` |

### 3.3 Full EBM Parameter Sweeps ($N=512, M=4, \Delta t=0.015, t_{\rm end}=120$)

Every run's exact $\mu_v=\eta_{\rm res}$ value is disclosed below (higher diffusivity `6e-3` or `8e-3` was used where low $\beta_p$, large $\eta_0$, linear steepening, or counter-propagating shocks caused Gibbs undershoot at `4e-3`):

| Run | $\mu_v=\eta_{\rm res}$ | $a_{\rm end}$ | $\Delta\mathcal{E}_w/\mathcal{E}_{w0}$ | $f_{\rm work}$ | $f_{\rm heat}$ ($Q_\perp / Q_\parallel$) | $f_{\rm comp,path}$ | pk $\delta\rho/\rho$ | pk $\delta|B|/|B|$ | $\sigma_{c,\rm end}$ | Max $E_{\rm tot}$ Err |
|---|---|---|---|---|---|---|---|---|---|---|
| `beta_0.05_eta0.6_tau80` | `0.006` | `2.50` | `0.922` | `0.3914` | `0.5560` (`0.4965 / 0.0596`) | `0.1122` | `0.3781` | `0.0801` | `-0.242` | `3.98e-5` |
| `beta_0.15_eta0.6_tau80` | `0.006` | `2.50` | `0.909` | `0.4150` | `0.5647` (`0.5402 / 0.0245`) | `0.0448` | `0.2236` | `0.0569` | `+0.525` | `3.13e-6` |
| `beta_0.30_eta0.6_tau80` | `0.004` | `2.50` | `0.873` | `0.5009` | `0.4830` (`0.4718 / 0.0113`) | `0.0273` | `0.1455` | `0.0613` | `+0.843` | `5.18e-6` |
| `beta_0.60_eta0.6_tau80` | `0.004` | `2.50` | `0.847` | `0.5220` | `0.4778` (`0.4778 / 0.0001`) | `0.0002` | `0.0185` | `0.0086` | `+0.999` | `5.73e-10` |
| `beta_1.00_eta0.6_tau80` | `0.004` | `2.50` | `0.847` | `0.5222` | `0.4778` (`0.4778 / 0.0000`) | `0.0000` | `0.0042` | `0.0019` | `+1.000` | `4.18e-10` |
| `eta_0.30_beta0.2_tau80` | `0.004` | `2.50` | `0.847` | `0.5221` | `0.4777` (`0.4776 / 0.0001`) | `0.0003` | `0.0156` | `0.0017` | `+0.999` | `4.84e-10` |
| `eta_0.60_beta0.2_tau80` *(base)* | `0.004` | `2.50` | `0.870` | **`0.4809`** | **`0.4798`** (`0.4326 / 0.0472`) | **`0.0867`** | `0.2719` | `0.0776` | `+0.309` | `1.17e-4` |
| `eta_1.00_beta0.2_tau80` | `0.006` | `2.50` | `0.909` | `0.4100` | `0.5599` (`0.5432 / 0.0166`) | `0.0468` | `0.2506` | `0.1262` | `+0.351` | `3.46e-5` |
| `eta_1.40_beta0.2_tau80` | `0.006` | `2.50` | `0.909` | `0.4048` | `0.5521` (`0.5397 / 0.0124`) | `0.0556` | `0.3034` | `0.2021` | `+0.173` | `8.38e-5` |
| `exp_noexp_eta0.6_beta0.2` | `0.004` | `1.00` | `0.707` | `0.0000` | `0.9063` (`0.6489 / 0.2574`) | **`0.3528`** | `0.3228` | `0.0510` | `-0.549` | `1.00e-3` |
| `exp_tau200_eta0.6_beta0.2` | `0.004` | `1.60` | `0.809` | `0.2851` | `0.6476` (`0.5212 / 0.1264`) | `0.1945` | `0.3052` | `0.0612` | `-0.162` | `5.33e-4` |
| `exp_tau30_eta0.6_beta0.2` | `0.004` | `5.00` | `0.925` | `0.6935` | `0.3032` (`0.3021 / 0.0010`) | `0.0043` | `0.1278` | `0.0510` | `+0.949` | `1.00e-9` |
| `pol_linear_pure_out` | `0.008` | `2.50` | `0.995` | `0.1590` | `0.7961` (`0.6402 / 0.1559`) | **`0.2003`** | `0.3118` | `0.0947` | `-0.559` | `2.64e-4` |
| `pol_arc_sb_pure_out` | `0.008` | `2.50` | `0.850` | `0.3738` | `0.6261` (`0.6257 / 0.0003`) | `0.0005` | `0.0222` | `0.0067` | `+0.751`* | `2.69e-9` |
| `ch_partial_in0.5` ($\sigma_{c0}=0.60$) | `0.008` | `2.50` | `0.938` | `0.3432` | `0.6276` (`0.5876 / 0.0400`) | `0.0692` | `0.5920` | `0.0754` | `-0.265` | `8.60e-6` |
| `ch_balanced_in1.0` ($\sigma_{c0}=0.00$) | `0.008` | `2.50` | `0.937` | `0.3391` | `0.6280` (`0.5756 / 0.0525`) | `0.0853` | `0.6976` | `0.0947` | `+0.011` | `5.64e-5` |

**Key notes on cross-run comparisons:**
- Both `ch_partial_in0.5` and `ch_balanced_in1.0` normalize the outward and inward waves to **matched total initial wave energy** ($\eta_{\rm out}^2 + \eta_{\rm in}^2 = \eta_0^2 = 0.36$), and `pol_linear_pure_out` uses $B_y=\sqrt{2}\eta_0\cos x$ for matched magnetic energy.
- `pol_linear`, `pol_arc_sb`, `ch_partial`, and `ch_balanced` used $\mu_v=\eta_{\rm res}=0.008$, so their direct baseline comparison is **`diss_8e-3`** (circular, `f_work=0.3655, f_heat=0.6334, f_comp,path=0.0019`, Section 4), *not* `eta_0.60` at `0.004`. Compared directly at `0.008`, `pol_linear` raises $f_{\rm comp,path}$ by **100×** (`0.0019 → 0.2003`) via magnetic-pressure steepening; `ch_partial` and `ch_balanced` generate huge colliding-wave density spikes (`0.592, 0.698`) and raise $f_{\rm comp,path}$ **36×–44×** (`0.0692, 0.0853`) while keeping $f_{\rm heat}\approx 0.628$.
- *\*`pol_arc_sb_pure_out` $\sigma_{c,\rm end}=+0.751$:* with `f_comp,path = 0.0005`, PDI is absent; $\sigma_c$ drops smoothly (`1.000 → 0.926 → 0.751`) because $\phi(x)=1.6\sin x$ contains a non-zero $k=0$ DC component $\langle B_y\rangle / \eta_0 = J_0(1.6) = 0.455$ (`20.7%` of initial energy). With $k v_A = 0$, expansion produces no Lorentz restoring force on the DC mode: $V E_{b,0}=\frac{1}{2}\eta_0^2 J_0^2$ stays constant while $V E_{k,0}=\frac{1}{2}\eta_0^2 J_0^2 / a^2$ decays as $a^{-2}$ (so the DC mode alone has $\sigma_{c,0}(a=2.5)=2a^{-1}/(1+a^{-2})=0.690$), and as the $k\ge 1$ harmonics damp out ($e^{-2\eta k^2 t}$), the analytical estimate gives $V\mathcal{E}_w(120)\approx 0.0570$ (measured `0.0541`) and $\sigma_c(120)\approx 0.764$ (measured `0.751`).
- For smooth non-shock runs (`beta_0.60`, `beta_1.00`, `eta_0.30`, `exp_tau30`, `pol_arc_sb`, `diss_8e-3`), total energy conservation holds to **`4.2e-10`–`2.7e-9`**. For the sharpest shock run (`exp_noexp`), `max_E_tot_err_rel = 1.00e-3` (wave budget error `1.15e-3`, compressive budget error `3.15e-4`), improving sharply with resolution (below).

---

## 4. Numerical Convergence (+1 Refinement Beyond Headline)

See [fig4_convergence_PC008990.png](file://fig4_convergence_PC008990.png).

**Part 1 — Radial SPAW ODE (`badman_exp30`):**

| $N_r$ | $f_{\rm work}$ | $f_{\rm heat}$ | Budget Rel. Err |
|---|---|---|---|
| `200` | `0.553367` | `0.447334` | `7.01e-4` |
| `400` | `0.552943` | `0.447308` | `2.51e-4` |
| `800` *(headline)* | `0.552808` | `0.447301` | `1.09e-4` |
| `1600` | `0.552756` | `0.447300` | `5.53e-5` |
| `3200` *(+2× refinements)* | `0.552732` | `0.447299` | `3.10e-5` |

Headline $N_r=800$ agrees with $N_r=3200$ to **`0.014%`** on $f_{\rm work}$ and **`0.0005%`** on $f_{\rm heat}$.

**Part 2 — EBM PDI (`eta_0=0.60, beta_p=0.20, tau_exp=80, t_end=120`):**

| Label | $N$ | $M$ | $\Delta t$ | $\mu_v=\eta_{\rm res}$ | $f_{\rm work}$ | $f_{\rm heat}$ | $f_{\rm comp,path}$ | pk $\delta\rho/\rho$ | Max $E_{\rm tot}$ Err |
|---|---|---|---|---|---|---|---|---|---|
| `N_256` | `256` | `4` | `0.015` | `0.004` | `0.480757` | `0.480389` | `0.087664` | `0.273608` | `4.97e-4` |
| `N_512_base` *(headline)* | `512` | `4` | `0.015` | `0.004` | **`0.480888`** | **`0.479815`** | **`0.086715`** | **`0.271881`** | `1.17e-4` |
| `N_1024_fine` *(+1 refine)* | `1024` | `4` | `0.008` | `0.004` | **`0.480878`** | **`0.479719`** | **`0.086682`** | **`0.271867`** | **`3.91e-6`** |
| `dt_0.008` | `512` | `4` | `0.008` | `0.004` | `0.480887` | `0.479824` | `0.086713` | `0.271880` | `1.17e-4` |
| `box_M8` | `1024` | `8` | `0.015` | `0.004` | `0.470721` | `0.480935` | `0.098932` | `0.243186` | `1.31e-4` |
| `diss_8e-3` | `512` | `4` | `0.015` | `0.008` | `0.365506` | `0.633358` | `0.001947` | `0.043292` | `8.91e-10` |
| `diss_2e-3` *(+1 refine)* | `1024` | `4` | `0.010` | `0.002` | `0.536112` | `0.382798` | `0.188733` | `0.373181` | `9.33e-4` |

Spatial refinement $512\to 1024$ shifts $f_{\rm work}$ by **`0.002%`**, $f_{\rm heat}$ by **`0.020%`**, and $f_{\rm comp,path}$ by **`0.038%`**, while cutting total energy error **30×** (`1.17e-4 → 3.91e-6`). Time-step halving agrees to **`<0.002%`**. Doubling the periodic box ($M=4\to 8$) shifts `f_work` by `-1.0 pp` and `f_comp,path` by `+1.2 pp` because denser sub-harmonic acoustic modes near $K_{\rm peak}$ alter nonlinear saturation.

---

## 5. Weakest Steps & Scope Limits (Why `partial`)

1. **Finite-Reynolds-number diffusivity sensitivity in 1D EBM:** Unlike solar-wind plasmas ($\mathrm{Re}, S \gg 10^6$), Laplacian $\mu_v=\eta_{\rm res}=2\text{–}8\times 10^{-3}$ causes direct viscous+Ohmic damping of the pump to compete strongly with PDI and expansion (`diss_8e-3 → 2e-3` moves $f_{\rm comp,path}$ `0.0019 → 0.189` and $f_{\rm heat}$ `0.633 → 0.383`). Also, constant comoving $\eta_{\rm res}$ and $\nu_0=\mu_v$ imply Lundquist number $S\propto a^{-1}$ during expansion, and `pol_arc_sb`'s $k=0$ DC component ($J_0(1.6)=0.455$) undergoes magnetic-dominated expansion imbalance ($\sigma_c\to 0.751$) distinct from PDI reflection.
2. **1D radial geometry & missing $>90^\circ$ $B_r$ reversal:** Our 1D EBM enforces constant mean $B_x(t)=a^{-2}$ without transverse wavevector $k_\perp$ cascade, 3D anisotropic critical-balance turbulence, magnetic reconnection at switchback boundaries, or true $>90^\circ$ magnetic reversals. Therefore, these numbers bound the **1D WKB/SPAW + radial PDI** channel, not the full 3D switchback cascade.
3. **Prescribed radial wind/damping in Part 1:** The SPAW ODE uses an empirical smooth $u(r)$ rather than solving the self-consistent coupled solar-wind momentum + proton/electron energy equations across the sonic/Alfvén points, and the damping law (`exp_Ld` vs `power_Ld` vs `kolmogorov`) creates the largest uncertainty in Badman+2026 (`f_work`: `0.398` vs `0.669`). The Gosling-boost test (`+0.39 pp`) is applied post-hoc without re-integrating $Y(r)$.
4. **Fluid MHD only (no kinetic dissipation):** Single-fluid polytropic MHD ($\gamma=5/3$) does not partition $f_{\rm heat}$ into protons vs. electrons vs. alphas, nor include ion-cyclotron resonance, Landau damping, or proton temperature anisotropy ($T_\perp/T_\parallel$).

---

## 6. Reproduction Command & File Inventory

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u submission/PC-008990/spaw_wkb_budget.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u submission/PC-008990/ebm_pdi_mhd.py
python3 submission/PC-008990/make_figures.py
```

- [spaw_wkb_budget.py](file://spaw_wkb_budget.py) → [spaw_wkb_results.json](file://data/spaw_wkb_results.json) (`165 KB`, `10.5 s` runtime)
- [ebm_pdi_mhd.py](file://ebm_pdi_mhd.py) → [ebm_pdi_results.json](file://data/ebm_pdi_results.json) (`1.31 MB`, `640.2 s` runtime, 2 CPU threads)
- [make_figures.py](file://make_figures.py) → [fig1_spaw_wkb_regime_and_obs.png](file://fig1_spaw_wkb_regime_and_obs.png), [fig2_ebm_derby_and_timeseries.png](file://fig2_ebm_derby_and_timeseries.png), [fig3_ebm_partition_sweeps.png](file://fig3_ebm_partition_sweeps.png), [fig4_convergence_PC008990.png](file://fig4_convergence_PC008990.png)

---

## 7. References (Opened Primary Sources Only)

1. **Rivera, Y. J. et al. (2024)**, *Science* 385, 962–966, [`arXiv:2409.00267`](https://arxiv.org/html/2409.00267) — PSP–SolO fast-stream conjunction (`13.3→127.7 R_sun`), $W_{\rm wp}=1.88\pm 0.31$, $W_{\rm th}=1.76\pm 0.25$, $\Delta W_{\rm wave}=3.9\pm 2.7$ (`2.9` variant) $\text{W m}^{-2}$.
2. **Rivera, Y. J. et al. (2025)**, [`arXiv:2501.02163`](https://arxiv.org/html/2501.02163) — PSP–SolO Alfvénic slow vs. slow wind budgets ($\Delta W_K=5.76\pm 2.77$, $\Delta W_{\rm wave}=-0.91\pm 1.19\text{ W m}^{-2}$).
3. **Ding, T. et al. (2026)**, *ApJL* 1011, L66, [`arXiv:2608.05091`](https://arxiv.org/html/2608.05091) — SPAW momentum equation (Eq. 7) & Poynting flux (App. B, Eq. B2) using transverse $\delta B_\perp^2$ only; Gosling boost $\langle v_r - v_0\rangle$.
4. **Badman, S. T. et al. (2026)**, [`arXiv:2609.00318`](https://arxiv.org/pdf/2609.00318) — March 2025 PCH-like stream (`9.86 R_sun` → 1 au: $M_A\sim 0.6$, $u_0=468^{+26}_{-41}$, $u_1=763\pm 11\text{ km s}^{-1}$, $U_W/U_{K,p}\approx 0.45$).
5. **Mallet, A. et al. (2026)**, ISSI review, [`arXiv:2607.02709`](https://arxiv.org/html/2607.02709) — Wave-action conservation framework and species-heating context.
6. **Classic theoretical foundations cited for standard equations:** Derby, N. F. (1978), *ApJ* 224, 1013 (Eq. 17 PDI dispersion polynomial); Goldstein, M. L. (1978), *ApJ* 219, 700; Grappin, R. & Velli, M. (1996), *JGR* 101, 425 (1D expanding-box MHD formulation).

*(Note: Marriott & Tenerani 2026, DOI `10.1063/5.0343451`, is paywalled with no open copy located; excluded from all quantitative comparisons.)*
