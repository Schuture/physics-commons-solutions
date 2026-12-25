# Superfluidity of a Thermalized Dye-Microcavity Photon Bose–Einstein Condensate

**Problem ID:** PC-000889  
**Verdict:** `result` (theory showing all four candidate superfluid signatures are absent for realistic thermalized dye-microcavity parameters, together with the exact phase diagram, stability bounds, and threshold conditions where superfluidity would emerge)

---

## 1. Executive Summary

We formulate and solve the coupled mean-field theory of a homogeneous two-dimensional (2D) thermalized dye-microcavity photon Bose–Einstein condensate (BEC) incorporating all four physical ingredients omitted from earlier studies:

1. **Spatially nonlocal and temporally retarded thermo-optic interaction**, modeled across three thermal boundary geometries: (i) 2D Yukawa/exponential diffusion (mirror-limited $\tau_{\mathrm{th}} \sim 0.1\,\mathrm{s}$, $\ell_{\mathrm{th}} \approx 95.7\,\mu\mathrm{m}$; Stein, Vewinger & Pelster, arXiv:1906.06214), (ii) 3D isothermal Dirichlet mirrors ($\tau_{\mathrm{th},1} = L_0^2/(\pi^2 D_{\mathrm{th}}) \approx 2.12\text{–}4.58\,\mu\mathrm{s}$, $\ell_{\mathrm{th},1} = L_0/\pi \approx 0.44\text{–}0.64\,\mu\mathrm{m}$; exact static $k=0$ time $G_0(0)/D_{\mathrm{th}} = 1.77\text{–}3.81\,\mu\mathrm{s}$; Alaeian et al., arXiv:1710.01706, corrected for an omitted thermal diffusivity $D_{\mathrm{th}}$), and (iii) an exact 3D dye-slab plus semi-infinite fused-silica substrate Fourier–Laplace kernel ($\tau_{\mathrm{glass,eff}} \approx 452\text{–}489\,\mu\mathrm{s}$ at effective mirror cutoff $L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$).
2. **Dynamic dye-molecule reservoir exchange** (stimulated emission/absorption balance, spontaneous decay $\Gamma_\downarrow$, pumping $R_{\mathrm{pump}}$, optional reservoir blueshift $g_R$ and excited-molecule heating $b_R$), anchored directly to the Bonn cavity parameters measured in Erglis et al. (arXiv:2502.14986; *Phys. Rev. Lett.* **135**, 033603, 2025).
3. **Cavity mirror loss $\kappa$** ($\kappa \approx 3.33\text{–}7.40\,\mathrm{GHz}$).
4. **Kennard–Stepanov frequency-selective thermalization damping** $\eta_{\mathrm{KS}} = \hbar \Gamma_{\mathrm{abs}}/(2 k_{\mathrm{B}} T)$ ($\approx 2.55\times 10^{-4}$ at $\lambda_c = 583\,\mathrm{nm}$, Busley et al., arXiv:2112.12787; $\approx 2.70\times 10^{-2}$ at $\lambda_c = 570\,\mathrm{nm}$, Erglis et al., arXiv:2502.14986), plus a direct Kerr contact baseline ($\tilde{g}_K = 10^{-8}$, Stein & Pelster, arXiv:2109.11211).

**Main conclusions (all numbers reproduced by the scripts in this folder):**

- **Exact unconditional instability without damping:** For a purely defocusing ($\mu_T > 0$) retarded thermo-optic BEC with zero loss and zero thermalization damping ($\kappa = \eta_{\mathrm{KS}} = 0$), the Routh–Hurwitz margin of the exact cubic dispersion is $a_2 a_1 - a_0 = -2\gamma_0 \epsilon_k \mu_T < 0$ for *every* $k > 0$, *every* $\mu_T > 0$, and *every* instantaneous Kerr interaction $\mu_K \ge 0$. Adding fast-reservoir/cavity damping $\Gamma_{\mathrm{eff}} = \Gamma_c \kappa / \gamma_R$ stabilizes the uniform condensate (for $\ell_{\mathrm{th}} = 0, \mu_K = 0$) if and only if
  $$\mu_T < \Gamma_{\mathrm{eff}} \sqrt{1 + \frac{\Gamma_{\mathrm{eff}}}{\gamma_0}}, \qquad \gamma_0 = \tau_{\mathrm{th}}^{-1}.$$
- **Resolution of the discrepancy with Alaeian et al. (arXiv:1710.01706):** In `ThermoOptic-NJP_Revised.tex` **Eq. (18)** (`\label{delayed, non-local dispersion}`), the retarded 3D Dirichlet Green's function writes $(n\pi/L)^2 - i\Omega$ instead of $(n\pi/L)^2 - i\Omega / D_{\mathrm{th}}$, omitting the methanol thermal diffusivity $D_{\mathrm{th}} = \kappa_{\mathrm{th}}/C_v = 8.842\times 10^{-8}\,\mathrm{m}^2/\mathrm{s}$ (a factor $1/D_{\mathrm{th}} = 1.131\times 10^7\,\mathrm{s/m}^2$). Restoring $D_{\mathrm{th}}$ suppresses the dynamic thermo-optic kernel at $k = 10^5\,\mathrm{m}^{-1}$ by a factor of $3.62\times 10^{-6}$ (instead of $0.9990$), eliminates the linear sound branch across all cavity-accessible wavevectors ($k \gg k_{\mathrm{ret}} = 0.292\,\mathrm{m}^{-1}$, $\lambda_{\mathrm{ret}} = 21.6\,\mathrm{m}$), and yields dynamical instability ($\max_{k \ge k_{\mathrm{box}}} \mathrm{Im}\,\omega = +2.60\times 10^5\,\mathrm{s}^{-1}$). *(We also note that Eq. (15), `\label{non-local dispersion1}`, writes $(2\hbar\omega)^2$ instead of $2(\hbar\omega)^2$ and omits $\hbar^2$ on $k^2/(2m_{\mathrm{ph}})$.)*
- **Absence of propagating Bogoliubov sound (and exact retarded-sound threshold):** Across every realistic parameter set tested—Busley et al. (2022) ($\tilde{g} \le 10^{-6}$, $n_0 = 10$ and $1000\,\mu\mathrm{m}^{-2}$), Stein et al. (2019) ($\tilde{g} = 10^{-4}$, $n_0 = 100\,\mu\mathrm{m}^{-2}$), Klaers et al. (2010) upper bound ($\tilde{g} = 7\times 10^{-4}$, $n_0 = 500\,\mu\mathrm{m}^{-2}$), Erglis et al. (2025) (pulsed and hypothetical CW+Dirichlet), Alaeian et al. (2017) (corrected), and Kerr-only ($\tilde{g}_K = 10^{-8}$)—the maximum quality factor of any interaction-shifted acoustic mode inside the box ($k \ge k_{\min} = \pi/L_{\mathrm{box}}$) is **strictly zero** (`max_Q_sound_box = 0`). At Bonn cavity loss and reservoir ratios ($\kappa = 3.33\,\mathrm{GHz}$, $\Gamma_{\mathrm{eff}} = 1.54\,\mathrm{GHz}$ borrowed from Erglis 2025, $\eta_{\mathrm{KS}} = 2.55\times 10^{-4}$, trap cutoff $k_0 = 2.9\,\mu\mathrm{m}^{-1}$), unambiguous stable retarded Bogoliubov sound requires **both**:
  1. $\tilde{g}_T n_0 \gtrsim (1.4\text{–}1.6)\times 10^{-3}\,\mu\mathrm{m}^{-2}$ ($\mu_T/\kappa \gtrsim 5.7\text{–}6.4$, i.e. $\tilde{g}_T \gtrsim 1.5\times 10^{-4}$ at $n_0 = 10\,\mu\mathrm{m}^{-2}$, or $\tilde{g}_T \gtrsim 1.5\times 10^{-5}$ at $n_0 = 100\,\mu\mathrm{m}^{-2}$, insensitive to $Q_{\min} \in [0.5, 5]$; lowering $\Gamma_{\mathrm{eff}}$ from $1.54$ to $0.18\,\mathrm{GHz}$ yields the identical threshold $\tilde{g}_{\min}^{\mathrm{inst}} = 1.413\times 10^{-5}$ at $n_0 = 100\,\mu\mathrm{m}^{-2}$, $\mu_T/\kappa = 5.69$ on the finer $10^{-4.85}$ grid, while worsening retarded instability), **and**
  2. $\omega_{\mathrm{th}}/\kappa \gtrsim 3.16\times 10^4$, i.e. **$\tau_{\mathrm{th}} \lesssim 9.50\,\mathrm{fs}$**—**8 to 13 orders of magnitude faster** than realistic dye-microcavity thermal relaxation ($\tau_{\mathrm{th}} = 2.1\,\mu\mathrm{s}$ to $0.1\,\mathrm{s}$). This arises from the $\tau_{\mathrm{th}}$-independent diffusivity ratio $2 m D_{\mathrm{th}}/\hbar = 1.37\times 10^{-8} \ll 1$: thermal diffusion cannot damp out the retarded lag pole at $\epsilon_k \sim \tau_{\mathrm{th}}^{-1}$, so whenever $\mu_T > \Gamma_{\mathrm{eff}}$ the entire intermediate regime $10^{-14}\,\mathrm{s} \lesssim \tau_{\mathrm{th}} \lesssim 10^{-5}\,\mathrm{s}$ is dynamically unstable (and even right at the boundary $\tau_{\mathrm{th}} = 9.50\,\mathrm{fs}, \tilde{g}_T = 1.47\times 10^{-5}, n_0 = 100\,\mu\mathrm{m}^{-2}$, stabilization relies on $\eta_{\mathrm{KS}} = 2.55\times 10^{-4}$: without $\eta_{\mathrm{KS}}$, $\max_{k\ge k_{\mathrm{box}}}\mathrm{Im}\,\omega = +8.21\times 10^9\,\mathrm{s}^{-1}$ vs $-6.08\times 10^6\,\mathrm{s}^{-1}$ with $\eta_{\mathrm{KS}}$).
- **Absence of Landau-suppressed drag in Protocol I (moving defect in stationary BEC) and discovery of negative thermal-wake anti-drag:** Because the solvent sits at rest in the lab frame, a defect moving at velocity $\mathbf{v}$ drives the heat field at frequency $\omega_{\mathrm{lab}} = \mathbf{k}\cdot\mathbf{v}$. For all dynamically stable realistic sets, at low velocity $v \sim v_{\mathrm{th}} = \ell_{\mathrm{th}}/\tau_{\mathrm{th}} \sim 10^{-3}\text{–}0.2\,\mathrm{m/s}$, the lagging *cooler* refractive-index well behind a repulsive obstacle refills with photons and **pushes the obstacle forward**, producing a giant **negative drag (anti-drag/thrust)**: $F_{\mathrm{drag}}/F_{\mathrm{ideal}} = -4.45\times 10^6$ (Busley $\tau=0.1\,\mathrm{s}$), $-1.31\times 10^3$ (Busley Dirichlet), and $-1.10\times 10^7$ (Stein 2019) at $v = 10^{-5}\,\mathrm{m/s}$ (reversing sign to positive reservoir-dominated drag near $v \sim 5\,\mathrm{m/s}$). Across the subsonic acoustic window ($v = 0.5 c_s \sim 2\times 10^4\text{–}7\times 10^5\,\mathrm{m/s}$), $F_{\mathrm{drag}}/F_{g=0,\mathrm{diss}} = 1.000$ (box-restricted) and $1.092\text{–}1.472$ (bulk) for Busley 2022 and Stein 2019—**no superfluid drag suppression exists**. The negative anti-drag sign and magnitude are independently confirmed by full nonlinear 1D and 2D split-step Fourier PDE simulations (agreeing to $0.1\%\text{–}2\%$ with linear response).
- **Protocol II (static defect in hypothetical uniform flow $\mathbf{v}_0$, $\omega_{\mathrm{lab}} = 0$):** This separates the thermalized dye BEC sharply from coherently driven oil cavities (Keijsers et al., arXiv:2012.13463; *Phys. Rev. Res.* **6**, 023266, 2024). In a lab-frame steady flow, $\partial_t \Delta T = 0$ removes thermal retardation from the static susceptibility, so static screening sees $g_{\mathrm{eff}}(k, 0)$. Nevertheless, for all realistic pulsed parameters—Busley 2022 ($\tau = 0.1\,\mathrm{s}$ and Dirichlet), Stein 2019, and Klaers 2010—at Mach $M = 0.5$, the Rayleigh-ring backscattering ratio remains unsuppressed: $R_{\mathrm{bs,ring}} = 0.951\text{–}1.017$ (and $0.978\text{–}1.000$ under `glass3d` at fixed heating rate $B_{\mathrm{2D}}$, or $0.952\text{–}0.979$ at fixed $\tilde{g}(0)$). Under **fixed physical heating rate $B_{\mathrm{2D}}$**, replacing ideal isothermal Dirichlet mirrors with more insulating fused-silica substrates (`glass3d`, $L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$) increases $\tau_{\mathrm{eff}}$ by $235\text{–}255\times$ and raises the effective interaction at $2k_0$ by $2.08\text{–}175\times$: for realistic pulsed Busley/Stein/Klaers it still gives $R_{\mathrm{bs,ring}} = 0.978\text{–}1.000$ (unsuppressed), whereas for extreme hypothetical CW cases it drives the system into boiling and/or severe Doppler instability (`erglis2025_cw_dirichlet`: $\tilde{g}_{\mathrm{glass}}(0) = 0.350$, $\Delta T_{ss} = 342\,\mathrm{K}$ at $L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$ and $172\,\mathrm{K}$ at $0.5\,\mathrm{mm}$, above ethylene glycol's $\sim 170\,\mathrm{K}$ boiling rise, Doppler-unstable at $+5.68\times 10^9\,\mathrm{s}^{-1}$ already at Dirichlet $\tilde{g}=1.65\times 10^{-3}$, and $\ell_{\mathrm{mfp}} = 1.12\,\mu\mathrm{m} = 0.028\,L_{\mathrm{box}}$; `busley2022_high_n` CW $n_0=10^3\,\mu\mathrm{m}^{-2}$: $\tilde{g}_{\mathrm{glass}}(0) = 3.09\times 10^{-3}$, $\Delta T_{ss} = 39.5\,\mathrm{K}$, formal $R_{\mathrm{bs,ring}} = 5.59\times 10^{-8}$, bulk Doppler-unstable already at Dirichlet $\tilde{g}=1.24\times 10^{-5}$, and $\ell_{\mathrm{mfp}} = 10.7\,\mu\mathrm{m} = 0.133\,L_{\mathrm{box}}$). Thus no realistic, stable, non-boiling parameter set exhibits unambiguous Protocol II backscattering suppression.
- **Absence of interaction-stabilized quantized vortices and persistent currents:** At $\tilde{g} = 10^{-6}$ and $n_0 = 10\,\mu\mathrm{m}^{-2}$, the bulk healing length is $\xi = 222.5\,\mu\mathrm{m} = 5.56\,R_{\mathrm{sys}}$ ($R_{\mathrm{sys}} = L_{\mathrm{box}}/2 = 40\,\mu\mathrm{m}$), far exceeding the box size; in a harmonic trap ($\ell_{\mathrm{osc}} \approx 7.31\,\mu\mathrm{m}$), vortex cores are regularized purely by trap geometry even at $g = 0$ (Krauß et al., arXiv:2608.28862), so core size alone is not a superfluid signature. For a persistent current in a $R = 20\,\mu\mathrm{m}$ ring, the single-quantum speed $v_1 = \hbar/(mR) = 6.71\times 10^5\,\mathrm{m/s}$ is $15.7\,c_s$ at Busley parameters (violating the Landau criterion even statically), the orbital period $T_{\mathrm{ring}} = 0.187\,\mathrm{ns}$ is comparable to $\tau_{\mathrm{cav}} = 0.135\text{–}0.300\,\mathrm{ns}$ and exceeds $\tau_{\mathrm{abs}} = 0.47\text{–}50\,\mathrm{ps}$, and $\tau_{\mathrm{th}}/\tau_{\mathrm{cav}} \approx 7.4\times 10^3$ (Dirichlet) to $3.3\times 10^8$ ($\tau = 0.1\,\mathrm{s}$).

---

## 2. Governing Model and Physical Parameters

### 2.1 Coupled Photon, Dye-Reservoir, and Heat-Diffusion Equations

For a linearly polarized photon condensate field $\psi(\mathbf{r}, t)$ normalized to 2D density $n(\mathbf{r}, t) = |\psi(\mathbf{r}, t)|^2$, excited dye-molecule 2D density $n_R(\mathbf{r}, t)$, and intracavity solvent temperature rise $\Delta T(\mathbf{r}, t)$:
$$(i - \eta_{\mathrm{KS}})\hbar \partial_t \psi = \left[-\frac{\hbar^2 \nabla^2}{2m} + V_D(\mathbf{r}, t) + g_K |\psi|^2 + g_T \Delta T + g_R n_R - \mu + \frac{i\hbar}{2}\bigl(R(n_R) - \kappa\bigr)\right]\psi,$$
$$\partial_t n_R = P_{\mathrm{eff}} - \gamma_0^R n_R - R(n_R)|\psi|^2 + D_M \nabla^2 n_R,$$
$$\partial_t \Delta T = \left(D_{\mathrm{th}}\nabla^2 - \tau_{\mathrm{th}}^{-1}\right)\Delta T + B |\psi|^2 + B_R n_R.$$
Here $m = \hbar \omega_c (n_{\mathrm{ref}}/c)^2$ is the effective photon mass, $\omega_c = 2\pi c/\lambda_c$, $g_T = -\beta_{\mathrm{TO}} \hbar \omega_c / n_{\mathrm{ref}} > 0$ ($\beta_{\mathrm{TO}} = dn/dT < 0$), and $B = \sigma \alpha_{\mathrm{in}} (c/n_{\mathrm{ref}})\hbar\omega_c/(L_0 C_v)$ with pump duty cycle $\sigma \in (0, 1]$ and inelastic absorption coefficient $\alpha_{\mathrm{in}} = (1-\eta_{\mathrm{QY}})\alpha$. Writing $g_T = -\beta_{\mathrm{TO}} \hbar \omega_c / n_{\mathrm{ref}} = -\beta_{\mathrm{TO}} m c^2 / n_{\mathrm{ref}}^3$ agrees with Alaeian et al. (2017) Eq. (3) and avoids the missing $n_0^2$ factor in Stein et al. (2019, arXiv:1906.06214). The static 2D thermo-optic coupling is $g_T^{\mathrm{eff}} = g_T \tau_{\mathrm{th}} B$, with dimensionless interaction $\tilde{g}_T = m g_T^{\mathrm{eff}}/\hbar^2$ and frequency $\mu_T = g_T^{\mathrm{eff}} n_0 / \hbar = (\hbar/m)\tilde{g}_T n_0$.

Mapping the microscopic dye rate equations of Erglis et al. (arXiv:2502.14986, Eq. (1)) onto this model gives $R(n_R) = (\beta_{\mathrm{em}} + \beta_{\mathrm{abs}}) n_R - \beta_{\mathrm{abs}} m_M$, steady-state condition $R(n_{R0}) = \kappa$ (up to spontaneous emission $\kappa_{\mathrm{sp}} = B_{\mathrm{em}}\bar{M}_e/\bar{n}$ into the condensate mode), stimulated exchange rate $\Gamma_c = R' n_0 = (B_{\mathrm{em}} + B_{\mathrm{abs}})\bar{n}$, and effective reservoir relaxation rate $\gamma_R = R_{\mathrm{pump}} + \Gamma_\downarrow + \Gamma_c$. Linearizing the Kennard–Stepanov relation $B_{\mathrm{abs}}(\omega)/B_{\mathrm{em}}(\omega) = \exp(\hbar\omega/k_{\mathrm{B}}T)$ around $\mu$ produces the frequency-selective thermalization damping term $\eta_{\mathrm{KS}} = \hbar \Gamma_{\mathrm{abs}}/(2 k_{\mathrm{B}} T)$.

### 2.2 Three Thermal Boundary Geometries

For a perturbation $\propto e^{i(\mathbf{k}\cdot\mathbf{r} - \omega t)}$, the normalized dynamic thermal kernel $\mathcal{F}_{\mathrm{th}}(k, \omega)$ is:

1. **2D Yukawa/exponential kernel (`yukawa2d`, Stein et al. 2019):**
   $$\mathcal{F}_{\mathrm{2D}}(k, \omega) = \frac{1}{1 + \ell_{\mathrm{th}}^2 k^2 - i\omega\tau_{\mathrm{th}}}, \qquad \ell_{\mathrm{th}} = \sqrt{D_{\mathrm{th}}\tau_{\mathrm{th}}}.$$
2. **3D isothermal Dirichlet mirrors (`dirichlet3d`, Alaeian et al. 2017 corrected with $D_{\mathrm{th}}$):**
   $$\mathcal{F}_{\mathrm{3D,Dir}}(k, \omega) = \frac{\sum_{n\text{ odd}} \alpha_n n^2 \left[n^2 + (k L_0/\pi)^2 - i\omega\tau_{\mathrm{th},1}\right]^{-1}}{\sum_{n\text{ odd}} \alpha_n}, \quad \alpha_n \propto \frac{w_n(q)}{n^2}, \quad w_n(q) = \left(\frac{8q^2}{n\pi(n^2 - 4q^2)}\right)^2,$$
   with fundamental longitudinal mode decay time $\tau_{\mathrm{th},1} = L_0^2/(\pi^2 D_{\mathrm{th}})$ (note that the exact static $k=0$ effective time is $G_0(0)/D_{\mathrm{th}} = 0.830\,\tau_{\mathrm{th},1} = 3.805\,\mu\mathrm{s}$ for Alaeian Table 1, $1.855\,\mu\mathrm{s}$ for Busley $L_0=1.417\,\mu\mathrm{m}$, and $1.773\,\mu\mathrm{s}$ for Erglis $570\,\mathrm{nm}$). Direct numerical quadrature confirms $\sum_{n\text{ odd}} w_n(q) = 3/4$ and exact agreement to $10^{-9}$ with the 1D boundary-value Green's function $\int_0^L \frac{2}{L}\sin^2(q\pi u/L) T_0(u)\,du = 1.682302652\times 10^{-7}\,\mathrm{m}$ for $q=9, L=2\,\mu\mathrm{m}$.
3. **3D dye slab between semi-infinite glass substrates (`glass3d`, fused silica $\kappa_g = 1.38\,\mathrm{W/(m\cdot K)}$, $D_g = 8.3\times 10^{-7}\,\mathrm{m}^2/\mathrm{s}$):**
   Solving $(q_s^2 - \partial_z^2)\delta T = B_{\mathrm{3D}}/D_{\mathrm{th}}$ on $|z| \le L_0/2$ with Robin BC $\pm\partial_z\delta T + (\kappa_g q_g/\kappa_s)\delta T = 0$, $q_s = \sqrt{k^2 - i\omega/D_{\mathrm{th}}}$, $q_g = \sqrt{k^2 - i\omega/D_g + (\pi/L_{\mathrm{sub,eff}})^2}$ ($L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$), gives the slab-averaged response
   $$\frac{\langle\delta T\rangle(k, \omega)}{B_{\mathrm{2D}}\,\delta n} = \frac{1}{D_{\mathrm{th}} q_s^2}\left[1 - \frac{\tanh(q_s L_0/2)}{(q_s L_0/2)\bigl(1 + \frac{\kappa_s q_s}{\kappa_g q_g}\tanh(q_s L_0/2)\bigr)}\right],$$
   which reduces to $L_0^2/(12 D_{\mathrm{th}})$ as $\kappa_g \to \infty$ (verified to $3.48\times 10^{-10}$) and exhibits the 3D Coulombic/Warburg tail $\propto (k^2 - i\omega/D_g)^{-1/2}$ at $k L_0 \ll 1$. At $k = 2k_0 \gg \pi/L_{\mathrm{sub,eff}}$, the physical interaction $\tilde{g}_{\mathrm{eff}}(2k_0)$ at fixed heating rate $B_{\mathrm{2D}}$ is independent of the cutoff $L_{\mathrm{sub,eff}}$ to $<1.7\%$ across $L_{\mathrm{sub,eff}} = 0.5\text{–}2.0\,\mathrm{mm}$.

### 2.3 Realistic Parameter Sets (From Opened Sources Only)

| Parameter set | Model | Source(s) | $\tilde{g}_T$ | $n_0$ ($\mu\mathrm{m}^{-2}$) | $L_{\mathrm{box}}$ ($\mu\mathrm{m}$) | $\kappa$ ($\mathrm{GHz}$) | $\tau_{\mathrm{th}}$ | $\ell_{\mathrm{th}}$ ($\mu\mathrm{m}$) | $\eta_{\mathrm{KS}}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `busley2022_box_stein` | `yukawa2d` | arXiv:2112.12787, 1906.06214, 2502.14986 | $10^{-6}$ | $10$ | $80$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `busley2022_box_dirichlet` | `dirichlet3d` | arXiv:2112.12787, 2502.14986 | $10^{-6}$ | $10$ | $80$ | $3.33$ | $2.22\,\mu\mathrm{s}$ | $0.45$ | $2.55\times 10^{-4}$ |
| `busley2022_high_n` (optimistic) | `dirichlet3d` | arXiv:2112.12787 (100× density) | $10^{-6}$ | $1000$ | $80$ | $3.33$ | $2.22\,\mu\mathrm{s}$ | $0.45$ | $2.55\times 10^{-4}$ |
| `stein2019_harmonic` | `yukawa2d` | arXiv:1906.06214 | $10^{-4}$ | $100$ | $40$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `klaers2010_upper` | `yukawa2d` | quoted in arXiv:1906.06214 | $7\times 10^{-4}$ | $500$ | $40$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `erglis2025_pulsed` | `yukawa2d` | arXiv:2502.14986 ($\lambda_c=570\,\mathrm{nm}$) | $2.33\times 10^{-3}$\* | $80$ | $40$ | $7.40$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.70\times 10^{-2}$ |
| `erglis2025_cw_dirichlet` | `dirichlet3d` | arXiv:2502.14986 (CW, $\sigma=1$) | $1.65\times 10^{-3}$\* | $80$ | $40$ | $7.40$ | $2.12\,\mu\mathrm{s}$ | $0.44$ | $2.70\times 10^{-2}$ |
| `alaeian2017_cw_dirichlet` | `dirichlet3d` | arXiv:1710.01706 Table 1 (methanol) | $4.15\times 10^{-6}$ | $530.5$ | $40$ | $0$ | $4.58\,\mu\mathrm{s}$† | $0.64$ | $0$ |
| `kerr_only_busley` | `yukawa2d` | arXiv:2109.11211 ($\tilde{g}_K=10^{-8}$) | $0$ | $100$ | $80$ | $3.33$ | — | — | $2.55\times 10^{-4}$ |

\*Derived from $\Gamma_{\mathrm{abs}} = B_{\mathrm{abs}}\bar{M}_g = 2.12\times 10^{12}\,\mathrm{s}^{-1}$ (from $B_{\mathrm{abs}}=492\,\mathrm{Hz}$, $M=4.4\times 10^9$, $\bar{M}_e=9\times 10^7$ in arXiv:2502.14986) assuming $5\%$ non-radiative loss ($\eta_{\mathrm{QY}} = 0.95$). †Fundamental $n=1$ mode time $\tau_{\mathrm{th},1} = L_0^2/(\pi^2 D_{\mathrm{th}})$; exact static $G_0(0)/D_{\mathrm{th}} = 3.805\,\mu\mathrm{s} = 0.830\,\tau_{\mathrm{th},1}$. Note that `busley2022_*`, `stein2019_harmonic`, and `klaers2010_upper` borrow $\Gamma_c = 2.141\times 10^8\,\mathrm{s}^{-1}$ and $\gamma_R = 4.632\times 10^8\,\mathrm{s}^{-1}$ from Erglis 2025 (570 nm); the sensitivity to a smaller 583 nm $\Gamma_{\mathrm{eff}} = 0.18\,\mathrm{GHz}$ is reported in Sec. 4.1. For Bonn ethylene glycol at $\lambda_c = 583\,\mathrm{nm}$, $q = 7$, $n_{\mathrm{ref}} = 1.44$: $m = 7.861\times 10^{-36}\,\mathrm{kg}$, $\hbar/m = 13.415\,\mathrm{m}^2/\mathrm{s}$, $\lambda_{\mathrm{th}} = 1.465\,\mu\mathrm{m}$, $\Gamma_{\mathrm{eff}} = 1.539\times 10^9\,\mathrm{s}^{-1}$ ($\kappa=3.33\,\mathrm{GHz}$) or $3.421\times 10^9\,\mathrm{s}^{-1}$ ($\kappa=7.40\,\mathrm{GHz}$).

Note on single-pulse vs cumulative heating: Stein & Pelster (arXiv:2203.16955) emphasize that during a single $500\,\mathrm{ns}$ pump pulse, $t/\tau_{\mathrm{th}} \sim 10^{-5}\text{–}10^{-6}$, so the temperature shift grows linearly and cannot track fast density fluctuations.

---

## 3. Exact Linearized Bogoliubov Dispersion, Stability Theorem, and Limiting Cases

### 3.1 Schur-Complement Determinant and Linear-Response Susceptibility

Linearizing around steady state ($\psi = [\sqrt{n_0} + u e^{i(\mathbf{k}\cdot\mathbf{r}-\omega t)} + v^* e^{-i(\mathbf{k}\cdot\mathbf{r}-\omega^* t)}] e^{i\mathbf{k}_0\cdot\mathbf{r}-i\mu t/\hbar}$, $\mathbf{v}_0 = \hbar\mathbf{k}_0/m$, $\epsilon_k = \hbar k^2/(2m)$) yields the exact $2\times 2$ Schur-complement BdG equation with dynamic interaction kernels:
$$\mathcal{U}_R(k, \omega) = \mu_K + \mu_T \mathcal{F}_{\mathrm{th}}(k, \omega)\!\left(1 - b_R \frac{\kappa}{\gamma_R + D_M k^2 - i\omega}\right) - \mu_R \frac{\kappa}{\gamma_R + D_M k^2 - i\omega},$$
$$\mathcal{U}_I(k, \omega) = -\frac{\Gamma_c \kappa}{2(\gamma_R + D_M k^2 - i\omega)}.$$
With $W_\pm = (1 \pm i\eta_{\mathrm{KS}})\omega - \mathbf{k}\cdot\mathbf{v}_0$, the exact eigenvalue condition is
$$(W_+ - \epsilon_k)(W_- + \epsilon_k) - (\mathcal{U}_R + i\mathcal{U}_I)(W_- + \epsilon_k) + (\mathcal{U}_R - i\mathcal{U}_I)(W_+ - \epsilon_k) = 0,$$
and for $\mathbf{v}_0 = 0$:
$$(1 + \eta_{\mathrm{KS}}^2)\omega^2 - \epsilon_k^2 + 2i\eta_{\mathrm{KS}}\epsilon_k\omega - 2\epsilon_k \mathcal{U}_R(k,\omega) + 2i\omega\bigl[\eta_{\mathrm{KS}}\mathcal{U}_R(k,\omega) - \mathcal{U}_I(k,\omega)\bigr] = 0.$$
With an external potential perturbation $\delta V_D(\mathbf{k},\omega)$, the exact density susceptibility (including the $-2i\eta_{\mathrm{KS}}\omega$ numerator term required by passivity) is
$$\chi_{nn}(k, \omega) = \frac{(n_0/\hbar)(2\epsilon_k - 2i\eta_{\mathrm{KS}}\omega)}{(W_+ - \epsilon_k)(W_- + \epsilon_k) - (\mathcal{U}_R + i\mathcal{U}_I)(W_- + \epsilon_k) + (\mathcal{U}_R - i\mathcal{U}_I)(W_+ - \epsilon_k)}.$$
For `yukawa2d` and truncated `dirichlet3d`, we solve the exact companion matrix eigenvalue problem (`eigenmatrix_yukawa2d`, `exact_modes_dirichlet3d`) so no roots can be missed.

### 3.2 Exact Routh–Hurwitz Stability Theorem

Setting $s = -i\omega$ (stability $\iff \mathrm{Re}\,s \le 0$) in the `yukawa2d` model with adiabatic reservoir ($\gamma_R \gg |\omega|$, $\Gamma_{\mathrm{eff}} = \Gamma_c\kappa/\gamma_R$, $\eta_{\mathrm{KS}} = \mu_R = b_R = 0$) gives
$$s^3 + (\gamma_k + \Gamma_{\mathrm{eff}}) s^2 + \bigl[\gamma_k\Gamma_{\mathrm{eff}} + \epsilon_k(\epsilon_k + 2\mu_K)\bigr] s + \epsilon_k\bigl[\gamma_k(\epsilon_k + 2\mu_K) + 2\gamma_0\mu_T\bigr] = 0,$$
with $\gamma_0 = \tau_{\mathrm{th}}^{-1}$ and $\gamma_k = \gamma_0 + D_{\mathrm{th}} k^2$. Its Routh–Hurwitz margin is
$$a_2 a_1 - a_0 = \Gamma_{\mathrm{eff}}\bigl[\gamma_k(\gamma_k + \Gamma_{\mathrm{eff}}) + \epsilon_k(\epsilon_k + 2\mu_K)\bigr] - 2\gamma_0 \epsilon_k \mu_T.$$
1. **Unconditional instability of lossless retarded defocusing thermo-optics:** At $\Gamma_{\mathrm{eff}} = 0$, $a_2 a_1 - a_0 = -2\gamma_0\epsilon_k\mu_T < 0$ for all $k > 0$, all $\mu_T > 0$, and all instantaneous Kerr couplings $\mu_K \ge 0$. A phase-lagged repulsive potential pushes a moving density crest forward (photothermal anti-damping), giving $\mathrm{Im}\,\omega \approx +\gamma_0\mu_T/(\epsilon_k + \mu_K)$ at $\epsilon_k \gg \gamma_k$.
2. **Closed-form stabilization threshold with cavity/reservoir damping:** For $\gamma_k \approx \gamma_0$ and $\mu_K = 0$, minimizing over $\epsilon_k > 0$ ($\epsilon_k^* = \sqrt{\gamma_0(\gamma_0 + \Gamma_{\mathrm{eff}})}$) yields stability for all $k > 0$ iff
   $$\mu_T < \Gamma_{\mathrm{eff}}\sqrt{1 + \frac{\Gamma_{\mathrm{eff}}}{\gamma_0}}.$$
   As $\gamma_0 \to \infty$ ($\tau_{\mathrm{th}} \to 0^+$), $\mu_T^{\mathrm{crit}} \to \Gamma_{\mathrm{eff}}$. Because $2 m D_{\mathrm{th}}/\hbar = 1.37\times 10^{-8} \ll 1$ (independent of $\tau_{\mathrm{th}}$), thermal diffusion cannot cut off the retarded lag pole at $\epsilon_k \sim \tau_{\mathrm{th}}^{-1}$ for any $\tau_{\mathrm{th}} \gtrsim \hbar/(2\epsilon_{k_0}) \approx 9\,\mathrm{fs}$ ($k_0 = 2.9\,\mu\mathrm{m}^{-1}$, Busley et al. 2022 SI). Hence retarded sound only stabilizes once $\tau_{\mathrm{th}} \lesssim 9.50\,\mathrm{fs}$, where Kennard–Stepanov damping $\eta_{\mathrm{KS}} = 2.55\times 10^{-4}$ suppresses the remaining high-$k$ lag pole (`max_Im_box = -6.08e6` vs `+8.21e9 s^-1` at $\eta_{\mathrm{KS}} = 0$).

### 3.3 Verification of Limiting Cases

| Limiting case / benchmark | Metric | Error / value |
|---|---|---:|
| Ideal Bose gas ($\tilde{g} = \kappa = \eta_{\mathrm{KS}} = 0$) | relative eigenvalue error | $0.0$ |
| Lossless instantaneous GP ($\mu_K > 0$) | relative eigenvalue error | $1.84\times 10^{-15}$ |
| Lossless instantaneous nonlocal GP ($\tau_{\mathrm{th}}\to 0, \ell_{\mathrm{th}}$ fixed) | relative eigenvalue error | $4.48\times 10^{-12}$ |
| Wouters–Carusotto fast-reservoir limit ($\gamma_R = 10^{14}$) | relative eigenvalue error | $1.00\times 10^{-5}$ |
| Wouters–Carusotto Goldstone diffusion $D_{\mathrm{phase}} = \hbar\mu_K/(m\Gamma_{\mathrm{eff}})$ | relative error at $k=10^2\,\mathrm{m}^{-1}$ | $4.54\times 10^{-3}$ |
| Pitaevskii dGPE ($\eta_{\mathrm{KS}} = 0.05$) exact quadratic | relative eigenvalue error | $2.77\times 10^{-15}$ |
| Erglis et al. (2025) $k=0$ resonance ($\bar{n}=9000$) | $\Omega_0/2\pi$, $\Gamma/2\pi$ (paper: $204, 110\,\mathrm{MHz}$) | $203.92, 110.00\,\mathrm{MHz}$ |
| Erglis $k=0$ Wouters–Carusotto matrix vs analytic | relative error | $2.85\times 10^{-16}$ |
| `glass3d` $\to$ Dirichlet slab ($\kappa_{\mathrm{sub}} \to \infty$) | relative error in $\tau_{\mathrm{eff}}$ | $3.48\times 10^{-10}$ |
| Matrix eigenvalues vs Schur determinant residual | max normalized residual | $9.97\times 10^{-11}$ |
| 2D ideal-gas Gaussian drag vs Bessel formula | relative error | $5.22\times 10^{-4}$ |
| 2D lossless GP $\delta$-defect drag vs $1 - c_s^2/v^2$ | abs diff at $M=0.5, 0.9, 1.2, 2.0$ | $0.0038, 0.0099, 0.0045, 0.0021$ |
| Galilean invariance (lossless GP Protocol I vs II, $M=1.5$) | relative error | $1.61\times 10^{-4}$ |

---

## 4. Results for Realistic Parameters and Phase Diagram

![Phase diagram](fig1_phase_diagram.png)

### 4.1 Bogoliubov Spectrum and Stability Across Realistic Regimes

| Parameter set | $\xi$ ($\mu\mathrm{m}$) | $\xi/L_{\mathrm{box}}$ | $c_s$ ($\mathrm{m/s}$) | $\lambda_{\mathrm{ret}}$ ($\mathrm{m}$) | `stable_all` / `stable_box` | $\max_{k\ge k_{\mathrm{box}}}\mathrm{Im}\,\omega$ ($\mathrm{s}^{-1}$) | `max_Q_sound_box` |
|---|---:|---:|---:|---:|---|---:|---:|
| `busley2022_box_stein` | $222.5$ | $2.78$ | $4.26\times 10^4$ | $2.68\times 10^4$ | True / True | $-1.53\times 10^2$ | $0$ |
| `busley2022_box_dirichlet` | $222.5$ | $2.78$ | $4.26\times 10^4$ | $0.595$ | True / True | $-4.53\times 10^5$ | $0$ |
| `busley2022_high_n` (`dirichlet3d`) | $22.2$ | $0.278$ | $4.26\times 10^5$ | $5.95$ | True / True | $-4.76\times 10^5$ | $0$ |
| `stein2019_harmonic` | $7.07$ | $0.177$ | $1.34\times 10^6$ | $8.43\times 10^5$ | True / True | $-6.82\times 10^2$ | $0$ |
| `klaers2010_upper` | $1.20$ | $0.030$ | $7.94\times 10^6$ | $4.99\times 10^6$ | True / True | $-2.27\times 10^3$ | $0$ |
| `erglis2025_pulsed` | $1.64$ | $0.041$ | $5.66\times 10^6$ | $3.56\times 10^6$ | True / True | $-1.66\times 10^3$ | $0$ |
| `erglis2025_cw_dirichlet` | $1.95$ | $0.049$ | $4.76\times 10^6$ | $63.5$ | **False** / True | $-7.69\times 10^5$ (bulk: $+3.69\times 10^8$) | $0$ |
| `alaeian2017_cw_dirichlet` | $15.1$ | $0.377$ | $7.48\times 10^5$ | $21.6$ | **False** / **False** | $+2.60\times 10^5$ (bulk: $+5.36\times 10^7$) | $0$ |
| `kerr_only_busley` | $707.1$ | $8.84$ | $1.34\times 10^4$ | — | True / True | $-4.16\times 10^6$ | $0$ |

In all cases, the retarded interaction shift at $k_{\mathrm{box}} = \pi/L_{\mathrm{box}}$ is tiny ($2.79\times 10^{-9}$ in corrected Alaeian 2017; $1.50\times 10^{-5}$ in Erglis 2025; $5.32\times 10^{-4}$ in Stein 2019; $3.45\times 10^{-3}$ in Busley 2022, dominated by reservoir/loss dispersion). The 3D semi-infinite glass-substrate kernel gives $\tau_{\mathrm{glass,eff}} = 452\text{–}489\,\mu\mathrm{s}$ (at $L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$), static nonlocality factor $|\mathcal{F}(k_{\mathrm{box}}, 0)| = 0.043\text{–}0.083$, and dynamic suppression $|\mathcal{F}(k_{\mathrm{box}}, \epsilon_{\mathrm{box}})| / |\mathcal{F}(k_{\mathrm{box}}, 0)| = (1.1\text{–}2.5)\times 10^{-6}$.

**Sensitivity to $b_R$ (excited-molecule heating) on `dirichlet3d`:** With $B_R = b_R B_{\mathrm{2D}}$, the static $k=0$ kernel factor is $1 - b_R\kappa/\gamma_R$ ($\kappa/\gamma_R = 15.97$ for `erglis2025_cw_dirichlet`). For physical spontaneous-decay heating ($b_R \sim \Gamma_\downarrow/\Gamma_{\mathrm{abs}} = 1.15\times 10^{-4}$, factor $+0.998$), $\max_{k\ge k_{\mathrm{box}}}\mathrm{Im}\,\omega = -8.03\times 10^5\,\mathrm{s}^{-1}$ (nearly unchanged from $-8.03\times 10^5$ at $b_R = 0$); even at $b_R = 0.033$ (factor $+0.473$) it remains $-6.77\times 10^5\,\mathrm{s}^{-1}$. At unphysically large $b_R = 0.5, 1.0$, the static kernel flips strongly focusing (factor $-6.99, -14.97$), driving severe instability ($+2.68\times 10^8, +4.72\times 10^8\,\mathrm{s}^{-1}$). Reservoir blueshift ($\mu_R/\mu_T \le 1$) has negligible effect at Busley parameters.

**Exact phase-diagram thresholds (`fig1_phase_diagram.png`):** Using a conservative criterion for unambiguous propagating sound (stable $\mathrm{Im}\,\omega \le 0$, underdamped $Q > Q_{\min}$, $>25\%$ shift relative to both free $\epsilon_k$ and the $g=0$ photon–molecule relaxation oscillation, and local slope $|d\ln\mathrm{Re}\,\omega/d\ln k - 1| < 0.25$ over $k \in [k_{\mathrm{box}}, 2.9\,\mu\mathrm{m}^{-1}]$), at Bonn dye-microcavity parameters ($\kappa = 3.33\,\mathrm{GHz}$, $\Gamma_{\mathrm{eff}} = 1.54\,\mathrm{GHz}$, $\eta_{\mathrm{KS}} = 2.55\times 10^{-4}$):
- $n_0 = 10\,\mu\mathrm{m}^{-2}$: $\tilde{g}_{\min}^{\mathrm{ret}} = 1.47\times 10^{-4}$ ($\tilde{g}_{\min}^{\mathrm{inst}} = 1.58\times 10^{-4}$), $\omega_{\mathrm{th}}/\kappa \ge 3.16\times 10^4$ ($\tau_{\mathrm{th}} \le 9.50\,\mathrm{fs}$).
- $n_0 = 100\,\mu\mathrm{m}^{-2}$: $\tilde{g}_{\min}^{\mathrm{ret}} = 1.47\times 10^{-5}$ ($\tilde{g}_{\min}^{\mathrm{inst}} = 1.58\times 10^{-5}$), $\omega_{\mathrm{th}}/\kappa \ge 3.16\times 10^4$ ($\tau_{\mathrm{th}} \le 9.50\,\mathrm{fs}$). Identical threshold $\tilde{g}_{\min} = 1.585\times 10^{-5}$ ($\mu_T/\kappa = 6.38$) for all $Q_{\min} \in \{0.5, 1, 2, 5\}$; on the finer $\Gamma_{\mathrm{eff}}$-sensitivity grid, both $\Gamma_{\mathrm{eff}} = 0.18\,\mathrm{GHz}$ (representative of $583\,\mathrm{nm}$) and $1.54\,\mathrm{GHz}$ give $\tilde{g}_{\min}^{\mathrm{inst}} = 1.413\times 10^{-5}$ ($\mu_T/\kappa = 5.69$, the difference from $1.585\times 10^{-5}$ being solely the $10^{-4.85}$ vs $10^{-4.80}$ grid step).
- $n_0 = 1000\,\mu\mathrm{m}^{-2}$: $\tilde{g}_{\min}^{\mathrm{ret}} = 1.47\times 10^{-6}$ ($\tilde{g}_{\min}^{\mathrm{inst}} = 1.58\times 10^{-6}$), $\omega_{\mathrm{th}}/\kappa \ge 3.16\times 10^4$ ($\tau_{\mathrm{th}} \le 9.50\,\mathrm{fs}$).

*(Note: In the unphysical bulk diagnostic `phase_grid_mu_vs_Geff_counts_bulk` with $D_{\mathrm{th}} = 0$ and $k \ge 100\,\mathrm{m}^{-1}$, a crossover inflection between $k^{2/3}$ and $k^2$ passes briefly through local slope $1$ even without a true linear plateau; the physical box-restricted grid `phase_grid_mu_vs_Geff_counts_box` yields strictly `0` sound points out of $1156$.)*

### 4.2 Correction of Alaeian et al. (arXiv:1710.01706) Eq. (18)

In `ThermoOptic-NJP_Revised.tex` **Eq. (18)** (`\label{delayed, non-local dispersion}`), the retarded 3D Dirichlet sum replaces $(n\pi/L)^2$ by $(n\pi/L)^2 - i\Omega$ instead of $(n\pi/L)^2 - i\Omega/D_{\mathrm{th}}$ (dimensionally $\mathrm{m}^{-2}$ vs $\mathrm{s}^{-1}$). At $L = 2\,\mu\mathrm{m}$, $q = 9$, $N_{\mathrm{BEC}} = 6\times 10^4$ ($n_0 = 530.5\,\mu\mathrm{m}^{-2}$), $k = 10^5\,\mathrm{m}^{-1}$, $\omega_{\mathrm{static}} = 1.093\times 10^{11}\,\mathrm{rad/s}$:
- Static kernel: $|\mathcal{F}_{\mathrm{NL}}| = 0.9960$.
- Eq. (18) missing $D_{\mathrm{th}}$: $|\mathcal{F}_{\mathrm{NLD}}^{\mathrm{bug}}| = 0.9951$ ($99.90\%$ of static; Fig. 2(a) green curve hugs the blue dashed static sound dispersion down to $k = 10^{-4}\,\mu\mathrm{m}^{-1}$).
- Corrected with $D_{\mathrm{th}} = 8.842\times 10^{-8}\,\mathrm{m}^2/\mathrm{s}$: $|\mathcal{F}_{\mathrm{NLD}}^{\mathrm{corr}}| = 3.605\times 10^{-6}$ ($3.62\times 10^{-6}$ of static—a $2.76\times 10^5\times$ suppression; Fig. 2(a) red curve collapses onto the free-particle parabola for all $k \ge k_{\min}$, and exhibits dynamical instability with $\mathrm{Im}\,\omega = +2.60\times 10^5\,\mathrm{s}^{-1}$ inside the box and $+5.36\times 10^7\,\mathrm{s}^{-1}$ in bulk).

---

## 5. Drag Force, Rayleigh Backscattering, and Protocol I vs Protocol II

![Dispersion, drag, and backscattering](fig2_dispersion_and_drag.png)

### 5.1 Protocol I: Moving Defect in a Stationary Thermalized BEC

For a weak Gaussian obstacle $V_D(\mathbf{r}) = V_0 e^{-r^2/(2\sigma_D^2)}$ ($\sigma_D = 2\,\mu\mathrm{m}$, $V_0 = 10^{-24}\,\mathrm{J}$) moving at velocity $\mathbf{v}$, the linear-response drag force opposing defect motion (strictly causal only for dynamically stable states!) is
$$F_{\mathrm{drag}}(v) = -\frac{1}{\pi^2}\int_{k_{\min}}^{\infty} k^2 |\tilde{V}_D(k)|^2 \int_0^{\pi/2} \cos\theta\,\mathrm{Im}\,\chi_{nn}(k, kv\cos\theta)\,d\theta\,dk.$$
The closed-form 2D ideal-gas reference is
$$F_{\mathrm{ideal}}(v) = \frac{4\pi^2 n_0 m^2 \sigma_D^4 V_0^2 v}{\hbar^3}\,e^{-\zeta/2}\bigl[I_0(\zeta/2) - I_1(\zeta/2)\bigr], \qquad \zeta = \left(\frac{2mv\sigma_D}{\hbar}\right)^2.$$
(For a $\delta$-obstacle, $F_{\mathrm{GP}}^\delta(v) = F_{\mathrm{ideal}}^\delta(v)(1 - c_s^2/v^2)$ for $v > c_s$ and $0$ for $v \le c_s$.)

- **Negative thermal-wake anti-drag at $v \sim v_{\mathrm{th}}$ (all causal stable sets):** At $\omega \ll \epsilon_k, \mu_T$, $\mathrm{Im}\,\mathcal{F}_{\mathrm{th}} > 0$ gives $\mathrm{Im}\,\chi_{nn}(k, \omega) > 0$ for $\omega > 0$ (an active, laser-heated non-passive feedback). A moving repulsive obstacle depletes light and leaves a lagging *cooler* solvent trail ($\delta T < 0$, higher refractive index, attractive photon well) *behind* it, which refills with photons and pushes the obstacle forward ($F_{\mathrm{drag}} < 0$):
  - `busley2022_box_stein`: $F/F_{\mathrm{id}} = -4.45\times 10^6$ at $v = 10^{-5}\,\mathrm{m/s}$, reversing sign via dye-reservoir drag to $+24.7$ at $v = 5\,\mathrm{m/s}$ and $+94.5$ at $v = 10\,\mathrm{m/s}$ (pure thermo-optics without reservoir stays strictly negative: $-128$ at $5\,\mathrm{m/s}$, $-36.3$ at $10\,\mathrm{m/s}$).
  - `busley2022_box_dirichlet`: $F/F_{\mathrm{id}} = -1.31\times 10^3$ at $v = 10^{-5}\,\mathrm{m/s}$ (box-restricted wake at $v_{\mathrm{th}} = 0.203\,\mathrm{m/s}$: $-8.09\times 10^2$).
  - `stein2019_harmonic`: $F/F_{\mathrm{id}} = -1.10\times 10^7$ at $v = 10^{-5}\,\mathrm{m/s}$ (box-restricted wake at $v_{\mathrm{th}} = 9.57\times 10^{-4}\,\mathrm{m/s}$: $-1.11\times 10^6$).
- **No subsonic drag suppression at $v = 0.5 c_s$:**
  - `busley2022_box_stein`: $F/F_{\mathrm{id}} = 0.935$ (bulk), $F/F_{g=0,\mathrm{diss}} = 1.097$ (bulk), $1.000$ (box).
  - `busley2022_box_dirichlet`: $F/F_{\mathrm{id}} = 0.932$ (bulk), $F/F_{g=0,\mathrm{diss}} = 1.092$ (bulk), $1.000$ (box).
  - `stein2019_harmonic`: $F/F_{\mathrm{id}} = 1.084$ (bulk), $F/F_{g=0,\mathrm{diss}} = 1.472$ (bulk), $0.917$ (box).
  - Reference lossless instant GP ($\tilde{g} = 10^{-4}$): $F/F_{\mathrm{id}} = 3.7\times 10^{-4}$ at $M = 0.5$, $0.708$ at $M = 1.5$.
- *(Because `alaeian2017_cw_dirichlet` is dynamically unstable at all $k$, its real-axis linear-response integral has poles in the upper half-plane and is non-causal; it is excluded from Fig. 2(b) and flagged as `causal_stable: false` in `drag_results.json`.)*

### 5.2 Protocol II: Static Defect in a Hypothetical Uniform Flow ($\omega_{\mathrm{lab}} = 0$)

In contrast to a coherently laser-driven oil cavity (Keijsers et al., arXiv:2012.13463; *Phys. Rev. Res.* **6**, 023266, 2024), a dye-microcavity bath sits at rest and reabsorbs photons on $\tau_{\mathrm{abs}} \sim 0.5\text{–}50\,\mathrm{ps}$. Even granting a hypothetical steady uniform flow at $v_0 = 0.5 c_s$:

| Parameter set | $R_{\mathrm{bs,ring}}$ primary | `glass3d` fixed $B_{\mathrm{2D}}$ ($\tilde{g}_{\mathrm{g}}(0)$, $\Delta T_{\mathrm{g}}$) | `glass3d` fixed $\tilde{g}(0)$ | `glass3d` fixed $\tilde{g}(k_{\mathrm{box}})$ | Doppler stable (all / box) | $\ell_{\mathrm{mfp}}$ ($\mu\mathrm{m}$) |
|---|---:|---:|---:|---:|---|---:|
| `busley2022_box_stein` | $0.969$ | $1.000$ ($4.6\times 10^{-8}$, $5.9\,\mu\mathrm{K}$) | $0.979$ | $0.283$ | True / True | $1.07$ |
| `busley2022_box_dirichlet` | $0.964$ | $1.000$ ($4.6\times 10^{-8}$, $5.9\,\mu\mathrm{K}$) | $0.979$ | $0.283$ | True / True | $1.07$ |
| `busley2022_high_n` (`dirichlet3d`) | $0.0061$\* | $5.6\times 10^{-8}$\* ($3.1\times 10^{-3}$, $39.5\,\mathrm{K}$) | $0.369$\* | $0.0034$\* | **False** / True | $10.7$ |
| `stein2019_harmonic` | $1.017$\* | $1.000$\* ($1.9\times 10^{-7}$, $0.25\,\mathrm{mK}$) | $0.952$\* | $0.00058$\* | **False** / True | $33.5$ |
| `klaers2010_upper` | $0.951$\* | $0.978$\* ($1.9\times 10^{-7}$, $1.2\,\mathrm{mK}$) | $0.977$\* | $0.00028$\* | **False** / **False** ($+1.48\times 10^8$) | $198.4$ |
| `erglis2025_cw_dirichlet` | $0.0001$\* | $9.9\times 10^{-6}$\* ($0.350$, **$342\,\mathrm{K}$ boiling!**) | $0.996$\* | $0.00084$\* | **False** / **False** ($+5.68\times 10^9$) | $1.12$ |
| Ref: lossless local GP ($10^{-4}$) | $0.0008$ | — | — | — | True / True | $\infty$ |

\*Formal $\omega_{\mathrm{lab}} = 0$ steady-state ratio of a **Doppler-unstable** flow (bulk or box). Note on the `glass3d` fixed-$B_{\mathrm{2D}}$ column ($L_{\mathrm{sub,eff}} = 1\,\mathrm{mm}$): because fused silica is more insulating than isothermal mirrors, $\tau_{\mathrm{glass,eff}}/\tau_{\mathrm{dir,exact}} = 235\text{–}255$, boosting the physical coupling at $2k_0$ by $2.08\times$ (Klaers), $3.05\times$ (Erglis), $8.23\times$ (Stein), $25.3\times$ (Busley high-$n$), and $175\times$ (Busley box). Here fixed-$B_{\mathrm{2D}}$ for `busley2022_*` (and `stein2019`/`klaers2010`) computes $\tilde{g}$ directly from the microscopic heating rate ($\alpha_{\mathrm{in,box}} = 4.8\,\mathrm{m}^{-1}, \sigma = 1.5\times 10^{-5}$ for Busley box, giving $\tilde{g}_{\mathrm{dir}}(0) = 1.86\times 10^{-10}$ and $\tilde{g}_{\mathrm{glass}}(0) = 4.63\times 10^{-8}$) rather than from `g_tilde_override`. For `busley2022_high_n` CW, $\tilde{g}_{\mathrm{eff}}(2k_0) = (3.09\text{–}3.15)\times 10^{-4}$ ($\Delta T_g = 19.8\text{–}78.7\,\mathrm{K}$ for $L_{\mathrm{sub,eff}} = 0.5\text{–}2.0\,\mathrm{mm}$); for `erglis2025_cw_dirichlet`, $\tilde{g}_{\mathrm{eff}}(2k_0) = 4.09\times 10^{-3}$ ($\Delta T_g = 172\text{–}683\,\mathrm{K}$, boiling ethylene glycol). Note also the dip of `stein2019_harmonic` at $M=0.2$ in Fig. 2(c) ($R_{\mathrm{bs,ring}} = 0.0145$): here $k_0 = 2.0\times 10^4 < k_{\mathrm{box}} = 7.85\times 10^4\,\mathrm{m}^{-1}$ (the Rayleigh ring does not fit inside the $40\,\mu\mathrm{m}$ box) and $2k_0\ell_{\mathrm{th}} = 3.83$.

---

## 6. Vortices and Persistent Currents

From `vortex_and_coherence.py` (BKT threshold $\mathcal{D}_{c,\mathrm{BKT}} = \ln(380/\tilde{g})$ quoted from Busley et al. 2022, arXiv:2112.12787):
- At $\tilde{g} = 10^{-6}$ and $n_0 = 10\,\mu\mathrm{m}^{-2}$ ($\mathcal{D}_c = 6.3(8)$ measured in Busley 2022 vs $\mathcal{D}_{c,\mathrm{BKT}} = 19.76$): the bulk healing length is $\xi = 222.5\,\mu\mathrm{m} = 5.56\,R_{\mathrm{sys}}$ ($L_{\mathrm{box}} = 80\,\mu\mathrm{m}$), so an interaction-stabilized vortex core cannot fit inside the box.
- In a harmonic trap ($\omega_{\mathrm{trap}}/2\pi = 40\,\mathrm{GHz}$, $\ell_{\mathrm{osc}} = 7.31\,\mu\mathrm{m}$), Krauß et al. (arXiv:2608.28862) showed the vortex core is regularized to $\ell_v \sim \ell_{\mathrm{osc}}$ by the trap even as $g \to 0$; hence observing a finite core in a harmonic trap is not a superfluid signature.
- For a ring of radius $R = 20\,\mu\mathrm{m}$, the single-quantum circulation speed is $v_1 = \hbar/(mR) = 6.71\times 10^5\,\mathrm{m/s}$, which is $15.7\,c_s$ at Busley parameters (only dropping below $c_s$ for Klaers/Stein/Erglis, all of which are Doppler-unstable or nonlocal). The orbital period $T_{\mathrm{ring}} = 0.187\,\mathrm{ns}$ is comparable to $\tau_{\mathrm{cav}} = 0.135\text{–}0.300\,\mathrm{ns}$ and exceeds $\tau_{\mathrm{abs}} = 0.47\text{–}50\,\mathrm{ps}$. The Schawlow–Townes coherence time at Erglis 2025 parameters ($\bar{n}=9000$) is $\tau_{\mathrm{ST}} = 2\bar{n}/(B_{\mathrm{em}}\bar{M}_e) = 8.58\,\mathrm{ns}$, still $247\times$ shorter than $\tau_{\mathrm{th},1} = 2.12\,\mu\mathrm{s}$ and $\sim 10^7\times$ shorter than $\tau_{\mathrm{th}} = 0.1\,\mathrm{s}$.

---

## 7. Independent Nonlinear PDE Verification & Convergence Tables

![Nonlinear PDE verification and convergence](fig3_pde_and_convergence.png)

`pde_verification.py` integrates the full nonlinear coupled cGPE + dye-reservoir + heat-diffusion equations using Strang-split pseudospectral time stepping with exponential integrators (dimensionless units $\hbar = m = n_0 = 1$), completely independent of the BdG/susceptibility code.

### 7.1 1D Quench Frequency and Growth-Rate Test

| Case | Exact $\omega$ (Re, Im) | Nonlinear PDE $\omega$ (Re, Im) | Fit rel. RMSE |
|---|---:|---:|---:|
| `lossless_GP` | $(0.51539, +0.00000)$ | $(0.51539, -0.00000)$ | $5.75\times 10^{-8}$ |
| `WC_overdamped` | $(0.00000, -0.09088)$ | $(0.00000, -0.09013)$ | $1.25\times 10^{-17}$ |
| `retarded_lossless_unstable` | $(0.57256, +0.13115)$ | $(0.57317, +0.13083)$ | $1.85\times 10^{-5}$ |
| `retarded_RH_below` ($\mu_T=1.0 < 1.55$) | $(0.50075, -0.05349)$ | $(0.50062, -0.05351)$ | $9.08\times 10^{-6}$ |
| `retarded_RH_above` ($\mu_T=3.0 > 1.55$) | $(0.65191, +0.08016)$ | $(0.65218, +0.07982)$ | $3.31\times 10^{-7}$ |

### 7.2 1D & 2D Moving-Defect Drag Verification (Including Negative Anti-Drag)

- **1D damped/retarded cases ($V_0 = 0.005, \sigma_D = 1.0$):**
  - `retarded_wake_v0.1`: PDE $= -8.249\times 10^{-6}$ vs linear $= -8.134\times 10^{-6}$ (`rel_err = 0.0141`; decays to `0.0094` at $t_{\mathrm{end}} = 160$, $V_0 = 5\times 10^{-4}$).
  - `retarded_fast_v0.5`: PDE $= +1.086\times 10^{-4}$ vs linear $= +1.031\times 10^{-4}$ (`rel_err = 0.0531`).
  - `WC_dissipative_v0.5`: PDE $= +1.158\times 10^{-5}$ vs linear $= +1.172\times 10^{-5}$ (`rel_err = 0.0119`, $9.4\times$ smaller than retarded).
- **1D lossless cases (finite-time ramp transients, zero damping):**
  - `ideal_M0.5`: PDE $= +1.721\times 10^{-4}$ (std $2.6\times 10^{-5}$) vs exact $+1.156\times 10^{-4}$ (`rel_err = 0.489`; zero-damping ramp ringing decays slowly with $t_{\mathrm{end}}$).
  - `ideal_M1.5`: PDE $= +3.38\times 10^{-7}$ (std $6.5\times 10^{-7}$) vs $+3.88\times 10^{-8}$ (`rel_err = 7.72`; tiny Gaussian-suppressed tail dominated by ramp ringing).
  - `lossless_GP_M0.5`: PDE $= -1.01\times 10^{-7}$ (std $5.4\times 10^{-9}$) vs exact $0$.
  - `lossless_GP_M1.5`: PDE $= +3.59\times 10^{-6}$ (std $6.3\times 10^{-6}$) vs $+2.12\times 10^{-6}$ (`rel_err = 0.694`).
- **2D ($V_0 = 0.005, \sigma_D = 1.5, v = 0.5 < c_{s,\mathrm{static}} = 0.894$, $L=48, N=96, \Delta t=0.03$):**
  - `WC_dissipative_g0.8`: PDE $= +2.922\times 10^{-5}$ vs linear $= +2.984\times 10^{-5}$ (`rel_err = 0.0206`).
  - `retarded_TO_mu0.8`: PDE $= +7.551\times 10^{-5}$ vs linear $= +7.561\times 10^{-5}$ (`rel_err = 0.0013`).
  - `WC_ideal_g0.0`: PDE $= +1.705\times 10^{-4}$ vs linear $= +1.662\times 10^{-4}$ (`rel_err = 0.0260`).

### 7.3 Numerical Convergence Tables (+ One Finer Run Beyond Relied Level)

**Table A — 3D Dirichlet Companion Matrix (`alaeian2017_cw_dirichlet`, $k = 10^5\,\mathrm{m}^{-1}$):**

| $N_{T,\mathrm{modes}}$ | $\mathrm{Re}\,\omega$ ($\mathrm{s}^{-1}$) | $\mathrm{Im}\,\omega$ ($\mathrm{s}^{-1}$) | Rel. det residual |
|---:|---:|---:|---:|
| 10 | $7.9721723678\times 10^{10}$ | $1.712167\times 10^5$ | $3.80\times 10^{-16}$ |
| 25 | $7.9721723682\times 10^{10}$ | $1.736539\times 10^5$ | $2.43\times 10^{-15}$ |
| 50 | $7.9721723682\times 10^{10}$ | $1.736576\times 10^5$ | $1.33\times 10^{-15}$ |
| 100 (finer) | $7.9721723682\times 10^{10}$ | $1.736577\times 10^5$ | $2.67\times 10^{-15}$ |

**Table B — 2D Retarded-Wake Quadrature (`busley2022_box_dirichlet`, $v = v_{\mathrm{th}} = 0.203\,\mathrm{m/s}$):**

| $(N_k, N_\theta)$ | $F_{\mathrm{drag}}$ (N) | $F_{\mathrm{drag}}/F_{\mathrm{ideal}}$ |
|---|---:|---:|
| $100\times 80$ | $-6.511448477962\times 10^{-24}$ | $-1541.31570482649$ |
| $160\times 120$ | $-6.511448477962\times 10^{-24}$ | $-1541.31570482650$ |
| $240\times 160$ | $-6.511448477962\times 10^{-24}$ | $-1541.31570482650$ |
| $360\times 240$ (finer) | $-6.511448477962\times 10^{-24}$ | $-1541.31570482649$ |

**Table C — 1D Nonlinear PDE (`retarded_wake_v0.1`, $V_0 = 0.005$):**

| $(L, N, \Delta t)$ | $F_{\mathrm{PDE}}$ | $F_{\mathrm{lin,1D}}$ | Rel. diff |
|---|---:|---:|---:|
| $(64, 128, 0.04)$ | $-8.24621\times 10^{-6}$ | $-8.14784\times 10^{-6}$ | $0.0121$ |
| $(128, 256, 0.02)$ | $-8.24904\times 10^{-6}$ | $-8.13408\times 10^{-6}$ | $0.0141$ |
| $(256, 512, 0.01)$ | $-8.25186\times 10^{-6}$ | $-8.13390\times 10^{-6}$ | $0.0145$ |
| $(256, 1024, 0.005)$ (finer) | $-8.25319\times 10^{-6}$ | $-8.13390\times 10^{-6}$ | $0.0147$ |

*(Residual $1.4\%$ offset decays as $t_{\mathrm{end}}^{-1}$ from the ramp transient: at $V_0 = 5\times 10^{-4}$, extending $t_{\mathrm{end}} = 80 \to 160$ reduces the error from $0.0162 \to 0.0094$.)*

**Table D — 2D Nonlinear PDE (`retarded_wake_2d`, $v = 0.1, V_0 = 0.005$):**

| $(L, N, \Delta t)$ | $F_{\mathrm{PDE}}$ | $F_{\mathrm{lin,2D}}$ | Rel. diff |
|---|---:|---:|---:|
| $(32, 48, 0.08)$ | $-5.17635\times 10^{-6}$ | $-5.19531\times 10^{-6}$ | $0.0036$ |
| $(32, 64, 0.04)$ | $-5.16500\times 10^{-6}$ | $-5.19531\times 10^{-6}$ | $0.0058$ |
| $(48, 96, 0.04)$ | $-5.19193\times 10^{-6}$ | $-5.11064\times 10^{-6}$ | $0.0159$ |
| $(48, 128, 0.02)$ | $-5.18460\times 10^{-6}$ | $-5.11064\times 10^{-6}$ | $0.0145$ |
| $(64, 128, 0.02)$ (finer box) | $-5.18479\times 10^{-6}$ | $-5.08885\times 10^{-6}$ | $0.0189$ |

*(At $t_{\mathrm{end}} = 35$, the slow mode $(1,0)$ has only decayed $\sim 1$ e-folding, contributing the $\sim 1.5\%$ transient offset.)*

---

## 8. Limitations, Assumptions, and Open Directions

1. **Mean-field / homogeneous treatment:** We neglect thermal-cloud–condensate interactions (beyond mean-field Kennard–Stepanov damping $\eta_{\mathrm{KS}}$), stochastic quantum/thermal Langevin noise, and explicit box-wall / harmonic-trap inhomogeneity (modeled via $k \ge \pi/L_{\mathrm{box}}$). Because noise and boundaries further degrade coherence and sound quality, these homogeneous mean-field thresholds are *optimistic* upper bounds on superfluidity.
2. **Fast non-thermal Kerr media:** Our negative result applies to *thermo-optic* (and background $\tilde{g}_K \sim 10^{-8}$) interactions in dye-microcavity photon BECs. A strong near-instantaneous Kerr medium ($\tau_{\mathrm{nl}} \lesssim 10\,\mathrm{fs}$) with $\tilde{g}_K n_0 \gtrsim 1.6\times 10^{-3}\,\mu\mathrm{m}^{-2}$ ($\mu_K/\kappa \gtrsim 6.4$) would bypass the thermal-retardation instability and enter the blue sound phase of Fig. 1(a).
3. **Borrowed reservoir rates and substrate stacks:** `busley2022_*`, `stein2019_harmonic`, and `klaers2010_upper` borrow $\Gamma_c, \gamma_R$ from Erglis et al. (2025, 570 nm); a smaller 583 nm $\Gamma_{\mathrm{eff}} \approx 0.18\,\mathrm{GHz}$ only slightly shifts $\tilde{g}_{\min}^{\mathrm{inst}}$ ($1.41\times 10^{-5}$ at $n_0=100\,\mu\mathrm{m}^{-2}$) while worsening retarded RH instability. Multi-layer Bragg stacks sit thermally between `dirichlet3d` and `glass3d` (with finite cutoff $L_{\mathrm{sub,eff}}$ affecting $k \to 0$ but not $2k_0$).
4. **Protocol II high-density extreme:** Whether an engineered CW dye microcavity with isothermal metal-backed mirrors, $n_0 \gtrsim 10^3\,\mu\mathrm{m}^{-2}$, suppressed photobleaching/boiling, and a continuous coherent momentum-injecting drive could observe static-defect backscattering suppression despite $\ell_{\mathrm{mfp}} \sim 11\,\mu\mathrm{m}$ and bulk Doppler instability remains an extreme engineered corner outside current thermalized dye-BEC experiments.

---

## 9. Exact Reproduction Command

All scripts run single-threaded (< 200 MB RAM, ~2.5 minutes total):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 bash -c '
  python3 submission/PC-000889/spectrum_and_stability.py &&
  python3 submission/PC-000889/drag_and_backscattering.py &&
  python3 submission/PC-000889/vortex_and_coherence.py &&
  python3 submission/PC-000889/pde_verification.py &&
  python3 submission/PC-000889/phase_diagram.py
'
```

Outputs in `submission/PC-000889/`: `spectrum_results.json`, `drag_results.json`, `vortex_results.json`, `pde_results.json`, `phase_diagram_results.json`, `fig1_phase_diagram.png`, `fig2_dispersion_and_drag.png`, `fig3_pde_and_convergence.png`.

---

## 10. References (Opened Sources Only)

1. H. Alaeian, M. Schedensack, C. Bartels, D. Peterseim, and M. Weitz, *Thermo-optical interactions in a dye-microcavity photon Bose-Einstein condensate*, arXiv:1710.01706 (`ThermoOptic-NJP_Revised.tex`; *New J. Phys.* **19**, 115009, 2017).
2. E. Stein, F. Vewinger, and A. Pelster, *Collective Modes of a Photon Bose-Einstein Condensate with Thermo-Optic Interaction*, arXiv:1906.06214 (*New J. Phys.* **21**, 103044, 2019).
3. G. Keijsers, T. Ham, Z. Geng, K. J. H. Peters, M. Wouters, and S. R. K. Rodriguez, *Photon superfluidity through dissipation*, *Phys. Rev. Research* **6**, 023266 (2024); arXiv:2012.13463 (*Steady-state superfluidity of light in a tunable cavity at room temperature*).
4. E. Busley, L. Espert Miranda, A. Redmann, C. Kurtscheid, K. Karkihalli Umesh, F. Vewinger, M. Weitz, and J. Schmitt, *Compressibility and the Equation of State of an Optical Quantum Gas in a Box*, arXiv:2112.12787 (*Science* **375**, 1403–1406, 2022).
5. E. Stein and A. Pelster, *Photon BEC with Thermo-Optic Interaction at Dimensional Crossover*, arXiv:2109.11211 (2021).
6. E. Stein and A. Pelster, *Hartree-Fock Analogue Theory of Thermo-Optic Interaction*, arXiv:2203.16955 (2022/2023).
7. A. Erglis, A. Sazhin, F. Vewinger, M. Weitz, S. Y. Buhmann, and J. Schmitt, *Time-Periodic Driving of a Bath-Coupled Open Quantum Gas of Light*, *Phys. Rev. Lett.* **135**, 033603 (2025); arXiv:2502.14986.
8. J. Krauß, T. Bates, F. E. Alves dos Santos, and A. Pelster, *Regularization of Vortex Core Size in Photon BECs due to Harmonic Trap: An Analytical Approach*, arXiv:2608.28862 (2026).
