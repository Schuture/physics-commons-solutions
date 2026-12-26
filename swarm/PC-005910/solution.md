# PC-005910: Do Magnetic Switchbacks Change the Radial Evolution of Solar-Wind Electron Heat Flux?

**Author:** `triage-sw` (solver) | **Verification:** pending independent audit  
**Scope:** Two-stage first-principles calculation coupling (1) a relativistic, Maxwell–Faraday-exact Boris test-particle simulation of electron pitch-angle scattering by cold-plasma whistler packets inside divergence-free 1D magnetic dips (`boris_dip_scattering.py`), and (2) a conservative steady-state total-energy focused-transport Fokker–Planck PDE from $10\,R_\odot$ to $1\text{ au}$ (`strahl_fp_transport.py`), anchored exclusively to opened Parker Solar Probe (PSP) and Solar Orbiter primary publications. **Candidate verdict: `partial`** (sharp quantitative answer and threshold maps under conservative and Chandrasekhar-drag closures; full self-consistent 2D velocity-space core/halo coupling, oblique dip whistlers, and PSP encounter-resolved dip occurrence statistics remain open).

---

## 1. Exact Scoped Answer & Key Quantitative Findings

**Short answer:** **Switchbacks strongly broaden the inner-heliospheric strahl and reduce local heat-flux anisotropy ($\langle\mu\rangle$), yet alter the net radial electron heat flux $q_e(1\text{ au})$ primarily via field-line path lengthening coupled to Coulomb slowing-down — NOT via elastic dip-localized whistler scattering alone.**

Specifically, across PSP/Solar Orbiter constraints ($P_{\rm SB}\propto r^{0.8}$ capped at $0.50$, $\nu_{\rm SB}\propto r^{0.3}$ plateaued at $1.33\times 10^{-6}\text{ km}^{-1}$, two boundary dips per switchback, $f_{\rm wh|dip}=0.15$, counter-streaming window $28\text{–}65\,R_\odot$, $g_{\rm cs}=0.50$, $\omega_{pe}/\Omega_{ce}=87$ at $0.2\text{ au}$):

1. **Stage 1 — Magnetic dips act as a band-shifting resonance filter, not a uniform scattering amplifier (`boris_dip_results.json`):**
   - Because local $\Omega_{ce}(z)$ decreases inside a magnetic dip ($\Delta B_{\rm dip} = 1 - B_{\min}/B_0 \in [0.05, 0.50]$), $\hat\omega(z) = \omega/\Omega_{ce}(z)$ rises and sweeps the parallel fundamental ($n=-1$) cold-plasma whistler resonant energy $E_{\rm res,\parallel}(z) = \frac{1}{2}m_e v_{Ae}^2 (1-\hat\omega)^3/\hat\omega$ **sharply downward** across the strahl energy band.
   - At $\omega_{pe}/\Omega_{ce} = 87$ ($0.2\text{ au}$, [arXiv:2402.06016](https://arxiv.org/html/2402.06016)) with a 9-mode broadband counter-streaming packet ($\omega/\Omega_{ce}\in[0.05,0.18]$, $L_{\rm dip}=100\,d_e$, $\sigma_z=80\,d_e$, $\delta B_w/B_0=0.01$, $\Delta B_{\rm dip}=0.30$):
     - **$100\text{ eV}$ electrons:** $\eta_{\rm dip} = \langle(\Delta\mu)^2\rangle_{\rm dip}/\langle(\Delta\mu)^2\rangle_{\rm unif} = \mathbf{2471.9}$ ($\Delta\alpha_{\rm rms}: 0.83^\circ \to 18.66^\circ$ per dip; **`1895.0` / `16.36°` with WKB amplification turned OFF**, proving $77\%$ of the enhancement is pure resonance-sweeping rather than wave amplification). At $\delta B_w/B_0 = 10^{-3}, 3\times 10^{-2}, 10^{-1}$: $\eta_{\rm dip} = 598.5, 536.3, 17.8$ ($\Delta\alpha_{\rm rms} = 1.90^\circ, 36.98^\circ, 38.13^\circ$).
     - **$300\text{ eV}$ electrons:** $\eta_{\rm dip} = 0.816$ ($\Delta\alpha_{\rm rms}: 8.99^\circ \to 7.22^\circ$) at $\delta B_w/B_0=0.01$; deep $\Delta B_{\rm dip}=0.50$ pushes resonance below $300\text{ eV}$ ($\eta_{\rm dip}=0.081$, $3.19^\circ$); large nonlinear amplitudes $\delta B_w/B_0 = 0.03\text{–}0.10$ yield $\eta_{\rm dip}=1.345\text{–}1.760$ (**$29.44^\circ\text{–}35.88^\circ$** per dip), with **$4.2\text{–}20.3\%$** mirror-trapped inside the dip for $100\text{–}300\text{ eV}$ at $\delta B_w/B_0 \ge 0.01$ (`22.2%` max overall at $200\text{ eV}, \Delta B=0.50, \delta B_w/B_0=0.10$). Excluding these trapped electrons from transmitted `var_dmu` biases `var_dmu` and $\eta_{\rm dip}$ downward relative to `dmu_rms_all^2` by $1.14\times$ ($100\text{ eV}, 10^{-2}$), $1.70\text{–}1.76\times$ ($100\text{–}300\text{ eV}, 3\times 10^{-2}\text{–}10^{-1}$), and $1.95\times$ ($700\text{ eV}, 10^{-1}$) at $\Delta B_{\rm dip}=0.30$.
     - **$700\text{–}1000\text{ eV}$ electrons:** dips push resonance away, **suppressing** scattering ($\eta_{\rm dip}=0.015$ at $700\text{ eV}$ and $0.001$ at $1000\text{ eV}$, $\Delta B_{\rm dip}=0.30, \delta B_w/B_0=0.01$).
   - **Heliocentric $\omega_{pe}/\Omega_{ce}$ shift:** at $\omega_{pe}/\Omega_{ce}=50$ ($0.10\text{–}0.15\text{ au}$), dips boost $300\text{ eV}$ scattering by **$\eta_{\rm dip}=6156.5$** ($0.51^\circ \to 19.14^\circ$); at $\omega_{pe}/\Omega_{ce}=150$ and $220$ ($0.5\text{–}1\text{ au}$), parallel $0.05\text{–}0.18\,\Omega_{ce}$ waves fall below $300\text{ eV}$ resonance ($0.11^\circ$ and $0.0007^\circ$).
   - **Counter-streaming asymmetry:** parallel strahl-aligned packets ($s_k=+1$, $\delta B_w/B_0=0.01$) yield $\Delta\alpha_{\rm rms} = 1.18\times 10^{-4\circ}$ ($300\text{ eV}, \Delta B_{\rm dip}=0.30$) vs. $7.22^\circ$ for counter-streaming ($s_k=-1$) — a $>10^9\times$ variance asymmetry.
   - **Nonlinear phase-trapping saturation:** in uniform field at exact resonance ($E_{\rm res}=304.1\text{ eV}, \omega=0.10, \mu_0=0.90$), Boris matches the exact closed-form linear-impulse variance to **$0.9942\text{–}0.9958$** for $\delta B_w/B_0 \le 10^{-3}$, then saturates to **$0.6927$** at $10^{-2}$ and **$0.0915$** ($10.9\times$ below quasilinear) at $3\times 10^{-2}$.

2. **Stage 2 — Why elastic dip scattering alone barely alters $q_e(1\text{ au})$ despite obliterating the strahl (`fp_transport_results.json`):**
   - **Strict particle-flux-conserving model (`coulomb_loss_fac = 0`, discrete cell-face flux error $2.8\times 10^{-15}$ to $3.2\times 10^{-14}$):**
     - Background strahl-aligned whistlers are calibrated to $\nu_{\rm bg,ref}=1.0\times 10^{-5}\text{ s}^{-1}$ at $0.625\text{ au}$ ($300\text{ eV}$), yielding `PAW_HWHM(0.5 -> 0.75 au) = 19.3° -> 22.0°`, i.e. quadrature broadening $\sqrt{22.0^2-19.3^2}=\mathbf{10.5^\circ}$ per $0.25\text{ au}$ (matching Colomban et al. 2024's $\sim 10^\circ/0.25\text{ au}$).
     - Across observed PSP dip amplitudes $\delta B_w/B_0 = 0.005\text{–}0.10$ (`D4`–`D3`), net $q_e(1\text{ au})$ shifts by **$-0.11\%$** at headline $160\times 64\times 12$ (`-0.09%` with symmetric $90^\circ$-crossing diffusion `D2_sym_psp_dBw003`; `-0.0048%` for dips without path lengthening `E1`; `-0.68%` to `-0.69%` if counter-streaming dips persist to $1\text{ au}$). **Convergence check:** this $-0.11\%$ drop is dominated by $O(1/N_r)$ first-order upwind error (`-0.23% → -0.15% → -0.11% → -0.07% → -0.05%` across $N_r=80\to 320$, tracking `max_node_err` $0.058\to 0.022$, while `C_bg_plus_path_len` has `back_frac_300_02au = 0.0000` and `psp_window_28_65Rs` gives max $|\Delta q_e|=0.0082\%$), so the **physical conservative PSP-window loss is $\lesssim 0.01\%$**.
     - **Physical mechanism:** Steep $B(r)\propto r^{-2}$ solar magnetic expansion creates a narrow backward loss cone from $0.2\text{ au}$ to $10\,R_\odot$, $\alpha_{\rm lc}=\arcsin\sqrt{B(0.2)/B(10)}=13.59^\circ$ (**only $\frac{1}{2}(1-\cos 13.59^\circ)=1.40\%$ of an isotropic $4\pi$ halo escapes sunward** — $2.80\%$ of the sunward hemisphere — while $98.6\%$ mirrors back outward!). Thus pure elastic scattering at $0.13\text{–}0.30\text{ au}$ **triples the $300\text{ eV}$ strahl HWHM at $0.3\text{ au}$** (`17.5° -> 60.1°` in `D2`, `54.2°` from dips alone in `E1`, refocusing to `32.0°` at $1\text{ au}$) and **slashes the local heat-flux efficiency / mean cosine $\langle\mu\rangle(0.3\text{ au})$ by $-9.9\%$ (`D4`), $-18.6\%$ (`D1`), $-28.1\%$ (`D2`), and $-30.0\%$ (`D3`)**, while conserving net outward flux to $\lesssim 0.01\%$ physically ($-0.11\%$ headline, $-0.05\%$ at $320\times 128\times 16$).
   - **Core-thermalizing model (exact high-speed Chandrasekhar Coulomb slowing-down ablation, `coulomb_loss_fac = 1.0`, $T_{\rm loss}=T_{s0}=95\text{ eV}$):**
     - **Yes — switchbacks reduce $q_e(1\text{ au})$ by $-10.62\%$ (`D4`, $\delta B_w=0.005$), $-11.44\%$ (`D1`, $0.01$), $-12.80\%$ (`D2`, $0.03$), and $-13.18\%$ (`D3`, $0.10$)** (`-16.37%` if extended to $1\text{ au}$, `E3_drag`; **$-21.31\%$** in a $2\times$ denser slow wind, `coulomb_loss_fac = 2.0`).
     - **Dominant pathway is path lengthening, NOT dip scattering:** Field-line path lengthening alone (`C_drag_path_only`, $\lambda_{\rm SB}=1.5$) produces **$-10.30\%$** (**$78\text{–}97\%$** of the total PSP-window reduction!), while counter-streaming dip whistlers alone (`E1_drag_dips_only_dBw003`) produce **$-1.64\%$** ($-2.50\%$ incremental on top of path lengthening in `D2`, $-2.87\%$ in `D3`). Radial slope steepens modestly from $\alpha_q = 2.040$ (conservative) to $2.094$ (`B_drag_ref`) $\to$ $2.126$ (`C_drag`) $\to$ $2.141$ (`D2_drag`) $\to$ $2.218$ ($2\times$ dense wind; still shallower than Halekas+2021's $r^{-2.4\text{ to }-3.0}$, reflecting omitted core-cooling/instability regulation).
   - **Critical threshold maps (`fig3_critical_threshold_contours.png`, dips only, excl. path lengthening; computed on $n_\mu=48, n_W=8$):**
     - In the PSP window ($28\text{–}65\,R_\odot$), conservative $|\Delta q_e(1\text{ au})|$ never exceeds $0.01\%$ (`0.0082%` max) across the full scanned grid $f_{\rm eff}\in[0.01,2.0],\,\delta B_w/B_0\in[0.002,0.10]$ (extended to $1\text{ au}$: max $1.16\%$).
     - With core-thermalizing drag, dip scattering alone gives $0.14\text{–}6.30\%$ drop in the PSP window ($0.16\text{–}1.92\%$ at the nearest grid node $f_{\rm eff}=0.0687$ to nominal $0.15\times 0.50=0.075$); reaching **$10\%$ from dips alone** requires extending counter-streaming waves to $1\text{ au}$ **along the tradeoff curve** ($f_{\rm eff}\approx 0.763$ at $\delta B_w/B_0=0.10$, $1.236$ at $\delta B_w/B_0\ge 0.024$, and $2.0$ at $\delta B_w/B_0\approx 0.017$).
     - Conversely, for local anisotropy $\langle\mu\rangle(0.3\text{ au})$ (and `PAW_300`), the **$10\%$ contour crosses directly through the observed PSP range** (nearest grid node $f_{\rm eff}=0.0687$, $\delta B_w/B_0 \approx 0.010$; reaching $20\text{–}22\%$ at $\delta B_w/B_0 = 0.03\text{–}0.10$, and $+1.6^\circ\text{ to }+72.5^\circ$ broadening across the grid).

---

## 2. Observational Inputs Extracted Exclusively From Opened Primary Sources

| Quantity | Value / Scaling Used | Primary Opened Source |
|---|---|---|
| Switchback filling fraction $P_{\rm SB}(r)$ | $0.15\,(r/10\,R_\odot)^{0.8}$ ($15\%\to 50\%$ across $10\text{–}55\,R_\odot$), capped at $0.50$ | Li et al. (2026), [arXiv:2607.10516](https://arxiv.org/html/2607.10516) |
| Local occurrence rate $\nu_{\rm SB}(r)$ | $0.8\,(r/10\,R_\odot)^{0.3}$ per $10^6\text{ km}$ ($0.8\to 1.33$), plateaued $>55\,R_\odot$; Pecora ramp sensitivity tested | Li et al. (2026) & Pecora et al. (2022), [arXiv:2202.04216](https://arxiv.org/html/2202.04216) |
| Dips per switchback $N_{\rm dips/SB}$ | $2$ (leading + trailing boundary); $\kappa_{\rm fold}=1.0$ ($\lambda_{\rm SB}=1+P_{\rm SB}\le 1.5$, cf. $1.6\,r$ in Colomban+2024) | Geometry; sensitivity $\kappa_{\rm fold}\in\{0.5,1,2\}$ |
| Whistler-in-switchback fraction $f_{\rm wh|dip}$ | $0.15$ (swept $f_{\rm eff}\in[0.01,2.0]$) | Jagarlamudi+2021 cited in Badman+2026 §4.2.6, [arXiv:2601.04165](https://arxiv.org/html/2601.04165) |
| Whistler frequency & angle | $100\text{–}300\text{ Hz}$ ($0.05\text{–}0.2\,f_{ce}$); $\theta>50^\circ$ is $<1\%$ (SolO: $92.5\% \le 15^\circ$, $0.5\% > 45^\circ$) | Badman+2026; Colomban+2024, [arXiv:2402.06016](https://arxiv.org/html/2402.06016) |
| Inner radial cutoff for narrowband whistlers | Rarely observed inside $\sim 28\,R_\odot$ ($0.13\text{ au}$) | Cattell et al. (2022), [arXiv:2111.03619](https://arxiv.org/abs/2111.03619) (abs) |
| Counter-streaming fraction & dip association | At $0.2\text{ au}$: $\omega_{pe}/\Omega_{ce}\simeq 87$, mean $B_w\simeq 0.33\text{ nT}$ ($\delta B_w/B_0\sim 0.005$), $\ge 50\%$ counter-streaming ($80\%$ in $>5\%$ dips); beyond $0.3\text{ au}$ quasi-absent (sunward waves sit in polarity-reversing SBs) | Colomban et al. (2024), [arXiv:2402.06016](https://arxiv.org/html/2402.06016) |
| Intense dip-whistler packet amplitude | Peak $2\text{–}4\text{ nT}$ (Agapitov+2020) and $4\text{–}7\text{ nT}$ ($\delta B_w/B_0\sim 0.03\text{–}0.10$, $\sim 0.2\text{ s}$ snapshots) | Agapitov+2020 [arXiv:2002.09837](https://arxiv.org/abs/2002.09837) (abs); Cattell+2021 [arXiv:2101.05098](https://arxiv.org/pdf/2101.05098) |
| Background strahl broadening & electron scaling | $\sim 10^\circ/0.25\text{ au}$ ($0.5\text{–}1\text{ au}$, $300\text{ eV}$); $q_e\propto r^{-2.4\text{ to }-3.0}$, $T_e\propto r^{-0.5}$, $\langle E_s\rangle\approx 173\text{ eV}$ | Colomban+2024; Halekas+2020 [arXiv:1912.02216](https://arxiv.org/html/1912.02216) & 2021 [arXiv:2010.10302](https://arxiv.org/html/2010.10302) |
| Switchback intactness | Electron intensities inside/outside SBs agree within $0.95\text{–}1.05$ | Huang et al. (2023), [arXiv:2306.04773](https://arxiv.org/html/2306.04773) |

*(Paywalled/unopened papers — e.g. Vo et al. 2024 ApJL 970 L38, Coburn et al. 2026 SSR — are NOT quoted for internal numbers; $\eta_{\rm dip}$ is derived directly from first-principles Boris simulation instead.)*

---

## 3. Governing Equations & Numerical Methods

### 3.1 Stage 1: Relativistic Boris Test-Particle Pusher (`boris_dip_scattering.py`)
Units: $\tilde t = \Omega_{ce0} t$, $\tilde z = z/d_{e0}$ ($d_{e0}=c/\omega_{pe0}$), $\tilde{\mathbf{v}}=\mathbf{v}/v_{Ae0}$, $\tilde c = \omega_{pe0}/\Omega_{ce0} = 87$. The paraxial background magnetic dip is exactly divergence-free ($\nabla\cdot\mathbf{B}=0$):
$$\tilde B_z(\tilde z) = 1 - \Delta_B\,\mathrm{sech}^2(\tilde z/L_{\rm dip}), \qquad \tilde B_{x,y} = -\frac{1}{2}\tilde x_{x,y}\,\frac{d\tilde B_z}{d\tilde z}.$$
Broadband ($M=9$ equal-RMS modes spanning $\tilde\omega\in[0.05,0.18]$) and monochromatic ($\tilde\omega=0.10$) parallel cold-plasma R-mode whistler packets ($\tilde k_m^2 = \tilde\omega_m^2/\tilde c^2 + \tilde\omega_m/(\tilde B_z-\tilde\omega_m)$, WKB Poynting envelope $\sqrt{v_g(0)/v_g(\tilde z)}\exp(-\tilde z^2/2\sigma_z^2)$) are derived from the Coulomb-gauge vector potential $\mathbf{A}_{w,m} = g_m(\tilde z)[-\sin\Phi_m\,\hat{\mathbf{x}}+\cos\Phi_m\,\hat{\mathbf{y}}]$ with $g_m=\delta\tilde B_{w,m}/(s_k\tilde k_m)$ and $\Phi_m=\tilde\omega_m\tilde t - s_k\int_0^{\tilde z}\tilde k_m\,dz'-\psi_m$, guaranteeing $\nabla\cdot\mathbf{B}_w=\nabla\cdot\mathbf{E}_w=0$ and $\nabla\times\mathbf{E}_w = -\partial_t\mathbf{B}_w$ identically (including the $g_m'$ envelope curl term). Guiding centers are initialized on-axis ($x_g=y_g=0$) with uniformly randomized gyrophases and arrival times, integrated by relativistic Boris (Numba, 2 threads) using a renormalized complex phasor recurrence and $16{,}385$-point phase tables.

### 3.2 Stage 2: Exact Conservative Total-Energy Focused-Transport PDE (`strahl_fp_transport.py`)
In total energy $W = K(s) + \Psi(s)$ ($K=\frac{1}{2}m_e v^2$, $d\Psi/ds = e E_\parallel = 0.8(2+\alpha_T)k_B T_e/r\,/(ds/dr)$, giving $\Psi(1\text{ au})=174.6\text{ eV}$), the steady-state focused-transport equation decouples across $W$:
$$\frac{\partial}{\partial s}\!\left[\mu\frac{v^2}{B}f\right] + \frac{\partial}{\partial\mu}\!\left[\frac{1-\mu^2}{2}\frac{v^2}{B}\!\left(-\frac{d\ln B}{ds}+\frac{d\ln K}{ds}\right)f\right] = \frac{\partial}{\partial\mu}\!\left[\frac{v}{B}D_{\mu\mu}(r,v,\mu)\frac{\partial f}{\partial\mu}\right] - \nu_{\rm loss}(r,K)\frac{v}{B}f.$$
Strict upwind finite-volume fluxes in $s$ and $\mu$ with centered $\mu$-diffusion form a diagonally dominant M-matrix (unconditional positivity $f\ge 0$, exact discrete cell-face flux conservation to $10^{-15}\text{–}10^{-14}$ when $\nu_{\rm loss}=0$). We solve the full $\mu\in[-1,1]$ two-point BVP by direct sparse LU (`spsolve`) on $N_W$ Gauss–Legendre nodes covering $K(1\text{ au})\in[40,1200]\text{ eV}$ with $f_0(K_0,\mu>0)=\exp(-K_0/95\text{ eV})\exp(-\sin^2\alpha/(20^\circ)^2)$ at $10\,R_\odot$ and absorbing sunward BC at $1\text{ au}$. Total diffusion sums Lorentz+e–e Coulomb deflection ($Z_{\rm eff}=1$, $\ln\Lambda=24$), calibrated background whistlers ($\nu_{\rm bg}=1.0\times 10^{-5}(K/300\text{ eV})^{-0.5}\text{ s}^{-1}$), and Stage-1 interpolated switchback-dip diffusion $D_{\mu\mu}^{\rm SB} = \frac{1}{2}(N_{\rm dips/SB}\nu_{\rm SB}v|\mu|)f_{\rm wh|dip}g_{\rm cs}(r)\langle(\Delta\mu)^2\rangle_{\rm dip}^{\rm Boris}$. (Background profile at $r=[10, 28, 35.7, 43, 65, 107.5, 215]\,R_\odot$: $n_e=[3699, 472, 290, 200, 87.6, 32.0, 8.0]\text{ cm}^{-3}$, $B=[1389, 179, 111, 76.7, 34.5, 13.6, 4.40]\text{ nT}$, $T_e=[55.6, 33.3, 29.5, 26.8, 21.8, 17.0, 12.0]\text{ eV}$, $\omega_{pe}/\Omega_{ce}=[14.0, 39.0, 49.4, 59.1, 87.0, 133, 206]$ — note $\omega_{pe}/\Omega_{ce}$ reaches `59.1` at $0.20\text{ au}$ / $43\,R_\odot$ and `87.0` at $0.30\text{ au}$ / $65\,R_\odot$, while the Stage-1 lookup table is fixed at $87$. Coupling note: `ds_cell = dr_cell * ds_dr_sb` multiplies `gamma_dip = N_dips*nu_sb*v*|mu|` by $\lambda_{\rm SB}=1.34\text{–}1.50$, i.e. counting $1.34\text{–}1.50\times$ more dips if $\nu_{\rm SB}$ is referenced per radial/flow km rather than arc-length km; this does not affect `C_drag_path_only`.) The slowing-down ablation uses the exact high-speed Chandrasekhar drag on $f\propto e^{-K/T_{\rm loss}}$: $\nu_{\rm loss} = (\Gamma_{ee}/v^3)(2K/T_{\rm loss})$ with $T_{\rm loss}=95\text{ eV}$.

---

## 4. Verification Against Exact Limits & Benchmarks

### 4.1 Stage 1 Boris Self-Tests (`boris_dip_results.json`)
- **Waves off in $\Delta B_{\rm dip}=0.30$ dip ($300\text{ eV}$):** energy error $\max(\Delta E/E)_{\rm rms} = \mathbf{6.935\times 10^{-14}}$; at $L_{\rm dip}=100\,d_e$, adiabatic $\max\Delta\mu_{\rm rms}=2.342\times 10^{-8}$ and $\max|\Delta(\mu_B)|/\mu_B = 3.632\times 10^{-5}$; at sharp $L_{\rm dip}=10\,d_e$, non-adiabatic curvature scattering turns on ($\Delta\mu_{\rm rms}=6.467\times 10^{-3}$, $|\Delta\mu_B|/\mu_B=2.380\times 10^{-2}$).
- **Uniform-field plane wave ($\tilde\omega=0.10,\delta B_w/B_0=0.01$):** Galilean wave-frame energy relative error $2.928\times 10^{-5}$ ($O(v v_{\rm ph}/c^2)$).
- **Exact closed-form linear-impulse variance ($\Delta B_{\rm dip}=0, E_{\rm res}=304.07\text{ eV}, \mu_0=0.90, \sigma_z=30\,d_e$):**

| $\delta B_w/B_0$ | Boris $\langle(\Delta\mu)^2\rangle$ | Exact analytic | Ratio | $\Delta\alpha_{\rm rms}$ (deg) |
|---|---|---|---|---|
| $10^{-4}$ | $8.719\times 10^{-7}$ | $8.755\times 10^{-7}$ | **0.9958** | $0.123^\circ$ |
| $3\times 10^{-4}$ | $7.845\times 10^{-6}$ | $7.880\times 10^{-6}$ | **0.9955** | $0.368^\circ$ |
| $10^{-3}$ | $8.705\times 10^{-5}$ | $8.755\times 10^{-5}$ | **0.9942** | $1.225^\circ$ |
| $3\times 10^{-3}$ | $7.758\times 10^{-4}$ | $7.880\times 10^{-4}$ | **0.9845** | $3.609^\circ$ |
| $10^{-2}$ | $6.065\times 10^{-3}$ | $8.755\times 10^{-3}$ | 0.6927 | $9.604^\circ$ |
| $3\times 10^{-2}$ | $7.212\times 10^{-3}$ | $7.880\times 10^{-2}$ | 0.0915 | $9.321^\circ$ |

### 4.2 Stage 2 Exospheric Collisionless Benchmark (`fp_transport_results.json`)
With $D_{\mu\mu}=0, \Psi=0$, narrow beam injected at $\alpha_0=30^\circ$ ($320\times 256$ grid): cell-face flux conservation error **$3.041\times 10^{-15}$**, $\min f = 0.000$. Exact adiabatic focusing $\sin\alpha = \sin 30^\circ\sqrt{B(r)/B(10\,R_\odot)}$ vs. numerical $\alpha_{\rm rms}$: $r=0.10\text{ au}$: $13.42^\circ$ vs. $14.35^\circ$; $0.20\text{ au}$: $6.73^\circ$ vs. $8.43^\circ$; $0.50\text{ au}$: $2.84^\circ$ vs. $5.81^\circ$; $1.00\text{ au}$: $1.61^\circ$ vs. $5.32^\circ$ (residual floor set by first-order upwind diffusion at extreme collimation $<6^\circ$, negligible for physical $\text{PAW}\ge 15^\circ$).

---

## 5. Main Quantitative Tables & Figures

Figures generated by `make_figures.py`: `fig1_boris_validation_and_eta.png`, `fig2_radial_heatflux_and_ablations.png`, `fig3_critical_threshold_contours.png`, `fig4_convergence_and_sensitivity.png`.

### 5.1 Stage 1 Broadband Enhancement $\eta_{\rm dip}$ & Single-Dip $\Delta\alpha_{\rm rms}$ ($L_{\rm dip}=100\,d_e, \sigma_z=80\,d_e, \omega_{pe}/\Omega_{ce}=87$)
| $E$ (eV) | $\delta B_w/B_0$ | $\Delta B=0$ ($\Delta\alpha$) | $\Delta B=0.15$ ($\eta, \Delta\alpha$) | $\Delta B=0.30$ ($\eta, \Delta\alpha$) | $\Delta B=0.50$ ($\eta, \Delta\alpha$) |
|---|---|---|---|---|---|
| 100 | $10^{-3}$ | $0.11^\circ$ | $505.8$ ($1.78^\circ$) | **$598.5$ ($1.90^\circ$)** | $415.9$ ($1.39^\circ$) |
| 100 | $10^{-2}$ | $0.83^\circ$ | $1075.1$ ($14.10^\circ$) | **$2471.9$ ($18.66^\circ$)** | $1919.8$ ($17.07^\circ$) |
| 100 | $3\times 10^{-2}$ | $3.85^\circ$ | $181.3$ ($20.84^\circ$) | **$536.3$ ($36.98^\circ$)** | $487.3$ ($37.71^\circ$) |
| 100 | $10^{-1}$ | $11.32^\circ$ | $5.04$ ($19.96^\circ$) | $17.78$ ($38.13^\circ$) | $14.42$ ($38.25^\circ$) |
| 300 | $10^{-3}$ | $0.80^\circ$ | $1.070$ ($0.90^\circ$) | $0.880$ ($0.66^\circ$) | $0.111$ ($0.31^\circ$) |
| 300 | $10^{-2}$ | $8.99^\circ$ | $0.992$ ($9.26^\circ$) | $0.816$ ($7.22^\circ$) | $0.081$ ($3.19^\circ$) |
| 300 | $3\times 10^{-2}$ | $23.27^\circ$ | $1.532$ ($27.61^\circ$) | **$1.345$ ($29.44^\circ$)** | $0.203$ ($11.07^\circ$) |
| 300 | $10^{-1}$ | $24.83^\circ$ | $1.760$ ($34.62^\circ$) | **$1.607$ ($35.88^\circ$)** | $1.301$ ($35.13^\circ$) |
| 700 | $10^{-2}$ | $5.09^\circ$ | $0.092$ ($1.28^\circ$) | $0.015$ ($0.51^\circ$) | $0.003$ ($0.23^\circ$) |
| 1000 | $10^{-2}$ | $0.55^\circ$ | $0.006$ ($0.04^\circ$) | $0.001$ ($0.02^\circ$) | $0.001$ ($0.02^\circ$) |

*(Monochromatic resonance-sweeping demo at $\omega=0.10, \mu_0=0.90, \Delta B=0.30$: $200\text{ eV}$ jumps $0.00045^\circ\to 13.10^\circ$ ($1.13\times 10^9\times$ variance), $100\text{ eV}$ jumps $8.5\times 10^{-6\circ}\to 16.18^\circ$, while $300\text{ eV}$ drops $6.08^\circ\to 1.69^\circ$.)*

### 5.2 Stage 2 Focused-Transport Ablations ($160\times 64\times 12$, $\nu_{\rm bg,ref}=1.0\times 10^{-5}\text{ s}^{-1}$)
| Case | $q_e(1\text{ au})/q_0$ | $\Delta q_e(1\text{ au})$ vs. ref | $\alpha_q$ ($0.13\text{–}1\text{ au}$) | $\text{PAW}_{300}$ ($0.3 / 1\text{ au}$) | $\Delta\langle\mu\rangle(0.3\text{ au})$ | Face-flux err |
|---|---|---|---|---|---|---|
| `A_coulomb_only` | $1.5340\times 10^{-3}$ | $+0.11\%$ | $2.040$ | $15.5^\circ / 14.8^\circ$ | $+4.45\%$ | $2.81\times 10^{-15}$ |
| `B_coulomb_plus_bg_whistler` (ref) | $1.5323\times 10^{-3}$ | $0.00\%$ | $2.040$ | $17.5^\circ / 25.3^\circ$ | $0.00\%$ | $3.13\times 10^{-15}$ |
| `C_bg_plus_path_len` | $1.5306\times 10^{-3}$ | $-0.11\%$ | $2.040$ | $19.4^\circ / 29.8^\circ$ | $-5.71\%$ | $1.13\times 10^{-14}$ |
| `E1_no_path_only_dips_dBw003` | $1.5323\times 10^{-3}$ | $-0.00\%$ | $2.040$ | $54.2^\circ / 27.6^\circ$ | $-20.80\%$ | $4.63\times 10^{-15}$ |
| `D4_full_psp_dBw0005_mean` | $1.5306\times 10^{-3}$ | $-0.11\%$ | $2.040$ | $19.6^\circ / 30.0^\circ$ | $-9.86\%$ | $1.17\times 10^{-14}$ |
| `D1_full_psp_dBw001` | $1.5306\times 10^{-3}$ | $-0.11\%$ | $2.040$ | $21.4^\circ / 30.7^\circ$ | $-18.57\%$ | $7.27\times 10^{-15}$ |
| `D2_full_psp_dBw003` | $1.5306\times 10^{-3}$ | $-0.11\%$ | $2.040$ | **$60.1^\circ / 32.0^\circ$** | **$-28.06\%$** | $1.21\times 10^{-14}$ |
| `D2_sym_psp_dBw003` | $1.5310\times 10^{-3}$ | $-0.09\%$ | $2.040$ | $60.1^\circ / 32.0^\circ$ | $-27.86\%$ | $1.37\times 10^{-14}$ |
| `D3_full_psp_dBw010_peak` | $1.5306\times 10^{-3}$ | $-0.11\%$ | $2.040$ | **$61.0^\circ / 32.1^\circ$** | **$-29.99\%$** | $7.66\times 10^{-15}$ |
| `E2_ext_to_1au_dBw001` | $1.5248\times 10^{-3}$ | $-0.49\%$ | $2.041$ | $21.4^\circ / 73.4^\circ$ | $-21.86\%$ | $3.16\times 10^{-14}$ |
| `E3_ext_to_1au_dBw003` | $1.5220\times 10^{-3}$ | $-0.68\%$ | $2.041$ | $60.1^\circ / 84.6^\circ$ | $-31.40\%$ | $1.33\times 10^{-14}$ |
| `E3_sym_ext_1au_dBw003` | $1.5217\times 10^{-3}$ | $-0.69\%$ | $2.043$ | $60.6^\circ / 82.7^\circ$ | $-39.72\%$ | $1.47\times 10^{-14}$ |
| `B_drag_ref` (core-therm. ref) | $1.1266\times 10^{-3}$ | $0.00\%$ | $2.094$ | $17.5^\circ / 25.3^\circ$ | $+1.38\%$ | N/A (loss) |
| `C_drag_path_only` | $1.0105\times 10^{-3}$ | **$-10.30\%$** | $2.126$ | $19.3^\circ / 29.8^\circ$ | $-1.88\%$ | N/A (loss) |
| `E1_drag_dips_only_dBw003` | $1.1081\times 10^{-3}$ | $-1.64\%$ | $2.103$ | $54.1^\circ / 27.6^\circ$ | $-19.11\%$ | N/A (loss) |
| `D4_drag_full_dBw0005` | $1.0069\times 10^{-3}$ | **$-10.62\%$** | $2.128$ | $19.6^\circ / 30.0^\circ$ | $-5.59\%$ | N/A (loss) |
| `D1_drag_full_dBw001` | $9.9770\times 10^{-4}$ | **$-11.44\%$** | $2.133$ | $21.4^\circ / 30.7^\circ$ | $-14.03\%$ | N/A (loss) |
| `D2_drag_full_dBw003` | $9.8234\times 10^{-4}$ | **$-12.80\%$** | $2.141$ | $59.9^\circ / 32.0^\circ$ | $-24.71\%$ | N/A (loss) |
| `D3_drag_full_dBw010` | $9.7816\times 10^{-4}$ | **$-13.18\%$** | $2.143$ | $60.8^\circ / 32.0^\circ$ | $-27.21\%$ | N/A (loss) |
| `E3_drag_ext_1au_dBw003` | $9.4213\times 10^{-4}$ | **$-16.37\%$** | $2.161$ | $59.9^\circ / 84.5^\circ$ | $-26.58\%$ | N/A (loss) |

*(Note: in the $2\times$ denser slow-wind ablation `coulomb_loss_fac=2.0`, `C_drag_path_only` gives $-17.46\%$ and `D2_drag_full_dBw003` gives $-21.31\%$, $\alpha_q: 2.140\to 2.218$. Ambipolar sensitivity $0.0\to 1.0$ shifts conservative $\alpha_q$ from $1.836\to 2.084$ while keeping $\Delta q_e$ within $-0.031\%$ to $-0.049\%$; $\kappa_{\rm fold}=0.5, 1, 2$ scales path-only $\Delta q_e$ linearly; `li2026_plateau`, `li2026_extrap`, and `pecora_ramp` agree to $0.0003\text{ pp}$ in the conservative model.)*

---

## 6. Convergence Tables (including +1 refinement beyond headline)

### 6.1 Stage 1 Boris Convergence ($300\text{ eV}, \Delta B_{\rm dip}=0.30, \delta B_w/B_0=0.01, L_{\rm dip}=100\,d_e$)
| Sweep | Setting | $\eta_{\rm dip}$ | $\Delta\alpha_{\rm dip}$ (deg) |
|---|---|---|---|
| $\Delta t\,\Omega_{ce}$ (`np=1024, zh=400`) | `0.30 / 0.16 / 0.10* / 0.05 (+1)` | `0.8231 / 0.8008 / 0.7885 / 0.7889` | `7.123 / 7.242 / 7.252 / 7.266` |
| $N_p/\mu$ (`dt=0.10, zh=400`) | `256 / 512 / 1024* / 2048 / 4096 (+1)` | `0.6578 / 0.8130 / 0.7885 / 0.7620 / 0.8287` | `7.024 / 7.389 / 7.252 / 7.312 / 7.364` |
| `seed` (`300..304`) | 5 realizations (mean $\pm$ std) | $0.770 \pm 0.067$ (`[0.687, 0.887]`) | $7.13^\circ \pm 0.08^\circ$ (`[7.05, 7.25]`) |
| `z_half` (`sd=300`) | `300 / 400* / 600` | `0.7872 / 0.7885 / 0.5430` | `7.323 / 7.252 / 6.704` |

*(Asterisk `*` marks headline setting. Timestep converges to $0.05\%$ in $\eta_{\rm dip}$ and $0.19\%$ in $\Delta\alpha_{\rm dip}$ from `0.10` to `0.05`. At `z_half=400`, single-realization 9-mode phase beating creates $\pm 0.067$ ($\pm 8.7\%$) population std (`ddof=0`; sample `ddof=1` is $\pm 0.075$) in $\eta_{\rm dip}$ and $\pm 0.084^\circ$ (`ddof=0`; `ddof=1`: $\pm 0.094^\circ$, $\pm 1.2\%$) in $\Delta\alpha_{\rm dip}$ across seeds `300..304`. Note: `boris_dip_results.json` stores only single seed `300` at `z_half=600` (`0.5430`, `6.704°`); an unstored auxiliary 5-seed check at `zh=600` gave $\eta=0.732\pm 0.212, \Delta\alpha=7.07^\circ\pm 0.40^\circ$, consistent with `zh=400` within phase-beating variance.)*

### 6.2 Stage 2 FP Grid Convergence (`D2` / `D2_drag` vs. `B` / `B_drag_ref`)
| Grid $(N_r\times N_\mu\times N_W)$ | $\Delta q_e(1\text{ au})$ cons. | $\Delta q_e(1\text{ au})$ drag | $\Delta\langle\mu\rangle(0.3\text{ au})$ | $\text{PAW}_{300}(0.3\text{ au})$ | Face-flux err |
|---|---|---|---|---|---|
| `80 × 32 × 8` | $-0.23\%$ | $-12.89\%$ | $-27.47\%$ | $60.4^\circ$ | $3.20\times 10^{-15}$ |
| `120 × 48 × 10` | $-0.15\%$ | $-12.81\%$ | $-27.58\%$ | $59.9^\circ$ | $4.26\times 10^{-15}$ |
| **`160 × 64 × 12` (headline)** | **$-0.11\%$** | **$-12.80\%$** | **$-28.06\%$** | **$60.1^\circ$** | **$1.21\times 10^{-14}$** |
| `240 × 96 × 16` | $-0.07\%$ | $-12.73\%$ | $-27.91\%$ | $59.7^\circ$ | $1.21\times 10^{-14}$ |
| `320 × 128 × 16` (+1) | $-0.05\%$ | $-12.72\%$ | $-28.02\%$ | $59.7^\circ$ | $1.12\times 10^{-14}$ |

Across $16\times$ grid refinement (`80×32×8` to `320×128×16`), $\Delta q_{e,\rm drag}$ changes by only **$0.08\text{ pp}$** beyond headline, $\Delta\langle\mu\rangle(0.3\text{ au})$ by **$0.04\text{ pp}$**, and $\text{PAW}_{300}(0.3\text{ au})$ by **$0.33^\circ$** (`60.1° -> 59.7°`; `PAW_300(1 au)` drifts $-1.5^\circ$, `32.05° -> 30.56°`). By contrast, conservative `dq_cons` scales as $O(1/N_r)$ (`-0.23% -> -0.15% -> -0.11% -> -0.07% -> -0.05%`, `dq*N_r ≈ -18.2 to -15.9`, tracking `max_node_err` `0.058 -> 0.022`), confirming it is first-order upwind error atop a physical PSP-window loss $\lesssim 0.01\%$.

---

## 7. Weakest Steps & What Remains Open

1. **Core-thermalizing energy drag is modeled as a linear Chandrasekhar sink, not a full 2D $(v,\mu)$ Fokker–Planck collision operator:** Real slowing-down shifts electrons downward in energy rather than removing them (conserving total electron number and supplying self-consistent core heating + zero-current drift). Consequently, the $-10.3\%$ to $-13.2\%$ drag suppression is a physically grounded leading-order estimate rather than a fully self-consistent core–halo–strahl solution.
2. **Parallel-only Stage-1 whistler packets, fixed $\omega_{pe}/\Omega_{ce}=87$ lookup table, and path-multiplied dip encounter rate:** Stage 1 simulates $k\parallel B_0$ R-mode waves (missing the $7.5\%$ slightly oblique $\theta\in[15^\circ,45^\circ]$ waves of Colomban+2024 that add $n=1,2$ diffusion across $\mu=0$), and excluding mirror-trapped electrons ($4.2\text{–}20.3\%$ at $100\text{–}300\text{ eV}, \delta B_w/B_0\ge 0.01$; $22.2\%$ max overall) biases `var_dmu` and $\eta_{\rm dip}$ downward by $1.14\text{–}1.76\times$ ($1.95\times$ at $700\text{ eV}, 10^{-1}$) relative to `dmu_rms_all^2`. Stage 2 applies the $\omega_{pe}/\Omega_{ce}=87$ table across $28\text{–}65\,R_\odot$ (where the background profile actually gives $\omega_{pe}/\Omega_{ce}=39.0$ at $28\,R_\odot$, $59.1$ at $43\,R_\odot / 0.20\text{ au}$, and $87.0$ at $65\,R_\odot / 0.30\text{ au}$), clamps `var_dmu` flat below $|\mu|=0.75$, and multiplies `gamma_dip` by $\lambda_{\rm SB}=1.34\text{–}1.50$ via `ds_cell` (potentially overcounting dips $1.34\text{–}1.50\times$ if $\nu_{\rm SB}$ is per radial km rather than arc-length km; `C_drag_path_only` is unaffected). Threshold maps (`fig3`) use coarser $n_\mu=48, n_W=8$.
3. **Observational parameter uncertainty & radial extrapolation:** Conditional whistler-in-dip occurrence $f_{\rm wh|dip}$ is proxied by Jagarlamudi+2021's $0.15$ across all switchbacks; dip depth/width distributions across PSP E01–E24 are parameterized rather than binned directly; $\lambda_{\rm SB}=1+P_{\rm SB}\kappa_{\rm fold}$ relies on Li+2026 capped at $P_{\rm SB}\le 0.50$.
4. **Still open:** Full 2D $(v,\mu)$ energy-conserving kinetic transport coupled to an evolving thermal core, self-consistent oblique dip-whistler PIC simulations (including nonlinear trapping/re-emission), and direct PSP E01–E24 statistical measurement of conditional $(f_{\rm wh|dip}, \Delta B_{\rm dip}, L_{\rm dip}, \delta B_w/B_0)$ joint distributions.

---

## 8. Reproduction Command

All scripts use ≤ 2 CPU cores/threads (`numpy`, `scipy`, `numba`, `matplotlib`):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 -u submission/PC-005910/boris_dip_scattering.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 -u submission/PC-005910/strahl_fp_transport.py && \
python3 submission/PC-005910/make_figures.py
```

Total runtime: ~10.5 min on 2 cores (`boris_dip_scattering.py`: 348.3 s; `strahl_fp_transport.py`: 281.3 s; `make_figures.py`: ~2 s).

---

## 9. Opened References

1. **Li, X., et al. (2026)**, *ApJ*, PSP E01–E24 radial evolution of magnetic switchbacks ($10\text{–}55\,R_\odot$), [arXiv:2607.10516](https://arxiv.org/html/2607.10516) (opened HTML).
2. **Badman, S. T., et al. (2026)**, *Space Sci. Rev.* 222, 14, §4.2.6, [arXiv:2601.04165](https://arxiv.org/html/2601.04165) (opened HTML).
3. **Colomban, L., et al. (2024)**, *A&A* 684, A143, Solar Orbiter & PSP strahl scattering by whistlers, [arXiv:2402.06016](https://arxiv.org/html/2402.06016) (opened HTML).
4. **Halekas, J. S., et al. (2021)**, *A&A* 650, A15, Electron heat flux in the near-Sun environment, [arXiv:2010.10302](https://arxiv.org/html/2010.10302) (opened HTML).
5. **Halekas, J. S., et al. (2020)**, *ApJS* 246, 22, Electrons in the young solar wind, [arXiv:1912.02216](https://arxiv.org/html/1912.02216) (opened HTML).
6. **Pecora, F., et al. (2022)**, *ApJL* 929, L10, Switchback radial evolution PSP–Wind, [arXiv:2202.04216](https://arxiv.org/html/2202.04216) (opened HTML).
7. **Huang, J., et al. (2023)**, *ApJ*, Electron intensities inside/outside switchbacks, [arXiv:2306.04773](https://arxiv.org/html/2306.04773) (opened HTML).
8. **Cattell, C., et al. (2021)**, *ApJL* 911, L29, Coherent whistler packets in PSP switchbacks, [arXiv:2101.05098](https://arxiv.org/pdf/2101.05098) (opened PDF).
9. **Cattell, C., et al. (2022)**, *ApJL* 924, L33, Radial occurrence of narrowband whistlers inside $28\,R_\odot$, [arXiv:2111.03619](https://arxiv.org/abs/2111.03619) (abstract opened).
10. **Agapitov, O. V., et al. (2020)**, *ApJL* 891, L20, Sunward whistlers in magnetic dips at $35.7\,R_\odot$, [arXiv:2002.09837](https://arxiv.org/abs/2002.09837) (abstract opened).
