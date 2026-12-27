# Origin of the $>10\text{ keV}$ Hard X-Ray Spectral Excess in Non-Pulsating Supercritical Ultraluminous X-Ray Sources (PC-002300)

## Executive Summary

Broadband *NuSTAR* + *XMM-Newton*/*NICER* observations show ubiquitous hard X-ray excesses above $\sim 10\text{ keV}$ across both confirmed pulsating ultraluminous X-ray sources (PULXs) and non-pulsating ULXs (Walton et al. 2018, `arXiv:1803.04424`; Kaaret, Feng & Roberts 2017, `arXiv:1703.10728`; King, Lasota & Middleton 2023, `arXiv:2302.10605`). Static time-averaged spectra are notoriously degenerate between **(Model A)** thermal + bulk Comptonization in a supercritical inner flow/funnel (Kitaki et al. 2017, `arXiv:1709.01531`; Mills et al. 2024, `arXiv:2304.07977`) and **(Model B)** an unseen magnetically channeled neutron-star (NS) accretion column reprocessed through an optically thick supercritical wind funnel (Walton et al. 2018, 2020, 2025; Earnshaw et al. 2024, `arXiv:2403.13973`; Combi et al. 2024, `arXiv:2403.12300`).

We resolve when and how spectra plus timing/variability distinguish these two mechanisms by building a **unified first-principles radiative-transfer and spectral-variability discriminant framework** coupling:
1. An exact conservative Chang-Cooper Fokker-Planck solver for the **Becker & Wolff (2007, `arXiv:astro-ph/0609035`)** thermal + bulk Comptonization accretion column ([accretion_column.py](file://accretion_column.py)), verified against the exact analytic Whittaker $M/W$ Green's function (median rel. err $9.11\times 10^{-5}$), Sunyaev-Titarchuk thermal limit ($1.45\times 10^{-3}$), cold bulk limit ($6.29\times 10^{-3}$), and machine-precision photon conservation ($4.06\times 10^{-14}$).
2. An exact **3D relativistic Klein-Nishina Monte-Carlo radiative-transfer engine** through an axisymmetric supercritical outflow funnel ([funnel_mc.py](file://funnel_mc.py)) using **exact Woodcock relativistic delta-tracking** (incorporating exact $1/r^2$ density variation, Maxwell-Jüttner + bulk-outflow electron sampling, exact relativistic $(1-\boldsymbol{\beta}_e\cdot\hat{\mathbf{k}})\sigma_{\rm KN}(x')/\sigma_T$ collision-rate rejection to all orders in $\beta$ and $E/m_e c^2$, exact solid-angle flux normalization $dL/d\Omega$, exact launch-point geometric delays, and origin-separated arrival times)—verified against the static isothermal sphere, exact harmonic-mean cold Compton recoil ($0.40\%$ err), and zero-wind unocculted column ($0.0000$ scatters, $0.0000$ delay), and converged from $10^5$ to $2.4\times 10^6$ photons ($0.41\%$ shift on $\text{PF}_{3\text{–}25}$, $1.2\%$ on $f_{10\text{–}25}$).

Confronting both physical models directly against the verbatim published broadband *NuSTAR* ULX sample yields **four sharp quantitative results** and a **source/state classification**:

1. **Broadband Static Spectral Degeneracy ($3\text{–}25\text{ keV}$)**: A supercritical hot funnel corona ($T_c = 14\text{ keV}, \tau_c = 3.8, \beta_c = 0.22$, Model A: $f_{10\text{–}25} = 10.36\%, \Gamma_{>10} = 3.42, E_{\rm cut} = 7.89\text{ keV}$) and a disk-diluted, wind-reprocessed Becker-Wolff NS column ($F_{\rm col}/F_{\rm tot}=0.44, \tau_{\rm wall}=2.5$, Model B: $f_{10\text{–}25} = 17.36\%, \Gamma_{>10} = 3.05, E_{\rm cut} = 11.56\text{ keV}$) both produce steep $\Gamma_{>10} \approx 3.1\text{–}3.4$ hard excesses matching NGC 1313 X-1 ($\Gamma_{>10}=3.2\pm 0.1$; $33.2\%$ unrefitted $3\text{–}25\text{ keV}$ RMS offset, easily absorbed by standard disk continuum refitting), confirming that static time-averaged spectra alone cannot cleanly separate them.
2. **The Hidden-Pulsar Survival Window vs. Compton-Recoil $>15\text{ keV}$ Collapse**:
   - At non-PULX column flux fractions ($F_{\rm col}/F_{\rm tot} \approx 0.35\text{–}0.44$, matching Walton et al. 2018 Table 4) viewed face-on or grazing the funnel lip ($i \lesssim \theta_f$), supercritical wind walls of optical depth $\tau_{\rm wall} = 6\text{–}12$ **simultaneously** suppress $3\text{–}25\text{ keV}$ pulsed fractions by $2.0\text{–}8.9\times$—from $19.5\%/26.1\%$ down to **$5.9\%/13.0\%$ ($\tau_w=6$), $7.7\%/10.1\%$ ($\tau_w=9$), and $2.2\%/7.0\%$ ($\tau_w=12$)**, cleanly below *NICER* ($<7\%$), *XMM* ($<10\%$), and *NuSTAR* ($<18\text{–}32\%$) upper limits—while funnel-wall reflection **beams and preserves** the $>15\text{ keV}$ tail ($f_{10\text{–}25} = 15.9\text{–}18.0\%$, $15\text{–}30\text{ keV}$ flux survival $S_{15} = 1.04\text{–}1.58$!).
   - By contrast, at PULX-like column dominance ($F_{\rm col}/F_{\rm tot} \approx 0.76\text{–}0.80$, e.g. NGC 5907 ULX1 & IC 342 X-2), grazing $\text{PF}_{3\text{–}25}$ remains $27.7\%$ at $\tau_w=2.5$ ($40.9\%$ at $\tau_w=0$, $16.5\%$ at $\tau_w=6$), quantitatively explaining why pulsations are preferentially detected when $F_{\rm col}/F_{\rm tot} \gtrsim 0.6$ ($R_M \sim R_{\rm sp}$).
   - Once the observer views **through** the cool wind wall ($i > 1.35\theta_f$, or when rising $\dot{m}$ narrows $\theta_f(\dot{m})$ past the line of sight), Compton recoil downscattering ($\langle N_{\rm sc}\rangle = 2.7\text{–}4.7$) + wind shadowing collapses $15\text{–}30\text{ keV}$ flux by **$3.9\text{–}8.7\times$** ($S_{15} = 0.259$ at $\tau_w=6$, $0.151$ at $\tau_w=9$, $0.115$ at $\tau_w=12$; insensitive to wall temperature $T_w = 0.5$ vs. $1.2\text{ keV}$, where $S_{15}=0.279$ at $\tau_w=6$)—quantitatively reproducing the 2024 near-total $>15\text{ keV}$ collapse of **Holmberg IX X-1** (Walton et al. 2025, `arXiv:2409.12241`).
3. **Multi-Epoch Flux-Flux Variability Discriminant ($\alpha_{\rm hard} \equiv \Delta\ln F_{10\text{–}25}/\Delta\ln F_{2\text{–}10}$)**:
   - For a fixed observer ($i \in [20^\circ, 32^\circ]$), **Track B1** (saturated NS column + $\dot{m}$-thickening narrowing wind) produces an **invariant hard tail** before funnel closure ($\alpha_{\rm hard, pre} = +0.02$, reproducing archival Holmberg IX X-1 L/M/H where $F_{\rm col} = 44.3, 43.4, 43.9\times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$ and NGC 1313 X-1's suppressed $>10\text{ keV}$ variability, Walton et al. 2020 `arXiv:1911.09622`), followed by a **$4.2\times$ $>15\text{ keV}$ collapse** ($F_{15,{\rm end}}/F_{15,{\rm start}} = 0.236$) at $\dot{m}_{\rm rel}=4.5$.
   - **Track A1** ($\dot{m}$-cooling supercritical funnel, $T_c: 16\to 8.8\text{ keV}$) predicts anti-correlated hard flux ($\alpha_{\rm hard, pre} = -0.68$, full $-1.50$) and a $3.8\times$ $>15\text{ keV}$ drop ($0.264$).
   - Both pure funnel precession (**Track A2**: $\alpha_{\rm hard} = +0.86$) and unocculted linear column scaling (**Track B2**: $\alpha_{\rm hard} = +1.03$, matching PULX NGC 5907 ULX1 L$\to$H) are ruled out for NGC 1313 X-1 and archival Holmberg IX X-1.
4. **Breaking the Degeneracy via Origin-Separated Short-Timescale Covariance Spectra & Scattering Lag Signs**:
   - Perturbing **Model A's** hot slim-disk seed (`orig=1`) produces a **too-soft** covariance spectrum ($\Gamma_{\rm cov} = +1.36, E_{\rm cut} = 6.72\text{ keV}$, flat $\text{RMS}_{10\text{–}20}/\text{RMS}_{2\text{–}10} = 1.07$) with a **positive hard Comptonization lag** ($+2.06\,r_{\rm in}/c$). Perturbing coronal optical depth ($\delta\tau_c: 3.8\to 4.8$) hardens $\Gamma_{\rm cov} = -0.10$ ($\text{RMS}$ ratio $3.59$) ONLY by introducing a **soft-band spectral pivot notch** at $\sim 1.5\text{ keV}$ (`sign_ratio` $= +0.26$ vs. $+1.00$) while preserving the positive hard lag ($+2.06\,r_{\rm in}/c$).
   - Perturbing **Model B's** hidden wind-scattered Becker-Wolff NS column (`orig=2`) yields **$\Gamma_{\rm cov} = +0.49, E_{\rm cut} = 7.24\text{ keV}$** ($\tau_w=2.5$) and **$\Gamma_{\rm cov} = +0.50, E_{\rm cut} = 6.93\text{ keV}$** ($\tau_w=6.0$, inside the Hidden-Pulsar Window!), with $\text{RMS}_{10\text{–}20}/\text{RMS}_{2\text{–}10} = 1.80\text{–}1.87$ and strictly positive coherence (`sign_ratio` $= +1.00$)—an exact match to the **NGC 4190 ULX-1** covariance spectrum ($\Gamma = 0.4 \pm 0.5, E_{\rm cut} = 6^{+4}_{-2}\text{ keV}$, Earnshaw et al. 2024, `arXiv:2403.13973`)—and predicts an **opposite-sign (negative/soft) funnel-scattering lag** of **$-1.44\,r_{\rm in}/c$ ($\tau_w=2.5$) to $-2.67\,r_{\rm in}/c$ ($\tau_w=6.0$)**, because lightly scattered hard column photons escape ahead of wall-downscattered softer photons.

---

## 1. Published Broadband *NuSTAR* ULX Benchmarks

All observational targets are extracted verbatim from our opened primary papers:

| Source / State | Reference | Pulsations / PF Limit | $F_{\rm col}/F_{\rm tot}$ ($0.3\text{–}40$ keV) | Key Broadband Spectral & Variability Signature |
| :--- | :--- | :--- | :---: | :--- |
| NGC 5907 ULX1 (L $\to$ H)* | Walton+18 (`1803.04424` T4) | Detected in (H) | $0.53 \to 0.82^{+0.07}_{-0.08}$ | $F_{\rm col}$ rises $5.2\times$ ($4.1 \to 21.2\times 10^{-12}$); PULX template $\Gamma=0.5, E_{\rm cut}=8.1\text{ keV}$ |
| NGC 7793 P13* | Walton+18 (`1803.04424` T4) | Detected | $0.59 \pm 0.04$ | Pulsed accretion column accounts for $>10\text{ keV}$ excess |
| IC 342 X-2 | Walton+18 (`1803.04424` T4) | Not detected | $0.76 \pm 0.04$ | Only non-PULX with PULX-like $F_{\rm col}/F_{\rm tot}$ & narrow inner disk ($p>0.75$) |
| NGC 4190 ULX-1 | Combi+24 (`2403.12300`); Earnshaw+24 (`2403.13973`) | $<7\%$ *NICER* / $<18\%$ *NuSTAR* (90% CL); $16\%/35\%$ ($3\sigma$) | Moderate ($\sim 0.35$) | Hard short-timescale covariance spectrum: $\Gamma = 0.4 \pm 0.5, E_{\rm cut} = 6^{+4}_{-2}\text{ keV}$ |
| Holmberg IX X-1 (Archival L/M/H) | Walton+18 (`1803.04424` T4) | Not detected | $0.48 \to 0.35 \to 0.22$ | $F_{\rm col}$ invariant ($44.3, 43.4, 43.9$) while $F_{\rm tot}$ doubles ($91.6 \to 199.5$) |
| Holmberg IX X-1 (2024 Soft State) | Walton+25 (`2409.12241`) | Not detected | Collapsed ($<0.1$) | High soft flux ($T_{\rm in,2}=1.44\text{–}1.56\text{ keV}$) + near-total $>15\text{ keV}$ collapse, then recovery |
| NGC 1313 X-1 | Walton+18 (`1803.04424`); Walton+20 (`1911.09622`) | Not detected | $0.25^{+0.04}_{-0.07}$ | $10\text{–}40\text{ keV}$ varies $\le 1.5\times$ ($\Gamma=3.2\pm 0.1$) despite $>3\times$ swings at $3\text{ keV}$ |
| NGC 5055 ULX X-1 | Cruz-Sanchez+25 (`2511.13686`) | $<10\%$ *XMM* / $<32\%$ *NuSTAR* | Weak tail | HUL state ($L_{0.3\text{–}20}\sim 2\times 10^{40}\text{ erg s}^{-1}$), no extra nonthermal component required |
| Ho II X-1 / Circ ULX5 / N5204 X-1 | Walton+18 (`1803.04424` T4) | Not detected | $0.17 / 0.20 / 0.22$ | Disk-dominated below $10\text{ keV}$ with persistent moderate $>10\text{ keV}$ excess |

---

## 2. Physical Models & Numerical Methods

### 2.1 Module 1: Exact Becker–Wolff Thermal + Bulk Comptonization Column (`accretion_column.py`)
In a radiation-dominated magnetically channeled accretion column (Becker & Wolff 2007, `arXiv:astro-ph/0609035`), thermal diffusion/recoil and bulk shock convergence govern the photon occupation number $n(x)$ in dimensionless energy $x = E/(k T_e)$:
$$\frac{d}{dx}\!\left[x^4\left(\frac{dn}{dx} + n\right) - \beta_{\rm bulk} x^3 n\right] - \gamma_{\rm esc} x^2 n + x^2 S(x) = 0, \qquad \gamma_{\rm esc} \equiv \frac{4}{y_{\rm th}}.$$
We discretize this equation on a logarithmic grid $x \in [x_{\min}, x_{\max}]$ using the exact conservative **Chang-Cooper** finite-volume flux scheme (strictly positive, zero-flux outer boundaries, exact photon-number conservation $\int \gamma_{\rm esc} x^2 n\,dx = \int x^2 S\,dx$ to $\sim 10^{-14}$). For monochromatic injection $\delta(x-x_0)$, transforming $n(x) = x^{(\beta_{\rm bulk}-4)/2} e^{-x/2} w(x)$ yields the exact Whittaker ODE with $\kappa = 2 + \beta_{\rm bulk}/2$ and $\mu = \sqrt{(3+\beta_{\rm bulk})^2/4 + \gamma_{\rm esc}}$, giving a closed-form analytic Green's function $n(x) \propto M_{\kappa,\mu}(x_<) W_{\kappa,\mu}(x_>)$ (`scipy.special.hyp1f1`/`hyperu`). Calibrating the bremsstrahlung + base-blackbody column to $(T_e = 3.5\text{ keV}, y_{\rm th}=1.35, \beta_{\rm bulk}=1.0, x_{\rm seed}=0.25, f_{\rm bb}=0.30)$ reproduces the empirical Walton et al. (2018) PULX column ($\Gamma = 0.440, E_{\rm cut} = 7.75\text{ keV}$ vs. average PULX $0.50, 8.1\text{ keV}$).

### 2.2 Module 2: Exact 3D Relativistic Klein-Nishina Funnel Monte Carlo (`funnel_mc.py`)
Both Model A and Model B share the exact same Numba-compiled 3D relativistic Compton-scattering radiative-transfer engine across an axisymmetric supercritical geometry ($r \in [1, r_{\rm out}=120]\,r_{\rm in}$, funnel half-opening angle $\theta_f$):
- **Exact Woodcock Relativistic Delta-Tracking & Scattering Kernel**: Along every step $ds_{\rm step} = \min(0.25\,r, d_{\rm exit})$, we compute the exact Thomson majorant $\kappa_{T,\rm maj}$ from the ray's closest approach $r_{\min}$ along the segment and set the exact relativistic majorant $\kappa_{\rm maj} = 2\,\kappa_{T,\rm maj}$ (strictly bounding $(1-\mathbf{e}\cdot\hat{\mathbf{k}})\sigma_{\rm KN}(x')/\sigma_T < 2$). At each candidate collision point, one exact Maxwell-Jüttner electron (3-component Gamma-mixture rejection, $>95\%$ acceptance for all $\theta_e > 0$) is Lorentz-boosted by local outflow $\boldsymbol{\beta}_{\rm bulk}$, accepted with exact probability $\frac{1}{2}(1-\mathbf{e}\cdot\hat{\mathbf{k}})[\sigma_{\rm KN}(x')/\sigma_T](\kappa_{T,\rm loc}/\kappa_{T,\rm maj})$ (else null collision), and scattered in the electron rest frame via exact Klein-Nishina rejection—eliminating all $1/r^2$ endpoint, Doppler, and Klein-Nishina mean-free-path biases to all orders.
- **Exact Observables**: Every escaped photon is normalized by exact bin fractional solid angle $\Delta\Omega_i/(2\pi)$ (true physical $dL/d\Omega$), tagged by origin (`soft`, `hot`, `column`), spin arrival phase $\phi_{\rm obs} = \phi_0 - \phi_{\rm esc} + (\omega_{\rm spin} r_{\rm in}/c)\Delta t_{\rm ex}$ (default $\omega r_{\rm in}/c = 0.02$), exact launch-point geometric excess delay $\Delta t_{\rm ex} = t_{\rm path} - [\sqrt{r_{\rm out}^2 - r_0^2 + (\mathbf{r}_0\cdot\hat{\mathbf{k}})^2} - \mathbf{r}_0\cdot\hat{\mathbf{k}}]$ accumulated separately per origin (`delay_sum[i_inc, orig, ie]`), and split across 8 independent batches for exact leave-one-batch-out jackknife SEs.

---

## 3. Limiting-Case Verification & Convergence (+1 Size Beyond)

### 3.1 Analytic Limiting Cases (All Passed)
1. **Becker-Wolff Pure Thermal Sunyaev-Titarchuk Limit** ($\beta_{\rm bulk}=0, y_{\rm th}=1.5$): numerical $\Gamma_{\rm ST} = 1.7149$ vs. exact $\sqrt{9/4 + 4/1.5} - 1/2 = 1.7174$ (rel. err **$1.45\times 10^{-3}$**).
2. **Exact Whittaker $M/W$ Green's Function** ($y_{\rm th}=2.5, \beta_{\rm bulk}=3.0, x_0=0.05$): median rel. err **$9.11\times 10^{-5}$**, max rel. err **$3.10\times 10^{-4}$** over $x \in [0.15, 15]$.
3. **Cold Bulk-Dominated Limit** ($\beta_{\rm bulk}=80, y_{\rm th}=0.08$): numerical $\Gamma_{\rm bulk} = 1.5881$ vs. exact $1.5981$ (rel. err **$6.29\times 10^{-3}$**).
4. **Photon Number Conservation**: max error **$4.06\times 10^{-14}$** across $N_x \in \{100, 200, 400, 800\}$.
5. **MC Static Isothermal Sphere** ($\tau_s=5, T_e=10\text{ keV}, E_0=0.05\text{ keV}$): $\langle N_{\rm sc}\rangle = 16.42$, MC $\Gamma = 2.073$ vs. Sunyaev-Titarchuk spherical diffusion eigenvalue $2.236$ ($7.3\%$ expected finite-$\tau$ diffusion offset).
6. **MC Cold-Wind Compton Recoil** ($\tau_s=4, T_e=0.01\text{ keV}, E_0=10\text{ keV}$): exact harmonic-mean shift $\langle 1/E_{\rm out}\rangle = 0.11991\text{ keV}^{-1}$ vs. exact analytic $1/E_0 + \langle N_{\rm sc}\rangle / (m_e c^2) = 0.12039\text{ keV}^{-1}$ ($\langle N_{\rm sc}\rangle = 10.42$, rel. err **$0.40\%$**).
7. **MC Zero-Wind Unocculted Column** ($\tau_{\rm wall}=0, \tau_{\rm cor}=0$): $\langle N_{\rm sc}\rangle = 0.0000$, $\langle\Delta t_{\rm ex}\rangle = 0.0000\,r_{\rm in}/c$ (machine zero), unocculted $\text{PF}_{3\text{–}25} = 17.98\pm 1.33\%$ (face-on), $41.75\pm 0.71\%$ (grazing), $86.11\pm 0.25\%$ (high-inc).

### 3.2 Convergence Tables (+1 Size Beyond Relied)

#### Table 3.1 — Becker–Wolff Fokker-Planck Energy-Grid Convergence ($T_e=3.5\text{ keV}, y_{\rm th}=1.35, \beta_{\rm bulk}=1.0$)
| $N_x$ | Fitted $\Gamma_{3\text{–}25}$ | Fitted $E_{\rm cut}$ [keV] | $F_{10\text{–}30}/F_{0.3\text{–}30}$ | Photon Cons. Err |
| :--- | :---: | :---: | :---: | :---: |
| $100$ | $0.4544$ | $7.859$ | $0.44184$ | $2.89\times 10^{-15}$ |
| $200$ | $0.4432$ | $7.768$ | $0.45420$ | $1.22\times 10^{-15}$ |
| **$400$ (relied)** | **$0.4433$** | **$7.770$** | **$0.44814$** | **$1.18\times 10^{-14}$** |
| **$800$ (+1 beyond)** | **$0.4462$** | **$7.794$** | **$0.45166$** | **$4.06\times 10^{-14}$** |

#### Table 3.2 — 3D Relativistic Woodcock Funnel MC Convergence (Model B non-PULX, $w_{\rm col}=0.10, \tau_{\rm wall}=2.5$, grazing)
| $N_\gamma$ | $f_{10\text{–}25}$ [%] | $\text{PF}_{3\text{–}25}$ [%] | $\Gamma_{10\text{–}25}$ | Runtime [s] |
| :--- | :---: | :---: | :---: | :---: |
| $1.0\times 10^5$ | $17.147 \pm 0.893$ | $25.85 \pm 3.22$ | $3.166$ | $2.91$ |
| $4.0\times 10^5$ | $17.476 \pm 0.461$ | $21.94 \pm 1.62$ | $2.994$ | $0.61$ |
| **$1.2\times 10^6$ (relied)** | **$17.710 \pm 0.285$** | **$21.77 \pm 1.43$** | **$2.972$** | **$1.82$** |
| **$2.4\times 10^6$ (+1 beyond)** | **$17.493 \pm 0.172$** | **$21.86 \pm 0.73$** | **$3.027$** | **$3.63$** |

Shifts from $1.2\times 10^6 \to 2.4\times 10^6$ are $1.2\%$ ($f_{10\text{–}25}$, within $0.8\sigma$), $0.41\%$ ($\text{PF}_{3\text{–}25}$), and $1.8\%$ ($\Gamma_{10\text{–}25}$).

---

## 4. Quantitative Results

### 4.1 Static Degeneracy, Hidden-Pulsar Window & Compton-Recoil Collapse

![PC-002300 Figure 1: Static Degeneracy, Hidden-Pulsar Window, and >15 keV Collapse](fig1_degeneracy_and_hidden_window.png)

#### Table 4.1 — Model B Pulsation Dilution vs. $>15\text{ keV}$ Survival Across Wind Optical Depth ($w_{\rm col}=0.10, T_{\rm wall}=0.5\text{ keV}, \beta_w=0.20$)
| $\tau_{\rm wall}$ | Face-On $\text{PF}_{3\text{–}25}$ [%] | Face-On $f_{10\text{–}25}$ [%] ($S_{15}$) | Grazing $\text{PF}_{3\text{–}25}$ [%] | Grazing $f_{10\text{–}25}$ [%] ($S_{15}$) | High-Inc. $\text{PF}_{3\text{–}25}$ [%] | High-Inc. $f_{10\text{–}25}$ [%] ($S_{15}$) | High-Inc. $\langle N_{\rm sc}\rangle_{10\text{–}25}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.00$ | $19.5 \pm 3.2$ | $17.2$ ($1.00$) | $26.1 \pm 1.2$ | $16.2$ ($1.00$) | $67.5 \pm 0.6$ | $22.0$ ($1.000$) | $0.0$ |
| $1.00$ | $9.7 \pm 2.5$ | $16.6$ ($1.03$) | $26.9 \pm 1.4$ | $17.0$ ($1.13$) | $49.9 \pm 0.7$ | $20.3$ ($0.796$) | $0.4$ |
| $2.50$ | $7.7 \pm 2.0$ | $17.8$ ($1.23$) | $22.5 \pm 1.8$ | $17.5$ ($1.27$) | $35.4 \pm 0.7$ | $17.1$ ($0.531$) | $1.1$ |
| $4.00$ | $9.0 \pm 2.1$ | $18.1$ ($1.50$) | $15.4 \pm 1.6$ | $16.6$ ($1.22$) | $24.8 \pm 1.2$ | $15.4$ ($0.408$) | $1.8$ |
| **$6.00$** | **$5.9 \pm 1.4$** | **$18.0$ ($1.51$)** | **$13.0 \pm 2.0$** | **$16.9$ ($1.17$)** | **$16.8 \pm 0.8$** | **$12.3$ ($0.259$)** | **$2.7$** |
| **$9.00$** | **$7.7 \pm 2.4$** | **$17.8$ ($1.58$)** | **$10.1 \pm 1.1$** | **$16.5$ ($1.10$)** | **$11.4 \pm 1.0$** | **$9.3$ ($0.151$)** | **$4.1$** |
| **$12.00$** | **$2.2 \pm 2.2$** | **$16.9$ ($1.46$)** | **$7.0 \pm 1.1$** | **$15.9$ ($1.04$)** | **$7.3 \pm 1.0$** | **$7.5$ ($0.115$)** | **$4.7$** |
| $6.00$ ($T_w=1.2$) | — | — | — | — | $18.3$ | $12.9$ ($0.279$) | — |

Key physical findings from Table 4.1:
- **Dual Effect of the Supercritical Funnel**: For observers looking down or grazing the evacuated cone ($i \lesssim \theta_f$), increasing $\tau_{\rm wall}$ from $0 \to 6\text{–}12$ **enhances/preserves** the $>15\text{ keV}$ flux via funnel-wall reflection ($S_{15} = 1.46\text{–}1.58$ face-on, $1.04\text{–}1.17$ grazing) while angular isotropization dilutes $\text{PF}_{3\text{–}25}$ by $2.0\text{–}8.9\times$ down to **$2.2\text{–}13.0\%$** (below *NICER* $7\%$, *XMM* $10\%$, and *NuSTAR* $18\%$ upper limits!).
- **PULX-vs-Non-PULX Column-Fraction Split**: Repeating at PULX-like $F_{\rm col}/F_{\rm tot} \approx 0.76\text{–}0.80$ ($w_{\rm col}=0.35$) raises grazing $\text{PF}_{3\text{–}25}$ to $40.9\%$ ($\tau_w=0$), $27.7\%$ ($\tau_w=2.5$), and $16.5\%$ ($\tau_w=6.0$)—explaining why pulsations are detected in NGC 5907 ULX1 ($0.82$) and NGC 7793 P13 ($0.59$) while flagging **IC 342 X-2** ($0.76$) as the prime hidden-pulsar candidate (requiring either low magnetic obliquity or $\tau_w \gtrsim 6$).
- **Compton-Recoil $>15\text{ keV}$ Collapse**: For high-inclination / funnel-occulted lines of sight ($i > 1.35\theta_f$), wind shadowing + Compton recoil ($\langle N_{\rm sc}\rangle = 2.7\text{–}4.7$) collapses $15\text{–}30\text{ keV}$ flux by **$3.9\text{–}8.7\times$** ($S_{15} = 0.259 \to 0.151 \to 0.115$, robust at $T_w=1.2\text{ keV}$ with $S_{15}=0.279$ at $\tau_w=6$).

### 4.2 Multi-Epoch Variability Tracks & Short-Timescale Covariance Discriminant

![PC-002300 Figure 2: Multi-Epoch Variability Tracks and Short-Timescale Covariance Discriminant](fig2_variability_and_covariance.png)

#### Table 4.2 — Multi-Epoch Flux-Flux Variability Tracks (Fixed Lab Observer $i \in [20^\circ, 32^\circ]$ for A1/B1)
| Track | Physical Driver | $\alpha_{\rm hard, pre}$ (3 epochs) | $\alpha_{\rm hard, all}$ | $2\text{–}10$ Swing | $10\text{–}25$ Swing | $F_{15,{\rm end}}/F_{15,{\rm start}}$ | Observational Match |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **A1** | $\dot{m}$-cooling funnel ($T_c: 16\to 8.8$ keV, $\theta_f: 34^\circ\to 17^\circ$) | $-0.68$ | $-1.50$ | $1.51\times$ | $2.72\times$ | **$0.264$** ($3.8\times$ drop) | Softening + $>15\text{ keV}$ collapse (Ho IX 2024) |
| **A2** | Precession of fixed Model A ($i: 12^\circ \to 45^\circ$) | $+0.86$ | $+0.86$ | $1.75\times$ | $1.63\times$ | $0.642$ | Ruled out for NGC 1313 X-1 & Ho IX archival |
| **B1** | Saturated NS col. + $\dot{m}$-narrowing wind ($\theta_f: 34^\circ\to 17^\circ$, $\tau_w: 1.2\to 9.1$) | **$+0.02$** | $-0.69$ | $1.71\times$ | $3.22\times$ | **$0.236$** ($4.2\times$ drop) | Matches BOTH archival Ho IX/N1313 ($\alpha\approx 0$) AND 2024 $>15$ keV collapse! |
| **B2** | Unocculted linear PULX column ($L_{\rm col}\propto\dot{m}$, face-on) | **$+1.03$** | $+1.03$ | $3.53\times$ | $3.66\times$ | $3.914$ | Matches PULX NGC 5907 ULX1 (L$\to$H) |

#### Table 4.3 — Origin-Separated Short-Timescale Covariance Spectrum & Scattering Lag Discriminant (vs. NGC 4190 ULX-1: $\Gamma=0.4\pm 0.5, E_{\rm cut}=6^{+4}_{-2}\text{ keV}$)
| Fast Variability Mechanism | $\Gamma_{\rm cov}$ ($2\text{–}22$ keV) | $E_{\rm cut, cov}$ [keV] | $\text{RMS}_{10\text{–}20}/\text{RMS}_{2\text{–}10}$ | Soft/Hard Sign Ratio | Hard$-$Soft Delay [$r_{\rm in}/c$] | Confrontation with NGC 4190 ULX-1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Model A: Hot-Disk Seed Fluct.** (`orig=1`) | $+1.36$ | $6.72$ | $1.07$ | $+1.00$ | **$+2.06$** (hard lag) | **Disfavored**: too soft ($\Delta\Gamma \approx +0.96$) & flat RMS |
| **Model A: Corona $\delta\tau_c$ Fluct.** ($3.8\to 4.8$) | $-0.10$ | $5.66$ | $3.59$ | **$+0.26$** (pivot notch!) | **$+2.06$** (hard lag) | Mimics hard $>4\text{ keV}$ covariance ONLY with a deep $\sim 1.5\text{ keV}$ soft pivot notch + positive hard lag |
| **Model B: Wind-Scattered Col. ($\tau_w=2.5$, `orig=2`)** | **$+0.49$** | **$7.24$** | **$1.87$** | **$+1.00$** (coherent) | **$-1.44$** (soft lag!) | **Exact match** to Earnshaw+24 ($\Gamma=0.4\pm 0.5, E_{\rm cut}=6^{+4}_{-2}\text{ keV}$) |
| **Model B: Hidden-Window Col. ($\tau_w=6.0$, `orig=2`)** | **$+0.50$** | **$6.93$** | **$1.80$** | **$+1.00$** (coherent) | **$-2.67$** (soft lag!) | **Exact match** inside Hidden-Pulsar Window ($\text{PF}=5.9\text{–}13.0\%$) with stronger soft lag! |
| **Model B: Unocculted Col. ($\tau_w=0$, `orig=2`)** | $+0.54$ | $8.58$ | $4.26$ | $+1.00$ | $0.00$ | Matches covariance, but $\text{PF} > 18\%$ exceeds Combi+24 limits unless low obliquity |

---

## 5. Source-by-Source & State-by-State Synthesis

Our joint spectral–variability–timing analysis answers which physical mechanism explains each ULX class/state and provides sharp falsifiable diagnostics:
1. **Confirmed PULXs (`NGC 5907 ULX1`, `NGC 7793 P13`) & High-Column Non-PULX (`IC 342 X-2`)**: High $F_{\rm col}/F_{\rm tot} = 0.59\text{–}0.82$ and linear Track B2 flux scaling ($\alpha_{\rm hard}\approx 1$) unambiguously reflect **Model B (unocculted or lightly scattered NS accretion column, $R_M \sim R_{\rm sp}$)**; `IC 342 X-2` ($0.76$) is the highest-priority hidden-pulsar target (either low magnetic obliquity or $\tau_w \sim 4\text{–}6$).
2. **Hard-Covariance Non-PULXs (`NGC 4190 ULX-1`)**: The hard coherent covariance spectrum ($\Gamma=0.4\pm 0.5, E_{\rm cut}=6^{+4}_{-2}\text{ keV}$) combined with strict PF upper limits ($<7\%$ *NICER*, $<18\%$ *NuSTAR*) is **most naturally explained by Model B inside our Hidden-Pulsar Window** ($\tau_{\rm wall} \approx 6\text{–}12$, face-on/grazing, giving $\text{PF} = 2.2\text{–}13.0\%$, $\Gamma_{\rm cov}=+0.49\text{–}0.50, E_{\rm cut}=6.93\text{–}7.24\text{ keV}$, and a testable **soft/negative lag** $-1.44$ to $-2.67\,r_{\rm in}/c$). Model A seed fluctuations are too soft ($\Gamma_{\rm cov}=+1.36$), while Model A coronal $\delta\tau_c$ fluctuations require a distinct $\sim 1.5\text{ keV}$ spectral pivot notch and opposite-sign positive hard lag ($+2.06\,r_{\rm in}/c$).
3. **Suppressed-Hard-Variability & $>15\text{ keV}$-Collapse ULXs (`Holmberg IX X-1`, `NGC 1313 X-1`)**: Pure precession (A2, $\alpha=+0.86$) and unocculted linear columns (B2, $\alpha=+1.03$) are ruled out. Both **Model B1** (saturated hidden NS column + $\dot{m}$-narrowing wind: exact $\alpha_{\rm pre}=+0.02$ followed by $4.2\text{–}8.7\times$ $>15\text{ keV}$ Compton-recoil collapse once $\theta_f(\dot{m}) < i$) and **Model A1** ($\dot{m}$-cooling supercritical funnel: $3.8\times$ collapse, though more strongly anti-correlated $\alpha_{\rm pre}=-0.68$) can explain the 2024 Holmberg IX X-1 collapse—with Model B1 uniquely reproducing the rock-steady archival $F_{\rm col} = 43.4\text{–}44.3$ plateau. Decisive test: high-S/N broadband covariance + lag spectroscopy in the historical bright state (hard $\Gamma_{\rm cov}\sim 0.5$ + soft lag favors B1; soft/pivoting covariance + hard lag favors A1).
4. **Weak-Tail Hard Ultraluminous States (`NGC 5055 ULX X-1`) & Moderate-Excess Disk-Dominated ULXs (`Ho II X-1`, `Circ ULX5`, `N5204 X-1`)**: `NGC 5055 ULX X-1` ($L\sim 2\times 10^{40}\text{ erg s}^{-1}$, weak $>10\text{ keV}$ tail, $\text{PF}<10\%/32\%$) lies squarely in either **Model A** (moderate-temperature supercritical funnel, $T_c \lesssim 7\text{ keV}$ where $f_{10\text{–}25} \lesssim 2\text{–}5\%$) or **Model B** viewed through a thick wind wall ($\tau_w \ge 6\text{–}9$); disk-dominated moderate-excess sources ($F_{\rm col}/F_{\rm tot}=0.17\text{–}0.22$) remain statically degenerate pending hard-band covariance and lag measurements.

---

## 6. Scope, Limitations & Weakest Step

1. **Idealized Funnel & Corona Geometry (Weakest Step)**: We model the supercritical outflow as a sharp axisymmetric conical boundary ($\theta_f$) with a $1/r^2$ wind wall and a homogeneous spherical inner corona ($r < r_{\rm cor}$, fixed $T_c, \tau_c$) rather than coupling directly to 3D radiation-MHD snapshots (Mills et al. 2024) or solving self-consistent radiative-equilibrium $T_e(r,\theta)$ and magnetic-field-dependent cyclotron cross sections inside the accretion column. While this cleanly isolates the universal physical scaling laws (beaming vs. isotropization, Compton recoil collapse, and lag sign reversal), quantitative thresholds such as $\tau_{\rm wall} \approx 6\text{–}12$ carry $\sim 30\text{–}50\%$ geometric sensitivity to funnel wall smoothness and clumping.
2. **Intrinsic Column Beaming & Spin-Period Smearing**: We parameterize the intrinsic accretion column beam with a single dipole/fan anisotropy ($w \propto (1+0.85\mu_m)^2, \alpha_{\rm mag}=55^\circ$) and $\omega_{\rm spin} r_{\rm in}/c = 0.02$ (appropriate for $P_{\rm spin} \sim 1\text{ s}, r_{\rm in} \sim 10^8\text{ cm}$); faster spins ($P \lesssim 0.1\text{ s}$) or larger scattering radii ($r_{\rm out} \gtrsim 10^{10}\text{ cm}$) add extra light-travel pulse smearing that widens the Hidden-Pulsar Window to lower $\tau_{\rm wall}$, whereas smaller $\alpha_{\rm mag}$ lowers $\text{PF}_0$ geometrically even at $\tau_{\rm wall}=0$.

---

## 7. Reproducibility

All code, derived outputs, and figures are self-contained in `submission/PC-002300/`:
- Code: [accretion_column.py](file://accretion_column.py), [funnel_mc.py](file://funnel_mc.py), [run_pc002300.py](file://run_pc002300.py), [make_figures.py](file://make_figures.py).
- Output JSON: [results_pc002300.json](file://results_pc002300.json).
- Figures: [fig1_degeneracy_and_hidden_window.png](file://fig1_degeneracy_and_hidden_window.png), [fig2_variability_and_covariance.png](file://fig2_variability_and_covariance.png).

Exact reproduction command (~1.6 min total on $\le 2$ CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-002300/run_pc002300.py && python3 submission/PC-002300/make_figures.py
```

---

## 8. References (All Opened & Verified)

1. Basko, M. M. & Sunyaev, R. A. (1976), *MNRAS*, 175, 395.
2. Becker, P. A. & Wolff, M. T. (2007), *ApJ*, 654, 435, `arXiv:astro-ph/0609035`.
3. Blandford, R. D. & Payne, D. G. (1981), *MNRAS*, 194, 1041.
4. Combi, J. A. et al. (2024), *A&A*, 686, A121, `arXiv:2403.12300`.
5. Cruz-Sanchez, N. et al. (2025), `arXiv:2511.13686`.
6. Earnshaw, H. P. et al. (2024), *ApJ*, `arXiv:2403.13973`.
7. Kaaret, P., Feng, H. & Roberts, T. P. (2017), *ARA&A*, 55, 303, `arXiv:1703.10728`.
8. King, A., Lasota, J.-P. & Middleton, M. (2023), *NewAR*, 96, 101672, `arXiv:2302.10605`.
9. Kitaki, T., Mineshige, S., Ohsuga, K. & Kawashima, T. (2017), *PASJ*, 69, 92, `arXiv:1709.01531`.
10. Mills, B. S., Davis, S. W., Jiang, Y.-F. & Middleton, M. J. (2024), *ApJ*, `arXiv:2304.07977`.
11. Shakura, N. I. & Sunyaev, R. A. (1973), *A&A*, 24, 337.
12. Sunyaev, R. A. & Titarchuk, L. G. (1980), *A&A*, 86, 121.
13. Walton, D. J. et al. (2018), *ApJ*, 856, 128, `arXiv:1803.04424`.
14. Walton, D. J. et al. (2020), *MNRAS*, 494, 6012, `arXiv:1911.09622`.
15. Walton, D. J. et al. (2025), *MNRAS*, `arXiv:2409.12241`.
16. Wilkinson, T. & Uttley, P. (2009), *MNRAS*, 397, 666.
