# PC-011327: Baryon Survival in Reheated Electroweak Bubbles

## Executive Summary

We couple exact 1D self-similar relativistic bubble-expansion hydrodynamics ([EKNS, `1004.4187`](https://arxiv.org/abs/1004.4187)) and global energy-conserving shock/coexistence reheating ([Enqvist et al. 1992](https://doi.org/10.1103/PhysRevD.45.3415); [Heckler, `astro-ph/9407064`](https://arxiv.org/abs/astro-ph/9407064)) to the broken-phase 3D SU(2)–Higgs EFT sphaleron rate reconstructed from open arXiv vector figures and published fits of Annala, Rummukainen, and Tenkanen ([`2506.04939v2`](https://arxiv.org/abs/2506.04939), *Phys. Rev. D* 113, 016014) and van de Vis, de Vries, and Postma ([`2508.09989`](https://arxiv.org/abs/2508.09989), *PPNP* 150, 104244), combined with continuum-extrapolated 3D EFT thermodynamics from Gould, Güyer, and Rummukainen ([`2205.07238`](https://arxiv.org/abs/2205.07238), *Phys. Rev. D* 106, 114507).

*(Data-access note: the Zenodo repository `10.5281/zenodo.15599387` returned an HTTP 403 anti-bot challenge and was **not** bypassed. All rate data were extracted cleanly from the open arXiv `2506.04939v2` vector PDF figures via exact matplotlib gridline calibration in [`extract_pdf_data.py`](extract_pdf_data.py), cross-checked to $\le 2\times 10^{-6}$ across overlapping panels and against published fits.)*

### Headline Findings

1. **Key distinction — instantaneous freeze-out vs. integrated washout $\mathcal{W}$:**  
   The published criteria in `2506.04939` ($x(T_c)\lesssim 0.0251^{+0.0012}_{-0.0002}$ at $T_p$, and $x(T_c)\lesssim 0.019^{+0.001}_{-0.0005}$ at $T_c$ — noting a **source typo** in `2506.04939` Sec. 6 line 587 where `\gtrsim` is printed instead of `\lesssim`) enforce the **instantaneous no-washout condition** $\Gamma_B(T_{\max}) \le H(T_{\max})$, which integrates to $\mathcal{W} \approx 5\times 10^{-4}$ for static $T_p$ cooling, not $\mathcal{W} = 1$.
2. **Coexistence reheating dominates washout by orders of magnitude:**  
   In the minimal 3D EFT for $x \in [0.019, 0.028]$ with typical $\eta_y \equiv T\,dy/dT = 5.0$ and $g_3^2/T_c = 0.40$, the latent heat parameter $\alpha_c \equiv L/(4e_r(T_c)) = 0.0042\text{--}0.0088$ exceeds the percolation supercooling $\delta \equiv (T_c - T_p)/T_c = 0.0029\text{--}0.0056$. Consequently, for $\eta_y \gtrsim 4.3$, latent heat reheats the plasma **all the way back to $T_c$** and creates a mixed-phase coexistence plateau of duration $H\Delta t_{\rm coex} \approx \alpha_c - \delta \approx (1.3\text{--}3.3)\times 10^{-3}$, which is **$\sim 70\times$ longer** than the isolated-bubble transition time $H/\beta = 1/(\eta_y\tilde{\beta}_p) \approx 2\times 10^{-5}$ and **$\sim 3\times$ longer** than the cooling decay time $H\tau_{\rm cool} = (|d\ln\Gamma/dy|\,\eta_y)^{-1} \approx 5.3\times 10^{-4}$. At $x=0.025, \eta_y=5$, global reheating+coexistence increases the washout exponent by **$\sim 1500\times$** (from $\mathcal{W}_{\rm H0}=5.3\times 10^{-4}$ to $\mathcal{W}_{\rm H2}=0.80$, of which $0.57$ comes from the coexistence plateau and $0.23$ from post-reheating cooling).
3. **Shifted survival threshold $x(T_c)$ and continuum-limit correction:**  
   Holding the washout threshold fixed at fiducial $(\eta_y = 5.0,\, v_w = 0.3,\, g_3^2/T_c = 0.40,\, T_c = 158\text{ GeV})$:
   - **Under $\mathcal{W} \le 1$ ($e^{-1} \approx 37\%$ survival, `linear_2d`):** global reheating (conservative full-plateau / entry-time-averaged coexistence) shifts the threshold downward from **$0.0319 \to 0.0253 / 0.0255$** ($\Delta x \approx -0.0065$) at finite $ag_3^2=0.25$, from **$0.0329 \to 0.0266 / 0.0268$** under quadratic $1+a^2$ continuum extrapolation (`climits.pdf`: $\Delta\ln\tilde{\Gamma} = -1.11\pm 0.33$ at $(0.022, 0.028)$), and from **$0.0342 \to 0.0285 / 0.0287$** under linear $1+a$ extrapolation ($\Delta\ln\tilde{\Gamma} = -2.67\pm 0.55$). With the steeper curvature-aware `semiclassical_shifted` rate model, $\mathcal{W}\le 1$ shifts from **$0.0299 \to 0.0222 / 0.0224$** ($ag_3^2=0.25$), **$0.0230 / 0.0231$** ($1+a^2$), and **$0.0240 / 0.0241$** ($1+a$).
   - **Under strict $\mathcal{W} \le 0.01$ ($99\%$ survival, `linear_2d`):** $0.0271 \to \mathbf{0.0192 / 0.0194}$ ($ag_3^2=0.25$), $\mathbf{0.0207 / 0.0209}$ ($1+a^2$), $\mathbf{0.0227 / 0.0228}$ ($1+a$), corresponding to $v/T_c \gtrsim 1.74$ ($ag_3^2=0.25$) or $\gtrsim 1.62$ ($1+a^2$).
   - **Under large washout $\mathcal{W} \le 10, 100$:** entry-time weighting during coexistence matters substantially — at $\eta_y=5, ag_3^2=0.25$ (`linear_2d`), $\mathcal{W}\le 10$ shifts from $0.0289$ (full plateau) to **$0.0300$** (entry-avg) and $\mathcal{W}\le 100$ shifts from $0.0334$ to **$0.0351$** (vs static $0.0350$ and $0.0386$).
   - **Under strong $\eta_y = 10\text{--}15$:** the coexistence plateau lengthens and lowers the $\mathcal{W}\le 1$ threshold further to **$x(T_c)\lesssim 0.0227\text{--}0.0236$** ($ag_3^2=0.25$) or **$0.0241\text{--}0.0247$** ($1+a^2$).
   - **Direction of the continuum correction:** Because `climits.pdf` extrapolates $\ln\tilde{\Gamma}$ *downward* as $a\to 0$ (by $-1.11$ for $1+a^2$ and $-2.67$ for $1+a$ at $(0.022, 0.028)$), the true continuum limit **relaxes** the extreme static $T_c$ bound upward from $0.0182\text{--}0.0190$ ($ag_3^2=0.25$) to **$0.0191\text{--}0.0204$** ($1+a^2$) or **$0.0202\text{--}0.0220$** ($1+a$), matching the asymmetric $+0.001$ error bar in `2506.04939` (`1+a^2`).
   - **Concrete `2506.04939` BSM benchmark (`BSM_gamma.pdf`: non-$\mathbb{Z}_2$ singlet $x_c=0.0215, \eta_y=5.0, T_c=158.4\text{ GeV}, T_p=157.7\text{ GeV}$):** despite a $10^5\times$ jump from $\mathcal{W}_{\rm H0}=6.5\times 10^{-7}$ to $\mathcal{W}_{\rm H2}=0.059$ full / $0.051$ entry-avg ($ag_3^2=0.25$) or $0.019$ full / $0.0165$ entry-avg ($1+a^2$), baryon asymmetry still survives at $94\%\text{--}98\%$.

---

## 1. Conventions and Extracted Input Data

### 1.1 Exact Washout & Freeze-Out Normalization
Cross-checking `2506.04939` Eq. (`eq:Tf-exact` / `rate_freeze_cond`), `2506.01585` Eq. (`eq:relation_B_var_and_sph`), and `1101.4665` App. A confirms all three agree identically:
$$\Gamma_B(T) = N_\rho \frac{\Gamma_{\rm diff}(T)}{T^3} = 2 N_\rho \frac{\Gamma_{\rm sph}(T)}{T^3}, \qquad N_\rho = \frac{13 n_f}{4} = \frac{39}{4} = 9.75,$$
where $\Gamma_{\rm diff} = (g_3^2)^5 \tilde{\Gamma} / \sigma_{\rm el}$ is the Chern–Simons diffusion rate measured on the lattice (`2506.04939` footnote, line 225). For $g_* = 106.75$, $m_{\rm Pl} = 1.22\times 10^{19}\text{ GeV}$, $g_3^2/T = 0.40$, and $\sigma_{\rm el}/T = 0.91895$, Eq. (`rate_freeze_cond`) gives $\ln[H/(N_\rho T_f)] = -38.78, -38.32, -37.86$ at $T_f = 100, 158, 250\text{ GeV}$, corresponding to $\ln\tilde{\Gamma}_f = -33.824$ at $T_f = 158\text{ GeV}$. The washout exponent is
$$\mathcal{W} = \int_{t_{\rm enter}}^{\infty} \Gamma_B(T(t))\,dt, \qquad \frac{n_B(t_{\rm end})}{n_B(t_{\rm enter})} = e^{-\mathcal{W}}.$$
*(Sensitivity to using the `2508.09989` symmetric-phase coefficient $45/4 = 11.25$ instead of $39/4 = 9.75$ shifts $x(T_c)$ by only $-0.0001$ to $-0.0002$.)*

### 1.2 Vector-Extracted `2506.04939v2` Data & Cross-Checks
Script [`extract_pdf_data.py`](extract_pdf_data.py) extracts exact vector coordinates from `yp_yf_yc.pdf`, `rate_contours_zoomed.pdf` (14 $y_f(x)$ points covering $x\in[0.0225, 0.045]$ and all 7 contours $\ln\tilde{\Gamma}=-25,-30,-33,-36,-39,-42,-45$), `fixed_x_rate_0.022.pdf`, `fixed_x_rate_0.05.pdf`, `climits.pdf`, and `BSM_gamma.pdf`, saved in [`extracted_lattice_data.json`](extracted_lattice_data.json):
- **Internal PDF consistency:** At $(x,y)=(0.022, 0.028)$, `climits.pdf` yields $\ln\tilde{\Gamma}=-38.346025\pm 0.174912$ vs `fixed_x_rate_0.022.pdf` $-38.346027\pm 0.174911$ (difference $2\times 10^{-6}$). At $(0.05,-0.09)$, `climits.pdf` vs `fixed_x_rate_0.05.pdf` agree to $1\times 10^{-6}$.
- **Continuum-limit shifts $\Delta\ln\tilde{\Gamma} \equiv \ln\tilde{\Gamma}(a=0) - \ln\tilde{\Gamma}(ag_3^2=0.25)$ from `climits.pdf`:**

| $(x, y)$ | $ag_3^2 = 0.25$ | Quad $1+a^2$ ($a\to 0$) | $\Delta_{\rm quad}$ | Lin $1+a$ ($a\to 0$) | $\Delta_{\rm lin}$ |
|---|---:|---:|---:|---:|---:|
| $(0.022, +0.028)$ | $-38.346\pm 0.175$ | $-39.453\pm 0.285$ | $-1.107\pm 0.334$ | $-41.018\pm 0.519$ | $-2.671\pm 0.547$ |
| $(0.050, -0.090)$ | $-33.590\pm 0.145$ | $-34.067\pm 0.181$ | $-0.477\pm 0.231$ | $-34.735\pm 0.343$ | $-1.145\pm 0.372$ |
| $(0.290, -0.300)$ | $-18.212\pm 0.147$ | $-18.419\pm 0.160$ | $-0.207\pm 0.217$ | $-18.514\pm 0.276$ | $-0.302\pm 0.313$ |

- **Three rate models implemented in [`sphaleron_rate_model.py`](sphaleron_rate_model.py)** (capturing the extrapolation uncertainty above the top simulated $y$ toward $y_c(x)$):
  1. `linear_2d` (primary): $\ln\tilde{\Gamma}(x,y) = \ln\tilde{\Gamma}_f + m(x)[y - y_f(x)]$, global WLS RMSE $= 0.562$ across contours + $y_f$ + fixed-$x$ + `2508.09989` Eq. (`eq:fitSph`). *(Slope transparency note: the global `linear_2d` fit yields $m(0.022)=401.0$, $m(0.025)=335.2$, $m(0.050)=151.9$, compared with the individual published slice fits $334\pm 14$ at $0.022$, $377\pm 9$ at $0.025$, and $163\pm 2$ at $0.050$; both are bracketed by `published_fits` and `semiclassical_shifted` below.)*
  2. `semiclassical_shifted`: anchored to $y_f(x)$ using the radiative barrier curvature $-(29/\sqrt{2})\kappa_s(x)[\varphi_0^{\rm eff}(x,y) - \varphi_0^{\rm eff}(x,y_f(x))]$ with $\varphi_0^{\rm eff}$ anchored to nonperturbative $y_c(x)$; fit returns $\kappa_s(0.025) = 0.960$, RMSE $= 0.946$ (steeper rise near $y_c$ due to square-root derivative singularity).
  3. `published_fits`: piecewise interpolation of published slopes ($334$ at $0.022$, $377$ at $0.025$, $163$ at $0.05$) anchored to $y_f(x) = -5.65x + 0.164$.
- **Independent check against `BSM_gamma.pdf` ($x\approx 0.0214$):** At $T = 157.7, 158.1, 158.4\text{ GeV}$ ($y=0.0268, 0.0412, 0.0488$), the figure shows $\ln\tilde{\Gamma} \approx -39.9, -33.8, -30.4$; `linear_2d` gives $-40.53, -34.22, -30.83$ and `semiclassical_shifted` gives $-40.65, -34.33, -29.07$ — bracketing the figure tightly at $T_c$!

![Rate model validation and continuum extrapolation](fig1_rate_model_validation.png)

---

## 2. Hydrodynamic Profiles & Verification

In [`solve_reheated_washout.py`](solve_reheated_washout.py), we solve the exact self-similar 1D relativistic fluid equations (`1004.4187` Eqs. (17)–(21)) for the matched bag EOS ($p_s = \frac{1}{3}a_+ T^4 - \epsilon$, $p_b = \frac{1}{3}a_- T^4$, $a_-/a_+ = 1 - 3\alpha_c$, $L = 4\epsilon = 4\alpha_c e_r(T_c)$) calibrated to `2205.07238` Tables (lines 553 & 970):
$$\frac{L}{T_c^4} = \left(\frac{g_3^2}{T_c}\right)^3 \eta_y\,\Delta\langle\phi^\dagger\phi\rangle_c(x), \qquad \alpha_c = \frac{15}{2\pi^2 g_*}\frac{L}{T_c^4}, \qquad \frac{\beta}{H} = \eta_y \tilde{\beta}_p(x), \qquad \delta = \frac{y_c - y_p}{\eta_y}.$$

All 18 hydrodynamic verification runs passed strictly:
- **Total energy conservation** $\int_0^1 T^{00}\xi^2 d\xi = e_+(T_p)/3$: max relative error **$1.03\times 10^{-5}$** (typical $10^{-8}\text{--}10^{-6}$).
- **Exact $v_w\to 1$ analytic detonation limit** $T_-/T_p \to [(1+3\alpha)/(1-3\alpha)]^{1/4}$: agrees to **$7.5\times 10^{-7}$** ($\alpha=0.005$), **$1.5\times 10^{-6}$** ($\alpha=0.01$), **$7.6\times 10^{-6}$** ($\alpha=0.05$), **$1.6\times 10^{-5}$** ($\alpha=0.10$).
- **Chapman–Jouguet efficiency $\kappa_v$ vs EKNS fit** $\sqrt{\alpha}/(0.135+\sqrt{0.98+\alpha})$: agrees within $+0.0028$ to $+0.0052$ across $\alpha=0.005\text{--}0.10$.
- **ODE tolerance convergence** (`rtol=1e-6` vs `1e-11` at $v_w=0.3, \alpha=0.01$): $|\Delta(T_+/T_p)| = |\Delta(T_-/T_p)| = 1.66\times 10^{-12}$.
- **Static & limiting checks:** `alpha -> 0` yields $T_{\rm reh}/T_p = 1.00000000$, $H\Delta t_{\rm coex} = 0$; `quad` vs 4000-point trapezoidal rule for $\mathcal{W}_{\rm H4}(0.025)$ agrees to $5.85\times 10^{-6}$; `c_hyd` varied over $0.3\text{--}3.0$ changes $\mathcal{W}_{\rm H3}$ by $<0.01\%$; entropy production across reheating is $s_{\rm mix}/s_i = 1.0000198$ ($0.002\%$ baryon dilution, negligible).
- **Non-bag 3D EFT EOS caveat:** At $x=0.025, \eta_y=5$, the broken-phase quartic condensate $\Delta\langle(\phi^\dagger\phi)^2\rangle_c = 4.906$ implies a $\sim 5.6\%$ shift in the broken-phase specific heat / sound speed $c_{s,b}^2$ very close to $T_c$, which enters only inside the small temperature window near $T_c$ and is subleading relative to the rate-model and continuum-limit uncertainties.

![Self-similar hydrodynamic temperature and velocity profiles](fig2_hydro_profiles.png)

---

## 3. Thermal Histories & Quantitative Results

We evaluate five thermal histories (using $y(T) = y_c(x) + \eta_y \ln(T/T_c)$):
- **H0 (Static $T_p$ baseline):** adiabatic cooling from $T_p$ via $dT/dt = -HT$.
- **H1 (Isolated-bubble hydrodynamic profile):** plasma held at $T_-(v_w,\alpha_p)$ (capped at $T_c$ when steady deflagration hits $T_+ = T_c$ stalling or detonation transiently overheats $T_- > T_c$) for $\Delta t_{\rm hyd} = c_{\rm hyd}/\beta$, then adiabatic cooling.
- **H2 (Global energy-conserving reheating + coexistence plateau):** exact Friedmann evolution from $T_p$ to $T_{\rm reh} = \min(T_{\rm ad}, T_c)$, holding at $T_c$ for $H\Delta t_{\rm coex} = \frac{1}{3}\ln(s_{\rm mix,0}/s_b(T_c))$ when $e_s(T_p) > e_b(T_c)$, then adiabatic cooling. We report **both** (a) the conservative full-plateau bound `W_H2_full` $= W_c + W_{\rm cool}$ (where $W_c = (\Gamma_B(T_c)/H)H\Delta t_{\rm coex}$, assuming all baryons enter at $t=0$ of coexistence) and (b) the **entry-time-averaged** coexistence washout `W_H2_avg` $= -\ln S_{\rm coex} + W_{\rm cool}$, where $f_b$ grows uniformly from $f_{b,0} = \delta/\alpha_c$ to $1$ so newly swept baryons spend only $\Delta t_{\rm coex} - t$ at $T_c$: $S_{\rm coex} = f_{b,0} e^{-W_c} + (1 - f_{b,0})(1 - e^{-W_c})/W_c$.
- **H3 (Bubble-entry-time average):** $-\ln\langle e^{-\mathcal{W}(\tau)}\rangle$ over $\tau\in[0, c_{\rm hyd}/\beta]$ spent at $T_-$ before entering H2 (virtually identical to H2 since $\Delta t_{\rm coex} \gg \beta^{-1}$).
- **H4 (Extreme static $T_c$ cooling bracket):** adiabatic cooling starting directly at $T_c$ (no coexistence plateau).

### 3.1 Reproduction of Static Instantaneous Freeze-Out Limits ($\Gamma_B = H$)

| Rate model | Scheme | $x(T_p)$ | $x(T_c)$ |
|---|---|---:|---:|
| `2506.04939` published | $ag_3^2=0.25$ | $0.0251^{+0.0012}_{-0.0002}$ | $0.019^{+0.001}_{-0.0005}$ (typo `\gtrsim`) |
| `linear_2d` | `finite_a025` | **0.02507** | **0.01820** |
| `semiclassical_shifted` | `finite_a025` | **0.02507** | **0.01820** |
| `published_fits` | `finite_a025` | **0.02515** | **0.01900** |
| `linear_2d` | `cont_quad` ($1+a^2$) | 0.02573 | 0.01943 |
| `semiclassical_shifted` | `cont_quad` ($1+a^2$) | 0.02558 | 0.01911 |
| `linear_2d` | `cont_lin` ($1+a$) | 0.02670 | 0.02115 |
| `semiclassical_shifted` | `cont_lin` ($1+a$) | 0.02630 | 0.02020 |

At $x=0.0251$, `2205.07238` gives $v/T_c = \sqrt{2\Delta\langle\phi^\dagger\phi\rangle_c g_3^2/T_c} = 1.328$, reproducing `2506.04939`'s $1.33$.

### 3.2 Detailed Washout Slice ($\eta_y = 5.0,\, v_w = 0.3,\, ag_3^2 = 0.25$, `linear_2d`)

| $x(T_c)$ | $v/T_c$ | $\alpha_c$ | $\delta$ | $H\Delta t_{\rm coex}$ | $f_{b,0}$ | $\mathcal{W}_{\rm H0}$ ($T_p$) | $\mathcal{W}_{\rm H1}$ (hyd) | $\mathcal{W}_{\rm H2,coex}$ | $\mathcal{W}_{\rm H2,cool}$ | $\mathcal{W}_{\rm H2,full}$ | $\mathcal{W}_{\rm H2,avg}$ | $\mathcal{W}_{\rm H4}$ ($T_c$ cool) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0190 | 1.754 | 0.00876 | 0.00561 | 0.00327 | 0.635 | $4.85\times 10^{-10}$ | $6.01\times 10^{-9}$ | $7.35\times 10^{-3}$ | $8.78\times 10^{-4}$ | $8.23\times 10^{-3}$ | $6.88\times 10^{-3}$ | $8.78\times 10^{-4}$ |
| 0.0215 | 1.554 | 0.00687 | 0.00464 | 0.00230 | 0.671 | $6.48\times 10^{-7}$ | $3.28\times 10^{-6}$ | $4.90\times 10^{-2}$ | $1.03\times 10^{-2}$ | $5.93\times 10^{-2}$ | $5.11\times 10^{-2}$ | $1.03\times 10^{-2}$ |
| 0.0230 | 1.445 | 0.00595 | 0.00416 | 0.00184 | 0.696 | $1.54\times 10^{-5}$ | $5.51\times 10^{-5}$ | $1.32\times 10^{-1}$ | $3.84\times 10^{-2}$ | $1.71\times 10^{-1}$ | $1.50\times 10^{-1}$ | $3.84\times 10^{-2}$ |
| 0.0250 | 1.333 | 0.00506 | 0.00362 | 0.00148 | 0.711 | $5.29\times 10^{-4}$ | $1.40\times 10^{-3}$ | $5.67\times 10^{-1}$ | $2.29\times 10^{-1}$ | $7.96\times 10^{-1}$ | $7.01\times 10^{-1}$ | $2.29\times 10^{-1}$ |
| 0.0260 | 1.289 | 0.00473 | 0.00337 | 0.00139 | 0.709 | $2.35\times 10^{-3}$ | $5.64\times 10^{-3}$ | $1.16\times 10^{0}$ | $5.20\times 10^{-1}$ | $1.68\times 10^{0}$ | $1.45\times 10^{0}$ | $5.20\times 10^{-1}$ |
| 0.0280 | 1.214 | 0.00420 | 0.00292 | 0.00130 | 0.694 | $2.71\times 10^{-2}$ | $5.56\times 10^{-2}$ | $3.88\times 10^{0}$ | $2.02\times 10^{0}$ | $5.90\times 10^{0}$ | $4.41\times 10^{0}$ | $2.02\times 10^{0}$ |
| 0.0300 | 1.147 | 0.00377 | 0.00254 | 0.00126 | 0.670 | $1.94\times 10^{-1}$ | $3.56\times 10^{-1}$ | $1.12\times 10^{1}$ | $6.46\times 10^{0}$ | $1.77\times 10^{1}$ | $9.98\times 10^{0}$ | $6.46\times 10^{0}$ |
| 0.0334 | 1.045 | 0.00321 | 0.00202 | 0.00121 | 0.627 | $3.07\times 10^{0}$ | $4.94\times 10^{0}$ | $6.02\times 10^{1}$ | $3.95\times 10^{1}$ | $9.97\times 10^{1}$ | $4.46\times 10^{1}$ | $3.95\times 10^{1}$ |

### 3.3 Shifted Survival Thresholds $x(T_c)$ Across Washout Criteria, $\eta_y$, $v_w$, and Continuum Schemes

**Washout ladder at $\eta_y = 5.0,\, v_w = 0.3$ (`linear_2d`, H0 / H2 full / H2 entry-avg / H4):**

| Scheme | $\mathcal{W}\le 10^{-3}$ | $\mathcal{W}\le 10^{-2}$ | $\mathcal{W}\le 0.1$ | $\mathcal{W}\le 1$ | $\mathcal{W}\le 10$ | $\mathcal{W}\le 100$ |
|---|---:|---:|---:|---:|---:|---:|
| `finite_a025` | 0.0254 / 0.0166 / 0.0169 / 0.0191 | 0.0271 / 0.0192 / 0.0194 / 0.0215 | 0.0293 / 0.0222 / 0.0224 / 0.0241 | **0.0319 / 0.0253 / 0.0255 / 0.0269** | 0.0350 / 0.0289 / 0.0300 / 0.0308 | 0.0386 / 0.0334 / 0.0351 / 0.0352 |
| `cont_quad` ($1+a^2$) | 0.0261 / 0.0181 / 0.0183 / 0.0203 | 0.0279 / 0.0207 / 0.0209 / 0.0227 | 0.0302 / 0.0238 / 0.0239 / 0.0252 | **0.0329 / 0.0266 / 0.0268 / 0.0283** | 0.0360 / 0.0304 / 0.0314 / 0.0322 | 0.0396 / 0.0348 / 0.0363 / 0.0364 |
| `cont_lin` ($1+a$) | 0.0270 / 0.0199 / 0.0201 / 0.0219 | 0.0290 / 0.0227 / 0.0228 / 0.0243 | 0.0314 / 0.0253 / 0.0255 / 0.0268 | **0.0342 / 0.0285 / 0.0287 / 0.0302** | 0.0373 / 0.0324 / 0.0334 / 0.0340 | 0.0411 / 0.0366 / 0.0380 / 0.0382 |

**Dependence on $\eta_y$ ($\mathcal{W}\le 1$, $v_w=0.3$, `linear_2d`):**
- `finite_a025`: $\eta_y = 2.5, 4, 5, 7, 10, 15 \implies$ H2 = **0.0296, 0.0272, 0.0253, 0.0242, 0.0236, 0.0227** (vs H0 = 0.0311–0.0334).
- `cont_quad`: $\eta_y = 2.5, 4, 5, 7, 10, 15 \implies$ H2 = **0.0306, 0.0284, 0.0266, 0.0254, 0.0247, 0.0241**.
- `cont_lin`: $\eta_y = 2.5, 4, 5, 7, 10, 15 \implies$ H2 = **0.0320, 0.0300, 0.0285, 0.0273, 0.0265, 0.0258**.

**Wall-velocity dependence of H1 ($\eta_y=5.0$, $\mathcal{W}\le 1$):**
- `finite_a025`: $v_w = 0.1, 0.3, 0.5, 0.8 \implies x_{\rm H1} = 0.0318, 0.0313, 0.0306, 0.0269$ (vs H0 $=0.0319$, H2 $=0.0253$).
- `cont_quad`: $v_w = 0.1, 0.3, 0.5, 0.8 \implies x_{\rm H1} = 0.0328, 0.0322, 0.0316, 0.0282$ (vs H0 $=0.0329$, H2 $=0.0266$).

**Rate-model & parameter sensitivity ($\eta_y=5.0, v_w=0.3$, H2 full / entry-avg):**
- `linear_2d` ($\mathcal{W}\le 1$): $0.0253/0.0255$ (`a025`), $0.0266/0.0268$ (`quad`), $0.0285/0.0287$ (`lin`) | $\mathcal{W}\le 100$: $0.0334/0.0351$, $0.0348/0.0363$, $0.0366/0.0380$.
- `semiclassical_shifted` ($\mathcal{W}\le 1$): $0.0222/0.0224$ (`a025`), $0.0230/0.0231$ (`quad`), $0.0240/0.0241$ (`lin`) | $\mathcal{W}\le 100$: $0.0253/0.0267$, $0.0260/0.0275$, $0.0270/0.0286$.
- `published_fits` ($\mathcal{W}\le 1$): $0.0248/0.0248$ (`a025`), $0.0256/0.0257$ (`quad`), $0.0267/0.0269$ (`lin`) | $\mathcal{W}\le 100$: $0.0299/0.0314$, $0.0310/0.0326$, $0.0327/0.0343$.
- Varying $g_3^2/T_c = 0.35, 0.40, 0.50$: $x_{\rm H2} = 0.0282, 0.0253, 0.0222$. Varying $T_c = 100, 158, 250\text{ GeV}$: $0.0247, 0.0253, 0.0259$. Varying $N_\rho = 9.75 \to 11.25$: $0.0253 \to 0.0251$.

![Washout exponent and survival threshold vs eta_y](fig3_washout_and_thresholds.png)

---

## 4. Files & Reproducibility

- [`extract_pdf_data.py`](extract_pdf_data.py) $\to$ [`extracted_lattice_data.json`](extracted_lattice_data.json)
- [`sphaleron_rate_model.py`](sphaleron_rate_model.py) (3 rate models, 3 continuum schemes, `2205.07238` thermodynamics)
- [`solve_reheated_washout.py`](solve_reheated_washout.py) $\to$ [`results_summary.json`](results_summary.json), [`fig1_rate_model_validation.png`](fig1_rate_model_validation.png), [`fig2_hydro_profiles.png`](fig2_hydro_profiles.png), [`fig3_washout_and_thresholds.png`](fig3_washout_and_thresholds.png)
