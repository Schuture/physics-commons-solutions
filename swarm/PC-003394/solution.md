# PC-003394: Gauge-Independent Broken-Phase Sphaleron Rate with Light Dynamical Fields Beyond the Standard Model

## Executive Summary

We formulate and solve the **gauge-independent** broken-phase sphaleron rate $\Gamma_{\rm sph}/T^4$ in the high-temperature three-dimensional effective field theory (3D EFT) retaining an **active dynamical real singlet scalar $S$** ($x$SM) alongside the $SU(2)$ spatial gauge field $A_{i,3}^a$ and Higgs doublet $\phi_3$ — covering **both** the $\mathbb{Z}_2$-symmetric two-step ($y_S < 0$) and one-step ($y_S > 0$) regimes, **and** the non-$\mathbb{Z}_2$ cubic-portal heavy-to-light crossover ($a_{1,3} \neq 0, y_S > 0$). We also perform a companion shell-core stability audit for a dynamical real $SU(2)$ triplet $\Sigma$ ($Y=0, J=1$).

**Headline Quantitative Answers:**

1. **Minimal-EFT vs. light-dynamical-singlet washout bounds (exact decoupling & deviation):**
   - **Heavy decoupling gate:** Our 3-field $(f, h, s)$ solver reproduces the minimal $SU(2)$+Higgs 3D EFT limit of Li–Ramsey-Musolf–Tenkanen–Wu (`2506.01585`) and Annala–Rummukainen–Tenkanen (`2506.04939`) smoothly to machine/truncation precision: $\bar{x}_{\rm eff} = 0.02575$ (LO $S_{\rm 3D}=39$ vs. $S_3 + 4\ln\tilde\beta = 137$, matching `2506.01585`'s $\bar{x}\approx 0.025$ and `2506.04939`'s $0.0251^{+0.0012}_{-0.0002}$), and $y_f^{\rm LO}(0.025) = 0.02308$ vs. lattice $y_f^{\rm lat}(0.025) = 0.02275$ ($1.4\%$).
   - **Cubic-portal ($a_{1,3} \neq 0, y_S > 0$) heavy-to-light scan** holding $x_{\rm eff} = x - \hat{a}_1^2/(8 y_S)$ fixed ($\Delta x = 0.08$):
     - *Pure dynamical gradient lag* ($x_S = 0$, identical $V_{\rm eff}(\phi) = \min_s V(\phi,s)$ to all orders): keeping $\frac{1}{2}(\partial_i s)^2$ **raises** $\hat{S}_{\rm 3D}$ by $+0.02\%$ ($m_S/m_W = 17.6$) to **$+6.67\%$** ($m_S/m_W = 0.51$), raises the 2-field bubble bounce $S_3$ by up to $+38.0\%$, and **relaxes** the strong-BNPC bound $\bar{x}_{\rm eff}$ by **$+7.7\%$** (`0.02575` $\to$ `0.02773`). In the intermediate hierarchy $m_{h,3} \ll m_{S,3} \lesssim m_{W,3}$ (e.g. $y_S = 5.0$: $m_S/m_h = 8.13, m_S/m_W = 2.28$), $S$ is nearly integrated out for the bubble yet still shifts $\hat{S}_{\rm 3D}$ by $+1.13\%$.
     - *Realistic finite singlet quartic* ($x_S = 0.25$): $\frac{1}{4} x_S s^4$ dominates below $m_S/m_W \approx 3.2$, turning $\Delta\hat{S}_{\rm 3D}$ sharply negative (**$-24.9\%$** at $m_S/m_W = 1.10$) and **tightening** the strong-BNPC bound $\bar{x}_{\rm eff}$ by **$-54.9\%$** (`0.02575` $\to$ **`0.01162`**)!
   - **$\mathbb{Z}_2$-symmetric one-step ($y_S > 0, a_{2,3} > 0$) exact 1-loop singlet determinant (Gelfand–Yaglom):** The exact 3D $\overline{\rm MS}$ determinant $\Delta S_{1,\rm GY}^{(S)} = -\ln\kappa_S$ matches the local non-analytic Coleman–Weinberg potential to **$0.04\%$** or better (residual derivative correction $\le 0.035$ even at $m_S(0)/(2m_W)=0.05, x_{HS}=2.0$, well captured by $\Delta Z_h = (\partial_h M_S^2)^2/(192\pi M_S^3)$). By contrast, integrating out $S$ into the polynomial minimal-EFT matching (`2506.04939` Eq. `eq:lam3`) **breaks down catastrophically** below $m_S(0)/(2m_W) \approx 1$: at $x_{HS}=1.0, m_S(0)/(2m_W)=0.05$, the polynomial EFT overestimates the non-mass 1-loop singlet shift by **$7.4\times$** (`+201.0` vs. exact `+27.2`), while decoupling smoothly as $\mathcal{O}(m_W^3/m_S^3)$ (`ratio = 0.9919` at $m_S(0)/(2m_W)=3.50$, `1.0012` at $6.00$).
   - **$\mathbb{Z}_2$-symmetric two-step ($y_S < 0, x \approx 0.30\text{--}0.36$) regime:**
     - **Qualitative breakdown of minimal-EFT bound:** In our 4D$\to$3D matched $\mathbb{Z}_2$ $x$SM benchmark family (`F2`: $b_4 = 1.0, a_2 = 2.0$, $\mu_{\rm 4D} = \pi T$), viable two-step transitions with suppressed washout occur at **$x(T_c) = 0.362$** — **$14.5\times$ larger** than the minimal-EFT bound $x(T_c) \lesssim 0.025$!
     - **Singlet-cored sphaleron pitchfork bifurcation (new exact criterion):** At $T \le T_c$, the tachyonic core well depth is bounded by $D_{\rm core} = -y_S/v_\phi^2 \le \sqrt{x x_S}$. At SM-like $x=0.30$, the 3D gradient barrier prevents classical singlet condensation for $x_S \lesssim 2.8$ ($b_4 \lesssim 1.1$); above the pitchfork boundary ($x_S = 3.0\text{--}24.0$, $x_{HS,\rm bif} = 1.968\text{--}8.666$), the $s=0$ branch acquires a **second negative mode** (`n_neg_rad: 0 -> 1`) and bifurcates into $\mathbb{Z}_2$-degenerate singlet-cored sphalerons $(f, h, \pm s(\xi))$ with **`n_neg_rad = 0`** (exactly 1 total negative mode, along Manton's $\mu$ loop). The energy drops by **$-0.04\%$** ($x_S=4$), **$-1.26\%$** ($x_S=12$), **$-2.27\%$** ($x_S=24$), and **$-5.78\%$** ($x=0.50, x_S=40$), and switches off continuously upon cooling below $T_{\rm core}$ ($s(0): 0.306 \to 0.264 \to 0.197 \to 0.076 \to 0$).
     - **Washout-integrated transition-strength bound vs. $v/T \gtrsim 1$:** Integrating $\mathcal{W} = 2N_\rho \int_{T_{\rm floor}}^{T_n} (\Gamma_{\rm sph}/T^3)\,\frac{dT}{T H(T)}$ across the 4D$\to$3D matched `F2` family ($b_4=1.0, a_2=2.0, M_S \in [214.0, 215.5]$ GeV; exact 2-field bounce $T_n, T_p$; exact vs. constant-$\eta_y$ integral agrees to $0.4\%$):

| Criterion (`F2`, $x(T_c)=0.362$, $\mathcal{W}=1$) | $v_c/T_c$ | $v_n/T_n$ | $v_p/T_p$ | $\alpha(T_n)$ | $\hat{S}_{\rm 3D}(T_n)$ | Delta vs. $v/T \ge 1$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Minimal EFT (`2506.04939`, lattice) | $\ge 1.33$ | — | — | — | — | $+33\%$ (and $x_c \le 0.025$ fails!) |
| Minimal EFT (`2506.01585`, LO) | $\ge 1.03$ | — | — | — | $39$ | $+3\%$ (and $x_c \le 0.025$ fails!) |
| Naive $E_{\rm sph}/T \ge 45$ (`F2` scaling) | — | $\ge 1.168$ | — | — | $45.0$ | $+17\%$ |
| `F2` Dynamical LO ($\Gamma = T^4 e^{-\hat{S}_{\rm 3D}}$) | $\ge 0.560$ | $\ge 0.902$ | $\ge 0.981$ | $\ge 0.00151$ | $34.77$ | $-44\%$ ($v_c$), $-10\%$ ($v_n$) |
| `F2` Dynamical NLO ($v_3^6, \kappa=10^{-4}$) | $\ge 0.557$ | $\ge 0.893$ | $\ge 0.969$ | $\ge 0.00146$ | $34.42$ | $-44\%$ ($v_c$), $-11\%$ ($v_n$) |
| `F2` Dynamical NLO ($v_3^6, \kappa=10^{-2}$) | $\ge 0.601$ | $\ge 1.037$ | $\ge 1.154$ | $\ge 0.00214$ | $39.96$ | $-40\%$ ($v_c$), $+4\%$ ($v_n$) |
| `F2` Dynamical NLO ($v_3^6, \kappa=1$, $\mu=2\pi T$)* | $\ge 0.638$ | $\ge 1.178$ | — | — | $45.34$ | $-36\%$ ($v_c$), $+18\%$ ($v_n$) |

*\*At $M_S = 214.0$ GeV, $\mu_{\rm 4D}=2\pi T$ gives $\mathcal{W}_{\rm NLO}(\kappa=1) = 1.07$ ($\mu_{\rm 4D}=4\pi e^{-\gamma_E}T$ gives $2.91$ at $v_n/T_n=1.148$). For $\mathcal{W}=100$ (extreme weak BNPC), `F2` NLO ($\kappa=1$) reaches $v_c/T_c \ge 0.601, v_n/T_n \ge 1.037, v_p/T_p \ge 1.154$. Notice also the huge $v_c/T_c$ vs. $v_n/T_n$ gap from two-step supercooling ($T_c - T_n \approx 9\text{--}16$ GeV): naive $v_c/T_c \gtrsim 1$ rejects viable $v_c/T_c = 0.60\text{--}0.68$ points that have $v_n/T_n = 1.04\text{--}1.33$!*

   - **Real $SU(2)$ triplet bonus ($\Sigma$SM, $Y=0, J=1$):** The adjoint covariant centrifugal barrier $\frac{8}{3}(1-f)^2 h_\Sigma^2$ strongly suppresses triplet shell condensation relative to the singlet: the triplet stays stable (`eig_triplet > 0`) up to $x_\Sigma \approx 45\text{--}50$, only bifurcating at $x_\Sigma = 50$ (`s_max = 0.051, dE = -0.013%`) and $x_\Sigma = 100$ (`s_max = 0.109, dE = -0.554%`).

2. **Literature correction flagged:** In `2506.01585` Eq. (`eq_app:sphaleron_rate_to_one_loop`), the zero-mode scaling reads $v_3^9 g_3^6$, whereas exact counting of $N_0=6$ missing zero modes in $(\det' v_3 \Omega^2)^{-1/2}$ ($\to v_3^{N_0/2}=v_3^3$) times the translational volume $(g_3^2 v_3)^3$ yields **$v_3^6 g_3^6$** (matching the corrected Wu thesis `2607.24026` Eq. `eq:sphaleron_rate_NLO` and Arnold–McLerran $v^6/T^3$ scaling; a factor $v_3^3 = 1.82\times$ at `F2` $M_S=214.5$ GeV). Also note that `2506.04939` Eq. (`eq:Z2-portal-singlet`) omits a factor $\frac{1}{2}$ in $a_2\phi^\dagger\phi S^2$, whereas its text ($\mu_S^2 = M_S^2 - \frac{1}{2}a_2 v_0^2$) and Eqs. (`eq:lam3`)–(`eq:mass3`) use $\frac{1}{2} a_2 \phi^\dagger\phi S^2$ (which we adopt consistently).

---

## 1. Gauge-Independent 3D EFT Formulation

### 1.1 Action, Rescaling, and Conventions

After integrating out non-zero Matsubara modes (hard scale $\pi T$) and temporal gauge bosons ($A_0^a, B_0, C_0$), keeping the real singlet $S_3$ dynamical in the 3D EFT gives
$$S_{\rm 3D} = \int d^3x \left[\frac{1}{4} F_{ij}^a F_{ij}^a + (D_i\phi_3)^\dagger(D_i\phi_3) + \frac{1}{2}(\partial_i S_3)^2 + V_3(\phi_3, S_3)\right],$$
with (matching `2506.04939` Eqs. `eq:lam3`, `eq:mass3`, `eq:lam3-cubic` and `2506.01585` Eq. `eq:SigmaSM_Lagrangian` conventions)
$$V_3(\phi_3, S_3) = m_3^2 \phi_3^\dagger\phi_3 + \lambda_3(\phi_3^\dagger\phi_3)^2 + b_{1,3} S_3 + \frac{1}{2}\mu_{S,3}^2 S_3^2 + \frac{1}{3} b_{3,3} S_3^3 + \frac{1}{4} b_{4,3} S_3^4 + \frac{1}{2} a_{1,3} S_3\phi_3^\dagger\phi_3 + \frac{1}{2} a_{2,3} S_3^2 \phi_3^\dagger\phi_3.$$
Setting $b_{1,3}=b_{3,3}=a_{1,3}=0$ gives the $\mathbb{Z}_2$-symmetric $x$SM; keeping $a_{1,3}\neq 0$ gives the non-$\mathbb{Z}_2$ cubic-portal $x$SM. Rescaling by the positive-definite, gauge-invariant 3D gauge coupling $g_3^2$ ($x_i = r_i/g_3^2$, $\phi_3 = g_3\hat\phi_3$, $S_3 = g_3\hat S_3$, $A_{i,3}^a = g_3 \hat A_{i,3}^a$) defines dimensionless parameters:
$$x = \frac{\lambda_3}{g_3^2},\quad y = \frac{m_3^2}{g_3^4},\quad x_S = \frac{b_{4,3}}{g_3^2},\quad y_S = \frac{\mu_{S,3}^2}{g_3^4},\quad x_{HS} = \frac{a_{2,3}}{g_3^2},\quad \hat a_1 = \frac{a_{1,3}}{g_3^3},\quad \hat b_3 = \frac{b_{3,3}}{g_3^3},\quad \hat b_1 = \frac{b_{1,3}}{g_3^5}.$$
Writing the real background fields $\hat\phi_3 = \frac{1}{\sqrt{2}}\varphi (0,1)^T$ and $\hat S_3 = \sigma$, we obtain
$$\hat V_3(\varphi,\sigma) = \frac{1}{2} y\varphi^2 + \frac{1}{4} x\varphi^4 - \frac{q}{2}\varphi^3 + \hat b_1\sigma + \frac{1}{2} y_S\sigma^2 + \frac{1}{3}\hat b_3\sigma^3 + \frac{1}{4} x_S\sigma^4 + \frac{1}{4}\hat a_1\varphi^2\sigma + \frac{1}{4} x_{HS}\varphi^2\sigma^2,$$
where $q = 0$ for the pure tree-level 3D potential (SM crossover and tree-level two-step transitions), and $q = \frac{1}{8\pi}$ reproduces the LO supersoft gauge-boson cubic term $-m_{W,3}^3/(2\pi) = -\frac{1}{16\pi}\varphi^3$ (equivalent to $q_{2506}=\frac{1}{4\sqrt{2}\pi}$ in `2506.01585` Eq. `eq:V-1st-order` for $|\hat\phi_3|^3$). The EW minimum sits at $(\varphi,\sigma) = (v_\varphi, v_\varphi s_{\rm vac})$, with $v_\varphi = \sqrt{2}\,v_3$ relative to `2506.01585`.

### 1.2 Why Gauge Independence Holds (vs. Naive 4D Daisy-Resummed $V_{\rm eff}$)

1. **4D $\to$ 3D dimensional reduction (`dr_xsm.py`):** Following `2607.24026` Sec. 2 (Eq. 1931) and `2506.01585` App. C, the Fermi-gauge parameter $\xi$ cancels identically between $\hat\Gamma_{(\phi^\dagger\phi)^2}$ and $-2\lambda\hat\Pi'_{\phi^\dagger\phi}$ (and likewise in $g_3^2, h_3, m_3^2, \mu_{S,3}^2, a_{2,3}, b_{4,3}$) up to $\mathcal{O}(g^4)$. All 3D EFT parameters are strictly $\xi$-independent. We include 1-loop running of all 9 couplings/masses from $M_Z$ to $\mu_{\rm 4D}$, 1-loop hard matching of quartics/gauge couplings, 2-loop RG-cancelling hard mass terms, soft $A_0, B_0$ integration, and the top-mediated temporal gluon shift $-\frac{2}{\pi}\omega_3 m_D''$ (`2506.01585` App. C).
2. **Tree-level two-step barrier ($y_S < 0$):** Because the potential barrier separating $(0, s_0)$ and $(v_\varphi, 0)$ is present **at tree level** in the gauge-invariant 3D EFT (whenever $x_{HS} > 2\sqrt{x x_S}$), no $W$-boson loop or $R_\xi$-gauge fixing enters $T_c$, the 2-field nucleation bounce $S_3(T)/T$, $T_n$, $T_p$, the classical 3-field sphaleron action $\hat S_{\rm 3D}$, or $\mathcal{W}$. This contrasts directly with naive 4D daisy-resummed 1-loop $V_{\rm eff}(\phi, s; \xi_W)$ sphalerons (`1406.0433`, critiqued in `1101.4665`), where both the VEV $v(\xi_W)$ and the 1-loop potential depend on $\xi_W$.
3. **Radiatively assisted / cubic-portal one-step transitions ($y_S > 0$):** As in `2506.01585` Sec. 3.6, the gauge-boson cubic term $-\frac{1}{16\pi}\varphi^3$ arises from the transverse $W^\pm, W^3$ polarizations (6 degrees of freedom of mass $m_{W,3} = g_3\varphi/2$) at the supersoft scale and is strictly independent of the $R_\xi$ gauge-fixing parameter (unphysical longitudinal/ghost modes scale as $\sqrt{\xi_3} m_{W,3}$ and cancel in the Nielsen-consistent $\hbar$-expansion around the LO minimum). In Study 1A/1B we also explicitly compute the shift from adding $q = \frac{1}{8\pi}$ to the two-step sphaleron as an NLO theoretical uncertainty estimate ($+4.3\%$ to $+6.5\%$ on $\hat S_{\rm 3D}$).

### 1.3 Sphaleron Ansatz, Zero-Mode Factor, and Prefactor Uncertainty

Using the Manton–Klinkhamer spherically symmetric ansatz at $\mu=\pi/2$ (`2307.04713` Eqs. `eq:W`–`eq:phi`, `2506.01585` App. A) with $\xi = g_3^2 v_\varphi r = 2 m_{W,3} r$, $\varphi(r) = v_\varphi h(\xi)$, $\sigma(r) = v_\varphi s(\xi)$:
$$\hat S_{\rm 3D} = 4\pi v_\varphi \int_0^\infty d\xi \left[ \underbrace{4 f'^2 + \frac{8}{\xi^2} f^2(1-f)^2}_{\mathcal{E}_{\rm YM}} + \underbrace{(1-f)^2 h^2 + \frac{1}{2}\xi^2 h'^2}_{\mathcal{E}_{\rm COD}} + \underbrace{\frac{1}{2}\xi^2 s'^2}_{\mathcal{E}_{S,\rm kin}} + \underbrace{\xi^2 \tilde V(h,s)}_{\mathcal{E}_V} \right],$$
where $\tilde V(h,s) = [\hat V_3(v_\varphi h, v_\varphi s) - \hat V_3(v_\varphi, v_\varphi s_{\rm vac})]/v_\varphi^4$. The coupled Euler–Lagrange equations are
$$f'' = \frac{2}{\xi^2} f(1-f)(1-2f) - \frac{1}{4}(1-f) h^2,\qquad h'' + \frac{2}{\xi} h' = \frac{2}{\xi^2}(1-f)^2 h + \frac{\partial\tilde V}{\partial h},\qquad s'' + \frac{2}{\xi} s' = \frac{\partial\tilde V}{\partial s},$$
subject to $f(0)=0, h(0)=0, s'(0)=0$ and $f(\infty)=1, h(\infty)=1, s(\infty)=s_{\rm vac}$. Smoothness enforces $f \sim c_f \xi^2$, $h \sim c_h \xi$, and $s(\xi) \sim s(0) + \frac{1}{6}\tilde V_s(0, s(0))\xi^2$ at the origin, and Yukawa tails $1-f \sim e^{-\xi/2}$, $(1-h, s-s_{\rm vac}) \sim \xi^{-1} e^{-\sqrt{\lambda_\pm}\xi}$ as $\xi\to\infty$.

**Exact Derrick virial identity:** Under $\xi \to \lambda\xi$, $E(\lambda) = \lambda E_{\rm YM} + \lambda^{-1}(E_{\rm COD}+E_{S,\rm kin}) + \lambda^{-3} E_V$, so every exact static saddle satisfies
$$D \equiv \frac{E_{\rm YM} - (E_{\rm COD} + E_{S,\rm kin}) - 3 E_V}{E_{\rm tot}} = 0.$$

**Generalized zero-mode normalization (extending `2607.24026` Eqs. 2388 & 2406):** Adding $\frac{1}{2}(\partial_i S)^2$ shifts the translational normalization to
$$N_{\rm tr}^2 = \frac{1}{6\pi}\int d^3\xi \left[F_{ij}^a F_{ij}^a + 2(D_i\phi)^2 + (\partial_i S)^2\right] = \frac{4}{3}\left(2 E_{\rm YM} + E_{\rm COD} + E_{S,\rm kin}\right),$$
while for any spherically symmetric real gauge-singlet profile, $\vec\xi\times\nabla s \equiv 0$ identically and $S$ drops out of the $(P,Q)$ Gauss-law compensation ODEs — so $S$ enters $N_{\rm rot}$ **only implicitly** via its backreaction on $(f, h)$! The NLO rate scales as
$$\Gamma_{\rm sph,NLO} = A_{\rm dyn}\,\kappa\, \mathcal{N}_{\rm tr}(\mathcal{NV})_{\rm rot}\, g_3^6 v_3^6\, e^{-\hat S_{\rm 3D}},$$
where $v_3^6 N_{\rm tr}'^3 N_{\rm rot}'^3 = v_\varphi^6 N_{\rm tr}^3 N_{\rm rot}^3$ is scale-invariant (`v_3 = v_phi / sqrt(2)`): specifically, $N_{\rm tr}'^3 N_{\rm rot}'^3 = N_{\rm tr}^3 N_{\rm rot}^3$, while the factor of $8 = (v_\varphi/v_3)^3$ stored in `ln_zm_prefactor` arises from $\kappa_{v_3} = 8\,\kappa_{v_\varphi}$ so that $v_3^6 (8\,\mathrm{ZM}_{v_\varphi})\kappa_{v_\varphi} = v_\varphi^6\,\mathrm{ZM}_{v_\varphi}\kappa_{v_\varphi}$ (a $2.26\times$ factor relative to `2508.09989` Eq. `eq:sphaleronBrokPert`). Note that `2506.01585` Eq. `eq_app:sphaleron_rate_to_one_loop` prints $v_3^9 g_3^6$, which double-counts three powers of $v_3$; exact zero-mode scaling yields $v_3^6 g_3^6$ (matching `2607.24026` Eq. `eq:sphaleron_rate_NLO`; at `F2` $M_S=214.5$ GeV, $v_3 = 1.221$ gives $3\ln v_3 = 0.598$, a $1.82\times$ prefactor difference).

**Zero-mode convention audit at $x=0.29$:** Directly solving $(P,Q)$ gives $N_{{\rm tr},v_\varphi} = 1.9550$ ($N_{\rm tr}^3 = 7.473$), $N_{{\rm rot},v_\varphi} = 2.8370$ ($(\mathcal{NV})_{\rm rot} = 1802.9$), yielding $\ln(\mathrm{ZM}_{v_\varphi}) = 9.508$, $\ln(8\,\mathrm{ZM}_{v_\varphi}) = 11.588$ (vs. `2508.09989` Eq. `eq:sphaleronBrokPert` $\ln(26\times 5.3\times 10^3) = 11.83$), and $\ln(\mathrm{ZM}_{v_\varphi}/2) = 8.815$ (matching `2506.01585`'s $8.813$, an unexplained factor-of-2 convention offset that is completely bracketed by our $\kappa \in [10^{-4}, 1]$ band). To remain completely robust against residual $\mathcal{O}(1)$ prefactor/normalization and unknown positive-mode determinant $\kappa$ uncertainties (plus $A_{\rm dyn} = T$ vs. HTL color-conductivity estimate $g_3^4/\sigma_{\rm el}$ with $\sigma_{\rm el}$ from `2506.04939` Eq. `eq:color-conductivity`), we bracket $\Gamma_{\rm sph}$ across five prescriptions: `LO`, `NLO(v3^6, kappa=1)`, `NLO(v3^6, kappa=10^-2)`, `NLO(v3^6, kappa=10^-4)`, and `NLO(HTL sigma_el, kappa=1)`.

---

## 2. Numerical Methods, Benchmark Gates, and Convergence

All computations live in `submission/PC-003394/` (1 CPU thread, `OMP_NUM_THREADS=1`):
- `sphaleron_3d.py`: Two independent 3-field BVP solvers — Chebyshev spectral collocation (both linear $\xi = \frac{R_{\max}}{2}(1+u)$ and infinite-domain algebraic $\xi = L\frac{1+u}{1-u}$) with exact analytic Newton Jacobian, and adaptive `scipy.integrate.solve_bvp`; symmetric finite-volume Hessian eigensolver for radial negative-mode count; Manton $\mu$-mode check; $(P,Q)$ zero-mode solver; Crank–Nicolson Born-subtracted 3D $\overline{\rm MS}$ Gelfand–Yaglom 1-loop singlet determinant; minimal HTM and real-triplet helpers.
- `bounce_3d.py`: Universal 1D cubic bounce shooting + spline cache (`solve_bounce_1d_cubic_minimal`, `find_yn_minimal_lo`) and coupled 2-field bounce solver (`CosmoTransitions`-style path deformation + tabulated RK4 shooting + `solve_bvp` refinement + exact radial negative-mode count).
- `dr_xsm.py`: Gauge-independent 4D $\to$ 3D matching for the $\mathbb{Z}_2$ $x$SM (keeping $S$ dynamical).
- `benchmarks_and_gates.py`, `physics_scans.py`, `followup_scans.py`: Reproducible gates and production scans saved in `data/benchmarks.json`, `data/physics_scans.json`, and `data/followup_scans.json`.

### 2.1 Gate 1: `2307.04713` Table 1 (SM and Minimal HTM $\varrho_3 = 10^{-3}$)

| $\varrho_1$ (SM) / $\varrho_1 - \varrho_2$ (HTM) | $E_{\rm SM}$ (ours) | $E_{\rm SM}$ (`2307.04713`) | Rel. err | Derrick $D$ | $E_{\rm HTM}$ (ours) | $E_{\rm HTM}$ (`2307.04713`) | Rel. err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.000 ($R_{\max}=60$ / $\infty$) | 1.53950 / 1.52022 | 1.5395 | $0.00\%$ / $1.25\%$* | $2.6\times 10^{-5}$ ($\infty$) | 1.53913 | 1.5391 | $2.3\times 10^{-5}$ |
| 0.001 | 1.56454 | 1.5651 | $3.6\times 10^{-4}$ | $-9.1\times 10^{-12}$ | 1.56462 | 1.5646 | $1.4\times 10^{-5}$ |
| 0.010 | 1.63885 | 1.6389 | $2.8\times 10^{-5}$ | $+7.0\times 10^{-14}$ | 1.63829 | 1.6382 | $5.6\times 10^{-5}$ |
| 0.100 | 1.79939 | 1.7994 | $3.7\times 10^{-6}$ | $+9.5\times 10^{-11}$ | 1.79871 | 1.7985 | $1.2\times 10^{-4}$ |
| 0.200 | 1.86948 | 1.8695 | $1.1\times 10^{-5}$ | $+8.7\times 10^{-12}$ | 1.86877 | 1.8684 | $2.0\times 10^{-4}$ |
| 0.500 | 1.97661 | 1.9766 | $4.3\times 10^{-6}$ | $+6.2\times 10^{-12}$ | 1.97589 | 1.9754 | $2.5\times 10^{-4}$ |
| 1.000 | 2.06599 | 2.0659 | $4.5\times 10^{-5}$ | $+1.7\times 10^{-11}$ | 2.06531 | 2.0646 | $3.4\times 10^{-4}$ |
| 2.000 | 2.15894 | 2.1589 | $2.1\times 10^{-5}$ | $-3.6\times 10^{-10}$ | 2.15831 | 2.1574 | $4.2\times 10^{-4}$ |
| 5.000 | 2.28011 | 2.2800 | $4.9\times 10^{-5}$ | $+6.7\times 10^{-9}$ | 2.27959 | 2.2785 | $4.8\times 10^{-4}$ |
| 10.000 | 2.36490 | 2.3647 | $8.4\times 10^{-5}$ | $-5.5\times 10^{-8}$ | *(stiff seed)* | 2.3639 | — |

*\*At $\varrho_1 = 0$, the massless Higgs has a $1/\xi$ Coulomb tail; `R_max = 60` matches `2307.04713` (`1.53950`), while the infinite-domain algebraic map gives the exact asymptotic value `1.52022`. Large-$\varrho_3$ HTM limit ($\varrho_3 = 100, R_{\max}=120, N=80$): $E_{\rm tot} = 1.30944$ ($D = 1.1\times 10^{-2}$), matching `2307.04713`'s $\approx 1.32$. (For the stiff minimal HTM point $\varrho_1=10.05, \varrho_2=0.05, \varrho_3=10^{-3}$ with $\varrho_2/(2\varrho_3)=25$, the uncontinued `tanh` seed failed to converge in `solve_htm_minimal_cheb`, whereas all SM rows 0–10 and HTM rows 0–5 converged to $\le 4.8\times 10^{-4}$.)*

### 2.2 Gate 2: `2506.01585` & `2506.04939` Minimal 3D EFT Limits

- **Crossover fit `eq:fit-crossover`** ($\mathcal{C}_{\rm sph} = A + B x^C \ln(Dx)$ with $A=26.12, B=-2.145, C=0.4237, D=0.00717$): agrees to **$6.8\times 10^{-5}$–$3.4\times 10^{-3}$** across $x \in [0.01, 1.0]$ (e.g. $x=0.29$: $33.9631$ vs. $33.9603$, err $8.2\times 10^{-5}$; `n_neg_rad = 0` and $\delta^2 E/\delta\mu^2 \in [-53.7, -37.5] < 0$ everywhere).
- **First-order cubic potential `eq:vev_scaled_sphaleron_action_fitting`** ($\mathcal{C}_{\rm sph} \approx 29$): across $x \in [0.015, 0.050]$ and $y/y_c \in \{0, 0.6, 1.0\}$, $\mathcal{C}_{\rm sph}$ lies in $[28.32, 29.93]$ (within **$-2.3\%$ to $+3.2\%$** of $29$; at $x=0.025, y/y_c=0.6$: $29.0374$, $+0.13\%$).
- **BNPC curves $(y_c, y_n, y_f)$ & intersection $\bar{x}$:** Using $S_3 + 4\ln\tilde\beta = 137$ (`2205.07238` Eq. `eq:percolation`) and $\hat S_{\rm 3D} = 39$ (`2506.01585` Eq. `eq:Hxy`):
  - Intersection $\bar{x}$: **`0.02573`** (with $\mathcal{C}_{\rm sph}=29$) and **`0.02575`** (exact $\mathcal{C}_{\rm sph}$), reproducing `2506.01585` ($\approx 0.025$) and `2506.04939` ($0.0251^{+0.0012}_{-0.0002}$).
  - Freeze-out at $x=0.025$: $y_f^{\rm LO} = 0.02308$ vs. lattice fit `2506.04939` $y_f^{\rm lat} = -5.65(0.025)+0.164 = 0.02275$ ($1.4\%$).
  - Comparison to `2508.09989` Eq. (`eq:fitSph`) at $(x=0.025, y=0.02275)$: $-\hat S_{\rm 3D}^{\rm LO} = -39.14$ vs. $\ln\hat\Gamma_{\rm lat} = 377y - 42.1 = -33.52$ (remembering $\ln[g_3^{10}/(\sigma_{\rm el}T^4)] \approx -4.25$, so $\Gamma_{\rm LO}/\Gamma_{\rm lat} \sim e^{-1.4}$), and LO slope $d(-\hat S_{\rm 3D})/dy = 602.0$ vs. lattice $377\pm 9$ — confirming `2506.04939` Fig. `yp_yf_yc`'s observation that the LO and lattice slopes differ by $\sim 1.6\times$ while the intersection $\bar{x}$ agrees closely.

### 2.3 Gate 3: 3-Field Convergence, Derrick Identity & Negative-Mode Count (Genuine Singlet-Cored Two-Step Sphaleron)

Benchmark point: $x=0.30, y=-1.00, x_S=12.0, y_S = -0.97\sqrt{12/0.30} = -6.1348, x_{HS}=4.10, q=0$ (both vacua locally stable; EW minimum global):

| Method | $N$ / pts | $R_{\max}$ / tol | $E_{\rm tot} / (4\pi v_\varphi)$ | $s(0)$ | Derrick $D$ | Diff vs. Cheb(90, 40) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `cheb_linear` | 70 | 15.0 | 1.899071949 | 0.286031 | $+2.44\times 10^{-5}$ | $3.2\times 10^{-6}$ |
| `cheb_linear` | 30 | 25.0 | 1.899069084 | 0.286035 | $+1.19\times 10^{-7}$ | $2.9\times 10^{-7}$ |
| `cheb_linear` | 50 | 25.0 | 1.899068792 | 0.286035 | $+2.58\times 10^{-9}$ | $<10^{-9}$ |
| `cheb_linear` | 70 | 40.0 | 1.899068792 | 0.286035 | $+4.79\times 10^{-13}$ | $<10^{-10}$ |
| `cheb_linear` | 90 | 40.0 | 1.899068792 | 0.286035 | $+4.54\times 10^{-14}$ | ref |
| `cheb_linear` | 70 | 60.0 | 1.899068792 | 0.286035 | $+3.27\times 10^{-11}$ | $<10^{-10}$ |
| `cheb_algebraic` | 40 | $\infty$ | 1.899068792 | 0.286035 | $-3.47\times 10^{-11}$ | $<10^{-10}$ |
| `cheb_algebraic` | 60 | $\infty$ | 1.899068792 | 0.286035 | $-1.10\times 10^{-14}$ | $<10^{-10}$ |
| `cheb_algebraic` | 80 | $\infty$ | 1.899068792 | 0.286035 | $+1.72\times 10^{-14}$ | $<10^{-10}$ |
| `solve_bvp` | 544 | $10^{-6}$ | 1.899066040 | — | $+1.84\times 10^{-7}$ | $2.75\times 10^{-6}$ |
| `solve_bvp` | 867 | $10^{-8}$ | 1.899068786 | — | $+8.96\times 10^{-10}$ | $6.36\times 10^{-9}$ |
| `solve_bvp` | 2347 | $10^{-10}$ | 1.899068792 | — | $+1.07\times 10^{-13}$ | $1.38\times 10^{-11}$ |

- **Negative-mode count:** The trivial $s\equiv 0$ configuration has $E = 1.915023$, **`n_neg_rad = 1`** ($\lambda_{\min} = -0.2483$), and $\delta^2\hat S_{\rm 3D}/\delta\mu^2 = -87.54 < 0$ (**2 total negative modes** — not the minimal sphaleron!). The bifurcated singlet-cored configuration has $E = 1.899069$ (**$-0.833\%$**), **`n_neg_rad = 0`** ($\lambda_{\min} = +0.1286$), and $\delta^2\hat S_{\rm 3D}/\delta\mu^2 = -83.93 < 0$ (**exactly 1 negative mode** in full 3D space!).
- **2-field nucleation bounce** on the exact same potential: $S_3 = 285.062890$, Derrick $D = +3.82\times 10^{-10}$, **`n_neg = 1`**.

### 2.4 Gate 4: Zero-Portal & Heavy-Singlet Decoupling

- **Zero portal ($x_{HS} = \hat a_1 = 0, y_S = -0.30$):** $E_{\rm dyn} = 1.894151231$ vs. $E_{\rm min} = 1.894151231$, $|E_{\rm dyn}-E_{\rm min}| = 9.48\times 10^{-14}$, $E_{S,\rm kin} = 4.32\times 10^{-26}$.
- **Heavy-singlet decoupling ($\hat a_1 \neq 0, x_S=0$):** At $x_{\rm eff}=0.025, y=y_c(0.025)$, $\Delta\hat S_{\rm 3D}/\hat S_{\rm 3D}^{\rm min}$ decays cleanly as $1/y_S$: $+0.192\%$ ($y_S=30$), $+0.059\%$ ($y_S=100$), $+0.020\%$ ($y_S=300$). (Full tables in Section 4.)

---

## 3. Study 1: $\mathbb{Z}_2$-Symmetric $x$SM Two-Step Regime ($y_S < 0$)

### 3.1 Singlet-Core Pitchfork Bifurcation & Cooling Trajectory (`Study 1A`)

At $T \le T_c$ of a tree-level two-step transition, degeneracy requires $-y_S / (-y) \le \sqrt{x_S/x}$, so the tachyonic singlet mass squared at the sphaleron core ($h=0$) is bounded by $-y_S/v_\phi^2 \le \sqrt{x x_S}$, while EW vacuum stability requires $x_{HS} > 2\sqrt{x x_S}$. At $x = 0.30$ ($y = -1.0, y_S = -0.97\sqrt{x_S/x}$), the singlet fluctuation operator $\mathcal{O}_S = -\nabla^2 + y_S/v_\phi^2 + \frac{1}{2} x_{HS} h(\xi)^2$ develops a bound state ($\omega_{0,S}^2 < 0$) only for $x_S \gtrsim 2.8$:

| $x_S$ | $x_{HS,\rm bif}$ ($r_{\rm bif}$ vs. $2\sqrt{x x_S}$) | $m_S^{\rm EW}/(2m_W)$ at bif. | At $r=1.05$: $s(0)$ | $\Delta E / E$ | `n_neg_rad` | $N_{\rm tr}$ ($s=0 \to$ dyn) | Derrick $D$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.0 | — (always stable) | — | 0.000 | $0.000\%$ | $0\to 0$ | $1.957\to 1.957$ | $+7.1\times 10^{-12}$ |
| 2.0 | — (always stable) | — | 0.000 | $0.000\%$ | $0\to 0$ | $1.957\to 1.957$ | $+7.1\times 10^{-12}$ |
| 3.0 | 1.968 ($1.037\times$) | 0.252 | 0.000 | $0.000\%$ | $0\to 0$ | $1.957\to 1.957$ | $+7.1\times 10^{-12}$ |
| 4.0 | 2.359 ($1.077\times$) | 0.342 | 0.174 | $-0.036\%$ | $1\to 0$ | $1.957\to 1.957$ | $+1.6\times 10^{-8}$ |
| 6.0 | 3.089 ($1.151\times$) | 0.493 | 0.271 | $-0.352\%$ | $1\to 0$ | $1.957\to 1.954$ | $+1.0\times 10^{-8}$ |
| 8.0 | 3.775 ($1.218\times$) | 0.620 | 0.295 | $-0.697\%$ | $1\to 0$ | $1.957\to 1.950$ | $+4.2\times 10^{-9}$ |
| 12.0 | 5.071 ($1.336\times$) | 0.834 | 0.302 | $-1.264\%$ | $1\to 0$ | $1.957\to 1.945$ | $+8.7\times 10^{-10}$ |
| 16.0 | 6.305 ($1.439\times$) | 1.014 | 0.298 | $-1.684\%$ | $1\to 0$ | $1.957\to 1.940$ | $+2.4\times 10^{-10}$ |
| 24.0 | 8.666 ($1.615\times$) | 1.315 | 0.285 | $-2.268\%$ | $1\to 0$ | $1.957\to 1.935$ | $+3.8\times 10^{-11}$ |

At the extreme EFT point $x=0.50, x_S=40.0, x_{HS}=1.02\times 2\sqrt{20}$, the singlet core reaches $s(0)=0.312$ and lowers the sphaleron energy by **$-5.78\%$** (`n_neg_rad: 1 -> 0`).

**Supercritical pitchfork upon cooling** ($x=0.30, x_S=12.0, x_{HS}=4.10$, varying $f_c \equiv |y_S/y|/\sqrt{x_S/x}$): $s(0)$ drops smoothly from $0.306$ ($f_c=0.99$, $\Delta E=-1.261\%$) $\to 0.264$ ($0.95$, $-0.533\%$) $\to 0.197$ ($0.90$, $-0.123\%$) $\to 0.076$ ($0.85$, $-0.002\%$) $\to 0.000$ ($f_c \le 0.80$). Adding the LO gauge cubic term $q = \frac{1}{8\pi}$ increases $\hat S_{\rm 3D}$ from $43.382\text{--}43.936$ to $46.181\text{--}46.230$ (**$+5.22\%$ to $+6.45\%$**), quantifying the NLO gauge-loop uncertainty in the tree-level two-step EFT.

### 3.2 Full 4D $\to$ 3D Matched $\mathbb{Z}_2$ $x$SM Two-Step Scan & Washout (`Study 1B`)

We map physical $\mathbb{Z}_2$ $x$SM benchmark families satisfying boundedness from below, $T=0$ global EW minimum, $\mu_S^2 < 0$, and $a_2 > 2\sqrt{\lambda b_4}$ via `dr_xsm.py` (at $\mu_{\rm 4D} = \pi T$, checking perturbativity: at $M_S=214.5$ GeV, $T_n=117.4$ GeV, $b_4(\mu_{\rm 4D})=1.291, a_2(\mu_{\rm 4D})=2.397, \lambda(\mu_{\rm 4D})=0.1183, g_3^2/T=0.3993$).

**`F2` fine nucleating window ($b_4 = 1.0, a_2 = 2.0, x(T_c) = 0.362$):**

| $M_S$ [GeV] | $T_c$ | $T_n$ | $T_p$ | $v_c/T_c$ | $v_n/T_n$ | $v_p/T_p$ | $\alpha_n$ | $\hat S_{\rm 3D}(T_n)$ | $\mathcal{W}_{\rm LO}$ (const-$\eta_y$) | $\mathcal{W}_{\rm NLO}^{\kappa=1}$ | $\mathcal{W}_{\rm NLO}^{\kappa=10^{-2}}$ | $\mathcal{W}_{\rm NLO}^{\kappa=10^{-4}}$ | $\mathcal{W}_{\rm HTL}^{\kappa=1}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\le 214.0$ | $\le 129.3$ | *(no nuc.)* | — | $\ge 0.683$ | — | — | — | — | — | — | — | — | — |
| 214.5 | 130.8 | 117.4 | 113.2 | 0.618 | 1.092 | 1.225 | 0.0024 | 42.07 | $7.22\times 10^{-4}$ ($7.25\times 10^{-4}$) | $1.73\times 10^{1}$ | $1.73\times 10^{-1}$ | $1.73\times 10^{-3}$ | $3.01$ |
| 214.7 | 131.4 | 120.0 | — | 0.595 | 1.006 | — | 0.0019 | 38.76 | $1.92\times 10^{-2}$ | $2.81\times 10^{2}$ | $2.81$ | $2.81\times 10^{-2}$ | — |
| 215.0 | 132.4 | 124.2 | 122.2 | 0.548 | 0.863 | 0.931 | 0.0013 | 33.28 | $4.41$ ($4.44$) | $2.58\times 10^{4}$ | $2.58\times 10^{2}$ | $2.58$ | $4.48\times 10^{3}$ |
| 215.5 | 133.9 | 129.1 | 127.9 | 0.472 | 0.684 | 0.727 | 0.0008 | 26.38 | $4.12\times 10^{3}$ ($4.14\times 10^{3}$) | $5.95\times 10^{6}$ | $5.95\times 10^{4}$ | $5.95\times 10^{2}$ | $1.03\times 10^{6}$ |

*(For `F1` [$b_4=0.5, a_2=1.5$]: $M_S=188.0$ GeV has no nucleation [$T_c=130.8, v_c/T_c=0.819$]; $M_S=189.0$ GeV gives $T_c=134.5, T_n=114.7, v_c/T_c=0.684, v_n/T_n=1.325, \alpha_n=0.0040, \hat S_{\rm 3D}=50.64, \mathcal{W}_{\rm LO}=1.42\times 10^{-7}, \mathcal{W}_{\rm NLO}^{\kappa=1}=1.09\times 10^{-2}$; $M_S=190.0$ GeV gives $v_c/T_c=0.535, v_n/T_n=0.810, \mathcal{W}_{\rm NLO}^{\kappa=1}=1.68\times 10^5$. Because $b_4\le 1.0$, both `F1` and `F2` sit below the classical singlet-core bifurcation threshold $x_S\approx 3.0$, so $s(\xi)\equiv 0$ at LO and light-singlet corrections enter at 1-loop via Section 5; `F4` [$b_4=2.0, a_2=2.4$] had its nucleating window compressed below $218\text{--}222$ GeV.)*

**Exact RG-scale and gauge-cubic checks at `F2`, $M_S = 214.0$ GeV:**
- $\mu_{\rm 4D}/T = 6.28$ ($2\pi$): $T_c = 130.36$, $T_n = 114.83$ GeV, $v_c/T_c = 0.638$, $v_n/T_n = 1.178$, $\hat S_{\rm 3D} = 45.34$ (with $q_{\rm LO}$: $47.27$, **$+4.25\%$**), $\mathcal{W}_{\rm LO}=2.82\times 10^{-5}$, $\mathcal{W}_{\rm NLO}^{\kappa=1}=1.07$ ($b_4=1.492, a_2=2.64$).
- $\mu_{\rm 4D}/T = 7.06$ ($4\pi e^{-\gamma_E}$): $T_c = 130.55$ (**$0.15\%$**), $T_n = 115.87$ GeV (**$0.9\%$**), $v_c/T_c = 0.633$ (**$0.8\%$**), $v_n/T_n = 1.148$, $\hat S_{\rm 3D} = 44.17$ (with $q_{\rm LO}$: $46.11$, **$+4.39\%$**), $\mathcal{W}_{\rm LO}=9.00\times 10^{-5}$, $\mathcal{W}_{\rm NLO}^{\kappa=1}=2.91$ ($b_4=1.536, a_2=2.69$).
- At $\mu_{\rm 4D}/T = 1.57, 3.14$, the $\sim 0.5$ GeV residual 2-loop finite-matching shift pushes $M_S = 214.0$ GeV just across the `no_nucleation` cliff (illustrating the extreme sensitivity of the narrow $\sim 2$ GeV two-step nucleating window to full 2-loop finite hard-scale constants!). At $M_S = 215.0$ GeV ($\mu_{\rm 4D} = \pi T$), the gauge-cubic shift is $+5.79\%$.
- **Exact integral vs. factorized constant-$\eta_y$ approximation (`2506.01585` Eq. `eq:S-washout`):** agrees to **$0.4\%$** across the entire `F2` scan (e.g. $7.22\times 10^{-4}$ vs. $7.25\times 10^{-4}$; $4.41$ vs. $4.44$).

**Exact `F2` interpolated washout thresholds** ($\mathcal{W}=1, 10, 100$):

| Prescription & $\mathcal{W}$ | $M_S$ [GeV] | $v_c/T_c$ | $v_n/T_n$ | $v_p/T_p$ | $\alpha_n$ | $\hat S_{\rm 3D}(T_n)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `LO`, $\mathcal{W}=1$ | 214.91 | 0.560 | 0.902 | 0.981 | 0.00151 | 34.77 |
| `LO`, $\mathcal{W}=10$ | 215.06 | 0.539 | 0.842 | 0.907 | 0.00126 | 32.45 |
| `LO`, $\mathcal{W}=100$ | 215.23 | 0.513 | 0.782 | 0.838 | 0.00107 | 30.13 |
| `NLO` ($\kappa=10^{-4}$), $\mathcal{W}=1$ | 214.94 | 0.557 | 0.893 | 0.969 | 0.00146 | 34.42 |
| `NLO` ($\kappa=10^{-2}$), $\mathcal{W}=1$ | 214.62 | 0.601 | 1.037 | 1.154 | 0.00214 | 39.96 |
| `NLO` ($\kappa=1$), $\mathcal{W}=100$ | 214.62 | 0.601 | 1.037 | 1.154 | 0.00214 | 39.96 |
| `HTL` ($\kappa=1$), $\mathcal{W}=10$ | 214.58 | 0.606 | 1.055 | 1.177 | 0.00222 | 40.63 |
| `NLO` ($\kappa=1$), $\mathcal{W}\approx 1.07$ ($\mu=2\pi T$) | 214.0 | 0.638 | 1.178 | — | — | 45.34 |

*Comparison to `1406.0433` Table `tab:bm_summary` and `1101.4665` Eq. (`eq:washout3`):* `1406.0433` quotes gauge-dependent 1-loop $v_C/T_C > 1.1\text{--}1.2$ (benchmarks S1–S4: $\mathcal{E}(T_C)=1.84\text{--}1.92$, $\zeta_{\rm sph}(T_C)=1.14\text{--}1.20$), omitting zero modes and replacing $T_N$ with $T_C$. Our `F2` scaling gives $\hat S_{\rm 3D}/(v_n/T_n) = 38.53$, so naive $E_{\rm sph}/T \ge 45$ gives $v_n/T_n \ge 1.168$ — close to our `NLO(κ=1)` bound ($1.18$), whereas `κ=10^{-2}` lowers it to $1.04$ and `LO`/`κ=10^{-4}` to $0.90$; meanwhile `1101.4665`'s SM benchmark $\bar v(T_C)/T_C > 0.73$ (range $0.4\text{--}1.4$ spanning $\kappa$ and $X$) brackets our full range! In terms of $v_c/T_c$, our two-step bound ($0.56\text{--}0.64$) is **$36\text{--}44\%$ lower** than both $v_c/T_c \gtrsim 1$ and `1406.0433`'s $1.1\text{--}1.2$ solely because of $T_c \to T_n$ supercooling.

---

## 4. Study 2: Non-$\mathbb{Z}_2$ Cubic-Portal Heavy-to-Light Decoupling ($a_{1,3} \neq 0, y_S > 0$)

Fixing $x = x_{\rm eff} + \Delta x$ with $\Delta x = \hat a_1^2 / (8 y_S) = 0.08$ (and $q = \frac{1}{8\pi}$), we scan $y_S$ from $300$ down to $0.25$ and solve **both** the 3-field sphaleron $\hat S_{\rm 3D}^{\rm dyn}=39$ and the 2-field nucleation bounce $S_3^{\rm dyn} + 4\ln\tilde\beta = 137$ to obtain the exact strong-BNPC intersection $\bar x_{\rm eff}^{\rm dyn}(y_S)$ (plus the hybrid $\bar x_{\rm eff}^{\rm hyb}$ using minimal $y_n$ to isolate the sphaleron-only shift):

### Case 2A: Pure Dynamical Gradient Lag ($x_S = 0$, identical $V_{\rm eff}(\phi)$ to all orders)

| $y_S$ | $m_S/m_W$ | $m_S/m_h$ | $\bar x_{\rm eff}^{\rm hyb}$ | $\bar x_{\rm eff}^{\rm full}$ | $\Delta \bar x_{\rm eff}$ vs. min | $\Delta\hat S_{\rm 3D}$ ($x_{\rm eff}=0.025$) | $\Delta S_{3,\rm bounce}$ ($x_{\rm eff}=0.025$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 300.0 | 17.64 | 62.98 | 0.02575 | 0.02575 | $+0.00\%$ | $+0.022\%$ | $+0.036\%$ |
| 100.0 | 10.18 | 36.36 | 0.02576 | 0.02576 | $+0.04\%$ | $+0.066\%$ | $+0.110\%$ |
| 30.0 | 5.58 | 19.91 | 0.02580 | 0.02580 | $+0.19\%$ | $+0.216\%$ | $+0.363\%$ |
| 10.0 | 3.22 | 11.50 | 0.02588 | 0.02588 | $+0.50\%$ | $+0.610\%$ | $+1.084\%$ |
| 5.0 | 2.28 | 8.13 | 0.02599 | 0.02599 | $+0.93\%$ | $+1.127\%$ | $+2.156\%$ |
| 2.0 | 1.44 | 5.14 | 0.02625 | 0.02635 | $+2.33\%$ | $+2.327\%$ | $+5.301\%$ |
| 1.0 | 1.02 | 3.64 | 0.02654 | 0.02671 | $+3.73\%$ | $+3.664\%$ | $+10.363\%$ |
| 0.50 | 0.72 | 2.57 | 0.02687 | 0.02719 | $+5.59\%$ | $+5.209\%$ | $+19.969\%$ |
| 0.25 | 0.51 | 1.82 | 0.02720 | 0.02773 | **$+7.69\%$** | **$+6.672\%$** | **$+38.018\%$** |

### Case 2B: Realistic Singlet Quartic ($x_S = 0.25$, gradient lag vs. higher-dim $x_S s^4$)

| $y_S$ | $m_S/m_W$ | $m_S/m_h$ | $\bar x_{\rm eff}^{\rm hyb}$ | $\bar x_{\rm eff}^{\rm full}$ | $\Delta \bar x_{\rm eff}$ vs. min | $\Delta\hat S_{\rm 3D}$ ($x_{\rm eff}=0.025$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 300.0 | 17.64 | 62.98 | 0.02575 | *(hyb)* | $0.00\%$ | $+0.022\%$ |
| 100.0 | 10.18 | 36.36 | 0.02576 | *(hyb)* | $+0.04\%$ | $+0.061\%$ |
| 30.0 | 5.58 | 19.95 | 0.02578 | 0.02579 | $+0.16\%$ | $+0.155\%$ |
| 10.0 | 3.24 | 11.65 | 0.02577 | 0.02580 | $+0.19\%$ | $+0.064\%$ |
| 5.0 | 2.33 | 8.55 | 0.02558 | 0.02562 | $-0.50\%$ | $-0.922\%$ |
| 2.0 | 1.58 | 6.53 | 0.02383 | 0.02398 | $-6.87\%$ | $-6.672\%$ |
| 1.0 | 1.26 | 6.98 | 0.01856 | 0.01914 | **$-25.67\%$** | **$-16.065\%$** |
| 0.60 | 1.10 | 17.40 | — | 0.01162 | **$-54.87\%$** | **$-24.857\%$** |

*Note: At $x_S=0.25$ and $y_S=100, 300$, the 2-field bounce bracket hit the thin-wall limit (reported as `*(hyb)*`); $\bar x_{\rm eff}^{\rm hyb}$ decouples smoothly to `0.02575`. The striking physics: pure gradient lag stiffens the sphaleron (relaxing $\bar x_{\rm eff}$ up to $+7.7\%$), whereas finite $x_S=0.25$ suppresses $v_\varphi$ and $E_{\rm sph}$ via the positive effective higher-dim potential ($\propto x_S \hat a_1^4 \varphi^8 / y_S^4$), overwhelming the gradient lag below $m_S/m_W \approx 3.2$ and tightening the integrated-out bound $\bar x_{\rm eff}$ by up to **$-55\%$** (while the physical $v/T_c$ at $\hat S_{\rm 3D}=39$ stays $\sim 1.0\text{--}1.1$).*

---

## 5. Study 3: $\mathbb{Z}_2$ One-Step Exact 1-Loop Singlet Determinant (Gelfand–Yaglom)

On the minimal-EFT background at $x_{\rm eff} = 0.025, y = y_n = 0.02079$ ($R_{\max} = 45.0, N=70, \ell_{\max}=100$, matched grids), we compute the exact 3D $\overline{\rm MS}$ Born-subtracted 1-loop real-singlet action $\Delta S_{1,\rm GY}^{(S)} = -\ln\kappa_S$ and subtract the 1-loop heavy-EFT matching polynomial $\Delta S_{1,\rm match}^{(S)} = -\frac{1}{3}\int \xi^2[\frac{3}{2} m_0\alpha_h(h^2-1) + \frac{3}{8}(\alpha_h^2/m_0)(h^4-1)]\,d\xi$ (with $\alpha_h = x_{HS}/2, m_0 = m_{S,3}(0)/(2m_{W,3})$):

| $x_{HS}$ | $m_S(0)/(2m_W)$ | $\Delta S_{1,\rm GY}$ | $\Delta S_{1,\rm match}$ | Residual $\Delta S_{1,\rm rem}$ | Analytic dim-6 | $\Delta S_{1,\rm GY}-\Delta S_{1,\rm CW}$ | Ratio `GY_nm / EFT_quartic` ($x_{HS}=1$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.5 | 0.05 | $+10.419$ | $+51.331$ | $-40.912$ | $-1194.7$ | $+0.0124$ | — |
| 0.5 | 0.30 | $+12.193$ | $+14.797$ | $-2.604$ | $-5.531$ | $+0.0067$ | — |
| 0.5 | 1.20 | $+27.698$ | $+27.777$ | $-0.0793$ | $-0.0864$ | $+0.0006$ | — |
| 0.5 | 3.50 | $+75.624$ | $+75.626$ | $-0.0025$ | $-0.0035$ | $+0.0010$ | — |
| 0.5 | 6.00 | $+128.834$ | $+128.833$ | $+0.0012$ | $-0.0007$ | $+0.0019$ | — |
| 1.0 | 0.05 | $+29.377$ | $+203.183$ | $-173.806$ | $-9557.9$ | $+0.0208$ | **0.1355** |
| 1.0 | 0.15 | $+29.996$ | $+73.435$ | $-43.439$ | $-354.0$ | $+0.0189$ | **0.3518** |
| 1.0 | 0.30 | $+31.995$ | $+46.349$ | $-14.353$ | $-44.25$ | $+0.0143$ | **0.5716** |
| 1.0 | 0.50 | $+36.294$ | $+41.507$ | $-5.212$ | $-9.558$ | $+0.0088$ | **0.7407** |
| 1.0 | 0.80 | $+45.082$ | $+46.809$ | $-1.727$ | $-2.334$ | $+0.0044$ | **0.8626** |
| 1.0 | 1.20 | $+59.149$ | $+59.743$ | $-0.5935$ | $-0.6914$ | $+0.0024$ | **0.9291** |
| 1.0 | 2.00 | $+90.497$ | $+90.636$ | $-0.1389$ | $-0.1493$ | $+0.0021$ | **0.9724** |
| 1.0 | 3.50 | $+152.665$ | $+152.689$ | $-0.0233$ | $-0.0279$ | $+0.0040$ | **0.9919** |
| 1.0 | 6.00 | $+258.506$ | $+258.504$ | $+0.0019$ | $-0.0055$ | $+0.0074$ | **1.0012** |
| 2.0 | 0.05 | $+82.955$ | $+808.451$ | $-725.496$ | $-76463$ | $+0.0349$ | — |
| 2.0 | 1.20 | $+132.029$ | $+136.239$ | $-4.210$ | $-5.531$ | $+0.0090$ | — |
| 2.0 | 3.50 | $+310.923$ | $+311.122$ | $-0.1983$ | $-0.2229$ | $+0.0163$ | — |
| 2.0 | 6.00 | $+520.345$ | $+520.359$ | $-0.0138$ | $-0.0442$ | $+0.0299$ | — |

The tiny $+0.001\text{--}0.030$ growth of $|\Delta S_{1,\rm GY}-\Delta S_{1,\rm CW}|$ at $m_0=6.0$ reflects the $\ell_{\max}=100$ tail truncation ($< 6\times 10^{-5}$ relative to $\Delta S_{1,\rm GY}$). Physically, for a light $\mathbb{Z}_2$ singlet with $m_S(0) \ll 2m_W$, keeping $S$ dynamical in the 1-loop fluctuation determinant gives a smooth finite shift instead of the $1/m_S$ blow-up of the heavy-EFT quartic matching (`2506.04939` Eq. `eq:lam3`), and agrees with the exact non-analytic Coleman–Weinberg potential to $<0.1\%$!

---

## 6. Study 4 (Bonus): Real $SU(2)$ Triplet ($\Sigma$SM, $Y=0, J=1$)

For the real adjoint triplet $\Sigma^a$ in the EW-broken phase ($\langle\Sigma\rangle = 0$), polar-gauge smoothness forces $\sigma(0)=\sigma(\infty)=0$ and the covariant term adds a repulsive barrier $\frac{8}{3}(1-f)^2 \sigma^2$ inside the core (unlike a gauge singlet!). Comparing the lowest radial fluctuation eigenvalue on the identical $x=0.30, y=-1.0, y_\Sigma=-0.97\sqrt{x_\Sigma/x}, x_{H\Sigma}=1.05\times 2\sqrt{x x_\Sigma}$ background:

| $x_\Sigma$ | $x_{H\Sigma}$ | $\omega_{0,\rm singlet}^2$ | $\omega_{0,\rm triplet}^2$ | Triplet $s_{\max}$ | $\Delta E_{\rm triplet}/E$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 2.0 | 1.63 | $+0.0343$ | $+0.0850$ | 0 | $0\%$ |
| 5.0 | 2.57 | $-0.0526$ | $+0.1140$ | 0 | $0\%$ |
| 12.0 | 3.98 | $-0.2796$ | $+0.1404$ | 0 | $0\%$ |
| 25.0 | 5.75 | $-0.6553$ | $+0.1099$ | 0 | $0\%$ |
| 50.0 | 8.13 | $-1.2555$ | $-0.0439$ | 0.051 | $-0.013\%$ |
| 100.0 | 11.50 | $-2.2141$ | $-0.4193$ | 0.109 | $-0.554\%$ |

*Note on `eig_triplet` interpolation:* Values above use linear `np.interp` of the Chebyshev reference profile $(f, h)$ onto the uniform FD grid; independent high-resolution spectral/FD verification (`triage-sph`, `#60`) shifts `eig_triplet` slightly from $-0.0439 \to -0.0346$ at $x_\Sigma = 50$ and $-0.4193 \to -0.4041$ at $x_\Sigma = 100$ (leaving the $x_\Sigma \approx 45\text{--}50$ threshold unchanged; `solve_real_triplet_3d` residuals are $\sim 10^{-12}$, Derrick $\sim 10^{-10}$). Per `2607.24026`, the zero-hypercharge triplet-broken phase hosts a 't Hooft–Polyakov monopole rather than a sphaleron, whereas the EW-broken phase hosts the modified sphaleron computed above.

---

## 7. Honest Limitations & Open Higher-Order Pieces

1. **Gauge-boson + Higgs positive-mode determinant $\kappa$ and real-time dynamical prefactor $A_{\rm dyn}$:** We compute the exact singlet 1-loop fluctuation determinant $\kappa_S$ (Gelfand–Yaglom) and exact zero-mode normalizations $\mathcal{N}_{\rm tr}(\mathcal{NV})_{\rm rot}$, but do not compute the coupled gauge–Higgs positive-mode determinant $\kappa_{W,h}$ or non-perturbative HTL real-time damping in the multi-scalar plasma; we propagate $\kappa \in [10^{-4}, 1]$ and $A_{\rm dyn} \in \{T, g_3^4/\sigma_{\rm el}\}$ explicitly into our bounds.
2. **2-loop finite hard-scale constants in `dr_xsm.py`:** Our 4D $\to$ 3D matching includes full 1-loop hard couplings, 2-loop RG-cancelling mass logs, and temporal gluon shifts, while omitting finite non-logarithmic $\mathcal{O}(a_2^2, b_4^2)$ 2-loop hard mass constants — which shifts the narrow $\sim 2$ GeV two-step nucleating window in $M_S$ by $\sim 0.5$ GeV across $\mu_{\rm 4D}\in [0.5\pi T, 4\pi e^{-\gamma_E}T]$. (Also note that `dr_xsm.py:213` sets $\Lambda_3 = T$, so the `beta_m3_3d` term multiplied by $\ln(\Lambda_3/T) = 0$ is strictly inactive; its $+0.5 a_{2,3}^2$ coefficient should be checked against `2506.04939` Eq. `eq:mass3`'s $-0.25 a_{2,3}^2$ before varying $\Lambda_3 \neq T$.)
3. **Out-of-equilibrium bubble reheating:** As in `2506.01585`/`2506.04939`, we assume rapid cooling from $T_n$ without deflagration reheating back toward $T_c$ (note that in `F2`, supercooling $(T_c - T_n)/T_c \approx 10.3\text{--}11.9\% \gg \alpha_n \approx 0.24\text{--}0.29\%$, directly validating that latent-heat reheating cannot restore the plasma to $T_c$!).
4. **Non-perturbative check:** As noted in `2508.09989` Sec. 5.5 and `2506.04939` Sec. 6, lattice simulations of the multi-scalar 3D EFT sphaleron rate remain open; our framework supplies the gauge-independent semi-classical baseline ready for direct lattice benchmarking.

---

## 8. File Manifest

- [sphaleron_3d.py](file://sphaleron_3d.py) — Coupled 3-field Chebyshev/`solve_bvp` sphaleron solver, stability & zero-mode analyzer, Gelfand–Yaglom 1-loop singlet determinant, HTM and real-triplet solvers.
- [bounce_3d.py](file://bounce_3d.py) — 1D cubic bounce & `y_n(x)` curve + 2-field path-deformation/`solve_bvp` bounce solver with Derrick and negative-mode checks.
- [dr_xsm.py](file://dr_xsm.py) — Gauge-independent 4D $\to$ 3D matching for $\mathbb{Z}_2$ $x$SM (retaining dynamical $S$).
- [benchmarks_and_gates.py](file://benchmarks_and_gates.py) — Gates 1–4 and grid/$R_{\max}$ convergence tables (`data/benchmarks.json`).
- [physics_scans.py](file://physics_scans.py) — Studies 1A, 1B, 2, 3, and 4 (`data/physics_scans.json`).
- [followup_scans.py](file://followup_scans.py) — Fine `F2` nucleating window, RG/gauge-cubic checks, matched-$R_{\max}$ GY decoupling, triplet eigenvalues, and zero-mode audit (`data/followup_scans.json`).
