# PC-014710: Bounce-Averaged Effective Electron Heat-Transport Collision Operator for Coexisting Kinetic Instabilities

## Summary & Scope

We explicitly construct, analyze, solve, and independently verify a **flux-tube bounce-averaged drift-kinetic / Fokker–Planck effective electron collision operator** $C_{\rm eff}[f_e]$ in $(v, \xi_0)$ coordinates (where $\xi_0 = \mathrm{sgn}(v_\parallel)\sqrt{1 - \mu B_{\min}/(m_e v^2/2)}$ is the pitch-angle cosine at the mirror minimum $B_{\min}$). The operator jointly incorporates:

1. Full linearized **Coulomb collisions** ($C_{ei} + C_{ee}^T + C_{ee}^F$, including exact Rosenbluth $\ell=1$ field-particle momentum conservation and $e$–$e$ energy diffusion),
2. **Heat-flux-driven whistler instability (HWI)** quasilinear scattering in the moving whistler frame $v_w(s) = \alpha_w v_{{\rm th}e}/\beta_{e,\rm loc}(s)$ (comparing `QL`, Dupree-broadened `QL_broad`, semi-empirical `SE`, and `Drake21` prescriptions, with configurable spectral cutoff $k_{\max}\rho_e$ and exact cold-plasma dispersion check),
3. **Pressure-anisotropy-driven oblique electron firehose** scattering (symmetric in $\pm v_\parallel$, parameterized by $\mathcal{Q} = L_T/(v_{{\rm th}e}\tau_{\rm comp})$),
4. **Secondary trough-localized whistler ("lion-roar") bursts** active inside low-$B$ mirror troughs ($b(s) \le b_{\rm crit}$), and
5. **Magnetic-mirror trapping and bounce-averaging** over bounded periodic mirror profiles $b(s) = B(s)/B_{\min}$ ($R = B_{\max}/B_{\min}$) with exact Dirichlet condition $f_{e1}(v, \pm\xi_c) = 0$ at $\xi_c = \sqrt{1 - 1/R}$.

**Imposed-amplitude vs self-consistent HWI saturation:** Throughout this work we strictly separate two problems:
- **Imposed-amplitude ($c_B = 1$) operator response:** holding the HWI wave amplitude fixed at the uniform-field scaling $\langle \delta B_w^2 \rangle / B_{\min}^2 = c_B \beta_e \rho_e / L_T$ ($c_B=1$) to characterize how prescribed scattering operators combine in the bounce-averaged PDE (and to test the $90^\circ$-gap structure). Fixed-amplitude mirror-plus-whistler fluxes are **not** predictions of the saturated heat flux when mirrors or other instabilities reduce $q_\parallel$ below the HWI instability threshold.
- **Self-consistent HWI marginal-stability saturation ($c_B = c_B^{\rm sat} \ge 0$):** solving for the whistler wave amplitude $c_B^{\rm sat}$ consistent with a heat-flux marginal-stability threshold $\beta_e q_\parallel / q_{\rm fs} \le q_{\rm crit}^*$ ($q_{\rm crit}^* = 2.122$, setting $c_B^{\rm sat} = 0$ whenever non-HWI mechanisms already suppress the heat flux below threshold, following Yerger et al. 2025 §6.5).

**Scope & validity bounds:** Quasi-neutral hydrogen ($Z=1$, $m_i/m_e=1836$), $\beta_e = 8\pi n_e T_e/B^2 \gg 1$, $\rho_e \ll l_B \ll \lambda_{\rm eff} \ll L_T$ (bounce-averaged regime), and $\eta_{\rm HWI} \equiv \beta_e\rho_e/L_T \ll 1$ (excluding the nonlinear advective-barrier regime $\eta_{\rm HWI} \gtrsim 1$ identified by Davies, Choudhury & Bott 2026). Spectral shapes, wave speeds, firehose/lion-roar amplitudes, and the HWI instability threshold are imported from published PIC/marginal scalings rather than new self-consistent full-PIC simulations of coexisting instabilities.

**Reproduction command** (run from inside the submission folder, max 2 CPU threads, ~18 min total):
```bash
bash reproduce.sh
```
(Individual scripts: `ce_operator_solver.py`, `run_experiments.py`, `run_exp5_and_eta.py`, `exp5b_mirror_gap.py`, `verify_s_xi_2d.py`, `make_figures.py`.)

---

## 1. Conventions & Dimensionless Collapse

All papers opened here (`1603.00524`, `2405.06481`, `2504.14000`) use $v_{{\rm th}e} = \sqrt{2T_e/m_e}$, $\rho_e = v_{{\rm th}e}/\Omega_e = \sqrt{\beta_e}\,d_e$, and $\beta_e = 8\pi n_e T_e/B_0^2$. We define:
- Speed $y = v/v_{{\rm th}e}$, $x = y^2$, Maxwellian $f_M(y) = \pi^{-3/2}e^{-y^2}$, free-streaming heat flux $q_{\rm fs} = n_e T_e v_{{\rm th}e} = \tfrac{1}{2}m_e n_e v_{{\rm th}e}^3$.
- Reference Coulomb frequency $\nu_0^{\rm B} = 4\pi n_e e^4 \ln\Lambda / (m_e^2 v_{{\rm th}e}^3)$ and Braginskii collision time $\tau_e = \frac{3\sqrt{\pi}}{4 Z \nu_0^{\rm B}}$ (so $\kappa_{\rm SH}(Z) = \gamma_T(Z)\,n_e T_e \tau_e/m_e$, with Lorentz gas $\gamma_T(\infty) = \frac{128}{3\pi} = 13.5812$ and exact Spitzer–Härm $Z=1$ value $\gamma_T(1) \simeq 3.203$, vs Braginskii's 2-Laguerre truncation $3.1616$).
- Collisionality $\Lambda_c \equiv \lambda_{{\rm mfp},e}/L_T = v_{{\rm th}e}\tau_e/L_T$, microscale parameter $\eta_{\rm HWI} \equiv \beta_e \rho_e/L_T$, and velocity-gradient forcing ratio $\mathcal{Q} \equiv L_T/(v_{{\rm th}e}\tau_{\rm comp})$ (Choudhury & Bott 2026 Eq. 63).

**Scale-free reduction:** Because $\langle\delta B_w^2\rangle/B_{\min}^2 = c_B \beta_e \rho_e/L_T$ and $\Omega_e/\nu_0^{\rm B} = \frac{4Z}{3\sqrt{\pi}}\Lambda_c (L_T/\rho_e)$, the factor $\rho_e/L_T$ cancels identically in the normalized wave rates:
$$\frac{\nu_{\rm HWI}(s,y,\xi)}{\nu_0^{\rm B}} = \frac{4Z}{3\sqrt{\pi}} c_B \frac{\beta_e \Lambda_c}{b(s)^2}\,\hat{\nu}_{\rm HWI}(y,\xi;\beta_{e,\rm loc},\eta_{\rm loc}), \qquad \frac{\nu_{\rm FH,0}(s)}{\nu_0^{\rm B}} = \frac{2Z}{3\sqrt{\pi}} c_{\rm FH} \frac{\beta_e \Lambda_c}{b(s)^2}\,\mathcal{Q},$$
where $\beta_{e,\rm loc}(s) = \beta_e/b(s)^2$ and $\eta_{\rm loc}(s) = \eta_{\rm HWI}/b(s)^3$. Thus $\beta_e \Lambda_c$ is the sole parameter governing Coulomb-vs-wave competition (matching Drake et al. 2021, Perrone et al. 2025 Eq. 6, and Yerger et al. 2025 §6.5).

---

## 2. Construction of the Bounce-Averaged Operator $C_{\rm eff}[f_e]$

In a divergence-free magnetic flux tube ($dV \propto ds/B(s) \propto ds/b(s)$) threaded by bounded periodic mirrors $b(s) = B(s)/B_{\min} \in [1, R]$, electrons satisfy $\xi(s;\xi_0) = \sigma\sqrt{1 - (1-\xi_0^2)b(s)}$ ($\sigma = \pm 1$) with Jacobian $d\xi = \frac{b|\xi_0|}{|\xi|}d\xi_0$ and trapped-passing boundary $\xi_c = \sqrt{1 - 1/R}$.

### 2.1 Operator form and conservation / H-theorem properties
For $f_e = f_M(y)[1 + h_{\rm phys}(y,\xi_0)]$ with $h_{\rm phys} = (v_{{\rm th}e}/\nu_0^{\rm B}L_T)h$ and $d\ln T_e/ds = -1/L_T$ (heat flowing toward $+\hat{\mathbf{b}}$, unstable HWI waves propagating at $v_w > 0$), dividing the kinetic equation by $v|\xi|$ and averaging over a mirror period yields the exact flux-tube bounce-averaged Chapman–Enskog equation on the full passing domain $\xi_0 \in [-1,-\xi_c)\cup(\xi_c,1]$ (preserving HWI's $\pm\xi$ asymmetry):
$$\frac{1}{2}\frac{\partial}{\partial\xi_0}\!\left[\frac{1-\xi_0^2}{|\xi_0|}\left\langle\frac{|\xi(s)|}{b(s)}\nu_{\rm tot}(s,y,\xi)\right\rangle_{\!s}\frac{\partial h}{\partial\xi_0}\right] + w_b(\xi_0)\,\tilde{C}_{\varepsilon,ee}[h] + \sigma|\xi_0|\,\tilde{C}_{ee}^F[\bar{g}_1]$$
$$= -\sigma|\xi_0| y\!\left(y^2 - \tfrac{5}{2} - \epsilon_E\right) + \frac{1}{2}\frac{\partial}{\partial\xi_0}\!\left[(1-\xi_0^2)\left\langle\frac{1}{b(s)}\nu_{\rm HWI}(s,y,\xi)\frac{2y\,v_w(s)}{v_{{\rm th}e}}\right\rangle_{\!s}\right],$$
where:
- $\nu_{\rm tot}(s,y,\xi) = \nu_{D,ei}(y) + \nu_{D,ee}(y) + \nu_{\rm HWI}(s,y,\xi) + \nu_{\rm FH}(s,y,\xi) + \nu_{\rm LR}(s,y,\xi)\mathbf{1}_{b(s)\le b_{\rm crit}}$,
- $w_b(\xi_0) = \langle |\xi_0|/(b(s)|\xi(s)|)\rangle_s$,
- $\tilde{C}_{\varepsilon,ee}[h] = \frac{1}{y^2 f_M}\partial_y[y G(y) f_M \partial_y h]$ with Chandrasekhar function $G(y) = [\mathrm{erf}(y) - \frac{2}{\sqrt{\pi}}ye^{-y^2}]/(2y^2)$ (symmetric negative semi-definite in the $y^2 f_M dy$ inner product, annihilating $h=\mathrm{const}$ to machine precision),
- $\tilde{C}_{ee}^F[\bar{g}_1] = 4\pi g + \frac{16\pi}{5}(y^{-2}I_5 + y^3 J_0) - \frac{8\pi}{3}(y^{-2}I_3 + y J_0)$ with $g = f_M \bar{g}_1$, $\bar{g}_1(y) = \frac{3}{2}\int_{|\xi_0|>\xi_c}\sigma|\xi_0|h\,d\xi_0$, $I_k = \int_0^y t^k g\,dt$, $J_k = \int_y^\infty t^k g\,dt$ (derived directly from the $\ell=1$ Rosenbluth potentials $\nabla^2_1 H_1 = -4\pi g$, $\nabla^2_1 G_1 = H_1$; solved without approximation via rank-$N_y$ Woodbury Schur complement),
- Trapped-passing boundary condition: $h(y,\pm\xi_c) = 0$ (static mirrors enforce symmetric trapped orbits carrying zero net odd flux; total pitch-angle flux continuity $J(+\xi_c^+) = J(-\xi_c^-)$ holds **exactly** speed-by-speed without $C_{\varepsilon,ee}$, and **exactly** speed-integrated with $C_{\varepsilon,ee}$, while at individual speeds with $C_{\varepsilon,ee}$ plus asymmetric HWI at $\Lambda_c=1$ there is a $\sim 3.2\%$ speed-exchange mismatch mediated by the omitted trapped region).
- Zero-current ambipolar field $\epsilon_E \equiv eE_\parallel L_T/T_e$ enforces $\langle j_\parallel \rangle_V = 0$ exactly (to $\sim 10^{-16}$).
- Flux-tube volume-averaged parallel heat flux (with local trough value $q_{\parallel,\min} = \langle 1/b\rangle_s \langle q_\parallel\rangle_V$ from $\nabla\cdot\mathbf{q}=0$):
  $$\frac{\langle q_\parallel\rangle_V}{q_{\rm fs}} = \frac{2\pi}{\langle 1/b\rangle_s}\frac{v_{{\rm th}e}}{\nu_0^{\rm B}L_T}\int_0^\infty y^5 f_M(y)\,dy \int_{|\xi_0|>\xi_c}\sigma|\xi_0|\,h(y,\xi_0)\,d\xi_0.$$

**H-theorem & dissipativity check (`exp5b_mirror_gap.json`):** For the full 5-mechanism test-particle operator ($R=2.87$, $\beta_e=100$, $\Lambda_c=1$, `QL`, $\mathcal{Q}=0.9$, $\alpha_{\rm LR}=2.0$), the symmetrized discrete energy operator satisfies $\lambda_{\max}(W C_{\varepsilon,ee}) = -9.45\times 10^{-19} \le 0$ and $\min \nu_{\rm tot} = 1.568 > 0$ across all $(y,\xi_0,s)$ faces, guaranteeing strict positive entropy production.

### 2.2 Wave-scattering components & self-consistent HWI amplitude closure
- **HWI (`nu_hat_hwi`):** Implements Yerger et al. (2025, `2405.06481`) Eq. (64a–d) with $\alpha_w = \beta_e v_w/v_{{\rm th}e} = 0.23$ (PIC mean over Table 1 range $0.19\text{–}0.28$), low-frequency dispersion Eq. (40) $\omega/\Omega_e = (\alpha_w/\beta_e)k_\parallel^2\rho_e^2$ (valid for $k_\parallel\rho_e \ll \sqrt{\beta_e}$), and principal resonances $n \in \{-1, 0, 1\}$. We include an explicit high-wavenumber cutoff $k_\parallel\rho_e \le k_{\max}\rho_e$ (`kmax_hwi`) and an exact cold-plasma whistler dispersion option (`cold_dispersion=True`, Yerger Eq. 69: $\omega/\Omega_e = [(\alpha_w/\beta_e)k_\parallel^2\rho_e^2]/[1 + k_\parallel^2\rho_e^2/\beta_e] < \alpha_w < 1$) to eliminate unphysical $k_\parallel\rho_e \gtrsim \sqrt{\beta_e}$ roots. *(Note on source typo: raw HTML of Eq. 64d prints $((k_\parallel\rho_e-0.5)/k_c)^p+1$, which vanishes at $k_\parallel\rho_e=0.1$ for $n=-1$ and is complex for $k_\parallel\rho_e<0.5$ for $n=0$; consistent with `2405.06481` Figs. 6 & 24, we clamp $u = \max(k_\parallel\rho_e-0.5, 0)$, giving $\int_0^{20} w_{-1}\,dk = 0.984$, $\int w_0\,dk = 0.083$, $\int w_1\,dk = 0.110$.)* We compare four models:
  - `QL`: exact $\delta$-function resonance (exposes the $90^\circ$ gap);
  - `QL_broad`: Dupree-broadened Lorentzian with $\Gamma(k) = \max(0.5\,k\,\eta_{\rm HWI}^{1/2}, \Gamma_{\min})$ (audited at $\Gamma_{\min}=10^{-6}$);
  - `SE`: Yerger Eq. (73) semi-empirical floor scaled with wave energy, $\nu_{\rm SE}/\Omega_e = (\langle\delta B_w^2\rangle/B_{\rm loc}^2)\max[\hat{\nu}_{\rm QL}, 0.5] = c_B \eta_{\rm loc}\max[\hat{\nu}_{\rm QL}, 0.5]$ (identical to $0.5\,\eta_{\rm HWI}$ at $c_B=1$ and vanishing cleanly as $c_B\to 0$);
  - `Drake21`: Drake et al. (2021) / Yerger Eq. (75) isotropic $0.1\,(\delta B_w/B)^2 y^{4/3}$.
- **Self-consistent HWI marginal-stability solver (`solve_self_consistent_hwi`):** Following Yerger et al. (2025) §6.5, let $q_{\rm crit}^* \equiv \beta_e q_{\rm SE}(R=1,\text{no }C,c_B=1)/q_{\rm fs} = 2.1215$ denote the uniform-field HWI marginal-stability flux threshold and $q_0 = q_\parallel(c_B=0)$ the HWI-free heat flux set by Coulomb, mirrors, firehose, and lion roars. Whenever $\beta_e q_0/q_{\rm fs} \le q_{\rm crit}^*$, HWI is quenched ($c_B^{\rm sat} = 0$, $q_\parallel^{\rm sat} = q_0$); whenever $\beta_e q_0/q_{\rm fs} > q_{\rm crit}^*$, `solve_self_consistent_hwi` solves for the unique amplitude $c_B^{\rm sat} > 0$ such that $\beta_e \langle q_\parallel(c_B^{\rm sat})\rangle_V / q_{\rm fs} = q_{\rm crit}^*$ (and also tests the local-trough threshold variant $\beta_{e,\min} q_{\parallel,\min}/q_{\rm fs} = \langle 1/b\rangle_s \beta_e \langle q_\parallel\rangle_V / q_{\rm fs} = q_{\rm crit}^*$).
- **Oblique electron firehose (`nu_hat_firehose_shape`):** Symmetric in $\pm v_\parallel$ with base rate $\nu_{\rm FH,0} = \frac{1}{2}\beta_e/\tau_{\rm comp}$ (from marginal $\Delta_e \simeq -2/\beta_e$, Choudhury & Bott 2026 Eq. 64), tested in both `isotropic` and `oblique_resonant` ($n=\pm 1$, flat-top roll-off at $k_\parallel\rho_e=0.5$) forms.
- **Secondary lion-roar whistlers (`nu_hat_lion_roar`):** Symmetric quasi-parallel Gaussian packet around $k_\parallel\rho_e=0.6$ ($\sigma_k=0.25$) active only inside low-$B$ mirror troughs $b(s) \le b_{\rm crit} = 1 + 0.35(R-1)$ (Ley et al. 2023), parameterized by $\alpha_{\rm LR} = (\langle\delta B_{\rm LR}^2\rangle/B_{\min}^2)/\eta_{\rm HWI}$.

---

## 3. Main Quantitative Results

### 3.1 Exact Coulomb Limit & Mirror Refinement of Komarov et al. (2016)
On uniform $B$ ($R=1$, `exp1_coulomb.json`), our graded-$y$ solver ($y_i \propto s^{1.5}$, $N_y=256$, $y_{\max}=6.5$) reproduces:
- Lorentz gas ($Z\to\infty$): $\gamma_T = 13.5886$ vs exact $128/(3\pi) = 13.5812$ ($+5.4\times 10^{-4}$), $\epsilon_E = 1.5011$ (exact $1.5$).
- Hydrogen ($Z=1$, full $C_{ee}$): $\gamma_T = 3.2052$ vs exact Spitzer–Härm $\simeq 3.203$ ($+0.07\%$; note Braginskii's 2-Laguerre value is $3.1616$), $\epsilon_E = 0.7032$ (exact Spitzer–Härm $\simeq 0.703$; $0.7035$ at $N_y=192, y_{\max}=7.5$), Galilean residual ($y>0.1$) $2.5\times 10^{-4}$, momentum-conservation residual $1.8\times 10^{-4}$.
- Across $Z = \{1, 2, 3, 4, 10, \infty\}$ ($N_y=192, y_{\max}=7.5$): $\gamma_T = \{3.208, 4.938, 6.123, 7.004, 9.685, 13.597\}$.

For pure Coulomb + mirrors (`exp2_mirror.json`), calibrating $R$ to match Komarov et al. (2016) `(S_p, lam_eff/lam, S_D)`:

| Mirror regime (profile, $R$) | $\delta B_{\rm rms}/\langle B\rangle$ | $S_p$ | $\lambda_{\rm eff}/\lambda$ | $S_D$ | Exact $S_\kappa$ ($T+F$) | $T$-only | Lorentz $S_\kappa$ | K16 Eq. (19) ($\frac{\nu_\varepsilon}{\nu_\perp}=1$) | K16 Eq. (19) ($\frac{\nu_\varepsilon}{\nu_\perp}=0.61$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Secular (`sin4`, $R=2.87$) | 0.401 | 0.629 | 0.194 | 0.122 | **0.2214** | 0.2166 | 0.1233 | 0.2047 (+8.1%) | 0.1757 (+26.0%) |
| Saturated (`sin2`, $R=2.57$) | 0.311 | 0.739 | 0.269 | 0.199 | **0.3467** | 0.3358 | 0.2007 | 0.3135 (+10.6%) | 0.2747 (+26.2%) |
| Sharp wall (`|sin|`, $R=3.50$) | 0.297 | 0.761 | 0.298 | 0.227 | **0.4192** | 0.4083 | 0.2290 | 0.3495 (+19.9%) | 0.3086 (+35.8%) |
| Multimode ($R=2.57$) | 0.268 | 0.790 | 0.317 | 0.250 | **0.4314** | 0.4160 | 0.2522 | 0.3800 (+13.5%) | 0.3371 (+28.0%) |

(At converged $(128,64,192)$ resolution, secular $S_\kappa = 0.2198$ and saturated $S_\kappa = 0.3441$, residuals $\le 1.8\times 10^{-13}$.) The Lorentz limit matches the exact Chandran–Cowley integral $S_D$ to $<1\%$; including full $C_{ee}$ shows mirror suppression of thermal conductivity is **8–20% weaker** than Eq. (19) with $\nu_\varepsilon/\nu_\perp=1$ and **26–36% weaker** than Eq. (19) with Komarov's $\nu_\varepsilon/\nu_\perp=2.0/3.3\approx 0.61$. Turning off $C_{ee}^F$ shifts $S_\kappa$ by only $2.2\text{–}3.2\%$, bounding the trapped-particle field-term momentum-exchange uncertainty.

![Mirror suppression and MC finite lam/l_B](figures/fig1_mirror_mc.png)

### 3.2 HWI Analytic Benchmarks, Return-Current Advection, and the 90° Scattering Gap
- **Exact pure-`Drake21` analytic check** ($\nu_w \propto y^{4/3}$, $g=4/3$, zero current): exact $\alpha_{10} = g/2 = 2/3 \implies \beta_e q_{\rm adv}/q_{\rm fs} = \frac{2}{3}(0.23) = 0.15333$. Our solver gives `0.15338` ($+2.9\times 10^{-4}$) and `beta_e q_diff/q_fs = 6.48917` vs exact `6.48643` ($+4.2\times 10^{-4}$) at $N_y=128$, invariant to 7 digits across $\Lambda_c \in \{0.1, 1.0, 100.0\}$.
- **Zero-current return current strongly reduces wave advection:** Without $E_\parallel$, enthalpy drift gives $\beta_e q_{\rm adv}^{\rm no\text{-}E}/q_{\rm fs} = \frac{5}{2}\alpha_w = 0.575$ (matching the uncompensated last term in Yerger Eq. 66). Enforcing $j_\parallel = 0$ leaves only the thermoelectric part (`exp3_hwi.json`): $+0.1539$ (`Drake21`), $+0.0253$ (`SE`, 1.2% of `q_diff`), and **$-0.0614$** (`QL_broad` — **sign reversal** because $d\ln\nu/d\ln v < 0$ past the $k_\parallel\rho_e=0.5$ spectral knee).
- **Coulomb regularization of Yerger's 90° gap (uniform $B$, `exp3_hwi.json` & `exp5b_mirror_gap.json`):** Across $\beta_e \in [10, 200]$ (at imposed $c_B=1$), Coulomb collisions close the gap ($q_{\rm QL}/q_{\rm SE} \lesssim 1.50$, specifically $1.503$ at $\beta_e=100, \beta_e\Lambda_c=1.0$) **only for $\beta_e \Lambda_c \le 1.0$**. Throughout the whistler-dominated ICM regime ($\beta_e\Lambda_c \gg 1$), Coulomb scattering **fails**: at $\beta_e=100$ with unbounded tail, $q_{\rm QL}/q_{\rm SE} = 2.29$ ($\beta_e\Lambda_c=3$), $4.30$ ($10$), $8.30$ ($30$), $17.00$ ($100$), and $31.01$ ($300$). Auditing spectral-cutoff sensitivity (`exp3_kmax_audit` in `exp5b_mirror_gap.json`): the Coulomb-regularized regime $\beta_e\Lambda_c \le 1$ is cutoff-insensitive (`1.50` across $k_{\max}\rho_e \in [10,\infty)$), whereas cutting the unphysical high-$k$ tail at $k_{\max}\rho_e = 10$ ($5$) makes Coulomb failure even stronger at high $\beta_e\Lambda_c$: `QL/SE` rises to `20.00` (`26.40`) at $\beta_e\Lambda_c=100$ and `46.15` (`69.83`) at $\beta_e\Lambda_c=300$. (Moreover, Perrone et al. 2025 Eq. 6 overestimates `SE` conductivity by $\sim 2.2\times$ at $\beta_e\Lambda_c=10$: `P25=0.231` vs `S_k(SE)=0.106`.)
- **Dupree resonance broadening fails as $\eta_{\rm HWI} \to 0$ (`exp5_joint_nonsep.json`):** Auditing the numerical width floor ($\Gamma_{\min}: 10^{-3} \to 10^{-6}$ caught an artificial plateau at $\eta_{\rm HWI}\le 10^{-3}$), with $\Gamma_{\min}=10^{-6}$ at $\beta_e=100, \Lambda_c=0.3$, `QL_broad` without Coulomb rises monotonically as $\sim \eta_{\rm HWI}^{-0.27}$: $\beta_e q_\parallel/q_{\rm fs} = 0.731$ ($\eta=0.5$), $0.871$ ($0.16$), $1.200$ ($0.04$), $1.713$ ($10^{-2}$), $3.307$ ($10^{-3}$), $7.708$ ($10^{-4}$), and with Coulomb $5.702$ at $\eta=10^{-4}$. At ICM scale separation ($\eta_{\rm HWI}\sim 10^{-13}$), neither Coulomb collisions nor Dupree broadening closes the gap alone.

![HWI 90-deg gap and Choudhury-Bott 2026 benchmark](figures/fig2_hwi_cb26.png)

### 3.3 Coexisting HWI + Oblique Electron Firehose (Choudhury & Bott 2026 Benchmark)
At $\beta_e = 20, \Lambda_c = 10$ (`exp4_firehose_cb26.json`, matching `2504.14000` Table 1 & §IV.4, at imposed $c_B=1$):
- **Even weak symmetric firehose regularizes the HWI 90° gap:** Adding $\mathcal{Q}=0.1$ isotropic firehose reduces `QL` from $\beta_e q_\parallel/q_{\rm fs} = 43.75$ to $8.10$ ($5.4\times$), and $\mathcal{Q}=0.9$ reduces it to $1.83$ ($24\times$ drop; `oblique_resonant`: $2.30$).
- **Reproduces `2504.14000` Eq. (64) with zero fitted parameters:** At $\mathcal{Q}=0.9$, $\mathcal{Q}\beta_e q_\parallel/q_{\rm fs} = 1.026$ (`SE`, iso), $0.967$ (`SE`, oblique), $1.645$ (`QL`, iso), $2.069$ (`QL`, oblique), directly reproducing $q_\parallel \sim q_{\rm fs}/(\mathcal{Q}\beta_e)$.

### 3.4 Mirror Trapping and the 90° Scattering Gap: Cutoff Sensitivity, Imposed-Amplitude Response, and Self-Consistent HWI Saturation

#### 3.4.1 Spectral-cutoff & dispersion-validity audit (why uniform-field pure `QL` has no finite physical baseline)
The low-frequency whistler dispersion relation $\omega/\Omega_e = (\alpha_w/\beta_e)k_\parallel^2\rho_e^2$ is valid only for $k_\parallel\rho_e \ll \sqrt{\beta_e}$ ($= 10$ at $\beta_e=100$; Yerger et al. 2025 §6.4.3). Without a high-$k$ cutoff, the $n=-1$ cyclotron root at $v_\parallel=0$ lies at $k_r\rho_e = \sqrt{\beta_e/\alpha_w} = 20.85 > \sqrt{\beta_e}$, and just below the $n=+1$ threshold $v_\parallel = 2\sqrt{\alpha_w/\beta_e} = 0.0959$, $n=0$ requires $k_0\rho_e = 2\sqrt{\beta_e/\alpha_w} = 41.70$ and $n=-1$ requires $k_r\rho_e = (1+\sqrt{2})\sqrt{\beta_e/\alpha_w} = 50.34$. Consequently, the unbounded-tail uniform-field `QL` value ($\beta_e q/q_{\rm fs} = 412.6$, `QL/SE = 194.5`) is **entirely an artifact of the assumed $k^{-3}$ tail beyond dispersion validity** and is removed as a physical baseline.

Our spectral-cutoff and cold-plasma-dispersion audit (`kmax_cutoff_audit` and `cold_dispersion_audit` in `exp5b_mirror_gap.json`, $\beta_e=100$, imposed $c_B=1$) shows:

| Case ($\beta_e=100$, imposed $c_B=1$) | $k_{\max}\rho_e=5$ | $k_{\max}\rho_e=10$ | $k_{\max}\rho_e=15$ | $k_{\max}\rho_e=20$ | $k_{\max}\rho_e=40$ | Unbounded ($k_{\max}=\infty$) | Cold-plasma disp. (Eq. 69) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform $R=1.00$ (no C): `QL/SE` | no finite sol. | no finite sol. | no finite sol. | no finite sol. | no finite sol. | *(tail artifact: 194.5)* | no finite sol. |
| Uniform $R=1.00$, C ($\Lambda_c=100$): `QL/SE` | 2061.1 | 1060.7 | 662.1 | 412.4 | 161.4 | 120.1 | — |
| Uniform $R=1.00$, C ($\Lambda_c=1$): `QL/SE` | 26.40 | 20.00 | 18.15 | 17.38 | 17.06 | 17.00 | 18.27 |
| Mirror `sin2`, $R=2.57$ (no C): `QL/SE` | *(low-$y$ cut)* | **2.319** | **2.301** | **2.299** | **2.298** | 2.297 | **2.306** |
| Mirror `sin2`, $R=2.57$, C ($\Lambda_c=100$): `QL/SE` | **2.167** | **2.164** | **2.163** | **2.163** | **2.163** | 2.163 | **2.163** |
| Mirror `sin4`, $R=2.87$ (no C): `QL/SE` | *(low-$y$ cut)* | **2.310** | **2.283** | **2.281** | **2.281** | 2.280 | **2.287** |
| Mirror `sin4`, $R=2.87$, C ($\Lambda_c=100$): `QL/SE` | **2.165** | **2.162** | **2.162** | **2.162** | **2.162** | 2.162 | **2.162** |

Cutting the spectrum anywhere in $k_{\max}\rho_e \in [5, 40]$ (all $< 41.70$) — or using the cold-plasma whistler dispersion relation (Yerger Eq. 69, where $\omega/\Omega_e < 1$ forbids any finite-$k$ root at $v_\parallel=0$) — leaves **no finite uniform-field collisionless `QL` solution** (every speed row up to $y=6.42$ has a zero-scattering gap for $k_{\max}\rho_e \le 15$, and thermal speeds up to $y=5.11$ still have a gap at $k_{\max}\rho_e=40$). By contrast, in mirrored fields ($R=2.57, 2.87$), adiabatic trapping removes $|\xi_0| < \xi_c \simeq 0.78\text{–}0.81$ so thermal passing electrons resonate at $k_\parallel\rho_e \sim O(1) \ll \sqrt{\beta_e}$: the collisionless `QL/SE` ratio is **2.30** (`sin2`, $R=2.57$) and **2.28** (`sin4`, $R=2.87$), varying by **$<0.16\%$** across $k_{\max}\rho_e \in [15, \infty)$ (and matching the cold-plasma dispersion relation to $<0.4\%$). *(At $k_{\max}\rho_e=5$ with `include_Coulomb=False`, only sub-thermal speeds $y \le 0.261$ lack a root; restoring trace Coulomb $\Lambda_c=100$ — where $\beta_e\Lambda_c = 10^4$ leaves thermal electrons collisionless while $y^{-3}$ Coulomb scattering regularizes $y\ll 0.1$ — extends cutoff invariance down to $k_{\max}\rho_e = 5$ to $<0.2\%$.)* Furthermore, `beta_scaling_audit` in `exp5b_mirror_gap.json` confirms asymptotic $\beta_e$-invariance across $\beta_e \in \{40, 100, 200, 400\}$ at $k_{\max}\rho_e = \sqrt{\beta_e}$: `QL/SE` stays in `2.382–2.293` (`sin2`, $R=2.57$) and `2.390–2.277` (`sin4`, $R=2.87$), with $c_B^{\rm sat}({\rm SE}) = 0.2689\text{–}0.2678$ / $0.1349\text{–}0.1343$ and $c_B^{\rm sat}({\rm QL}) = 0.6401\text{–}0.6134$ / $0.3190\text{–}0.3028$.

#### 3.4.2 Imposed-amplitude ($c_B=1$) fluxes vs self-consistent HWI saturation ($c_B^{\rm sat}$)
Holding $c_B = 1$ fixed in a mirrored field gives the **linear operator response to an imposed wave amplitude**, NOT a prediction of the saturated heat flux: at $\beta_e=100$ (Coulomb off), mirrors lower imposed-$c_B=1$ `SE` heat flux from $\beta_e q/q_{\rm fs} = 2.122$ ($R=1$) to $0.576$ ($R=2.57$) and $0.290$ ($R=2.87$) — far below the uniform-field HWI marginal-stability threshold — while leaving the waves that this flux is supposed to drive unchanged.

Enforcing **flux-threshold marginal stability** $\beta_e \langle q_\parallel(c_B^{\rm sat})\rangle_V / q_{\rm fs} = q_{\rm crit}^* \equiv 2.1215$ (`self_consistent_mirror_sweep` in `exp5b_mirror_gap.json`; note scaling the `SE` rate by $0.27$ at $R=2.57$ and $0.135$ at $R=2.87$ directly returns $\beta_e q/q_{\rm fs}$ to $2.108$ and $2.114$), mirrors do **not** suppress the collisionless saturated heat flux below $q_{\rm crit}^*/\beta_e$; instead, they **reduce the required saturated HWI fluctuation energy $c_B^{\rm sat}$** AND allow pure resonant `QL` to achieve finite, cutoff-insensitive saturation:

| Profile, $R$ | $\xi_c$ | Imposed ($c_B=1$) $\beta_e q_{\rm SE}/q_{\rm fs}$ *(not sat.)* | Imposed ($c_B=1$) $\beta_e q_{\rm QL}/q_{\rm fs}$ ($k_{\max}=15$, *not sat.*) | Imposed `QL/SE` | Self-consistent $c_B^{\rm sat}$ (`SE`, $\beta_e\langle q\rangle_V/q_{\rm fs}=2.12$) | Self-consistent $c_B^{\rm sat}$ (`QL`, $k_{\max}=15$, no C / trace C) | Trough-threshold $c_B^{\rm sat}$ (`SE` / `QL`, $\beta_e\langle q\rangle_V/q_{\rm fs}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform, $R=1.00$ | 0.000 | 2.122 | no finite sol. | $\infty$ | **1.000** | **no finite sol.** | 1.000 / no sol. (2.12) |
| `sin2`, $R=1.20$ | 0.408 | 1.216 | *(trace C: 3.35)* | — | **0.567** | *(trace C: 1.945)* | — |
| `sin2`, $R=1.50$ | 0.577 | 0.946 | *(trace C: 2.03)* | — | **0.440** | *(trace C: 1.076)* | 0.358 / — (2.60) |
| `sin2`, $R=2.00$ | 0.707 | 0.724 | 1.714 | 2.37 | **0.337** | **0.801** / 0.740 | 0.238 / 0.561 (3.00) |
| `sin2`, $R=2.57$ (saturated) | 0.782 | 0.576 | 1.325 | **2.30** | **0.2683** | **0.6167** / 0.5691 | 0.1671 / 0.3816 (3.40) |
| `sin2`, $R=3.50$ | 0.845 | 0.433 | 0.979 | 2.26 | **0.2019** | **0.4551** / 0.4179 | 0.1078 / 0.2419 (3.97) |
| `sin4`, $R=2.87$ (secular) | 0.807 | 0.290 | 0.661 | **2.28** | **0.1345** | **0.3041** / 0.2769 | 0.0921 / 0.2076 (3.10) |

(Notice that at `R=2.57` and `R=2.87`, `cB_sat(QL)` at $k_{\max}\rho_e=15$ is `0.6167` and `0.3041`, matching unbounded `0.6157` and `0.3037` to $<0.16\%$, with ratio $c_B^{\rm sat}({\rm QL})/c_B^{\rm sat}({\rm SE}) = 2.30$ and $2.26$! Under the local-trough flux threshold $\beta_{e,\min} q_{\parallel,\min}/q_{\rm fs} = q_{\rm crit}^*$, the flux-tube-averaged saturated flux rises to $q_{\rm crit}^*/\langle 1/b\rangle_s = 3.40$ (`sin2`) and $3.10$ (`sin4`), reducing $c_B^{\rm sat}$ by an additional factor $\approx \langle 1/b\rangle_s$.) Notice also the `n=0` numerical denominator floor audit (`exp5b_mirror_gap.json`): varying `dfloor` across $10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}$ leaves `QL` unchanged to 5 digits (`0.92254` to `0.92253` at `R=2.57`, `34.88495` to `34.88012` at `R=1.00`, $\Lambda_c=1$). Moreover, mirror trapping shifts the passing-electron advection flux from $-0.013$ (uniform, $\Lambda_c=1$) to $+0.011\text{–}+0.225$ (positive across $R>1$, because passing electrons stay at $|\xi|\ge \xi_c$ in the low-$B$ trough).

**Spatial-profile and threshold-value robustness (`hwi_spatial_ablation` and `threshold_sensitivity` in `exp5b_mirror_gap.json`):** Mirror regularization of the $90^\circ$ gap and the reduction in self-consistent $c_B^{\rm sat}$ do not rely on the assumed $1/b(s)^2$ spatial scaling of HWI along the mirror:
- Confining HWI strictly to low-$B$ mirror troughs ($b(s) \le 1 + 0.35(R-1)$, zero whistlers in the mirror peaks) still gives cutoff-insensitive `QL/SE = 2.125` (`sin2`, $R=2.57$, trace Coulomb $\Lambda_c=100$, identical at $k_{\max}\rho_e=10, 15$; collisionless `2.280/2.278` at $k_{\max}=40,\infty$) and `2.147` (`sin4`, $R=2.87$, trace Coulomb; collisionless `2.563/2.279/2.277` at $k_{\max}=15,40,\infty$), with $c_B^{\rm sat}({\rm SE}) = 0.3217$ (`sin2`) and $0.1438$ (`sin4`, $+7\%$ above baseline $0.1345$). Conversely, a spatially uniform relative amplitude $\delta B_w/B_{\rm loc}$ ($\nu_{\rm HWI}\propto b(s)$) gives `QL/SE = 2.58` (`sin2`) and `2.48` (`sin4`, invariant to $<0.7\%$ across $k_{\max}\rho_e\in[10,\infty)$) and $c_B^{\rm sat}({\rm SE}) = 0.1039$ / $0.0692$.
- Varying the marginal-stability threshold across the full PIC range $q_{\rm crit}^* \in \{1.5, 2.122, 3.0\}$ leaves the relative wave-energy reduction $c_B^{\rm sat}(R)/c_B^{\rm sat}(1)$ invariant to $<0.6\%$ (`0.2674–0.2689` at $R=2.57$; `0.1340–0.1349` at $R=2.87$), and HWI remains quenched in `79–82` of the 90 Exp 5 parameter combinations.

![Cutoff invariance, self-consistent HWI amplitude, imposed-amplitude response, and Dupree eta scaling](figures/fig4_mirror_gap_and_eta.png)

### 3.5 Full 5-Mechanism Operator: Imposed-Amplitude Closures vs Self-Consistent Saturation

#### 3.5.1 Imposed-amplitude ($c_B = 1$) non-separability benchmark (180 cases; *not* saturated fluxes)
Across **180 full 5-mechanism runs at fixed imposed HWI amplitude $c_B = 1$** (`exp5_joint_nonsep.json`: secular & saturated mirrors, $\Lambda_c\in\{0.03,0.1,0.3,1,3\}$ at $\beta_e=100$, `QL`/`SE`, $\mathcal{Q}\in\{0,0.3,0.9\}$, $\alpha_{\rm LR}\in\{0,0.5,2.0\}$):
- **Naive multiplicative closure** ($S_{\rm mult} = S_{\rm mir} S_{\rm HWI} S_{\rm FH} S_{\rm LR,rel}$) fails severely (triple-counting Coulomb resistance & missing gap closure): `SE` range `[0.591, 29620]`, `QL` range `[0.036, 1031.5]`, RMS multiplicative error factor **`91.8×` (`SE`) / `16.2×` (`QL`)**.
- **Naive Matthiessen sum** ($S_{\rm Matt}^{-1} = S_{\rm mir}^{-1} + (S_{\rm HWI}^{-1}-1) + (S_{\rm FH}^{-1}-1) + (S_{\rm LR,rel}^{-1}-1)$) fails by **`2.7×–84×`**: `SE` range `[0.119, 0.370]`, `QL` range `[0.012, 0.348]`, RMS error factor **`4.41×` (`SE`) / `6.57×` (`QL`)**, because mirror trapping multiplies wave resistance too (approaching the Lorentz factor $S_D$ in the wave-dominated limit, not the $C_{ee}$-relieved $S_{\rm mir}$).
- **Imposed-amplitude fit-free closure $S_{\rm imp}$:** Defining the mirror-rescaled wave resistance $w_{\rm wave} = (S_{\rm HWI}^{-1}-1) + (S_{\rm FH}^{-1}-1) + (S_{\rm LR,rel}^{-1}-1)(S_D/S_{\rm mir})$ (where $S_D/S_{\rm mir}$ prevents double-counting mirror suppression on the already-in-mirror lion-roar ratio $S_{\rm LR,rel}$),
  $$S_{\rm imp}(w_{\rm wave}) \equiv \frac{S_{\rm mir} + w_{\rm wave}\,S_D}{(1 + w_{\rm wave})^2}$$
  (smoothly recovering $S_{\rm mir}$ for $w_{\rm wave}\to 0$ and $S_D/w_{\rm wave}$ for $w_{\rm wave}\to\infty$) achieves RMS multiplicative error factor **`1.085×` on all 90 imposed-amplitude `SE` cases** (range **`[0.897, 1.346]`**, median **`1.035`**) and **`2.064×` on all 90 `QL` cases** (range `[0.060, 0.995]`, median `0.755`; irreducible error at $\mathcal{Q}=\alpha_{\rm LR}=0$ because mirrors close the uniform-$B$ `QL` $90^\circ$ gap inside $S_{\rm joint}$).
- **Trough localization of lion roars (Ley et al. 2023):** Localizing identical $b^{-2}$-weighted wave energy inside $b(s) \le 1+0.35(R-1)$ reduces $S_\kappa$ by an extra **5–15%** (`ratio = 0.852–0.951` across $\alpha_{\rm LR}\in[0.5,5.0]$) compared to spreading it uniformly over the mirror cell.

#### 3.5.2 Self-consistent HWI amplitude ($c_B = c_B^{\rm sat}$) across the 5-mechanism parameter space
When the HWI amplitude is instead determined self-consistently from the flux threshold $\beta_e \langle q_\parallel\rangle_V / q_{\rm fs} \le q_{\rm crit}^* = 2.1215$ (`self_consistent_5mech` in `exp5b_mirror_gap.json`, $k_{\max}\rho_e = 15$):
- **Mirror shift of the HWI onset threshold:** For pure Coulomb + mirrors ($\mathcal{Q}=0, \alpha_{\rm LR}=0$), HWI turns on only when $\beta_e \Lambda_c > 2 q_{\rm crit}^*/[\gamma_T(1) S_{\rm mir}]$, raising the onset threshold from **$\beta_e\Lambda_c = 1.325$** (uniform $B$) to **$3.822$** (saturated `sin2`, $R=2.57$) and **$5.984$** (secular `sin4`, $R=2.87$).
- **Quenching across 82/90 of the Exp 5 grid:** Across all **90 unique** `(mirror, Lambda_c, Q, alpha_LR)` combinations of Exp 5, in **82/90** cases (all $\Lambda_c = 0.03$, all $\mathcal{Q}\ge 0.3$, and all $\alpha_{\rm LR}\ge 0.5$) the non-HWI mechanisms alone already satisfy $\beta_e q_0/q_{\rm fs} \le 2.122$, so **HWI is quenched ($c_B^{\rm sat} = 0$)** and $q_\parallel^{\rm sat} = q_0$.
- **HWI-active cases (8/90) and transition slice ($\Lambda_c = 1.0$):** HWI is active only in the 8 cases with $\mathcal{Q}=0, \alpha_{\rm LR}=0, \Lambda_c \in \{0.1, 0.3, 1.0, 3.0\}$, where $\beta_e q_\parallel^{\rm sat}/q_{\rm fs} = 2.122$ is held by reduced wave amplitudes:
  - Saturated (`sin2`, $R=2.57$): $c_B^{\rm sat}({\rm SE}) = \{0.0852, 0.1712, 0.2259, 0.2504\}$ and $c_B^{\rm sat}({\rm QL}) = \{0.1233, 0.2652, 0.3724, 0.4434\}$ for $\Lambda_c = \{0.1, 0.3, 1.0, 3.0\}$ (approaching the collisionless limits $0.2683$ / $0.6167$).
  - Secular (`sin4`, $R=2.87$): $c_B^{\rm sat}({\rm SE}) = \{0.0213, 0.0698, 0.1045, 0.1212\}$ and $c_B^{\rm sat}({\rm QL}) = \{0.0284, 0.1082, 0.1695, 0.2084\}$ (approaching $0.1345$ / $0.3041$).
  - In the weak-forcing transition slice at $\Lambda_c = 1.0$, weak firehose ($\mathcal{Q} = 0.05, 0.10, 0.20$) smoothly reduces $c_B^{\rm sat}({\rm SE})$ from $0.2259 \to 0.1519 \to 0.0906 \to 0.0083$ before quenching at $\mathcal{Q} = 0.30$ (`sin2`, $\beta_e q_0/q_{\rm fs}=1.578$), and from $0.1045 \to 0.0417 \to 0.0036$ before quenching at $\mathcal{Q}=0.20$ (`sin4`, $\beta_e q_0/q_{\rm fs}=1.238$); lion roars quench HWI already at $\alpha_{\rm LR} = 0.10$ (`sin2`) and $\alpha_{\rm LR} = 0.05$ (`sin4`).
- **Fit-free self-consistent macroscale closure:** Combining the non-HWI resistance $w_{\rm non\text{-}HWI} = (S_{\rm FH}^{-1}-1) + (S_{\rm LR,rel}^{-1}-1)(S_D/S_{\rm mir})$ with the HWI threshold $S_{\rm crit} = 2 q_{\rm crit}^*/[\gamma_T(1)\beta_e\Lambda_c]$ gives:
  $$S_\kappa^{\rm sat,pred} = \min\!\big(S_{\rm imp}(w_{\rm non\text{-}HWI}),\; S_{\rm crit}\big).$$
  Across all 90 Exp 5 configurations, this fit-free self-consistent closure achieves an RMS multiplicative error factor of **`1.039×`** (range **`[0.909, 1.123]`**, median **`1.001`**; `1.041×` on the 82 HWI-quenched cases), and inverting $S_{\rm imp}(w_{\rm non\text{-}HWI} + c_B(S_{\rm HWI,1}^{-1}-1)) = S_{\rm crit}$ yields a fit-free analytical estimate of $c_B^{\rm sat}({\rm SE})$ within `0.6–22%` for $\Lambda_c \ge 1.0$ (`0.1168/0.1205` vs exact `0.1045/0.1212` secular; `0.1915/0.1965` vs `0.2259/0.2504` saturated), with larger fractional error right above HWI onset (`+46%` at secular $\Lambda_c=0.3$, `2.5×` at secular $\Lambda_c=0.1$).

![Imposed-amplitude non-separability and Green-Kubo verification](figures/fig3_nonsep_gk.png)

---

## 4. Independent Verification (Unaveraged 2D $(s,\xi)$ PDE & $S^2$-Sphere Monte Carlo)

Zero imports from `ce_operator_solver.py` are used inside the MC kernels (`verify_s_xi_2d.py`, `exp6_mc_verify.json`).

**Diagnostic history (bugs caught & fixed during verification):**
1. Initial Euler–Maruyama Ito pitch-angle MC with naive reflection at $\xi=\pm 1$ showed a $-13\%$ bias at $R=1$ (`0.870` vs `1.000`). Replacing it with exact $S^2$-sphere tangent-plane random rotation removed the boundary bias (`S_D(R=1) = 0.963 ± 0.011`, $\langle\xi^2\rangle = 0.3334$, collisionless $|\Delta\mu|_{\max} = 4.25\times 10^{-8}$ over 100 mirror crossings).
2. Unstratified $N_p=6000$ Maxwellian draws for conserved-speed Lorentz $Z=1$ suffered severe $y^9$ shot noise (one $y=3.65$ particle shifted the exact analytic `L_QQ` from $13.96$ to $19.53$). Switching to deterministic stratified speed quadrature (24 bins, fixed $\nu_y\Delta t=0.04$) recovered `L_QQ_net = 9.104` vs exact `9.027` (**$+0.85\%$**, vs PDE `9.0965`: $+0.08\%$; `L_JJ = 2.258` vs `2.257`, **$+0.07\%$**).
3. Comparing the bounce-averaged `BA` solver against an **unaveraged 2D $(s,\xi)$ finite-volume PDE** (no bounce averaging) verified exact $R=1$ (`0.33331` vs `0.33333`) and monotone convergence in the strong-scattering `Asym10to1_FH_LR` case and in the $S^2$ MC, while at $\lambda/l_B = 100$ the first-order upwind 2D $(s,\xi)$ PDE undershoots `BA` for weaker-scattering `nu=1/b^2` cases (`0.718×` `sin2`, `0.810×` `sin4`, `0.863×` `FH1.5`):

| Test case | Method | Ref (`BA` or exact) | Independent check | Diff / ratio |
|---|---|---:|---:|---|
| Lorentz $Z=1$, uniform $B$ | Stratified $S^2$ MC | 9.0965 (exact 9.0270) | 9.1036 | **$+0.85\%$** vs exact ($+0.08\%$ vs PDE) |
| Coulomb $C_{ei}+C_{ee}^T$, uniform $B$ | $S^2$ Green–Kubo MC | 1.7972 | $1.7560\pm 0.1061$ | **$-2.3\%$** ($-0.4\sigma$) |
| Asym. 10:1 wave + Coulomb, uniform $B$ | $S^2$ GK MC ($N_p=16\text{k},\Delta t=0.01$) | 0.6424 | $0.6540\pm 0.0296$ | **$+1.8\%$** ($+0.4\sigma$) |
| Mirror (`sin2`, $R=2.57$) + Coulomb | $S^2$ GK MC ($\lambda_0/l_B=60$) | 0.7141 | $0.7820\pm 0.0655$ | **$+9.5\%$** ($+1.0\sigma$) |
| Mono: Asym 10:1 + Mir + FH + LR ($\lambda_0/l_B=30$) | $S^2$ MC vs 2D $(s,\xi)$ PDE | 0.03137 (2D PDE; BA 0.01857) | $0.03348\pm 0.00053$ | **$+6.7\%$** vs 2D PDE |
| Thermal: Mirror + C + Asym + FH + LR ($\lambda_0/l_B=50$) | $S^2$ GK MC (finite $\lambda_{\rm eff}/l_B$) | 0.0563 (BA $\lambda\to\infty$) | $0.1181\pm 0.0045$ | $2.10\times$ (finite $\lambda_{\rm eff}/l_B\sim 6\text{–}10$) |
| True $90^\circ$ gap ($\nu\equiv 0$ on $|\xi|\le 0.15$, 5:1 asym): $R=1$ vs mirrors ($\lambda/l_B=10$) | Unaveraged $S^2$ MC (`true_90deg_gap_mc_check`) | $R=1$: $\infty$; `sin2`: 0.3467; `sin4`: 0.1751 (BA) | $R=1$: ballistic ($D(t)/D(t/2)=1.99$); `sin2`: $0.3971\pm 0.0083$; `sin4`: $0.2255\pm 0.0052$ | $R=1$ diverges; mirrors finite (**$1.15\times$**, **$1.29\times$** BA; $\langle\xi^2\rangle=0.333$) |
| Collisionless mirrored HWI (`kmax=15`, `cold_Eq69`, $c_B^{\rm sat}$) | Matrix-free Gauss–Legendre analytical quadrature (`gl_quadrature_verification`) | `QL/SE`: 2.301/2.283; $c_B^{\rm sat}$: 0.2683/0.6167 (`sin2`), 0.1345/0.3041 (`sin4`) | `QL/SE`: 2.300/2.283; $c_B^{\rm sat}$: 0.2684/0.6167 (`sin2`), 0.1346/0.3042 (`sin4`) | **$\le 0.05\%$** on all `QL/SE` & $c_B^{\rm sat}$ (0.5% $N_y=64$ offset on raw fluxes) |

*(Note: For the finite-$\lambda/l_B$ sweep `mono_finite_lam` with $\nu = \nu_0/b(s)^2$, `MC` drops monotonically from $1.254\to 0.233$ (`secular`) and $1.601\to 0.426$ (`saturated`) vs asymptotic `BA` $0.1750$ and $0.3463$, ratios $1.33\times$ and $1.23\times$ at $\lambda_0/l_B=100$, consistent with the $(l_B/\lambda_{\rm eff})^{1/2}$ boundary-layer correction confirmed by the 2D $(s,\xi)$ PDE: $1.29\times$ at $\lambda_0/l_B=100$ for the asymmetric 4-mechanism case and $1.12\times$ at $\lambda_0/l_B=30$ for `sin2` $\nu=1/b^2$.)*

---

## 5. Convergence Tables (Including One Refinement Beyond Headline)

1. **Uniform Coulomb speed grid (`exp1_coulomb.json`, $y_{\max}=6.5$; $y_{\max}\in\{5.5,7.5\}$ shifts $\gamma_T(1)$ by $<0.05\%$ at $N_y=192$):**
   - $N_y=32$: $\gamma_T(1)=3.3416$, Lorentz err $+3.5\times 10^{-2}$, `gal(y>0.1)` $1.5\times 10^{-2}$
   - $N_y=64$: $\gamma_T(1)=3.2374$, Lorentz err $+8.7\times 10^{-3}$, `gal(y>0.1)` $3.9\times 10^{-3}$
   - $N_y=128$: $\gamma_T(1)=3.2116$, Lorentz err $+2.2\times 10^{-3}$, `gal(y>0.1)` $9.8\times 10^{-4}$
   - $N_y=192$ (headline): $\gamma_T(1)=3.2069$, Lorentz err $+9.7\times 10^{-4}$, `gal(y>0.1)` $4.4\times 10^{-4}$
   - $N_y=256$ (+1): $\gamma_T(1)=3.2052$, Lorentz err $+5.4\times 10^{-4}$, `gal(y>0.1)` $2.5\times 10^{-4}$
2. **Mirror-only 2D `(Ny, Nxi_half, Ns)` (`exp2_mirror.json`):**
   - Secular (`sin4`, $R=2.87$): `(32,16,32)` `0.22775` $\to$ `(64,32,96)` `0.22140` $\to$ `(96,48,128)` `0.22023` $\to$ `(128,64,192)` `0.21982` ($0.19\%$ step).
   - Saturated (`sin2`, $R=2.57$): `(32,16,32)` `0.35679` $\to$ `(64,32,96)` `0.34665` $\to$ `(96,48,128)` `0.34478` $\to$ `(128,64,192)` `0.34413` ($0.19\%$ step).
3. **Uniform HWI `QL`/`QL_broad`/`SE` (`exp3_hwi.json`, $\beta_e=40,\Lambda_c=10$):**
   - `(48,32)`: `68.514 / 0.8340 / 2.1077` $\to$ `(64,64)`: `67.316 / 0.8308 / 2.0957` $\to$ `(96,128)`: `67.723 / 0.8282 / 2.0886` $\to$ `(96,192)`: `67.655 / 0.8282 / 2.0883` ($\le 0.10\%$ step).
4. **Collisionless Mirror + pure `QL` (`exp5b_mirror_gap.json`, $\Lambda_c=100$, imposed $c_B=1$):**
   - `sin2`, $R=2.57$ ($k_{\max}\rho_e=15$): `(48,32,64)` `1.33037` $\to$ `(64,64,96)` `1.32531` $\to$ `(96,128,128)` `1.32146` $\to$ `(96,192,160)` `1.32149` ($0.002\%$ step).
   - `secular`, $R=2.87$ ($k_{\max}\rho_e=15$): `(48,32,64)` `0.66355` $\to$ `(64,64,96)` `0.66086` $\to$ `(96,128,128)` `0.65921` $\to$ `(96,192,160)` `0.65922` ($<0.002\%$ step; unbounded $k_{\max}=\infty$: `0.66295` $\to$ `0.65822` $\to$ `0.65822`).
5. **Full 5-mechanism joint operator (`exp5_joint_nonsep.json`, secular, `QL`, $\Lambda_c=1, \mathcal{Q}=0.9, \alpha_{\rm LR}=2.0$, imposed $c_B=1$):**
   - `(32,24,48)` `0.04116` $\to$ `(48,32,64)` `0.03967` $\to$ `(64,48,96)` `0.03984` $\to$ `(96,64,128)` `0.03961` $\to$ `(128,96,160)` `0.03951` ($0.25\%$ step, res $4.8\times 10^{-13}$).
6. **$S^2$ Green–Kubo MC (`exp6_mc_verify.json`, `AsymWave_unif_10to1`, PDE `0.6424`):**
   - `(4000, 0.04)` `0.7193±0.0538` ($+12.0\%$) $\to$ `(8000, 0.02)` `0.6981±0.0217` ($+8.7\%$) $\to$ `(16000, 0.02)` `0.6770±0.0268` ($+5.4\%$) $\to$ `(16000, 0.01)` `0.6540±0.0296` ($+1.8\%$).

---

## 6. Weakest Steps & What Remains Open

1. **No new nonlinear multi-instability PIC simulations:** Spectral shapes, wave speeds ($\alpha_w = 0.23$), firehose/lion-roar amplitudes ($c_{\rm FH}$, $\alpha_{\rm LR}$), and the HWI marginal-stability threshold ($q_{\rm crit}^*$) are imported from single- or dual-instability PIC literature rather than evolved self-consistently; nonlinear cross-coupling between HWI, firehose, lion roars, and mirror modes (mutual damping, modified marginal thresholds, non-Gaussian/kappa tails) is not modeled.
2. **HWI marginal-stability criterion in a mirrored field:** Our self-consistent saturation calculation enforces the uniform-field flux threshold $\beta_e \langle q_\parallel\rangle_V / q_{\rm fs} = q_{\rm crit}^* = 2.122$ (and checks the local-trough flux variant $\beta_{e,\min} q_{\parallel,\min}/q_{\rm fs} = q_{\rm crit}^*$). Because mirror trapping concentrates the heat flux into the narrow passing cone $|\xi|>\xi_c$ (creating a steeper passing-cone pitch-angle gradient $\partial f_1/\partial\xi$ at fixed total $q_\parallel$) while trapped electrons damp whistlers, determining whether nonlinear HWI saturation in a mirror is controlled by flux-tube-averaged heat flux, local trough heat flux, or the local kinetic growth rate requires self-consistent multi-instability PIC simulations.
3. **Assumed spatial profile of HWI along mirrors & finite $\lambda_{\rm eff}/l_B$:** Mirror regularization of the $90^\circ$ gap relies on HWI waves remaining active inside low-$B$ mirror troughs ($b\approx 1$), where $\beta_{e,\rm loc}=\beta_e/b^2$ is maximal, and on $l_B \ll \lambda_{\rm eff}$. If $\lambda_{\rm eff}/l_B$ is only $O(10)$, finite-$\lambda_{\rm eff}/l_B$ leakage increases $q_\parallel$ above the asymptotic bounce-averaged limit (by $\sim 2.1\times$ at $\lambda_{\rm eff}/l_B \sim 6\text{–}10$).
4. **1D field-line geometry & static mirrors:** Cross-field diffusion, field-line tangling/wandering (Rechester–Rosenbluth), mirror evolution ($\partial B/\partial t$), and the trapped-region even perturbation $f_1^{\rm trap}$ (bounded to $\le 3.2\%$ via $C_{ee}^F$ toggle in pure mirrors) are omitted.
5. **Ultra-high-$\beta$ exclusion:** For $\beta_e\rho_e/L_T \gtrsim 1$, Fokker–Planck scattering breaks down and nonlinear whistler barriers dominate (Davies et al. 2026).

---

## 7. Opened Primary References

1. Komarov, S. V., Churazov, E. M., Kunz, M. W. & Schekochihin, A. A. (2016), *Suppression of thermal conduction in a mirror-unstable plasma*, https://arxiv.org/abs/1603.00524 (Eqs. 5, 9–19, 34–36).
2. Komarov, S., Schekochihin, A. A., Churazov, E. & Spitkovsky, A. (2018), *Self-inhibiting thermal conduction in a high-$\beta$, whistler-unstable plasma*, J. Plasma Phys. 84, https://arxiv.org/abs/1711.11462 (Eqs. 3–4, 21–28).
3. Drake, J. F. et al. (2021), *Whistler-regulated MHD: Transport equations for electron thermal conduction in the high $\beta$ intracluster medium of galaxy clusters*, ApJ 923, 245, https://arxiv.org/abs/2007.07931 (Eqs. 1, 3–11, A37).
4. Ley, F., Zweibel, E. G., Miller, D. & Riquelme, M. (2023), *Secondary Whistler and Ion-cyclotron Instabilities driven by Mirror Modes in Galaxy Clusters*, https://arxiv.org/abs/2309.16751.
5. Perrone, L. M., Berlok, T. & Pfrommer, C. (2025), *Thermal conductivity with bells and whistlers: Suppression of the magnetothermal instability in galaxy clusters*, A&A (v2 Feb 2025), https://arxiv.org/abs/2402.06718 (Eqs. 5–6).
6. Yerger, E. L., Kunz, M. W., Bott, A. F. A. & Spitkovsky, A. (2025), *Collisionless conduction in a high-beta plasma: a collision operator for whistler turbulence*, J. Plasma Phys. 91, E20, https://arxiv.org/abs/2405.06481 (Table 1, Eqs. 2–10, 26, 38–45, 64a–d, 65–75, §6.4–6.5).
7. Choudhury, P. P. & Bott, A. F. A. (2026), *Modeling transport in weakly collisional plasmas using thermodynamic forcing*, Phys. Rev. E 113, 065212 (v3 Jun 2026), https://arxiv.org/abs/2504.14000 (Table 1, §IV.4 Eqs. 63–64).
8. Verscharen, D. et al. (2026), *Transport of electrons in tangled magnetic fields* (v2 May 2026), https://arxiv.org/abs/2605.04293.
9. Davies, R., Choudhury, P. P. & Bott, A. F. A. (2026), *Collisionless whistler heat-flux instability in ultra-high-$\beta$ plasmas* (v2 Sep 2026), https://arxiv.org/abs/2607.11761 (§4.1 Eq. 31).
