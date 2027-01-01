# Comparing Holographic-QCD, GPD, and Lattice-QCD Extractions of the Proton Gluon Gravitational Form Factors in a Common $\overline{\mathrm{MS}}(\mu = 2\text{ GeV})$ Convention (PC-004630)

## Executive Summary and Verdict Calibration (`partial`)

We present a unified, fully reproducible Bayesian and analytical investigation of the proton gluon gravitational form factors (GFFs) $A_g(t)$ and $D_g(t) = 4 C_g(t)$ over $0 \le -t \le 2.0\text{ GeV}^2$ in a single common $\overline{\mathrm{MS}}(\mu = 2.0\text{ GeV})$ renormalization convention, combining **all 48 verbatim publicly tabulated near-threshold $J/\psi$ photoproduction differential cross-section points** from GlueX (2023; 27 points, HEPData `140802`) and CLAS12 (2026; 21 points, Table VI) — plus all **28 verbatim total cross-section points** as an independent out-of-sample predictive check — against **both** the finite-$t$ single-ensemble lattice benchmark of Hackett, Pefkou, and Shanahan (2024; $a \approx 0.091\text{ fm}, m_\pi \approx 170\text{ MeV}$) and the first 4-spacing continuum-extrapolated physical-pion-mass lattice determination of $A_g(0)$ from ETMC (July 2026; $A_g(0) = 0.372(35)$).

**Why the verdict is calibrated as `partial`:** The open problem asks whether controlled reaction theory and physical-pion-mass, continuum- and volume-controlled lattice QCD calculations **at nonzero $t$** determine compatible $A_g(t)$ and $D_g(t)$. While this work provides a unified common-$\overline{\mathrm{MS}}(\mu=2\text{ GeV})$ comparison and exact 4-way systematic uncertainty budget, **continuum physical-pion-mass lattice QCD calculations of $A_g(t)$ and $D_g(t)$ at nonzero $t$ do not yet exist publicly** (ETMC July 2026 provides $Q^2=0$ moments only; Hackett et al. 2024 provides $t \neq 0$ at a single spacing and $m_\pi \approx 170\text{ MeV}$). In addition, raw differential CSV tables for J/$\psi$-007 (`arXiv:2207.05212` / `2602.14416`) are not publicly hosted on HEPData (Springer Nature ESM returned HTTP 503), so zero raw J/$\psi$-007 points are fabricated and J/$\psi$-007 enters strictly through its verbatim published Table 1 benchmarks.

### Six Principal Quantitative Findings (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)

1. **Analytical Origin of the LO-GPD vs hQCD Split and Wide $D_g(0)$ Spread (Two-Valley Quadratic Degeneracy):**
   In GPD factorization with $B_g = 0$, the exact cross-section kernel $G^2 = \frac{4}{\xi^4}\!\left[(1-\xi^2)A_g^2 + 8\xi^2 A_g C_g + 16\xi^4(1-t/(4M_N^2))C_g^2\right]$ is a parabola in $C_g(t)$ centered at $C_g^{\min}(t) = -A_g(t)/[4\xi^2(1-t/(4M_N^2))] \approx -0.15\text{ to }-0.25$. This creates a **two-valley likelihood surface** in $(C_g(0), m_C)$ — a shallow-$|C_g|$ valley ($C_g(0) \approx -0.27$, large $m_C \approx 2.35\text{ GeV}$, favored by $\Delta\log P = +6.5$ on combined GlueX+CLAS12 without an $m_C$ prior) and a $C_g^2$-dominated valley ($C_g(0) \approx -1.1$ to $-1.4$, small $m_C \sim 0.9\text{ GeV}$, selected by CLAS12's tight $m_C = 0.91 \pm 0.10\text{ GeV}$ prior). Meanwhile, holographic QCD scales as $[A_g(t)+4\eta^2 C_g(t)]^2$ with $\eta < \xi$ and no $(1-\xi^2)$ suppression. Directly refitting the 48 GlueX+CLAS12 points with verified zero-trapped-walker MCMC confirms a **$9.43\sigma$** joint discrepancy ($\chi^2/\text{dof}=25.44$, $\text{dof}=4$) between tripole LO GPD and fixed-normalization hQCD, a **$12.13\sigma$** LO-GPD tension with Hackett lattice, and a **$13.00\sigma$** LO-GPD tension with ETMC-normalized lattice.

2. **Finite-$t$ $D_g(t)$ Tension Between Mamo–Zahed `mz22` hQCD and Hackett Lattice — Normalization Dependence and Correction of Unthermalized-Walker Contamination:**
   At $t=0$, fixed-normalization Mamo–Zahed tripole hQCD (`hQCD_fixed_CT18_trip`, $\mathcal{N}e = 2.549$ fixed) yields $D_g(0) = -1.55 \pm 0.20$, consistent at $+1.58\sigma$ with Hackett $z$-expansion ($D_g(0) = -2.15 \pm 0.32$). At finite $-t \in [0.5, 1.5]\text{ GeV}^2$, however, it gives $D_g(-0.5) = -0.880 \pm 0.070$ and $D_g(-1.0) = -0.549 \pm 0.046$ vs Hackett's $-0.367 \pm 0.029$ and $-0.113 \pm 0.035$ (**$-6.73\sigma$ and $-7.54\sigma$ pointwise**; $\Delta D_g(-0.5) = -0.513 \pm 0.076$, $\Delta D_g(-1.0) = -0.437 \pm 0.058$; non-forward Mahalanobis $D_g^{\rm nf} = \mathbf{6.93\sigma}$, joint $9.12\sigma$). **Dependence on fixing $\mathcal{N}e = 2.549$ (Table 5c):**
   - **Freeing only $\mathcal{N}e$** in the tripole–tripole fit (`hQCD_marg_CT18_trip`, $\mathcal{N}e = 2.59 \pm 0.33$) lowers the pointwise tension at $-t = 0.5\text{ GeV}^2$ from **$-6.73\sigma$ to $-5.04\sigma$** ($\Delta D_g(-0.5) = -0.517 \pm 0.102$; $-7.46\sigma$ at $-t = 1.0\text{ GeV}^2$, $\Delta D_g(-1.0) = -0.435 \pm 0.058$) and lowers $D_g^{\rm nf}$ modestly from **$6.93\sigma$ to $6.48\sigma$** (joint $9.12\sigma \to 8.44\sigma$).
   - **Switching only $A_g(t)$ to a dipole at fixed $\mathcal{N}e = 2.549$** (`hQCD_fixed_CT18_diptrip`) gives $D_g^{\rm nf} = \mathbf{4.68\sigma}$ ($-4.34\sigma$ at $-t = 0.5\text{ GeV}^2$, $-5.85\sigma$ at $-t = 1.0\text{ GeV}^2$).
   - **Marginalizing $\mathcal{N}e$ with dipole $A_g(t)$** (`hQCD_marg_CT18_diptrip`, $\mathcal{N}e = 3.45 \pm 0.86$) lowers the pointwise tension at $-t = 0.5\text{ GeV}^2$ to **$-3.93\sigma$** ($\Delta D_g = -0.407 \pm 0.104$; $-5.10\sigma$ at $-t = 1.0\text{ GeV}^2$, $\Delta D_g = -0.313 \pm 0.061$) and gives $D_g^{\rm nf} = \mathbf{5.27\sigma}$ (joint $6.50\sigma$). Under the ETMC 2026 anchor (`hQCD_marg_ETMC26`), $D_g^{\rm nf}$ drops further to **$3.47\sigma$** ($-2.93\sigma$ at $-t = 0.5\text{ GeV}^2$, $-4.00\sigma$ at $-t = 1.0\text{ GeV}^2$). Physically, freeing $\mathcal{N}e$ cannot absorb the `mz22` $D_g(t)$ tension because the $E_\gamma$-dependence across GlueX+CLAS12 energy bins constrains $4\eta^2 C_g(t)/A_g(t)$ independently of overall normalization; switching the kinematic $s$-dependence itself from `mz22` to `mz19` (`hQCD_mz19_CT18_diptrip`) reduces $D_g^{\rm nf}$ to $3.21\sigma$ ($-2.90\sigma$ at $-t = 0.5\text{ GeV}^2$).
   - *Sampler bug correction and sampler-independent proof:* An earlier version of this analysis reported $D_g^{\rm nf} = 4.73\sigma$ (`hQCD_fixed_CT18_trip`), $-2.27\sigma$ at $-t=0.5\text{ GeV}^2$ (`hQCD_marg_CT18_trip`), and $D_g^{\rm nf} = 0.93\sigma$ (`hQCD_marg_CT18_diptrip`). Independent fresh-seed and per-walker log-posterior audits showed that those lower tensions were an initialization artifact: 1–3 out of 128 walkers (0.8%–3.6%) had remained stranded at $\Delta\log P = -62$ to $-311$ (posterior weight $< 10^{-27}$ to $10^{-135}$), inflating $\sigma(D_g(-0.5))$ by $1.5\times$ (`0.070 -> 0.106`), $2.3\times$ (`0.098 -> 0.227`, $\text{std}/\text{IQR}=2.22$), and $4.5\times$ (`0.099 -> 0.446`, $\text{std}/\text{IQR}=4.13$). Fixing walker initialization and mid-burn-in outlier rescue in [bayesian.py](bayesian.py) eliminates all trapped walkers (`frac_stuck = 0.0000`, $\text{std}/\text{IQR} = 0.97\text{--}1.01$, fresh-seed agreement $\le 1.6\%$ in mean/$D_g^{\rm nf}$ and $\le 3.6\%$ in std). Independently of MCMC, deterministic Laplace-Hessian and exact multi-start profile-likelihood checks (Table 5c) confirm our corrected $\sigma(D_g(-0.5))$ (`0.070/0.063/0.098/0.099` MCMC vs `0.069/0.061/0.099/0.109` exact profile $1\sigma$) and yield exact profile $\Delta\chi^2 = 45.12$ (`fixed_trip`, $6.72\sigma$), $28.70$ (`marg_trip`, $5.36\sigma$), and $17.83$ (`marg_diptrip`, $4.22\sigma$) at Hackett's $D_g(-0.5) = -0.367$ (vs $5.30$, $2.30\sigma$, for `mz19`).

3. **Exact 2-Loop NLO GPD Reduces Finite-$t$ $D_g(t)$ Tension, While Exposing a $3.3\text{--}5.7\sigma$ Multipole $A_g(t)$ Slope Tension That Flexible $z$-Expansions Cannot Discriminate:**
   Evolving GFFs from common $\overline{\mathrm{MS}}(\mu_0=2.0\text{ GeV})$ to $\mu_F = 1.5\text{ GeV}$ ($n_f=3$) via exact 2-loop $N=2$ singlet mixing yields $\mathbf{C}_{\rm eff} = [-0.14838,\; +0.41882]$ ($c_q^{\rm eff}/c_g^{\rm eff} = -0.3543$). Enforcing the physical perturbative branch $H_{\rm eff} + E_{\rm eff} > 0$ (excluding the disconnected unphysical quark-sign-flip mode at $m_A \approx 0.70\text{--}0.85\text{ GeV}$ separated by a $\Delta\log P \approx 9.9$ amplitude-zero barrier at $m_A = 1.30\text{ GeV}$):
   - **Finite-$t$ $D_g(t)$ agrees within large experimental uncertainties:** `NLO_GPD_CT18_th30` agrees in finite-$t$ $D_g(t)$ with `hQCD_marg_CT18_diptrip` at **`0.13 sigma`** ($\Delta D_g(-0.5) = +0.047 \pm 0.434$, $\Delta D_g(-1.0) = -0.021 \pm 0.193$), with `hQCD_fixed_CT18_trip` at **`0.11 sigma`**, and with Hackett lattice at **`1.37 sigma`** (`0.66 sigma` at `th00`, `0.73 sigma` at `th60`); under the ETMC 2026 anchor, `NLO_GPD_ETMC26_th30` agrees in $D_g^{\rm nf}$ with `hQCD_marg_ETMC26` at **`0.18 sigma`** and with lattice at **`0.49 sigma`**.
   - **A genuine multipole $A_g(t)$ slope tension persists:** Because destructive quark–gluon interference pushes the physical NLO GPD branch to a hard dipole mass $m_A = 2.033(176)\text{ GeV}$ (`CT18`) / $2.122(200)\text{ GeV}$ (`ETMC26`) above the $m_A = 1.30\text{ GeV}$ amplitude-zero barrier, rigid dipole–tripole NLO GPD disagrees with `hQCD_marg_CT18_diptrip` ($m_A = 1.233(127)\text{ GeV}$) at **`3.30 sigma` ($A_g$)** / **`4.39 sigma` (joint)** ($\Delta A_g(-0.5) = +0.095 \pm 0.029$ [$+3.35\sigma$], $\Delta A_g(-1.0) = +0.117 \pm 0.031$ [$+3.75\sigma$]; under `ETMC26`, `3.63 sigma` $A_g$ / `4.59 sigma` joint), and with `ETMC26_Ag0_HShape` ($m_A = 1.262\text{ GeV}$) at **`4.93 sigma` ($A_g$)** / **`4.84 sigma` (joint)** (`NLO_GPD_ETMC26_th30`) or `5.70 sigma` $A_g$ / `5.18 sigma` joint (`CT18`).
   - **Conformal $z$-expansion ($k_{\max}=4$) does not resolve or reconcile the NLO–hQCD split — it cannot discriminate between the models:** Relaxing rigid multipoles to an unconstrained (positivity-only) $k_{\max}=4$ conformal $z$-expansion lowers the formal joint Mahalanobis score between NLO GPD and hQCD from $4.39\sigma$ to **`0.20 sigma`** ($\chi^2/\text{dof}=0.41$, $\text{dof}=5$; $A_g = 0.40\sigma$, $D_g^{\rm nf} = 0.77\sigma$; previously $0.70\sigma$ before fixing stray walkers in `hQCD_zexp_k4`), **not** because the two models converge to a common form factor, but because the flexible fits lose discriminatory power as uncertainties inflate several-fold (Table 5b):
     - At $-t = 0.5\text{ GeV}^2$, the NLO GPD $A_g$ error grows $5.83\times$ ($0.014 \to 0.082$) and hQCD's grows $4.52\times$ ($0.025 \to 0.112$), enlarging the combined difference error $4.87\times$ ($0.029 \to 0.139$), while the central-value gap $\Delta A_g = A_g^{\rm NLO} - A_g^{\rm hQCD}$ stays comparable in magnitude with its **sign reversed**: **$-0.084 \pm 0.139$** ($-0.60\sigma$) vs $+0.095 \pm 0.029$ ($+3.35\sigma$) in the multipole fits. At $-t = 1.0\text{ GeV}^2$, $\Delta A_g = \mathbf{-0.043 \pm 0.108}$ ($-0.40\sigma$; $3.47\times$ larger error) vs $+0.117 \pm 0.031$ ($+3.75\sigma$).
     - In $D_g(t)$, the central-value gap **widens** rather than shrinks: at $-t = 0.5\text{ GeV}^2$, $\Delta D_g = \mathbf{+0.184 \pm 0.825}$ ($+0.22\sigma$) vs $+0.047 \pm 0.434$ ($+0.11\sigma$); at $-t = 1.0\text{ GeV}^2$, $\Delta D_g$ widens from $-0.021 \pm 0.193$ ($-0.11\sigma$) to **$\mathbf{+0.351 \pm 0.422}$** ($+0.83\sigma$); and at $-t = 1.5\text{ GeV}^2$, from $-0.057 \pm 0.141$ to **$\mathbf{+0.305 \pm 0.282}$** ($+1.08\sigma$).
     - Physically, with $2k_{\max}+2$ free gluon parameters, hQCD's single amplitude combination $A_g(t)+4\eta^2 C_g(t)$ times a free $\mathcal{N}e$ permits a non-monotonic upward bulge ($A_g(-0.25) = 0.458 \pm 0.110 > A_g(0) = 0.414 \pm 0.008$) compensated by a deeper $D_g(t)$. In a supplementary monotonicity-constrained $k_{\max}=4$ check ($A_g(t_i) \ge A_g(t_{i+1})$), removing that bulge still leaves $2.51\times$ wider combined $A_g(-0.5)$ error ($\Delta A_g(-0.5) = -0.018 \pm 0.072$, $A_g = 0.61\sigma$; $\Delta D_g(-1.0) = +0.325 \pm 0.203$, $D_g^{\rm nf} = 1.09\sigma$), while its multivariate joint score is sensitive to the correlation-eigenvalue cutoff (`5.81 sigma` at `rel_eig_tol = 1e-2` including a $\lambda/\lambda_{\max}=0.0114$ correlated $(A_g, D_g)$ mode, vs `1.44 sigma` at `2e-2`; analogously, unconstrained `zexp_k4` shifts from `0.20 sigma` at `1e-2` to `3.15 sigma` at `1e-3`, whereas the multipole tension stays stably at `3.84–4.39 sigma` across `1e-3..5e-2`). Against `ETMC26_Ag0_HShape`, `NLO_GPD_zexp_k4_CT18` retains a $2.51\sigma$ ($A_g = 3.00\sigma$) tension.

4. **Amplified NLO Quark–Gluon Destructive Interference Under ETMC July 2026 Continuum $A_g(0)$:**
   Replacing Hackett's single-ensemble $A_g(0) = 0.501(27)$ with ETMC's continuum physical-mass $A_g(0) = 0.372(35)$ increases $A_q(0) = 1 - A_g(0)$ from $0.499 \to 0.628$, driving the exact NLO destructive interference ratio $c_q^{\rm eff} A_q(0)/(c_g^{\rm eff} A_g(0))$ from **$-35.3\%$ (Hackett)** to **$-50.1\%$ (CT18)** to **$-59.8\%$ (ETMC 2026)**, suppressing the forward gluon-only cross section by a factor of $0.162$ (vs $0.419$ for Hackett). Simultaneously, `hQCD_marg_ETMC26` matches `ETMC26_Ag0_HShape` $A_g(t)$ to **`0.01 sigma`** across $0 \le -t \le 2\text{ GeV}^2$ while retaining a $3.47\sigma$ finite-$t$ $D_g(t)$ tension ($-2.93\sigma$ at $-t=0.5\text{ GeV}^2$, $-4.00\sigma$ at $-t=1.0\text{ GeV}^2$).

5. **Joint Experimental + Lattice Fits (Zero Double-Counting) & Independent Out-of-Sample Total Cross-Section Check (28 Verbatim Points):**
   With zero lattice double-counting (Hackett finite-$t$ likelihood applied once with no duplicate $A_g(0)$ or quark priors), `Joint_NLO_HackettFull` achieves $\chi^2_{\rm exp}/N = 1.03$ ($A_g(0) = 0.495(18)$, $m_A = 1.326(60)\text{ GeV}$) and `Joint_NLO_ETMC_HShape` achieves $\chi^2_{\rm exp}/N = 0.80$ ($A_g(0) = 0.408(26)$, $m_A = 1.326(72)\text{ GeV}$). Integrating over $[t_{\min}(E_\gamma), t_{\max}(E_\gamma)]$ via exact Gauss–Legendre quadrature (converged to $3.8\times 10^{-14}$ by $N_{\rm GL}=32$) confirms that exp-only NLO GPD fits overshoot the 7 near-threshold ($\xi(t_{\min}) \ge 0.45$) total cross-section points ($\chi^2/7 = 4.43\text{--}5.14$), whereas `Joint_NLO_ETMC_HShape` drops out-of-sample $\chi^2/7$ to **`1.23` (bare) / `1.40` (norm)** (`Joint_NLO_HackettFull`: `2.01` / `1.60`). Across all 28 total cross-section points, `Joint_hQCD_ETMC_HShape` achieves $\chi^2/28 = 1.09$ (norm), though at the cost of pulling $A_g(0)$ down to $0.273(41)$ ($-2.8\sigma$ below ETMC's $0.372(35)$) and $D_g(0)$ up to $-0.83(28)$ ($+3.1\sigma$ above Hackett's $-2.15(32)$).

6. **Four-Way Systematic Uncertainty Budget — What Actually Dominates Today:**
   - For **$A_g(t)$**: at $t=0$, the **lattice single-ensemble-to-continuum shift** ($\Delta A_g^{\rm lat} = 0.156$, Hackett $0.528 \to$ ETMC $0.371$, a $3.33\sigma$ shift) completely dominates over experimental error ($0.008$) and reaction/extrapolation errors ($\le 0.001$). At finite $-t = 0.5\text{--}2.0\text{ GeV}^2$, **reaction-model spread** ($|A_g^{\rm NLO} - A_g^{\rm hQCD}| = 0.095\text{--}0.117$ under multipoles) and the **lattice continuum / anchor shift** ($0.026\text{--}0.085$) dominate over multipole experimental error ($0.012\text{--}0.017$) and the NLO-GPD central-value extrapolation shift ($0.004\text{--}0.008$ across dipole, tripole, and $k_{\max}=4$ $z$-expansion); however, relaxing multipoles to a flexible $k_{\max}=4$ $z$-expansion inflates the $A_g(-0.5)$ posterior width itself to $0.082$ (NLO GPD) and $0.112$ (hQCD) (and shifts hQCD's central value by $+0.170$), making parametrization freedom comparable to the multipole model spread.
   - For **$D_g(t)$**: at $t=0$, **experimental+extrapolation posterior width** ($\sigma_{\rm exp} = 1.46$) and **skewness-cut / LO$\to$NLO / scale / anchor systematics** ($\Delta_{\xi}=1.36$, $\Delta_{\rm LO-NLO}=0.65$, $\Delta_{\mu_F}=0.48$, $\Delta_{\rm anchor}=0.38$) overwhelm lattice uncertainty ($0.32$). At $-t = 0.5\text{--}1.0\text{ GeV}^2$, experimental error ($0.50 \to 0.30$), anchor shift ($0.40 \to 0.31$), LO$\to$NLO shift ($0.26 \to 0.27$), and scale variation ($0.22 \to 0.19$) exceed Hackett lattice statistical error ($0.029\text{--}0.035$) by an order of magnitude.

---

## 1. Theoretical Framework & Common $\overline{\mathrm{MS}}(\mu = 2.0\text{ GeV})$ Convention

### 1.1 Exact 2-Loop $N=2$ Singlet Evolution and Energy–Momentum Conservation
All gluon and quark GFFs $(A_q, A_g)$ and $(C_q, C_g)$ ($D_i(t,\mu) \equiv 4 C_i(t,\mu)$) are defined at $\mu_0 = 2.0\text{ GeV}$ in $\overline{\mathrm{MS}}$ with $\alpha_s(2.0\text{ GeV}) = 0.303$ (matching Guo, Yuan, and Zhao, PRL 135, 111902, 2025 [`arXiv:2501.10532`]). With $a_s(\mu) = \alpha_s(\mu)/(4\pi)$, the running coupling and $N=2$ ($j=1$) singlet doublet $\mathbf{M}(t,\mu) = [F_q(t,\mu), F_g(t,\mu)]^T$ ($F \in \{A, C, D\}$) obey:
$$\frac{d a_s}{d \ln\mu^2} = -\beta_0 a_s^2 - \beta_1 a_s^3, \qquad \frac{d\mathbf{M}}{d\ln\mu^2} = -\!\left(a_s \boldsymbol{\gamma}^{(0)} + a_s^2 \boldsymbol{\gamma}^{(1)}\right)\!\mathbf{M},$$
with $\beta_0 = \frac{11}{3}C_A - \frac{4}{3}T_F n_f$, $\beta_1 = \frac{34}{3}C_A^2 - \frac{20}{3}C_A T_F n_f - 4 C_F T_F n_f$, and exact $\overline{\mathrm{MS}}$ 1-loop and 2-loop $N=2$ singlet anomalous dimensions (Floratos–Ross–Sachrajda NPB 152, 493 (1979); Furmanski–Petronzio PLB 97, 437 (1980); Moch–Vermaseren–Vogt NPB 691, 129 (2004)):
$$\gamma^{(0)}_{qq} = \frac{32}{9}, \quad \gamma^{(0)}_{qg} = -\frac{2}{3}n_f, \qquad \gamma^{(1)}_{qq} = \frac{11744 - 1248 n_f}{243}, \quad \gamma^{(1)}_{qg} = -\frac{611}{81}n_f,$$
and $\gamma^{(k)}_{gq} = -\gamma^{(k)}_{qq}$, $\gamma^{(k)}_{gg} = -\gamma^{(k)}_{qg}$ ($k=0,1$). Column sums vanish identically, guaranteeing exact energy–momentum tensor conservation $[1,1]\,\boldsymbol{\mathcal{E}}(\mu_1,\mu_0) = [1,1]$.

### 1.2 Reaction-Theory Amplitudes for $\gamma p \to J/\psi\, p$
With $s = W^2 = M_N^2 + 2 M_N E_\gamma$, $t = -|t| < 0$, $M_N = 0.938272\text{ GeV}$, $M_V = 3.096900\text{ GeV}$, $|\psi_{\rm NR}(0)|^2 = 1.0952/(4\pi)\text{ GeV}^3$:
$$\xi = \frac{M_V^2 - t}{2(s - M_N^2) - M_V^2 + t}, \qquad \eta = \frac{M_V^2}{2(s - M_N^2) - M_V^2 + t}.$$

1. **LO GPD (`2305.06992` Eqs. 5–7; CLAS12 `2602.22128`):**
   $\frac{d\sigma}{dt} = \frac{\alpha_{\rm em} e_c^2}{4(s - M_N^2)^2} \frac{(16\pi\alpha_s)^2}{3 M_V^3} |\psi_{\rm NR}(0)|^2 |G(\xi,t)|^2$, with $|G|^2 = (1-\xi^2)(H+E)^2 - 2E(H+E) + \left(1 - \frac{t}{4M_N^2}\right)E^2$, $H = \frac{2\kappa}{\xi^2}(A_g + 4\xi^2 C_g)$, $E = \frac{2\kappa}{\xi^2}(B_g - 4\xi^2 C_g)$, $\alpha_s = 0.3$, $\kappa = 1$ (Mellin) or $5/4$ (conformal).

2. **NLO GPD Evolved from Common $\mu_0 = 2.0\text{ GeV}$ (`2501.10532` Eqs. 8–10):**
   At $\mu_F$ (baseline $1.5\text{ GeV}$, scanned across $[1.06, 3.0]\text{ GeV}$),
   $$\bar{C}_g^{(1)}(\mu_F) = \frac{5}{4} + \alpha_s(\mu_F)\!\left[-0.369 - \frac{5(\beta_0 + \gamma^{(0)}_{gg})}{16\pi}\ln\frac{m_c^2}{\mu_F^2}\right], \qquad \bar{C}_q^{(1)}(\mu_F) = \alpha_s(\mu_F)\!\left[-0.891 - \frac{5\gamma^{(0)}_{gq}}{16\pi}\ln\frac{m_c^2}{\mu_F^2}\right],$$
   and $\mathbf{C}_{\rm eff}(\mu_F; \mu_0) = \alpha_s(\mu_F)\, [\bar{C}_q^{(1)}(\mu_F),\; \bar{C}_g^{(1)}(\mu_F)]\,\boldsymbol{\mathcal{E}}^{(1)}(\mu_F, \mu_0) = [-0.14838,\; +0.41882]$ at $\mu_F = 1.5\text{ GeV}$ ($n_f=3$). Because $c_q^{\rm eff} < 0$ opposes $c_g^{\rm eff} > 0$, we enforce the **physical perturbative branch** $H_{\rm eff} + E_{\rm eff} > 0$ (i.e. $c_g^{\rm eff} A_g(t) + c_q^{\rm eff} A_q(t) > 0$) across all data points inside MCMC to exclude the disconnected unphysical perturbative-breakdown mode at $m_A \approx 0.70\text{--}0.85\text{ GeV}$ where the NLO quark term overwhelms the LO gluon term (documented quantitatively via exact profile likelihood in Table 6b).

3. **Holographic QCD (`2204.08857` Eq. III.31 `mz22` and `1910.04707` Eq. VIII.58 `mz19`):**
   $\left.\frac{d\sigma}{dt}\right|_{\rm mz22} = \frac{(\mathcal{N}e)^2}{64\pi(s-M_N^2)^2} \cdot 8\!\left(\frac{s-M_N^2}{2}\right)^4 \left[\frac{A_g(t) + 4\eta^2 C_g(t)}{A_g(0)}\right]^2$, evaluated for both fixed $\mathcal{N}e = 2.549$ (`2204.08857` Table I) and marginalized $\mathcal{N}e$ (non-universal per `2103.03186` Eq. 30).

4. **Form-Factor Parametrizations & Open-Charm Cusp Perturbation:**
   Multipoles $F(t) = F(0)/(1-t/m_F^2)^p$ vs anchored conformal $z$-expansion $F(t) = F(0) + \sum_{k=1}^{k_{\max}} a_k (z(t)^k - z(0)^k)$ (`2310.08484` Eq. S22, $t_{\rm cut}=4m_\pi^2, t_{\max}=2.0\text{ GeV}$) with Hill–Paz priors ($\sigma_z = 3$, checked at $\sigma_z = 5$ and $m_\pi = 0.135\text{ GeV}$), plus optional $\Lambda_c\bar{D}/\Lambda_c\bar{D}^*$ threshold cusp modulation.

---

## 2. Verbatim Data Provenance & Statistical Methodology

All data are stored verbatim in [data/experimental_jpsi.json](data/experimental_jpsi.json):
- **GlueX 2023 (`arXiv:2304.03845`, HEPData `10.17182/hepdata.140802`)**: 27 differential points ($19.5\%$ correlated norm) + 18 total $\sigma$ points.
- **CLAS12 2026 (`arXiv:2602.22128`, Tables V–VI)**: 21 differential points ($11.13\%$ correlated norm removed in quadrature from Table VI point errors when marginalizing scale nuisances) + 10 total $\sigma$ points.
- **Kinematic cuts**: 48 total differential points; $\xi > 0.40$: 36 (20+16); **baseline $\xi > 0.45$: 25 (15+10)**; $\xi > 0.50$: 17 (12+5); $\xi > 0.55$: 12 (10+2).
- **Forward Anchors at $\overline{\mathrm{MS}}(\mu=2.0\text{ GeV})$**: CT18 (`1912.10053`) $A_g(0) = 0.414(8)$; ETMC Jul 2026 (`2607.20337` Tables VIII–IX) $A_g(0) = 0.372(35)$, $B_g(0) = 0.047(134)$; Hackett et al. (`2310.08484` Table I & `tab:fitparams`) dipole $A_g(0)=0.501(27), m_A=1.262(18)\text{ GeV}$ and $z$-exp $A_g(0)=0.526(31), D_g(0)=-2.15(32), A_q(0)=0.552(31), D_q(0)=-1.20(48)$ (with calibrated $\rho(a_1,a_2)$ and exact per-sample derivatives).
- **Zero Double-Counting in Joint Fits**: In `Joint_NLO_HackettFull`, the separate dipole $A_g(0)$ prior and separate quark-GFF priors are disabled so Hackett's finite-$t$ likelihood constrains $A_g(t)$, normalized quark shape $A_q(t)/A_q(0)$, $D_g(t)$, and $D_q(t)$ **strictly once** (with $A_q(0)=1-A_g(0)$). In `Joint_NLO_ETMC_HShape`, ETMC supplies $A_g(0)=0.372(35)$ once and Hackett supplies normalized shapes $A_g(t)/A_g(0), A_q(t)/A_q(0)$ and $D_g(t), D_q(t)$ once (no duplicate quark priors).
- **MCMC & Compatibility Metrics**: Four genuinely independent hybrid Stretch (45%) + DE-MC (40%) + Mode-Hop DE (15%) ensembles (32 walkers/chain) initialized strictly within $\Delta\log P \le \max(12, 2\,\text{ndim})$ of viable polished modes ($\Delta\log P \le 8$ of the global MAP), with mid-burn-in stuck-walker rescue during the first two-thirds of burn-in only (leaving the final third of burn-in and the entire production chain untouched affine-invariant MCMC). Every run records Vehtari split-$\hat{R}$, Sokal $\tau_{\rm int}$/ESS, `min_delta_log_prob`, and `frac_stuck_dlp_lt_4ndim` (`0.0000` across all 22 models, 13 sensitivity scans, 15 $z$-expansion fits, and 5 convergence runs). Pairwise compatibility is reported via BOTH exact pointwise 1D $Z(t_i)$ and differences $\Delta F \pm \sigma$ at $-t \in \{0, 0.5, 1.0, 1.5, 2.0\}\text{ GeV}^2$ AND scale-invariant correlation-matrix Mahalanobis tension $\chi^2 = \tilde{\mathbf{d}}^T \mathbf{R}^+ \tilde{\mathbf{d}}$ on non-redundant pivots $-t \in \{0, 0.5, 1.5\}\text{ GeV}^2$ (joint) and $\{0.5, 1.5\}\text{ GeV}^2$ (non-forward) with relative correlation cutoff $10^{-2}$.

---

## 3. Benchmarks, Limiting Cases, and Numerical Convergence Tables

### Table 1: Exact Analytical & Published Literature Benchmarks (Stage 1)
| Benchmark Test | This Work (`run_analysis.py`) | Published / Exact Target | Residual / Notes |
|---|---|---|---|
| EMT conservation $[1,1]\gamma^{(0,1)}$ ($n_f=3,4$) | $0.0$ | $0$ (exact) | Machine precision |
| EMT conservation $[1,1]\boldsymbol{\mathcal{E}}_{\rm NLO}(1.5,2.0)$ ($n_f=3,4$) | $0.0$ ($n_f=3$), $3.33\times 10^{-16}$ ($n_f=4$) | $0$ (exact) | $\le 3.3\times 10^{-16}$ |
| 1-loop analytic vs DOP853 ODE ($n_f=3,4$) | $4.44\times 10^{-16}$, $3.33\times 10^{-16}$ | $0$ (exact) | $\le 4.4\times 10^{-16}$ |
| NLO $\to$ Conformal LO limit ($c_q=0, c_g=\frac{5}{4}\alpha_s$) | Max rel. diff. $6.20\times 10^{-16}$ | $0$ (exact) | Machine precision |
| 2-loop evolution $2.0 \to 1.5\text{ GeV}$ (Hackett $A_g: 0.501$) | $A_g(1.5) = 0.4859,\; A_q(1.5) = 0.5251$ | `2501.10532` Table I: $0.486$ | Exact to 3 sig. fig. |
| 2-loop evolution $2.0 \to 1.5\text{ GeV}$ (CT18 $A_g: 0.414$) | $A_g(1.5) = 0.3900,\; A_q(1.5) = 0.6100$ | `2501.10532` Table I: $0.390$ | Exact to 3 sig. fig. |
| 2-loop evolution $2.0 \to 1.5\text{ GeV}$ (ETMC $0.623, 0.372$) | $A_g(1.5) = 0.3437,\; A_q(1.5) = 0.6513$ | Sum preserved: $0.995000$ | Exact |
| CLAS12 Table III LO GPD ($\xi>0.4$, $N=16$, Table VI) | $m_A=2.118(73)$, $C_g(0)=-1.350(450)$, $m_C=0.886(91)$, $\chi^2/\text{ndf}=1.285$ | `2602.22128`: $2.12(8)$, $-1.36(52)$, $0.89(11)$, $1.29$ | Exact reproduction |
| CLAS12 Table III hQCD (`mz22`, free $\mathcal{N}e$, $N=21$, stat err) | $m_A=1.602$, $C_g(0)=-0.702$, $m_C=1.147$, $\mathcal{N}e=3.72$, $\chi^2/\text{ndf}=0.54$ | `2602.22128`: $m_A=1.64(5)$, $C_g(0)=-0.38(11)$, $m_C=1.12(15)$, $\chi^2/\text{ndf}=0.62$ | Free $\mathcal{N}e$ trades off with $C_g(0)$ ($3.72$ vs fixed $2.55$); fixed $\mathcal{N}e=2.549$ on GlueX+CLAS12 gives $C_g(0)=-0.388(50)$ |
| Hackett Table I $z$-exp $F(0)$ calibration | $A_g=0.527(31)$, $A_q=0.552(31)$, $D_g=-2.14(32)$, $D_q=-1.20(47)$ | `2310.08484`: $0.526(31)$, $0.552(31)$, $-2.15(32)$, $-1.20(48)$ | Exact reproduction |

### Table 2: Numerical Convergence Tables (ODE Tolerance, Gauss–Legendre Quadrature, and MCMC Length)

**2a. 2-Loop Singlet Evolution ODE Convergence (`DOP853`, $\mu = 2.0 \to 1.27\text{ GeV}$, $n_f=3$):**
| `rtol` | `atol` | $\max |\boldsymbol{\mathcal{E}} - \boldsymbol{\mathcal{E}}_{\rm ref}|$ (ref `rtol=1e-13`) |
|---|---|---|
| $10^{-5}$ | $10^{-7}$ | $8.25\times 10^{-10}$ |
| $10^{-7}$ | $10^{-9}$ | $4.53\times 10^{-11}$ |
| $10^{-9}$ | $10^{-11}$ | $4.96\times 10^{-12}$ |
| $10^{-11}$ | $10^{-13}$ | $4.70\times 10^{-14}$ |
| **$10^{-12}$ (production)** / $10^{-13}$ | $10^{-14}$ / $10^{-15}$ | $< 4.7\times 10^{-14}$ / $0.0$ |

**2b. Out-of-Sample Total Cross-Section Gauss–Legendre Quadrature Convergence (28 points, `hQCD_marg_CT18_diptrip`):**
| $N_{\rm GL}$ | Max Rel. Diff. vs $N_{\rm GL}=128$ |
|---|---|
| 8 | $3.89\times 10^{-4}$ |
| 16 | $2.72\times 10^{-9}$ |
| 32 | $3.82\times 10^{-14}$ |
| **64 (production)** | $3.85\times 10^{-14}$ |
| 128 (beyond relied-on) | $0.0$ |

**2c. MCMC Step-Length & Independent-Seed Consistency (`NLO_GPD_CT18_th30`, physical $H_{\rm eff}+E_{\rm eff}>0$ branch, 4 independent chains $\times$ 32 walkers):**
| Run / $N_{\rm steps}$ per chain | Seed | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $\tau_{\rm int,max}$ | $m_A$ [GeV] | $C_g(0)$ | $A_g(-0.5)$ | $D_g(-0.5)$ |
|---|---|---|---|---|---|---|---|---|
| 800 | 501 | 1.0364 | 823 | 124.4 | $2.041(173)$ | $-0.421(509)$ | $0.3289$ | $-0.7031$ |
| 1600 | 502 | 1.1755 | 818 | 250.4 | $1.999(187)$ | $-0.726(772)$ | $0.3256$ | $-0.8733$ |
| 3200 | 503 | 1.0259 | 968 | 423.0 | $2.030(175)$ | $-0.517(688)$ | $0.3281$ | $-0.7333$ |
| 3200 (indep. seed) | 999 | 1.0262 | 989 | 414.0 | $2.049(168)$ | $-0.423(585)$ | $0.3296$ | $-0.7044$ |
| 3200 (Table 7 `xi_0.45`) | 42 | 1.0171 | 2182 | — | — | — | $0.331(12)$ | $-0.622(302)$ |
| 4000 (Table 4 production) | 15 | 1.0153 | 974 | — | $2.033(176)$ | $-0.537(743)$ | $0.328(14)$ | $-0.727(423)$ |
| **6400 (beyond relied-on)** | 504 | **1.0066** | **1238** | 661.8 | **$2.061(160)$** | **$-0.359(536)$** | **$0.3306$** | **$-0.6261$** |

Across independent seeds (`seed=15`, `42`, `503`, `504`, `999`), $m_A$ (`2.030–2.061 GeV`) and $A_g(-0.5)$ (`0.328–0.331`) agree within $\le 1.4\%$, confirming complete elimination of the disconnected sign-flip mode.

### Table 3: Model-Independent Conformal $z$-Expansion Truncation Convergence ($k_{\max} = 2, 3, 4, 5, 6$)
*Note:* To isolate gluon $z$-expansion truncation behavior cleanly, these runs hold the quark GFFs fixed at central Hackett dipole/tripole values ($A_q(0)=1-A_g(0), m_{Aq}=1.477\text{ GeV}, C_q(0)=-0.325, m_{Cq}=0.99\text{ GeV}$) while sampling all $2 k_{\max} + 2$ gluon + normalization parameters. Production comparisons rely on $k_{\max} = 4$; convergence is checked through $k_{\max}=5, 6$, $m_\pi = 135\text{ MeV}$, $\sigma_z = 5$, and a supplementary monotonicity-constrained $A_g(t)$ diagnostic.

| Model / Anchor | $k_{\max}$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ |
|---|---|---|---|---|---|---|---|---|
| `NLO_GPD_CT18` ($\sigma_z=3, m_\pi=169$) | 2 | 1.0057 | 1520 | $0.303(39)$ | $0.246(39)$ | $-0.56(1.32)$ | $-0.394(431)$ | $-0.313(238)$ |
| `NLO_GPD_CT18` | 3 | 1.0043 | 1648 | $0.322(83)$ | $0.257(57)$ | $-1.53(2.90)$ | $-0.558(621)$ | $-0.366(300)$ |
| **`NLO_GPD_CT18` (relied-on)** | **4** | **1.0076** | **1229** | **$0.319(82)$** | **$0.258(57)$** | **$-1.80(3.13)$** | **$-0.682(733)$** | **$-0.416(342)$** |
| `NLO_GPD_CT18` | 5 | 1.0085 | 1265 | $0.324(85)$ | $0.259(59)$ | $-1.32(2.70)$ | $-0.554(563)$ | $-0.349(267)$ |
| `NLO_GPD_CT18` (beyond relied-on) | 6 | 1.0193 | 1188 | $0.328(85)$ | $0.264(59)$ | $-1.80(3.02)$ | $-0.739(741)$ | $-0.441(356)$ |
| `NLO_GPD_CT18` ($m_\pi = 135\text{ MeV}$) | 4 | 1.0123 | 1310 | $0.324(97)$ | $0.259(62)$ | $-1.75(3.54)$ | $-0.594(628)$ | $-0.366(289)$ |
| `NLO_GPD_CT18` ($\sigma_z = 5$) | 4 | 1.0082 | 1113 | $0.358(108)$ | $0.283(69)$ | $-2.80(4.11)$ | $-1.004(895)$ | $-0.547(401)$ |
| `NLO_GPD_ETMC26` ($\sigma_z=3$) | 4 | 1.0061 | 1472 | $0.310(79)$ | $0.255(56)$ | $-1.20(2.86)$ | $-0.494(614)$ | $-0.325(287)$ |
| `hQCD_marg_CT18` | 2 | 1.0164 | 1199 | $0.261(49)$ | $0.192(47)$ | $-0.30(0.72)$ | $-0.556(113)$ | $-0.478(111)$ |
| `hQCD_marg_CT18` | 3 | 1.0143 | 1239 | $0.403(94)$ | $0.303(79)$ | $+1.02(1.88)$ | $-0.862(354)$ | $-0.783(220)$ |
| **`hQCD_marg_CT18` (relied-on)** | **4** | **1.0113** | **961** | **$0.402(112)$** | **$0.301(92)$** | **$-0.30(2.29)$** | **$-0.866(379)$** | **$-0.767(247)$** |
| `hQCD_marg_CT18` | 5 | 1.0285 | 899 | $0.361(130)$ | $0.267(103)$ | $-0.78(2.26)$ | $-0.829(399)$ | $-0.691(278)$ |
| `hQCD_marg_CT18` (beyond relied-on) | 6 | 1.0092 | 1326 | $0.441(96)$ | $0.333(80)$ | $-0.11(2.36)$ | $-0.923(385)$ | $-0.841(226)$ |
| `NLO_GPD_CT18` (diagnostic: monotone $A_g$) | 4 | 1.0065 | 1539 | $0.287(54)$ | $0.235(43)$ | $-0.74(2.47)$ | $-0.327(373)$ | $-0.239(167)$ |
| `hQCD_marg_CT18` (diagnostic: monotone $A_g$) | 4 | 1.0057 | 1125 | $0.306(47)$ | $0.225(43)$ | $-0.38(2.19)$ | $-0.636(278)$ | $-0.564(116)$ |

*Interpretation of $z$-expansion behavior:* While each model's own $z$-expansion posterior stabilizes from $k_{\max}=3$ through $k_{\max}=5\text{--}6$, the $A_g(t)$ posterior standard deviations inflate $4.5\text{--}5.8\times$ relative to the dipole–tripole fits ($0.014 \to 0.082$ in NLO GPD and $0.025 \to 0.112$ in hQCD at $-t = 0.5\text{ GeV}^2$). Moreover, for $k_{\max} \ge 3$ with positivity only, `hQCD_marg_CT18` exploits the single combination $A_g(t)+4\eta^2 C_g(t)$ times a free $\mathcal{N}e$ to bulge non-monotonically above $A_g(0)$ ($A_g(-0.25) = 0.458(110) > A_g(0) = 0.414(8)$ at $k_{\max}=4$) while pulling $D_g(-1.0)$ down from $-0.425(50)$ to $-0.767(247)$. As detailed in Table 5b, the resulting $0.20\sigma$ joint score between `NLO_GPD_zexp_k4_CT18` and `hQCD_zexp_k4_CT18` reflects a loss of discriminatory power rather than reconciliation, and even enforcing monotonic $A_g(t)$ leaves wide 1D errors ($A_g = 0.61\sigma$, $D_g^{\rm nf} = 1.09\sigma$) with a cutoff-sensitive correlated joint score ($1.44\sigma$ at `tol=2e-2`, $5.81\sigma$ at `tol=1e-2`).

---

## 4. Unified Multi-Model Comparison in Common $\overline{\mathrm{MS}}(\mu = 2.0\text{ GeV})$

### Table 4: Complete 22-Model Bayesian Suite + 3 Lattice Baselines (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
Gluon mass and scalar radii $\langle r_m^2\rangle_g = \frac{6}{A_g(0)}\!\left(\left.\frac{dA_g}{dt}\right|_0 - \frac{C_g(0)}{M_N^2}\right)$ and $\langle r_s^2\rangle_g = \frac{6}{A_g(0)}\!\left(\left.\frac{dA_g}{dt}\right|_0 - \frac{3C_g(0)}{M_N^2}\right)$ are reported as median $[q_{16}, q_{84}]$. Every model has `frac_stuck_dlp_lt_4ndim = 0.0000`.

| Model / Baseline | $N$ | $\chi^2_{\rm exp}/N$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(0)$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $A_g(-2.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ | $r_m^g$ [fm] | $r_s^g$ [fm] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Lattice: Hackett 2024 dipole** | — | — | — | — | $0.501(27)$ | $0.290(16)$ | $0.189(11)$ | $0.098(6)$ | $-2.58(85)$ | $-0.352(159)$ | $-0.135(67)$ | $0.797[0.723,0.866]$ | $1.147[0.990,1.290]$ |
| **Lattice: Hackett 2024 $z$-exp** | — | — | — | — | $0.528(31)$ | $0.289(14)$ | $0.191(14)$ | $0.086(15)$ | $-2.15(32)$ | $-0.367(29)$ | $-0.113(35)$ | $0.854[0.816,0.886]$ | $1.126[1.068,1.180]$ |
| **Lattice: ETMC26 $A_g(0)$ + H-Shape** | — | — | — | — | $0.371(35)$ | $0.203(22)$ | $0.135(17)$ | $0.061(12)$ | $-2.15(32)$ | $-0.367(29)$ | $-0.113(35)$ | $0.917[0.869,0.963]$ | $1.268[1.186,1.351]$ |
| `LO_GPD_CT18_trip` | 25 | 0.72 | 1.0004 | 12151 | $0.415(8)$ | $0.345(7)$ | $0.290(8)$ | $0.211(10)$ | $-1.08(10)$ | $-0.832(62)$ | $-0.654(40)$ | $0.511[0.495,0.528]$ | $0.779[0.748,0.809]$ |
| `LO_GPD_CT18_diptrip` | 25 | 0.76 | 1.0172 | 4036 | $0.415(8)$ | $0.341(7)$ | $0.285(9)$ | $0.208(10)$ | $-1.50(1.53)$ | $-0.984(611)$ | $-0.714(276)$ | $0.509[0.492,0.531]$ | $0.763[0.733,0.804]$ |
| `LO_GPD_conf_CT18`\* | 25 | 0.66 | 1.6777 | 1139 | $0.414(8)$ | $0.324(11)$ | $0.261(13)$ | $0.179(14)$ | $-5.08(1.70)$ | $-2.243(615)$ | $-1.202(288)$ | $0.990[0.903,1.068]$ | $1.645[1.482,1.782]$ |
| `NLO_GPD_CT18_th00` | 25 | 0.82 | 1.1463 | 725 | $0.413(8)$ | $0.324(12)$ | $0.261(16)$ | $0.180(17)$ | $-2.29(1.46)$ | $-0.901(496)$ | $-0.485(296)$ | $0.653[0.521,0.844]$ | $1.010[0.761,1.382]$ |
| **`NLO_GPD_CT18_th30` (baseline)** | **25** | **0.37** | **1.0153** | **974** | **$0.414(8)$** | **$0.328(14)$** | **$0.267(19)$** | **$0.187(21)$** | **$-2.15(2.97)$** | **$-0.727(423)$** | **$-0.446(187)$** | **$0.482[0.435,0.906]$** | **$0.688[0.602,1.488]$** |
| `NLO_GPD_CT18_th60` | 25 | 0.15 | 1.0081 | 1111 | $0.413(8)$ | $0.321(22)$ | $0.257(28)$ | $0.177(30)$ | $-3.45(3.61)$ | $-0.916(611)$ | $-0.471(286)$ | $0.655[0.451,1.158]$ | $1.006[0.622,1.931]$ |
| `NLO_GPD_CT18_trip` | 25 | 0.36 | 1.0086 | 1845 | $0.414(8)$ | $0.335(10)$ | $0.275(13)$ | $0.192(16)$ | $-1.20(1.35)$ | $-0.718(411)$ | $-0.512(206)$ | $0.476[0.438,0.552]$ | $0.687[0.614,0.831]$ |
| `hQCD_fixed_CT18_trip` | 48 | 0.96 | 1.0020 | 4995 | $0.414(8)$ | $0.276(8)$ | $0.194(9)$ | $0.106(7)$ | $-1.55(20)$ | $-0.880(70)$ | $-0.549(46)$ | $0.670[0.642,0.699]$ | $0.970[0.920,1.023]$ |
| `hQCD_fixed_CT18_diptrip` | 48 | 0.84 | 1.0017 | 4472 | $0.414(8)$ | $0.260(9)$ | $0.178(9)$ | $0.099(7)$ | $-1.06(14)$ | $-0.669(63)$ | $-0.450(46)$ | $0.643[0.620,0.669]$ | $0.867[0.828,0.910]$ |
| `hQCD_marg_CT18_trip` | 48 | 0.96 | 1.0014 | 2211 | $0.414(8)$ | $0.276(12)$ | $0.193(14)$ | $0.106(12)$ | $-1.59(36)$ | $-0.884(98)$ | $-0.548(47)$ | $0.670[0.620,0.731]$ | $0.971[0.886,1.075]$ |
| `hQCD_marg_CT18_diptrip` | 48 | 0.83 | 1.0124 | 1292 | $0.414(8)$ | $0.233(25)$ | $0.150(25)$ | $0.078(18)$ | $-1.80(79)$ | $-0.774(99)$ | $-0.425(50)$ | $0.751[0.655,0.883]$ | $1.037[0.885,1.257]$ |
| `hQCD_mz19_CT18_diptrip` | 48 | 0.88 | 1.0097 | 899 | $0.414(8)$ | $0.183(25)$ | $0.104(22)$ | $0.047(14)$ | $-2.71(1.34)$ | $-0.650(93)$ | $-0.271(41)$ | $0.967[0.760,1.093]$ | $1.342[0.980,1.570]$ |
| `LO_GPD_ETMC26` | 25 | 0.79 | 1.0133 | 2700 | $0.389(38)$ | $0.322(28)$ | $0.271(23)$ | $0.200(18)$ | $-1.14(99)$ | $-0.755(129)$ | $-0.577(79)$ | $0.500[0.476,0.528]$ | $0.752[0.715,0.797]$ |
| `NLO_GPD_ETMC26_th00` | 25 | 0.81 | 1.0251 | 789 | $0.383(42)$ | $0.309(30)$ | $0.254(24)$ | $0.181(18)$ | $-1.02(1.29)$ | $-0.504(209)$ | $-0.357(162)$ | $0.482[0.426,0.580]$ | $0.689[0.597,0.887]$ |
| **`NLO_GPD_ETMC26_th30`** | **25** | **0.40** | **1.0098** | **867** | **$0.368(39)$** | **$0.296(30)$** | **$0.244(26)$** | **$0.174(23)$** | **$-2.29(3.24)$** | **$-0.523(310)$** | **$-0.300(175)$** | **$0.490[0.410,1.020]$** | **$0.708[0.567,1.697]$** |
| `NLO_GPD_ETMC26_th60` | 25 | 0.19 | 1.0034 | 1063 | $0.365(35)$ | $0.289(28)$ | $0.235(28)$ | $0.165(27)$ | $-3.40(3.86)$ | $-0.686(579)$ | $-0.325(274)$ | $0.669[0.417,1.252]$ | $1.056[0.566,2.107]$ |
| `hQCD_marg_ETMC26` | 48 | 0.83 | 1.0059 | 957 | $0.375(35)$ | $0.210(30)$ | $0.135(26)$ | $0.070(18)$ | $-1.68(79)$ | $-0.706(112)$ | $-0.384(58)$ | $0.756[0.657,0.904]$ | $1.044[0.887,1.292]$ |
| `NLO_GPD_Hackett24_th30` | 25 | 0.32 | 1.0065 | 1525 | $0.501(26)$ | $0.381(20)$ | $0.300(19)$ | $0.200(19)$ | $-1.91(2.48)$ | $-0.919(510)$ | $-0.607(212)$ | $0.519[0.485,0.687]$ | $0.730[0.668,1.063]$ |
| `hQCD_marg_Hackett24` | 48 | 0.83 | 1.0076 | 1274 | $0.503(27)$ | $0.283(33)$ | $0.182(31)$ | $0.095(22)$ | $-2.17(96)$ | $-0.938(130)$ | $-0.517(65)$ | $0.747[0.654,0.887]$ | $1.031[0.882,1.259]$ |
| **`Joint_NLO_HackettFull`** | **25** | **1.03** | **1.0060** | **1195** | **$0.495(18)$** | **$0.299(7)$** | **$0.201(8)$** | **$0.108(8)$** | **$-2.15(53)$** | **$-0.354(23)$** | **$-0.118(13)$** | **$0.742[0.695,0.793]$** | **$1.058[0.959,1.161]$** |
| **`Joint_NLO_ETMC_HShape`** | **25** | **0.80** | **1.0057** | **2642** | **$0.408(26)$** | **$0.246(13)$** | **$0.165(11)$** | **$0.089(8)$** | **$-2.38(54)$** | **$-0.349(23)$** | **$-0.111(11)$** | **$0.807[0.751,0.867]$** | **$1.189[1.079,1.307]$** |
| **`Joint_hQCD_ETMC_HShape`** | **48** | **1.05** | **1.0113** | **1541** | **$0.273(41)$** | **$0.152(29)$** | **$0.097(21)$** | **$0.050(12)$** | **$-0.83(28)$** | **$-0.366(22)$** | **$-0.201(31)$** | **$0.706[0.652,0.805]$** | **$0.930[0.840,1.104]$** |

*\*Note on `LO_GPD_conf_CT18`:* Because the conformal factor $\kappa = 5/4$ brings both quadratic $C_g$ valleys to comparable depth, chains mix slowly between valleys ($\hat{R}_{\max}=1.68$); this illustrative conformal-LO variant is not used in any headline comparison.

*Verbatim J/$\psi$-007 Table 1 Benchmarks (`2207.05212`, $A_g(0)=0.414$, tripole):* Holographic QCD gave $m_A = 1.575 \pm 0.059\text{ GeV}$, $C_g(0) = -0.45 \pm 0.132$ ($D_g(0) = -1.80 \pm 0.53$), $m_C = 1.12 \pm 0.21\text{ GeV}$; LO GPD gave $m_A = 2.71 \pm 0.19\text{ GeV}$, $C_g(0) = -0.20 \pm 0.11$ ($D_g(0) = -0.80 \pm 0.44$), $m_C = 1.28 \pm 0.50\text{ GeV}$. Our GlueX+CLAS12 fits match these trends closely: `LO_GPD_CT18_trip` gives $m_A = 2.818(110)\text{ GeV}$, $C_g(0) = -0.270(26)$, $m_C = 2.352(115)\text{ GeV}$, while `hQCD_fixed_CT18_trip` gives $m_A = 1.863(56)\text{ GeV}$, $C_g(0) = -0.388(50)$, $m_C = 1.572(124)\text{ GeV}$.

---

## 5. Pairwise Compatibility Matrix, NLO Interference Barrier, & Out-of-Sample Validation

### Table 5: Scale-Invariant Multivariate Mahalanobis & Pointwise 1D Tensions (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
`Joint` evaluates $[A_g, D_g]$ on $-t \in \{0, 0.5, 1.5\}\text{ GeV}^2$; `NF` (non-forward) evaluates $[A_g, D_g]$ on $-t \in \{0.5, 1.5\}\text{ GeV}^2$; `zA` and `zD` give exact 1D pointwise $Z$-scores at $-t = [0, 0.5, 1.0, 1.5, 2.0]\text{ GeV}^2$.

| Comparison Pair | Joint $Z$ ($\chi^2/\text{dof}$, dof) | NF $Z$ | $A_g$ $Z$ | $D_g^{\rm nf}$ $Z$ | Pointwise $Z(A_g)$ $[0,0.5,1,1.5,2]$ | Pointwise $Z(D_g)$ $[0,0.5,1,1.5,2]$ |
|---|---|---|---|---|---|---|
| `LO_GPD_CT18_trip` vs `Hackett24_zexp` | **$12.13\sigma$** (28.17, 6) | $11.82\sigma$ | $8.15\sigma$ | $9.73\sigma$ | $[-3.53, +3.58, +5.96, +6.67, +6.96]$ | $[+3.18, -6.79, -10.18, -9.99, -7.64]$ |
| `LO_GPD_CT18_trip` vs `ETMC26_Ag0_HShape` | **$13.00\sigma$** (31.91, 6) | $12.30\sigma$ | $9.95\sigma$ | $9.73\sigma$ | $[+1.20, +6.09, +8.26, +9.34, +9.77]$ | $[+3.18, -6.79, -10.18, -9.99, -7.64]$ |
| `LO_GPD_CT18_trip` vs `hQCD_fixed_CT18_trip` | **$9.43\sigma$** (25.44, 4) | $8.95\sigma$ | $8.71\sigma$ | $4.23\sigma$ | $[+0.07, +6.35, +8.15, +8.64, +8.69]$ | $[+2.07, +0.51, -1.72, -3.25, -4.20]$ |
| `hQCD_fixed_CT18_trip` vs `Hackett24_zexp` ($\mathcal{N}e=2.549$ fixed) | **$9.12\sigma$** (19.86, 5) | $7.67\sigma$ | $3.40\sigma$ | **$6.93\sigma$** | $[-3.55, -0.75, +0.14, +0.63, +1.16]$ | $[+1.58, \mathbf{-6.73}, \mathbf{-7.54}, -5.58, -3.27]$ |
| `hQCD_fixed_CT18_diptrip` vs `Hackett24_zexp` ($\mathcal{N}e=2.549$ fixed) | $7.28\sigma$ (13.51, 5) | $6.63\sigma$ | $3.26\sigma$ | **$4.68\sigma$** | $[-3.56, -1.70, -0.74, -0.01, +0.76]$ | $[+3.11, -4.34, -5.85, -4.65, -2.77]$ |
| `hQCD_marg_CT18_trip` vs `Hackett24_zexp` (free $\mathcal{N}e$ only) | $8.44\sigma$ (17.37, 5) | $7.28\sigma$ | $3.32\sigma$ | **$6.48\sigma$** | $[-3.55, -0.68, +0.10, +0.52, +1.00]$ | $[+1.16, \mathbf{-5.04}, \mathbf{-7.46}, -5.33, -3.02]$ |
| `hQCD_marg_CT18_diptrip` vs `Hackett24_zexp` (free $\mathcal{N}e$ + dipole $A_g$) | $6.50\sigma$ (11.21, 5) | $6.95\sigma$ | $3.23\sigma$ | **$5.27\sigma$** | $[-3.55, -1.96, -1.44, -0.97, -0.37]$ | $[+0.40, \mathbf{-3.93}, \mathbf{-5.10}, -2.91, -1.35]$ |
| `hQCD_mz19_CT18_diptrip` vs `Hackett24_zexp` (free $\mathcal{N}e$, `mz19`) | $4.95\sigma$ (7.31, 5) | $6.09\sigma$ | $4.15\sigma$ | **$3.21\sigma$** | $[-3.55, -3.66, -3.28, -2.72, -1.90]$ | $[-0.41, -2.90, -2.92, -1.29, +0.07]$ |
| `hQCD_marg_ETMC26` vs `ETMC26_Ag0_HShape` | $4.04\sigma$ (5.43, 5) | $3.21\sigma$ | **$0.01\sigma$** | **$3.47\sigma$** | $[+0.08, +0.16, -0.01, +0.09, +0.40]$ | $[+0.54, -2.93, -4.00, -2.50, -1.08]$ |
| `NLO_GPD_CT18_th00` vs `Hackett24_zexp` | $4.57\sigma$ (6.49, 5) | $4.90\sigma$ | $5.14\sigma$ | **$0.66\sigma$** | $[-3.58, +1.89, +3.26, +3.72, +4.07]$ | $[-0.09, -1.08, -1.25, -1.14, -0.76]$ |
| `NLO_GPD_CT18_th30` vs `Hackett24_zexp` | $4.68\sigma$ (6.73, 5) | $4.73\sigma$ | $4.82\sigma$ | $1.37\sigma$ | $[-3.56, +1.98, +3.16, +3.55, +3.85]$ | $[0.00, -0.85, -1.76, -1.88, -1.42]$ |
| `NLO_GPD_CT18_th60` vs `Hackett24_zexp` | $3.39\sigma$ (4.26, 5) | $3.67\sigma$ | $3.97\sigma$ | **$0.73\sigma$** | $[-3.58, +1.24, +2.08, +2.42, +2.72]$ | $[-0.36, -0.90, -1.24, -1.22, -0.85]$ |
| `NLO_GPD_CT18_th30` vs `ETMC26_Ag0_HShape` | $5.18\sigma$ (7.82, 5) | $4.85\sigma$ | $5.70\sigma$ | $1.37\sigma$ | $[+1.17, +4.74, +5.18, +5.16, +5.15]$ | $[0.00, -0.85, -1.76, -1.88, -1.42]$ |
| `NLO_GPD_ETMC26_th30` vs `ETMC26_Ag0_HShape` | $4.84\sigma$ (7.07, 5) | $4.37\sigma$ | $4.93\sigma$ | **$0.49\sigma$** | $[-0.07, +2.49, +3.50, +4.05, +4.42]$ | $[-0.04, -0.50, -1.05, -0.97, -0.58]$ |
| `NLO_GPD_ETMC26_th30` vs `Hackett24_zexp` | $5.12\sigma$ (7.70, 5) | $4.90\sigma$ | $5.23\sigma$ | **$0.49\sigma$** | $[-3.23, +0.23, +1.76, +2.62, +3.23]$ | $[-0.04, -0.50, -1.05, -0.97, -0.58]$ |
| `NLO_GPD_CT18_th30` vs `hQCD_fixed_CT18_trip` | $4.19\sigma$ (5.73, 5) | $4.37\sigma$ | $3.21\sigma$ | **$0.11\sigma$** | $[-0.02, +3.17, +3.51, +3.58, +3.60]$ | $[-0.20, +0.36, +0.54, +0.34, +0.09]$ |
| `NLO_GPD_CT18_th30` vs `hQCD_marg_CT18_diptrip` | $4.39\sigma$ (5.47, 6) | $4.84\sigma$ | $3.30\sigma$ | **$0.13\sigma$** | $[-0.02, +3.35, +3.75, +3.89, +3.91]$ | $[-0.11, +0.11, -0.11, -0.40, -0.60]$ |
| `NLO_GPD_ETMC26_th30` vs `hQCD_marg_ETMC26` | $4.59\sigma$ (6.53, 5) | $5.21\sigma$ | $3.63\sigma$ | **$0.18\sigma$** | $[-0.15, +2.04, +2.95, +3.40, +3.62]$ | $[-0.18, +0.56, +0.45, +0.16, -0.04]$ |
| `NLO_GPD_zexp_k4_CT18` vs `hQCD_zexp_k4_CT18`\* | $0.20\sigma$\* (0.41, 5) | $0.21\sigma$ | $0.40\sigma$ | $0.77\sigma$ | $[+0.01, -0.60, -0.40, -0.15, +0.13]$ | $[-0.39, +0.22, +0.83, +1.08, +1.04]$ |
| `NLO_GPD_zexp_k4_mono_CT18` vs `hQCD_zexp_k4_mono_CT18`\* | $5.81\sigma$\* (8.22, 6) | $6.06\sigma$ | $0.61\sigma$ | $1.09\sigma$ | $[-0.07, -0.26, +0.16, +0.57, +0.98]$ | $[-0.11, +0.66, +1.60, +1.60, +1.21]$ |
| `NLO_GPD_zexp_k4_CT18` vs `Hackett24_zexp` | $3.50\sigma$ (4.45, 5) | $2.12\sigma$ | $4.06\sigma$ | **$1.01\sigma$** | $[-3.54, +0.36, +1.13, +2.00, +2.88]$ | $[+0.11, -0.43, -0.88, -1.14, -1.06]$ |
| `hQCD_zexp_k4_CT18` vs `Hackett24_zexp` | $4.38\sigma$ (6.10, 5) | $3.88\sigma$ | $3.14\sigma$ | $2.13\sigma$ | $[-3.54, +1.01, +1.17, +1.31, +1.47]$ | $[+0.80, -1.31, -2.62, -2.61, -2.16]$ |
| `NLO_GPD_zexp_k4_CT18` vs `ETMC26_Ag0_HShape` | $2.51\sigma$ (2.92, 5) | $3.14\sigma$ | $3.00\sigma$ | **$1.01\sigma$** | $[+1.19, +1.36, +2.07, +2.93, +3.79]$ | $[+0.11, -0.43, -0.88, -1.14, -1.06]$ |
| **`Hackett24_zexp` vs `ETMC26_Ag0_HShape`** | **$2.25\sigma$** (2.42, 6) | $2.76\sigma$ | **$3.05\sigma$** | $0.00\sigma$ | $[+3.33, +3.24, +2.53, +1.89, +1.33]$ | $[0, 0, 0, 0, 0]$ |

*\*Note on $z$-expansion comparisons and `rel_eig_tol` sensitivity:* As Table 5b demonstrates, the low $0.20\sigma$ score for unconstrained $k_{\max}=4$ `NLO_GPD` vs `hQCD` reflects $4.5\text{--}5.8\times$ $A_g$ error inflation and non-monotonic freedom rather than convergence to a common curve. Moreover, the multivariate joint score in both $k_{\max}=4$ fits is sensitive to a single tightly correlated $(A_g, D_g)$ eigenmode near the `rel_eig_tol = 1e-2` cutoff: for `zexp_k4`, `Joint Z` is $0.20\sigma$ at `tol = 1e-2, 2e-2` ($0.24\sigma$ at `5e-2`) but $3.15\sigma$ (`dof = 6`) at `1e-3`; for `zexp_k4_mono`, `Joint Z` is $5.81\sigma$ (`dof = 6`) at `1e-3, 1e-2` but $1.44\sigma$ (`dof = 5`) at `2e-2, 5e-2`. By contrast, the multipole comparison (`NLO_GPD_CT18_th30` vs `hQCD_marg_CT18_diptrip`) is completely stable across `tol = 1e-3..5e-2` (`4.39, 4.39, 3.88, 3.84 sigma`).

### Table 5b: Direct Pointwise Differences $\Delta F = F^{\rm NLO} - F^{\rm hQCD}$ — Multipole vs Conformal $z$-Expansion (CT18 Anchor)
| $-t$ [GeV$^2$] | Multipole $\Delta A_g$ ($Z$) | $z$-exp ($k_{\max}=4$) $\Delta A_g$ ($Z$; err ratio) | Monotone $k_{\max}=4$ $\Delta A_g$ ($Z$) | Multipole $\Delta D_g$ ($Z$) | $z$-exp ($k_{\max}=4$) $\Delta D_g$ ($Z$; err ratio) | Monotone $k_{\max}=4$ $\Delta D_g$ ($Z$) |
|---|---|---|---|---|---|---|
| $0.00$ | $-0.000 \pm 0.011$ ($-0.02$) | $+0.000 \pm 0.011$ ($+0.01$; $1.00\times$) | $-0.001 \pm 0.011$ ($-0.07$) | $-0.351 \pm 3.077$ ($-0.11$) | $-1.509 \pm 3.884$ ($-0.39$; $1.26\times$) | $-0.355 \pm 3.304$ ($-0.11$) |
| $0.25$ | $+0.064 \pm 0.022$ ($+2.89$) | $-0.098 \pm 0.142$ ($-0.69$; $6.42\times$) | $-0.033 \pm 0.071$ ($-0.47$) | $+0.047 \pm 0.939$ ($+0.05$) | $-0.218 \pm 1.443$ ($-0.15$; $1.54\times$) | $+0.150 \pm 0.983$ ($+0.15$) |
| **$0.50$** | **$+0.095 \pm 0.029$ ($+3.35$)** | **$-0.084 \pm 0.139$ ($-0.60$; $4.87\times$)** | **$-0.018 \pm 0.072$ ($-0.26$)** | **$+0.047 \pm 0.434$ ($+0.11$)** | **$+0.184 \pm 0.825$ ($+0.22$; $1.90\times$)** | **$+0.308 \pm 0.465$ ($+0.66$)** |
| **$1.00$** | **$+0.117 \pm 0.031$ ($+3.75$)** | **$-0.043 \pm 0.108$ ($-0.40$; $3.47\times$)** | **$+0.010 \pm 0.060$ ($+0.16$)** | **$-0.021 \pm 0.193$ ($-0.11$)** | **$+0.351 \pm 0.422$ ($+0.83$; $2.18\times$)** | **$+0.325 \pm 0.203$ ($+1.60$)** |
| $1.50$ | $+0.117 \pm 0.030$ ($+3.89$) | $-0.013 \pm 0.083$ ($-0.15$; $2.78\times$) | $+0.028 \pm 0.050$ ($+0.57$) | $-0.057 \pm 0.141$ ($-0.40$) | $+0.305 \pm 0.282$ ($+1.08$; $2.00\times$) | $+0.248 \pm 0.155$ ($+1.60$) |
| $2.00$ | $+0.109 \pm 0.028$ ($+3.91$) | $+0.009 \pm 0.065$ ($+0.13$; $2.33\times$) | $+0.041 \pm 0.042$ ($+0.98$) | $-0.070 \pm 0.116$ ($-0.60$) | $+0.217 \pm 0.209$ ($+1.04$; $1.80\times$) | $+0.161 \pm 0.134$ ($+1.21$) |

Across $k_{\max} = 3, 4, 5, 6$ (unconstrained positivity), the same loss of discriminatory power persists: $\Delta A_g(-0.5)$ remains sign-reversed ($-0.037$ to $-0.113$) with combined error $0.126\text{--}0.155$ ($4.4\text{--}5.4\times$ multipole), and $\Delta D_g(-1.0)$ widens to $+0.34\text{--}+0.42$ with combined error $0.37\text{--}0.42$ (Joint $Z = 1.44, 0.20, 0.50, 0.19\sigma$, respectively).

### Table 5c: $2\times 2$ Factorial Decomposition & Sampler-Independent Verification of hQCD vs Hackett Lattice $D_g(t)$ Tension (CT18 Anchor, $N=48$)
| hQCD Model | $\mathcal{N}e$ | $A_g(t)$ Form | $\chi^2_{\rm exp}/N$ | $\Delta D_g(-0.5)$ ($Z$) | $\Delta D_g(-1.0)$ ($Z$) | $D_g^{\rm nf}$ Mahalanobis $Z$ ($\chi^2/\text{dof}$) | NF $Z$ | Joint $Z$ (dof=5) |
|---|---|---|---|---|---|---|---|---|
| `hQCD_fixed_CT18_trip` | Fixed $2.549$ | Tripole ($p_A=3$) | 0.96 | $-0.513 \pm 0.076$ (**$-6.73\sigma$**) | $-0.437 \pm 0.058$ (**$-7.54\sigma$**) | **$6.93\sigma$** (26.17) | $7.67\sigma$ | $9.12\sigma$ |
| `hQCD_fixed_CT18_diptrip` | Fixed $2.549$ | Dipole ($p_A=2$) | 0.84 | $-0.302 \pm 0.070$ ($-4.34\sigma$) | $-0.337 \pm 0.058$ ($-5.85\sigma$) | **$4.68\sigma$** (12.75) | $6.63\sigma$ | $7.28\sigma$ |
| `hQCD_marg_CT18_trip` | Free: $2.59(33)$ | Tripole ($p_A=3$) | 0.96 | $-0.517 \pm 0.102$ (**$-5.04\sigma$**) | $-0.435 \pm 0.058$ (**$-7.46\sigma$**) | **$6.48\sigma$** (23.13) | $7.28\sigma$ | $8.44\sigma$ |
| `hQCD_marg_CT18_diptrip` | Free: $3.45(86)$ | Dipole ($p_A=2$) | 0.83 | $-0.407 \pm 0.104$ (**$-3.93\sigma$**) | $-0.313 \pm 0.061$ (**$-5.10\sigma$**) | **$5.27\sigma$** (15.82) | $6.95\sigma$ | $6.50\sigma$ |
| `hQCD_mz19_CT18_diptrip` | Free (`mz19`) | Dipole ($p_A=2$) | 0.88 | $-0.283 \pm 0.097$ ($-2.90\sigma$) | $-0.158 \pm 0.054$ ($-2.92\sigma$) | **$3.21\sigma$** (6.63) | $6.09\sigma$ | $4.95\sigma$ |

*Sampler-independent cross-check (`hqcd_laplace_profile_verification` in [results_summary.json](results_summary.json)):* Deterministic numerical Hessian (Laplace) and multi-start exact profile-likelihood ($\Delta\chi^2 = 1$) widths for $\sigma(D_g(-0.5))$ agree closely with the bug-fixed MCMC across all four `mz22` models — ruling out MCMC under-dispersion — and yield exact profile $\Delta\chi^2$ penalties at Hackett's $D_g(-0.5) = -0.367$ (excluding Hackett's $0.029$ error):
- `hQCD_fixed_CT18_trip`: $\sigma(D_g(-0.5))$ MCMC `0.0704` vs Hessian `0.0694` vs Profile `0.0694`; Profile $\Delta\chi^2 = 45.12$ ($6.72\sigma$).
- `hQCD_fixed_CT18_diptrip`: $\sigma(D_g(-0.5))$ MCMC `0.0632` vs Hessian `0.0622` vs Profile `0.0614`; Profile $\Delta\chi^2 = 20.88$ ($4.57\sigma$).
- `hQCD_marg_CT18_trip`: $\sigma(D_g(-0.5))$ MCMC `0.0982` vs Hessian `0.0995` vs Profile `0.0987`; Profile $\Delta\chi^2 = 28.70$ ($5.36\sigma$).
- `hQCD_marg_CT18_diptrip`: $\sigma(D_g(-0.5))$ MCMC `0.0993` vs Hessian `0.1106` vs Profile `0.1085`; Profile $\Delta\chi^2 = 17.83$ ($4.22\sigma$).
- `hQCD_mz19_CT18_diptrip`: $\sigma(D_g(-0.5))$ MCMC `0.0930` vs Hessian `0.0533` vs Profile `0.0486` (skewed non-Gaussian tail); Profile $\Delta\chi^2 = 5.30$ ($2.30\sigma$).

### Table 6: NLO Destructive Interference, Profile-Likelihood Amplitude-Zero Barrier, & Out-of-Sample Check
**6a. Exact NLO Quark–Gluon Interference Ratio at $t=0$ ($\mu_F = 1.5\text{ GeV}$, $\mu_0 = 2.0\text{ GeV}$, $n_f=3$):**
| Forward Anchor | $A_g(0)$ | $A_q(0)=1-A_g(0)$ | $c_q^{\rm eff} A_q(0)$ | $c_g^{\rm eff} A_g(0)$ | Destructive Ratio | Net $H / H_g$ | $\sigma / \sigma_g$ at $t=0$ |
|---|---|---|---|---|---|---|---|
| Hackett 2024 (single-ens.) | 0.501 | 0.499 | $-0.0740$ | $+0.2098$ | **$-35.3\%$** | 0.647 | 0.419 |
| CT18 global PDF | 0.414 | 0.586 | $-0.0870$ | $+0.1734$ | **$-50.1\%$** | 0.499 | 0.249 |
| **ETMC 2026 (continuum)** | **0.372** | **0.628** | **$-0.0932$** | **$+0.1558$** | **$-59.8\%$** | **0.402** | **0.162** |

**6b. Exact 1D Profile-Likelihood Scan over $m_A$ on `NLO_GPD_CT18_th30` (Unconstrained, Proving the Amplitude-Zero Barrier):**
| $m_A$ [GeV] | 0.70 | 0.80 | 0.90 | 1.10 | **1.30 (barrier)** | 1.50 | 1.80 | 2.05 | 2.30 | 2.60 |
|---|---|---|---|---|---|---|---|---|---|---|
| $-\log P(m_A)$ | 7.83 | 8.73 | 10.32 | 15.30 | **18.80** | 13.57 | 8.94 | 9.37 | 9.06 | 12.70 |
| Frac. pts with $H_{\rm eff}+E_{\rm eff} > 0$ | 0.00 | 0.00 | 0.00 | 0.04 | **0.12** | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

At $m_A \le 0.90\text{ GeV}$, the NLO quark term overwhelms the LO gluon term across 100% of the kinematic range (perturbative breakdown); enforcing $H_{\rm eff}+E_{\rm eff} > 0$ cleanly isolates the physical branch $m_A \ge 1.5\text{ GeV}$ and explains why multipole NLO GPD requires $m_A \approx 2.03\text{ GeV} > m_A^{\rm lattice} = 1.262\text{ GeV}$.

**6c. Independent Out-of-Sample Total Cross-Section Predictive Check (28 Verbatim GlueX + CLAS12 Points):**
| Model (MAP from differential fit only) | Validation Set | $N_{\rm tot}$ | $\chi^2 / N_{\rm tot}$ (bare) | $\chi^2 / N_{\rm tot}$ (with fitted exp. norm) |
|---|---|---|---|---|
| `hQCD_fixed_CT18_trip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.313 | 1.221 |
| `hQCD_fixed_CT18_diptrip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.281 | 1.228 |
| `hQCD_marg_CT18_trip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.352 | 1.214 |
| `hQCD_marg_CT18_diptrip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.421 | 1.244 |
| `hQCD_marg_ETMC26` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.580 | 1.245 |
| `Joint_hQCD_ETMC_HShape`\* | All GlueX+CLAS12 total $\sigma$ | 28 | 1.201 | 1.092 |
| `NLO_GPD_CT18_th30` (exp-only) | Near-threshold $\xi(t_{\min}) \ge 0.45$ | 7 | 5.089 | 5.139 |
| `NLO_GPD_ETMC26_th30` (exp-only) | Near-threshold $\xi(t_{\min}) \ge 0.45$ | 7 | 4.663 | 4.427 |
| **`Joint_NLO_HackettFull`** | Near-threshold $\xi(t_{\min}) \ge 0.45$ | **7** | **2.006** | **1.598** |
| **`Joint_NLO_ETMC_HShape`** | Near-threshold $\xi(t_{\min}) \ge 0.45$ | **7** | **1.234** | **1.403** |

*\*Note:* `Joint_hQCD_ETMC_HShape` achieves $\chi^2/28=1.092$ only by pulling $A_g(0)$ down to $0.273(41)$ ($-2.8\sigma$ below ETMC's $0.372(35)$ prior) and $D_g(0)$ up to $-0.83(28)$ ($+3.1\sigma$ above Hackett's $-2.15(32)$).

---

## 6. Systematic Sensitivity Scans & Four-Way Uncertainty Budget

### Table 7: Systematic Sensitivity Scans on `NLO_GPD_CT18_th30` (and `hQCD_cusp`)
| Variation | $N$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ |
|---|---|---|---|---|---|---|---|---|
| $\xi_{\min} = 0.40$ | 36 | 1.0069 | 1124 | $0.310(15)$ | $0.242(20)$ | $-3.94(3.69)$ | $-0.655(231)$ | $-0.283(111)$ |
| $\xi_{\min} = 0.45$ (indep. seed 42) | 25 | 1.0171 | 2182 | $0.331(12)$ | $0.271(16)$ | $-1.23(1.70)$ | $-0.622(302)$ | $-0.441(153)$ |
| $\xi_{\min} = 0.50$ | 17 | 1.0091 | 1196 | $0.331(16)$ | $0.272(21)$ | $-2.04(2.99)$ | $-0.775(444)$ | $-0.490(173)$ |
| $\xi_{\min} = 0.55$ | 12 | 1.0110 | 1386 | $0.310(35)$ | $0.244(43)$ | $-1.57(2.57)$ | $-0.720(480)$ | $-0.482(193)$ |
| $\mu_F = 1.06\text{ GeV}$ | 25 | 1.0066 | 869 | $0.334(14)$ | $0.276(19)$ | $-2.53(3.58)$ | $-0.402(331)$ | $-0.200(181)$ |
| $\mu_F = 1.27\text{ GeV}$ | 25 | 1.0123 | 960 | $0.330(14)$ | $0.269(19)$ | $-2.35(3.11)$ | $-0.639(352)$ | $-0.373(179)$ |
| $\mu_F = 2.00\text{ GeV}$ | 25 | 1.0215 | 1060 | $0.327(13)$ | $0.265(18)$ | $-2.09(2.78)$ | $-0.837(502)$ | $-0.528(213)$ |
| $\mu_F = 3.00\text{ GeV}$ | 25 | 1.0048 | 2079 | $0.330(12)$ | $0.270(15)$ | $-1.57(1.84)$ | $-0.836(476)$ | $-0.576(210)$ |
| $n_f = 4$ active flavors | 25 | 1.0223 | 1055 | $0.328(14)$ | $0.267(19)$ | $-1.96(2.64)$ | $-0.722(406)$ | $-0.453(186)$ |
| Open-charm cusp (`NLO`) | 25 | 1.0337 | 1037 | $0.329(14)$ | $0.268(18)$ | $-1.98(2.41)$ | $-0.778(479)$ | $-0.491(257)$ |
| Nonzero $B_g(0)=0.047(134)$ | 25 | 1.0094 | 849 | $0.310(19)$ | $0.241(24)$ | $-2.59(3.56)$ | $-0.705(633)$ | $-0.359(256)$ |
| Diagonal errors (no norm nuis.) | 25 | 1.0032 | 1146 | $0.330(13)$ | $0.269(17)$ | $-1.67(2.36)$ | $-0.685(388)$ | $-0.453(182)$ |
| Open-charm cusp (`hQCD`) | 48 | 1.0180 | 886 | $0.224(21)$ | $0.141(21)$ | $-2.80(1.92)$ | $-0.666(216)$ | $-0.287(109)$ |

### Table 8: Complete 4-Way Systematic Uncertainty Budget Over $0 \le -t \le 2.0\text{ GeV}^2$ ($\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
| GFF & $-t$ [GeV$^2$] | Exp (stat+syst+norm) | NLO Scale $\mu_F$ | $\xi_{\min}$ Cut | Open-Charm Cusp | $|{\rm LO}-{\rm NLO}|$ | $|{\rm NLO}-{\rm hQCD}|$ | Extrap (Mult vs $z$) | Lat. Cont. Shift / Dip-$z$ | Lat. Stat (Hackett) | Exp Anchor (H$\to$E) |
|---|---|---|---|---|---|---|---|---|---|---|
| **$A_g(0.00)$** | 0.008 | 0.000 | 0.001 | 0.000 | 0.001 | 0.000 | 0.000 | **0.156** | 0.031 | **0.133** |
| **$A_g(0.50)$** | 0.012 | 0.003 | 0.011 | 0.001 | 0.013 | **0.095** | 0.008 | **0.085** | 0.014 | **0.085** |
| **$A_g(1.00)$** | 0.016 | 0.005 | 0.015 | 0.001 | 0.018 | **0.117** | 0.008 | 0.056 | 0.014 | 0.056 |
| **$A_g(1.50)$** | 0.017 | 0.006 | 0.016 | 0.001 | 0.021 | **0.117** | 0.007 | 0.038 | 0.015 | 0.038 |
| **$A_g(2.00)$** | 0.017 | 0.006 | 0.016 | 0.002 | 0.021 | **0.109** | 0.004 | 0.026 | 0.015 | 0.026 |
| **$D_g(0.00)$** | **1.462** | 0.480 | **1.356** | 0.170 | **0.651** | 0.351 | 0.475 | 0.431 | 0.319 | 0.381 |
| **$D_g(0.50)$** | **0.496** | 0.217 | 0.076 | 0.052 | **0.257** | 0.047 | 0.022 | 0.015 | 0.029 | **0.396** |
| **$D_g(1.00)$** | **0.296** | 0.188 | 0.104 | 0.045 | **0.268** | 0.021 | 0.048 | 0.022 | 0.035 | **0.307** |
| **$D_g(1.50)$** | **0.198** | 0.150 | 0.095 | 0.031 | **0.226** | 0.057 | 0.045 | 0.001 | 0.036 | **0.228** |
| **$D_g(2.00)$** | 0.142 | 0.120 | 0.082 | 0.020 | **0.186** | 0.070 | 0.036 | 0.047 | 0.038 | **0.173** |

*Note on Table 8 `Extrap (Mult vs z)` column:* This column reports the central-value half-range across NLO GPD dipole–tripole, tripole–tripole, and $k_{\max}=4$ $z$-expansion fits (`0.004–0.008` for $A_g(t)$). As shown in Tables 3 and 5b, relaxing multipoles to a flexible $k_{\max}=4$ $z$-expansion simultaneously inflates the posterior standard deviation of $A_g(-0.5)$ from $0.014 \to 0.082$ in NLO GPD and from $0.025 \to 0.112$ in hQCD (with an hQCD central-value shift of $+0.170$), so flexible parametrization uncertainty is comparable to the multipole reaction-model spread.

---

## 7. Explicit Scope, Remaining Open Gaps, and Reproducibility

### Exact Scope & Limitations
1. **Lattice QCD at nonzero $t$:** No continuum-extrapolated physical-$m_\pi$ finite-$t$ lattice calculation of $A_g(t), D_g(t)$ exists publicly through December 2026 (`2607.20337` is $Q^2=0$ only).
2. **J/$\psi$-007 Raw Differential CSV:** Not hosted on HEPData; Nature ESM returned HTTP 503; zero raw points were fabricated.
3. **Reaction-Amplitude Extensions:** Leading-conformal-moment NLO GPD neglects higher-twist $\mathcal{O}(1/M_V^2)$ and higher-moment terms (tracked via `th00`/`th30`/`th60`), and hQCD covers spin-2 graviton amplitudes (`2204.08857`, `1910.04707`) without an independent dilaton/$\bar{C}_g(t)$ channel (`2605.04163`, `2609.33908`).

### Reproducibility
All analysis files reside in this directory: [data/experimental_jpsi.json](data/experimental_jpsi.json), [evolution.py](evolution.py), [models.py](models.py), [bayesian.py](bayesian.py), [run_analysis.py](run_analysis.py), and [results_summary.json](results_summary.json). Reproduce deterministically (~12.5 min, 2 CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_analysis.py
```

---

## 8. References (All Primary Sources Opened and Verified)

1. D. C. Hackett, D. A. Pefkou, and P. E. Shanahan, Phys. Rev. Lett. **132**, 251904 (2024) [`arXiv:2310.08484` + `supplementary.tex`].
2. Y. Guo, F. Yuan, and W. Zhao, Phys. Rev. Lett. **135**, 111902 (2025) [`arXiv:2501.10532`].
3. P. Chatagnon et al. (CLAS12 Collaboration), Phys. Rev. C **113**, 065203 (2026) [`arXiv:2602.22128`].
4. C. Alexandrou et al. (ETMC), *Nucleon unpolarized second Mellin moments using lattice QCD ensembles with physical quark masses and in the continuum limit* (2026) [`arXiv:2607.20337`].
5. K.-F. Liu, Phys. Rev. D **114**, 034042 (2026) [`arXiv:2605.04163`].
6. A. I. Syamtomov, *Gottfried–Jackson polarization filters for holographic dilaton and transverse-traceless gluon responses in near-threshold $J/\psi$ photoproduction* (2026) [`arXiv:2609.33908`].
7. S. Adhikari et al. (GlueX Collaboration), Phys. Rev. C **108**, 025201 (2023) [`arXiv:2304.03845`; HEPData `10.17182/hepdata.140802`].
8. B. Duran et al. ($J/\psi$-007 Collaboration), Nature **615**, 813 (2023) [`arXiv:2207.05212`].
9. S. Joosten et al. ($J/\psi$-007 Collaboration), *Near-Threshold $J/\psi \to \mu^+\mu^-$ Photoproduction and the Gluonic Gravitational Form Factors of the Proton* (2026) [`arXiv:2602.14416`].
10. Y. Guo, X. Ji, Y. Liu, and J. Yang, Phys. Rev. D **108**, 034003 (2023) [`arXiv:2305.06992`]; Y. Guo, X. Ji, and Y. Liu, Phys. Rev. D **103**, 096010 (2021) [`arXiv:2103.11506`].
11. K. A. Mamo and I. Zahed, Phys. Rev. D **106**, 086004 (2022) [`arXiv:2204.08857`]; Phys. Rev. D **101**, 086003 (2020) [`arXiv:1910.04707`]; Phys. Rev. D **103**, 094010 (2021) [`arXiv:2103.03186`].
12. T.-J. Hou et al. (CT18 Collaboration), Phys. Rev. D **103**, 014013 (2021) [`arXiv:1912.10053`].
13. C. Tan and Z. Lu (2026) [`arXiv:2610.38505`].
14. S. Moch, J. A. M. Vermaseren, and A. Vogt, Nucl. Phys. B **691**, 129 (2004) [`hep-ph/0404111`]; R. J. Hill and G. Paz, Phys. Rev. D **82**, 113005 (2010) [`arXiv:1008.4619`].
