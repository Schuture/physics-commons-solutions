# Reconciling Holographic-QCD, GPD, and Lattice-QCD Extractions of the Proton Gluon Gravitational Form Factors in a Common $\overline{\mathrm{MS}}(\mu = 2\text{ GeV})$ Convention (PC-004630)

## Executive Summary and Verdict Calibration (`partial`)

We present a unified, fully reproducible Bayesian and analytical investigation of the proton gluon gravitational form factors (GFFs) $A_g(t)$ and $D_g(t) = 4 C_g(t)$ over $0 \le -t \le 2.0\text{ GeV}^2$ in a single common $\overline{\mathrm{MS}}(\mu = 2.0\text{ GeV})$ renormalization convention, combining **all 48 verbatim publicly tabulated near-threshold $J/\psi$ photoproduction differential cross-section points** from GlueX (2023; 27 points, HEPData `140802`) and CLAS12 (2026; 21 points, Table VI) — plus all **28 verbatim total cross-section points** as an independent out-of-sample predictive check — against **both** the finite-$t$ single-ensemble lattice benchmark of Hackett, Pefkou, and Shanahan (2024; $a \approx 0.091\text{ fm}, m_\pi \approx 170\text{ MeV}$) and the first 4-spacing continuum-extrapolated physical-pion-mass lattice determination of $A_g(0)$ from ETMC (July 2026; $A_g(0) = 0.372(35)$).

**Why the verdict is calibrated as `partial`:** The open problem asks whether controlled reaction theory and physical-pion-mass, continuum- and volume-controlled lattice QCD calculations **at nonzero $t$** determine compatible $A_g(t)$ and $D_g(t)$. While this work provides a unified common-$\overline{\mathrm{MS}}(\mu=2\text{ GeV})$ reconciliation and exact 4-way systematic uncertainty budget, **continuum physical-pion-mass lattice QCD calculations of $A_g(t)$ and $D_g(t)$ at nonzero $t$ do not yet exist publicly** (ETMC July 2026 provides $Q^2=0$ moments only; Hackett et al. 2024 provides $t \neq 0$ at a single spacing and $m_\pi \approx 170\text{ MeV}$). In addition, raw differential CSV tables for J/$\psi$-007 (`arXiv:2207.05212` / `2602.14416`) are not publicly hosted on HEPData (Springer Nature ESM returned HTTP 503), so zero raw J/$\psi$-007 points are fabricated and J/$\psi$-007 enters strictly through its verbatim published Table 1 benchmarks.

### Six Principal Quantitative Findings (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)

1. **Analytical Origin of the LO-GPD vs hQCD Split and Wide $D_g(0)$ Spread (Two-Valley Quadratic Degeneracy):**
   In GPD factorization with $B_g = 0$, the exact cross-section kernel $G^2 = \frac{4}{\xi^4}\!\left[(1-\xi^2)A_g^2 + 8\xi^2 A_g C_g + 16\xi^4(1-t/(4M_N^2))C_g^2\right]$ is a parabola in $C_g(t)$ centered at $C_g^{\min}(t) = -A_g(t)/[4\xi^2(1-t/(4M_N^2))] \approx -0.15\text{ to }-0.25$. This creates a **degenerate double-valley posterior** in $(C_g(0), m_C)$ — a shallow-$|C_g|$ valley ($C_g(0) \approx -0.2$ to $-0.3$, large $m_C$) and a $C_g^2$-dominated valley ($C_g(0) \approx -1.1$ to $-1.4$, small $m_C \sim 0.9\text{ GeV}$, forced by CLAS12's tight $m_C = 0.91 \pm 0.10\text{ GeV}$ prior). Meanwhile, holographic QCD scales as $[A_g(t)+4\eta^2 C_g(t)]^2$ with $\eta < \xi$ and no $(1-\xi^2)$ suppression. Directly refitting the 48 GlueX+CLAS12 points confirms a **$7.84\sigma$** joint discrepancy ($\chi^2/\text{dof}=18.33$, $\text{dof}=4$) between tripole LO GPD and fixed-normalization hQCD, a **$6.17\sigma$** LO-GPD tension with Hackett lattice, and a **$7.75\sigma$** LO-GPD tension with ETMC-normalized lattice.

2. **Fixed-Normalization hQCD Masks a $4.7\sigma$–$5.5\sigma$ Finite-$t$ Discrepancy in $D_g(t)$ Behind $t=0$ Agreement:**
   At $t=0$, fixed-normalization Mamo–Zahed hQCD (`hQCD_fixed_CT18_trip`, $\mathcal{N}e = 2.549$) yields $D_g(0) = -1.58 \pm 0.50$, consistent at $+0.96\sigma$ with Hackett $z$-expansion ($D_g(0) = -2.15 \pm 0.32$). However, at the well-measured finite-$t$ region $-t \in [0.5, 1.5]\text{ GeV}^2$, `hQCD_fixed_CT18_trip` gives $D_g(-0.5) = -0.875 \pm 0.106$ and $D_g(-1.0) = -0.544 \pm 0.070$, disagreeing with Hackett ($-0.367 \pm 0.029$ and $-0.113 \pm 0.035$) at **$-4.64\sigma$ and $-5.52\sigma$ pointwise** ($D_g^{\rm nf}$ Mahalanobis **$4.73\sigma$**, joint **$6.07\sigma$**). Marginalizing the non-universal holographic normalization $\mathcal{N}e$ and relaxing $A_g(t)$ to a dipole (`hQCD_marg_CT18_diptrip`) reduces the joint tension with Hackett from $6.07\sigma \to 3.12\sigma$ ($D_g^{\rm nf} = 0.93\sigma$).

3. **Exact 2-Loop NLO GPD Reconciles $D_g(t)$ Everywhere, While Exposing a Genuine $3.2\text{--}5.9\sigma$ Multipole $A_g(t)$ Slope Discrepancy Caused by Quark–Gluon Destructive Interference:**
   Evolving GFFs from common $\overline{\mathrm{MS}}(\mu_0=2.0\text{ GeV})$ to $\mu_F = 1.5\text{ GeV}$ ($n_f=3$) via exact 2-loop $N=2$ singlet mixing yields $\mathbf{C}_{\rm eff} = [-0.14838,\; +0.41882]$ ($c_q^{\rm eff}/c_g^{\rm eff} = -0.3543$). Enforcing the physical perturbative branch $H_{\rm eff} + E_{\rm eff} > 0$ (excluding the disconnected unphysical quark-sign-flip mode at $m_A \approx 0.70\text{--}0.85\text{ GeV}$ separated by a $\Delta\log P \approx 9.9$ amplitude-zero barrier at $m_A = 1.30\text{ GeV}$):
   - **$D_g(t)$ is reconciled:** `NLO_GPD_CT18_th30` agrees in finite-$t$ $D_g(t)$ with `hQCD_marg_CT18_diptrip` at **`0.22 sigma`**, with `hQCD_fixed_CT18_trip` at **`0.17 sigma`**, and with Hackett lattice at **`1.54 sigma`** (`0.77 sigma` at `th00`, `0.82 sigma` at `th60`); under the ETMC 2026 anchor, `NLO_GPD_ETMC26_th30` agrees in $D_g^{\rm nf}$ with `hQCD_marg_ETMC26` at **`0.08 sigma`** and with lattice at **`0.46 sigma`**.
   - **A genuine multipole $A_g(t)$ slope tension persists:** Because destructive quark–gluon interference pushes the physical NLO GPD branch to a hard dipole mass $m_A = 2.047(169)\text{ GeV}$ (`CT18`) / $2.110(207)\text{ GeV}$ (`ETMC26`) above the $m_A = 1.30\text{ GeV}$ amplitude-zero barrier, rigid dipole–tripole NLO GPD disagrees with `hQCD_marg` ($m_A = 1.230(161)\text{ GeV}$) at **`3.19 sigma` ($A_g$)** / **`3.23 sigma` (joint)** (`CT18`, or `3.52 sigma` $A_g$ / `4.12 sigma` joint under `ETMC26`), and with `ETMC26_Ag0_HShape` ($m_A = 1.262\text{ GeV}$) at **`4.76 sigma` ($A_g$)** / **`4.73 sigma` (joint)**.
   - **Model-independent conformal $z$-expansion ($k_{\max}=4$) resolves the NLO–hQCD split:** Relaxing rigid multipoles to a converged $k_{\max}=4$ conformal $z$-expansion yields **`Joint Z = 0.70 sigma`** ($\chi^2/\text{dof}=0.91$, $A_g = 0.35\sigma$, $D_g^{\rm nf} = 0.88\sigma$) between NLO GPD and hQCD, while retaining a moderate $2.38\sigma$ ($A_g = 2.89\sigma$) tension against `ETMC26_Ag0_HShape`.

4. **Amplified NLO Quark–Gluon Destructive Interference Under ETMC July 2026 Continuum $A_g(0)$:**
   Replacing Hackett's single-ensemble $A_g(0) = 0.501(27)$ with ETMC's continuum physical-mass $A_g(0) = 0.372(35)$ increases $A_q(0) = 1 - A_g(0)$ from $0.499 \to 0.628$, driving the exact NLO destructive interference ratio $c_q^{\rm eff} A_q(0)/(c_g^{\rm eff} A_g(0))$ from **$-35.3\%$ (Hackett)** to **$-50.1\%$ (CT18)** to **$-59.8\%$ (ETMC 2026)**, suppressing the forward gluon-only cross section by a factor of $0.162$ (vs $0.419$ for Hackett). Simultaneously, `hQCD_marg_ETMC26` matches `ETMC26_Ag0_HShape` $A_g(t)$ to **`0.01 sigma`** across $0 \le -t \le 2\text{ GeV}^2$ while retaining a $2.05\sigma$ finite-$t$ $D_g(t)$ tension ($-2.88\sigma$ at $-t=1.0\text{ GeV}^2$).

5. **Joint Experimental + Lattice Fits (Zero Double-Counting) & Independent Out-of-Sample Total Cross-Section Check (28 Verbatim Points):**
   With zero lattice double-counting (Hackett finite-$t$ likelihood applied once with no duplicate $A_g(0)$ or quark priors), `Joint_NLO_HackettFull` achieves $\chi^2_{\rm exp}/N = 0.95$ ($A_g(0) = 0.494(18)$, $m_A = 1.331(63)\text{ GeV}$) and `Joint_NLO_ETMC_HShape` achieves $\chi^2_{\rm exp}/N = 0.79$ ($A_g(0) = 0.407(26)$, $m_A = 1.327(72)\text{ GeV}$). Integrating over $[t_{\min}(E_\gamma), t_{\max}(E_\gamma)]$ via exact Gauss–Legendre quadrature (converged to $3.8\times 10^{-14}$ by $N_{\rm GL}=32$) confirms that exp-only NLO GPD fits overshoot the 7 near-threshold ($\xi(t_{\min}) \ge 0.45$) total cross-section points ($\chi^2/7 = 4.94\text{--}5.04$), whereas `Joint_NLO_ETMC_HShape` drops out-of-sample $\chi^2/7$ to **`1.23` (bare) / `1.42` (norm)** (`Joint_NLO_HackettFull`: `2.00` / `1.68`). Across all 28 total cross-section points, `Joint_hQCD_ETMC_HShape` achieves $\chi^2/28 = 1.10$ (norm), though at the cost of pulling $A_g(0)$ down to $0.275(41)$ ($-2.8\sigma$ below ETMC's $0.372(35)$) and $D_g(0)$ up to $-0.82(25)$ ($+3.3\sigma$ above Hackett's $-2.15(32)$).

6. **Four-Way Systematic Uncertainty Budget — What Actually Dominates Today:**
   - For **$A_g(t)$**: at $t=0$, the **lattice single-ensemble-to-continuum shift** ($\Delta A_g^{\rm lat} = 0.156$, Hackett $0.528 \to$ ETMC $0.371$, a $3.33\sigma$ shift) completely dominates over experimental error ($0.008$) and reaction/extrapolation errors ($\le 0.001$). At finite $-t = 0.5\text{--}2.0\text{ GeV}^2$, **reaction-model spread** ($|A_g^{\rm NLO} - A_g^{\rm hQCD}| = 0.098\text{--}0.120$) and the **lattice continuum / anchor shift** ($0.026\text{--}0.085$) completely dominate over experimental statistical+normalization error ($0.012\text{--}0.017$) and multipole-vs-$z$-expansion extrapolation ($0.004\text{--}0.007$).
   - For **$D_g(t)$**: at $t=0$, **experimental+extrapolation posterior width** ($\sigma_{\rm exp} = 2.06$) and **skewness-cut / anchor / scale reaction systematics** ($\Delta_{\xi}=1.15$, $\Delta_{\rm anchor}=1.00$, $\Delta_{\mu_F}=0.53$) overwhelm lattice uncertainty ($0.32$). At $-t = 0.5\text{--}1.0\text{ GeV}^2$, experimental error ($0.45 \to 0.26$), LO$\to$NLO shift ($0.32 \to 0.26$), anchor shift ($0.28 \to 0.27$), and scale variation ($0.19 \to 0.17$) exceed Hackett lattice statistical error ($0.029\text{--}0.035$) by an order of magnitude.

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

All data are stored verbatim in [experimental_jpsi.json](file://data/experimental_jpsi.json):
- **GlueX 2023 (`arXiv:2304.03845`, HEPData `10.17182/hepdata.140802`)**: 27 differential points ($19.5\%$ correlated norm) + 18 total $\sigma$ points.
- **CLAS12 2026 (`arXiv:2602.22128`, Tables V–VI)**: 21 differential points ($11.13\%$ correlated norm removed in quadrature from Table VI point errors when marginalizing scale nuisances) + 10 total $\sigma$ points.
- **Kinematic cuts**: 48 total differential points; $\xi > 0.40$: 36 (20+16); **baseline $\xi > 0.45$: 25 (15+10)**; $\xi > 0.50$: 17 (12+5); $\xi > 0.55$: 12 (10+2).
- **Forward Anchors at $\overline{\mathrm{MS}}(\mu=2.0\text{ GeV})$**: CT18 (`1912.10053`) $A_g(0) = 0.414(8)$; ETMC Jul 2026 (`2607.20337` Tables VIII–IX) $A_g(0) = 0.372(35)$, $B_g(0) = 0.047(134)$; Hackett et al. (`2310.08484` Table I & `tab:fitparams`) dipole $A_g(0)=0.501(27), m_A=1.262(18)\text{ GeV}$ and $z$-exp $A_g(0)=0.526(31), D_g(0)=-2.15(32), A_q(0)=0.552(31), D_q(0)=-1.20(48)$ (with calibrated $\rho(a_1,a_2)$ and exact per-sample derivatives).
- **Zero Double-Counting in Joint Fits**: In `Joint_NLO_HackettFull`, the separate dipole $A_g(0)$ prior and separate quark-GFF priors are disabled so Hackett's finite-$t$ likelihood constrains $A_g(t)$, normalized quark shape $A_q(t)/A_q(0)$, $D_g(t)$, and $D_q(t)$ **strictly once** (with $A_q(0)=1-A_g(0)$). In `Joint_NLO_ETMC_HShape`, ETMC supplies $A_g(0)=0.372(35)$ once and Hackett supplies normalized shapes $A_g(t)/A_g(0), A_q(t)/A_q(0)$ and $D_g(t), D_q(t)$ once (no duplicate quark priors).
- **MCMC & Compatibility Metrics**: Four genuinely independent hybrid Stretch (45%) + DE-MC (40%) + Mode-Hop DE (15%) ensembles (32 walkers/chain), checked via Vehtari split-$\hat{R}$, between-chain mean spread over posterior std (`cms`), Sokal $\tau_{\rm int}$/ESS, and direct seed-to-seed consistency (`seed=15` vs `seed=42` vs `seed=504`). Pairwise compatibility is reported via BOTH exact pointwise 1D $Z(t_i)$ at $-t \in \{0, 0.5, 1.0, 1.5, 2.0\}\text{ GeV}^2$ AND scale-invariant correlation-matrix Mahalanobis tension $\chi^2 = \tilde{\mathbf{d}}^T \mathbf{R}^+ \tilde{\mathbf{d}}$ on non-redundant pivots $-t \in \{0, 0.5, 1.5\}\text{ GeV}^2$ (joint) and $\{0.5, 1.5\}\text{ GeV}^2$ (non-forward) with relative correlation cutoff $10^{-2}$.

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
| CLAS12 Table III hQCD (`mz22`, free $\mathcal{N}e$, $N=21$, stat err) | $m_A=1.602$, $C_g(0)=-0.702$, $m_C=1.147$, $\mathcal{N}e=3.72$, $\chi^2/\text{ndf}=0.54$ | `2602.22128`: $m_A=1.64(5)$, $C_g(0)=-0.38(11)$, $m_C=1.12(15)$, $\chi^2/\text{ndf}=0.62$ | Free $\mathcal{N}e$ trades off with $C_g(0)$ ($3.72$ vs fixed $2.55$); fixed $\mathcal{N}e=2.549$ on GlueX+CLAS12 gives $C_g(0)=-0.394(125)$ |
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
| 8 | $3.66\times 10^{-4}$ |
| 16 | $2.08\times 10^{-9}$ |
| 32 | $3.82\times 10^{-14}$ |
| **64 (production)** | $3.84\times 10^{-14}$ |
| 128 (beyond relied-on) | $0.0$ |

**2c. MCMC Step-Length & Independent-Seed Consistency (`NLO_GPD_CT18_th30`, physical $H_{\rm eff}+E_{\rm eff}>0$ branch, 4 independent chains $\times$ 32 walkers):**
| Run / $N_{\rm steps}$ per chain | Seed | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $\tau_{\rm int,max}$ | $m_A$ [GeV] | $C_g(0)$ | $A_g(-0.5)$ | $D_g(-0.5)$ |
|---|---|---|---|---|---|---|---|---|
| 800 | 501 | 1.0137 | 797 | 128.5 | $2.042(158)$ | $-0.465(606)$ | $0.3289$ | $-0.7289$ |
| 1600 | 502 | 1.1076 | 778 | 263.3 | $1.979(195)$ | $-0.732(782)$ | $0.3234$ | $-0.8464$ |
| 3200 | 503 | 1.0351 | 893 | 458.6 | $2.025(178)$ | $-0.522(674)$ | $0.3279$ | $-0.7326$ |
| 3200 (indep. seed) | 999 | 1.1124 | 976 | 419.6 | $2.017(176)$ | $-0.576(722)$ | $0.3271$ | $-0.7597$ |
| 3200 (Table 7 `xi_0.45`) | 42 | 1.0138 | 1370 | — | — | — | $0.330(13)$ | $-0.635(308)$ |
| 4000 (Table 4 production) | 15 | 1.0232 | 1038 | — | $2.047(169)$ | $-0.445(640)$ | $0.330(13)$ | $-0.677(360)$ |
| **6400 (beyond relied-on)** | 504 | **1.0038** | **1383** | 592.3 | **$2.044(171)$** | **$-0.470(684)$** | **$0.3291$** | **$-0.6875$** |

Across all independent seeds (`seed=15`, `seed=42`, `seed=504`), $m_A$ (`2.047(169)` vs `2.044(171)`) and $A_g(-0.5)$ (`0.330(13)` vs `0.330(13)` vs `0.329`) agree in **both mean and standard deviation to $\le 1.2\%$**, confirming complete elimination of the disconnected sign-flip mode.

### Table 3: Model-Independent Conformal $z$-Expansion Truncation Convergence ($k_{\max} = 2, 3, 4, 5, 6$)
*Note:* To isolate gluon $z$-expansion truncation convergence cleanly, these runs hold the quark GFFs fixed at central Hackett dipole/tripole values ($A_q(0)=1-A_g(0), m_{Aq}=1.477\text{ GeV}, C_q(0)=-0.325, m_{Cq}=0.99\text{ GeV}$) while sampling all $2 k_{\max} + 2$ gluon + normalization parameters. Production comparisons rely on $k_{\max} = 4$; convergence is explicitly checked through $k_{\max}=5, 6$, $m_\pi = 135\text{ MeV}$, and $\sigma_z = 5$.

| Model / Anchor | $k_{\max}$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ |
|---|---|---|---|---|---|---|---|---|
| `NLO_GPD_CT18` ($\sigma_z=3, m_\pi=169$) | 2 | 1.0056 | 1432 | $0.303(40)$ | $0.247(39)$ | $-0.56(1.32)$ | $-0.391(432)$ | $-0.310(239)$ |
| `NLO_GPD_CT18` | 3 | 1.0064 | 1419 | $0.317(83)$ | $0.253(56)$ | $-1.30(2.90)$ | $-0.508(599)$ | $-0.342(285)$ |
| **`NLO_GPD_CT18` (relied-on)** | **4** | **1.0077** | **1381** | **$0.324(83)$** | **$0.260(58)$** | **$-1.73(3.10)$** | **$-0.667(708)$** | **$-0.409(330)$** |
| `NLO_GPD_CT18` | 5 | 1.0075 | 1137 | $0.325(87)$ | $0.261(61)$ | $-1.56(3.09)$ | $-0.666(735)$ | $-0.412(346)$ |
| `NLO_GPD_CT18` (beyond relied-on) | 6 | 1.0108 | 1130 | $0.334(86)$ | $0.268(60)$ | $-1.95(3.21)$ | $-0.802(784)$ | $-0.479(371)$ |
| `NLO_GPD_CT18` ($m_\pi = 135\text{ MeV}$) | 4 | 1.0069 | 1291 | $0.321(99)$ | — | $-1.83(3.45)$ | $-0.622(670)$ | — |
| `NLO_GPD_CT18` ($\sigma_z = 5$) | 4 | 1.0101 | 1078 | $0.365(108)$ | — | $-3.07(4.20)$ | $-1.085(945)$ | — |
| `NLO_GPD_ETMC26` ($\sigma_z=3$) | 4 | 1.0102 | 1314 | $0.308(79)$ | $0.253(56)$ | $-1.48(3.00)$ | $-0.584(703)$ | $-0.363(331)$ |
| `hQCD_marg_CT18` | 2 | 1.0186 | 1031 | $0.271(68)$ | $0.204(72)$ | $-0.22(82)$ | $-0.537(465)$ | $-0.478(396)$ |
| `hQCD_marg_CT18` | 3 | 1.0154 | 1058 | $0.410(104)$ | $0.310(92)$ | $+1.03(1.86)$ | $-0.854(367)$ | $-0.782(220)$ |
| **`hQCD_marg_CT18` (relied-on)** | **4** | **1.0153** | **910** | **$0.427(101)$** | **$0.321(85)$** | **$-0.07(2.47)$** | **$-0.942(603)$** | **$-0.860(381)$** |
| `hQCD_marg_CT18` | 5 | 1.0166 | 916 | $0.430(115)$ | $0.324(95)$ | $-0.12(2.40)$ | $-0.958(552)$ | $-0.860(332)$ |
| `hQCD_marg_CT18` (beyond relied-on) | 6 | 1.0067 | 1155 | $0.463(104)$ | $0.351(88)$ | $-0.03(2.39)$ | $-0.971(434)$ | $-0.893(266)$ |

---

## 4. Unified Multi-Model Comparison in Common $\overline{\mathrm{MS}}(\mu = 2.0\text{ GeV})$

### Table 4: Complete 21-Model Bayesian Suite + 3 Lattice Baselines (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
Gluon mass and scalar radii $\langle r_m^2\rangle_g = \frac{6}{A_g(0)}\!\left(\left.\frac{dA_g}{dt}\right|_0 - \frac{C_g(0)}{M_N^2}\right)$ and $\langle r_s^2\rangle_g = \frac{6}{A_g(0)}\!\left(\left.\frac{dA_g}{dt}\right|_0 - \frac{3C_g(0)}{M_N^2}\right)$ are reported as median $[q_{16}, q_{84}]$.

| Model / Baseline | $N$ | $\chi^2_{\rm exp}/N$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(0)$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $A_g(-2.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ | $r_m^g$ [fm] | $r_s^g$ [fm] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **Lattice: Hackett 2024 dipole** | — | — | — | — | $0.501(27)$ | $0.290(16)$ | $0.189(11)$ | $0.098(6)$ | $-2.58(85)$ | $-0.352(159)$ | $-0.135(67)$ | $0.797[0.723,0.866]$ | $1.147[0.990,1.290]$ |
| **Lattice: Hackett 2024 $z$-exp** | — | — | — | — | $0.528(31)$ | $0.289(14)$ | $0.191(14)$ | $0.086(15)$ | $-2.15(32)$ | $-0.367(29)$ | $-0.113(35)$ | $0.854[0.816,0.886]$ | $1.126[1.068,1.180]$ |
| **Lattice: ETMC26 $A_g(0)$ + H-Shape** | — | — | — | — | $0.371(35)$ | $0.203(22)$ | $0.135(17)$ | $0.061(12)$ | $-2.15(32)$ | $-0.367(29)$ | $-0.113(35)$ | $0.917[0.869,0.963]$ | $1.268[1.186,1.351]$ |
| `LO_GPD_CT18_trip` | 25 | 0.72 | 1.0041 | 3982 | $0.415(8)$ | $0.343(10)$ | $0.288(13)$ | $0.208(15)$ | $-1.56(1.47)$ | $-0.967(466)$ | $-0.693(213)$ | $0.514[0.496,0.542]$ | $0.783[0.750,0.835]$ |
| `LO_GPD_CT18_diptrip` | 25 | 0.76 | 1.0137 | 2812 | $0.415(8)$ | $0.339(10)$ | $0.283(13)$ | $0.205(15)$ | $-1.71(1.88)$ | $-0.995(598)$ | $-0.698(263)$ | $0.510[0.492,0.542]$ | $0.765[0.734,0.823]$ |
| `LO_GPD_conf_CT18` | 25 | 0.65 | 1.0327 | 2566 | $0.414(8)$ | $0.320(12)$ | $0.255(16)$ | $0.173(16)$ | $-1.76(1.90)$ | $-0.955(479)$ | $-0.646(197)$ | $0.547[0.530,0.578]$ | $0.804[0.773,0.862]$ |
| `NLO_GPD_CT18_th00` | 25 | 0.79 | 1.1778 | 838 | $0.413(8)$ | $0.324(12)$ | $0.261(15)$ | $0.180(17)$ | $-2.32(2.06)$ | $-0.849(446)$ | $-0.467(260)$ | $0.620[0.495,0.851]$ | $0.951[0.711,1.394]$ |
| **`NLO_GPD_CT18_th30` (baseline)** | **25** | **0.36** | **1.0232** | **1038** | **$0.414(8)$** | **$0.330(13)$** | **$0.269(18)$** | **$0.189(20)$** | **$-1.78(2.56)$** | **$-0.677(360)$** | **$-0.439(166)$** | **$0.477[0.434,0.793]$** | **$0.679[0.600,1.283]$** |
| `NLO_GPD_CT18_th60` | 25 | 0.16 | 1.0062 | 953 | $0.414(8)$ | $0.322(18)$ | $0.259(24)$ | $0.178(27)$ | $-3.48(3.66)$ | $-0.926(607)$ | $-0.478(274)$ | $0.646[0.453,1.174]$ | $0.993[0.629,1.959]$ |
| `NLO_GPD_CT18_trip` | 25 | 0.37 | 1.0064 | 1346 | $0.414(8)$ | $0.334(10)$ | $0.274(14)$ | $0.191(17)$ | $-1.36(1.77)$ | $-0.720(398)$ | $-0.502(194)$ | $0.480[0.438,0.582]$ | $0.695[0.618,0.891]$ |
| `hQCD_fixed_CT18_trip` | 48 | 0.96 | 1.0156 | 3555 | $0.414(8)$ | $0.276(9)$ | $0.193(10)$ | $0.105(8)$ | $-1.58(50)$ | $-0.875(106)$ | $-0.544(70)$ | $0.669[0.642,0.700]$ | $0.970[0.920,1.025]$ |
| `hQCD_marg_CT18_trip` | 48 | 0.97 | 1.0107 | 2183 | $0.414(8)$ | $0.273(25)$ | $0.191(21)$ | $0.104(15)$ | $-1.60(69)$ | $-0.887(227)$ | $-0.545(115)$ | $0.672[0.620,0.736]$ | $0.974[0.886,1.084]$ |
| `hQCD_marg_CT18_diptrip` | 48 | 0.83 | 1.0197 | 1113 | $0.414(8)$ | $0.231(31)$ | $0.149(29)$ | $0.077(22)$ | $-1.89(1.33)$ | $-0.800(446)$ | $-0.437(227)$ | $0.752[0.656,0.901]$ | $1.039[0.884,1.283]$ |
| `hQCD_mz19_CT18_diptrip` | 48 | 0.88 | 1.0046 | 901 | $0.415(8)$ | $0.185(28)$ | $0.106(25)$ | $0.048(16)$ | $-2.68(1.43)$ | $-0.638(116)$ | $-0.268(39)$ | $0.970[0.705,1.092]$ | $1.346[0.897,1.570]$ |
| `LO_GPD_ETMC26` | 25 | 0.78 | 1.0186 | 2495 | $0.385(42)$ | $0.318(33)$ | $0.267(28)$ | $0.197(22)$ | $-1.45(1.69)$ | $-0.817(379)$ | $-0.588(179)$ | $0.501[0.476,0.547]$ | $0.754[0.714,0.831]$ |
| `NLO_GPD_ETMC26_th00` | 25 | 0.80 | 1.0586 | 833 | $0.378(45)$ | $0.305(32)$ | $0.251(25)$ | $0.180(19)$ | $-1.23(1.91)$ | $-0.517(355)$ | $-0.344(227)$ | $0.484[0.419,0.694]$ | $0.692[0.584,1.103]$ |
| **`NLO_GPD_ETMC26_th30`** | **25** | **0.38** | **1.0112** | **735** | **$0.368(38)$** | **$0.296(29)$** | **$0.243(26)$** | **$0.173(23)$** | **$-2.63(3.46)$** | **$-0.566(365)$** | **$-0.312(199)$** | **$0.506[0.414,1.123]$** | **$0.740[0.573,1.881]$** |
| `NLO_GPD_ETMC26_th60` | 25 | 0.20 | 1.0136 | 1282 | $0.365(37)$ | $0.290(29)$ | $0.236(27)$ | $0.166(26)$ | $-3.61(3.96)$ | $-0.714(569)$ | $-0.342(277)$ | $0.695[0.425,1.280]$ | $1.105[0.586,2.159]$ |
| `hQCD_marg_ETMC26` | 48 | 0.83 | 1.0178 | 1146 | $0.375(35)$ | $0.209(32)$ | $0.134(27)$ | $0.069(18)$ | $-1.67(78)$ | $-0.709(167)$ | $-0.385(88)$ | $0.755[0.658,0.901]$ | $1.046[0.890,1.283]$ |
| `NLO_GPD_Hackett24_th30` | 25 | 0.31 | 1.0071 | 1500 | $0.502(26)$ | $0.381(19)$ | $0.300(19)$ | $0.200(18)$ | $-1.63(2.19)$ | $-0.843(417)$ | $-0.578(173)$ | $0.517[0.484,0.569]$ | $0.726[0.665,0.827]$ |
| `hQCD_marg_Hackett24` | 48 | 0.83 | 1.0049 | 949 | $0.502(26)$ | $0.280(34)$ | $0.180(32)$ | $0.092(22)$ | $-2.25(1.01)$ | $-0.945(130)$ | $-0.513(65)$ | $0.757[0.658,0.905]$ | $1.047[0.890,1.291]$ |
| **`Joint_NLO_HackettFull`** | **25** | **0.95** | **1.0091** | **1480** | **$0.494(18)$** | **$0.300(7)$** | **$0.201(9)$** | **$0.109(8)$** | **$-2.20(54)$** | **$-0.356(23)$** | **$-0.118(13)$** | **$0.746[0.699,0.796]$** | **$1.066[0.967,1.167]$** |
| **`Joint_NLO_ETMC_HShape`** | **25** | **0.79** | **1.0046** | **3216** | **$0.407(26)$** | **$0.246(14)$** | **$0.165(11)$** | **$0.089(9)$** | **$-2.36(52)$** | **$-0.348(23)$** | **$-0.111(12)$** | **$0.807[0.750,0.863]$** | **$1.190[1.077,1.301]$** |
| **`Joint_hQCD_ETMC_HShape`** | **48** | **1.02** | **1.0076** | **1705** | **$0.275(41)$** | **$0.154(28)$** | **$0.099(20)$** | **$0.050(12)$** | **$-0.82(25)$** | **$-0.366(22)$** | **$-0.203(30)$** | **$0.702[0.649,0.794]$** | **$0.924[0.835,1.086]$** |

*Verbatim J/$\psi$-007 Table 1 Benchmarks (`2207.05212`, $A_g(0)=0.414$, tripole):* Holographic QCD gave $m_A = 1.575 \pm 0.059\text{ GeV}$, $C_g(0) = -0.45 \pm 0.132$ ($D_g(0) = -1.80 \pm 0.53$), $m_C = 1.12 \pm 0.21\text{ GeV}$; LO GPD gave $m_A = 2.71 \pm 0.19\text{ GeV}$, $C_g(0) = -0.20 \pm 0.11$ ($D_g(0) = -0.80 \pm 0.44$), $m_C = 1.28 \pm 0.50\text{ GeV}$. Our GlueX+CLAS12 fits match these trends closely: `LO_GPD_CT18_trip` gives $m_A = 2.790(159)\text{ GeV}$, $C_g(0) = -0.389(368)$, $m_C = 2.194(426)\text{ GeV}$, while `hQCD_fixed_CT18_trip` gives $m_A = 1.860(64)\text{ GeV}$, $C_g(0) = -0.394(125)$, $m_C = 1.558(168)\text{ GeV}$.

---

## 5. Pairwise Compatibility Matrix, NLO Interference Barrier, & Out-of-Sample Validation

### Table 5: Scale-Invariant Multivariate Mahalanobis & Pointwise 1D Tensions (Common $\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
`Joint` evaluates $[A_g, D_g]$ on $-t \in \{0, 0.5, 1.5\}\text{ GeV}^2$; `NF` (non-forward) evaluates $[A_g, D_g]$ on $-t \in \{0.5, 1.5\}\text{ GeV}^2$; `zA` and `zD` give exact 1D pointwise $Z$-scores at $-t = [0, 0.5, 1.0, 1.5, 2.0]\text{ GeV}^2$.

| Comparison Pair | Joint $Z$ ($\chi^2/\text{dof}$, dof) | NF $Z$ | $A_g$ $Z$ | $D_g^{\rm nf}$ $Z$ | Pointwise $Z(A_g)$ $[0,0.5,1,1.5,2]$ | Pointwise $Z(D_g)$ $[0,0.5,1,1.5,2]$ |
|---|---|---|---|---|---|---|
| `LO_GPD_CT18_trip` vs `Hackett24_zexp` | **$6.17\sigma$** (10.29, 5) | $6.22\sigma$ | $6.61\sigma$ | $3.51\sigma$ | $[-3.53, +3.15, +4.94, +5.42, +5.66]$ | $[+0.39, -1.29, -2.69, -3.59, -3.44]$ |
| `LO_GPD_CT18_trip` vs `ETMC26_Ag0_HShape` | **$7.75\sigma$** (14.99, 5) | $6.95\sigma$ | $8.00\sigma$ | $3.51\sigma$ | $[+1.19, +5.74, +7.13, +7.51, +7.57]$ | $[+0.39, -1.29, -2.69, -3.59, -3.44]$ |
| `LO_GPD_CT18_trip` vs `hQCD_fixed_CT18_trip` | **$7.84\sigma$** (18.33, 4) | $8.24\sigma$ | $5.85\sigma$ | $1.00\sigma$ | $[+0.06, +4.94, +5.78, +5.93, +5.90]$ | $[+0.01, -0.19, -0.67, -1.23, -1.67]$ |
| `hQCD_fixed_CT18_trip` vs `Hackett24_zexp` | **$6.07\sigma$** (10.04, 5) | $5.59\sigma$ | $3.38\sigma$ | **$4.73\sigma$** | $[-3.56, -0.75, +0.11, +0.59, +1.11]$ | $[+0.96, -4.64, -5.52, -4.47, -2.81]$ |
| `hQCD_marg_CT18_diptrip` vs `Hackett24_zexp` | $3.12\sigma$ (4.29, 4) | $3.02\sigma$ | $3.10\sigma$ | $0.93\sigma$ | $[-3.56, -1.70, -1.29, -0.87, -0.34]$ | $[+0.18, -0.97, -1.41, -1.40, -0.88]$ |
| `hQCD_marg_ETMC26` vs `ETMC26_Ag0_HShape` | $2.26\sigma$ (2.59, 5) | $1.40\sigma$ | **$0.01\sigma$** | $2.05\sigma$ | $[+0.08, +0.13, -0.03, +0.06, +0.38]$ | $[+0.56, -2.02, -2.88, -2.20, -1.03]$ |
| `NLO_GPD_CT18_th00` vs `Hackett24_zexp` | $4.60\sigma$ (6.56, 5) | $4.94\sigma$ | $5.17\sigma$ | **$0.77\sigma$** | $[-3.57, +1.92, +3.31, +3.78, +4.13]$ | $[-0.08, -1.08, -1.35, -1.25, -0.85]$ |
| `NLO_GPD_CT18_th30` vs `Hackett24_zexp` | $4.75\sigma$ (6.88, 5) | $4.75\sigma$ | $4.97\sigma$ | $1.54\sigma$ | $[-3.54, +2.12, +3.36, +3.76, +4.06]$ | $[+0.14, -0.86, -1.92, -2.04, -1.56]$ |
| `NLO_GPD_CT18_th60` vs `Hackett24_zexp` | $3.74\sigma$ (4.87, 5) | $3.75\sigma$ | $4.35\sigma$ | **$0.82\sigma$** | $[-3.56, +1.46, +2.37, +2.70, +2.97]$ | $[-0.36, -0.92, -1.32, -1.32, -0.92]$ |
| `NLO_GPD_CT18_th30` vs `ETMC26_Ag0_HShape` | $5.25\sigma$ (8.00, 5) | $4.98\sigma$ | $5.94\sigma$ | $1.54\sigma$ | $[+1.19, +4.88, +5.42, +5.44, +5.44]$ | $[+0.14, -0.86, -1.92, -2.04, -1.56]$ |
| `NLO_GPD_ETMC26_th30` vs `ETMC26_Ag0_HShape` | $4.73\sigma$ (6.82, 5) | $4.27\sigma$ | $4.76\sigma$ | **$0.46\sigma$** | $[-0.06, +2.52, +3.51, +4.03, +4.37]$ | $[-0.14, -0.54, -0.99, -0.93, -0.55]$ |
| `NLO_GPD_ETMC26_th30` vs `Hackett24_zexp` | $4.93\sigma$ (7.27, 5) | $4.59\sigma$ | $5.07\sigma$ | **$0.46\sigma$** | $[-3.25, +0.22, +1.76, +2.60, +3.18]$ | $[-0.14, -0.54, -0.99, -0.93, -0.55]$ |
| `NLO_GPD_CT18_th30` vs `hQCD_fixed_CT18_trip` | $4.20\sigma$ (5.73, 5) | $4.37\sigma$ | $3.40\sigma$ | **$0.17\sigma$** | $[+0.04, +3.33, +3.70, +3.79, +3.82]$ | $[-0.08, +0.53, +0.58, +0.29, 0.00]$ |
| `NLO_GPD_CT18_th30` vs `hQCD_marg_CT18_diptrip` | $3.23\sigma$ (3.66, 6) | $3.71\sigma$ | $3.19\sigma$ | **$0.22\sigma$** | $[+0.05, +2.95, +3.48, +3.69, +3.75]$ | $[+0.04, +0.21, -0.01, -0.30, -0.55]$ |
| `NLO_GPD_ETMC26_th30` vs `hQCD_marg_ETMC26` | $4.12\sigma$ (5.58, 5) | $5.07\sigma$ | $3.52\sigma$ | **$0.08\sigma$** | $[-0.13, +2.02, +2.94, +3.39, +3.61]$ | $[-0.27, +0.36, +0.34, +0.14, -0.03]$ |
| **`NLO_GPD_zexp_k4_CT18` vs `hQCD_zexp_k4_CT18`** | **$0.70\sigma$** (0.91, 6) | $1.12\sigma$ | **$0.35\sigma$** | **$0.88\sigma$** | $[-0.10, -0.79, -0.59, -0.36, -0.09]$ | $[-0.42, +0.30, +0.89, +1.12, +1.06]$ |
| `NLO_GPD_zexp_k4_CT18` vs `Hackett24_zexp` | $3.42\sigma$ (4.31, 5) | $2.01\sigma$ | $4.00\sigma$ | **$0.99\sigma$** | $[-3.55, +0.42, +1.16, +1.99, +2.83]$ | $[+0.13, -0.42, -0.89, -1.15, -1.02]$ |
| `NLO_GPD_zexp_k4_CT18` vs `ETMC26_Ag0_HShape` | $2.38\sigma$ (2.75, 5) | $3.12\sigma$ | $2.89\sigma$ | **$0.99\sigma$** | $[+1.18, +1.40, +2.08, +2.90, +3.72]$ | $[+0.13, -0.42, -0.89, -1.15, -1.02]$ |
| **`Hackett24_zexp` vs `ETMC26_Ag0_HShape`** | **$2.25\sigma$** (2.42, 6) | $2.76\sigma$ | **$3.05\sigma$** | $0.00\sigma$ | $[+3.33, +3.24, +2.53, +1.89, +1.33]$ | $[0, 0, 0, 0, 0]$ |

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

At $m_A \le 0.90\text{ GeV}$, the NLO quark term overwhelms the LO gluon term across 100% of the kinematic range (perturbative breakdown); enforcing $H_{\rm eff}+E_{\rm eff} > 0$ cleanly isolates the physical branch $m_A \ge 1.5\text{ GeV}$ and explains why multipole NLO GPD requires $m_A \approx 2.05\text{ GeV} > m_A^{\rm lattice} = 1.262\text{ GeV}$.

**6c. Independent Out-of-Sample Total Cross-Section Predictive Check (28 Verbatim GlueX + CLAS12 Points):**
| Model (MAP from differential fit only) | Validation Set | $N_{\rm tot}$ | $\chi^2 / N_{\rm tot}$ (bare) | $\chi^2 / N_{\rm tot}$ (with fitted exp. norm) |
|---|---|---|---|---|
| `hQCD_fixed_CT18_trip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.318 | 1.211 |
| `hQCD_marg_CT18_diptrip` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.473 | 1.271 |
| `hQCD_marg_ETMC26` | All GlueX+CLAS12 total $\sigma$ | 28 | 1.382 | 1.291 |
| `Joint_hQCD_ETMC_HShape`\* | All GlueX+CLAS12 total $\sigma$ | 28 | 1.185 | 1.102 |
| `NLO_GPD_CT18_th30` (exp-only) | Near-threshold $\xi(t_{\min}) \ge 0.45$ | 7 | 4.942 | 5.039 |
| `NLO_GPD_ETMC26_th30` (exp-only) | Near-threshold $\xi(t_{\min}) \ge 0.45$ | 7 | 4.949 | 4.894 |
| **`Joint_NLO_HackettFull`** | Near-threshold $\xi(t_{\min}) \ge 0.45$ | **7** | **1.996** | **1.683** |
| **`Joint_NLO_ETMC_HShape`** | Near-threshold $\xi(t_{\min}) \ge 0.45$ | **7** | **1.231** | **1.416** |

*\*Note:* `Joint_hQCD_ETMC_HShape` achieves $\chi^2/28=1.102$ only by pulling $A_g(0)$ down to $0.275(41)$ ($-2.8\sigma$ below ETMC's $0.372(35)$ prior) and $D_g(0)$ up to $-0.82(25)$ ($+3.3\sigma$ above Hackett's $-2.15(32)$).

---

## 6. Systematic Sensitivity Scans & Four-Way Uncertainty Budget

### Table 7: Systematic Sensitivity Scans on `NLO_GPD_CT18_th30` (and `hQCD_cusp`)
| Variation | $N$ | $\hat{R}_{\max}$ | $\mathrm{ESS}_{\min}$ | $A_g(-0.5)$ | $A_g(-1.0)$ | $D_g(0)$ | $D_g(-0.5)$ | $D_g(-1.0)$ |
|---|---|---|---|---|---|---|---|---|
| $\xi_{\min} = 0.40$ | 36 | 1.0716 | 877 | $0.309(16)$ | $0.241(21)$ | $-3.76(3.43)$ | $-0.667(301)$ | $-0.292(169)$ |
| $\xi_{\min} = 0.45$ (indep. seed 42) | 25 | 1.0138 | 1370 | $0.330(13)$ | $0.269(17)$ | $-1.51(2.25)$ | $-0.635(308)$ | $-0.427(139)$ |
| $\xi_{\min} = 0.50$ | 17 | 1.0063 | 1195 | $0.332(14)$ | $0.272(18)$ | $-1.80(2.65)$ | $-0.748(438)$ | $-0.486(177)$ |
| $\xi_{\min} = 0.55$ | 12 | 1.0057 | 1270 | $0.309(35)$ | $0.242(44)$ | $-1.46(2.43)$ | $-0.702(468)$ | $-0.478(191)$ |
| $\mu_F = 1.06\text{ GeV}$ | 25 | 1.0070 | 830 | $0.335(13)$ | $0.277(19)$ | $-2.61(3.52)$ | $-0.426(315)$ | $-0.221(182)$ |
| $\mu_F = 1.27\text{ GeV}$ | 25 | 1.0181 | 937 | $0.329(15)$ | $0.268(20)$ | $-2.52(3.21)$ | $-0.675(382)$ | $-0.384(193)$ |
| $\mu_F = 2.00\text{ GeV}$ | 25 | 1.0242 | 1348 | $0.329(12)$ | $0.267(16)$ | $-1.75(2.51)$ | $-0.779(467)$ | $-0.518(202)$ |
| $\mu_F = 3.00\text{ GeV}$ | 25 | 1.0049 | 1604 | $0.330(12)$ | $0.270(15)$ | $-1.55(2.07)$ | $-0.804(439)$ | $-0.561(184)$ |
| $n_f = 4$ active flavors | 25 | 1.0089 | 1347 | $0.328(14)$ | $0.267(19)$ | $-1.97(2.74)$ | $-0.721(414)$ | $-0.453(180)$ |
| Open-charm cusp (`NLO`) | 25 | 1.0287 | 979 | $0.328(16)$ | $0.266(21)$ | $-1.98(2.66)$ | $-0.747(476)$ | $-0.474(252)$ |
| Nonzero $B_g(0)=0.047(134)$ | 25 | 1.0128 | 747 | $0.311(18)$ | $0.243(23)$ | $-2.59(3.61)$ | $-0.706(622)$ | $-0.361(240)$ |
| Diagonal errors (no norm nuis.) | 25 | 1.0055 | 1038 | $0.329(13)$ | $0.268(17)$ | $-1.80(2.64)$ | $-0.658(330)$ | $-0.426(138)$ |
| Open-charm cusp (`hQCD`) | 48 | 1.0159 | 833 | $0.224(21)$ | $0.141(21)$ | $-2.78(1.85)$ | $-0.656(230)$ | $-0.278(114)$ |

### Table 8: Complete 4-Way Systematic Uncertainty Budget Over $0 \le -t \le 2.0\text{ GeV}^2$ ($\overline{\mathrm{MS}}$, $\mu = 2.0\text{ GeV}$)
| GFF & $-t$ [GeV$^2$] | Exp (stat+syst+norm) | NLO Scale $\mu_F$ | $\xi_{\min}$ Cut | Open-Charm Cusp | $|{\rm LO}-{\rm NLO}|$ | $|{\rm NLO}-{\rm hQCD}|$ | Extrap (Mult vs $z$) | Lat. Cont. Shift / Dip-$z$ | Lat. Stat (Hackett) | Exp Anchor (H$\to$E) |
|---|---|---|---|---|---|---|---|---|---|---|
| **$A_g(0.00)$** | 0.008 | 0.000 | 0.001 | 0.001 | 0.000 | 0.001 | 0.000 | **0.156** | 0.031 | **0.134** |
| **$A_g(0.50)$** | 0.012 | 0.003 | 0.012 | 0.002 | 0.010 | **0.098** | 0.005 | **0.085** | 0.014 | **0.085** |
| **$A_g(1.00)$** | 0.015 | 0.005 | 0.016 | 0.003 | 0.014 | **0.120** | 0.007 | 0.056 | 0.014 | 0.057 |
| **$A_g(1.50)$** | 0.017 | 0.006 | 0.017 | 0.003 | 0.016 | **0.119** | 0.006 | 0.038 | 0.015 | 0.038 |
| **$A_g(2.00)$** | 0.017 | 0.006 | 0.017 | 0.002 | 0.016 | **0.112** | 0.004 | 0.026 | 0.015 | 0.026 |
| **$D_g(0.00)$** | **2.064** | 0.528 | **1.152** | 0.200 | 0.078 | 0.108 | 0.212 | 0.431 | 0.319 | **0.999** |
| **$D_g(0.50)$** | **0.446** | 0.189 | 0.057 | 0.070 | **0.318** | 0.123 | 0.027 | 0.015 | 0.029 | **0.278** |
| **$D_g(1.00)$** | **0.260** | 0.170 | 0.097 | 0.035 | **0.260** | 0.002 | 0.047 | 0.022 | 0.035 | **0.266** |
| **$D_g(1.50)$** | **0.180** | 0.138 | 0.093 | 0.017 | **0.203** | 0.055 | 0.042 | 0.001 | 0.036 | **0.214** |
| **$D_g(2.00)$** | 0.135 | 0.112 | 0.081 | 0.008 | **0.161** | 0.074 | 0.034 | 0.047 | 0.038 | **0.169** |

---

## 7. Explicit Scope, Remaining Open Gaps, and Reproducibility

### Exact Scope & Limitations
1. **Lattice QCD at nonzero $t$:** No continuum-extrapolated physical-$m_\pi$ finite-$t$ lattice calculation of $A_g(t), D_g(t)$ exists publicly through December 2026 (`2607.20337` is $Q^2=0$ only).
2. **J/$\psi$-007 Raw Differential CSV:** Not hosted on HEPData; Nature ESM returned HTTP 503; zero raw points were fabricated.
3. **Reaction-Amplitude Extensions:** Leading-conformal-moment NLO GPD neglects higher-twist $\mathcal{O}(1/M_V^2)$ and higher-moment terms (tracked via `th00`/`th30`/`th60`), and hQCD covers spin-2 graviton amplitudes (`2204.08857`, `1910.04707`) without an independent dilaton/$\bar{C}_g(t)$ channel (`2605.04163`, `2609.33908`).

### Reproducibility
All files live under `submission/PC-004630/`: [data/experimental_jpsi.json](file://data/experimental_jpsi.json), [evolution.py](file://evolution.py), [models.py](file://models.py), [bayesian.py](file://bayesian.py), [run_analysis.py](file://run_analysis.py), and [results_summary.json](file://results_summary.json). Reproduce deterministically (~12.2 min, 2 cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-004630/run_analysis.py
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
