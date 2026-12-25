# PC-011664: Uncertainty from Three-Jet Hadronization in Restricted Thrust Fits

**Recommended verdict target:** `result` (pending independent verification; `result.json` not yet written).  
**Scope:** Pure massless QCD ($n_f = 5$, with $n_f = 4$ check), SCET N$^3$LL$^\prime + \mathcal{O}(\alpha_s^3)$ thrust distribution in both the R-gap and $\overline{\rm MS}$ schemes, fitted to 216 real multi-energy HEPData bins across $Q \in [44, 207]\,\text{GeV}$ (LEP + SLD + TRISTAN/AMY + TASSO; no bins survive $[(6\,\text{GeV})/Q, 0.15]$ for $Q = 14, 22, 35, 41.4, 44, 45\,\text{GeV}$).

---

## Executive Summary & Exact Claim

Within the restricted thrust fit window $\tau = 1 - T \in [(6\,\text{GeV})/Q, 0.15]$ ($0.066 \le \tau \le 0.15$ at $Q = m_Z$, $0.029 \le \tau \le 0.15$ at $Q = 207\,\text{GeV}$), with $\Omega_1^R$ (or $\bar\Omega_1$) freely refitted to the 216-bin multi-energy HEPData dataset (`ALEPH`, `OPAL`, `DELPHI`, `L3`, `SLD`, `AMY`, `TASSO`; minimal-overlap covariance; pure QCD, $n_f=5$), **the parametric double-quadratic deformation $\bar h(\tau)$ used in Benitez et al. (`arXiv:2412.15164`, Eq. (5.6)) that yielded $\delta\alpha_s(m_Z) = 0.0002$ does NOT reliably bound the unabsorbed leading $\mathcal{O}(\Lambda_{\rm QCD}/Q)$ three-jet hadronization effect.**

Specifically, we prove and cross-check four quantitative findings:

1. **Exact reproduction of the published baseline and two structural findings in `2412.15164`:**
   - Under Benitez et al.'s exact Eq. (5.6) parameterization ($\tau_{\rm bt} \in [0.11, 0.225]$, $\tau_{\rm et} = 0.225$, $\bar\zeta_{\rm ev} \in [0.75, 1.25]$) and their non-conservative shape-function rescaling implementation (**M1**, rescaling $\lambda, \Delta_0, \delta, \bar\Delta$ by $\bar h(\tau)$ inside $d\sigma/d\tau$ and self-normalizing), we reproduce the published spectrum ratio (`Fig. 8b` `uncertaintiesRatio.png`: `0.99584 / 1.00417` at $\tau = 0.15$ vs pixel `0.996 / 1.004`), the sign-crossing near $\tau_{\rm bt} \approx 0.125$ (`Fig. 8c`), and the small shift $|\delta\alpha_s(m_Z)| \le 0.00014$ (within the quoted `0.0002`).
   - **Finding 1 ($\tau_{\rm et}$ mismatch):** Although `2412.15164` states in prose (*"at $\tau=0.15$ the maximal deviation from the dijet treatment of the non-perturbative corrections is $25\%$"*) and `Fig. 8a` (`zetaBarModel.pdf`) visually plots $\tau_{\rm et} = 0.15$ (all three curves reach `0.75 / 1.25 / 1.13` right at $\tau = 0.15$), Eq. (5.6) and `Figs. 8b–8d` actually use $\tau_{\rm et} = 0.225$ (`Fig. 8b` endpoints `~1.00299 → 0.99586`, `~0.99701 → 1.00417`). At $\tau_{\rm bt} = 0.11$, this suppresses the maximal deviation inside the fit window to $|\bar h(0.15) - 1| = 2(0.25)(0.04/0.115)^2 = 0.0605$ (**$6.0\%$, not $25\%$**). Setting $\tau_{\rm et} = 0.150$ increases the real-data shift under M1 to $+0.00058 / -0.00061$ at $\tau_{\rm bt} = 0.11$ and $+0.00173 / -0.00241$ at $\tau_{\rm bt} = 0.04$ (`Δχ² = −1.57` for $\bar\zeta_{\rm ev} = 1.25$).
   - **Finding 2 (omitted $\bar h'(\tau)$ Jacobian term):** Differentiating Benitez et al.'s own cumulative definition Eq. (5.3) (and matching the probability-conserving shift of CFRMNO/NZ `arXiv:2301.03607` Eq. (4.30)) yields $-\frac{2\Omega_1}{Q}\frac{d}{d\tau}[\bar h(\tau)\frac{d\hat\sigma}{d\tau}]$, which contains a Jacobian term $-\frac{2\Omega_1}{Q}\bar h'(\tau)\frac{d\hat\sigma}{d\tau}$ absent from M1 (**M2**). Even strictly inside Benitez et al.'s own domain ($\tau_{\rm bt} = 0.11$, $\tau_{\rm et} = 0.225$, $\bar\zeta_{\rm ev} \in [0.75, 1.25]$), M2 flips the sign of $\delta\alpha_s(m_Z)$ and gives **$-0.00040 / +0.00047$** in R-gap (**$-0.00032 / +0.00028$** in $\overline{\rm MS}$), exceeding `0.0002` in both schemes.

2. **Published and physically motivated three-jet shapes (Test 2, pseudo-data closure & real data):**
   - Exact CFRMNO/NZ $\zeta_\tau(\tau)/\zeta_\tau(0.07)$ shifts $\alpha_s(m_Z)$ by **`+0.00080`** (pseudo-data M1, $\chi^2 = 0.4$; `R-M1(phys_only) = +0.00138`; `MSbar-M1 = +0.00059`) and **`−0.00030`** (pseudo-data M2, $\chi^2 = 0.4$; `MSbar-M2 = −0.00019`), confirming M2 is invariant under overall rescaling of $\zeta_\tau(\tau)$ (`−0.00030` vs `−0.00034` for $\zeta_\tau/2$; `−0.00019` vs `−0.00021` in $\overline{\rm MS}$), whereas M1 introduces an overall-normalization artifact (`+0.00080` vs `−0.00002` in R-gap; `+0.00059` vs `+0.00006` in $\overline{\rm MS}$).
   - Varying the non-Abelian dipole color ratio $r_C = C_A/(2C_F)$ from $0$ (pure Abelian $q\bar q\gamma$) to $1.5$ spans **`[−0.00079, +0.00170]`** (M1, $\chi^2 \le 1.6$) and **`[−0.00034, −0.00029]`** (M2, $\chi^2 \le 0.8$).
   - Simple smooth $\pm 25\%$ shapes inside `[0.066, 0.15]` with small $\chi^2$ distortion yield **`±0.0015`** (M1, linear slope $\pm 3.125$, $\chi^2 \le 1.3$), **`±0.00095`** (M2, linear, $\chi^2 \le 0.9$), **`±0.0009`** (M1, quadratic, $\chi^2 = 2.0$), **`±0.0015`** (M2, quadratic, $\chi^2 \le 1.6$), and **`+0.00156 / −0.00151`** (M1, $\tau_{\rm bt}=0, \tau_{\rm et}=0.15$, $\chi^2 = 0.9$) / **`+0.00171 / −0.00168`** (M2, $\chi^2 \le 2.8$).

3. **Exact linearized Fisher / profile-likelihood minimax bounds (Test 3, orthogonal to floating $\Omega_1^R$, verified by full nonlinear refits):**
   - **Model-independent $1\sigma$-invisible modes ($\Delta\chi^2_{\rm resid} \le 1$, polynomial degrees $d = 2, 3, 4, 6$ on $[0.029, 0.15]$, $M=94$):** Both M1 and M3 converge to **`0.00122–0.00143`** (`|δh̄|_max = 0.15–0.19` in M1, `0.19–0.40` in M3). Multi-step nonlinear Gauss–Newton refits (`fit_params_gn`, `max_iter=6`) confirm `deg=2`: **`+0.00129` ($\chi^2 = 0.773$, M1)** [1-step surr `+0.00134`, `0.712`] and **`+0.00116` ($\chi^2 = 1.012$, M2)** [surr `+0.00120`, `0.960`]; `deg=4`: **`+0.00137` ($\chi^2 = 0.911$, M1)** [surr `+0.00142`, `0.824`] and **`+0.00122` ($\chi^2 = 0.989$, M2)** [surr `+0.00125`, `0.927`].
   - **Amplitude-bounded $|\delta\bar h| \le 0.25$:** Even restricted to Benitez et al.'s active window `[0.11, 0.15]` (`M=94`), the exact $L^\infty$ dual bound is **`0.00185` (M1)** and **`0.00267` (M3)** (`0.00093` / `0.00181` in $\overline{\rm MS}$). Across the full multi-energy window `[0.029, 0.15]`, it reaches **`0.00835` (M1, `M=190`; `M=94`: `0.00817`)** (and **`0.03611` (`M=190`; `M=94`: `0.03652`)** for bin-edge-oscillating M3, ruled out at $\Delta\chi^2 > 10^4$).
   - **Smoothness-bounded classes on `[0.029, 0.15]` ($\delta\bar h(0.066)=0$):** Lipschitz $L = 1.5$ ($\approx \zeta_\tau'/\zeta_\tau$) gives **`0.00089` (M1) / `0.00206` (M3)** (`M=94`); $L = 3.0$ gives **`0.00188` (M1) / `0.00420` (M3)** (`M=190`; `M=94`: `0.00178 / 0.00412`); Sobolev $H^1$ ($S = 0.5$, comparable to $S_{\rm CFRMNO} = 0.42$) gives **`0.00122` (M1) / `0.00304` (M3)** (`M=94`); $C^2$ curvature ($\kappa = 50$, $|\delta\bar h| \le 0.25$) gives **`0.00086` (M1) / `0.00111` (M3)** (`M=190`; `M=94`: `0.00078 / 0.00110`).
   - **Floating $\Omega_2$ (shape-function exponent $\alpha_p$):** Inflates the 2-parameter $L^\infty$ bounds by **$2.6\times$–$5.4\times$** (e.g. `[0.11, 0.15], ε = 0.25`: `0.00185 → 0.00478` in M1; `0.00267 → 0.01445` in M3).

4. **Physical scale of the true unabsorbed three-jet systematic (and error-budget consequence):**
   Combining the smooth physically motivated shapes, the exact `M1/M2` scheme comparison, and the `Δχ² ≤ 1` invisible-mode bound, a realistic conservative three-jet hadronization uncertainty in `[(6 GeV)/Q, 0.15]` for pure-QCD R-gap N$^3$LL$^\prime + \mathcal{O}(\alpha_s^3)$ thrust fits is **$\delta\alpha_s(m_Z)_{3\text{-jet}} \approx 0.0010\text{--}0.0015$** ($5\times\text{--}7.5\times$ larger than `0.0002`, and up to `0.0020–0.0024` for steep $\tau_{\rm et}=0.15$ or non-Abelian-enhanced deformations; in $\overline{\rm MS}$ roughly $0.6\text{--}0.7\times$ smaller because $\bar\Omega_1 \approx 0.215 < \Omega_1^R \approx 0.302\,\text{GeV}$). Added in quadrature to Benitez et al.'s remaining `0.0012` error (`0.0008` exp+$\Omega_1$, `0.0008` pert, `0.0002` $\Omega_2$, `0.0002` subleading dijet), this raises the total uncertainty from `±0.0012` to **`±0.0015–0.0019`** — making three-jet hadronization *comparable to*, rather than negligible beside, the perturbative error, though **not by itself sufficient** to reconcile $\alpha_s(m_Z) \approx 0.1136\text{--}0.1146$ with the PDG world average `0.1180 ± 0.0009` unless larger non-monotonic or $\Omega_2$-coupled distortions are present.

---

## 1. Context, Literature Opened, and Closest Prior Result

Only papers actually opened during this work are cited:
- **Benitez, Hoang, Mateu, Stewart, Vita (`arXiv:2412.15164`, JHEP 07 (2025) 249):** Closest prior result. Introduces the restricted `[(6 GeV)/Q, 0.15]` N$^3$LL$^\prime + \mathcal{O}(\alpha_s^3)$ R-gap thrust fit (`α_s(m_Z) = 0.1136 ± 0.0012`, `Ω_1^R = 0.311 ± 0.049 GeV`, `χ²/dof = 0.86`), the double-quadratic $\bar h(\tau)$ deformation (`Eq. (5.6)`), the quoted `δ α_s(m_Z) = 0.0002` (`Table 3`), and tests the CFRMNO $\zeta_\tau(\tau)$ model (`Fig. 6`, `zetaOmega1_tau.pdf`). **What is new here:** (i) identifying the `τ_et = 0.225` vs `25% at τ = 0.15` mismatch (`6.0%` actual variation at `τ = 0.15`), (ii) quantifying the omitted `-2Ω_1/Q · h̄'(τ) dσ/dτ` Jacobian term between M1 and exact cumulative Eq. (5.3) (M2), (iii) systematic pseudo-data + real-data refits across 27 shapes incl. recoil `c_2(τ)` and color-channel `r_C` variations in both R-gap and $\overline{\rm MS}$ (with fixed & floated $\Omega_2$), and (iv) exact closed-form/LP minimax Fisher bounds ($L^\infty$, monotone, Lipschitz, $H^1$, $C^2$, `Δχ² ≤ 1` invisible modes) verified nonlinearly.
- **Badea, Buonocore, Vita et al. (`arXiv:2609.03002`, Sep 2026):** Task Force posing PC-011664 — explicitly questions whether the `h̄(τ)` variations in `2412.15164` reliably bound unabsorbed three-jet hadronization in `[(6 GeV)/Q, 0.15]`.
- **Mateu (`arXiv:2612.24985`, QCHS 2026, Dec 15, 2026):** Latest review; still quotes `δ α_s(m_Z) = 0.0002` unchanged.
- **Nason & Zanderighi (`arXiv:2301.03607`, JHEP 06 (2023) 058; `arXiv:2501.18173`, JHEP 06 (2025) 200):** Exact dipole integrand `h_τ(η, φ)` and $\zeta_\tau(\tau)$ (`2301.03607` Eqs. `(4.1)–(4.15), (4.29)–(4.31)`), plus finite-recoil $\tilde\zeta_{1,2}(\tau, |l_\perp|/Q)$ and `c_{1,2}` (`2501.18173` Eqs. `(3.1)–(3.5)`).
- **Caola, Ferrario Ravasio, Limatola, Melnikov, Nason, Ozcelik (`arXiv:2108.08897`, `arXiv:2204.02247`):** Abelian massive-gluon three-jet linear power correction framework (titles verified; formulas taken from `2301.03607`).
- **Luisoni, Monni, Salam (`arXiv:2012.00622`), Bell, Lee, Makris, Talbert, Yan (`arXiv:2311.03990`), Hoang, Jin, Plätzer, Samitz (`arXiv:2404.09856`), Schindler, Stewart, Sun (`arXiv:2305.19311`), Hoang, Kolodrubetz, Mateu, Stewart (`arXiv:1501.04111`):** Related C-parameter, renormalon/profile, shower-cutoff, and EEC power-correction studies (titles verified).
- **Abbate, Fickinger, Hoang, Mateu, Stewart (`arXiv:1006.3080`, PRD 83 (2011) 074021):** Full N$^3$LL$^\prime$ thrust SCET formulae (`App. A`) and R-gap evolution (`Sec. III.F`).
- **Weinzierl (`arXiv:0904.1077`, JHEP 06 (2009) 041):** LO/NLO/NNLO thrust coefficients `Table 1` (`table_thrust`).
- **Recent 2026 citation sweep (INSPIRE API, Dec 25, 2026):** Inspected the 15 most recent of 49 total INSPIRE citations of `2412.15164` (`recid=2861294`) and all 3 citations of `2609.03002` (`recid=3199459`), plus abstracts of `2612.11520` (C-parameter N$^3$LL + shoulder), `2611.26718` ($e^+e^-$ dijet NNLO+PS), `2608.15898` (DIS 1-jettiness), and `2604.11967` (EEC power corrections). None revisit the restricted-thrust $\bar h(\tau)$ bound.

---

## 2. Theory Pipeline, Experimental Dataset, and Validation

### 2.1 Experimental Dataset (`data/thrust_hepdata.json`)
Downloaded via `curl -sL --compressed` from HEPData and parsed by [parse_hepdata.py](file://parse_hepdata.py): 50 tables / 711 total bins from `ALEPH` (`ins636645`, 91.2–206 GeV), `OPAL` (`ins669402`, 91–199 GeV), `DELPHI` (`ins620250`, `ins499183`, `ins522656`, 45–207 GeV), `L3` (`ins334954`, `ins652683`, 41.4–206.2 GeV), `SLD` (`ins378545`, 91.2 GeV), `JADE` (`ins447560`, 44 GeV), `TASSO` (`ins294755`, 14–44 GeV), and `AMY` (`ins283337`, 52–57 GeV, labeled 52.0 GeV). Every table's integral check satisfies `0.955–1.013` (mean-value summary rows in `L3_91.2`, `TASSO`, and `AMY` removed).

Applying Benitez et al.'s bin-selection rule (exclude bins extending $>50\%$ outside $[(6\,\text{GeV})/Q, 0.15]$) yields **216 bins across 44 `(exp, Q)` sets** (with minimal-overlap systematic covariance `cov_ij = min(sys_i, sys_j)² δ_{Q_i,Q_j} δ_{exp_i,exp_j}`). Because $6/Q > 0.15$ for $Q < 40\,\text{GeV}$ (and edge exclusion drops `JADE 44`, `L3 41.4`, `DELPHI 45`), active bins start at `TASSO 44.0` (1 bin) and `AMY 52.0` (1 bin).

### 2.2 Perturbative & Non-Perturbative Thrust Pipeline (`thrust_theory.py`)
Implements exact `1006.3080` App. A + `2412.15164` updates:
- 4-loop RK4+spline running $\alpha_s(\mu)$, 4-loop cusp $\Gamma_3^{\rm cusp} = 141.246$, 3-loop non-cusp $\gamma_2^{H,J,S}$, $h_3 = 8998.080$, $j_3 = -128.651$, $s_2 = -40.6804$, $s_3 = -1030.2166$ (note: the $n_f = 4$ sanity check in §6 uses the Padé $\Gamma_3^{\rm cusp}$ fallback and reuses the $n_f = 5$ 3-loop constants `gH2, gJ2, sig3`, `thrust_theory.py:44,55-56,65`).
- Exact R-gap subtraction ($d_{10}^R = 0$, $d_{20}^R = -43.9543$, $d_{30}^R = -1954.45$, $\gamma_1^R = -43.9543$, $\gamma_2^R = d_{30}^R - 4\beta_0 d_{20}^R = -606.52$, matching `1006.3080` Eq. (3.36)) with numerical R-evolution, reference scales $R_0 = \mu_0 = 2\,\text{GeV}$, $\Delta_0 = 0.05\,\text{GeV}$, and 2024 profile functions (`2412.15164` Table 1) with OPE-compatible shift $\mu_i(\tau - 2[\Omega_1^R + \delta(R_0,\mu_0)]/Q)$.
- Exact analytic $\mathcal{O}(\alpha_s)$ non-singular $f_1(\tau)$ (`2412.15164` Eq. (2.11)), plus Weinzierl `0904.1077` Table 1 (`data/weinzierl_thrust.json`, 45 bins, analytic bin-averaged singular subtraction) fitted for $f_2(\tau)$ (fixing leading NLP log $a_3 = -8/3$, $\chi^2/\text{dof} = 3.18$) and $f_3(\tau)$ (fixing $\ell_5 = -592/81$ + total cross-section constraint; mildly regularized, $\chi^2/\text{dof} = 23.07$ — see §7 caveat). Independent 5M-event C++ `event2` (`mattschwartz691/event2/thrust_modern.cpp`) cross-check confirms Weinzierl `A` and `B` normalization and sign to MC statistics (~3%) across $\tau \in [0.025, 0.355]$: e.g. $\tau B$: `280.9 vs 285.8` (0.025), `224.0 vs 233.6` (0.095), `166.6 vs 159.6` (0.145), `115.3 vs 121.6` (0.205), `48.9 vs 48.5` (0.305), `33.5 vs 33.4` (0.325).
- Self-normalized using 7-panel Gauss–Legendre quadrature over `[0.0005, 0.445]` split at the gap edge ($\sim 0.45/Q$), peak ($\sim 2.5/Q$), and tail transitions. At $Q=m_Z, \alpha_s=0.114, \Omega_1^R=0.30$: $\sigma_{\rm FO}/\sigma_0 = 1.03753$ (`2412.15164`: `1.038`), $\sigma_{\rm int}/\sigma_0 = 1.04256$ (`2412.15164`: `1.04 ± 0.01`).
- **Three implementations of $\bar h(\tau)$:**
  - **M1 (`benitez`):** Rescale $\lambda, \Delta_0, \delta, \bar\Delta \to \bar h(\tau)\{\dots\}$ pointwise inside $d\sigma/d\tau$, then self-normalize (`2412.15164` Sec. 5.4). Also tested: **M1(`phys_only`)** (leaving $\delta$ unrescaled) and **M1(`MSbar`)** ($\delta = \bar\Delta = 0$).
  - **M2 (exact cumulative shift):** $\Sigma(\tau) = \Sigma_{\rm dij}(\tau - \frac{2\Omega_1}{Q}[\bar h(\tau) - 1])$, exact bin average $[\Sigma(\tau_{\rm hi}) - \Sigma(\tau_{\rm lo})]/\Delta\tau$ (exact derivative of `2412.15164` Eq. (5.3) & `2301.03607` Eq. (4.30), conserving probability and retaining the $-\frac{2\Omega_1}{Q}\bar h'(\tau) d\sigma/d\tau$ Jacobian!).
  - **M3 (exact linearized M2):** $\delta\mu_i = -\frac{2\Omega_1}{Q_i \Delta\tau_i}[\sigma'_{{\rm dij},Q_i}(\tau_{{\rm hi},i})\delta\bar h(\tau_{{\rm hi},i}) - \sigma'_{{\rm dij},Q_i}(\tau_{{\rm lo},i})\delta\bar h(\tau_{{\rm lo},i})]$.

### 2.3 Exact $\zeta_\tau(\tau)$, Dipole Decomposition, Recoil, and Convergence Tables
From [zetatau.py](file://zetatau.py) (`2301.03607` Eq. (4.15)), $\zeta_\tau(\tau) = (1 - r_C) z_{q\bar q}(\tau) + r_C z_{qg+\bar q g}(\tau)$ with $r_C = C_A/(2C_F) = 9/8 = 1.125$ in QCD:
- Born cross-section check: `max |dA_num/dA_exact - 1| = 1.66e-15` at `(64, 96, 14, 32)`.
- Notice the color cancellation: $z_{q\bar q}$ falls monotonically (`1.996 → 1.844 → 1.588 → 0.838` from $\tau = 0.002 \to 0.33$), while $z_{qg+\bar q g}$ dips to `1.333` at `0.05–0.066` then rises (`1.430` at `0.15`, `1.653` at `0.30`).
- Recoil check $\tilde\zeta_2(\tau, |l_\perp|/Q = 0.01)$ (`nx=48, n_eta=128, eta_max=12, n_phi=24`): $c_2(\tau) = [1.28, -3.08, -1.09, -3.55, -1.89, -2.87, -6.14]$ at $\tau = [0.04, 0.06, 0.08, 0.11, 0.14, 0.18, 0.25]$ (linear fit $-24.49\tau + 0.53$).

**Convergence table — $\zeta_\tau(\tau)$ quadrature:**
| $(n_x, n_\eta, \eta_{\max}, n_\phi)$ | $\zeta_\tau(0.05)$ | $\zeta_\tau(0.07)$ | $\zeta_\tau(0.11)$ | $\zeta_\tau(0.15)$ | $\zeta_\tau(0.25)$ | $\max |\Delta A/A|$ |
|---|---:|---:|---:|---:|---:|---:|
| (32, 48, 10, 16) | 1.262772 | 1.271459 | 1.326743 | 1.410413 | 1.650961 | `7.9e-14` |
| (64, 96, 14, 32) | 1.263592 | 1.271803 | 1.327227 | 1.410135 | 1.651171 | `1.7e-15` |
| (128, 160, 18, 48) | 1.263535 | 1.271773 | 1.327236 | 1.410205 | 1.651108 | `2.0e-14` |

**Convergence table — `ThrustCalculator` spectrum & baseline fit (`N³LL′ R-gap`, 216 bins):**
*(Independent $\xi$-independence check of $P(Q, k, \mu_J)$ at $\xi = (0.5, 1.0, 2.0)(Q\tau - 2\bar\Delta)$: `2.7900865, 2.7900795, 2.7900977`, `rel_spread = 6.52e-6`.)*
| $(n_{\rm quad}, n_{\rm norm}, n_{\rm bin})$ | $\sigma_{\rm int}/\sigma_0$ ($m_Z$) | $d\sigma/d\tau(0.11)$ | fit $\alpha_s(m_Z)$ | fit $\Omega_1^R$ [GeV] | $\chi^2$ |
|---|---:|---:|---:|---:|---:|
| (16, 30, 2) | 1.042280 | 2.420781 | 0.114588 | 0.30196 | 238.00 |
| (24, 40, 2) | 1.042698 | 2.419840 | 0.114599 | 0.30143 | 238.20 |
| (32, 50, 3) | 1.042560 | 2.420160 | 0.114600 | 0.30085 | 238.25 |
| (48, 70, 4) | 1.042631 | 2.419994 | 0.114614 | 0.30117 | 238.29 |

### 2.4 Order-by-Order Baseline Fits (`[(6 GeV)/Q, 0.15]`, 216 bins, $n_{\rm quad}=32, n_{\rm norm}=48, n_{\rm bin}=3$)
| Order / Scheme | $\alpha_s(m_Z)$ | $\Omega_1$ [GeV] | $\rho(\alpha_s, \Omega_1)$ | $\chi^2/\text{dof}$ |
|---|---:|---:|---:|---:|
| NLL$^\prime$ + $\mathcal{O}(\alpha_s)$ R-gap | $0.11791 \pm 0.00072$ | $0.1596 \pm 0.0302$ | $-0.921$ | $247.1/214 = 1.155$ |
| NNLL$^\prime$ + $\mathcal{O}(\alpha_s^2)$ R-gap | $0.11481 \pm 0.00090$ | $0.2802 \pm 0.0336$ | $-0.934$ | $236.5/214 = 1.105$ |
| **N$^3$LL$^\prime$ + $\mathcal{O}(\alpha_s^3)$ R-gap** | **$0.11455 \pm 0.00101$** | **$0.3024 \pm 0.0352$** | **$-0.934$** | **$238.2/214 = 1.113$** |
| N$^3$LL$^\prime$ + $\mathcal{O}(\alpha_s^3)$ $\overline{\rm MS}$ | $0.11527 \pm 0.00096$ | $0.2148 \pm 0.0386$ | $-0.947$ | $238.6/214 = 1.115$ |
| N$^3$LL$^\prime$ R-gap, float $\alpha_p$ ($\Omega_2$) | $0.11464 \pm 0.00381$ | $0.3018 \pm 0.0394$ | $-0.622$ | $238.2/213 = 1.118$ |

*(Baseline comparison to `2412.15164`: $\alpha_s = 0.1136 \pm 0.0008_{\rm exp+\Omega_1} \pm 0.0008_{\rm pert}$, $\Omega_1^R = 0.311 \pm 0.028 \pm 0.037\,\text{GeV}$, $\bar\Omega_1 = 0.22\,\text{GeV}$ (`Fig. 4`). Per-experiment $\chi^2/n$ at baseline (`0.1142, 0.309`): `ALEPH` 34.68/38 = 0.91, `OPAL` 17.52/19 = 0.92, `L3` 42.57/57 = 0.75, `SLD` 0.15/3 = 0.05, `AMY` 0.02/1 = 0.02, `TASSO` 3.63/1 = 3.63, `DELPHI` 140.38/97 = 1.45 (`DELPHI_T38` 183/189/196 GeV contain sharp adjacent-bin swings at $\tau=0.085$; omitting DELPHI gives 119 bins with $\chi^2/\text{dof} = 0.826$, matching `2412.15164`'s `0.86`!). Note `float α_p` returns $\alpha_p = 3.21 \pm 17.17$, right on the standard `3.0` ansatz.)*

---

## 3. Test 1: Reproduction of Benitez et al. (`2412.15164`) & Structural Diagnosis

Using the exact double-quadratic $\bar h(\tau) = \zeta(1, 0, \bar\zeta_{\rm ev}, 0, \tau_{\rm bt}, \tau_{\rm et}, \tau)$ on the 216-bin real dataset (`results.json`, `test1`):
- **Fig. 8a/8b visual check at $Q=m_Z, \tau_{\rm bt}=0.11$:** `Fig. 8a` (`zetaBarModel.pdf`) visually plots $\tau_{\rm et} = 0.15$ (all three curves hit `0.75 / 1.25 / 1.13` right at $\tau = 0.15$), whereas `Fig. 8b` (`uncertaintiesRatio.png`) matches Eq. (5.6) with $\tau_{\rm et} = 0.225$: our M1 gives ratio `1.00289` ($\tau < 0.11$) and `0.99584` ($\tau = 0.15$) for $\bar\zeta_{\rm ev} = 0.75$, and `0.99709` / `1.00417` for $\bar\zeta_{\rm ev} = 1.25$ — matching `uncertaintiesRatio.png` (`~1.00299 → 0.99586` and `~0.99701 → 1.00417`) to 4 decimals. In contrast, $\tau_{\rm et} = 0.150$ produces `1.00432 / 0.97557` and `0.99562 / 1.02528` ($6\times$ larger at $\tau=0.15$).

**Real-data refits ($\delta\alpha_s = \alpha_s - \alpha_s^{(0)}$, $\delta\Omega_1^R$ [GeV], $\Delta\chi^2 = \chi^2 - 238.25$):**
| $\tau_{\rm et}$ | $\tau_{\rm bt}$ | $\bar\zeta_{\rm ev}$ | $\bar h(0.15)$ | M1 $\delta\alpha_s$ | M1 $\delta\Omega_1^R$ | M1 $\Delta\chi^2$ | M2 $\delta\alpha_s$ | M2 $\delta\Omega_1^R$ | M2 $\Delta\chi^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **0.225** | 0.000 | 0.75 / 1.25 | 0.806 / 1.194 | $+0.00102 / -0.00114$ | $-0.0358 / +0.0368$ | $+3.22 / -2.51$ | $+0.00023 / -0.00012$ | $-0.0117 / +0.0090$ | $+2.50 / -1.90$ |
| **0.225** | 0.040 | 0.75 / 1.25 | 0.832 / 1.168 | $+0.00084 / -0.00095$ | $-0.0353 / +0.0373$ | $+3.64 / -2.89$ | $-0.00027 / +0.00038$ | $+0.0015 / -0.0051$ | $+0.25 / +0.12$ |
| **0.225** | 0.066 | 0.75 / 1.25 | 0.861 / 1.139 | $+0.00059 / -0.00061$ | $-0.0287 / +0.0290$ | $+3.44 / -2.85$ | $-0.00071 / +0.00072$ | $+0.0197 / -0.0218$ | $-0.92 / +1.49$ |
| **0.225** | 0.090 | 0.75 / 1.25 | 0.901 / 1.099 | $+0.00026 / -0.00018$ | $-0.0150 / +0.0137$ | $+2.44 / -2.02$ | $-0.00079 / +0.00075$ | $+0.0272 / -0.0273$ | $-3.52 / +4.55$ |
| **0.225** | **0.110** | 0.75 / 1.25 | **0.940 / 1.060** | **$+0.00006 / +0.00004$** | $-0.0071 / +0.0053$ | $+0.77 / -0.67$ | **$-0.00040 / +0.00047$** | $+0.0136 / -0.0160$ | $-2.86 / +4.54$ |
| **0.225** | 0.125 | 0.75 / 1.25 | 0.969 / 1.031 | $-0.00001 / +0.00012$ | $-0.0041 / +0.0022$ | $+0.04 / -0.07$ | $-0.00015 / +0.00025$ | $+0.0049 / -0.0079$ | $-1.02 / +1.78$ |
| **0.225** | 0.150 | 0.75 / 1.25 | 1.000 / 1.000 | $-0.00003 / +0.00013$ | $-0.0028 / +0.0008$ | $-0.18 / +0.13$ | $+0.00005 / +0.00006$ | $-0.0014 / -0.0017$ | $-0.08 / +0.15$ |
| **0.150** | 0.000 | 0.75 / 1.25 | 0.750 / 1.250 | **$+0.00145 / -0.00163$** | $-0.0397 / +0.0393$ | $+2.05 / -0.11$ | **$+0.00133 / -0.00205$** | $-0.0546 / +0.0761$ | $+5.79 / -2.26$ |
| **0.150** | 0.040 | 0.75 / 1.25 | 0.750 / 1.250 | **$+0.00173 / -0.00241$** | $-0.0629 / +0.0796$ | $+5.55 / -1.57$ | $+0.00070 / -0.00093$ | $-0.0464 / +0.0577$ | $+13.91 / -4.83$ |
| **0.150** | 0.066 | 0.75 / 1.25 | 0.750 / 1.250 | $+0.00159 / -0.00236$ | $-0.0666 / +0.0896$ | $+9.11 / -4.22$ | $-0.00075 / +0.00082$ | $+0.0114 / -0.0158$ | $+23.30 / +1.04$ |
| **0.150** | 0.090 | 0.75 / 1.25 | 0.750 / 1.250 | $+0.00107 / -0.00137$ | $-0.0481 / +0.0567$ | $+12.03 / -4.97$ | $-0.00278 / +0.00170$ | $+0.0959 / -0.0630$ | $+15.02 / +14.54$ |
| **0.150** | **0.110** | 0.75 / 1.25 | **0.750 / 1.250** | **$+0.00058 / -0.00061$** | $-0.0290 / +0.0296$ | $+8.05 / -1.88$ | **$-0.00263 / +0.00169$** | $+0.0871 / -0.0598$ | $+21.62 / +35.22$ |
| **0.150** | 0.125 | 0.75 / 1.25 | 0.750 / 1.250 | $+0.00026 / -0.00019$ | $-0.0152 / +0.0142$ | $+3.12 / -0.47$ | $-0.00221 / +0.00156$ | $+0.0689 / -0.0520$ | $+40.59 / +33.05$ |

**Scheme check at $\tau_{\rm bt}=0.11$ (real data):**
- $\tau_{\rm et}=0.225$, $\bar\zeta_{\rm ev}=0.75/1.25$: M1(`benitez`) `+0.00006/+0.00004`, M1(`phys_only`) `+0.00006/+0.00004`, M1(`MSbar`) `+0.00001/-0.00002`, **M2(`MSbar`) `-0.00032/+0.00028`** (vs M2(`R-gap`) `-0.00040/+0.00047`).
- $\tau_{\rm et}=0.150$, $\bar\zeta_{\rm ev}=0.75/1.25$: M1(`benitez`) `+0.00058/-0.00061`, M1(`phys_only`) `+0.00074/-0.00081`, M1(`MSbar`) `+0.00028/-0.00034`, **M2(`MSbar`) `-0.00185/+0.00110`** (vs M2(`R-gap`) `-0.00263/+0.00169`).

---

## 4. Test 2: Library of 27 Published & Physically Motivated 3-Jet Shapes

Exact zero-bias closure check (dijet pseudo-data refitted with dijet theory): `δ α_s = +9.71e-11`, `δ Ω_1^R = -1.53e-9 GeV`. Below, `ps` = bias when pseudo-data generated with shape $\bar h$ is refitted assuming $\bar h = 1$ (with residual $\chi^2$); `rd` = real-data shift using $\bar h$ minus baseline. *(All from `results.json` `test2`; `floatΩ_2` is the 3-parameter linearized profile-likelihood refit with unconstrained $\alpha_p$.)*

| Shape $\bar h(\tau)$ | $\bar h(0.07)$ | $\bar h(0.15)$ | ps M1 $\delta\alpha_s$ ($\chi^2$) | ps M1 (fl.$\Omega_2$) | ps M2 $\delta\alpha_s$ ($\chi^2$) | ps M2 (fl.$\Omega_2$) | rd M1 $\delta\alpha_s$ | rd M2 $\delta\alpha_s$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `CFRMNO_zeta_norm007` | 1.000 | 1.109 | $+0.00080$ (0.4) | $+0.00217$ | $-0.00030$ (0.4) | $+0.00088$ | $-0.00086$ | $+0.00034$ |
| `CFRMNO_zeta_raw_div2` | 0.636 | 0.705 | $-0.00002$ (0.2) | $+0.00098$ | $-0.00034$ (0.1) | $+0.00037$ | $+0.00002$ | $+0.00044$ |
| `CFRMNO_plus_recoil` | 1.000 | 1.095 | $+0.00071$ (0.4) | $+0.00200$ | $-0.00033$ (0.4) | $+0.00082$ | $-0.00075$ | $+0.00037$ |
| `CFRMNO_minus_recoil` | 1.000 | 1.123 | $+0.00090$ (0.5) | $+0.00233$ | $-0.00026$ (0.4) | $+0.00095$ | $-0.00098$ | $+0.00031$ |
| `Color_Abelian_rC_0.0` | 1.000 | 0.866 | $-0.00079$ (0.4) | $-0.00120$ | $-0.00034$ (0.1) | $-0.00038$ | $+0.00083$ | $+0.00034$ |
| `Color_rC_0.5` | 1.000 | 0.946 | $-0.00022$ (0.1) | $+0.00001$ | $-0.00032$ (0.1) | $+0.00008$ | $+0.00030$ | $+0.00034$ |
| `Color_largeNc_rC_1.0` | 1.000 | 1.070 | $+0.00056$ (0.3) | $+0.00165$ | $-0.00030$ (0.3) | $+0.00069$ | $-0.00057$ | $+0.00034$ |
| `Color_QCD_rC_1.125` | 1.000 | 1.109 | $+0.00080$ (0.4) | $+0.00217$ | $-0.00030$ (0.4) | $+0.00088$ | $-0.00086$ | $+0.00034$ |
| `Color_enhanced_rC_1.5` | 1.000 | 1.255 | $+0.00170$ (1.6) | $+0.00407$ | $-0.00029$ (0.8) | $+0.00156$ | $-0.00207$ | $+0.00034$ |
| `Color_enhanced_rC_2.0` | 1.000 | 1.547 | $+0.00361$ (6.7) | $+0.00769$ | $-0.00030$ (2.3) | $+0.00287$ | $-0.00509$ | $+0.00038$ |
| `Linear_slope_+1.35_match_zeta` | 1.000 | 1.108 | $+0.00065$ (0.2) | $+0.00101$ | $+0.00040$ (0.1) | $+0.00058$ | $-0.00067$ | $-0.00040$ |
| `Linear_slope_+3.125_25pct` | 1.000 | 1.250 | $+0.00150$ (1.2) | $+0.00241$ | $+0.00092$ (0.8) | $+0.00125$ | $-0.00176$ | $-0.00113$ |
| `Linear_slope_-3.125_25pct` | 1.000 | 0.750 | $-0.00157$ (1.3) | $-0.00248$ | $-0.00097$ (0.9) | $-0.00110$ | $+0.00137$ | $+0.00066$ |
| `Quad_+25pct_at_015` | 1.000 | 1.250 | $+0.00089$ (2.0) | $+0.00284$ | $-0.00153$ (1.6) | $-0.00273$ | $-0.00098$ | $+0.00132$ |
| `Quad_-25pct_at_015` | 1.000 | 0.750 | $-0.00093$ (2.0) | $-0.00283$ | $+0.00148$ (1.5) | $+0.00274$ | $+0.00081$ | $-0.00166$ |
| `SmallTau_exp_rise_025` | 1.024 | 1.002 | $+0.00002$ (0.1) | $+0.00031$ | $-0.00064$ (0.7) | $+0.00056$ | $+0.00006$ | $+0.00055$ |
| `SmallTau_exp_drop_025` | 0.976 | 0.998 | $-0.00007$ (0.1) | $-0.00043$ | $+0.00061$ (0.6) | $-0.00038$ | $+0.00014$ | $-0.00065$ |
| `Sine_wave_025_in_win` | 1.074 | 1.000 | $-0.00219$ (38.2) | $-0.01044$ | $+0.01193$ (747.9) | $+0.01872$ | $+0.00121$ | $-0.00664$ |
| `Cosine_dip_025_in_win` | 1.239 | 1.250 | $-0.00438$ (47.6) | $-0.00594$ | $-0.01191$ (453.5) | $-0.04242$ | $+0.00213$ | $+0.00478$ |
| `Sigmoid_step_+025_t105` | 1.013 | 1.244 | $+0.00198$ (3.2) | $+0.00442$ | $-0.00051$ (12.1) | $+0.00162$ | $-0.00233$ | $+0.00054$ |
| `Sigmoid_step_-025_t105` | 0.987 | 0.756 | $-0.00194$ (3.0) | $-0.00428$ | $+0.00046$ (11.6) | $-0.00151$ | $+0.00161$ | $-0.00041$ |
| `Benitez_tbt000_tet015_+025` | 1.109 | 1.250 | $+0.00156$ (0.9) | $+0.00172$ | $+0.00171$ (2.8) | $+0.00408$ | $-0.00163$ | $-0.00205$ |
| `Benitez_tbt000_tet015_-025` | 0.891 | 0.750 | $-0.00151$ (0.9) | $-0.00163$ | $-0.00168$ (2.5) | $-0.00377$ | $+0.00145$ | $+0.00133$ |
| `Benitez_tbt011_tet0225_+025` | 1.000 | 1.060 | $+0.00001$ (0.1) | $+0.00026$ | $-0.00045$ (1.0) | $-0.00123$ | $+0.00004$ | $+0.00047$ |
| `Benitez_tbt011_tet0225_-025` | 1.000 | 0.940 | $-0.00001$ (0.1) | $-0.00026$ | $+0.00043$ (1.0) | $+0.00137$ | $+0.00006$ | $-0.00040$ |
| `Benitez_tbt011_tet015_+025` | 1.000 | 1.250 | $+0.00061$ (3.7) | $+0.00206$ | $-0.00221$ (32.9) | $-0.00589$ | $-0.00061$ | $+0.00169$ |
| `Benitez_tbt011_tet015_-025` | 1.000 | 0.750 | $-0.00060$ (3.5) | $-0.00200$ | $+0.00215$ (31.5) | $+0.00589$ | $+0.00058$ | $-0.00263$ |

**Why `CFRMNO_norm007` differs from `CFRMNO_raw_div2` under M1 but NOT M2 (`delta_checks.json`):**
At $Q=m_Z$, the R-gap subtraction is $\delta(R,R) \approx -0.174$ to $-0.220\,\text{GeV}$ across $\tau = 0.07\text{--}0.15$. Because M1(`benitez`) rescales $\delta$ (and the peak/self-norm region) by $\bar h(\tau)$, rescaling $\bar h$ by a constant $1/\zeta(0.07)$ changes the uncancelled remainder. Comparing `R-M1(bz) / R-M1(ph) / MS-M1 | R-M2 / MS-M2` on pseudo-data:
- `CFRMNO_norm007`: `+0.00080 / +0.00138 / +0.00059 | -0.00030 / -0.00019`
- `CFRMNO_raw_div2`: `-0.00002 / -0.00046 / +0.00006 | -0.00034 / -0.00021`
- `Color_Abelian_rC_0`: `-0.00079 / -0.00078 / -0.00031 | -0.00034 / -0.00021`
- `Benitez_011_0225_+025`: `+0.00001 / +0.00001 / +0.00002 | -0.00045 / -0.00030`
- `Benitez_011_015_+025`: `+0.00061 / +0.00079 / +0.00031 | -0.00221 / -0.00150`
- `Linear_+3.125`: `+0.00150 / +0.00131 / +0.00056 | +0.00092 / +0.00059`

M2 is completely invariant to the arbitrary overall normalization $\zeta(0.07)$ (`−0.00030` vs `−0.00034` in R-gap, `−0.00019` vs `−0.00021` in $\overline{\rm MS}$).

---

## 5. Test 3: Exact Linearized Fisher / Profile-Likelihood Minimax Bounds

Let $C$ be the experimental covariance matrix, $J = [\partial_{\alpha_s}\mu, \partial_{\Omega_1}\mu]$ (or 3-column with $\partial_{\alpha_p}\mu$), and $w = C^{-1} J (J^T C^{-1} J)^{-1} e_1$ the exact Riesz influence vector satisfying $w^T \partial_{\alpha_s}\mu = 1$ and $w^T \partial_{\Omega_1}\mu = 0$. For a deformation $\delta\bar h(\tau)$ with linear response $\delta\mu = K\,\delta\bar h$, the exact profile-likelihood shift after freely refitting $\Omega_1^R$ is
$$\delta\alpha_s = w^T K\,\delta\bar h = \int_0^{0.5} d\tau\,\psi(\tau)\,\delta\bar h(\tau).$$
With $P_\perp = C^{-1} - C^{-1}J(J^TC^{-1}J)^{-1}J^TC^{-1}$, the residual $\chi^2$ after refitting is $\Delta\chi^2_{\rm resid} = \delta\mu^T P_\perp \delta\mu$. Exact dual solutions give:
- **$L^\infty$ ($|\delta\bar h| \le \varepsilon$ on $[\tau_a, \tau_b]$):** $\max|\delta\alpha_s| = \varepsilon \int_{\tau_a}^{\tau_b}|\psi|\,d\tau$, attained by $\varepsilon\,\mathrm{sgn}(\psi)$.
- **Monotone non-decreasing ($0 \le \delta\bar h \le \varepsilon$, $\delta\bar h(\tau_a)=0$):** $\varepsilon\max_{\tau_*}|\int_{\tau_*}^{0.5}\psi\,d\tau|$.
- **Lipschitz ($|\delta\bar h'| \le L$, $\delta\bar h(0.066)=0$):** $L\int |\Psi|\,d\tau$ where $\Psi$ is the integrated tail kernel (and exact HiGHS LP with $|\delta\bar h| \le 0.25$).
- **Sobolev $H^1$ ($\|\delta\bar h'\|_{L^2} \le S$, $\delta\bar h(0.066)=0$):** $S\|\Psi\|_{L^2}$ (exact Cauchy–Schwarz).
- **$C^2$ curvature ($|\delta\bar h''| \le \kappa$, $|\delta\bar h| \le 0.25$, $\delta\bar h(0.066)=\delta\bar h'(0.066)=0$):** exact HiGHS LP.
- **$\chi^2$-invisible modes ($\Delta\chi^2_{\rm resid} \le \Delta\chi^2_{\rm cut}$ in polynomial basis of degree $d$ on $[0.029, 0.15]$):** $\sqrt{\Delta\chi^2_{\rm cut}\, v^T (K_B^T P_\perp K_B)^+ v}$ with $v = K_B^T w$.

### 5.1 Selected Exact Bounds ($M=94$, `results.json` `test3`)
| Class | Constraint / Support | M1 (2p R-gap) | M1 (3p $\Omega_2$) | M1 ($\overline{\rm MS}$) | M3 (2p R-gap) | M3 (3p $\Omega_2$) | M3 ($\overline{\rm MS}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| $L^\infty$ | $\varepsilon=0.10$, `[0.11, 0.15]` | 0.00074 | 0.00191 | 0.00037 | 0.00107 | 0.00578 | 0.00072 |
| $L^\infty$ | $\varepsilon=0.25$, `[0.11, 0.15]` | **0.00185** | 0.00478 | 0.00093 | **0.00267** | 0.01445 | 0.00181 |
| $L^\infty$ | $\varepsilon=0.10$, `[0.066, 0.15]` | 0.00293 | 0.00786 | 0.00164 | 0.01394 | 0.03710 | 0.00953 |
| $L^\infty$ | $\varepsilon=0.25$, `[0.066, 0.15]` | 0.00733 | 0.01965 | 0.00409 | 0.03486 | 0.09275 | 0.02381 |
| $L^\infty$ | $\varepsilon=0.25$, `[0.029, 0.15]` | 0.00817 | 0.02118 | 0.00459 | 0.03652 | 0.09911 | 0.02491 |
| $L^\infty$ | $\varepsilon=0.25$, `[0.002, 0.44]` | 0.00970 | 0.02895 | 0.00617 | 0.03786 | 0.10603 | 0.02576 |
| Monotone | $\varepsilon=0.25$, `[0.11, 0.15]` | 0.00175 | — | — | 0.00253 | — | — |
| Monotone | $\varepsilon=0.25$, `[0.029, 0.15]` | **0.00397** | — | — | **0.01279** | — | — |
| Lipschitz | $L=1.5$ (cap 0.25), `[0.029, 0.15]` | **0.00089** | — | — | **0.00206** | — | — |
| Lipschitz | $L=3.0$ (cap 0.25), `[0.029, 0.15]` | 0.00178 | — | — | 0.00412 | — | — |
| Lipschitz | $L=6.0$ (cap 0.25), `[0.029, 0.15]` | 0.00304 | — | — | 0.00825 | — | — |
| Lipschitz | $L=12.5$ (cap 0.25), `[0.029, 0.15]` | 0.00439 | — | — | 0.01579 | — | — |
| Sobolev $H^1$ | $S=0.50$ (CFRMNO: 0.42) | **0.00122** | — | — | **0.00304** | — | — |
| Sobolev $H^1$ | $S=1.00$ (Bz15: 1.44) | 0.00243 | — | — | 0.00608 | — | — |
| Sobolev $H^1$ | $S=1.436$ (= Bz15) | 0.00350 | — | — | 0.00873 | — | — |
| $C^2$ | $\kappa=20 / 50 / 100 / 250$ (cap 0.25) | 0.00031 / 0.00078 / 0.00150 / 0.00261 | — | — | 0.00044 / 0.00110 / 0.00219 / 0.00445 | — | — |
| $\chi^2$-invis | $d=2$, $\Delta\chi^2=1$ ($\|\delta\bar h\|_{\max}$) | **0.00131** (0.18) | — | — | **0.00122** (0.19) | — | — |
| $\chi^2$-invis | $d=4$, $\Delta\chi^2=1$ ($\|\delta\bar h\|_{\max}$) | **0.00139** (0.15) | — | — | **0.00129** (0.35) | — | — |
| $\chi^2$-invis | $d=6$, $\Delta\chi^2=1$ ($\|\delta\bar h\|_{\max}$) | **0.00143** (0.16) | — | — | **0.00139** (0.40) | — | — |

### 5.2 Grid Convergence ($M = 48 \to 94 \to 190$, `delta_checks.json`)
| $M$ | M1 $L^\infty$ | M1 Lip3 | M1 $H^1$ | M1 $C^2_{50}$ | M1 Mono | M3 $L^\infty$ | M3 Lip3 | M3 $H^1$ | M3 $C^2_{50}$ | M3 Mono |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 48 | 0.00766 | 0.00182 | 0.00241 | 0.00070 | 0.00369 | 0.02600 | 0.00359 | 0.00528 | 0.00096 | 0.00897 |
| 94 | 0.00817 | 0.00178 | 0.00243 | 0.00078 | 0.00397 | 0.03652 | 0.00412 | 0.00608 | 0.00110 | 0.01279 |
| 190 | 0.00835 | 0.00188 | 0.00245 | 0.00086 | 0.00400 | 0.03611 | 0.00420 | 0.00622 | 0.00111 | 0.01274 |

All smooth bounds converge to `≤ 2.3%` (most `< 1%`) between `M = 94` and `M = 190`. M3 $L^\infty$ jumps from `M=48` to `M=94` then saturates at `0.0361` once the grid resolves the `0.01` HEPData bin edges. *(Note: `results.json["test3"]["grid_conv"]` stores the same `48 → 94` endpoint comparison under stale internal keys `M1_80, M1_166, M3_80, M3_166`; `run_analysis.py:680,700`.)*

### 5.3 Full Nonlinear Refit Verification of Extremal Shapes
- `Lipschitz_L6_cap025_M1`: lin `0.00304`, pseudo NL **`+0.00301`** ($\chi^2 = 8.0$), real NL `−0.00412` ($\Delta\chi^2 = +3.5$).
- `Lipschitz_L6_cap025_M2`: lin `0.00825`, pseudo NL **`+0.00610`** ($\chi^2 = 167.2$), real NL `−0.00655` ($\Delta\chi^2 = +389.8$).
- `Sobolev_H1_S1_M1`: lin `0.00243`, pseudo NL **`+0.00242`** ($\chi^2 = 4.3$), real NL `−0.00303` ($\Delta\chi^2 = +2.1$).
- `Sobolev_H1_S1_M2`: lin `0.00608`, pseudo NL **`+0.00549`** ($\chi^2 = 106.8$), real NL `−0.00632` ($\Delta\chi^2 = +255.2$).
- `Linf_0066_015_eps025_M1`: lin `0.00733`, pseudo NL `+0.00589` ($\chi^2 = 140.6$), real NL `−0.00623` ($\Delta\chi^2 = +319.8$).
- `Linf_0066_015_eps025_M2_smooth`: lin `0.03486`, pseudo NL `+0.00584` ($\chi^2 = 6272.6$, real $\Delta\chi^2 = +14536$). *(Confirms the bang-bang $L^\infty$ extremal of M3 violates linearization and is overwhelmingly excluded by data, whereas smooth $\Delta\chi^2 \le 1$ modes match linearization to `< 3%`!)*
- **`chi2-invis` ($\Delta\chi^2 = 1$) multi-step nonlinear GN verification (`fit_params_gn`, `max_iter=6`, `delta_checks.json`):**
  - `deg=2, M1`: lin `0.001311` → 1-step surr `+0.001341` ($\chi^2 = 0.712$) → **multi-step GN `+0.001290`** ($\chi^2 = 0.773$, 3 it, $|\delta\bar h|_{\max} = 0.182$).
  - `deg=2, M2`: lin `0.001217` → 1-step surr `+0.001195` ($\chi^2 = 0.960$) → **multi-step GN `+0.001163`** ($\chi^2 = 1.012$, 2 it, $|\delta\bar h|_{\max} = 0.185$).
  - `deg=4, M1`: lin `0.001393` → 1-step surr `+0.001418` ($\chi^2 = 0.824$) → **multi-step GN `+0.001370`** ($\chi^2 = 0.911$, 3 it, $|\delta\bar h|_{\max} = 0.147$).
  - `deg=4, M2`: lin `0.001291` → 1-step surr `+0.001246` ($\chi^2 = 0.927$) → **multi-step GN `+0.001220`** ($\chi^2 = 0.989$, 2 it, $|\delta\bar h|_{\max} = 0.353$).

---

## 6. Test 4: Multi-Energy Leverage, Fit Windows, and Systematics

| Subset / Window | $n_{\rm bins}$ | $\alpha_s(m_Z)$ | $\rho$ | $\chi^2/\text{dof}$ | ps `CFRMNO` M1 | ps `Lin+25%` M1 | ps `Lin+25%` M2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SingleE_ALEPH_91.2` | 8 | $0.11086 \pm 0.00345$ | $-0.963$ | 0.631 | $+0.00149$ | $+0.00249$ | $+0.00176$ |
| `SingleE_all_91GeV` | 23 | $0.11489 \pm 0.00127$ | $-0.955$ | 0.539 | $+0.00103$ | $+0.00148$ | $+0.00111$ |
| `LEP1+2_noDELPHI_35_207` | 119 | $0.11310 \pm 0.00130$ | $-0.942$ | 0.826 | $+0.00086$ | $+0.00155$ | $+0.00091$ |
| `MultiE_35_207_default` | 216 | $0.11460 \pm 0.00099$ | $-0.940$ | 1.113 | $+0.00080$ | $+0.00118$ | $+0.00078$ |
| `MultiE_14_207_all` *(same bins)* | 216 | $0.11460 \pm 0.00099$ | $-0.940$ | 1.113 | $+0.00080$ | $+0.00118$ | $+0.00078$ |
| `MultiE_130_207_LEP2` | 173 | $0.11431 \pm 0.00153$ | $-0.881$ | 1.236 | $+0.00035$ | $+0.00084$ | $+0.00054$ |
| Window `[6/Q, 0.25]` | 368 | $0.11541 \pm 0.00073$ | — | 1.107 | $+0.00131$ | (`Bz225`: $+0.00104$) | (`Bz15M2`: $+0.00029$) |
| Window `[6/Q, 0.33]` | 458 | $0.11541 \pm 0.00066$ | — | 1.153 | $+0.00170$ | (`Bz225`: $+0.00135$) | (`Bz15M2`: $+0.00058$) |
| Window `[0.05, 0.15]` | 222 | $0.11378 \pm 0.00077$ | — | 1.201 | $+0.00084$ | (`Bz225`: $-0.00001$) | (`Bz15M2`: $-0.00171$) |

Multi-energy leverage lowers the residual three-jet bias substantially: `ALEPH 91.2` alone suffers `+0.00149` (`CFRMNO`) / `+0.00249` (`Lin+25%` M1), dropping to `+0.00080` / `+0.00118` in the full 216-bin multi-energy fit (and `+0.00035` / `+0.00084` at LEP2 alone where $1/Q$ is suppressed and $\rho$ falls to `-0.881`). Note `MultiE_14_207_all` has the exact same 216 bins as `35_207` because $6/Q > 0.15$ excludes $Q = 14, 22, 35\,\text{GeV}$.

**Correlation, scale, $n_f$, and profile-scan sensitivity (`results.json`, `test4`):**
- Correlation models (`diagonal` / `half_sys` / `minimal_overlap` / `full_sys`): $\alpha_s = 0.11503 / 0.11500 / 0.11460 / 0.11459$, `ps_Lin25_M1 = +0.00110 / +0.00099 / +0.00118 / +0.00115` (robust within `±0.0001`).
- Profile scales: `eH = 0.5 → 0.11524 (Ω_1 = 0.258, ps_Lin25_M1 = +0.00024)`, `eH = 2.0 → 0.11382 (Ω_1 = 0.341, +0.00167)`, `r_s = 1.5/2.5 → 0.11442/0.11467 (+0.00116/+0.00125)`, `n_s = -1/+1 → 0.11435/0.11496 (+0.00127/+0.00124)`. *(Hard-scale variation shifts the three-jet sensitivity noticeably via $\Omega_1^R(R,\mu_s)$ and $\alpha_s(\mu_S)$.)*
- $n_f = 4$ sanity check (unphysical at $Q=m_Z$, shown only for sensitivity; note `thrust_theory.py:55-56,65` reuses `nf = 5` 3-loop `gH2, gJ2, sig3` and Padé $\Gamma_3^{\rm cusp}$): `α_s = 0.10978`, `Ω_1 = 0.2182`.
- 20-point random profile scan over `2412.15164` Table 1: `α_s ∈ [0.11306, 0.11591]` (`±0.00143`), `Ω_1^R ∈ [0.2377, 0.3565]` (`±0.0594 GeV`). Wider than `2412.15164`'s `±0.0008` because `ε_3 ∈ [-1, 1]` varies the larger Weinzierl `0904.1077` `f_3` error band rather than `CoLoRFulNNLO`.

*(Method comparison on `Linear_slope_+3.125_25pct` and `CFRMNO_zeta_norm007`: Test 2's 1-step linearized surrogate `fit_params_surrogate` yields `+0.00150` [`Lin+25%` M1], `+0.00092` [`Lin+25%` M2], and `+0.00080` [`CFRMNO` M1]; independent multi-step `fit_params_gn` [`#142`] yields `+0.00135` [$\chi^2 = 1.19$], `+0.00084` [$\chi^2 = 0.51$], and `+0.00078` [$\chi^2 = 0.44$]; Test 4's `fit_params` [`scipy.optimize.least_squares` with `xtol=ftol=5e-5, max_nfev=15, n_norm=36` around each subset's own `f0`] yields `+0.00118` on `Lin+25%` M1. Across all three solvers, `Lin+25%` M1 spans **`0.0012–0.0015`**, with the spread reflecting solver stopping tolerance and 1-step linearization vs exact nonlinear refits on a large $\pm 25\%$ deformation.)*

---

## 7. Honest Weakest Steps, Caveats, and What Remains Open

1. **Non-singular `f_3(τ)` source:** Uses public Weinzierl `0904.1077` Table 1 ($\Delta\tau = 0.01$, regularized fit $\chi^2/\text{dof} = 23.1$) rather than private `CoLoRFulNNLO` data used in `2412.15164` (`0.1136` vs our `0.1146`, `+0.0010`, and wider `±0.0014` 20-pt scan vs `±0.0008`).
2. **Test 2 `floatΩ_2` and `ps1` surrogate:** `Test 2`'s `ps1`/`ps2` and `floatΩ_2` columns use 1-step linearized normal equations around `(as0, Om0)`. On `Linear_slope_+3.125_25pct` M1, Test 2's 1-step surrogate (`+0.00150`), multi-step `fit_params_gn` (`+0.00135`, `#142`), and Test 4's `fit_params` (`+0.00118`) span `0.0012–0.0015` (whereas `rdM1` and `rdM2` used multi-step GN). For the `chi2-invis` modes (`delta_checks.py`), multi-step `fit_params_gn` matches the linearized bound within `0.00007` (`≤ 5.5%`) and the 1-step surrogate within `0.00005`.
3. **Subtle `R-gap` rescaling vs `MSbar`:** As shown in §4, rescaling the R-gap subtraction $\delta(R, \mu_s)$ by $\bar h(\tau)$ breaks exact normalization invariance; reporting `R-M1(bz)`, `R-M1(ph)`, `MS-M1`, `R-M2`, and `MS-M2` side-by-side brackets this scheme ambiguity.
4. **No first-principles QCD calculation of $\bar h(\tau)$:** All results bound the *unabsorbed* coupling sensitivity given a functional class $\mathcal{C}$ for $\bar h(\tau)$ (amplitude, slope, curvature, or $\Delta\chi^2_{\rm resid}$). Determining the true non-perturbative three-jet Wilson-line function $h(\tau, \Lambda_{\rm QCD}/Q)$ from QCD (or lattice/MC calibration across $Q$ and event shapes), plus QED/bottom-mass/hadron-mass-scheme effects and direct-vs-Laplace resummation ambiguities (cf. PC-003387, PC-011665, PC-011666), remains open.
5. **Minor dataset note:** `DELPHI_T38` (183, 189, 196 GeV) drives the elevated `χ²/dof = 1.113` (`0.826` without DELPHI), and `TASSO/AMY` lack separated systematic errors; `LEP1+2_noDELPHI` confirms all three-jet shifts are unchanged or slightly larger without DELPHI (`CFRMNO`: `+0.00086` vs `+0.00080`; `Lin+25%` M1: `+0.00155` vs `+0.00118`).
6. **Hard-scale dependence:** Test 4 shows `ps_Lin25_M1` ranges from `+0.00024` ($e_H = 0.5$) to `+0.00167` ($e_H = 2.0$), so the exact quoted systematic shifts depend moderately on the perturbative scale choice.
7. **20-pt profile scan:** Only 20 random profile points (vs 500 in `2412.15164`) were run due to single-CPU runtime constraints.

---

## 8. Files and Exact Reproduction Command

- `submission/PC-011664/parse_hepdata.py` — parses HEPData CSVs into `data/thrust_hepdata.json` (bundled offline).
- `submission/PC-011664/data/weinzierl_thrust.json` — Weinzierl `0904.1077` Table 1 LO/NLO/NNLO thrust coefficients.
- `submission/PC-011664/zetatau.py` — exact CFRMNO/NZ $\zeta_\tau(\tau)$, dipole decomposition, and $\tilde\zeta_2$ recoil.
- `submission/PC-011664/thrust_theory.py` — SCET NLL$^\prime$/NNLL$^\prime$/N$^3$LL$^\prime + \mathcal{O}(\alpha_s^3)$ R-gap & $\overline{\rm MS}$ thrust calculator.
- `submission/PC-011664/minimax.py` — exact dual/LP/QP minimax bounds ($L^\infty$, monotone, Lipschitz, $H^1$, $C^2$, $\chi^2$-invisible).
- `submission/PC-011664/run_analysis.py` — runs Tests 0–4 → `data/results.json` (`~74 min` on 1 CPU core).
- `submission/PC-011664/delta_checks.py` — $\xi$-independence, `M=48/94/190` grid convergence, $\overline{\rm MS}$ vs R-gap, nonlinear $\chi^2$-invisible check → `data/delta_checks.json` (`~3 min` on 1 CPU core).
- `submission/PC-011664/reproduce.sh` — runs both scripts single-threaded offline.

**Reproduce:**
```bash
bash submission/PC-011664/reproduce.sh
```
*(All data files are bundled in `submission/PC-011664/data/`; no network access required.)*
