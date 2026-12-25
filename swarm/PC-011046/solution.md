# PC-011046: Complete First-Post-Adiabatic (1PA) Phase for Nonspinning Quasicircular Small-Mass-Ratio Inspirals

**Verdict target:** `partial` (authoritative quantitative breakdown, exact symbolic proofs/identities, verified literature corrections, empirical resolution of the 4PN pseudo-Schott term against second-order self-force binding-energy data, and converged 1PA dephasing error budget across $q \in [10, 10^6]$; full nonperturbative strong-field second-order horizon flux $F_2^{\mathcal{H}}$ and all-orders Bondi-minus-first-law binding energy $E_2 - E_2^{\mathrm{FL}}$ including memory distortion remain open in the literature through December 2026).

---

## 1. Literature Status & Triage (Through December 2026)

We opened and inspected the primary sources and recent follow-ups directly from arXiv and the Black Hole Perturbation Toolkit (BHPToolkit):

- **Wardell et al. (2023)**, *Phys. Rev. Lett.* **130**, 241402 [`arXiv:2112.12265`]: introduced `1PAT1`, keeping only the first-order horizon flux $F_1^{\mathcal{H}}$ in the balance law, using the first-law binding energy $E_2^{\mathrm{FL}}$ (approximation **i**), dropping evolving primary mass/spin $\delta m_1, \delta\chi_1$ at 1PA (approximation **ii**), and omitting the second-order horizon flux $F_2^{\mathcal{H}}$ (approximation **iii**).
- **Albertini et al. (2022)**, *Phys. Rev. D* **106**, 084061 [`arXiv:2208.01049`]: estimated the impact of (i)–(iii) against `TEOBResumS` using `Q_\omega = \omega^2/\dot{\omega}`. (We identify two quantitative errors in its horizon-flux discussion and a sign discrepancy in Fig. 1; see Sections 2 and 4.)
- **Mathews et al. (2026)**, *Phys. Rev. D* **113**, 064034 [`arXiv:2510.16113`, v2 Apr 2026]: **resolved (ii)** via `1PAT1e-a` / `1PAT1e-chi` / `1PAT1R`, incorporating $\delta m_1(t)$ and $\delta\chi_1(t)$ at 1PA; explicitly states (Sec. IV.C, p. 16) that (i) $E_2$ vs. $E_2^{\mathrm{FL}}$, (iii) $F_2^{\mathcal{H}}$, and gravitational-wave memory distortion remain omitted.
- **Trestini (2025)**, *Phys. Rev. D* **112**, 024076 [`arXiv:2504.13245`]: derived the 4PN hereditary pseudo-Schott term $E_{\mathrm{diss}}^{\mathrm{circ}}(y; b_0)$ distinguishing the Bondi binding energy from the conservative (first-law) energy on circular orbits, and explicitly left the numerical comparison against Pound et al. (2020) [`arXiv:1908.07419`] to future work.
- **Lewis, Kakehi, Pound & Tanaka (2026)**, *Phys. Rev. D* **113**, 064046 [`arXiv:2507.08081`]: proved $E_{\mathrm{FL}}$ is the on-shell local Hamiltonian energy in the conservative sector and reiterated that it differs from the Bondi mass by a Schott term (citing Grant, Le Tiec & Pound, *in preparation*).
- **Warburton et al. (2024, v3 Sep 2026)**, *Phys. Rev. D* **113**, 084050 [`arXiv:2407.00366`]: compared 4.5PN and 2SF fluxes to infinity (noting in Footnote 4 a small error in the original `2107.01298` data; erratum in preparation) and derived the exact waveform-frequency conversion $x = y[1 + \frac{2\nu}{3 y^{3/2}}\omega_{22}^{(1)}]$.
- **Leather et al. (Sep 2026)**, [`arXiv:2609.08995`]: completed the first second-order Teukolsky flux computation for nonspinning quasicircular Schwarzschild binaries ($\lesssim 3\times 10^{-3}$ relative agreement with Lorenz gauge for $\ell=2$). **Footnote 1 (p. 5) explicitly confirms that subleading horizon fluxes, memory distortion, and Schott terms in the binding energy remain uncomputed as of September 2026.**
- Additional arXiv searches through December 2026 (including `2610.*`–`2612.*`, e.g. `2611.03888`, `2611.03870`, `2612.38792`, plus Trestini, Nasipak & Pound Jan 2026 [`arXiv:2601.05223`, *Constants of motion in gravitational self-force theory*] and Seraj Aug 2026 [`arXiv:2608.10093`, *Horizon flux-balance laws in the multiscale perturbation*]) confirm **no published 2SF horizon flux $F_2^{\mathcal{H}}$ and no published Grant–Le Tiec–Pound manuscript**.

All numerical calculations use **genuine public BHPToolkit self-force data** copied into `data/` (SHA-256 recorded in `results/dephasing_results.json`): `Flux_Edot.dat` (10,000 rows, $r \in [6, 10^4]M$), WaSABI `1PAT1`/`1PAT1ea` tables (`1SFCircShwarzDotEInf.m`, `1SFCircShwarzDotEHorizon.m`, `2SFCircShwarzDotEInf.m`, `1SFCircShwarzRedshfit.m`, `Slow_chi1_2SFCircShwarzDotEInf.m`, `Slow_chi1_2SFCircShwarzDotEHorizon.m`), `SecondOrderEbindingEnergy.dat` (Pound et al. 2020 [`1908.07419`]), `Redshift_and_spin_invariants.dat` (Dolan et al. 2015 [`1406.4890`]), and `Horizon_PN_22p5.m` (Fujita 2015 [`1412.5689`], `SeriesData[y,0,{...},18,55,2]`: 37 terms $y^9\ldots y^{27}$, 4.0PN to 22.0PN total / 18.0PN rel with $\mathcal{O}(y^{55/2})$ remainder).

**Conventions:** $G = c = 1$, $m_1 \ge m_2$, $M = m_1 + m_2$, $q = m_1/m_2 = 1/\epsilon$, $\nu = m_1 m_2/M^2 = q/(1+q)^2$, $X_i = m_i/M$, orbital-frequency parameter $y = (m_1\Omega)^{2/3}$ (or $x_{\mathrm{orb}} = (M\Omega)^{2/3}$ in $\nu$-expansion at fixed $M$), and waveform-frequency parameter $x = (M\Omega_{22}/2)^{2/3}$. Phase shifts are reported as **$\Delta\Phi_{22} = 2\Delta\Phi_{\mathrm{orb}} \equiv \Phi_{22}^{\mathrm{mod}} - \Phi_{22}^{\mathrm{1PAT1}}$** (positive when the modification slows the inspiral).

---

## 2. Part (iii): Second-Order Horizon Energy Flux $F_2^{\mathcal{H}}$

### 2.1 Exact PN Derivation Through 1.5PN Relative (5.5PN Overall) and Literature Audit

From three independent published derivations—verified symbolically in `analyze_symbolic.py`:
1. **Taylor & Poisson (2008)** [`arXiv:0806.3052`], Eq. (9.4) in harmonic radius $r$ and local primary rest-frame time $\bar{t}$:
   $$\frac{dm_1}{d\bar{t}} = \frac{32}{5}\nu^2 X_1^4 \left(\frac{M}{r}\right)^9 \left[1 - (5 + 2\nu + X_2^2)\frac{M}{r} + \mathcal{O}\!\left(\frac{M^2}{r^2}\right)\right].$$
   Using $M/r = x[1 + (1 - \nu/3)x + \mathcal{O}(x^2)]$ and converting to barycentric time $t$ via $d\bar{t}/dt = z_1 = 1 - \frac{1}{2}(2X_1 + 3X_2)X_2 x + \mathcal{O}(x^2) = 1 - \nu x - \frac{3}{2}\nu^2 x + \mathcal{O}(\nu^3)$ (Eq. 7.37):
   $$F_{\mathcal{H},1}^{\mathrm{bary}}(x;\nu) = \frac{32}{5}\nu^2 x^9 \left\{ \left[1 + 4x + 0\cdot x^{3/2}\right] - \nu\left[4 + 22x + 0\cdot x^{3/2}\right] + \nu^2\left[2 + \frac{59}{2}x\right] + \mathcal{O}(\nu^3, x^2) \right\}.$$
2. **Chatziioannou, Poisson & Yunes (2016)** [`arXiv:1608.02899`], Eqs. (40)–(45) evaluated at $\chi = \chi_{\mathrm{ext}} = 0$, $\sigma = 1$: reproduces $F_{\mathcal{H},1}^{\mathrm{bary}}(x;\nu)$ **identically** through $\mathcal{O}(\nu^2 x)$ and $\mathcal{O}(x^{3/2})$. Crucially, the 1.5PN discrepancy noted in CPY16 vanishes identically for nonspinning binaries because every $v^3 = x^{3/2}$ term in Eqs. (40), (41), and (45) is proportional to spin ($\chi$ or $\chi_{\mathrm{ext}}$), matching `Horizon_PN_22p5.m` (which has zero $y^{9.5}$ and $y^{10.5}$ terms).
3. **Nagar & Akcay (2012)** [`arXiv:1112.2840`], Eqs. (13)–(14): summing the $(2,2)$ and $(2,1)$ horizon fluxes yields
   $$F_{22}^{\mathcal{H}} + F_{21}^{\mathcal{H}} = \frac{32}{5}\nu^2 x^9 \left\{ \left[1 + 4x\right] - \nu\left[4 + 21x\right] + \nu^2\left[2 + 27x\right] + \mathcal{O}(\nu^3, x^2) \right\},$$
   which matches TP08 in **local time $\bar{t}$** identically and differs from the barycentric rate $dm_1/dt$ by exactly the primary redshift factor $z_1 = 1 - \nu x - \frac{3}{2}\nu^2 x$ (giving $-\nu x + \frac{5}{2}\nu^2 x$ at $\mathcal{O}(x)$).

Converting $F_{\mathcal{H},1}^{\mathrm{bary}}(x;\nu)$ to the fixed-$(m_1, \Omega)$ $\epsilon$-expansion $F_{\mathcal{H}} = \epsilon^2 F_1^{\mathcal{H}}(y) + \epsilon^3 F_2^{\mathcal{H}}(y) + \mathcal{O}(\epsilon^4)$ gives:
$$F_1^{\mathcal{H}}(y) = \frac{32}{5}y^9\left[1 + 4y + \mathcal{O}(y^2)\right], \qquad F_2^{\mathcal{H}}(y) = \frac{32}{5}y^9\left[-2 - \frac{34}{3}y + 0\cdot y^{3/2} + \mathcal{O}(y^2)\right].$$
The ratio in the fixed-$M\Omega$ $\nu$-expansion is $F_{\mathcal{H},1}^{(2)}/F_{\mathcal{H},1}^{(1)} = -4 - 6x + \mathcal{O}(x^2)$ (barycentric) and $-4 - 5x + \mathcal{O}(x^2)$ (local). Secondary BH absorption enters at $\mathcal{O}(X_2^4\nu^2) = \mathcal{O}(\nu^6)$ (4PA), and induced primary-spin horizon absorption enters via $\delta\chi_1 \sim \nu x^{7/2}$ times $F_{\mathcal{H}}^{(\delta\chi_1)} \sim x^{15/2}$ at $\mathcal{O}(\nu^2 x^{11})$ (6PN, already captured in `1PAT1ea`).

> **Audit finding in Albertini et al. (2022) [`arXiv:2208.01049`], p. 8:**
> 1. Eq. (31) writes $F_{\mathcal{H}} = \frac{32}{5}\nu^2 x^9 \{[1 - 5x] - 2\nu[2 - 9x]\}$. Symbolic expansion confirms this equals Taylor & Poisson (2008) Eq. (9.4) with harmonic $M/r$ **replaced directly by $x = (M\Omega)^{2/3}$**, omitting both $M/r = x[1 + (1-\nu/3)x]$ and $d\bar{t}/dt = z_1$. At $x = 1/6$ ($r = 6M$), this gives $F_{\mathcal{H}}^{(1)}/F_{\mathcal{H}}^{\mathrm{N}} = 1/6$ (vs. exact 1PN $+5/3$, exact 1SF $4.8325$) and $F_{\mathcal{H}}^{(2)}/F_{\mathcal{H}}^{\mathrm{N}} = -1$ (vs. exact 1PN $-23/3 = -7.667$), underestimating the $F_2^{\mathcal{H}}$ dephasing by $2.5\times$ (vs. 1PN) to $3.6\times$ (vs. calibrated EOB).
> 2. p. 8 left column states $F_{\mathcal{H}}^{(1)}/F_\infty^{(1)} \approx 3.3\times 10^{-4}$ at the LSO ($r = 6M$). Exact `Flux_Edot.dat` gives $3.0689\times 10^{-6} / 9.3727\times 10^{-4} = \mathbf{3.274\times 10^{-3}}$ (a factor of $10\times$ larger).
> 3. By contrast, p. 8's estimates $\nu\delta m_1 \approx 1.2\times 10^{-5}\nu M$ and $\delta s_1 \approx 2.7\times 10^{-4}\nu M^2$ match our exact integration from $r_0 = 100M \to 6.001M$ ($\delta m_1 = 1.1554\times 10^{-5}$, $\delta s_1 = 2.7049\times 10^{-4}$).

### 2.2 Strong-Field Amplification, EOB Factorization, and Horizon-Flux Models

Evaluating Fujita (2015) [`1412.5689`] (`Horizon_PN_22p5.m`, 50-digit `mpmath`) against exact `Flux_Edot.dat` reveals large positive strong-field amplification at $r = 6M$:

| rel. PN (total) | $r=6M$ ($F_1^{\mathcal{H}}/F_N^{\mathcal{H}}$) | rel. err | $r=8M$ | rel. err | $r=10M$ | rel. err | $r=20M$ | rel. err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 (4.0) | 1.0000 | $7.93\times 10^{-1}$ | 1.0000 | $6.19\times 10^{-1}$ | 1.0000 | $4.92\times 10^{-1}$ | 1.0000 | $2.27\times 10^{-1}$ |
| 1.0 (5.0) | 1.6667 | $6.55\times 10^{-1}$ | 1.5000 | $4.28\times 10^{-1}$ | 1.4000 | $2.88\times 10^{-1}$ | 1.2000 | $7.22\times 10^{-2}$ |
| 2.0 (6.0) | 2.3492 | $5.14\times 10^{-1}$ | 1.8839 | $2.82\times 10^{-1}$ | 1.6457 | $1.64\times 10^{-1}$ | 1.2614 | $2.47\times 10^{-2}$ |
| 3.0 (7.0) | 3.2104 | $3.36\times 10^{-1}$ | 2.2564 | $1.40\times 10^{-1}$ | 1.8401 | $6.47\times 10^{-2}$ | 1.2871 | $4.79\times 10^{-3}$ |
| 6.0 (10.0) | 4.4046 | $8.85\times 10^{-2}$ | 2.5760 | $1.79\times 10^{-2}$ | 1.9583 | $4.62\times 10^{-3}$ | 1.2933 | $5.26\times 10^{-5}$ |
| 10.0 (14.0) | 4.7903 | $8.73\times 10^{-3}$ | 2.6213 | $6.06\times 10^{-4}$ | 1.9673 | $6.78\times 10^{-5}$ | 1.2933 | $7.12\times 10^{-7}$ |
| 14.0 (18.0) | 4.8306 | $3.87\times 10^{-4}$ | 2.6229 | $7.03\times 10^{-6}$ | 1.9674 | $1.07\times 10^{-6}$ | 1.2933 | $6.61\times 10^{-7}$ |
| 18.0 (22.0) | 4.8320 | $1.02\times 10^{-4}$ | 2.6229 | $1.55\times 10^{-6}$ | 1.9674 | $8.81\times 10^{-7}$ | 1.2933 | $6.61\times 10^{-7}$ |
| **Exact `Flux_Edot.dat`** | **4.8325** | — | **2.6229** | — | **1.9674** | — | **1.2933** | — |

*(Note: `Horizon_PN_22p5.m` terminates at $y^{27}$ with $\mathcal{O}(y^{55/2})$ remainder; the $6.61\times 10^{-7}$ floor at $r=20M$ is from the log-log cubic-spline interpolation of `Flux_Edot.dat`, not a PN truncation residual.)*

At $r = 6M$, 1PN captures only $34.5\%$ of the exact 1SF horizon flux, and raw Nagar & Akcay (2012) factorized EOB (`NA12_raw`, Eqs. 35–36 with 3PN Padé-(1,3) potential $A(u;\nu)$) gives $F_1^{\mathcal{H}}/F_N^{\mathcal{H}} = 1.9801$ ($-59.0\%$ relative error). We therefore build a **1SF-exact-calibrated EOB model** (`EOB_NA12_cal_bary`) that sets $\rho_{22}^{\mathcal{H}}(x;\nu) = \rho_{22}^{\mathcal{H},\mathrm{exact}}(x;0) + [\frac{4 - 21\nu + 27\nu^2 - 8\nu^3}{4(1-4\nu+2\nu^2)} - 1]x$, retains the exact 3PN EOB $\hat{H}_{\mathrm{eff}}(x;\nu)$ and $\hat{j}(x;\nu)$ light-ring shift, multiplies by $X_1^4$ and $z_1$, and differentiates at $\nu = 0$ (FD step convergence: $h = 10^{-4}, 10^{-5}, 10^{-6}$ agree to $1.1\times 10^{-4}$ relative at $r = 6M$). At $r = 6M$, `EOB_NA12_cal_bary` yields $F_2^{\mathcal{H}}/F_N^{\mathcal{H}} = -23.04$ ($F_2^{\mathcal{H}}/F_1^{\mathcal{H}} = -4.768$); at $r = 10M$, $-8.854$ ($-4.500$).

### 2.3 Exact Asymptotic $\mathcal{O}(\nu^0)$ GW22 Dephasing for $F_2^{\mathcal{H}}$

| $F_2^{\mathcal{H}}$ model | $r=10\to 6.25M$ | $r=20\to 6.05M$ | $r=30\to 6.25M$ | $r=30\to 6.05M$ | $r=30\to 6.002M$ |
|---|---:|---:|---:|---:|---:|
| *[ref] 0PA $F_1^{\mathcal{H}}$ ($\nu\Delta\Phi_{22}$)* | $-0.003790$ | $-0.006881$ | $-0.007481$ | $-0.007559$ | $-0.007563$ |
| `Alb22_Eq31_audit` (broken) | $+0.002538$ | — | $+0.009371$ | $+0.009389$ | — |
| `PN_0PN` ($-4$) | $+0.005709$ | $+0.013398$ | $+0.015532$ | $+0.015601$ | $+0.015604$ |
| `PN_1PN_local` ($-4-21x$) | $+0.009409$ | — | $+0.022720$ | $+0.022848$ | — |
| **`PN_1PN_bary` ($-4-22x$, exact 1.5PN rel)** | **$+0.009585$** | **$+0.020483$** | **$+0.023062$** | **$+0.023194$** | **$+0.023200$** |
| `EOB_NA12_raw_bary` | $+0.010849$ | — | $+0.024885$ | $+0.025048$ | — |
| `Mult_1SF_m4` ($-4 F_1^{\mathcal{H}}$) | $+0.015158$ | $+0.027524$ | $+0.029924$ | $+0.030235$ | $+0.030250$ |
| **`EOB_NA12_cal_bary` (preferred strong-field)** | **$+0.017463$** | **$+0.031088$** | **$+0.033588$** | **$+0.033957$** | **$+0.033975$** |
| `Mult_1PNratio` ($-(4+6x)F_1^{\mathcal{H}}$) | $+0.018038$ | — | $+0.034365$ | $+0.034751$ | — |
| `Env_cal_plus50x2` / `minus50x2` | $[+0.0164,+0.0186]$ | — | $[+0.0319,+0.0353]$ | $[+0.0322,+0.0357]$ | — |
| `Env_m8_F1H` ($-8 F_1^{\mathcal{H}}$, stress test) | $+0.030316$ | $+0.055048$ | $+0.059849$ | $+0.060470$ | $+0.060500$ |

*Note on $r_0 \to \infty$:* For `r = 10000 -> 6.05M`, `PN_0PN` reaches $+0.018253$, `PN_1PN_bary` $+0.026139$, `Mult_1SF_m4` $+0.033140$, and `EOB_NA12_cal_bary` $+0.036947$ rad. The analytic remaining tail from $r_0 = 10^4M \to \infty$ is $\frac{5}{12}x_0^{3/2} = 4.17\times 10^{-7}$ rad (verified against `r=5000->10000`: exact $7.625\times 10^{-7}$ vs. analytic $7.618\times 10^{-7}$, rel. err $8.6\times 10^{-4}$). **Important caveat:** Because the genuine $\mathcal{O}(\nu x^{11})$ (2PN-relative) nonlinear horizon-perturbation coefficient is uncomputed, the envelope $[+0.023, +0.060]$ rad (for $r_0 = 30M \to 6.05M$, spanning exact 1.5PN-rel up to $-8 F_1^{\mathcal{H}}$) is a *conditioned model envelope*, not an unconditional theorem.

---

## 3. Part (ii): Evolving Primary Mass and Spin ($\delta m_1, \delta\chi_1$ at 1PA)

All algebraic expressions in Mathews et al. (2026) [`2510.16113`], Eqs. (108)–(109) and WaSABI `1PAT1ea.m` (`E_dm1`, `E_dchi1`, `F1ExtraTerm`, `F1deltaM`, `F1s1`) are verified symbolically with zero residual in `analyze_symbolic.py`. Note the PN scaling: $F_1^{\mathcal{H}} E_{(\delta m_1)} + L_1^{\mathcal{H}} E_{(\delta\chi_1)}$ enters at **5PN** relative to leading radiation reaction (`-5/3 y F1H/F0` — $1/3$ from $\delta m_1$ and $4/3$ from $\delta\chi_1$), while $\delta m_1 \sim y^5$ and $\delta\chi_1 \sim \nu y^{7/2}$ produce 5PN shifts $\delta m_1 F_1^{(\delta m_1)}$ and $\delta\chi_1 F_1^{(\delta\chi_1)}$.

Exact $\mathcal{O}(\nu^0)$ GW22 phase breakdown (nonspinning primary initially, $\chi_1(t_0)=0$):

| Interval | $\delta m_1(r_f)$ | $\delta\chi_1(r_f)/\nu$ | `F1ExtraTerm` | $\delta m_1 F_1^{(\delta m_1)}$ | $\delta\chi_1 F_1^{(\delta\chi_1)}$ | **Total (ii) $\Delta\Phi_{22}$** |
|---|---:|---:|---:|---:|---:|---:|
| $r=10\to 6.25M$ | $9.693\times 10^{-6}$ | $2.024\times 10^{-4}$ | $+0.001156$ | $-0.000077$ | $+0.000799$ | **$+0.001877$ rad** |
| $r=20\to 6.05M$ | — | — | — | — | — | (see finite-$q$: $+0.003294$) |
| $r=30\to 6.25M$ | $1.105\times 10^{-5}$ | $2.617\times 10^{-4}$ | $+0.001679$ | $-0.000173$ | $+0.001789$ | **$+0.003295$ rad** |
| $r=30\to 6.05M$ | $1.152\times 10^{-5}$ | $2.690\times 10^{-4}$ | $+0.001714$ | $-0.000182$ | $+0.001939$ | **$+0.003470$ rad** |

Notice that $\delta\chi_1 F_1^{(\delta\chi_1)}$ is **larger** than `F1ExtraTerm` over $r=30\to 6.05M$ ($+0.00194$ vs. $+0.00171$ rad), while $\delta m_1 F_1^{(\delta m_1)}$ is $10\times$ smaller and opposite in sign ($-0.00018$ rad). **Cross-check with Mathews et al. (2026) Fig. 3 ($q = 10$):** integrating the coupled `1PAT1ea` ODE from $r_0 = 14.0M \to 6.45M$ gives $t_f = 7012.7M$ (matching Fig. 3's $t/M \in [0, 7000]$ span), $\delta m_1 = 1.54\times 10^{-5}$, $\tilde{\chi}_1 = 2.74\times 10^{-5}$, and $\Delta\Phi_{22} = +0.00766$ rad (implying $|h_{22}\Delta\Phi_{22}| \approx 7\times 10^{-4}$, matching the $\sim 10^{-3}$ scaled-by-100 residual in Fig. 3). The induced-spin shift to the ISCO radius, $\Delta r_{\mathrm{ISCO}} = -4\sqrt{2/3}\,\tilde{\chi}_1$, is $-1.0\times 10^{-4}M$ at $q=10$ and $-1.0\times 10^{-7}M$ at $q=10^4$ (negligible). *Note:* `Slow_chi1` WaSABI data starts at $r = 6.1M$, so $r \in [6.05, 6.10]M$ uses smooth cubic extrapolation; the shift between $r_f = 6.25M$ and $6.05M$ is only $5\%$ ($+0.003295$ vs $+0.003470$ rad).

---

## 4. Part (i): First-Law Binding Energy $E_2^{\mathrm{FL}}$ vs. Second-Order Metric Binding Energy $E_2$

### 4.1 Exact 4PN Analytical Status and Slicing-Cancellation Identities

In `analyze_symbolic.py`, we verify symbolically using Trestini (2025) [`2504.13245`], Eqs. (5.7a), (6.5)–(6.6), and Warburton et al. (2024/2026) [`2407.00366`], Eqs. (21), (34)–(37):

1. **Exact 4PN difference ($E_2 \neq E_2^{\mathrm{FL}}$):** On circular orbits, the Bondi binding energy in terms of orbital frequency $y$ differs from the conservative / first-law energy $E_{\mathrm{FL}}(y) = E_{\mathrm{cons}}(y)$ by the hereditary pseudo-Schott term:
   $$\frac{E_{\mathrm{diss}}^{\mathrm{circ}}(y; b_0)}{\nu^2 M y^5} = -\frac{1}{2} S(y; b_0) = -\frac{64}{5}\ln\!\left(\frac{M}{b_0}\right) + \frac{96}{5}\ln y + \frac{64}{5}\gamma_E + \frac{128}{5}\ln 2 + \frac{16}{15}.$$
2. **Exact origin in the 1.5PN tail phase shift:** Writing $x = y[1 + \nu y^4 S(y; b_0)]$ matches Eq. (37) of `2407.00366` with $\arg h_{22} = +2M\omega_{22}[\ln(2b_0\omega_{22}/M) + \gamma_E - 11/12]$ **identically** (every rational, $\gamma_E$, $\ln 2$, $\ln y$, and $\ln(M/b_0)$ cancels to zero).
3. **Exact flux transformation:** $F_E^\infty(y; b_0) - F_E^\infty(x = y) = \frac{32}{5}\nu^3 y^9 \cdot 5 S(y; b_0)$, reproducing every coefficient difference between Trestini Eq. (7.1a) and Warburton et al. Eq. (21): $+128\ln(M/b_0)$, $-192\ln y$, $-128\gamma_E$, $-256\ln 2$, $-32/3$.
4. **Exact $b_0$-cancellation & waveform-frequency equivalence (through 4.5PN):**
   - $E_{\mathrm{bind}}(y(x); b_0) = E_{\mathrm{FL}}(x) + \mathcal{O}(\nu^2 x^6)$.
   - $dy/dt = -F_E(y; b_0)/(\partial_y E_{\mathrm{bind}}(y; b_0))$ is **strictly independent of $b_0$** at 4PN.
   - Pairing $E_{\mathrm{FL}}(x)$ with $F_E(x)$ reproduces the exact 4.5PN waveform phase $d\Phi_{22}/dx$ identically.
   - Conversely, pairing $E_{\mathrm{FL}}(y)$ with an orbital-frequency flux $F_E(y; b_0)$ **fails to cancel $b_0$** (residual $-128\nu y^4\ln(M/b_0)$ in $\dot{y}_{\mathrm{true}}/\dot{y}_{\mathrm{mixed}} - 1$, matching `analyze_symbolic.py`, or $+128\nu y^4\ln(M/b_0)$ in $\dot{y}_{\mathrm{mixed}}/\dot{y}_{\mathrm{true}} - 1$).

### 4.2 New Empirical Verification Against `SecondOrderEbindingEnergy.dat` (Pound et al. 2020)

Trestini (2025) explicitly left the numerical comparison against Pound et al. (2020) [`1908.07419`] to future work. Testing `SecondOrderEbindingEnergy.dat` directly:

1. **Exact boundary-condition term:** Across every radius $r \in \{6, 8, 10, 14, 20\}M$,
   $$E_{\mathrm{SF}}(y) - E_{\mathrm{SF}}^{\mathrm{cons}}(y) = -F_1^\infty(y) + 3 F_1^{\mathcal{H}}(y)$$
   holds with **relative error $< 10^{-5}$** (implied $F_1^{\mathcal{H}}$ coefficient $= 3.000$ at all five radii; omitting $3F_1^{\mathcal{H}}$ gives $0.98\%$ error at $r = 6M$).
2. **Zero-parameter test of Trestini's 4PN pseudo-Schott term at $b_0 = 2M/\sqrt{e} \approx 1.2131M$:**
   At $r = 10, 12, 14, 16M$, $(E_{\mathrm{SF}}^{\mathrm{cons}} - E_{\mathrm{FL}})/y^5$ equals $-15.17\pm 0.53$, $-18.93\pm 1.47$, $-22.12\pm 3.49$, $-26.66\pm 7.54$, while $E_{\mathrm{diss}}^{\mathrm{circ}}(y; 2M/\sqrt{e})/y^5$ gives $-15.54, -19.04, -22.00, -24.56$. Residuals are $+0.37\pm 0.53$, $+0.11\pm 1.47$, $-0.12\pm 3.49$, $-2.10\pm 7.54$ (**97.6%, 99.4%, and 99.5% of the discrepancy explained at $r=10, 12, 14M$, and 92.1% / $0.28\sigma$ at $r=16M$, with zero free parameters**; also explaining the 4PN sign flip reported in `1908.07419` Fig. S2).
3. **Weighted least-squares fits for $b_0/M$** (caveat: $\chi^2/\mathrm{dof} \ll 1$ indicates conservative correlated error envelopes in `SecondOrderEbindingEnergy.dat`, not iid Gaussian noise):
   - $r \ge 7M$ ($N=13$), linear $c_0 + c_1 y$: $b_0/M = 0.950 \pm 0.062$ ($\chi^2/\mathrm{dof} = 0.107$).
   - $r \ge 7M$ ($N=13$), quadratic $c_0 + c_1 y + c_2 y^2$: $b_0/M = 1.30 \pm 0.69$ ($\chi^2/\mathrm{dof} = 0.082$).
   - $r \ge 6M$ ($N=16$), quadratic: $b_0/M = 2.06 \pm 0.37$ ($\chi^2/\mathrm{dof} = 0.158$; linear fails with $\chi^2/\mathrm{dof} = 2.71$).
   - Free $\ln y$ coefficient ($r \ge 6M$, quadratic): $a_{\ln} = +54.6 \pm 28.3$ (consistent with Trestini's $+96/5 = +19.20$ at $1.25\sigma$).
4. **Reproduction of Albertini et al. (2022) Fig. 1:** On $\omega_{22} \in \{0.04, 0.05, 0.06, 0.07, 0.08, 0.09\}$, our $Q_1^\omega(E_{\mathrm{cons}}) - Q_1^\omega(E_{\mathrm{FL}}) = \{+0.386, +0.393, +0.384, +0.358, +0.315, +0.257\}$ matches Fig. 1's magnitudes ($\{0.39, 0.40, 0.39, 0.36, 0.32, 0.26\}$) to $<1\%$ (**with the opposite sign**: Fig. 1 labels its negative curve $Q_\omega^{1,\mathrm{ESF}} - Q_\omega^{1,\mathrm{EFL}}$, whereas $d(E_{\mathrm{cons}}-E_{\mathrm{FL}})/dx < 0$ makes $|dE/dx|$ larger, $\dot{\omega}$ smaller, and $Q_\omega = \omega^2/\dot{\omega}$ *larger*, consistent with $Q_1^{\mathrm{FL}} - Q_1^{\mathrm{SF}}$). Over $\omega_{22} \in [0.023, 0.09]$, we obtain $\Delta\Phi_{22}(E_{\mathrm{cons}} - E_{\mathrm{FL}}) = +0.483 \pm 0.081$ rad (vs. $\Delta\phi_1^{\mathrm{GSF}} \approx 0.45$ rad stated in `2208.01049` Sec. V.B, p. 19, immediately after Table IV).
5. **Diagnostic check on WaSABI `2SFCircShwarzDotEInf.m` (to verify with `2407.00366`):** Across $r \in [12, 30]M$, `2SFCircShwarzDotEInf.m` (from `2107.01298`, parameterized directly by orbital frequency $y = M/r_0$) matches `4.5PN_y(b_0 = 2M/\sqrt{e})` with Newtonian-normalized RMS (i.e. residual in $F_2 / [\frac{32}{5} y^5]$) of $9.74\times 10^{-4}$ (and `b_0 = M` with RMS $4.46\times 10^{-4}$), versus RMS $5.45\times 10^{-3}$ against `4.5PN_x` ($5.6\times$–$12\times$ larger). However, because `2107.01298` carries the Footnote 4 erratum caveat and Mathews et al. (2026) note `1908.07419` and `2107.01298` use different slicings, **we do not claim `1PAT1`'s exact $b_0$ is determined**; we report the full $b_0$-sensitivity band below.

### 4.3 Dephasing $\Delta\Phi_{22}^{(i)}$ (with Propagated `1908.07419` Uncertainties)

| Modification (relative to $E_{\mathrm{FL}}$) | $\omega_{22}: 0.023\to 0.09$ | $r=10\to 6.25M$ | $r=20\to 6.05M$ | $r=30\to 6.25M$ | $r=30\to 6.05M$ |
|---|---:|---:|---:|---:|---:|
| $E_{\mathrm{SF}} - E_{\mathrm{FL}}$ (raw `1908.07419`) | $+0.7108$ | $+0.3779$ | $+0.9137$ | $+1.0775$ | $+1.0922$ |
| $E_{\mathrm{SF}} - E_{\mathrm{cons}}$ ($=-F_1^\infty + 3F_1^{\mathcal{H}}$) | $+0.2280$ | $+0.2285$ | $+0.3896$ | $+0.3999$ | $+0.4234$ |
| **$E_{\mathrm{cons}} - E_{\mathrm{FL}}$ (`1908.07419`)** | **$+0.4828$** | **$+0.1494$** | **$+0.5242$** | **$+0.6777$** | **$+0.6689$** |
| *`err_E` uncorr. $1\sigma$ / corr. $L_1$ env.* | $\pm 0.081 / \pm 0.140$ | $\pm 0.005 / \pm 0.009$ | — | $\pm 0.520 / \pm 0.830$ | $\pm 0.520 / \pm 0.830$ |
| Trestini 4PN $E_{\mathrm{diss}}(b_0 = 2M)$ | $+0.2799$ | $+0.0121$ | $+0.2451$ | $+0.3820$ | $+0.3700$ |
| **Trestini 4PN $E_{\mathrm{diss}}(b_0 = 2M/\sqrt{e})$** | **$+0.5129$** | **$+0.2229$** | **$+0.6194$** | **$+0.7735$** | **$+0.7805$** |
| Trestini 4PN $E_{\mathrm{diss}}(b_0 = M)$ | $+0.6030$ | $+0.3044$ | $+0.7641$ | $+0.9248$ | $+0.9391$ |
| Residual $(E_{\mathrm{cons}}-E_{\mathrm{FL}}) - E_{\mathrm{diss}}(2M/\sqrt{e})$ | $-0.0301$ | $-0.0736$ | $-0.0953$ | $-0.0959$ | $-0.1117$ |

*(IBP linear-functional check matches direct spline-derivative `quad` to all 6 digits; MC std with $N=1000$ matches analytic $\sigma_{\mathrm{uncorr}}$. Large $r=30M$ uncertainty arises solely from endpoint noise $\mathrm{err}_E(30M) = 1.31\times 10^{-5}$ multiplied by $(5/16)r^{7/2} \approx 4.62\times 10^4$.)*

---

## 5. Finite-$q$ Expanded `1PAT1` / `1PAT1ea` ODE Results ($r_0 = 30M \to 6.50M$)

All values are $\Delta\Phi_{22}$ in GW22 radians from direct `DOP853` (`rtol=1e-12, atol=1e-14`) integration of the **expanded** `1PAT1` / `1PAT1ea` ODEs ($\dot{\Omega} = \nu F_0 + \nu^2 F_1$, not the unexpanded balance-law quotient $-(F_0+\nu F_1)/(E_0'+\nu E_1')$):

| $q$ | $\nu$ | ref 1PA $F_2^\infty$ | (ii) `1PAT1ea` | (iii) $F_2^{\mathcal{H}}$ 1PN | (iii) EOB cal | (iii) $-8F_1^{\mathcal{H}}$ | (i) $E_{\mathrm{cons}}-E_{\mathrm{FL}}$ | (i) $E_{\mathrm{diss}}(2M/\sqrt{e})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.08264 | $+44.9374$ | $+0.006594$ | $+0.031252$ | $+0.050359$ | $+0.088746$ | $+0.76853$ | $+0.97483$ |
| 100 | 0.00980 | $+42.4657$ | $+0.003206$ | $+0.023241$ | $+0.033657$ | $+0.060007$ | $+0.69125$ | $+0.77644$ |
| $10^3$ | $9.98\times 10^{-4}$ | $+42.2637$ | $+0.003062$ | $+0.022759$ | $+0.032758$ | $+0.058449$ | $+0.68351$ | $+0.76429$ |
| $10^4$ | $1.00\times 10^{-4}$ | $+42.2436$ | $+0.003048$ | $+0.022713$ | $+0.032672$ | $+0.058299$ | $+0.68274$ | $+0.76310$ |
| $10^5$ | $1.00\times 10^{-5}$ | $+42.2416$ | $+0.003047$ | $+0.022708$ | $+0.032663$ | $+0.058284$ | $+0.68266$ | $+0.76299$ |
| $10^6$ | $1.00\times 10^{-6}$ | $+42.2414$ | $+0.003047$ | $+0.022701$ | $+0.032663$ | $+0.058281$ | $+0.68265$ | $+0.76297$ |
| $\nu\to 0$ | $0$ | $+42.2414$ | — | $+0.022707$ | $+0.032662$ | $+0.058282$ | $+0.68265$ | $+0.76297$ |

*(Note: For $q=10$, the expanded `1PAT1` numerator $F_0 + \nu F_1$ crosses zero near $r \approx 6.39M$, so finite-$q$ runs use $r_f = 6.50M$ across all $q$; `r=20->6.05M` for $q \in [10^2, 10^6]$ is also in `results/dephasing_results.json`. At $q=10$, using the unexpanded balance-law quotient instead of expanded `1PAT1` differs by $20$–$25\%$ in $\Delta\Phi_{22}$, shrinking to $<0.6\%$ for $q \ge 100$ and vanishing as $\nu \to 0$. For comparison, the numerical $F_2^\infty$ uncertainty between 2nd-order Teukolsky and Lorenz gauge from Leather et al. 2026 [`2609.08995`] — median $2.2\times 10^{-4}$ to max $3\times 10^{-3}$ relative — shifts $\Delta\Phi_{22}$ by $0.013$ to $0.127$ rad over $r = 30 \to 6.25M$.)*

---

## 6. Convergence Verification

1. **ODE integrator & tolerance** ($\nu = 10^{-4}$ [exact $q = 10^4$ has $\nu = 10^4/10001^2$], $r = 30 \to 6.05M$, $\Phi_{22} = 2{,}816{,}909.269869$ rad; reference `DOP853 rtol=1e-13, atol=1e-15`):
   - `RK45 rtol=1e-6 / 1e-8 / 1e-10 / 1e-12`: base err $4.56 / 0.050 / 2.8\times 10^{-4} / 1.3\times 10^{-6}$ rad; $\Delta\Phi_{22}$ err $\le 3.0\times 10^{-8}$ rad.
   - `DOP853 rtol=1e-6 / 1e-8 / 1e-10 / 1e-12`: base err $0.173 / 1.7\times 10^{-3} / 2.1\times 10^{-5} / 2.9\times 10^{-7}$ rad; $\Delta\Phi_{22}$ err $5.7\times 10^{-7} / 2.0\times 10^{-5} / 1.6\times 10^{-6} / 7.5\times 10^{-8}$ rad.
   - `Radau rtol=1e-10 / 1e-12 / 1e-13`: base err $2.0\times 10^{-6} / 5.1\times 10^{-9} / 2.7\times 10^{-8}$ rad; $\Delta\Phi_{22}$ err $\le 2.2\times 10^{-8}$ rad.
2. **Grid thinning & spline order** (`Flux_Edot.dat` thin 4× / 2× / 1×, `WaSABI` 241 pts, cubic / quintic / PCHIP):
   - All 1SF grids agree to **all 8 reported digits** on `F1H` ($-0.00755877$), `F2H_1PN` ($+0.02319353$), `F1Extra` ($+0.00171352$).
   - Cubic vs. quintic vs. PCHIP shift `F2i` ($+42.3332$ / $+42.3328$ / $+42.3278$, $\le 0.013\%$) and `Econs` ($+0.6689$ / $+0.6683$ / $+0.6747$, $\le 0.9\%$, negligible vs. $\pm 0.52$ rad data error).
3. **Stopping radius $r_f \to r_{\mathrm{ISCO}} = 6M$** ($r_0 = 30M$, $\mathcal{O}(\nu^0)$):
   - $r_f = 6.25 \to 6.05 \to 6.01 \to 6.002 \to 6.001M$: `PN_1PN_bary` converges $+0.0230624 \to +0.0231935 \to +0.0231993 \to +0.0231995 \to +0.0231995$; `EOB_cal` $+0.0335883 \to +0.0339572 \to +0.0339742 \to +0.0339749 \to +0.0339750$; `Econs` $+0.67765 \to +0.66885 \to +0.66648 \to +0.66598 \to +0.66591$; `Ediss(2M/\sqrt{e})` $+0.77352 \to +0.78052 \to +0.78174 \to +0.78198 \to +0.78201$.
4. **Initial radius $r_0 \to \infty$** ($r_f = 6.05M$): $r_0 = 30 \to 100 \to 1000 \to 10000M$: `PN_1PN_bary` $+0.023194 \to +0.025698 \to +0.026126 \to +0.026139$; `EOB_cal` $+0.033957 \to +0.036506 \to +0.036934 \to +0.036947$ (analytic $10^4M \to \infty$ tail $4.2\times 10^{-7}$ rad).
5. **High-order 1SF PN convergence:** Table in Section 2.2 (0.0PN to 18.0PN rel = 22.0PN total with $\mathcal{O}(y^{55/2})$ remainder vs. exact `Flux_Edot.dat`, reaching $1.0\times 10^{-4}$ at $r=6M$ and $6.6\times 10^{-7}$ log-log spline floor at $r=20M$).

---

## 7. Scope, Limitations, and What Remains Open

**Hierarchy of 1PA corrections (GW22 rad, $r_0 = 30M \to 6.05M$, $\nu \to 0$):**
- Reference 1PA $F_2^\infty$: $+42.33$ rad (for $r_f = 6.25M$; numerical uncertainty $\sim 0.013$–$0.127$ rad from `2609.08995`).
- **(i) Binding energy $E_2$ vs. $E_2^{\mathrm{FL}}$:** **dominant missing 1PA effect**, $\sim +0.67\pm 0.52$ rad (`1908.07419` $E_{\mathrm{cons}}-E_{\mathrm{FL}}$, or $+0.149\pm 0.005$ rad on $r=10\to 6.25M$, $+0.483\pm 0.081$ rad on $\omega_{22}\in[0.023,0.09]$); Trestini 4PN pseudo-Schott term alone yields $+0.78$ rad at $b_0=2M/\sqrt{e}$ ($[+0.37,+0.94]$ rad for $b_0/M\in[1,2]$). **Caveat:** slicing consistency between $E_2$ and $F_2^\infty$ (specifically whether `1PAT1`'s $F_2^\infty$ is evaluated at orbital $y$ with $b_0 \approx 2M/\sqrt{e}$ vs. waveform $x$) must be resolved in a single slicing/BMS frame!
- **(iii) Second-order horizon flux $F_2^{\mathcal{H}}$:** $+0.0232$ rad (exact 1.5PN rel), $+0.0340$ rad (1SF-calibrated 3PN EOB), model envelope $[+0.023, +0.060]$ rad (up to $-8 F_1^{\mathcal{H}}$). Smaller than LISA's typical $\sim 0.1$ rad threshold, though non-negligible compared to the median `2609.08995` $F_2^\infty$ numerical error ($\sim 0.013$ rad).
- **(ii) Evolving primary mass/spin (solved in Mathews et al. 2026):** $+0.00347$ rad ($10\times$ smaller than $F_2^{\mathcal{H}}$, $200\times$ smaller than (i)).

**Still open:** (1) Full numerical 2GSF computation of $F_2^{\mathcal{H}}(x)$ in the strong field (including $\mathcal{O}(\nu x^{11})$ 2PN-relative and higher terms); (2) consistent calculation of $E_2(\Omega)$ and $F_2^\infty(\Omega)$ on the **same** hyperboloidal slicing / Bondi–Sachs frame (including the analytical Grant–Le Tiec–Pound Schott relation to all PN orders and memory-distortion flux contributions); (3) transition-to-plunge and 2PA effects for $q \lesssim 100$; (4) nonspinning secondary assumption (spinning primary/secondary addressed at 1PA in Mathews et al. 2026).

## 8. Reproduction Command

```bash
cd submission/PC-011046 && bash reproduce.sh
```

Runs single-threaded (`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`): `analyze_symbolic.py` (writes `results/symbolic_audit.json`, all assertions pass) followed by `compute_1pa_dephasing.py` (writes `results/dephasing_results.json`). Runtime $\sim 3.5$ min, $< 300$ MB RAM.

## 9. References (All Opened)

1. B. Wardell et al., *Phys. Rev. Lett.* **130**, 241402 (2023) [`arXiv:2112.12265`].
2. J. Mathews, B. Wardell, A. Pound, N. Warburton, *Phys. Rev. D* **113**, 064034 (2026) [`arXiv:2510.16113`].
3. B. Leather, A. Spiers, A. Pound, S. D. Upton, B. Wardell, L. Durkan, N. Warburton, [`arXiv:2609.08995`] (Sep 2026).
4. N. Warburton et al., *Phys. Rev. D* **113**, 084050 (2026) [`arXiv:2407.00366` v3, Sep 2026].
5. D. Trestini, *Phys. Rev. D* **112**, 024076 (2025) [`arXiv:2504.13245`].
6. J. Lewis, T. Kakehi, A. Pound, T. Tanaka, *Phys. Rev. D* **113**, 064046 (2026) [`arXiv:2507.08081`].
7. A. Albertini et al., *Phys. Rev. D* **106**, 084061 (2022) [`arXiv:2208.01049`].
8. N. Warburton et al., *Phys. Rev. Lett.* **127**, 151102 (2021) [`arXiv:2107.01298`].
9. A. Pound, B. Wardell, N. Warburton, J. Miller, *Phys. Rev. Lett.* **124**, 021101 (2020) [`arXiv:1908.07419`].
10. K. Chatziioannou, E. Poisson, N. Yunes, *Phys. Rev. D* **94**, 084043 (2016) [`arXiv:1608.02899`].
11. A. Nagar, S. Akcay, *Phys. Rev. D* **85**, 044025 (2012) [`arXiv:1112.2840`].
12. S. Taylor, E. Poisson, *Phys. Rev. D* **78**, 084016 (2008) [`arXiv:0806.3052`].
13. R. Bonetto, A. Pound, Z. Sam, *Phys. Rev. D* **105**, 024048 (2022) [`arXiv:2109.09514`].
14. D. Trestini, Z. Nasipak, A. Pound, [`arXiv:2601.05223`] (Jan 2026), *Constants of motion in gravitational self-force theory* (abstract inspected).
15. A. Seraj, [`arXiv:2608.10093`] (Aug 2026), *Horizon flux-balance laws in the multiscale perturbation* (abstract inspected).
16. BHPToolkit repositories: `WaSABI`, `CircularOrbitSelfForceData`, `PostNewtonianSelfForce` (`https://github.com/BlackHolePerturbationToolkit`).
