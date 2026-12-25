# PC-000982: First Post-Adiabatic LISA Waveforms for Generic Kerr Inspirals (`partial`)

## Summary & Scope

Full generic (eccentric, inclined) Kerr first post-adiabatic (1PA, $\mathcal{O}(\epsilon^0)$) LISA waveforms with complete dissipative second-order gravitational self-force (2GSF) remain **open** as of December 2026: the latest preprints we opened (`arXiv:2611.03888`, `arXiv:2611.05259v2`, `arXiv:2612.31488`) compute *first-order* Kerr metric perturbations intended as inputs to future 2GSF calculations, and `arXiv:2504.09640v2` treats only the puncture/two-timescale setup for eccentric Schwarzschild 2GSF.

Following the problem's entry point (*"Extend 1PA frequency-domain inspiral evolution from Schwarzschild circular orbits to slightly eccentric equatorial Kerr orbits"*), this `partial` submission delivers **four concrete, first-principles, numerically verified results** (all units $G=c=M=1$, $\epsilon=\mu/M\ll 1$, prograde $a>0$, retrograde $a<0$):

1. **Exact Two-Timescale 1PA System at $\mathcal{O}(e^0)+\mathcal{O}(e^2)$ in Kerr, Fubini-Reduced Sensitivity Kernels, and Universal ISCO Pole-Order Theorem** (`kerr_geodesics.py`, `two_timescale_1pa.py`).
2. **First-Principles Pure-Python Kerr Sasaki–Nakamura / Teukolsky Solver for Exact Strong-Field $\mathcal{O}(e^0)$ and $\mathcal{O}(e^2)$ 0PA Fluxes (Infinity + Horizon)** (`kerr_sn_solver.py`, `generate_sn_grid.py`), benchmarked to $2.4\times10^{-11}$–$10^{-8}$ against published `WaSABI` Schwarzschild/Kerr data and reproducing the Schwarzschild Kennefick eccentricity-growth zero crossing to $0.014\%$.
3. **Model-Independent Quantitative LISA 2GSF Accuracy Targets & Strong-Field Kerr 1PA Horizon-Absorption Backreaction**, plus exact Schwarzschild circular 1PA validation against `WaSABI` `1PAT1` (`run_1pa_science.py`, `pn_eccentric_check.py`).
4. **Exact Next-to-Leading-Order (NLO) Transient-Resonance Matched Asymptotic Expansion** (`resonance_1pa.py`), including an exact closed-form phase-averaged $\mathcal{O}(\epsilon\eta^2)$ (1PA) action-gradient DC drift theorem verified against `DOP853` to $5.4\times10^{-5}$, and evaluated at published $3{:}1$ and $2{:}1$ Kerr resonance amplitudes (`arXiv:2609.25392v2`).

**Explicit non-claims:** We do *not* compute strong-field Kerr dissipative 2GSF fluxes $\mathcal{F}_{E,L}^{(1,\mathrm{2GSF})}$, inclined orbits ($\theta\neq\pi/2$), generic 1GSF conservative shifts $\delta\Omega_{\phi,r}^{(1)}$, or a matched eccentric transition-to-plunge waveform. Our sensitivity kernels and accuracy targets are *model-independent* (relying only on exact Kerr geodesics and exact Kerr 0PA SN fluxes), while exact 1PA phase integration is benchmarked only in the Schwarzschild circular limit (using MIT-licensed `WaSABI` data) and in analytic 0PN/1PN/1.5PN checks.

---

## Literature Triage (Opened Sources through Dec 2026)

| Reference | Status / What we verified by opening it |
|---|---|
| `arXiv:2111.05288v3` (Isoyama et al., PRL 2022) | Analytical **0PA** (adiabatic) generic Kerr waveforms up to $e\lesssim0.3$; approximate transient resonances. |
| `arXiv:2311.01300v3` (LISA Waveform WG, LRR 2025, rev. May 2026, Sec. 4.3.5) | Explicitly states generic eccentric/inclined Kerr 1PA remains open; identifies dissipative 2GSF, unified 1PA secondary spin, resonance crossings, and plunge matching as the main challenges. |
| `arXiv:2310.08927v2` (Burke et al., PRD 2024) | Bayesian 1PA accuracy study for **quasicircular Schwarzschild** ($\epsilon\gtrsim10^{-5}$ biased if 1PA omitted); Table 1 benchmark configs `(1)` $r_0:10.6025\to6.3$, $\epsilon=10^{-5}$, $T=2.0$ yr and `(2)` $r_0:15.7905\to7.0$, $\epsilon=10^{-4}$, $T=1.5$ yr. |
| `arXiv:2501.01413v3` (Mathews & Pound, PRD 2025) | Formal 1PA waveform-generation framework for generic Kerr + generic secondary spin (no numerical Kerr 2GSF evaluation). |
| `arXiv:2507.08081` (Lewis, Kakehi, Pound, Tanaka, 2025) | Formal invariant pseudo-Hamiltonian 1PA framework on 6D phase space. |
| `arXiv:2510.16113v2` (Mathews, Wardell, Pound, Warburton, PRD 2026) | `1PAT1R`: quasicircular 1PA with slowly spinning primary ($|\chi_1|\lesssim0.1$) and arbitrary secondary spin $\chi_2$. Public `WaSABI` package (MIT, DOI `10.5281/zenodo.16358046`). |
| `arXiv:2510.16114` (Honet, Pound, Compère, Oct 2025) | `WaSABI-C`: **quasicircular** Kerr SF+PN hybrid (nonspinning secondary, no eccentricity/resonances). |
| `arXiv:2504.09640v2` (Wei et al., Sep 2025) | Puncture field and two-timescale equations *toward* eccentric Schwarzschild 2GSF (no completed 2GSF flux). |
| `arXiv:2508.00087v2` (Upton et al., Mar 2026) | Quasicircular Schwarzschild 2GSF effective source documentation. |
| `arXiv:2603.13482v2` (Skoupý, PRD 2026) | Generic Kerr linear-in-secondary-spin 1PA fluxes via flux-balance laws (`KerrSpinningFluxes`; no 2GSF). |
| `arXiv:2609.08995` (Leather et al., Sep 2026) | Second-order Teukolsky calculation for **nonspinning quasicircular** Schwarzschild binaries. |
| `arXiv:2609.25392v2` (Levati, Keeble, Cárdenas-Avendaño, Sep 2026) | Largest Teukolsky-based **0.5PA** resonance flux modification catalog ($a=0.90$; Table 2 used below). |
| `arXiv:2611.03888` (Leather et al., Nov 2026) | First-order circular equatorial Kerr metric perturbations aimed at 2GSF ($-0.9\le a/M\le0.9$). |
| `arXiv:2611.05259v2` (Nishimura et al., Nov 2026) | First-order Lorenz-gauge circular equatorial Kerr metric perturbations via NR/DG (`SpECTRE`) up to $|a|/M=0.998$; Sec. VI explicitly states 2GSF sources and punctures remain in progress. |
| `arXiv:2611.30437` (Castillo et al., Nov 2026) | Analytical 10PN–$e^{20}$ eccentric-equatorial Kerr **0PA** fluxes to infinity. |
| `arXiv:2612.31488` (Cunningham, Dolan, Wardell, 18 Dec 2026) | First-order Lorenz-gauge GSF on Kerr for generic eccentric/precessing bound orbits (3 example orbits; input for anticipated 2GSF). |
| `arXiv:2410.09160v4`, `2511.21897v2` (Becker, Hughes, Khanna) | Eccentric Ori–Thorne transition to plunge and time-domain Teukolsky waveforms. |

---

## 1. Exact $\mathcal{O}(e^0)+\mathcal{O}(e^2)$ Two-Timescale 1PA System & ISCO Pole Theorem

### 1.1 Regular variables and exact equatorial Kerr geodesics (`kerr_geodesics.py`)
Using $(p, y\equiv e^2)$ (smooth at $e=0$), with turning points $r_{p,a}=p/(1\pm e)$, implicit differentiation of the exact Schmidt quadratic $FX^2 - 2NX + C = 0$ ($X=(L_z-aE)^2$) and $\chi$-averaging of $d\chi/d\lambda = \sqrt{[p^2-(3-y)X-2eX\cos\chi]/p}$ yields exact closed-form $\mathcal{O}(y^0)$ and $\mathcal{O}(y^1)$ coefficients for $E, L_z, x, \Upsilon_r, \Upsilon_\phi, \Gamma, \Omega_r, \Omega_\phi$ at arbitrary $|a|<1$. Cross-checked against finite-$e$ ($e=10^{-3}$) 64-point spectral quadrature across $a\in\{-0.9,-0.5,0,0.5,0.9\}$: maximum relative difference $3.72\times10^{-7}$ (consistent with $\mathcal{O}(e^2)=10^{-6}$).

We also derive symbolically (`sympy`) the exact aligned secondary-spin ($s=\epsilon\chi_2$) circular equatorial Kerr MPD (Tulczyjew–Dixon SSC) conservative shifts ($u=p^{-1/2}$):
$$\left.\frac{\partial\Omega_\phi}{\partial s}\right|_r = -\frac{3 u^6(1-au)}{2(1+au^3)^2}, \qquad \left.\frac{\partial E}{\partial s}\right|_\Omega = -\frac{u^5(1-au)}{\sqrt{1-3u^2+2au^3}}.$$
At $a=0$ this matches `WaSABI` `1PAT1R.m` identically (`0.00e+00` error); for $a\in[-0.9,0.9]$ the exact circular identity $\partial_r(\partial_s E|_r) - \Omega_0\partial_r(\partial_s J_z|_r) - (\partial_s\Omega|_r)L_0' = 0$ holds to $\le 4.8\times10^{-13}$.

### 1.2 Exact 1PA quadratures & Fubini sensitivity kernels (`two_timescale_1pa.py`)
Writing $E=E_0+E_1 y$, $L_z=L_0+L_1 y$, $\mathcal{F}_{E,L}=\mathcal{F}_{E,L,0}+\mathcal{F}_{E,L,2}y + \epsilon(\mathcal{F}_{E,L,0}^{(1)}+\mathcal{F}_{E,L,2}^{(1)}y)$ and using $E_0'=\Omega_0 L_0'$, $\mathcal{F}_{E0}=\Omega_0\mathcal{F}_{L0}$, with $D_E(p;a)\equiv E_1-\Omega_0 L_1$:
$$\frac{dp}{d\tilde t} = f_0(p) + f_2(p)y + \epsilon(\delta f_0^{(1)} + \delta f_2^{(1)}y), \qquad \frac{dy}{d\tilde t} = (\alpha_0(p)+\epsilon\delta\alpha_1(p))y,$$
$$f_0 = -\frac{\mathcal{F}_{L0}}{L_0'}, \qquad \alpha_0 = -\frac{\mathcal{F}_{E2}-\Omega_0\mathcal{F}_{L2}+(E_1'-\Omega_0 L_1')f_0}{D_E}, \qquad f_2 = -\frac{\mathcal{F}_{L2}+L_1' f_0+L_1\alpha_0}{L_0'}.$$
Linearizing $p=p_0+\epsilon p_1$, $y=y_0+\epsilon y_1$ around $y_0(p_0)=y_i\mathcal{E}(p_0)$ with $\mathcal{E}(p_0)=\exp\!\int_{p_i}^{p_0}(\alpha_0/f_0)\,dq$ yields exact closed-form 1D quadratures:
- $p_1^{(0)} = f_0\int (\delta f_0^{(1)}/f_0^2)\,dq$,
- $y_1^{(0)} \equiv y_1/y_i = \mathcal{E}\int [(\alpha_0' p_1^{(0)} + \delta\alpha_1)/f_0]\,dq$,
- $p_1^{(2)} = f_0\int f_0^{-2}[\delta f_2^{(1)}\mathcal{E} + f_2 y_1^{(0)} + (f_2' - f_2 f_0'/f_0)\mathcal{E} p_1^{(0)} - (f_2\mathcal{E}/f_0)\delta f_0^{(1)}]\,dq$ (note: the $-f_2 f_0'\mathcal{E} p_1^{(0)}/f_0$ term from differentiating $y_0$ in the integrating factor was caught and confirmed by our variational ODE check!).
- $\Phi_\phi^{(1,0)} = \int (\Omega_0' p_1^{(0)} + \delta\Omega_\phi^{(1,0)}) f_0^{-1}\,dq$, and $\Phi_\phi^{(1,2)} = \int [\Omega_0' p_1^{(2)} + \Omega_1' p_1^{(0)}\mathcal{E} + \Omega_1 y_1^{(0)} + \delta\Omega_\phi^{(1,2)}\mathcal{E} - (f_2\mathcal{E}/f_0)(\Omega_0' p_1^{(0)}+\delta\Omega_\phi^{(1,0)})] f_0^{-1}\,dq$.

**Verification:** Fubini-reduced adjoint kernels match the forward quadratures to `rel_err_0 = 3.26e-08`, `rel_err_2 = 9.94e-08` ($n=4001$). Against exact variational `DOP853` integration at $a=0.7$, $p:12\to7$:
- $\epsilon=10^{-2}$: $|e\Phi_1^{(0)}|=1.35\times10^{-2}$ ($1.35\epsilon$), $|e\Phi_1^{(2)}|=9.40\times10^{-3}$ ($0.94\epsilon$), $|ep_1^{(2)}|=3.20\times10^{-2}$ ($3.20\epsilon$);
- $\epsilon=3\times10^{-3}$: $|e\Phi_1^{(0)}|=4.14\times10^{-3}$ ($1.38\epsilon$), $|e\Phi_1^{(2)}|=2.98\times10^{-3}$ ($0.99\epsilon$), $|ep_1^{(2)}|=9.83\times10^{-3}$ ($3.28\epsilon$);
- $\epsilon=10^{-3}$: $|e\Phi_1^{(0)}|=1.50\times10^{-3}$ ($1.50\epsilon$), $|e\Phi_1^{(2)}|=1.34\times10^{-3}$ ($1.34\epsilon$), $|ep_1^{(2)}|=3.54\times10^{-3}$ ($3.54\epsilon$).

### 1.3 Universal Kerr ISCO Pole-Order Theorem
Because $D_E(p;a)\equiv E_1(p;a)-\Omega_0(p;a)L_1(p;a) = \kappa_D(a)\,\delta p + \mathcal{O}(\delta p^2)$ vanishes **linearly** at $p_{\rm ISCO}(a)$ for all Kerr spins (analytically at $a=0$: $E_1(6)=1/(18\sqrt{2})=\Omega_0(6)L_1(6)$, $\kappa_D(0)=\sqrt{2}/48=1/(24\sqrt{2})\approx0.029463$, verified numerically by `D_E(6+1e-4)/1e-4 = 0.02946131`), the regular evolution rates diverge strictly faster than the circular rate:

| Spin $a/M$ | $p_{\rm ISCO}$ | $f_0$ (exp $-1$) | $\alpha_0$ (exp $-2$) | $f_2$ (exp $-3$) | $D_E$ (exp $+1$) | $L_0'$ (exp $+1$) |
|---:|---:|---:|---:|---:|---:|---:|
| $-0.9$ | $8.7174$ | $-0.9988$ | $-2.0346$ | $-3.0329$ | $+0.9987$ | $+0.9988$ |
| $0.0$ | $6.0000$ | $-0.9980$ | $-2.0309$ | $-3.0281$ | $+0.9980$ | $+0.9980$ |
| $+0.5$ | $4.2330$ | $-0.9968$ | $-2.0292$ | $-3.0246$ | $+0.9970$ | $+0.9968$ |
| $+0.9$ | $2.3209$ | $-0.9920$ | $-2.0310$ | $-3.0185$ | $+0.9930$ | $+0.9920$ |

Fitted log–log slopes on $\delta p\in\{10^{-2},3\times10^{-3},10^{-3}\}$ confirm $f_0\sim\delta p^{-1}$, $\alpha_0\sim\delta p^{-2}$, $f_2\sim\delta p^{-3}$ universally across Kerr spin. Combined with the linear separatrix shift $p_{\rm sep}(e,a)-p_{\rm ISCO}(a)\propto e$, the small-$e$ expansion breaks down by $\delta p\sim e$ (before the circular Ori–Thorne transition scale $\delta p\sim\epsilon^{2/5}$ for LISA EMRIs with $e\gtrsim10^{-2}$).

---

## 2. First-Principles Kerr Sasaki–Nakamura Solver (`kerr_sn_solver.py`)

We implement a self-contained spectral tridiagonal spin-weighted spheroidal harmonic solver ($s=-2$) and Sasaki–Nakamura (SN) radial ODE solver (`DOP853` in $r_*$, Cauchy-FFT Frobenius asymptotic series at horizon and infinity, exact symbolic equatorial Teukolsky source adjoints for $k\in\{-1,0,+1\}$).

**Internal identities:** SN determinant identity $|\det-\eta|/|\eta|=6.57\times10^{-16}$; Wronskian constancy $|W_R(8)/W_R(10)-1|=1.6\times10^{-13}$; $|R'_{\rm rec}-R'_{\rm FD}|/|R'|=2.7\times10^{-11}$.

**Validation vs MIT-licensed `WaSABI` exact tables** (before fast `log(r-r_+)` spline; `l_max=10` Schw, `l_max=8` Kerr):
- Schw $r_0=10$: `rel_inf = 7.73e-08`, `rel_hor = 1.37e-10`; $r_0=20$: `rel_inf = 6.37e-08`, `rel_hor = 2.19e-10`.
- Kerr $a=-0.843101, r=10.07063$: `rel_inf = 3.91e-06`, `rel_hor = 6.80e-11` (`hor=+4.4656e-7`).
- Kerr $a=-0.354892, r=10.14004$: `rel_inf = 2.71e-06`, `rel_hor = 2.40e-11`.
- Kerr $a=+0.480706, r=10.18569$: `rel_inf = 1.70e-06`, `rel_hor = 3.18e-11` (superradiant `hor=-2.9100e-8`).
- Kerr $a=+0.997964, r=10.13163$ (Thorne limit): `rel_inf = 1.43e-06`, `rel_hor = 1.30e-07` (`hor=-1.4301e-7`).

**Convergence tables (`data/kerr_sn_convergence.json`, using fast `log(d)` spline with `rel_hor = 3.4e-7`–`6.1e-7` vs `WaSABI SMRfluxdata2025` and `l_max=5` grid `rel_inf = 3.38e-3` at $p=6.25$ falling to `1.17e-5` at $p=26$):**
- Circular Schw $r_0=10$: `l_max = 4, 6, 8, 10, 12` $\implies$ `rel_inf = 3.00e-3, 8.39e-5, 2.34e-6, 2.69e-8, 9.50e-8`.
- $\mathcal{O}(e^2)$ Kerr ($a=+0.5, p=8.0$):
  - `l_max = 4, 5, 6, 7`: $\mathcal{F}_{E2} = 4.0138, 4.0914, 4.1127, 4.1183\times10^{-4}$; $\mathcal{F}_{E2}^{\mathcal{H}} = -9.087852, -9.087900, -9.087901, -9.087901\times10^{-7}$.
  - `e_probe = 0.04, 0.02, 0.01, 0.005`: $\mathcal{F}_{E2} = 3.7611, 4.0247, 4.0915, 4.1082\times10^{-4}$ (clean $4\times$ $\mathcal{O}(e_{\rm probe}^2)$ scaling).
  - `n_chi = 16, 24, 32, 48`: identical to 9 digits (`4.09145546e-4`).
  - `rtol = 1e-7, 1e-9, 1e-11`: `4.09137, 4.09143, 4.09146e-4`.

**Strong-field Kerr grid (`data/kerr_sn_flux_grid.json`, 50 points, `l_max=5`, $p\in[p_{\rm ISCO}+0.25, p_{\rm ISCO}+20]$) & Kennefick zero crossing $p_{\rm crit}(a)$ ($\alpha_0=0$):**
- `l_max=5` grid: $a=-0.9: p_{\rm crit}=9.724$ ($\delta p=1.006$); $a=-0.5: 8.482$ ($0.927$); $a=0.0: 6.614$ ($0.614$); $a=+0.5: 4.697$ ($0.464$); $a=+0.9: 2.574$ ($0.253$).
- Refined `l_max=7, e_probe=0.005` check at $a=0$ (`data/o_e4_and_pcrit.json`): **$p_{\rm crit}(0)=6.6799$**, matching Cutler–Kennefick–Poisson (1994) $6.679$ to **$0.014\%$** (`l_max=5` shifts $p_{\rm crit}$ low by $\sim0.066$ near ISCO because $\alpha_0$ crosses zero with small slope; `a!=0` `p_crit` values carry a comparable $\sim0.03$–$0.07$ `l_max=5` truncation uncertainty).
- $\mathcal{O}(e_i^4)$ truncation check (exact Peters–Mathews 0PN, $p:12\to6.5$): relative phase remainder is $0.15\%$ ($e_i=0.05$), $0.61\%$ ($0.10$), $1.37\%$ ($0.15$), $2.41\%$ ($0.20$), $5.31\%$ ($0.30$), scaling strictly as $3.57\,e_i^4$.

---

## 3. Schwarzschild 1PA Benchmark, Horizon Backreaction, and Model-Independent LISA 2GSF Targets

### 3.1 Exact Schwarzschild circular 1PA validation vs `WaSABI` `1PAT1`
Using MIT-licensed `WaSABI` data (Wardell et al. PRL 130, 241402 (2023); `arXiv:2510.16113v2`), our quadrature agrees with direct `1PAT1` integration to $7.6\times10^{-4}$–$2.4\times10^{-3}$ rad out of $4.7\times10^4$–$7.9\times10^5$ rad ($\sim10^{-9}$ relative):
- `r: 10.6025 -> 6.30, eps=1e-5` ($T=1.999$ yr at $M=10^6 M_\odot$, matching `2310.08927` Table 1 Config (1)): $\Phi_0^{\rm orb}=466476.61$ rad, $\Delta\Phi_{\rm 1PA}^{\rm orb}=+7.1184$ rad (`1PAT1`) vs $+7.1192$ rad (ours) = $+14.24$ GW(2,2) rad (`2GSF_diss=+2.0695`, `1GSF_cons=+5.0520`).
- `r: 15.7905 -> 7.00, eps=1e-4` ($T=1.494$ yr, Config (2)): $\Delta\Phi_{\rm 1PA}^{\rm orb}=+12.2102$ (`1PAT1`) vs $+12.2085$ (ours) = $+24.42$ GW(2,2) rad (`2GSF_diss=+5.8877`, `1GSF_cons=+6.3240`, `chi2=+1` adds $+5.4446$ orb rad).

### 3.2 Exact Strong-Field Kerr 1PA Horizon Backreaction & 2GSF Accuracy Targets
For a 1.000 yr inspiral ($\epsilon=10^{-5}$, $M=10^6 M_\odot$, ending at $p_f=p_{\rm ISCO}+0.50$, LISA SciRD PSD of Robson–Cornish–Liu 2019, CQG 36, 105011; `data/pc000982_science_results.json`):

| $a/M$ | $p_i\to p_f$ | $\Phi_{0,\rm GW}$ | $\delta M^{(1)}$ | $\delta a^{(1)}$ | $2\Delta\Phi_{\mathcal{H}}$ [rad] | $S_{\rm circ0}$ | $S_{\rm circ,e2}$ | $S_{\mathcal{F}_{E2}}$ | $S_{\mathcal{F}_{L2}}$ | $S_{EL2,\rm coh}$ | Req $|\delta\mathcal{F}_0^{(1)}/\mathcal{F}_0^{(0)}|$ ($0.1$ rad / $\rho=50$) | Req $|\delta\mathcal{F}_{E2}^{(1)}/\mathcal{F}_{E2}^{(0)}|$ ($e_i=0.2$, $0.1$ rad / $\rho=50$) |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.9$ | $11.626\to9.217$ | $3.77\times10^5$ | $+2.17\times10^{-5}$ | $+7.48\times10^{-4}$ | $+0.0072$ | $+0.99$ | $+5.94$ | $-3.25$ | $+2.50$ | $-0.75$ | $10.1\%$ / $46.3\%$ | $77\%$ / $151\%$ |
| $-0.5$ | $10.687\to8.055$ | $4.34\times10^5$ | $+1.73\times10^{-5}$ | $+4.97\times10^{-4}$ | $+0.0045$ | $+1.43$ | $+5.35$ | $-2.86$ | $+2.35$ | $-0.50$ | $7.0\%$ / $33.5\%$ | $88\%$ / $163\%$ |
| $0.0$ | $9.493\to6.500$ | $5.32\times10^5$ | $+8.24\times10^{-6}$ | $+1.73\times10^{-4}$ | $+0.0014$ | $+2.47$ | $+4.51$ | $-2.21$ | $+2.12$ | $-0.09$ | $4.1\%$ / $20.1\%$ | $113\%$ / $178\%$ |
| $+0.5$ | $8.253\to4.733$ | $6.83\times10^5$ | $-4.19\times10^{-5}$ | $-6.25\times10^{-4}$ | $-0.0055$ | $+5.06$ | $+4.12$ | $-1.39$ | $+1.77$ | $+0.37$ | $2.0\%$ / $10.6\%$ | $179\%$ / $183\%$ |
| $+0.9$ | $7.169\to2.821$ | $9.23\times10^5$ | $-1.22\times10^{-3}$ | $-8.82\times10^{-3}$ | **$-0.0880$** | $+13.50$ | $+6.33$ | $-0.78$ | $+1.02$ | $+0.24$ | **$0.74\%$** / **$5.0\%$** | $319\%$ / $161\%$ |

*(Sensitivities are GW $(2,2)$ rad per unit $\delta\mathcal{F}^{(1)}/\mathcal{F}^{(0)}$ for $S_{\rm circ0}$ at **fixed $t_f$** — compare fixed-$p_f$ values `-3.77` to `-9.23` rad stored as `S_circ0_fixed_pf` in `pc000982_science_results.json` — and per $e_i^2\cdot(\delta\mathcal{F}^{(1)}/\mathcal{F}^{(0)})$ for the $\mathcal{O}(e_i^2)$ columns. Note $2\Delta\Phi_{\mathcal{H}}$ at $a=0$ is `+0.001423` rad vs exact `1PAT1R.m` `+0.001496` rad, a `5%` `l_max=5` difference; both exclude the `delta_a^(1) dF_E^(0)/da` term and the `-2 F_E^(0) delta_M^(1)` mass-normalization term omitted in `1PAT1R.m`, which would add `+2.2e-5` rad at $a=0$ and `-0.0040` rad at $a=+0.9$.)*

**Key quantitative takeaways:**
1. Circular 2GSF flux accuracy tightens **$14\times$** from $a=-0.9$ ($10.1\%$) to $a=+0.9$ (**$0.74\%$** for $|\Delta\Phi_{\rm GW}|<0.1$ rad, independent of $\epsilon$).
2. Circular 2GSF flux *leaks into $\mathcal{O}(e_i^2)$* with larger sensitivity ($+4.1$ to $+6.3$ rad/$e_i^2$) than either $\mathcal{F}_{E2}^{(1)}$ or $\mathcal{F}_{L2}^{(1)}$ individually.
3. Coherent errors in $(\mathcal{F}_{E2}^{(1)},\mathcal{F}_{L2}^{(1)})$ cancel by up to **$24\times$** at $a=0$ ($-0.09$ vs $-2.21,+2.12$), so **unbalanced** errors that perturb the eccentricity evolution rate $\alpha_1(p;a)$ dominate the eccentric 2GSF error budget.
4. Superradiant horizon-absorption backreaction reverses sign between $a=0$ and $a=+0.5$, reaching **$-0.088$ GW rad** at $a=+0.9$ (near the $0.1$ rad LISA threshold even before $p_{\rm ISCO}+0.5$).

---

## 4. Exact NLO Transient-Resonance Matched Asymptotics (`resonance_1pa.py`)

For $\dot J_i = \epsilon[F_i^{(0)}(J) + 2\eta\mathrm{Re}(g_{i,s}(J)e^{is\chi})]$, $\dot\chi=\omega(J)$, $\alpha=\omega_i F_i^{(0)}\neq0$, $\tau=\sqrt{\epsilon}(t-t_r)$:
1. **Exact $\mathcal{O}(\epsilon\eta^2)$ (1PA phase!) action-gradient DC drift theorem** (from $K_{\rm DC}=\int_{-\infty}^\infty e^{-ia\tau^2/2}\mathcal{I}_a(\tau)\,d\tau = \pi/|a|$ and $K_2=\frac{1}{2}\mathcal{I}_a(\infty)^2 = i\,\mathrm{sgn}(a)\pi/|a|$):
   $$\langle\Delta J_i^{(1,\mathrm{grad})}\rangle_{\chi_0} = \sum_{s>0}\frac{2\pi}{|s\alpha|}\,\mathrm{Re}\!\left[g_{i,s,j}\,g_{j,s}^*\right].$$
   Verified against `DOP853` (16-phase average, super-Gaussian window): with $b\cdot F^{(0)}=0$ at $\epsilon=10^{-3}$, `num=[-3.05045, -5.22934]` vs exact `[-3.05029, -5.22906]` (`rel=5.37e-5`); for general $b$, $\sqrt{\epsilon}$-extrapolation across $\epsilon\in[10^{-2},3\times10^{-4}]$ gives `[+0.42758, +0.73300]` vs exact `[+0.42733, +0.73257]` (`rel=5.84e-4`).
2. **Exact $\mathcal{O}(\epsilon^{1/2}\eta^2)$ nonlinear pendulum jump**: using $L_2=(2i/(s\alpha))\sqrt{\pi/|s\alpha|}e^{i\,\mathrm{sgn}(s\alpha)\pi/4}$, the $2\chi_0$ harmonic matches `DOP853` to `rel_h2=1.05e-3` at $\eta=0.02$; for asymptotic incoming phase $\chi_{-\infty}$, the Abel-regularized $L_{\rm DC}=0$ identically (the residual `dc=[0.0822, 0.1409]` saved in `pc000982_science_results.json` Test C is a finite-window $1/W$ transient that vanishes as `W -> inf` and in the Abel limit `lam -> 0+`), whereas fixing the instantaneous crossing phase $\chi(t_r)$ induces a nonzero DC offset $-(2/\alpha)\mathrm{Re}[g_{i,s}c_s^*\mathcal{I}_{s\alpha}(\infty)]$.
3. **Evaluation on published Kerr resonances (`arXiv:2609.25392v2` Table 2, $a=0.90, e=0.30, x_I=0.34202$):** $3{:}1$ ($p=5.04884$, $\Delta_E^{\rm tot}=1.8\times10^{-3}\%$, $\eta_E=9.0\times10^{-6}$) and $2{:}1$ ($p=6.12789$, $\Delta_E^{\rm tot}=2.3\times10^{-2}\%$, $\Delta_Q^{\rm tot}=1.2\times10^{-2}\%$, $\eta_E=1.15\times10^{-4}$) give $\Delta\Phi_{\rm pend}\sim10^{-8}$–$5\times10^{-6}$ rad and $\Delta\Phi_{\rm grad,1PA}\sim10^{-10}$–$10^{-8}$ rad; even the stronger $3{:}2$ resonance ($p=8.65334$, $\Delta_E^{\rm tot}=2.1\times10^{-1}\%$, $\Delta_E^H=10\%$, $\Delta_L^{\rm tot}=1.2\times10^{-2}\%$, $\Delta_Q^{\rm tot}=6.0\times10^{-2}\%$) gives only $\Delta\Phi_{\rm pend}\sim10^{-4}$ rad and $\Delta\Phi_{\rm grad,1PA}\sim10^{-6}$ rad, confirming that the *main* 1PA impact on resonances is the $\mathcal{O}(1)$ pre-resonance conservative phase shift altering the entry phase $\chi_0$.

---

## Files & Exact Reproduction Command

- `kerr_geodesics.py` — exact equatorial Kerr geodesics, $\mathcal{O}(y=e^2)$ expansions, separatrix, MPD $\chi_2$ shifts.
- `kerr_sn_solver.py` — first-principles spectral spheroidal harmonics & Sasaki–Nakamura $\mathcal{O}(e^0)+\mathcal{O}(e^2)$ solver.
- `two_timescale_1pa.py` — exact 1PA quadratures, Fubini kernels, LISA SciRD PSD, ISCO pole test.
- `resonance_1pa.py` — exact NLO transient-resonance matched asymptotics & `DOP853` verification.
- `generate_sn_grid.py`, `pn_eccentric_check.py`, `run_1pa_science.py` — drivers producing `data/*.json`.
- `ref_data/wasabi_schw_benchmarks.json` — compact MIT-licensed benchmark subset parsed from `BlackHolePerturbationToolkit/WaSABI` (DOI `10.5281/zenodo.16358046`).
- `data/kerr_sn_convergence.json`, `data/kerr_sn_flux_grid.json`, `data/pc000982_science_results.json`, `data/o_e4_and_pcrit.json`.

Exact reproduction (single thread, $<10$ min total, $<500$ MB RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-000982
python3 submission/PC-000982/kerr_geodesics.py
python3 submission/PC-000982/generate_sn_grid.py
python3 submission/PC-000982/run_1pa_science.py
python3 submission/PC-000982/pn_eccentric_check.py
```

## Weakest Step & Remaining Open Problem

- **Weakest step:** In `kerr_sn_flux_grid.json`, the grid uses `l_max=5` (`rel_inf=3.38e-3` at $p=6.25$ down to `1.17e-5` at $p=26$) and a `log(r-r_+)` spline (`rel_hor=3.4e-7`–`6.1e-7` vs `WaSABI SMRfluxdata2025`), shifting $p_{\rm crit}(0)$ by $\sim0.066$ (`6.614` vs `6.6799` at `l_max=7`), and the horizon-backreaction phase $2\Delta\Phi_{\mathcal{H}}$ omits $\delta a^{(1)}\partial_a\mathcal{F}_E^{(0)}$ and $-2\mathcal{F}_E^{(0)}\delta M^{(1)}$. In `pn_eccentric_check.py`, the earlier truncated `d_ln_x=-1+2/p` (missing $+6/p^2+\dots$) caused nearly half of the `diff=0.054` residual at $p=40$ against 1.5PN (with exact `d(ln x)/dy` from `kerr_y_expansion` and 1PN `e_t^2/y=1-6/p+1/p^2`, the remaining $\mathcal{O}(1/p^2)$ residual is 2PN; by contrast, extending `rs_out: 500 -> 2000` moves `FE2/FE0` at $p=40$ by only `4.19e-4`).
- **Still open for full `PC-000982`:** Strong-field Kerr dissipative 2GSF fluxes (circular, eccentric, and inclined), complete 1GSF conservative frequency shifts across Kerr $(a,p,e,x_I)$, unified 1PA secondary-spin evolution, exact transition-to-plunge matching beyond the $\delta p\sim e$ small-$e$ breakdown, and full Bayesian LISA global-fit accuracy validation.
