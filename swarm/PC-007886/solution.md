# PC-007886: Statistical Distinguishability Test for a Broad $\rho/\omega$-Like Excitation Above the Chiral Crossover

## Executive Summary & Exact Answer

**Question (PC-007886):** Can a quantitative feature of measured low-mass dilepton emission identify a broad $\rho$-like excitation specifically from matter above the chiral crossover ($T > T_{\rm ch} \approx 155$ MeV), compared to thermal partonic annihilation folded through the evolving fireball, after accounting for freeze-out decays, cooler hadronic thermal radiation, and switching/cocktail uncertainties?

**Answer (calibrated 2+1D fireball + lattice-constrained non-straw-man test):** **Yes, conditionally — and only in a specific multi-differential observable and future precision regime, not with current data or integrated spectra.**

When the broad $\rho/\omega$-like excitation ($T_{\rm ch} < T < T_{\rm max}$, with approximate $\mathrm{SU}(4)$ partner weight $C_\omega / C_\rho = 1/9$ per Glozman 2023) is constrained **not** to be a straw-man additive bump, but to obey positivity, the exact subtracted vector sum rule (Brandt et al. 2016 Eq. 13), unchanged electrical conductivity, UV continuum restoration, and continuum-extrapolated lattice Euclidean vector correlator bounds ($\max_{\tau T\in[0.2,0.5]}|\Delta G_{ii}|/G_{ii} \le 0.0015$, nearly an order of magnitude tighter than lattice errors), the following quantitative conclusions hold for our fiducial benchmark ($m_\rho^* = 0.775$ GeV, $\Gamma_\rho = 0.35$ GeV, $A_\rho/\rho_{H_0}(m_\rho^*) = 0.5$, $T_{\max} = 3 T_{\rm ch} = 0.465$ GeV, central Pb–Pb $\sqrt{s_{\rm NN}} = 5.02$ TeV, conservative isotropic spin-1 polarization $\lambda_\theta^{\rm HX',\rho}=0$, marginalized over $T_{\rm sw}\in[150,175]$ MeV, $\alpha_{\rm QGP}$, $\alpha_{\rm had}$, $\Delta\Gamma_{\rm had}$, and $\alpha_{\rm fo\rho}$):

1. **Current experiments cannot distinguish $H_1^*$ from $H_0$:** Against real ALICE Run 2 central Pb–Pb 5.02 TeV excess data (`ins2693299`, Table 2, with proper rapidity-integrated single-electron acceptance), $\chi^2(H_0)=1.305$ and $\chi^2(H_1^*)=1.280$ ($\Delta\chi^2 = -0.026$, 7 bins). At an optimistic current-like 30% per-bin yield error, $A_\rho=0.5$ yields only $\Delta\chi^2_{\rm marg} = 1.62$–$1.71$ ($\approx 1.3\sigma$); current data begin constraining only $A_\rho \gtrsim 1.1$–$1.2$ ($\Delta\chi^2_{\rm marg} = 8.47$–$9.82$).
2. **Conventional integrated observables fail:**
   - $p_T$-integrated $dN/dM$ ($M\in[0.3,1.5]$ GeV): at ALICE 3-like $\sigma_{\rm rel}=8\%$, $\Delta\chi^2_{\rm raw}=8.94 \to \Delta\chi^2_{\rm Fisher}=2.41$ ($\Delta\chi^2_{\rm prof}=2.36$), degeneracy retention $\eta_{\rm deg}=0.269$; requires $\sigma_{\rm rel} \le 3.14\%$ for $3\sigma$.
   - Effective inverse-slope temperature $T_{\rm eff}(M)$ ($0.4<p_T<1.9$ GeV, exact OLS delta-method errors): $\Delta\chi^2_{\rm marg}=0.08$ (requires $\sigma_{\rm rel}\le 0.50\%$ for $3\sigma$) — essentially blind because the sum-rule-compensating mass dipole cancels radial-flow-weighted $m_T$ slopes.
3. **Optimal multi-differential discriminator:** The **mass-and-$p_T$-differential yield combined with helicity-frame polarization** $(d^2N/dM\,dp_T,\ \lambda_\theta^{\rm HX}(M,p_T))$ on **cocktail-subtracted excess** breaks the $T_{\rm sw}$/normalization degeneracy:
   - At ALICE 3 projected precision ($\sigma_{\rm rel}=8\%$ yield, $\sigma_\lambda=0.05$ polarization):
     - **Isotropic spin-1 $\rho/\omega$ ($\lambda_\theta^{\rm HX',\rho}=0$, most conservative):** $\Delta\chi^2_{\rm raw}=67.35 \to \Delta\chi^2_{\rm Fisher}=14.53$, $\Delta\chi^2_{\rm prof}=14.98$ (**$3.87\sigma$**; $\sigma_{\rm req}^{(3\sigma)}=10.65\%$, $\sigma_{\rm req}^{(5\sigma)}=5.90\%$). Notice **super-additivity**: yield alone gives $11.09$, polarization alone gives $2.22$ (sum $13.31$), combined gives **$14.53$** ($+1.22$ pure degeneracy-breaking gain!). Under the NLO polarization Ward-identity ablation $c_L \in [0, 2]$, combined $\Delta\chi^2_{\rm Fisher}$ spans **`[11.49, 15.87]`** (lambda-only `[0.27, 2.75]`).
     - **P-wave $\pi\pi$-like $\rho/\omega$ (Speranza–Jaiswal–Friman Eq. 18):** $\Delta\chi^2_{\rm Fisher}=23.80$, $\Delta\chi^2_{\rm prof}=24.90$ (**$4.99\sigma$**; $\sigma_{\rm req}^{(3\sigma)}=14.15\%$).
     - **In-medium $L$-split $\rho/\omega$ (Seck-like longitudinal dip):** $\Delta\chi^2_{\rm Fisher}=33.71$, $\Delta\chi^2_{\rm prof}=35.44$ (**$5.95\sigma$**; $\sigma_{\rm req}^{(3\sigma)}=17.19\%$).
   - **Exact SVD-whitened mass-slope shape `slope_M`** strictly obeys the Data Processing Inequality: `raw=47.70, Fisher=10.62, prof=9.90, eta_deg=0.223` vs full `ln(d^2N/dMdpT)` `raw=55.40, Fisher=11.91, prof=11.40, eta_deg=0.215` (retaining 89.2% of marginalized log-yield Fisher information, mathematically identical to per-$p_T$-bin demeaned $\ln y$).
   - **Exact optimal $(M,p_T)$ bins** (leave-one-bin-out marginal Fisher information): the **$\rho$-mass shoulders at high $p_T$** — $(M=0.85, p_T=2.60)$ GeV ($\Delta I_{\rm eff}=1.077$), $(0.70, 2.60)$ ($\Delta I_{\rm eff}=0.943$), $(0.60, 2.60)$ ($\Delta I_{\rm eff}=0.578$, nearly pure polarization shift $\Delta\lambda_\theta^{\rm HX}=-0.052$), and $(0.85, 2.00)$ ($\Delta I_{\rm eff}=0.503$) — avoid the narrow vacuum/hadronic $\rho$ pole at $M=0.775$ GeV while leveraging the low-mass high-$p_T$ anchor $(0.30, 2.60)$ ($\Delta I_{\rm eff}=0.448$, $\lambda_\theta^{\rm HX}=+0.849$) to pin down $(T_{\rm sw}, \alpha_{\rm QGP})$.
4. **Scope & key sensitivity caveats:** At $T_{\max}=2.5\,T_{\rm ch}$ ($0.388$ GeV), ALICE 3 combined $\Delta\chi^2_{\rm Fisher}$ drops from $14.53$ to $8.26$ ($2.87\sigma$); at $T_{\max}=2.0\,T_{\rm ch}$ ($0.310$ GeV), it drops to $4.34$ ($2.08\sigma$). Cocktail subtraction is mandatory: on inclusive yields (grid mean excess fraction $f_{\rm exc}=0.333$, with unpolarized cocktail dilution in `lambda_HX`), `d2N/dMdpT` falls to $\Delta\chi^2_{\rm Fisher}=1.91$, `lambda_HX` to $0.98$, and `combined_yield_pol` to $3.08$ ($\sigma_{\rm req}^{(3\sigma)}=4.02\%$). All results use a calibrated 2+1D isentropic cylindrical fireball and constrained spectral ansatz — **not** full 3+1D viscous hydrodynamics + UrQMD/SMASH afterburner or pre-equilibrium kinetic theory.

---

## 1. Hypotheses and Non-Straw-Man Lattice Constraints

### 1.1 Exact Normalization and Free-Field Benchmarks
We adopt the single-flavor unit-charge vector spectral function convention of Ding et al. (`1604.06712` Eq. 11) and Brandt et al. (`1512.07249` Eq. 16), $\rho_V(\omega, k) = -2\operatorname{Im}\Pi_{R,\mu}^{\ \mu}(\omega,k) = 2\rho_T + \rho_L$, giving the massless-$N_f=3$ ($C_{\rm em}=\sum_f Q_f^2 = 2/3$) thermal dilepton rate:
$$\frac{dN_{e^+e^-}}{d^4x\,d^4q} = \frac{\alpha_{\rm em}^2 C_{\rm em}}{6\pi^3 M^2} L(M)\,n_B(q_0; T)\,\rho_V(\omega, k; T)\,\frac{1}{(\hbar c)^4}\quad[\text{GeV}^{-4}\text{fm}^{-4}].$$
For free massless quarks at $k=0$, $\rho_V^{\rm free}(\omega,T) = \frac{3}{2\pi}\omega^2\tanh(\omega/(4T))$ and $\rho_{ii}^{\rm free} = 2\pi T^2\omega\delta(\omega) + \rho_V^{\rm free}$. Exact analytical checks verified in `spectral_models.py` and `run_analysis.py`:

| Quantity | Computed | Exact Analytic / Lattice Reference |
|---|---:|---:|
| $G_V^{\rm free}(\tau T = 0.50)$ | `2.0000000000` | `2.0` exact |
| $G_V^{\rm free}(\tau T = 0.25)$ | `9.4247735301` | — ($G_{ii}^{\rm free}/G_V^{\rm free}=1.1061$) |
| $G_V^{(2),\rm free}$ | `110.5395692922` | $56\pi^2/5 = 110.5395692922$ |
| $R_{ii}^{(4,2),\rm free} = G_V^{(4)}/(12 G_V^{(2)})$ | `10.4067257290` | Ding 2016 Table 3: `10.070(108)`–`10.287(120)` |
| Full-$4\pi$ single-$e$ acceptance ($\lambda=-1,0,+1$) | `1.000000000000` | `1.0` exact (unit-tested in `run_analysis.py`) |
| Euler-rotation HX $\lambda_\theta$ vs 1M MC boost | `+0.35342` vs `+0.35126` | `|diff| = 0.00216` (stat. noise) |

### 1.2 Baseline $H_0$: Published Ghisoiu–Laine NLO+LPM Rate (Not LO Born!)
Using the live public tabulated 3-flavor QCD thermal dilepton rate from Ghisoiu & Laine (`1407.7955`, `www.laine.itp.unibe.ch/dilepton-lpm/mesh_full.dat`, $23\times 42\times 34$ grid over $T\in[0.18,1.0]$ GeV, $M\in[0.05,3.0]$ GeV, $k\in[0.033,15.033]$ GeV, $\Lambda_{\overline{\rm MS}}=360$ MeV), we interpolate $K_{\rm full}=R_{\rm full}/R_{\rm Born}$ in $(\log T,\log M,k)$. Systematic variants packaged in `data/laine_rates_compact.npz`:
- `nlo`: strict NLO (`1310.0164`, `mesh_nlo.dat`, without LPM resummation);
- `wexp`: `mesh_full.dat` plus the Ghiglieri–Moore $\mathcal{O}(g)$ soft correction (`1410.4203`, `mesh_nlolpm_w_exp.dat`);
- `born`: LO Born rate (used **only** for the straw-man audit, proving `max|NLO+LPM - LO_Born|/LO_Born = 8.93x` across our ALICE fireball grid — confirming that a toy LO Born vs Breit–Wigner test is fatally invalid!).

**Lattice correlator audit of $H_0$ (`laine_vs_ding_check`):** Confirming Jackson & Laine (`1910.09567`), naively continuing `mesh_full.dat` from its lowest tabulated $k=0.033$ GeV down to $\omega < 0.2$ GeV produces an unphysically large soft tail relative to the continuum quenched lattice vector correlator:

| $T$ [GeV] | `Laine` $G_{ii}(0.5)/G_V^{\rm free}(0.5)$ | `Ding` 2016 fit (`1.5 Tc`) | `Ding` 2010 target ($1.142\times 0.897\times 1.5$) | Implied $\sigma_{\rm el}/(C_{\rm em}T)$ (Laine $w=0.05$ vs Ding) |
|---:|---:|---:|---:|---:|
| 0.20 | 3.7110 | 1.5198 | `1.5366 ± 0.013` | 3.82 vs `0.2661` |
| 0.27 | 2.9055 | 1.5198 | `1.5366 ± 0.013` | 3.55 vs `0.2661` |
| 0.35 | 2.6787 | 1.5198 | `1.5366 ± 0.013` | 4.07 vs `0.2661` |
| 0.50 | 2.5888 | 1.5198 | `1.5366 ± 0.013` | 5.55 vs `0.2661` |

Our Ding et al. (2016) Eq. (10) & Table 4 parametrization ($\sigma/(C_{\rm em}T)=0.266(48)$, $\Gamma/T=3.33(89)$, $c_{\rm BW}T/\Gamma=0.445(80) \implies c_{\rm BW}=1.4819$, $k=0.040(7)$, $\chi_q/T^2=0.897(12)$) simultaneously matches **every** continuum lattice observable within $\le 1.2\sigma$:
- $\sigma_{\rm el}/(C_{\rm em}T) = 0.2661$ vs Table 4 `0.266(48)` (0.04%!),
- $\Delta_{ii} = 1.2027$ vs Ding 2016 Table 3 `1.200(9)` ($0.3\sigma$),
- $R_{ii}^{(4,2)} = 10.120$ vs Ding 2016 Table 3 `10.205(73)` ($1.2\sigma$; and `10.199` after adding $H_1^*$!),
- $R_{ii}(0.25)/1.106 = 1.1683$ vs Ding 2010 Table 4 `1.172(7)` ($0.5\sigma$),
- $R_{ii}(0.50)/1.500 = 1.1307$ vs Ding 2010 Table 4 `1.142(9)` ($1.2\sigma$; `Gii(0.5)/GVf = 1.5198` vs `1.5366`).

### 1.3 Alternative $H_1^*$: Optimal Lattice-Twin Broad $\rho/\omega$ Excitation
Following Glozman (`2209.10235`, Sec. 14), for $T_{\rm ch} < T < T_{\rm max}$ (smooth envelope $f_{\rm CS}(T) = \frac{1}{2}[1+\tanh((T-0.155)/0.012)] \cdot \frac{1}{2}[1-\tanh((T-T_{\max})/0.030)]$, default $T_{\max}=3T_{\rm ch}=0.465$ GeV), we add a broad relativistic odd Breit–Wigner $\rho$-like resonance plus its $\mathrm{SU}(4)$ $\omega$-like partner ($C_\omega/C_\rho = 1/9$, factor $10/9$), behaving as $\propto \omega^2\tanh(\omega/(4T)) \sim \omega^3$ as $\omega\to 0$ (strictly zero conductivity shift!). To avoid any straw-man bias, for every $(T, m_\rho^*, \Gamma_\rho, A_\rho)$ we solve a convex SLSQP optimization over 8 smooth log-normal compensation modes $\phi_j(\omega)$ (vanishing as $\omega^3$ at IR and $e^{-(\omega/7)^4}$ at UV) minimizing $\max_{\tau T \in [0.2, 0.5]}|G_{ii}^{(H_1)} - G_{ii}^{(H_0)}|/G_V^{\rm free}$ subject to:
1. **Exact subtracted vector sum rule** (Brandt et al. `1512.07249` Eq. 13): $\int_0^\infty \frac{d\omega}{\omega}\,\delta\rho_{ii}(\omega;T)=0$ (satisfied to $\le 5.48\times 10^{-16}$!);
2. **Exact positivity** against the minimum of both Laine and Ding baselines: $\rho_{H_1^*} \ge 0.05\,\rho_{\min} > 0$;
3. **Exact conductivity preservation:** $\delta\sigma_{\rm el} = 0$ identically;
4. **Euclidean correlator matching:** across all 17 audited $(T,\Gamma,A_\rho)$ cases (`T=0.18..0.45`, `Gamma=0.25..0.50`, `A_rho=0.3..0.8`), $\max|\Delta G_{ii}/G_{ii}|_{\rm Ding} \le \mathbf{0.0015}$ (0.15%; only **0.06%** at fiducial $T=0.27, A_\rho=0.5, \Gamma=0.35$, Fig. 1(b)). Even at $A_\rho=1.2, \Gamma=0.50$, $\max|\Delta G/G|_{\rm Ding} = 0.0018$ (0.18%).

*Finite-$k$ ansatz note:* `eval_delta_rho_k` keeps the $\rho/\omega$ peak Lorentz-invariant in $M$ while scaling the compensation gently with Born $k$-dependence `kmod` $\in[0.5,1.5]$; because `comp0 * kmod != pk0`, the fixed-$M$ integral of $\delta\rho_V(M, k)$ drifts by $\sim -25\%$ at $k=2$ GeV (a documented ansatz limitation; exact lattice constraints at $k>0$ would require finite-momentum correlator reconstruction).

### 1.4 Polarization Models in the Local Helicity Frame ($\mathrm{HX'}$)
- **QGP $H_0$:** Decomposes $\rho_V = \rho_{\rm Born} + (K-1)\rho_{\rm Born}$. The Born part uses exact thermal phase-space integration of Speranza, Jaiswal, Friman (`1802.02479` Eqs. 14–16), giving $\lambda_\theta^{\rm HX',Born} = (3\langle c^2\rangle-1)/(3-\langle c^2\rangle) \in [-0.05, 0]$. The NLO/LPM radiative piece respects the conserved-current real-photon Ward identity $\rho_L^{\rm rad}/\rho_T^{\rm rad} = M^2/(M^2 + c_L k^2) \implies \lambda_\theta^{\rm HX',rad} = c_L k^2/(2M^2 + c_L k^2) \to +1$ as $M/k\to 0$ (nominal $c_L=1.0$, ablated across $c_L\in\{0.0, 0.5, 2.0\}$!). The resulting positive $\lambda_\theta^{\rm HX}$ agrees qualitatively with the full 3+1D iEBE-MUSIC NLO calculation of Gao et al. (`2605.30180`).
- **Broad $\rho/\omega$ in $H_1^*$:** Three scenarios tested: (P1) `isotropic_vec` ($\rho_T=\rho_L$, $\lambda_\theta^{\rm HX',\rho}=0$, conservative baseline); (P2) `pwave_pipi` (exact `1802.02479` Eq. 18, $\lambda_\theta^{\rm HX',\rho}=(1-3\langle c^2\rangle)/(1+\langle c^2\rangle)\approx -0.10$ to $-0.14$); (P3) `inmed_split_L` (heat-bath $L>T$ splitting peaking at $-0.30\,k^2/(k^2+0.6^2)$ at $M=m_\rho^*$).
- **Hadronic phase ($T<T_{\rm sw}$) & freeze-out $\rho$:** Rapp–Wambach / van Hees VMD $\rho+\omega+\phi$ (exact PDG $\Gamma_{V\to ee}$ normalization) with thermal meson + baryon-density broadening $\Gamma_{\rm med}(T,\mu_B)$ and chiral-mixing $4\pi$ continuum above $1.05$ GeV; polarization combines `1802.02479` Eq. 18 $\pi\pi$ + soft transverse scattering + baryon-resonance longitudinal dip calibrated to Seck et al. (`2309.03189` Fig. 1). Freeze-out vacuum $\rho$ uses a $1.0$ fm/$c$ shell at exact $T_{\rm fo}$ (with nuisance multiplier $\alpha_{\rm fo}\in[0.3,2.0]$).

---

## 2. Fireball Calibration Against Real HEPData / Published Measurements

Using a 2+1D isentropic cylindrical fireball ($V(\tau)/d\eta_s = \pi R(\tau)^2\tau$, $R(\tau)=R_0+\frac{1}{2}a_\perp(\tau-\tau_0)^2$, lattice-crossover-inspired $s(T,\mu_B)$ giving $s/T^3=9.84$ at 155 MeV and $15.86$ at 200 MeV — slightly above HotQCD $\sim 6.6 / 13$, absorbed into $\tau_{\rm fo}/T_0$ calibration — exact covariant 4-vector projection $\cos\zeta = (M/k)(u\cdot Z_{\rm HX/CS})$ transformed via $\lambda_{\rm lab} = \lambda'(3\cos^2\zeta-1)/(2+\lambda'\sin^2\zeta)$ and Seck et al. Eq. 7–8 $1/(3+\lambda)$ weighting), we compare directly against three experiments (Fig. 2):

| System | $T_0$ [MeV] | $\tau_{\rm fo}$ [fm/$c$] | Real Data Reference | Fit Quality / Comparison |
|---|---:|---:|---|---|
| **ALICE Pb–Pb 5.02 TeV (0–10%)** | 488.5 | 19.52 | HEPData `ins2693299` Table 2 (7 bins, exact $\int_{-0.8}^{0.8} dy\,\mathrm{acc}(y)$) | $\chi^2(H_0)/n = \mathbf{1.305/7}$; $\chi^2(H_1^*)=1.280/7$ ($\Delta\chi^2=-0.026$) |
| **STAR Au–Au 54.4 GeV (0–80%, eff.)** | 321.9 | 11.49 | HEPData `ins2755369` Table 4 (14 bins, $0.25\text{–}2.5$ GeV) | $\chi^2(H_0)/n = 16.31/14$; model $T_{\rm IMR}=202.7$ MeV vs STAR $287\text{–}303$ MeV |
| **STAR Au–Au 27 GeV (0–80%, eff.)** | 279.5 | 9.95 | HEPData `ins2755369` Table 3 (12 bins) | $\chi^2(H_0)/n = 18.42/12$; model $T_{\rm IMR}=184.0$ MeV vs STAR $274\text{–}280$ MeV |
| **NA60 In–In 17.3 GeV ($dN_{\rm ch}/d\eta>30$)** | 268.0 | 9.10 | Arnaldi `0812.3100` Table 1 / Seck `2309.03189` Fig. 3 (CS) | $0.4\text{–}0.6$: `-0.084` vs `-0.10±0.24`; $0.6\text{–}0.9$: `-0.013` vs `-0.13±0.12` (Seck: `-0.04, +0.01`) |

*Honest calibration note:* In STAR 27 and 54.4 GeV, our cooling-integrated thermal fireball produces a lower $T_{\rm IMR}$ ($184/203$ MeV) than STAR's exponential fit ($274\text{–}303$ MeV), reflecting omitted pre-equilibrium/high-$T$ radiation (cf. `2611.23506` and `2603.24219`). In ALICE 5.02 TeV, every single excess bin in Table 2 agrees within $<0.7\sigma$ with zero arbitrary normalization factor.

---

## 3. Observable Comparison & Nuisance Marginalization (ALICE 5.02 TeV)

Nuisance vector (excess): $\vec{\theta} = (T_{\rm sw}\in[150,175]\text{ MeV},\ \alpha_{\rm QGP},\ \alpha_{\rm had},\ \Delta\Gamma_{\rm had},\ \alpha_{\rm fo})$ with Gaussian priors $\vec{\sigma}_\theta = (0.0125\text{ GeV},\ 0.25,\ 0.20,\ 0.25,\ 0.35)$ (plus $\alpha_{\rm cock}\in[0.6,1.4]$, $\sigma_{\rm cock}=0.12$ matching ALICE's published cocktail systematic for inclusive fits). Evaluated on the $12\times 6$ grid ($M\in[0.30,1.50]$ GeV, $p_T\in[0.30,2.60]$ GeV) using a tightened 7-point `Tsw_grid=[0.148,0.1525,0.157,0.160,0.1645,0.1695,0.176]` at the ALICE 3 benchmark ($\sigma_{\rm rel}=8\%$ yield, $\sigma_\lambda=0.05$ polarization; fiducial $H_1^*$: $A_\rho=0.5$, $\Gamma_\rho=0.35$ GeV, $T_{\max}=3T_{\rm ch}$):

| Scenario / Observable (excess) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\eta_{\rm deg}$ | $\sigma_{\rm req}^{(3\sigma)}$ | $\sigma_{\rm req}^{(5\sigma)}$ |
|---|---:|---:|---:|---:|---:|---:|
| **`isotropic_vec`: `dNdM`** ($p_T$-int.) | 8.94 | 2.41 | 2.36 | 0.269 | 3.14% | 1.77% |
| **`isotropic_vec`: `dNdM_pol1d`** | 9.44 | 2.50 | 2.47 | 0.265 | 3.24% | 1.83% |
| **`isotropic_vec`: `Teff(M)`** (exact OLS err.) | 0.08 | 0.08 | 0.08 | 0.982 | 0.50% | 0.27% |
| **`isotropic_vec`: `lambda_HX(M, pT)`** | 15.36 | 2.22 | 2.10 | 0.145 | 2.65% | 1.45% |
| **`isotropic_vec`: `d2N_dMdpT`** | 51.99 | 11.09 | 11.13 | 0.213 | 9.09% | 5.04% |
| **`isotropic_vec`: `ln_d2N_dMdpT`** | 55.40 | 11.91 | 11.40 | 0.215 | 9.48% | 5.25% |
| **`isotropic_vec`: `slope_M` (SVD full-cov.)** | 47.70 | 10.62 | 9.90 | 0.223 | 8.84% | 4.93% |
| **`isotropic_vec`: `combined_yield_pol`** | **67.35** | **14.53** | **14.98** | **0.216** | **10.65%** | **5.90%** |
| **`pwave_pipi`: `lambda_HX(M, pT)`** | 34.78 | 6.73 | 6.40 | 0.193 | 6.31% | 3.05% |
| **`pwave_pipi`: `combined_yield_pol`** | **86.77** | **23.80** | **24.90** | **0.274** | **14.15%** | **7.79%** |
| **`inmed_split_L`: `lambda_HX(M, pT)`** | 51.98 | 11.65 | 11.24 | 0.224 | 9.90% | 4.39% |
| **`inmed_split_L`: `combined_yield_pol`** | **103.97** | **33.71** | **35.44** | **0.324** | **17.19%** | **9.43%** |

*Data Processing Inequality verified:* Exact SVD-whitened `slope_M = -d ln y / dM` projects onto the rank-$(n_M-1)$ non-null subspace of $D D^T$ (mathematically identical to per-$p_T$-bin demeaned $\ln y$), yielding `47.70 / 10.62 / 9.90`, strictly bounded by `ln_d2N_dMdpT` (`55.40 / 11.91 / 11.40`) and retaining 89.2% of marginalized log-yield Fisher information.

**Cocktail subtraction impact (inclusive, properly cocktail-diluted polarization):** Using ALICE's actual cocktail (Table 1 minus Table 2 converted via proper $y$-integrated acceptance, grid mean excess fraction $f_{\rm exc}=0.3327$, $\sigma_{\rm cock}=12\%$, adding unpolarized cocktail weight `a_cock * cock_2d / 3.0` to `w_sum`; Dalitz decay polarization is neglected as a small caveat):

| Inclusive Observable ($\sigma_{\rm cock}=12\%$) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\sigma_{\rm req}^{(3\sigma)}$ |
|---|---:|---:|---:|---:|
| `isotropic_vec`: `dNdM` | 0.43 | 0.31 | 0.31 | 0.73% |
| `isotropic_vec`: `d2N_dMdpT` | 3.61 | 1.91 | 1.86 | 2.75% |
| `isotropic_vec`: `slope_M` (SVD full-cov.) | 3.44 | 1.91 | 1.85 | 2.76% |
| `isotropic_vec`: `lambda_HX` (diluted) | 2.66 | 0.98 | 0.99 | 0.93% |
| `isotropic_vec`: `combined_yield_pol` (diluted) | 6.28 | 3.08 | 3.05 | 4.02% |
| `pwave_pipi`: `combined_yield_pol` (diluted) | 9.06 | 4.80 | 4.81 | 5.41% |
| `inmed_split_L`: `combined_yield_pol` (diluted) | 11.52 | 6.49 | 6.54 | 6.56% |

Accurate cocktail subtraction is therefore indispensable even at ALICE 3 precision.

**Single-electron acceptance check:** Applying ALICE's $|\eta_e|<0.8$, $p_{T,e}>0.2$ GeV filter (with exact $4\pi=1.0$ verified) at fixed 8% per-bin precision gives $\Delta\chi^2_{\rm raw}=51.92$, $\Delta\chi^2_{\rm Fisher}=11.08$ (71 active bins, vs `51.99 / 11.09` in $4\pi$) — virtually unchanged in the systematic-dominated regime.

---

## 4. Optimal $(M, p_T)$ Window, Parameter Reach, and Ablations

### 4.1 Leave-One-Bin-Out Optimal Kinematic Window (Fig. 4a)
- Full grid (`0.3–1.5` GeV, all $p_T$): `raw=67.35, fisher=14.53, eta_deg=0.216`
- **`LMR_peak` (`0.60–1.05` GeV, $p_T\ge 1.0$ GeV, only 20/72 bins):** `raw=24.09, fisher=7.17`, **`eta_deg=0.298`** (highest nuisance resistance — 38% higher than full grid, 41% higher than low-$p_T$!)
- `low_pT` (`0.30–1.50` GeV, $p_T<1.0$ GeV): `raw=18.92, fisher=4.01, eta_deg=0.212` (swamped by hadronic $\rho$ and $T_{\rm sw}$).
- **Top 6 individual bins by $\Delta I_{\rm eff}$ (`isotropic_vec`):**
  1. $(M=0.850,\ p_T=2.60)$: $\Delta I_{\rm eff}=1.077$ ($\Delta Y/Y=+4.64\%$, $\lambda_0=+0.235$, $\Delta\lambda=-0.056$)
  2. $(M=0.700,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.943$ ($\Delta Y/Y=+6.15\%$, $\lambda_0=+0.296$, $\Delta\lambda=-0.061$)
  3. $(M=0.600,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.578$ ($\Delta Y/Y=+0.70\%$, $\lambda_0=+0.434$, $\Delta\lambda=-0.052$ — polarization-dominated!)
  4. $(M=0.850,\ p_T=0.30)$: $\Delta I_{\rm eff}=0.511$ ($\Delta Y/Y=+8.14\%$)
  5. $(M=0.850,\ p_T=2.00)$: $\Delta I_{\rm eff}=0.503$ ($\Delta Y/Y=+4.75\%$, $\lambda_0=+0.164$, $\Delta\lambda=-0.044$)
  6. $(M=0.300,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.448$ ($\Delta Y/Y=-0.49\%$, $\lambda_0=+0.849$, $\Delta\lambda=-0.007$ — **internal QGP anchor** pinning $(T_{\rm sw},\alpha_{\rm QGP})$!)

### 4.2 Scan Over $(\Gamma_\rho, A_\rho)$ and Cross-Energy Comparison (Fig. 4b)

| $\Gamma_\rho$ [GeV] | $A_\rho/\rho_{H_0}$ | $\max|\Delta G/G|_{\rm Ding}$ (270 MeV) | $\Delta\chi^2_{\rm A3,y2d}$ | $\Delta\chi^2_{\rm A3,comb}$ | $\Delta\chi^2_{\rm cur30,y2d}$ | $\sigma_{\rm req}^{(3\sigma)}$ (comb) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0001 / 0.0002 / 0.0004 / 0.0006 / 0.0010 | 0.66 / 2.64 / 7.33 / 18.77 / 42.23 | 0.77 / 3.06 / 8.44 / 21.50 / 48.25 | 0.13 / 0.53 / 1.47 / 3.76 / 8.47 | 1.96% / 4.15% / 7.67% / 15.29% / 29.94% |
| 0.35 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0006 / 0.0010 / 0.0014 | 1.00 / 3.99 / 11.09 / 28.40 / 63.89 | 1.33 / 5.27 / 14.53 / 36.86 / 82.33 | 0.15 / 0.61 / 1.71 / 4.37 / 9.82 | 2.81% / 5.92% / 10.65% / 20.10% / 36.93% |
| 0.50 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0007 / 0.0012 / 0.0018 | 1.00 / 3.99 / 11.09 / 28.38 / 63.86 | 1.69 / 6.73 / 18.53 / 46.99 / 105.04 | 0.15 / 0.58 / 1.62 / 4.16 / 9.36 | 3.24% / 6.81% / 12.24% / 23.02% / 41.47% |

**Cross-energy reach (at 8% yield / 0.05 pol, fiducial $H_1^*$):** ALICE 5.02 TeV (`QGP_frac[0.6–1.0]=0.50`, `y2d=11.09`, `comb=14.53`, `eta=0.216`) significantly outperforms STAR 54.4 (`0.36`, `5.79`, `8.45`, `0.279`), STAR 27 (`0.33`, `3.52`, `6.56`, `0.303`), and NA60 17.3 (`0.43`, `4.27`, `8.65`, `0.311`) because higher $T_0$ keeps the fireball longer inside $T_{\rm ch} < T < 3T_{\rm ch}$.

### 4.3 Systematic Ablations (Fiducial ALICE 3: 8% / 0.05)

| Variation | `y2d` | `lam` | `comb` | `eta_deg` |
|---|---:|---:|---:|---:|
| Baseline (`full`, $c_L=1.0$, $T_{\max}=3T_{\rm ch}$, $\rho+\omega$, 7-pt `Tsw`) | 11.09 | 2.22 | 14.53 | 0.216 |
| $T_{\max}=2.5\,T_{\rm ch}$ (0.388 GeV) | 6.35 | 1.05 | 8.26 | 0.210 |
| $T_{\max}=2.0\,T_{\rm ch}$ (0.310 GeV) | 3.26 | 0.49 | 4.34 | 0.251 |
| $H_0$ + Ghiglieri–Moore $\mathcal{O}(g)$ (`wexp`) | 9.82 | 2.39 | 12.38 | 0.198 |
| $H_0$ strict NLO (`nlo`, no LPM) | 13.18 | 1.10 | 15.79 | 0.212 |
| Polarization $c_L=0.0$ (pure Born) / `0.5` / `2.0`* | 11.25 | 0.27 / 1.82 / 2.75 | 11.49 / 13.46 / 15.87 | 0.220 / 0.216 / 0.221 |
| $\rho$ only (no $\mathrm{SU}(4)$ $\omega$ partner) | 8.99 | 1.81 | 11.79 | 0.216 |
| Dropped mass $m_\rho^* = 0.65$ GeV | 23.00 | 2.96 | 32.22 | 0.310 |

*\*Note:* `c_L` ablations used a 5-point `Tsw_grid=[0.148,0.156,0.160,0.168,0.176]` (`y2d=11.25` vs `11.09` for 7-pt: only 1.4% interpolation residual). Crucially, `c_L=0.0` (no transverse NLO/LPM radiation) collapses the isotropic-$\rho$ polarization channel (`2.22 -> 0.27`), showing explicitly that **separated $(\rho_T,\rho_L)$ NLO+LPM tables** (not just $2\rho_T+\rho_L$) are needed to lock down the polarization gain!

---

## 5. Convergence Study (One Size Beyond Relied Grid)

1. **Fireball quadrature** at $(M=0.775, p_T=1.50)$ GeV, ALICE 5.02 TeV (`n_tau, n_r, n_phi, n_eta` with stretched even $\eta_s\in[0,2.5]$, periodic midpoint $\phi_r$, and exact $T_{\rm fo}$):

| Grid `(n_tau, n_r, n_phi, n_eta)` | $Y_{H_0}$ | $\delta Y/Y$ vs finest | $(Y_{H_1}-Y_{H_0})/Y_{H_0}$ | $\lambda_{H_0}^{\rm HX}$ | $\Delta\lambda^{\rm HX}$ |
|---|---:|---:|---:|---:|---:|
| `(20, 3, 6, 6)` | `8.105164e-03` | `+0.752%` | `+0.06853` | `+0.08797` | `-0.02806` |
| `(30, 4, 8, 9)` | `8.006837e-03` | `-0.470%` | `+0.07029` | `+0.09232` | `-0.02868` |
| **`(40, 5, 10, 12)` (relied)** | `8.035536e-03` | **`-0.113%`** | `+0.06784` | `+0.09092` | `-0.02805` |
| `(64, 8, 14, 18)` (one beyond) | `8.044666e-03` | `0.000%` | `+0.06712` | `+0.09088` | `-0.02787` |

   *(Independently cross-checked to `(96, 10, 18, 24)` by `verify-dense`: `-0.08%` in $Y_{H_0}$, `-0.00012` in $\Delta\lambda$; residual sharp-$T_{\rm sw}$-step jitter $\le 0.3\%$.)*

2. **Lattice-twin $\omega$ quadrature** at $T=0.27$ GeV, $A_\rho=0.5$, $\Gamma_\rho=0.35$ GeV:

| $n_\omega$ | $\delta\rho(m_\rho^*)$ [GeV$^2$] | Rel. diff vs `800` | $\max|\Delta G/G|_{\rm Ding}$ | sum-rule err | $R_{ii}^{(4,2)}$ |
|---:|---:|---:|---:|---:|---:|
| 150 | `0.097119` | `-1.336%` | `0.00059` | `1.53e-16` | `10.19921` |
| 250 | `0.097946` | `-0.497%` | `0.00059` | `3.75e-16` | `10.19926` |
| **400 (relied)** | `0.098259` | **`-0.179%`** | `0.00059` | `2.04e-16` | `10.19927` |
| 800 (one beyond) | `0.098434` | `0.000%` | `0.00059` | `4.77e-16` | `10.19928` |

3. **Profile-likelihood global optimum:** `n_restarts = 1, 3, 6` all converge to **`14.979340`** (8-digit identical; linearized Fisher `14.531446`).

---

## 6. Reproducibility and Files

All data, code, figures, and outputs live self-contained inside `submission/PC-007886/`:
- `data/`: `alice_T{1..5}.json` (`ins2693299`), `star_T{3..5}.json` (`ins2755369`), `laine_rates_compact.npz` (`1407.7955` + `1310.0164` + `1410.4203`), `lattice_constraints.json` (`1012.4963`, `1604.06712`, `1512.07249`), `na60_and_benchmarks.json` (`0812.3100`, `2309.03189`, `2512.10597`).
- `spectral_models.py`, `fireball_and_pol.py`, `run_analysis.py`.
- `results_summary.json`, `fig1_spectral_and_lattice.png`, `fig2_data_calibration.png`, `fig3_observables_H1_vs_H0.png`, `fig4_fisher_and_precision.png`.

Reproduce on 1 CPU core (~9.8 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007886/run_analysis.py
```

## 7. Prior Art, Scope Limits, and Weakest Step

- **Closest prior work:** Glozman (`2209.10235`, poses the problem qualitatively); Seck et al. (`2309.03189`, polarization formalism below/at $T_{\rm ch}$); Gao, Wu, Gale, Jackson, Jeon (`2412.15052`, `2605.30180`, 3+1D iEBE-MUSIC NLO dilepton polarization at LHC 5.02 TeV, without testing a broad $\rho/\omega$ above $T_{\rm ch}$); Wu et al. (`2611.23506`, SPS/RHIC iEBE-MUSIC + SMASH, flagging $\epsilon_{\rm sw}$ uncertainty); Stoecker, Satarov, Vovchenko (`2603.24219`, constant $T_{\rm IMR}$); ALICE (`2308.16704`) and STAR (`2402.01998`) measurements; Bailhache & Appelshäuser (`2512.10597`, ALICE 3 `<8%` target). None perform a lattice-correlator/sum-rule-constrained NLO+LPM vs broad-$\rho/\omega$ profile-likelihood/Fisher distinguishability test with $T_{\rm sw}$ marginalization.
- **Weakest step:** Because Laine's public `mesh_full.dat` tabulates only the trace $2\rho_T+\rho_L$ (not separated $\rho_T, \rho_L$), the NLO+LPM polarization uses a Ward-identity-consistent decomposition parametrized by $c_L$ (ablated in Sec. 4.3, shifting isotropic-$\rho$ combined $\Delta\chi^2$ over `[11.49, 15.87]` and `lambda_HX`-alone over `[0.27, 2.75]`). Additional scope limits: calibrated 2+1D isentropic fireball (no viscosity, event-by-event fluctuations, or pre-equilibrium emission, which `2605.30180` shows alters IMR polarization and which contributes to STAR's higher `T_IMR = 274–303 MeV` vs our `184–203 MeV`); `s/T^3` slightly above HotQCD (`9.84/15.86` vs `~6.6/13`); finite-$k$ `eval_delta_rho_k` ansatz (`~25%` fixed-$M$ integral drift at $k=2$ GeV); unpolarized cocktail approximation in inclusive polarization dilution; correlated bin-to-bin systematics beyond global nuisance scales; and quenched Ding 2011/2016 + $N_f=2$ Brandt 2016 lattice inputs rather than physical-mass $N_f=2+1$ continuum correlators.
