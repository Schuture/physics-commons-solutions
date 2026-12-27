# PC-007886: Statistical Distinguishability Test for a Broad $\rho/\omega$-Like Excitation Above the Chiral Crossover

## Executive Summary & Exact Answer

**Question (PC-007886):** Can a quantitative feature of measured low-mass dilepton emission identify a broad $\rho$-like excitation specifically from matter above the chiral crossover ($T > T_{\rm ch} \approx 155$ MeV), compared to thermal partonic annihilation folded through the evolving fireball, after accounting for freeze-out decays, cooler hadronic thermal radiation, and switching/cocktail uncertainties?

**Answer (calibrated 2+1D fireball + lattice-constrained non-straw-man test + count- and correlated-systematics ALICE 3 covariance model):** **Conditionally, at the $\sim 3\sigma$ borderline in a full 6-year multi-differential ALICE 3 program (not in current data or a 1-year midrapidity dataset), and with a modest ($1.6\text{--}1.8\times$ in $\Delta\chi^2$) rather than order-of-magnitude gain of 2D yield plus polarization over $p_T$-integrated $dN/dM$ under a consistent error model.**

When the broad $\rho/\omega$-like excitation ($T_{\rm ch} < T < T_{\max}$, with approximate $\mathrm{SU}(4)$ partner weight $C_\omega / C_\rho = 1/9$ per Glozman 2023) is constrained **not** to be a straw-man additive bump, but to obey positivity, the exact subtracted vector sum rule (Brandt et al. 2016 Eq. 13), unchanged electrical conductivity, UV continuum restoration, and continuum-extrapolated lattice Euclidean vector correlator bounds ($\max_{\tau T\in[0.2,0.5]}|\Delta G_{ii}|/G_{ii} \le 0.0015$), and when experimental uncertainties are derived from expected counts, exact single-electron acceptance-weighted polarization Cramér–Rao leverage, and bin-to-bin correlated systematics calibrated to the ALICE 3 Letter of Intent (`arXiv:2211.02491`, Sec. 3.3.3) and ALICE Run 2 (`arXiv:2308.16704`, Sec. 3.3 & Fig. 5) — propagated consistently from **one single $144\times 144$ 2D covariance matrix** $\Sigma_{\rm 2D}$ to every 1D and 2D observable — the following quantitative conclusions hold for our fiducial benchmark ($m_\rho^* = 0.775$ GeV, $\Gamma_\rho = 0.35$ GeV, $A_\rho/\rho_{H_0}(m_\rho^*) = 0.5$, $T_{\max} = 3 T_{\rm ch} = 0.465$ GeV, central 0–10% Pb–Pb $\sqrt{s_{\rm NN}} = 5.02$ TeV, conservative isotropic spin-1 polarization $\lambda_\theta^{\rm HX',\rho}=0$, marginalized over $T_{\rm sw}\in[150,175]$ MeV, $\alpha_{\rm QGP}$, $\alpha_{\rm had}$, $\Delta\Gamma_{\rm had}$, and $\alpha_{\rm fo\rho}$):

1. **Current experiments cannot distinguish $H_1^*$ from $H_0$:** Against real ALICE Run 2 central Pb–Pb 5.02 TeV excess data (`ins2693299`, Table 2, with proper rapidity-integrated single-electron acceptance), $\chi^2(H_0)=1.305$ and $\chi^2(H_1^*)=1.280$ ($\Delta\chi^2 = -0.026$, 7 bins). Under a Run 2-like correlated yield covariance ($\sigma_{\rm stat}=20\%$, $\sigma_{\rm syst}=25\%$ correlated across bins), $A_\rho=0.5$ yields only $\Delta\chi^2_{\rm Fisher} = 1.10\text{--}1.23$ ($\approx 1.1\sigma$), reaching $\Delta\chi^2_{\rm Fisher} = 6.33\text{--}7.06$ only at $A_\rho = 1.2$.
2. **ALICE 3 1-year midrapidity benchmark ($L_{\rm int} = 5.6\text{ nb}^{-1}$, $|\eta_e|<0.8$, LoI Sec. 3.3.3.1, Figs. 54–57) stays below $3\sigma$ for isotropic $\rho/\omega$:** Reproducing the ALICE 3 LoI 1D total uncertainty band of `6.0%–8.0%` across $0.4 \le M \le 1.3$ GeV outside the $\omega$ (`17.4%`) and $\phi$ (`11.2%`) peaks (median `6.93%`), the count-derived 2D per-bin polarization uncertainty is statistics-limited at $\sigma(\lambda_\theta^{\rm HX}) = 0.061\text{--}0.194$ (median `0.112`, roughly $2\text{--}3\times$ larger than an assumed `0.05`). Under this unified covariance model, conservative isotropic $\rho/\omega$ gives $\Delta\chi^2_{\rm prof} = 4.76$ ($2.18\sigma$) for 1D $dN/dM$, $6.57$ ($2.56\sigma$) for 2D $d^2N/dM\,dp_T$, $0.80$ ($0.90\sigma$) for $\lambda_\theta^{\rm HX}(M,p_T)$ alone, and **$7.44$ ($2.73\sigma$; Fisher $7.67$)** for combined $(d^2N/dM\,dp_T,\,\lambda_\theta^{\rm HX})$. Only the strongly polarized in-medium $L$-split scenario crosses $3\sigma$ in 1 year (`10.08`, $3.17\sigma$).
3. **Full 6-year multi-differential ALICE 3 program ($L_{\rm int} = 35\text{ nb}^{-1}$, $|\eta_e|<1.75$, LoI Sec. 3.3.3.2) reaches the $3\sigma$ borderline for conservative isotropic $\rho/\omega$ and $3.5\text{--}4.1\sigma$ for non-isotropic modes:** With $N_{\rm ev}^{0\text{--}10\%} = 2.70\times 10^{10}$ and wider rapidity acceptance, 2D polarization statistical errors drop to `0.014–0.042` (median `0.022`; total `0.035–0.079`, median `0.054` with a `0.03` acceptance/unfolding systematic), while propagated 1D $dN/dM$ errors remain `6.0%–7.9%` outside $\omega/\phi$ (median `6.80%`; `5.99%` at $M=0.70$ GeV). Under this single unified covariance matrix (strictly satisfying the Data Processing Inequality across all derived observables):
   - **Effective inverse slope $T_{\rm eff}(M)$** ($0.4<p_T<1.9$ GeV): $\Delta\chi^2_{\rm prof}=0.12$ ($0.35\sigma$; requires $11\times$ tighter errors, $\kappa_{\rm req}^{(3\sigma)} = 0.09$) — genuinely blind because the sum-rule mass dipole cancels radial-flow-weighted $m_T$ slopes.
   - **$p_T$-integrated $dN/dM$** (1D, propagated from $\Sigma_{\rm 2D}$): $\Delta\chi^2_{\rm raw}=15.48 \to \Delta\chi^2_{\rm Fisher}=5.51$, $\Delta\chi^2_{\rm prof}=5.32$ ($2.31\sigma$; $\kappa_{\rm req}^{(3\sigma)}=0.72$, corresponding to `4.32%` 1D total error at $M=0.70$ GeV). Adding 1D $\lambda_\theta^{\rm HX}(M)$ gives `5.75` ($2.40\sigma$).
   - **2D differential yield $d^2N/dM\,dp_T$**: $\Delta\chi^2_{\rm Fisher}=7.31$, $\Delta\chi^2_{\rm prof}=7.04$ ($2.65\sigma$; $\kappa_{\rm req}^{(3\sigma)}=0.87$, equivalent 1D `5.23%`), a real but modest **$1.32\times$** gain over 1D $dN/dM$ (and `slope_M` retains `6.98` vs `ln_d2N_dMdpT` `7.72`, strictly obeying DPI).
   - **2D combined $(d^2N/dM\,dp_T,\ \lambda_\theta^{\rm HX}(M,p_T))$:**
     - **Isotropic spin-1 $\rho/\omega$ ($\lambda_\theta^{\rm HX',\rho}=0$, conservative):** $\Delta\chi^2_{\rm raw}=23.76 \to \Delta\chi^2_{\rm Fisher}=9.30$, $\Delta\chi^2_{\rm prof}=9.07$ (**$3.01\sigma$**, **$1.70\times$** gain over 1D $dN/dM$; $\kappa_{\rm req}^{(3\sigma)}=1.02$ / equivalent 1D `6.12%`, $\kappa_{\rm req}^{(5\sigma)}=0.57$ / `3.39%`). Yield (`7.31`) + polarization (`1.53`) shows `+0.46` super-additive degeneracy breaking (`9.30 > 8.84`). Across systematic-correlation, background-bias, and polarization-systematic variations, combined $\Delta\chi^2_{\rm prof}$ spans **`[7.49, 14.01]` ($2.74\text{--}3.74\sigma$)**, while the ratio `comb / dN/dM` spans **`1.57x–3.57x`** (largest when yield systematics are strongly correlated across $p_T$ within each mass bin). Under the NLO Ward-identity polarization ablation $c_L \in [0, 2]$, combined $\Delta\chi^2_{\rm Fisher}$ spans **`[7.70, 9.75]`** (`prof`: `[7.41, 9.53]`; `lambda_HX` alone `[0.07, 1.91]`).
     - **P-wave $\pi\pi$-like $\rho/\omega$ (Speranza–Jaiswal–Friman Eq. 18):** $\Delta\chi^2_{\rm Fisher}=12.08$, $\Delta\chi^2_{\rm prof}=11.94$ (**$3.46\sigma$**; $\kappa_{\rm req}^{(3\sigma)}=1.20$, equivalent 1D `7.17%`).
     - **In-medium $L$-split $\rho/\omega$ (Seck-like longitudinal dip):** $\Delta\chi^2_{\rm Fisher}=16.52$, $\Delta\chi^2_{\rm prof}=16.49$ (**$4.06\sigma$**; $\kappa_{\rm req}^{(3\sigma)}=1.44$, equivalent 1D `8.65%`).
4. **Systematics-limited regime & key caveats:** In 6-year ALICE 3, the measurement is **systematics-limited**, not statistics-limited: tripling integrated luminosity to $100\text{ nb}^{-1}$ barely changes `combined` (`9.07 -> 9.33`), whereas a 30% reduction in systematics lifts `combined` to `16.13` ($4.02\sigma$, and 1D $dN/dM$ to `9.08`). Sensitivity drops strongly with $T_{\max}$ (`2.5 T_ch`: `prof = 5.83`; `2.0 T_ch`: `3.27`) and requires both DCA heavy-flavor rejection and light-flavor cocktail subtraction (on unsubtracted inclusive ALICE-like yields with $f_{\rm exc}=0.333$, 6-year `combined` falls to `4.27`, $2.07\sigma$). All results use a calibrated 2+1D isentropic cylindrical fireball and constrained spectral ansatz — **not** full 3+1D viscous hydrodynamics + UrQMD/SMASH afterburner or pre-equilibrium kinetic theory.

---

## 1. Hypotheses and Non-Straw-Man Lattice Constraints

### 1.1 Exact Normalization and Free-Field Benchmarks
We adopt the single-flavor unit-charge vector spectral function convention of Ding et al. (`1604.06712` Eq. 11) and Brandt et al. (`1512.07249` Eq. 16), $\rho_V(\omega, k) = -2\operatorname{Im}\Pi_{R,\mu}^{\ \mu}(\omega,k) = 2\rho_T + \rho_L$, giving the massless-$N_f=3$ ($C_{\rm em}=\sum_f Q_f^2 = 2/3$) thermal dilepton rate:
$$\frac{dN_{e^+e^-}}{d^4x\,d^4q} = \frac{\alpha_{\rm em}^2 C_{\rm em}}{6\pi^3 M^2} L(M)\,n_B(q_0; T)\,\rho_V(\omega, k; T)\,\frac{1}{(\hbar c)^4}\quad[\text{GeV}^{-4}\text{fm}^{-4}].$$
For free massless quarks at $k=0$, $\rho_V^{\rm free}(\omega,T) = \frac{3}{2\pi}\omega^2\tanh(\omega/(4T))$ and $\rho_{ii}^{\rm free} = 2\pi T^2\omega\delta(\omega) + \rho_V^{\rm free}$. Exact analytical checks verified in `spectral_models.py`, `fireball_and_pol.py`, and `run_analysis.py`:

| Quantity | Computed | Exact Analytic / Lattice Reference |
|---|---:|---:|
| $G_V^{\rm free}(\tau T = 0.50)$ | `2.0000000000` | `2.0` exact |
| $G_V^{\rm free}(\tau T = 0.25)$ | `9.4247735301` | — ($G_{ii}^{\rm free}/G_V^{\rm free}=1.1061$) |
| $G_V^{(2),\rm free}$ | `110.5395692922` | $56\pi^2/5 = 110.5395692922$ |
| $R_{ii}^{(4,2),\rm free} = G_V^{(4)}/(12 G_V^{(2)})$ | `10.4067257290` | Ding 2016 Table 3: `10.070(108)`–`10.287(120)` |
| Full-$4\pi$ single-$e$ acceptance ($\lambda=-1,0,+1$) | `1.000000000000` | `1.0` exact (unit-tested in `run_analysis.py`) |
| Uniform-$4\pi$ Cramér–Rao $K_{\rm pol}$ ($\lambda=0$) | `3.354101966250` | $\sqrt{45/4} = 3.354101966250$, $\rho_{yl}=2.8\times 10^{-16}$ |
| Euler-rotation HX $\lambda_\theta$ vs 1M MC boost | `+0.35342` vs `+0.35126` | `|diff| = 0.00216` (stat. noise) |

### 1.2 Baseline $H_0$: Published Ghisoiu–Laine NLO+LPM Rate (Not LO Born!)
Using the public tabulated 3-flavor QCD thermal dilepton rate from Ghisoiu & Laine (`1407.7955`, `mesh_full.dat`, $23\times 42\times 34$ grid over $T\in[0.18,1.0]$ GeV, $M\in[0.05,3.0]$ GeV, $k\in[0.033,15.033]$ GeV, $\Lambda_{\overline{\rm MS}}=360$ MeV), we interpolate $K_{\rm full}=R_{\rm full}/R_{\rm Born}$ in $(\log T,\log M,k)$. Systematic variants packaged in `data/laine_rates_compact.npz`:
- `nlo`: strict NLO (`1310.0164`, `mesh_nlo.dat`, without LPM resummation);
- `wexp`: `mesh_full.dat` plus the Ghiglieri–Moore $\mathcal{O}(g)$ soft correction (`1410.4203`, `mesh_nlolpm_w_exp.dat`);
- `born`: LO Born rate (used **only** for the straw-man audit, confirming `max|NLO+LPM - LO_Born|/LO_Born = 8.93x` across our ALICE fireball grid).

**Lattice correlator audit of $H_0$ (`laine_vs_ding_check`):** Confirming Jackson & Laine (`1910.09567`), continuing `mesh_full.dat` from its lowest tabulated $k=0.033$ GeV down to $\omega < 0.2$ GeV produces a larger soft tail than the continuum quenched lattice vector correlator:

| $T$ [GeV] | `Laine` $G_{ii}(0.5)/G_V^{\rm free}(0.5)$ | `Ding` 2016 fit (`1.5 Tc`) | `Ding` 2010 target ($1.142\times 0.897\times 1.5$) | Implied $\sigma_{\rm el}/(C_{\rm em}T)$ (Laine $w=0.05$ vs Ding) |
|---:|---:|---:|---:|---:|
| 0.20 | 3.7110 | 1.5198 | `1.5366 ± 0.013` | 3.82 vs `0.2661` |
| 0.27 | 2.9055 | 1.5198 | `1.5366 ± 0.013` | 3.55 vs `0.2661` |
| 0.35 | 2.6787 | 1.5198 | `1.5366 ± 0.013` | 4.07 vs `0.2661` |
| 0.50 | 2.5888 | 1.5198 | `1.5366 ± 0.013` | 5.55 vs `0.2661` |

Our Ding et al. (2016) Eq. (10) & Table 4 parametrization ($\sigma/(C_{\rm em}T)=0.266(48)$, $\Gamma/T=3.33(89)$, $c_{\rm BW}=0.445\times 3.33=1.4819$, $k=0.040(7)$, $\chi_q/T^2=0.897(12)$) simultaneously matches all five continuum lattice observables within $\le 1.2\sigma$: $\sigma_{\rm el}/(C_{\rm em}T) = 0.2661$, $\Delta_{ii} = 1.2027$ vs `1.200(9)`, $R_{ii}^{(4,2)} = 10.120$ vs `10.205(73)` (`10.199` after adding $H_1^*$), $R_{ii}(0.25)/1.106 = 1.1683$ vs `1.172(7)`, and $R_{ii}(0.50)/1.500 = 1.1307$ vs `1.142(9)`.

### 1.3 Alternative $H_1^*$: Optimal Lattice-Twin Broad $\rho/\omega$ Excitation
Following Glozman (`2209.10235`, Sec. 14), for $T_{\rm ch} < T < T_{\max}$ (smooth envelope $f_{\rm CS}(T) = \frac{1}{2}[1+\tanh((T-0.155)/0.012)] \cdot \frac{1}{2}[1-\tanh((T-T_{\max})/0.030)]$, default $T_{\max}=3T_{\rm ch}=0.465$ GeV), we add a broad relativistic odd Breit–Wigner $\rho$-like resonance plus its $\mathrm{SU}(4)$ $\omega$-like partner ($C_\omega/C_\rho = 1/9$, factor $10/9$), behaving as $\propto \omega^2\tanh(\omega/(4T)) \sim \omega^3$ as $\omega\to 0$ (strictly zero conductivity shift). For every $(T, m_\rho^*, \Gamma_\rho, A_\rho)$ we solve a convex SLSQP optimization over 8 smooth log-normal compensation modes $\phi_j(\omega)$ minimizing $\max_{\tau T \in [0.2, 0.5]}|G_{ii}^{(H_1)} - G_{ii}^{(H_0)}|/G_V^{\rm free}$ subject to:
1. **Exact subtracted vector sum rule** (Brandt et al. `1512.07249` Eq. 13): $\int_0^\infty \frac{d\omega}{\omega}\,\delta\rho_{ii}(\omega;T)=0$ (satisfied to $\le 5.48\times 10^{-16}$);
2. **Exact positivity** against the minimum of both Laine and Ding baselines: $\rho_{H_1^*} \ge 0.05\,\rho_{\min} > 0$;
3. **Exact conductivity preservation:** $\delta\sigma_{\rm el} = 0$ identically;
4. **Euclidean correlator matching:** across all 17 audited $(T,\Gamma,A_\rho)$ cases (`T=0.18..0.45`, `Gamma=0.25..0.50`, `A_rho=0.3..0.8`), $\max|\Delta G_{ii}/G_{ii}|_{\rm Ding} \le \mathbf{0.0015}$ (0.15%; only **0.06%** at fiducial $T=0.27, A_\rho=0.5, \Gamma=0.35$, Fig. 1b). Even at $A_\rho=1.2, \Gamma=0.50$, $\max|\Delta G/G|_{\rm Ding} = 0.0018$.

*Finite-$k$ ansatz note:* `eval_delta_rho_k` keeps the $\rho/\omega$ peak Lorentz-invariant in $M$ while scaling the compensation gently with Born $k$-dependence `kmod` $\in[0.5,1.5]$; because `comp0 * kmod != pk0`, the fixed-$M$ integral of $\delta\rho_V(M, k)$ drifts by $\sim -25\%$ at $k=2$ GeV (a documented ansatz limitation; exact lattice constraints at $k>0$ require finite-momentum correlator reconstruction).

### 1.4 Polarization Models in the Local Helicity Frame ($\mathrm{HX'}$)
- **QGP $H_0$:** Decomposes $\rho_V = \rho_{\rm Born} + (K-1)\rho_{\rm Born}$. The Born part uses exact thermal phase-space integration of Speranza, Jaiswal, Friman (`1802.02479` Eqs. 14–16), giving $\lambda_\theta^{\rm HX',Born} \in [-0.05, 0]$. The NLO/LPM radiative piece respects the conserved-current real-photon Ward identity $\rho_L^{\rm rad}/\rho_T^{\rm rad} = M^2/(M^2 + c_L k^2) \implies \lambda_\theta^{\rm HX',rad} = c_L k^2/(2M^2 + c_L k^2) \to +1$ as $M/k\to 0$ (nominal $c_L=1.0$, ablated across $c_L\in\{0.0, 0.5, 2.0\}$). The resulting positive $\lambda_\theta^{\rm HX}$ agrees qualitatively with the full 3+1D iEBE-MUSIC NLO calculation of Gao et al. (`2605.30180`).
- **Broad $\rho/\omega$ in $H_1^*$:** Three scenarios tested: (P1) `isotropic_vec` ($\rho_T=\rho_L$, $\lambda_\theta^{\rm HX',\rho}=0$, conservative baseline); (P2) `pwave_pipi` (exact `1802.02479` Eq. 18, $\lambda_\theta^{\rm HX',\rho}\approx -0.10$ to $-0.14$); (P3) `inmed_split_L` (heat-bath $L>T$ splitting peaking at $-0.30\,k^2/(k^2+0.6^2)$ at $M=m_\rho^*$).
- **Hadronic phase ($T<T_{\rm sw}$) & freeze-out $\rho$:** Rapp–Wambach / van Hees VMD $\rho+\omega+\phi$ (exact PDG $\Gamma_{V\to ee}$ normalization) with thermal meson + baryon-density broadening $\Gamma_{\rm med}(T,\mu_B)$ and chiral-mixing $4\pi$ continuum above $1.05$ GeV; polarization combines `1802.02479` Eq. 18 $\pi\pi$ + soft transverse scattering + baryon-resonance longitudinal dip calibrated to Seck et al. (`2309.03189` Fig. 1). Freeze-out vacuum $\rho$ uses a $1.0$ fm/$c$ shell at exact $T_{\rm fo}$ (nuisance multiplier $\alpha_{\rm fo}\in[0.3,2.0]$).

---

## 2. Fireball Calibration Against Real HEPData / Published Measurements

Using a 2+1D isentropic cylindrical fireball ($V(\tau)/d\eta_s = \pi R(\tau)^2\tau$, $R(\tau)=R_0+\frac{1}{2}a_\perp(\tau-\tau_0)^2$, lattice-crossover-inspired $s(T,\mu_B)$ with $s/T^3=9.84$ at 155 MeV and $15.86$ at 200 MeV — slightly above HotQCD $\sim 6.6 / 13$, absorbed into $\tau_{\rm fo}/T_0$ calibration — exact covariant 4-vector projection $\cos\zeta = (M/k)(u\cdot Z_{\rm HX/CS})$ transformed via $\lambda_{\rm lab} = \lambda'(3\cos^2\zeta-1)/(2+\lambda'\sin^2\zeta)$ and Seck et al. Eq. 7–8 $1/(3+\lambda)$ weighting), we compare directly against three experiments (Fig. 2):

| System | $T_0$ [MeV] | $\tau_{\rm fo}$ [fm/$c$] | Real Data Reference | Fit Quality / Comparison |
|---|---:|---:|---|---|
| **ALICE Pb–Pb 5.02 TeV (0–10%)** | 488.5 | 19.52 | HEPData `ins2693299` Table 2 (7 bins, exact $\int_{-0.8}^{0.8} dy\,\mathrm{acc}(y)$) | $\chi^2(H_0)/n = \mathbf{1.305/7}$; $\chi^2(H_1^*)=\mathbf{1.280/7}$ ($\Delta\chi^2=-0.026$) |
| **STAR Au–Au 54.4 GeV (0–80%, eff.)** | 321.9 | 11.49 | HEPData `ins2755369` Table 4 (14 bins, $0.25\text{–}2.5$ GeV) | $\chi^2(H_0)/n = 16.31/14$; model $T_{\rm IMR}=202.7$ MeV vs STAR $287\text{–}303$ MeV |
| **STAR Au–Au 27 GeV (0–80%, eff.)** | 279.5 | 9.95 | HEPData `ins2755369` Table 3 (12 bins) | $\chi^2(H_0)/n = 18.42/12$; model $T_{\rm IMR}=184.0$ MeV vs STAR $274\text{–}280$ MeV |
| **NA60 In–In 17.3 GeV ($dN_{\rm ch}/d\eta>30$)** | 268.0 | 9.10 | Arnaldi `0812.3100` Table 1 / Seck `2309.03189` Fig. 3 (CS) | $0.4\text{–}0.6$: `-0.084` vs `-0.10±0.24`; $0.6\text{–}0.9$: `-0.013` vs `-0.13±0.12` (Seck: `-0.04, +0.01`) |

*Honest calibration note:* In STAR 27 and 54.4 GeV, our cooling-integrated thermal fireball yields lower $T_{\rm IMR}$ ($184/203$ MeV) than STAR's exponential fit ($274\text{–}303$ MeV), reflecting omitted pre-equilibrium/high-$T$ radiation (cf. `2611.23506`, `2603.24219`). In ALICE 5.02 TeV, every excess bin in Table 2 agrees within $<0.7\sigma$ with zero arbitrary normalization factor.

---

## 3. Count- and Correlated-Systematics ALICE 3 Error Model

To replace ad-hoc independent per-bin assumptions (note that `arXiv:2512.10597` Sec. 6 summarizes the ALICE 3 LoI `<8%` total uncertainty over a large 1D mass range, not per 2D $(M,p_T)$ bin, and quotes no polarization uncertainty), we construct a unified $144\times 144$ covariance matrix $\Sigma_{\rm 2D} = \Sigma_{\rm stat} + \Sigma_{\rm syst}$ on the 72 yield and 72 polarization bins $\mathbf{x} = (\mathbf{Y}_{\rm exc}, \boldsymbol{\lambda}_{\rm exc})$ in `error_model.py`, calibrated directly to the **ALICE 3 Letter of Intent** (`arXiv:2211.02491`, Tables 2–3 & Sec. 3.3.3, Figs. 53–57 & 60) and **ALICE Run 2** (`arXiv:2308.16704`, Sec. 3.3 & Fig. 5):

### 3.1 Expected Counts, Acceptance, and Exact Polarization Cramér–Rao Precision
We model both published ALICE 3 central (0–10%, $\sigma_{0\text{--}10\%}=0.10\times 7.7\text{ b} = 0.77\text{ b}$) Pb–Pb configurations:
- **`ALICE3_1yr` (LoI Sec. 3.3.3.1, Figs. 54–57):** $L_{\rm int} = 5.6\text{ nb}^{-1}$ ($N_{\rm ev} = 4.31\times 10^9$), $|\eta_e| < 0.8$, $p_{T,e} > 0.2$ GeV/$c$, $\text{DCA}_{ee} \le 1.2\sigma$ (76% prompt efficiency, 95% $c\bar{c}$ and 98% $b\bar{b}$ rejection), TOF+RICH prefilter PF1.
- **`ALICE3_6yr` (LoI Tables 2–3 & Sec. 3.3.3.2):** $L_{\rm int} = 35\text{ nb}^{-1}$ ($N_{\rm ev} = 2.70\times 10^{10}$), $|\eta_e| < 1.75$, $p_{T,e} > 0.2$ GeV/$c$, $\text{DCA}_{ee} \le 1.2\sigma$, PF1.

In each contiguous bin $(\Delta M_i, \Delta p_{T,j})$ covering $M \in [0.25, 1.575]$ GeV and $p_T \in [0.15, 3.00]$ GeV, the expected reconstructed thermal excess count is $N_{{\rm exc},ij} = N_{\rm ev}\,Y_{{\rm exc},ij}\,\Delta M_i\,\Delta p_{T,j}\,\mathcal{A}_{ij}\,\epsilon_{\rm pair}$, where $\mathcal{A}_{ij} = \int_{-\eta_{\max}}^{\eta_{\max}} dy\,A_{\rm geom}(M_i,p_{T,j},y,\lambda_{ij})$ is the exact single-electron acceptance and $\epsilon_{\rm pair} = 0.55$ (tracking+PID+prefilter $\times 0.76$ DCA efficiency) matches ALICE 3 LoI Figs. 53 right and 55 right within $10\text{--}28\%$ across $0.5\text{--}1.5$ GeV (`raw thermal dN/dM`: $2.05\times 10^{-2}$ vs $2.2\times 10^{-2}$ at $M=0.50$, $7.47\times 10^{-3}$ vs $8.5\times 10^{-3}$ at $0.85$, $7.79\times 10^{-4}$ vs $1.0\times 10^{-3}$ at $1.50$; per-event significance `0.0092` vs `0.011` at $0.50$, `0.0047` vs `0.0055` at $0.85$, `0.0016` vs `0.0018` at $1.50$). Residual light-flavor cocktail ($\eta/\eta'$, $\omega(782)$ peak at $M=0.775$ GeV, $\phi(1020)$ peak at $M=1.05$ GeV; $T_{\rm LF}=0.26$ GeV), residual heavy-flavor ($T_{\rm HF}=0.50$ GeV, matching LoI Fig. 60 right), and combinatorial background $B_{ij}$ ($T_{\rm comb}=0.19$ GeV, matching both LoI Fig. 55 PF1 1D $S/B(M)$ and the ALICE Run 2 Fig. 5 $p_T$-dependence of $B/S$) give total raw signal $S_{ij} = N_{{\rm exc},ij} + N_{{\rm LF},ij} + N_{{\rm HF},ij}$ and yield statistical error $\sigma_{\rm stat}(Y_{{\rm exc},ij})/Y_{{\rm exc},ij} = \sqrt{S_{ij} + 2 B_{ij}} / N_{{\rm exc},ij}$.

For **polarization $\lambda_\theta^{\rm HX}(M, p_T)$**, fitting $(1 + \lambda \cos^2\theta^*) a(\cos\theta^*)$ under like-sign background subtraction $V(c) \propto S(c) + 2B(c)$ gives the exact $2\times 2$ Cramér–Rao information matrix for $(\ln S_{4\pi}, \lambda_S)$ (`acceptance_profile_and_Kpol` in `fireball_and_pol.py`), yielding $\sigma_{\rm stat}(\lambda_{{\rm exc},ij}) = K_{\rm pol}(M_i, p_{T,j})\,\sqrt{S_{ij} + 2 B_{ij}} / N_{{\rm exc},ij}$ plus the within-bin $(Y, \lambda)$ statistical correlation $\rho_{yl}$ induced by non-uniform $a(\cos\theta^*)$. In the uniform-$4\pi$ limit at $\lambda=0$, $K_{\rm pol} = \sqrt{45/4} = 3.3541$ and $\rho_{yl}=0$ identically; with real single-electron cuts ($p_{T,e} > 0.2$ GeV), clipping $|\cos\theta^*|\to 1$ raises $K_{\rm pol}$ to `3.5–5.7` across $M=0.70\text{--}0.85$ GeV (and `7–17` at $M=0.30$ GeV, with $(0.30, 0.30)$ essentially unmeasurable for polarization). Independent 4,000-toy binned Poisson Monte Carlo fits confirm `acceptance_profile_and_Kpol` to `0.08%–0.20%` (`(0.70, 1.50)`: analytic `5.1370` vs MC `5.1411`, $\rho_{yl} = +0.4416$ vs $+0.4349$; `(0.85, 2.60)`: `4.8265` vs `4.8169`, $\rho_{yl} = +0.2635$ vs $+0.2501$).

### 3.2 Correlated Systematic Covariance Matrix $\Sigma_{\rm syst}$
Every published ALICE 3 LoI systematic source is included with its physical cross-bin and yield–polarization correlations:
1. **Tracking/matching/PID efficiency (LoI p. 102):** $\sigma_{\rm eff,corr} = 5\%$ on $S$ ($\to 5\%/f_{\rm exc}$ on $Y_{\rm exc}$) with Ornstein–Uhlenbeck (exponential / Matérn-1/2) + global correlation $C = 0.50\,\mathbf{1}\mathbf{1}^T + 0.50\,\exp(-|\Delta M|/0.35 - |\Delta p_T|/1.20)$, plus a `2.5%` local bin-to-bin unfolding/resolution residual (using an exponential rather than $C^\infty$ Gaussian kernel avoids unphysical super-exponential eigenvalue collapse on finite mass bins).
2. **Combinatorial $R$-factor bias (LoI p. 103):** $b = 2\times 10^{-4}$ giving $\delta Y_{\rm exc}/Y_{\rm exc} = b\,B/N_{\rm exc}$ and correlated polarization bias $\delta\lambda_{\rm exc} = b\,(B/N_{\rm exc})\,\Delta\lambda_{BS}$ ($\Delta\lambda_{BS}=0.30$), correlation $(f_{\rm glob}, f_{\rm exp}, f_{\rm loc})=(0.40, 0.45, 0.15)$, $(\ell_M,\ell_{p_T})=(0.35, 1.00)$ GeV.
3. **Light-flavor cocktail subtraction (LoI p. 103):** `10%` on three independent sources ($\eta/\eta'$ continuum, $\omega$ peak, $\phi$ peak) propagated to both yield and polarization dilution $\delta\lambda = 0.10\,(N_{\rm src}/N_{\rm exc})\,\lambda_0$, plus `0.05` LF polarization uncertainty.
4. **Residual heavy-flavor subtraction (LoI p. 103 & Fig. 60):** `15%` on $N_{\rm HF}$ propagated to yield and polarization dilution, plus `0.10` HF polarization uncertainty, correlation $(0.50, 0.40, 0.10)$, $(\ell_M,\ell_{p_T})=(0.50, 1.20)$ GeV.
5. **Polarization acceptance/unfolding systematic:** $\sigma_{\rm pol,acc} = 0.03$ (explicitly ablated over `0.015–0.050`), correlation $(0.25, 0.45, 0.30)$, $(\ell_M,\ell_{p_T})=(0.35, 1.00)$ GeV. Directly propagating four physical single-electron efficiency systematic modes (`2.5%` global norm, `2.0%/GeV` linear $p_{T,e}$ slope, `3.0%` low-$p_{T,e}$ drop at `0.2` GeV, `2.5%` $|\eta_e|$ slope, totaling `5.7–6.5%` pair efficiency error) through exact 2-body decay kinematics (`single_e_efficiency_modes` in `error_model.py`) yields an induced $\sigma_{\rm pol,eff}$ of `0.014–0.044` across $M\ge 0.40$ GeV (**median `0.024`, 90th percentile `0.039`**), justifying `0.03` from first principles.

**Resulting per-bin & propagated 1D uncertainties (Fig. 5a–b):**
- **Propagated 1D $dN/dM$ total relative error** (`A3_6yr`): `11.51%` ($M=0.30$), **`7.93, 6.74, 6.37, 5.99%`** ($0.40\text{--}0.70$), `17.34%` ($\omega$ bin $0.775$), **`6.80, 7.70%`** ($0.85, 0.95$), `11.05%` ($\phi$ bin $1.05$), **`7.73, 8.07, 8.66%`** ($1.20\text{--}1.50$) — **6.0%–7.9% across $0.4 \le M \le 1.3$ GeV outside $\omega/\phi$ (median `6.80%`, `6.93%` in `A3_1yr`)**, reproducing ALICE 3 LoI p. 103–104 verbatim.
- **2D per-bin yield error (min / median / max):** `A3_1yr`: stat `0.82% / 2.13% / 11.12%`, total `6.82% / 10.37% / 19.8%`; `A3_6yr`: stat `0.20% / 0.48% / 2.30%`, total `6.73% / 9.71% / 19.7%`.
- **2D per-bin polarization error (min / median / 90th percentile):** `A3_1yr`: stat `0.051 / 0.101 / 0.188`, total `0.061 / 0.112 / 0.194` (statistics-limited); `A3_6yr`: stat `0.014 / 0.022 / 0.042`, total `0.035 / 0.054 / 0.079` (systematics-limited near `0.04–0.07` in the $\rho$ shoulders).

---

## 4. Consistent Observable Comparison, Correlation Sensitivity & Reconciliation

### 4.1 Unified Single-Covariance Comparison (ALICE 3 6-yr and 1-yr)
Every observable $\mathcal{O}(\mathbf{Y}, \boldsymbol{\lambda})$ is assigned its exact propagated covariance $C_{\mathcal{O}} = G_{\mathcal{O}}\,\Sigma_{\rm 2D}\,G_{\mathcal{O}}^T$ from the **same** $\Sigma_{\rm 2D}$ (using diagonal-equilibrated correlation Cholesky with condition number $\kappa(R) = 195.3$). Nuisance vector: $\vec{\theta} = (T_{\rm sw}\in[150,175]\text{ MeV},\ \alpha_{\rm QGP},\ \alpha_{\rm had},\ \Delta\Gamma_{\rm had},\ \alpha_{\rm fo})$ with Gaussian priors $\vec{\sigma}_\theta = (0.0125\text{ GeV},\ 0.25,\ 0.20,\ 0.25,\ 0.35)$ on the tightened 7-point `Tsw_grid=[0.148,0.1525,0.157,0.160,0.1645,0.1695,0.176]`. Required precision is reported on **one common scale** for all observables: the uniform multiplier $\kappa_{\rm req}$ applied to $\Sigma_{\rm 2D} \to \kappa^2 \Sigma_{\rm 2D}$, together with the implied 1D total uncertainty at $M=0.70$ GeV, $\sigma_{\rm 1D,req} = \kappa_{\rm req}\cdot\sigma_{\rm 1D}(0.70\text{ GeV})$.

| Benchmark / Scenario / Observable (excess) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\sqrt{\Delta\chi^2_{\rm prof}}$ | $\eta_{\rm deg}$ | $\kappa_{\rm req}^{(3\sigma)}$ ($\sigma_{\rm 1D,req}^{(3\sigma)}$) | $\kappa_{\rm req}^{(5\sigma)}$ ($\sigma_{\rm 1D,req}^{(5\sigma)}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`ALICE3_6yr` ($35\text{ nb}^{-1}, |\eta_e|<1.75$) — `isotropic_vec`:** | | | | | | | |
| `dNdM` (1D $p_T$-int.) | 15.48 | 5.51 | 5.32 | $2.31\sigma$ | 0.356 | 0.72 (4.32%) | 0.39 (2.35%) |
| `dNdM_pol1d` (1D yield + 1D $\lambda$) | 16.78 | 5.94 | 5.75 | $2.40\sigma$ | 0.354 | 0.76 (4.57%) | 0.42 (2.50%) |
| `Teff(M)` (exact full-cov delta-method) | 0.12 | 0.12 | 0.12 | $0.35\sigma$ | 0.970 | 0.09 (0.52%) | 0.05 (0.30%) |
| `slope_M` (rank-$n_M-1$ full-cov) | 18.47 | 6.98 | 6.49 | $2.55\sigma$ | 0.378 | 0.85 (5.10%) | 0.47 (2.80%) |
| `ln_d2N_dMdpT` | 18.88 | 7.72 | 7.29 | $2.70\sigma$ | 0.409 | 0.91 (5.43%) | 0.49 (2.95%) |
| `d2N_dMdpT` (2D yield) | 18.64 | 7.31 | 7.04 | $2.65\sigma$ | 0.392 | 0.87 (5.23%) | 0.47 (2.83%) |
| `lambda_HX(M, pT)` (2D pol only) | 4.01 | 1.53 | 1.51 | $1.23\sigma$ | 0.382 | 0.28 (1.65%) | 0.15 (0.91%) |
| **`combined_yield_pol` (2D yield + pol)** | **23.76** | **9.30** | **9.07** | **$3.01\sigma$** | **0.392** | **1.02 (6.12%)** | **0.57 (3.39%)** |
| `pwave_pipi`: `lambda_HX` / **`combined`** | 9.18 / 29.49 | 4.51 / **12.08** | 4.43 / **11.94** | $2.10\sigma$ / **$3.46\sigma$** | 0.491 / 0.410 | 0.61 / **1.20 (7.17%)** | 0.31 / 0.66 (3.94%) |
| `inmed_split_L`: `lambda_HX` / **`combined`** | 15.74 / 36.85 | 8.88 / **16.52** | 8.70 / **16.49** | $2.95\sigma$ / **$4.06\sigma$** | 0.564 / 0.448 | 0.99 / **1.44 (8.65%)** | 0.48 / 0.79 (4.72%) |
| **`ALICE3_1yr` ($5.6\text{ nb}^{-1}, |\eta_e|<0.8$) — `isotropic_vec`:** | | | | | | | |
| `dNdM` / `dNdM_pol1d` | 14.06 / 14.47 | 4.95 / 5.05 | 4.76 / 4.87 | $2.18\sigma$ / $2.21\sigma$ | 0.352 / 0.349 | 0.67 (4.02%) / 0.68 | 0.36 / 0.37 |
| `d2N_dMdpT` / `lambda_HX` | 17.38 / 1.68 | 6.83 / 0.80 | 6.57 / 0.80 | $2.56\sigma$ / $0.90\sigma$ | 0.393 / 0.478 | 0.83 (5.03%) / 0.13 | 0.45 / 0.07 |
| **`combined_yield_pol` (`isotropic_vec`)** | **19.39** | **7.67** | **7.44** | **$2.73\sigma$** | **0.396** | **0.90 (5.45%)** | **0.49 (2.98%)** |
| `pwave_pipi` / `inmed_split_L` (**`combined`**) | 21.65 / 24.28 | 8.74 / 10.22 | **8.55 / 10.08** | $2.92\sigma$ / **$3.17\sigma$** | 0.404 / 0.421 | 0.98 (5.92%) / 1.08 (6.53%) | 0.54 / 0.59 |

*Strict Data Processing Inequality verified:* For every benchmark and polarization mode, $\Delta\chi^2_{\rm Fisher}(\text{dNdM}) \le \Delta\chi^2_{\rm Fisher}(\text{d2N\_dMdpT}) \le \Delta\chi^2_{\rm Fisher}(\text{combined})$, $\Delta\chi^2_{\rm Fisher}(\text{slope\_M}) \le \Delta\chi^2_{\rm Fisher}(\ln d^2N/dMdp_T)$, and $\Delta\chi^2_{\rm Fisher}(T_{\rm eff}) \le \Delta\chi^2_{\rm Fisher}(\text{d2N\_dMdpT})$ hold strictly.

### 4.2 Systematic-Correlation Sensitivity & Reconciliation with Uncorrelated 8%/0.05 Benchmarks
Because the exact bin-to-bin systematic correlation structure of ALICE 3 will only be fixed by full detector simulations, we map out the full range across correlation kernels, polarization systematics, background bias, and luminosity (Fig. 5c), and explicitly reconcile the revised model with the earlier diagonal 8%/0.05 benchmark:

| Error Model / Correlation Regime (`isotropic_vec`) | 1D $\sigma(0.70)$ | `dNdM` ($\Delta\chi^2_{\rm prof}$) | `y2d` | `lam` | `comb` ($\Delta\chi^2_{\rm prof}$) | $\sqrt{\Delta\chi^2_{\rm prof}}$ | `comb / dNdM` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`A3_6yr` nominal (exp OU, $\sigma_{\rm pol,acc}=0.03$)** | **5.99%** | **5.32** | **7.04** | **1.51** | **9.07** | **$3.01\sigma$** | **1.70x** |
| `A3_6yr` conservative corr (shorter $\ell$, higher loc.) | 5.21% | 4.42 | 6.11 | 1.49 | 8.00 | $2.83\sigma$ | 1.81x |
| `A3_6yr` long-range corr ($2\times$ longer $\ell$) | 6.30% | 8.14 | 11.01 | 1.88 | 14.01 | $3.74\sigma$ | 1.72x |
| `A3_6yr` block-$M$, 85%-corr $p_T$ (indep. $M$ bins) | 6.14% | 2.44 | 4.24 | 1.63 | 8.71 | $2.95\sigma$ | 3.57x |
| `A3_6yr` uncorrelated systematics (diag.) | 3.68% | 4.76 | 7.65 | 2.07 | 11.86 | $3.44\sigma$ | 2.49x |
| `A3_6yr` nominal + $\sigma_{\rm pol,acc}=0.015$ / `0.050` | 5.99% | 5.32 | 7.04 | 1.98 / 1.08 | 9.94 / 8.33 | $3.15\sigma$ / $2.89\sigma$ | 1.87x / 1.57x |
| `A3_6yr` nominal + $b_{\rm bkg}=5\times 10^{-4}$ ($2.5\times$ worse) | 8.30% | 2.79 | 5.25 | 1.47 | 7.49 | $2.74\sigma$ | 2.68x |
| `A3_6yr` nominal + $\sigma_{\rm eff,loc}=4\%$ | 6.26% | 4.61 | 6.13 | 1.51 | 7.91 | $2.81\sigma$ | 1.72x |
| `A3_6yr` nominal + `syst_scale = 0.70` (30% better syst.) | 4.20% | 9.08 | 12.35 | 2.06 | 16.13 | $4.02\sigma$ | 1.78x |
| `A3_6yr` nominal + $L_{\rm int} = 100\text{ nb}^{-1}$ ($3\times$ stats) | 5.99% | 5.34 | 7.06 | 1.65 | 9.33 | $3.05\sigma$ | 1.75x |
| **`A3_1yr` nominal** / conservative / block-$M$ / uncorr. | 6.03% | 4.76 / 4.10 / 2.38 / 4.38 | 6.57 / 5.83 / 4.11 / 7.25 | 0.80 / 0.86 / 0.97 / 1.09 | **7.44** / 6.71 / 5.93 / 8.80 | $2.73\sigma$ (nom.) | 1.56x–2.49x |
| *Diagnostic: diag. 8%/0.05 per 2D bin (consistent 1D prop.)* | *3.7–4.8%* | *5.90* | *11.13* | *2.10* | *14.98* | *$3.87\sigma$* | *2.54x* |
| *Diagnostic: 1D-8% $p_T$-shared const-rel + 0.05 pol* | *8.00%* | *2.36* | *3.91* | *2.10* | *7.12* | *$2.67\sigma$* | *3.01x* |
| *Diagnostic: 1D-8% $p_T$-shared Poisson + 0.05 pol* | *8.00%* | *2.36* | *2.45* | *2.10* | *4.65* | *$2.16\sigma$* | *1.97x* |
| *Diagnostic: 1D-8% $p_T$-shared const-rel + 1-yr real pol* | *8.00%* | *2.36* | *3.91* | *1.09* | *5.04* | *$2.24\sigma$* | *2.13x* |

**Key takeaway:** Once 1D and 2D observables are evaluated under one consistent covariance model, the apparent $6.3\times$ gap (`14.98 vs 2.36`) shrinks to **$1.6\times\text{--}1.8\times$** under nominal/conservative exponential correlations (`5.32 -> 9.07` in 6-yr, `4.76 -> 7.44` in 1-yr) — and up to `2.5x–3.6x` when yield systematics are largely correlated across $p_T$ within each mass bin (`2.44 -> 8.71`) or for non-isotropic $\rho/\omega$ polarization (`5.32 -> 11.94 / 16.49`). Additional parametric stability checks on `A3_6yr` confirm robustness: varying $T_{\rm comb} \in [0.16, 0.25]$ GeV shifts combined $\Delta\chi^2_{\rm prof}$ only over `[9.19, 8.76]`, varying $\Delta\lambda_{BS} \in [0, 0.6]$ shifts it over `[8.90, 9.36]`, halving $S/B$ for $M\ge 0.95$ GeV (to bracket larger $|\Delta\eta_{ee}|$ combinatorial pairs in $|\eta_e|<1.75$) yields `8.44` vs `4.26` for 1D $dN/dM$, and dropping the low-acceptance $(M=0.30, p_T=0.30)$ polarization bin changes combined $\Delta\chi^2_{\rm prof}$ by `-0.0004`.

### 4.3 First-Principles Validation: Kinematic Combinatorial Pairing, Physical Factor Model, Rebinning Ladder, ITS3 Roadmap & Paired Toy MC (Fig. 6)

To ensure our findings do not depend on parametric correlation kernels, fine 72-bin granularity, or the Asimov approximation, we perform five independent end-to-end checks in `error_model.py` and `run_analysis.py`:

1. **Direct 2-body MC combinatorial pairing (`simulate_mc_combinatorial_bkg`, $3\times 10^6$ pairs):** Sampling uncorrelated $e^+e^-$ from a realistic Hagedorn single-electron $p_T$ spectrum ($p_{T,e}>0.2$ GeV, $|\eta_e|<1.75$) and boosting into the exact HX frame gives true angular profiles $b_{\rm MC}(\cos\theta^*;M,p_T)$ whose Cramér–Rao $K_{\rm pol}^{\rm MC}$ agrees within `~8–12%` of the flat-intrinsic $K_{\rm pol}$ in the $\rho$ region, and yields exact WLS combinatorial polarization sensitivity $|\partial\lambda/\partial(b B/S)|$ (median `1.43`). Substituting both into `A3_6yr` shifts `lambda_HX` slightly (`1.51 -> 1.38`) and raises `combined` to `9.97` ($3.16\sigma$, via joint $Y$–$\lambda$ cancellation of the shared background mode).
2. **Zero-kernel Physical Factor covariance model (`build_physical_factor_covariance`, Fig. 6a):** Constructing $\Sigma_{\rm syst}$ strictly from rank-1 physical experimental nuisance outer products (the 4 single-electron efficiency modes above, 3 MC-derived combinatorial $R$-bias shape modes, LF $\eta/\omega/\phi$ norm+slope modes, residual HF norm+slope modes) plus a local uncorrelated unfolding floor (`2.5%` yield, `0.02` polarization) reproduces `7.35%` 1D $dN/dM$ uncertainty at $M=0.70$ GeV and `0.074` median 2D polarization error, yet yields **`dNdM = 15.45`** ($3.93\sigma$), **`d2N/dMdpT = 22.82`** ($4.78\sigma$), and **`combined = 25.43`** ($5.04\sigma$; `comb/dNdM = 1.65x`). Because smooth low-rank detector modes cannot mimic a localized $\Gamma=0.35$ GeV mass dipole, this confirms that our nominal Ornstein–Uhlenbeck exponential model (`9.07`, $3.01\sigma$, `1.70x`) is **genuinely conservative** against bin-to-bin shape drifts, while preserving the exact same `~1.7x` 2D-over-1D ratio.
3. **LHC Experimental Roadmap — including ALICE Run 4 ITS3 (`build_its3_covariance`, Fig. 6a):** Modeling Run 4 ITS3 ($L_{\rm int}=10\text{ nb}^{-1}$, $|\eta_e|<0.8$, 30% prompt DCA efficiency $\epsilon_{\rm pair}=0.22$, and ITS3 residual charm from LoI Fig. 60 right: `1D` error `10.5%` at $0.70$ GeV climbing to `24.4%` at $1.20$ GeV, median $\sigma_\lambda=0.194$) gives `dNdM = 1.66`, `d2N/dMdpT = 2.26`, `lambda_HX = 0.45`, and **`combined = 2.68` ($1.64\sigma$)** — demonstrating explicitly why ALICE 3's $5\times$ better pointing resolution and wider rapidity coverage are needed beyond Run 2 (`y2d = 1.22`, `dNdM = 0.88`) and Run 4 ITS3 (`2.68`).
4. **Consistent $p_T$-rebinning ladder (`evaluate_rebinning_ladder`, Fig. 6b):** Coarse-graining the same 144×144 `ALICE3_6yr` covariance matrix monotonically in $p_T$ strictly obeys DPI and shows that ultra-fine 72-bin granularity is unnecessary — **3 coarse $p_T$ bins (`12x3 = 36` bins) already capture 91% of the 72-bin sensitivity** (and **2 $p_T$ bins capture 80%**):

| Binning Scheme (from one $\Sigma_{\rm 2D}$) | Bins | Median $\sigma_Y/Y$ | Median $\sigma_\lambda$ | Yield $\Delta\chi^2_{\rm prof}$ (OU) | Comb. $\Delta\chi^2_{\rm prof}$ (OU) | Comb. $\Delta\chi^2_{\rm prof}$ (Factor) |
|---|---:|---:|---:|---:|---:|---:|
| `12x1` (1D $p_T$-integrated) | 12 | 7.8% | 0.038 | 5.32 | 5.75 | 17.01 |
| `12x2` ($p_T < 1.25,\ \ge 1.25$ GeV) | 24 | 8.4% | 0.042 | 6.11 | 7.27 (80%) | 20.35 (80%) |
| `12x3` ($0.15\text{--}0.8\text{--}1.75\text{--}3.0$ GeV) | 36 | 8.7% | 0.045 | 6.64 | 8.25 (91%) | 22.96 (90%) |
| `12x6` (full grid) | 72 | 9.7% | 0.054 | 7.04 | 9.07 (100%) | 25.43 (100%) |

5. **Paired correlated pseudo-experiment (toy MC) validation (`run_paired_toy_mc_validation`, $N_{\rm toy}=400$, Fig. 6c):** Drawing 400 identical correlated 144-D noise vectors from $\mathcal{N}(0, \Sigma_{\rm 2D})$ (`ALICE3_6yr` OU nominal) under $H_0$ and $H_1^*$ and computing the exact nonlinear Cowan–Cranmer–Gross–Vitells profile-likelihood statistic $q_0 = \min_{\vec{\theta}}\chi^2(A=0,\vec{\theta}) - \min_{A\ge 0,\vec{\theta}}\chi^2(A,\vec{\theta})$ validates both Wilks calibration and the practical significance of the `1.70x` $\Delta\chi^2$ gain:

| Observable (`ALICE3_6yr` OU, 400 paired toys) | $H_0$ $q_{95}$ (Wilks `2.71`) | $H_1^*$ median $q_0$ $[16\%, 84\%]$ | $H_1^*$ median $Z$ $[16\%, 84\%]$ | Power $P(Z\ge 2\sigma)$ | Power $P(Z\ge 3\sigma)$ |
|---|---:|---:|---:|---:|---:|
| `dNdM` (1D) | 1.70 | `5.37` `[2.11, 9.75]` | `2.32σ` `[1.45, 3.12]` | 65.2% | **20.5%** |
| `d2N_dMdpT` (2D yield) | 2.27 | `6.92` `[3.28, 12.66]` | `2.63σ` `[1.81, 3.56]` | 77.2% | **37.0%** |
| `combined_yield_pol` (2D yield+pol) | 2.67 | `8.97` `[4.58, 16.13]` | `3.00σ` `[2.14, 4.02]` | 87.0% | **50.0%** |

   Empirical medians (`5.37`, `6.92`, `8.97`) match the Asimov values (`5.32`, `7.04`, `9.07`) to ~1%, $H_0$ $q_{95}=2.67$ matches Wilks' half-$\chi^2_1$ (`2.71`), and the `1.70x` $\Delta\chi^2$ gain more than **doubles** $3\sigma$ detection power from **`20.5%`** (1D $dN/dM$) to **`50.0%`** (2D combined), with 2D combined outperforming 1D $dN/dM$ on **`85.8%`** of identical paired pseudo-experiments (`77.8%` for 2D yield alone).

6. **Direct 576-bin 3D $(M, p_T, |\cos\theta^*|)$ raw-count sufficiency test & exact nuisance-by-nuisance decomposition (`verify_checks.py`):** Evaluating the full 3D angular-binned count + correlated-systematics Fisher likelihood ($12\times 6\times 8 = 576$ bins, 521 active angular bins) directly without intermediate `(Y, lambda)` compression reproduces the 144-bin `(Y, lambda)` summary to **`0.39%`** in pure-stat Cramér–Rao raw $\Delta\chi^2$ (`12071` vs `12024`) and **`1.00%`** in full-covariance marginalized Fisher $\Delta\chi^2$ (`9.365` vs `9.273`), confirming statistical sufficiency. Decomposing the 5-nuisance posterior correlation matrix $\rho(A_\rho, \theta_k)$ and leave-one-nuisance-fixed gains (`ALICE3_6yr`) pinpoints the actual limiting theoretical nuisances:

| Observable (`ALICE3_6yr`) | $\rho(A_\rho, T_{\rm sw})$ / gain if fixed | $\rho(A_\rho, \alpha_{\rm QGP})$ / gain | $\rho(A_\rho, \alpha_{\rm had})$ / gain | $\rho(A_\rho, \Delta\Gamma_{\rm had})$ / gain | $\rho(A_\rho, \alpha_{\rm fo})$ / gain |
|---|---:|---:|---:|---:|---:|
| `dNdM` (`5.50`) | `+0.143` / `+0.11` | `+0.495` / `+1.78` | `-0.532` / `+2.17` | `+0.493` / `+1.77` | `-0.077` / `+0.03` |
| `d2N_dMdpT` (`7.28`) | `+0.245` / `+0.47` | `+0.416` / `+1.52` | `-0.474` / `+2.11` | `+0.560` / `+3.32` | `-0.054` / `+0.02` |
| `combined` (`9.27`) | `+0.242` / `+0.57` | `+0.449` / `+2.34` | **`-0.544` / `+3.91`** | **`+0.507` / `+3.20`** | `-0.031` / `+0.01` |

   Freeze-out vacuum $\rho$ ($\alpha_{\rm fo}$, gain `+0.01`) and even $T_{\rm sw}$ (`+0.57`) are **not** the primary bottlenecks; constraining in-medium hadronic normalization ($\alpha_{\rm had}$, `+3.91`) and broadening ($\Delta\Gamma_{\rm had}$, `+3.20`, whose correlation drops from `0.560 -> 0.507` when polarization is added!) is $5\text{--}7\times$ more impactful than narrowing $T_{\rm sw}$ alone.

7. **Nuisance prior-width sweep (down to flat/uninformative priors) & exact Bayesian model evidence (`verify_checks.py`):** Scaling all five Gaussian theoretical nuisance priors by $\kappa_{\rm prior}\in\{0.5, 1.0, 2.0, 5.0, \infty\}$ under the exact same `ALICE3_6yr` covariance proves that the 2D gain is genuinely data-driven rather than prior-induced:

| Theoretical prior width $\kappa_{\rm prior}$ | 1D `dNdM` | 2D `d2N_dMdpT` | 2D `combined` | Ratio `comb / dNdM` |
|---|---:|---:|---:|---:|
| `0.5x` (tight theory priors) | 8.37 | 10.56 | 12.66 | `1.51x` |
| **`1.0x` (nominal)** | **5.50** | **7.28** | **9.27** | **`1.69x`** |
| `2.0x` | 4.08 | 5.62 | 7.81 | `1.91x` |
| `5.0x` | 3.49 | 4.89 | 7.15 | `2.05x` |
| **`flat` ($\infty$, zero theory priors!)** | **2.98** | **4.40** | **6.71** | **`2.25x`** |

   When all theoretical priors are removed completely, 1D `dN/dM` loses `46%` of its sensitivity (`5.50 -> 2.98`), whereas 2D combined retains `72%` (`6.71`), boosting the differential + polarization advantage from `1.69x` to **`2.25x`**. Evaluating the exact composite Bayesian evidence $\ln B_{10}$ for $H_1: A_\rho \sim \mathrm{Uniform}[0, 1.0]$ vs $H_0: A_\rho = 0$ (including the exact Occam penalty for the free spectral-strength parameter $A_\rho$, cross-checked with 10,000 correlated toys): 1D `dN/dM` stays at moderate evidence ($\ln B_{10}=2.10$, $B_{10}=8.2$, Occam `-0.65`, $P(\ln B_{10}>3)=33.7\%$), 2D yield reaches $\ln B_{10}=2.87$ ($B_{10}=17.6$, $47.8\%$), and **2D combined crosses solidly into strong evidence ($\ln B_{10}=3.75$, $B_{10}=42.4$, Occam `-0.89`, posterior $97.7\%$ for equal prior odds, $P(\ln B_{10}>3)=61.5\%$ at `0.1%` $H_0$ false-positive rate; P-wave reaches $\ln B_{10}=5.00$, $B_{10}=148.6$, $99.3\%$)**.

8. **Mass-window & $\omega/\phi$ peak-masking ablation (`verify_checks.py`):** Extracting exact sub-blocks of the same `ALICE3_6yr` $\Sigma_{\rm 2D}$ confirms robustness against masking out the narrow vector-meson peaks (ALICE 3 LoI p. 104) and isolates the sum-rule compensation dip:
   - Masking $\omega$ (`0.775`) and $\phi$ (`1.05` GeV) completely (10 clean bins): `dNdM = 5.02`, `y2d = 6.68`, `comb = 8.15` (`88%` of full `9.27`, `1.62x`, $\ln B_{10}=3.25$).
   - Restricting to `M <= 1.20 GeV` (`arXiv:2512.10597` Sec. 6 window, 10 bins): `dNdM = 5.24`, `y2d = 7.09`, `comb = 8.91` (`96%` of full `9.27`, `1.70x`).
   - Restricting to `M <= 1.05 GeV` (dropping the `M = 1.20 GeV` sum-rule compensation dip): `dNdM = 3.39`, `y2d = 4.26`, `comb = 6.26` (`1.85x`) — proving that the **`M = 1.20 GeV` sum-rule compensation dip alone supplies `+2.65` units of $\Delta\chi^2$ (`30%` of the total information)**, whereas `1.35–1.50 GeV` adds only `+0.36`.
   - Hardest clean LMR window (`0.40 <= M <= 1.20 GeV`, no $\omega/\phi$, 7 bins): `dNdM = 4.42`, `y2d = 6.25`, `comb = 7.39` (`1.67x`).

9. **Helicity (`HX`) vs Collins–Soper (`CS`) frame polarization (`verify_checks.py`):** Computing exact covariant `CS`-frame single-electron acceptance and Cramér–Rao $K_{\rm pol}^{\rm CS}$ (verified against `HX` to $<10^{-6}$ at $p_T\to 0$ and to $<0.1\%$ in isotropic acceptance) shows a sharp experimental trade-off: although `CS` has cleaner geometric acceptance leverage (median $K_{\rm pol}^{\rm CS}=3.20$ vs `4.71` in `HX`, median $\sigma_\lambda^{\rm CS}=0.051$ vs `0.054`), transverse radial flow aligns with the `HX` axis rather than the longitudinal `CS` bisector at midrapidity, so **`HX` yields $3.5\text{--}3.7\times$ larger polarization gain above 2D yield (`7.28`) than `CS`** across all three modes: `isotropic_vec` (`+1.99` -> `9.27` in `HX` vs `+0.57` -> `7.85` in `CS`), `pwave_pipi` (`+4.76` -> `12.04` vs `+1.31` -> `8.59`), and `inmed_split_L` (`+9.18` -> `16.46` vs `+2.47` -> `9.75`). ALICE 3 should therefore measure $\lambda_\theta(M, p_T)$ in the **`HX` frame**.

10. **Fireball-dynamics sensitivity & unmodeled-confounder false-positive audit (`verify_checks.py --dynamics`):** Varying radial acceleration $a_\perp \in \{0.065, 0.088, 0.115\}\ c^2/\text{fm}$, initial thermalization time $\tau_0 \in \{0.25, 0.40, 0.65\}\text{ fm}/c$ ($T_0=418\text{--}569$ MeV), and switching to a sharp `step` chiral-spin envelope keeps 6-year `isotropic_vec` combined reach stable across `7.94–10.86` (`1.47x–1.89x` over 1D `dN/dM`): weak/strong flow gives `9.08 / 10.86` (`1.73x / 1.89x`), early/late $\tau_0$ gives `8.72 / 7.94`, and `step` envelope gives `10.64` (confirming our smooth `tanh` envelope is conservative). Conversely, injecting pure-$H_0$ unmodeled confounders into the $H_1^*$ estimator shows that none can fake a $3\sigma$ signal on 2D combined (all $|Z_{\rm FP}| \le 0.69\sigma$): QGP $\mathcal{O}(g)$ `wexp` vs `full` leaks $+1.12\sigma$ (`a_bias = +0.48`) into 1D `dN/dM` but is halved to $+0.69\sigma$ (`+0.23`) on 2D combined while triggering a large global goodness-of-fit residual ($\chi^2_{\rm resid}=18.26$); shifting $c_L\in\{0.5, 2.0\}$, $a_\perp\pm 15\%$, or $\tau_0+25\%$ produces $|Z_{\rm FP}| = 0.26\text{--}0.64\sigma$ with `93–97%` of the mismatch isolated in $\chi^2_{\rm resid}$ (`2.55–6.36`).

### 4.4 Cocktail Subtraction Impact (Inclusive vs Prompt Excess)
Without DCA heavy-flavor rejection and light-flavor cocktail subtraction (using ALICE Run 2 Table 1 minus Table 2 cocktail, grid mean $f_{\rm exc}=0.333$, nuisance $\sigma_{\rm cock}=12\%$, unpolarized cocktail dilution in $\lambda_\theta^{\rm HX}$, under consistent `A3_6yr` stat/eff/bkg/pol covariance):

| Inclusive Observable (`ALICE3_6yr`, unsubtracted, $f_{\rm exc}=0.333$) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\kappa_{\rm req}^{(3\sigma)}$ ($\sigma_{\rm 1D,req}^{(3\sigma)}$) |
|---|---:|---:|---:|---:|
| `isotropic_vec`: `dNdM` | 2.43 | 1.36 | 1.34 | 0.30 (1.50%) |
| `isotropic_vec`: `d2N_dMdpT` / `slope_M` (`ln_y` = 3.28) | 5.62 / 5.53 | 3.25 / 3.27 | 3.20 / 3.20 | 0.55 (2.71%) |
| `isotropic_vec`: `lambda_HX` (diluted) | 1.72 | 1.20 | 1.21 | 0.17 (0.86%) |
| `isotropic_vec`: `combined_yield_pol` (diluted) | 7.34 | 4.32 | 4.27 | 0.66 (3.23%) |
| `pwave_pipi` / `inmed_split_L`: `combined_yield_pol` (diluted) | 9.22 / 11.40 | 5.72 / 7.43 | 5.67 / 7.39 | 0.77 (3.80%) / 0.90 (4.42%) |

DCA heavy-flavor rejection and light-flavor cocktail subtraction therefore remain indispensable.

---

## 5. Optimal $(M, p_T)$ Window, Parameter Reach, and Physics Ablations

### 5.1 Full-Covariance Leave-One-Bin-Out Optimal Kinematic Window (Fig. 4a)
Under the full-covariance `ALICE3_6yr` model ($I_{\rm eff} = 9.30$):
- Full grid (`0.3–1.5` GeV, all $p_T$): `raw=23.76, fisher=9.30, prof=9.07, eta_deg=0.392`
- `peak+comp` (`0.60–1.50` GeV, $p_T\ge 1.0$ GeV): `raw=17.05, fisher=6.64, prof=6.46, eta_deg=0.390` (captures 71% of full information!)
- `LMR_peak` (`0.60–1.05` GeV, $p_T\ge 1.0$ GeV): `raw=11.57, fisher=4.50, prof=4.31, eta_deg=0.389`
- `low_pT` (`0.30–1.50` GeV, $p_T<1.0$ GeV): `raw=11.97, fisher=4.62, prof=4.47, eta_deg=0.386`
- **Top 8 individual bins by full-covariance leave-one-bin-out $\Delta I_{\rm eff}$ (`isotropic_vec`):**
  1. $(M=0.850,\ p_T=0.30)$: $\Delta I_{\rm eff}=0.342$ ($\Delta Y/Y=+8.14\%$, $\sigma_Y=9.0\%$)
  2. $(M=0.850,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.254$ ($\Delta Y/Y=+4.64\%$, $\sigma_Y=11.1\%$, $\Delta\lambda=-0.056$, $\sigma_\lambda=0.065$)
  3. $(M=0.850,\ p_T=0.60)$: $\Delta I_{\rm eff}=0.168$ ($\Delta Y/Y=+7.28\%$, $\sigma_Y=8.2\%$)
  4. $(M=0.700,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.146$ ($\Delta Y/Y=+6.15\%$, $\sigma_Y=11.6\%$, $\Delta\lambda=-0.061$, $\sigma_\lambda=0.067$)
  5. $(M=0.775,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.139$ ($\Delta Y/Y=+7.22\%$, $\sigma_Y=16.4\%$ [$\omega$ penalty], $\Delta\lambda=-0.051$, $\sigma_\lambda=0.075$)
  6. $(M=1.200,\ p_T=1.50)$: $\Delta I_{\rm eff}=0.136$ ($\Delta Y/Y=-11.44\%$, $\sigma_Y=8.5\%$ — **sum-rule compensation dip!**)
  7. $(M=0.850,\ p_T=2.00)$: $\Delta I_{\rm eff}=0.130$ ($\Delta Y/Y=+4.75\%$, $\sigma_Y=8.3\%$, $\Delta\lambda=-0.044$, $\sigma_\lambda=0.047$)
  8. $(M=1.200,\ p_T=1.00)$: $\Delta I_{\rm eff}=0.118$ ($\Delta Y/Y=-11.44\%$, $\sigma_Y=8.5\%$)

Because the $\omega$ cocktail peak inflates yield errors at $M=0.775$ GeV (`16.4–19.7%`) and low-$M$ LF/acceptance errors penalize $M=0.30$ GeV, the optimal contrast pairs the **clean upper/lower $\rho$ shoulders ($M=0.70, 0.85$ GeV, across both low-$p_T$ yield and high-$p_T$ polarization)** directly against the **sum-rule-mandated IMR compensation dip ($M=1.20$ GeV)**!

### 5.2 Scan Over $(\Gamma_\rho, A_\rho)$ and Cross-Energy Comparison (Fig. 4b)

| $\Gamma_\rho$ [GeV] | $A_\rho/\rho_{H_0}$ | $\max|\Delta G/G|_{\rm Ding}$ (270 MeV) | `6-yr dNdM` | `6-yr y2d` | `6-yr comb` | `1-yr comb` | `Run2-like y2d` | $\sigma_{\rm 1D,req}^{(3\sigma)}$ (comb) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0001 / 0.0002 / 0.0004 / 0.0006 / 0.0010 | 0.48 / 1.92 / 5.33 / 13.64 / 30.69 | 0.58 / 2.34 / 6.50 / 16.64 / 37.43 | 0.66 / 2.64 / 7.33 / 18.76 / 42.28 | 0.58 / 2.30 / 6.38 / 16.32 / 36.70 | 0.11 / 0.42 / 1.18 / 3.02 / 6.80 | 1.31% / 2.79% / 5.22% / 10.05% / 17.39% |
| 0.35 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0006 / 0.0010 / 0.0014 | 0.50 / 1.98 / 5.51 / 14.11 / 31.75 | 0.66 / 2.63 / 7.31 / 18.71 / 42.10 | 0.84 / 3.36 / 9.30 / 23.75 / 53.43 | 0.69 / 2.77 / 7.67 / 19.58 / 43.95 | 0.11 / 0.44 / 1.23 / 3.14 / 7.06 | 1.62% / 3.39% / 6.12% / 11.13% / 18.72% |
| 0.50 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0007 / 0.0012 / 0.0018 | 0.38 / 1.52 / 4.23 / 10.83 / 24.36 | 0.57 / 2.30 / 6.38 / 16.33 / 36.75 | 0.88 / 3.48 / 9.61 / 24.41 / 54.58 | 0.68 / 2.70 / 7.46 / 18.98 / 42.41 | 0.10 / 0.40 / 1.10 / 2.81 / 6.33 | 1.71% / 3.54% / 6.23% / 10.96% / 18.11% |

**Cross-energy reach (at fixed `ALICE3_6yr`-equivalent fractional precision, fiducial $H_1^*$):** ALICE 5.02 TeV (`QGP_frac[0.6–1.0]=0.50`, `1D=5.51`, `y2d=7.31`, `comb=9.30` / `prof=9.07`) substantially outperforms STAR 54.4 (`0.36`, `2.20`, `3.47`, `4.68` / `4.64`), STAR 27 (`0.33`, `1.48`, `2.30`, `3.54` / `3.52`), and NA60 17.3 (`0.43`, `2.40`, `3.66`, `5.16` / `5.13`) because higher $T_0$ keeps the fireball longer inside $T_{\rm ch} < T < 3T_{\rm ch}$.

### 5.3 Physics Systematic Ablations (Unified 7-Point `Tsw` Grid & `ALICE3_6yr` Covariance)

| Variation | `1D dNdM` | `y2d` | `lam` | `comb` (Fisher) | `comb` (prof) | `eta_deg` |
|---|---:|---:|---:|---:|---:|---:|
| Baseline (`full`, $c_L=1.0$, $T_{\max}=3T_{\rm ch}$, $\rho+\omega$) | 5.51 | 7.31 | 1.53 | 9.30 | 9.07 | 0.392 |
| $T_{\max}=2.5\,T_{\rm ch}$ (0.388 GeV) | 4.04 | 4.70 | 0.91 | 6.01 | 5.83 | 0.370 |
| $T_{\max}=2.0\,T_{\rm ch}$ (0.310 GeV) | 2.24 | 2.57 | 0.44 | 3.36 | 3.27 | 0.377 |
| $H_0$ + Ghiglieri–Moore $\mathcal{O}(g)$ (`wexp`) | 5.01 | 6.45 | 1.70 | 8.14 | 7.94 | 0.375 |
| $H_0$ strict NLO (`nlo`, no LPM) | 6.64 | 8.95 | 0.62 | 10.94 | 10.71 | 0.367 |
| Polarization $c_L=0.0$ / `0.5` / `2.0` | 5.51 | 7.31 | 0.07 / 1.12 / 1.91 | 7.70 / 8.79 / 9.75 | 7.41 / 8.54 / 9.53 | 0.400 / 0.394 / 0.389 |
| $\rho$ only (no $\mathrm{SU}(4)$ $\omega$ partner) | 4.46 | 5.92 | 1.26 | 7.54 | 7.36 | 0.391 |
| Dropped mass $m_\rho^* = 0.65$ GeV | 9.76 | 15.67 | 2.28 | 20.42 | 20.51 | 0.579 |

Crucially, `c_L=0.0` (no transverse NLO/LPM radiation) collapses the isotropic-$\rho$ polarization channel (`1.53 -> 0.07`, lowering `comb prof` from `9.07` to `7.41`), confirming that **separated $(\rho_T,\rho_L)$ NLO+LPM tables** are required to lock down the polarization contribution.

---

## 6. Convergence Study (One Size Beyond Relied Grid)

1. **Fireball quadrature** at $(M=0.775, p_T=1.50)$ GeV, ALICE 5.02 TeV:

| Grid `(n_tau, n_r, n_phi, n_eta)` | $Y_{H_0}$ | $\delta Y/Y$ vs finest | $(Y_{H_1}-Y_{H_0})/Y_{H_0}$ | $\lambda_{H_0}^{\rm HX}$ | $\Delta\lambda^{\rm HX}$ |
|---|---:|---:|---:|---:|---:|
| `(20, 3, 6, 6)` | `8.105164e-03` | `+0.752%` | `+0.06853` | `+0.08797` | `-0.02806` |
| `(30, 4, 8, 9)` | `8.006837e-03` | `-0.470%` | `+0.07029` | `+0.09232` | `-0.02868` |
| **`(40, 5, 10, 12)` (relied)** | `8.035536e-03` | **`-0.113%`** | `+0.06784` | `+0.09092` | `-0.02805` |
| `(64, 8, 14, 18)` (one beyond) | `8.044666e-03` | `0.000%` | `+0.06712` | `+0.09088` | `-0.02787` |

2. **Lattice-twin $\omega$ quadrature** at $T=0.27$ GeV, $A_\rho=0.5$, $\Gamma_\rho=0.35$ GeV:

| $n_\omega$ | $\delta\rho(m_\rho^*)$ [GeV$^2$] | Rel. diff vs `800` | $\max|\Delta G/G|_{\rm Ding}$ | sum-rule err |
|---:|---:|---:|---:|---:|
| 150 | `0.097119` | `-1.336%` | `0.00059` | `1.53e-16` |
| 250 | `0.097946` | `-0.497%` | `0.00059` | `3.75e-16` |
| **400 (relied)** | `0.098259` | **`-0.179%`** | `0.00059` | `2.04e-16` |
| 800 (one beyond) | `0.098434` | `0.000%` | `0.00059` | `4.77e-16` |

3. **Acceptance & Cramér–Rao $K_{\rm pol}$ angular quadrature** (`|eta_e| < 1.75, pT_e > 0.2` GeV):

| Grid `(n_y, n_c, n_p)` | `(0.70, 1.50)` $\mathcal{A}$ | `(0.70, 1.50)` $K_{\rm pol}$ | `(0.85, 2.60)` $\mathcal{A}$ | `(0.85, 2.60)` $K_{\rm pol}$ |
|---|---:|---:|---:|---:|
| `(4, 24, 12)` | `2.19839` | `5.0882` | `2.53525` | `4.7246` |
| **`(6, 48, 24)` (relied)** | `2.16136` (`+0.10%`) | `5.1193` (`-0.93%`) | `2.54498` (`+0.02%`) | `4.8136` (`+0.55%`) |
| `(10, 80, 40)` (one beyond) | `2.15919` | `5.1676` | `2.54455` | `4.7874` |

4. **Full-covariance profile-likelihood global optimum (`ALICE3_6yr`):** `n_restarts = 1, 3, 6` all converge to **`9.065016`** (8-digit identical; linearized Fisher `9.302040`, equilibrated correlation condition number `195.3`).

---

## 7. Reproducibility and Files

All data, code, figures, and outputs live self-contained in this submission folder:
- `data/`: `alice_T{1..5}.json` (`ins2693299`), `star_T{3..5}.json` (`ins2755369`), `laine_rates_compact.npz` (`1407.7955` + `1310.0164` + `1410.4203`), `lattice_constraints.json` (`1012.4963`, `1604.06712`, `1512.07249`), `na60_and_benchmarks.json` (`0812.3100`, `2309.03189`, `2211.02491`, `2308.16704`, `2512.10597`).
- `spectral_models.py`, `fireball_and_pol.py`, `error_model.py`, `run_analysis.py`, `verify_checks.py`.
- `results_summary.json`, `fig1_spectral_and_lattice.png`, `fig2_data_calibration.png`, `fig3_observables_H1_vs_H0.png`, `fig4_fisher_and_precision.png`, `fig5_error_model_and_corr.png`, `fig6_validation_and_roadmap.png`.

Reproduce all tables and figures on 1 CPU core (~8.9 min, including 400 paired nonlinear profile-likelihood toys and $3\times 10^6$-pair combinatorial MC), or run the standalone verification & extended robustness suite (576-bin 3D sufficiency, nuisance decomposition, flat-prior/Bayesian evidence, $\omega/\phi$ masking, `HX` vs `CS` frame, 4,000-toy $K_{\rm pol}$, and DPI in ~56 s; add `--dynamics` for the fireball-dynamics & confounder false-positive audit):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_checks.py --dynamics
```

## 8. Prior Art, Scope Limits, and Weakest Step

- **Closest prior work:** Glozman (`2209.10235`, poses the problem qualitatively); Seck et al. (`2309.03189`, polarization formalism below/at $T_{\rm ch}$); Gao, Wu, Gale, Jackson, Jeon (`2412.15052`, `2605.30180`, 3+1D iEBE-MUSIC NLO dilepton polarization at LHC 5.02 TeV, without testing a broad $\rho/\omega$ above $T_{\rm ch}$); Wu et al. (`2611.23506`, SPS/RHIC iEBE-MUSIC + SMASH, flagging $\epsilon_{\rm sw}$ uncertainty); Stoecker, Satarov, Vovchenko (`2603.24219`, constant $T_{\rm IMR}$); ALICE (`2308.16704`, `2211.02491`), STAR (`2402.01998`), and Bailhache & Appelshäuser (`2512.10597`).
- **Weakest steps & open work:** (1) The exact bin-to-bin systematic correlation structure and polarization acceptance-unfolding systematic ($\sigma_{\rm pol,acc}$) of ALICE 3 are modeled parametrically from the LoI (`2211.02491`) and ALICE Run 2 (`2308.16704`) rather than full GEANT4/DelphesO2 detector unfolding; varying correlation assumptions and $\sigma_{\rm pol,acc}$ shifts the conservative isotropic 6-year reach over `7.49–14.01` ($2.74\text{--}3.74\sigma$). (2) Because Laine's public `mesh_full.dat` tabulates only $2\rho_T+\rho_L$, NLO+LPM polarization uses a Ward-identity-consistent ansatz parametrized by $c_L$ (ablating $c_L\in[0,2]$ shifts `comb prof` over `[7.41, 9.53]` and `lambda_HX` over `[0.07, 1.91]`). (3) Additional scope limits: calibrated 2+1D isentropic fireball (no viscosity, event-by-event fluctuations, or pre-equilibrium emission); $s/T^3$ slightly above HotQCD (`9.84/15.86` vs `~6.6/13`); finite-$k$ `eval_delta_rho_k` ansatz (`~25%` fixed-$M$ integral drift at $k=2$ GeV); unpolarized cocktail approximation in inclusive polarization dilution; and quenched Ding 2011/2016 + $N_f=2$ Brandt 2016 lattice inputs rather than physical-mass $N_f=2+1$ continuum correlators.
