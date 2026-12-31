# PC-007886: Statistical Distinguishability Test for a Broad $\rho/\omega$-Like Excitation Above the Chiral Crossover

## Executive Summary & Exact Answer

**Question (PC-007886):** Can a quantitative feature of measured low-mass dilepton emission identify a broad $\rho$-like excitation specifically from matter above the chiral crossover ($T > T_{\rm ch} \approx 155$ MeV), compared to thermal partonic annihilation folded through the evolving fireball, after accounting for freeze-out decays, cooler hadronic thermal radiation, and switching/cocktail uncertainties?

**Answer (calibrated 2+1D fireball + lattice-constrained non-straw-man test + count- and correlated-systematics ALICE 3 covariance model):** **For conservative isotropic spin-1 $\rho/\omega$ emission ($\lambda_\theta^{\rm HX',\rho}=0$), $3\sigma$ distinguishability is not robustly reached in ALICE 3—neither in current data, nor in a 1-year central dataset, nor in a 6-year central (0–10%) Pb–Pb program at the published LoI Sec. 3.3.3.1 acceptance ($|\eta_e|<0.8$: $\Delta\chi^2_{\rm prof}=8.66$ [$2.94\sigma$] at $35\text{ nb}^{-1}$, $8.64$ at Table 2's $33.6\text{ nb}^{-1}$)—and even an author extrapolation to the full barrel ($|\eta_e|<1.75$) reaches only a marginal $3.01\sigma$ if $S/B$ is optimistically held fixed while falling to $2.81\sigma$ once wider-$\eta$ combinatorial background growth is included. Reaching $>3\sigma$ robustly requires non-isotropic in-medium $\rho/\omega$ polarization ($3.3\text{--}3.8\sigma$ in 6-year $|\eta_e|<0.8$), a stronger excitation amplitude, or $\sim 20\text{--}30\%$ tighter systematic control; under one consistent error model, 2D yield plus HX polarization still provides a modest but genuine $1.6\text{--}1.7\times$ $\Delta\chi^2$ gain over $p_T$-integrated $dN/dM$.**

When the broad $\rho/\omega$-like excitation ($T_{\rm ch} < T < T_{\max}$, with approximate $\mathrm{SU}(4)$ partner weight $C_\omega / C_\rho = 1/9$ per Glozman 2023) is constrained **not** to be a straw-man additive bump, but to obey positivity, the exact subtracted vector sum rule (Brandt et al. 2016 Eq. 13), unchanged electrical conductivity, UV continuum restoration, and continuum-extrapolated lattice Euclidean vector correlator bounds ($\max_{\tau T\in[0.2,0.5]}|\Delta G_{ii}|/G_{ii} \le 0.0015$), and when experimental uncertainties are derived from expected counts, exact single-electron acceptance-weighted polarization Cramér–Rao leverage, and bin-to-bin correlated systematics calibrated to the ALICE 3 Letter of Intent (`arXiv:2211.02491`, Tables 2–4 & Sec. 3.3.3) and ALICE Run 2 (`arXiv:2308.16704`, Sec. 3.3 & Fig. 5) — propagated consistently from **one single $144\times 144$ 2D covariance matrix** $\Sigma_{\rm 2D}$ to every 1D and 2D observable — the following quantitative conclusions hold for our fiducial benchmark ($m_\rho^* = 0.775$ GeV, $\Gamma_\rho = 0.35$ GeV, $A_\rho/\rho_{H_0}(m_\rho^*) = 0.5$, $T_{\max} = 3 T_{\rm ch} = 0.465$ GeV, central 0–10% Pb–Pb $\sqrt{s_{\rm NN}} = 5.02$ TeV, conservative isotropic spin-1 polarization $\lambda_\theta^{\rm HX',\rho}=0$, marginalized over $T_{\rm sw}\in[150,175]$ MeV, $\alpha_{\rm QGP}$, $\alpha_{\rm had}$, $\Delta\Gamma_{\rm had}$, and $\alpha_{\rm fo\rho}$):

1. **Current experiments and Run 4 ITS3 cannot distinguish $H_1^*$ from $H_0$:** Against real ALICE Run 2 central Pb–Pb 5.02 TeV excess data (`ins2693299`, Table 2, with proper rapidity-integrated single-electron acceptance), $\chi^2(H_0)=1.305$ and $\chi^2(H_1^*)=1.280$ ($\Delta\chi^2 = -0.026$, 7 bins). Under a Run 2-like correlated yield covariance ($\sigma_{\rm stat}=20\%$, $\sigma_{\rm syst}=25\%$ correlated across bins), $A_\rho=0.5$ yields only $\Delta\chi^2_{\rm Fisher} = 1.10\text{--}1.23$ ($\approx 1.1\sigma$), reaching $\Delta\chi^2_{\rm Fisher} = 6.33\text{--}7.06$ only at $A_\rho = 1.2$. ALICE Run 4 ITS3 ($10\text{ nb}^{-1}$, $|\eta_e|<0.8$) reaches only $\Delta\chi^2_{\rm prof}=2.68$ ($1.64\sigma$).
2. **Published ALICE 3 1-year central (0–10%) midrapidity benchmark ($L_{\rm int} = 5.6\text{ nb}^{-1}$, $|\eta_e|<0.8$, LoI Sec. 3.3.3.1, Figs. 53–57) stays well below $3\sigma$ for isotropic $\rho/\omega$:** Reproducing the ALICE 3 LoI 1D total uncertainty band of `6.0%–8.0%` across $0.4 \le M \le 1.3$ GeV outside the $\omega$ (`17.4%`) and $\phi$ (`11.2%`) peaks (median `6.93%`), the count-derived 2D per-bin polarization uncertainty is statistics-limited at $\sigma(\lambda_\theta^{\rm HX}) = 0.061\text{--}0.194$ (min–90th percentile, median `0.112`, roughly $2\text{--}3\times$ larger than an assumed `0.05`). Under this unified covariance model, conservative isotropic $\rho/\omega$ gives $\Delta\chi^2_{\rm prof} = 4.76$ ($2.18\sigma$) for 1D $dN/dM$, $6.57$ ($2.56\sigma$) for 2D $d^2N/dM\,dp_T$, $0.80$ ($0.90\sigma$) for $\lambda_\theta^{\rm HX}(M,p_T)$ alone, and **$7.44$ ($2.73\sigma$; Fisher $7.67$)** for combined $(d^2N/dM\,dp_T,\,\lambda_\theta^{\rm HX})$. Only the strongly polarized in-medium $L$-split scenario crosses $3\sigma$ in 1 year (`10.08`, $3.17\sigma$).
3. **Primary 6-year central (0–10%) midrapidity ALICE 3 benchmark ($L_{\rm int} = 35\text{ nb}^{-1}$ [Table 2 exact $33.6\text{ nb}^{-1}$], keeping the published LoI Sec. 3.3.3.1 acceptance $|\eta_e|<0.8$ and simulated $S/B(M)$) still does NOT robustly reach $3\sigma$ for conservative isotropic $\rho/\omega$, while reaching $3.3\text{--}3.8\sigma$ for non-isotropic modes:** Note that in the ALICE 3 LoI (`arXiv:2211.02491`), central 0–10% studies (Sec. 3.3.3.1, Figs. 53–57; Sec. 3.3.3.3, Fig. 60) use $|\eta_e|<0.8$ (evaluated at $5.6\text{ nb}^{-1}$), whereas $|\eta_e|\le 1.75$ and $35\text{ nb}^{-1}$ (`33.6 nb^-1` in Table 2 and figure legends) are used in Sec. 3.3.3.2 (Figs. 58–59) specifically for semi-central (30–50%) elliptic-flow studies. Retaining the directly LoI-simulated central acceptance $|\eta_e|<0.8$ at the 6-year Run 5+6 Pb–Pb luminosity ($N_{\rm ev}^{0\text{--}10\%} = 2.70\times 10^{10}$ at $35\text{ nb}^{-1}$) reduces 2D polarization statistical errors to `0.020–0.075` (min–p90, median `0.040`; total `0.038–0.098`, median `0.067` with a `0.03` acceptance/unfolding systematic), while propagated 1D $dN/dM$ errors remain `6.00%–7.95%` outside $\omega/\phi$ (median `6.83%`; `6.00%` at $M=0.70$ GeV). Under this single unified covariance matrix (strictly satisfying the Data Processing Inequality across all derived observables):
   - **Effective inverse slope $T_{\rm eff}(M)$** ($0.4<p_T<1.9$ GeV): $\Delta\chi^2_{\rm prof}=0.12$ ($0.34\sigma$; requires $11\times$ tighter errors, $\kappa_{\rm req}^{(3\sigma)} = 0.09$) — genuinely blind because the sum-rule mass dipole cancels radial-flow-weighted $m_T$ slopes.
   - **$p_T$-integrated $dN/dM$** (1D, propagated from $\Sigma_{\rm 2D}$): $\Delta\chi^2_{\rm raw}=15.22 \to \Delta\chi^2_{\rm Fisher}=5.41$, $\Delta\chi^2_{\rm prof}=5.21$ ($2.28\sigma$; $\kappa_{\rm req}^{(3\sigma)}=0.71$, corresponding to `4.27%` 1D total error at $M=0.70$ GeV). Adding 1D $\lambda_\theta^{\rm HX}(M)$ gives `5.49` ($2.34\sigma$).
   - **2D differential yield $d^2N/dM\,dp_T$**: $\Delta\chi^2_{\rm Fisher}=7.29$, $\Delta\chi^2_{\rm prof}=7.02$ ($2.65\sigma$; $\kappa_{\rm req}^{(3\sigma)}=0.87$, equivalent 1D `5.22%`), a real but modest **$1.35\times$** gain over 1D $dN/dM$ (and `slope_M` retains `6.94` vs `ln_d2N_dMdpT` `7.69`, strictly obeying DPI).
   - **2D combined $(d^2N/dM\,dp_T,\ \lambda_\theta^{\rm HX}(M,p_T))$:**
     - **Isotropic spin-1 $\rho/\omega$ ($\lambda_\theta^{\rm HX',\rho}=0$, conservative):** $\Delta\chi^2_{\rm raw}=22.66 \to \Delta\chi^2_{\rm Fisher}=8.89$, $\Delta\chi^2_{\rm prof}=8.66$ (**$2.94\sigma$**, **$1.66\times$** gain over 1D $dN/dM$; exact Table 2 $33.6\text{ nb}^{-1}$ gives `8.64`, $2.94\sigma$; $\kappa_{\rm req}^{(3\sigma)}=0.99$ / equivalent 1D `5.95%`, $\kappa_{\rm req}^{(5\sigma)}=0.55$ / `3.29%`). Yield (`7.29`) + polarization (`1.30`) shows `+0.30` super-additive degeneracy breaking (`8.89 > 8.59`). In 400 paired correlated toys, $H_1^*$ median $q_0$ is `8.71` ($2.95\sigma$) with $P(Z\ge 3\sigma)=46.5\%$ (vs `19.2%` for 1D $dN/dM$). Across systematic-correlation, background-bias, and polarization-systematic variations, combined $\Delta\chi^2_{\rm prof}$ spans **`[7.01, 13.10]` ($2.65\text{--}3.62\sigma$)**, while `comb / dN/dM` spans **`1.56x–3.26x`** (largest when yield systematics are strongly correlated across $p_T$ within each mass bin). Under the NLO Ward-identity polarization ablation $c_L \in [0, 2]$, combined $\Delta\chi^2_{\rm Fisher}$ spans **`[7.57, 9.25]`** (`prof`: `[7.28, 9.04]`; `lambda_HX` alone `[0.06, 1.59]`).
     - **Author full-barrel extrapolation ($|\eta_e|<1.75$, $35\text{ nb}^{-1}$, NOT a published central LoI configuration) & LoI semi-central (30–50%) check:** extending the full ALICE 3 barrel outer TOF+RICH coverage (Table 4 & Sec. 3.3.3.3; simulated in Sec. 3.3.3.2 only for semi-central 30–50% $v_2$) to central 0–10% collisions reaches only a marginal **`9.07` ($3.01\sigma$)** if LoI $S/B(M)$ is optimistically kept constant, **`8.69` ($2.95\sigma$)** (`dNdM = 4.78`, `y2d = 6.67`, `1.82x`) with a matched pair rapidity-gap cut $|\Delta\eta_{ee}|<1.6$ (the exact maximum single-electron separation of $|\eta_e|<0.8$, giving MC $(S/B)_{\rm rat}=0.85/0.84/0.81$), and **falls to `7.90` ($2.81\sigma$)** (`dNdM = 3.68`) when uncut 3M-pair MC wide-$|\Delta\eta_{ee}|$ combinatorial growth is included (`S/B` drops to `0.73x` at $0.70$ GeV and `0.45x` at $1.20$ GeV). Evaluating the actual published LoI Sec. 3.3.3.2 semi-central (30–50%) Pb–Pb configuration directly ($|\eta_e|<1.75$, $35\text{ nb}^{-1}$, 20% centrality width, $dN_{\rm ch}/d\eta=426$, $T_0=375$ MeV, `QGP_frac[0.6–1.0]=0.43`, scaled LF/HF/$S/B$) yields only **`4.57` ($2.14\sigma$; 1D `3.31`, 2D yield `3.92`, pol `0.65`)**, confirming that central 0–10% remains the optimal centrality class.
     - **P-wave $\pi\pi$-like $\rho/\omega$ (Speranza–Jaiswal–Friman Eq. 18):** $\Delta\chi^2_{\rm Fisher}=11.10$, $\Delta\chi^2_{\rm prof}=10.95$ (**$3.31\sigma$**; $\kappa_{\rm req}^{(3\sigma)}=1.14$, equivalent 1D `6.82%`).
     - **In-medium $L$-split $\rho/\omega$ (Seck-like longitudinal dip):** $\Delta\chi^2_{\rm Fisher}=14.51$, $\Delta\chi^2_{\rm prof}=14.46$ (**$3.80\sigma$**; $\kappa_{\rm req}^{(3\sigma)}=1.34$, equivalent 1D `8.02%`).
4. **Systematics-limited regime & key caveats:** In 6-year central midrapidity ALICE 3, the measurement is **systematics-limited**, not statistics-limited: tripling integrated luminosity to $100\text{ nb}^{-1}$ lifts isotropic `combined` only from `8.66` to `9.13` ($3.02\sigma$), whereas a 30% reduction in systematics lifts `combined` to `15.01` ($3.87\sigma$, and 1D $dN/dM$ to `8.74`). Sensitivity drops strongly with $T_{\max}$ (`2.5 T_ch`: `prof = 5.52`; `2.0 T_ch`: `3.08`) and requires both DCA heavy-flavor rejection and light-flavor cocktail subtraction (on unsubtracted inclusive ALICE-like yields with $f_{\rm exc}=0.333$, 6-year $|\eta_e|<0.8$ `combined` falls to `4.13`, $2.03\sigma$). All results use a calibrated 2+1D isentropic cylindrical fireball and constrained spectral ansatz — **not** full 3+1D viscous hydrodynamics + UrQMD/SMASH afterburner or pre-equilibrium kinetic theory.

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
| Euler-rotation HX $\lambda_\theta$ vs 1M MC boost | `+0.35342` vs `+0.35126` | $\lvert\text{diff}\rvert = 0.00216$ (stat. noise) |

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

To replace ad-hoc independent per-bin assumptions (note that `arXiv:2512.10597` Sec. 6 summarizes the ALICE 3 LoI `<8%` total uncertainty over a large 1D mass range, not per 2D $(M,p_T)$ bin, and quotes no polarization uncertainty), we construct a unified $144\times 144$ covariance matrix $\Sigma_{\rm 2D} = \Sigma_{\rm stat} + \Sigma_{\rm syst}$ on the 72 yield and 72 polarization bins $\mathbf{x} = (\mathbf{Y}_{\rm exc}, \boldsymbol{\lambda}_{\rm exc})$ in `error_model.py`, calibrated directly to the **ALICE 3 Letter of Intent** (`arXiv:2211.02491`, Tables 2–4 & Sec. 3.3.3, Figs. 53–60) and **ALICE Run 2** (`arXiv:2308.16704`, Sec. 3.3 & Fig. 5):

### 3.1 Expected Counts, Acceptance, LoI Attribution, and Exact Polarization Cramér–Rao Precision
In the ALICE 3 Letter of Intent (`arXiv:2211.02491`), central (0–10%, $\sigma_{0\text{--}10\%}=0.10\times 7.7\text{ b} = 0.77\text{ b}$) Pb–Pb thermal dielectron studies (Sec. 3.3.3.1 Figs. 53–57; Sec. 3.3.3.3 Fig. 60) use $|\eta_e| < 0.8$ and $L_{\rm int} = 5.6\text{ nb}^{-1}$ (1 heavy-ion month / 1 year, Table 2), whereas $|\eta_e| \le 1.75$ and $L_{\rm int} = 35\text{ nb}^{-1}$ (Table 2 and figure legends: $33.6\text{ nb}^{-1}$ for 6 years in Run 5+6) are used in Sec. 3.3.3.2 (Figs. 58–59) specifically for **semi-central (30–50%)** elliptic-flow ($v_2$) studies, while Table 4 and Sec. 3.3.3.3 specify $|\eta| < 1.75$ as the physical outer TOF+RICH barrel acceptance. We therefore distinguish three central 0–10% Pb–Pb configurations explicitly:
- **`ALICE3_1yr` (published LoI central 0–10% study, Sec. 3.3.3.1, Figs. 53–57):** $L_{\rm int} = 5.6\text{ nb}^{-1}$ ($N_{\rm ev} = 4.31\times 10^9$), $|\eta_e| < 0.8$, $p_{T,e} > 0.2$ GeV/$c$, $\text{DCA}_{ee} \le 1.2\sigma$ (76% prompt efficiency, 95% $c\bar{c}$ and 98% $b\bar{b}$ rejection), TOF+RICH prefilter PF1.
- **`ALICE3_6yr` (primary 6-year central 0–10% midrapidity benchmark):** keeps the published LoI Sec. 3.3.3.1 central acceptance ($|\eta_e| < 0.8$) and directly simulated central $S/B(M)$ / cocktail ratios, scaling only integrated luminosity to the 6-year Run 5+6 Pb–Pb total ($L_{\rm int} = 35\text{ nb}^{-1}$, $N_{\rm ev} = 2.70\times 10^{10}$; exact Table 2 $L_{\rm int} = 33.6\text{ nb}^{-1}$ is also evaluated as `ALICE3_6yr_33p6nb`).
- **`ALICE3_6yr_barrel_extrap` (author full-barrel extrapolation, NOT a published central LoI study):** our own extrapolation extending the ALICE 3 barrel outer TOF+RICH acceptance ($|\eta_e| < 1.75$, Table 4 & Sec. 3.3.3.3) to central 0–10% collisions at $35\text{ nb}^{-1}$. Using 3M-pair single-electron MC pairing (`run_analysis.py` Step C) at $|\eta_e|<1.75$ vs $|\eta_e|<0.8$, widening uncut central acceptance grows thermal signal by `2.65x–3.69x` (`3.19x` at $0.70$, `3.35x` at $0.85$, `3.59x` at $1.20$ GeV) but grows uncorrelated combinatorial pairs faster via large-$|\Delta\eta_{ee}|$ combinations (`2.83x–10.91x`: `4.38x` at $0.70$, `5.31x` at $0.85$, `7.97x` at $1.20$ GeV), lowering $S/B(M)$ to `0.728x` ($0.70$), `0.630x` ($0.85$), `0.450x` ($1.20$), and `0.338x` ($1.50$ GeV). We evaluate three variants: (i) the uncut MC-scaled $S/B$ variant, (ii) a matched pair rapidity-gap cut $|\Delta\eta_{ee}|<1.6$ (enforcing the exact maximum separation of $|\eta_e|<0.8$ inside the $|\eta_e|<1.75$ barrel, with exact cut acceptance/$K_{\rm pol}$ and MC $(S/B)_{\rm rat}=0.852/0.844/0.809$ at $M=0.70/0.85/1.20$ GeV), and (iii) an optimistic constant-$S/B$ upper bracket (assuming a tighter cut or inner-TOF prefilter holds $S/B$ fixed). For completeness, we also evaluate the actual published LoI Sec. 3.3.3.2 **semi-central (30–50%)** configuration ($|\eta_e|<1.75$, $35\text{ nb}^{-1}$, 20% centrality width, $dN_{\rm ch}/d\eta=426$, $R_0=4.4$ fm, scaled LF/HF/$S/B$). Note also that over our entire grid ($M\le 1.50$, $p_T\le 2.60$ GeV), single-electron transverse momentum is analytically bounded by $p_{T,e}\le \frac{1}{2}(p_T+\sqrt{M^2+p_T^2}) = 2.801 < 4.0\text{ GeV}/c$, so the LoI outer TOF+RICH upper cut $p_{T,e}<4\text{ GeV}/c$ is automatically satisfied everywhere (unit-tested in `run_analysis.py`).

In each contiguous bin $(\Delta M_i, \Delta p_{T,j})$ covering $M \in [0.25, 1.575]$ GeV and $p_T \in [0.15, 3.00]$ GeV, the expected reconstructed thermal excess count is $N_{{\rm exc},ij} = N_{\rm ev}\,Y_{{\rm exc},ij}\,\Delta M_i\,\Delta p_{T,j}\,\mathcal{A}_{ij}\,\epsilon_{\rm pair}$, where $\mathcal{A}_{ij} = \int_{-\eta_{\max}}^{\eta_{\max}} dy\,A_{\rm geom}(M_i,p_{T,j},y,\lambda_{ij})$ is the exact single-electron acceptance and $\epsilon_{\rm pair} = 0.55$ (tracking+PID+prefilter $\times 0.76$ DCA efficiency) matches ALICE 3 LoI Figs. 53 right and 55 right within $10\text{--}28\%$ across $0.5\text{--}1.5$ GeV (`raw thermal dN/dM`: $2.05\times 10^{-2}$ vs $2.2\times 10^{-2}$ at $M=0.50$, $7.47\times 10^{-3}$ vs $8.5\times 10^{-3}$ at $0.85$, $7.79\times 10^{-4}$ vs $1.0\times 10^{-3}$ at $1.50$; per-event significance `0.0092` vs `0.011` at $0.50$, `0.0047` vs `0.0055` at $0.85$, `0.0016` vs `0.0018` at $1.50$). Residual light-flavor cocktail ($\eta/\eta'$, $\omega(782)$ peak at $M=0.775$ GeV, $\phi(1020)$ peak at $M=1.05$ GeV; $T_{\rm LF}=0.26$ GeV), residual heavy-flavor ($T_{\rm HF}=0.50$ GeV, matching LoI Fig. 60 right), and combinatorial background $B_{ij}$ ($T_{\rm comb}=0.19$ GeV, matching both LoI Fig. 55 PF1 1D $S/B(M)$ and the ALICE Run 2 Fig. 5 $p_T$-dependence of $B/S$) give total raw signal $S_{ij} = N_{{\rm exc},ij} + N_{{\rm LF},ij} + N_{{\rm HF},ij}$ and yield statistical error $\sigma_{\rm stat}(Y_{{\rm exc},ij})/Y_{{\rm exc},ij} = \sqrt{S_{ij} + 2 B_{ij}} / N_{{\rm exc},ij}$.

For **polarization $\lambda_\theta^{\rm HX}(M, p_T)$**, fitting $(1 + \lambda \cos^2\theta^*) a(\cos\theta^*)$ under like-sign background subtraction $V(c) \propto S(c) + 2B(c)$ gives the exact $2\times 2$ Cramér–Rao information matrix for $(\ln S_{4\pi}, \lambda_S)$ (`acceptance_profile_and_Kpol` in `fireball_and_pol.py`), yielding $\sigma_{\rm stat}(\lambda_{{\rm exc},ij}) = K_{\rm pol}(M_i, p_{T,j})\,\sqrt{S_{ij} + 2 B_{ij}} / N_{{\rm exc},ij}$ plus the within-bin $(Y, \lambda)$ statistical correlation $\rho_{yl}$ induced by non-uniform $a(\cos\theta^*)$. In the uniform-$4\pi$ limit at $\lambda=0$, $K_{\rm pol} = \sqrt{45/4} = 3.3541$ and $\rho_{yl}=0$ identically; with real single-electron cuts ($|\eta_e| < 0.8$, $p_{T,e} > 0.2$ GeV), clipping $|\cos\theta^*|\to 1$ raises $K_{\rm pol}$ to `3.4–5.6` across $M=0.70\text{--}0.85$ GeV (median `4.77`; and `7–17` at $M=0.30$ GeV, with $(0.30, 0.30)$ essentially unmeasurable for polarization). Independent 4,000-toy binned Poisson Monte Carlo fits (`n_bins=48`) at $|\eta_e|<0.8$ confirm `acceptance_profile_and_Kpol` to `0.64%–1.52%` (`(0.70, 1.50)`: analytic `5.4323` vs MC `5.3975`, $\rho_{yl} = +0.4980$ vs $+0.4861$; `(0.85, 2.60)`: `4.8871` vs `4.8130`, $\rho_{yl} = +0.2895$ vs $+0.2805$).

### 3.2 Correlated Systematic Covariance Matrix $\Sigma_{\rm syst}$
Every published ALICE 3 LoI systematic source is included with its physical cross-bin and yield–polarization correlations:
1. **Tracking/matching/PID efficiency (LoI p. 102):** $\sigma_{\rm eff,corr} = 5\%$ on $S$ ($\to 5\%/f_{\rm exc}$ on $Y_{\rm exc}$) with Ornstein–Uhlenbeck (exponential / Matérn-1/2) + global correlation $C = 0.50\,\mathbf{1}\mathbf{1}^T + 0.50\,\exp(-|\Delta M|/0.35 - |\Delta p_T|/1.20)$, plus a `2.5%` local bin-to-bin unfolding/resolution residual (using an exponential rather than $C^\infty$ Gaussian kernel avoids unphysical super-exponential eigenvalue collapse on finite mass bins).
2. **Combinatorial $R$-factor bias (LoI p. 103):** $b = 2\times 10^{-4}$ giving $\delta Y_{\rm exc}/Y_{\rm exc} = b\,B/N_{\rm exc}$ and correlated polarization bias $\delta\lambda_{\rm exc} = b\,(B/N_{\rm exc})\,\Delta\lambda_{BS}$ ($\Delta\lambda_{BS}=0.30$), correlation $(f_{\rm glob}, f_{\rm exp}, f_{\rm loc})=(0.40, 0.45, 0.15)$, $(\ell_M,\ell_{p_T})=(0.35, 1.00)$ GeV.
3. **Light-flavor cocktail subtraction (LoI p. 103):** `10%` on three independent sources ($\eta/\eta'$ continuum, $\omega$ peak, $\phi$ peak) propagated to both yield and polarization dilution $\delta\lambda = 0.10\,(N_{\rm src}/N_{\rm exc})\,\lambda_0$, plus `0.05` LF polarization uncertainty.
4. **Residual heavy-flavor subtraction (LoI p. 103 & Fig. 60):** `15%` on $N_{\rm HF}$ propagated to yield and polarization dilution, plus `0.10` HF polarization uncertainty, correlation $(0.50, 0.40, 0.10)$, $(\ell_M,\ell_{p_T})=(0.50, 1.20)$ GeV.
5. **Polarization acceptance/unfolding systematic:** $\sigma_{\rm pol,acc} = 0.03$ (explicitly ablated over `0.015–0.050`), correlation $(0.25, 0.45, 0.30)$, $(\ell_M,\ell_{p_T})=(0.35, 1.00)$ GeV. Directly propagating four physical single-electron efficiency systematic modes (`2.5%` global norm, `2.0%/GeV` linear $p_{T,e}$ slope, `3.0%` low-$p_{T,e}$ drop at `0.2` GeV, `2.5%` $|\eta_e|$ slope, totaling `5.7–7.6%` pair efficiency error) through exact 2-body decay kinematics at $|\eta_e|<0.8$ (`single_e_efficiency_modes` in `error_model.py`) yields an induced $\sigma_{\rm pol,eff}$ across $M\ge 0.40$ GeV of **median `0.0275`, 90th percentile `0.0424`**, justifying `0.03` from first principles.

**Resulting per-bin & propagated 1D uncertainties (Fig. 5a–b):**
- **Propagated 1D $dN/dM$ total relative error** (`ALICE3_6yr`, $|\eta_e|<0.8$, $35\text{ nb}^{-1}$): `11.55%` ($M=0.30$), **`7.95, 6.77, 6.39, 6.00%`** ($0.40\text{--}0.70$), `17.38%` ($\omega$ bin $0.775$), **`6.83, 7.77%`** ($0.85, 0.95$), `11.11%` ($\phi$ bin $1.05$), **`7.78, 8.12, 8.71%`** ($1.20\text{--}1.50$) — **`6.00%–7.95%` across $0.4 \le M \le 1.3$ GeV outside $\omega/\phi$ (median `6.83%`, `6.93%` in `ALICE3_1yr`)**, reproducing ALICE 3 LoI p. 103–104 verbatim. (Under the uncut MC-scaled $|\eta_e|<1.75$ barrel extrapolation, combinatorial $R$-bias inflates `1D` errors at $M=0.95, 1.20, 1.50$ GeV to `10.53%, 12.07%, 15.29%`.)
- **2D per-bin yield error (min / median / max):** `ALICE3_1yr`: stat `0.82% / 2.13% / 11.12%`, total `6.82% / 10.37% / 19.8%`; `ALICE3_6yr` ($|\eta_e|<0.8$): stat `0.33% / 0.85% / 4.45%`, total `6.73% / 9.84% / 19.8%`.
- **2D per-bin polarization error (min / median / 90th percentile):** `ALICE3_1yr`: stat `0.051 / 0.101 / 0.188`, total `0.061 / 0.112 / 0.194` (statistics-limited); `ALICE3_6yr` ($|\eta_e|<0.8$): stat `0.020 / 0.040 / 0.075`, total `0.038 / 0.067 / 0.098` (near `0.04–0.07` in the $\rho$ shoulders, transitioning from statistics- to systematics-limited).

---

## 4. Consistent Observable Comparison, Correlation Sensitivity & Reconciliation

### 4.1 Unified Single-Covariance Comparison (ALICE 3 6-yr Midrapidity, 1-yr, and Author Barrel Extrapolation)
Every observable $\mathcal{O}(\mathbf{Y}, \boldsymbol{\lambda})$ is assigned its exact propagated covariance $C_{\mathcal{O}} = G_{\mathcal{O}}\,\Sigma_{\rm 2D}\,G_{\mathcal{O}}^T$ from the **same** $\Sigma_{\rm 2D}$ (using diagonal-equilibrated correlation Cholesky with condition number $\kappa(R) = 177.2$ for primary `ALICE3_6yr`). Nuisance vector: $\vec{\theta} = (T_{\rm sw}\in[150,175]\text{ MeV},\ \alpha_{\rm QGP},\ \alpha_{\rm had},\ \Delta\Gamma_{\rm had},\ \alpha_{\rm fo})$ with Gaussian priors $\vec{\sigma}_\theta = (0.0125\text{ GeV},\ 0.25,\ 0.20,\ 0.25,\ 0.35)$ on the tightened 7-point `Tsw_grid=[0.148,0.1525,0.157,0.160,0.1645,0.1695,0.176]`. Required precision is reported on **one common scale** for all observables: the uniform multiplier $\kappa_{\rm req}$ applied to $\Sigma_{\rm 2D} \to \kappa^2 \Sigma_{\rm 2D}$, together with the implied 1D total uncertainty at $M=0.70$ GeV, $\sigma_{\rm 1D,req} = \kappa_{\rm req}\cdot\sigma_{\rm 1D}(0.70\text{ GeV})$.

| Benchmark / Scenario / Observable (excess) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\sqrt{\Delta\chi^2_{\rm prof}}$ | $\eta_{\rm deg}$ | $\kappa_{\rm req}^{(3\sigma)}$ ($\sigma_{\rm 1D,req}^{(3\sigma)}$) | $\kappa_{\rm req}^{(5\sigma)}$ ($\sigma_{\rm 1D,req}^{(5\sigma)}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Primary `ALICE3_6yr` ($35\text{ nb}^{-1}, \lvert\eta_e\rvert<0.8$) — `isotropic_vec`:** | | | | | | | |
| `dNdM` (1D $p_T$-int.) | 15.22 | 5.41 | 5.21 | $2.28\sigma$ | 0.355 | 0.71 (4.27%) | 0.39 (2.32%) |
| `dNdM_pol1d` (1D yield + 1D $\lambda$) | 16.13 | 5.68 | 5.49 | $2.34\sigma$ | 0.352 | 0.74 (4.43%) | 0.40 (2.42%) |
| `Teff(M)` (exact full-cov delta-method) | 0.12 | 0.12 | 0.12 | $0.34\sigma$ | 0.970 | 0.09 (0.52%) | 0.05 (0.30%) |
| `slope_M` (rank-$n_M-1$ full-cov) | 18.38 | 6.94 | 6.45 | $2.54\sigma$ | 0.377 | 0.85 (5.08%) | 0.46 (2.79%) |
| `ln_d2N_dMdpT` | 18.81 | 7.69 | 7.27 | $2.70\sigma$ | 0.409 | 0.90 (5.42%) | 0.49 (2.95%) |
| `d2N_dMdpT` (2D yield) | 18.57 | 7.29 | 7.02 | $2.65\sigma$ | 0.392 | 0.87 (5.22%) | 0.47 (2.82%) |
| `lambda_HX(M, pT)` (2D pol only) | 3.39 | 1.30 | 1.29 | $1.14\sigma$ | 0.384 | 0.23 (1.38%) | 0.13 (0.76%) |
| **`combined_yield_pol` (2D yield + pol)** | **22.66** | **8.89** | **8.66** | **$2.94\sigma$** | **0.392** | **0.99 (5.95%)** | **0.55 (3.29%)** |
| *Exact LoI Table 2 $33.6\text{ nb}^{-1}$ (`combined`, iso.)* | *22.60* | *8.87* | *8.64* | *$2.94\sigma$* | *0.392* | *0.99 (5.94%)* | *0.55 (3.28%)* |
| `pwave_pipi`: `lambda_HX` / **`combined`** | 7.61 / 27.33 | 3.66 / **11.10** | 3.62 / **10.95** | $1.90\sigma$ / **$3.31\sigma$** | 0.481 / 0.406 | 0.52 / **1.14 (6.82%)** | 0.26 / 0.62 (3.74%) |
| `inmed_split_L`: `lambda_HX` / **`combined`** | 12.78 / 33.16 | 7.04 / **14.51** | 6.96 / **14.46** | $2.64\sigma$ / **$3.80\sigma$** | 0.551 / 0.438 | 0.84 / **1.34 (8.02%)** | 0.40 / 0.73 (4.38%) |
| **Published `ALICE3_1yr` ($5.6\text{ nb}^{-1}, \lvert\eta_e\rvert<0.8$) — `isotropic_vec`:** | | | | | | | |
| `dNdM` / `dNdM_pol1d` | 14.06 / 14.47 | 4.95 / 5.05 | 4.76 / 4.87 | $2.18\sigma$ / $2.21\sigma$ | 0.352 / 0.349 | 0.67 (4.02%) / 0.68 | 0.36 / 0.37 |
| `d2N_dMdpT` / `lambda_HX` | 17.38 / 1.68 | 6.83 / 0.80 | 6.57 / 0.80 | $2.56\sigma$ / $0.90\sigma$ | 0.393 / 0.478 | 0.83 (5.03%) / 0.13 | 0.45 / 0.07 |
| **`combined_yield_pol` (`isotropic_vec`)** | **19.39** | **7.67** | **7.44** | **$2.73\sigma$** | **0.396** | **0.90 (5.45%)** | **0.49 (2.98%)** |
| `pwave_pipi` / `inmed_split_L` (**`combined`**) | 21.65 / 24.28 | 8.74 / 10.22 | **8.55 / 10.08** | $2.92\sigma$ / **$3.17\sigma$** | 0.404 / 0.421 | 0.98 (5.92%) / 1.08 (6.53%) | 0.54 / 0.59 |
| **Author barrel extrapolations ($35\text{ nb}^{-1}, \lvert\eta_e\rvert<1.75$, 0–10%) — `isotropic_vec`:** | | | | | | | |
| Constant-$S/B$ (optimistic): `dNdM` / `y2d` / `comb` | 15.48 / 18.64 / 23.76 | 5.51 / 7.31 / 9.30 | 5.32 / 7.04 / **9.07** | $2.31$ / $2.65$ / **$3.01\sigma$** | 0.356 / 0.392 / 0.392 | 0.72 / 0.87 / 1.02 (6.12%) | 0.39 / 0.47 / 0.57 |
| Matched $\lvert\Delta\eta_{ee}\rvert<1.6$ (MC $S/B$): `dNdM` / `y2d` / `comb` | 13.51 / 17.30 / 22.45 | 4.96 / 6.93 / 8.91 | 4.78 / 6.67 / **8.69** | $2.19$ / $2.58$ / **$2.95\sigma$** | 0.367 / 0.401 / 0.397 | 0.67 / 0.84 / 0.99 (6.16%) | 0.36 / 0.46 / 0.55 |
| Uncut MC-scaled $S/B$: `dNdM` / `y2d` / `comb` | 9.79 / 14.70 / 20.02 | 3.83 / 6.06 / 8.11 | 3.68 / 5.82 / **7.90** | $1.92$ / $2.41$ / **$2.81\sigma$** | 0.392 / 0.412 / 0.405 | 0.55 / 0.77 / 0.94 (6.04%) | 0.30 / 0.42 / 0.51 |

*Strict Data Processing Inequality verified:* For all six central benchmarks and all three polarization modes, $\Delta\chi^2_{\rm Fisher}(\text{dNdM}) \le \Delta\chi^2_{\rm Fisher}(\text{d2N\_dMdpT}) \le \Delta\chi^2_{\rm Fisher}(\text{combined})$, $\Delta\chi^2_{\rm Fisher}(\text{slope\_M}) \le \Delta\chi^2_{\rm Fisher}(\ln d^2N/dMdp_T)$, and $\Delta\chi^2_{\rm Fisher}(T_{\rm eff}) \le \Delta\chi^2_{\rm Fisher}(\text{d2N\_dMdpT})$ hold strictly.

### 4.2 Systematic-Correlation Sensitivity, Barrel Extrapolation & Reconciliation with Uncorrelated 8%/0.05 Benchmarks
Because the exact bin-to-bin systematic correlation structure of ALICE 3 will only be fixed by full detector simulations, we map out the full range across correlation kernels, polarization systematics, background bias, luminosity, and our own $|\eta_e|<1.75$ full-barrel extrapolations (Fig. 5c), and explicitly reconcile the revised model with the earlier diagonal 8%/0.05 benchmark:

| Error Model / Correlation Regime (`isotropic_vec`) | 1D $\sigma(0.70)$ | `dNdM` ($\Delta\chi^2_{\rm prof}$) | `y2d` | `lam` | `comb` ($\Delta\chi^2_{\rm prof}$) | $\sqrt{\Delta\chi^2_{\rm prof}}$ | `comb / dNdM` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Primary `A3_6yr` ($\lvert\eta_e\rvert<0.8$, $35\text{ nb}^{-1}$, exp OU, $\sigma_{\rm pol,acc}=0.03$)** | **6.00%** | **5.21** | **7.02** | **1.29** | **8.66** | **$2.94\sigma$** | **1.66x** |
| `A3_6yr` Table 2 exact $33.6\text{ nb}^{-1}$ ($\lvert\eta_e\rvert<0.8$) | 6.00% | 5.21 | 7.01 | 1.28 | 8.64 | $2.94\sigma$ | 1.66x |
| `A3_6yr` conservative corr (shorter $\ell$, higher loc.) | 5.22% | 4.36 | 6.11 | 1.31 | 7.70 | $2.77\sigma$ | 1.77x |
| `A3_6yr` long-range corr ($2\times$ longer $\ell$) | 6.31% | 7.83 | 10.85 | 1.47 | 13.10 | $3.62\sigma$ | 1.67x |
| `A3_6yr` block-$M$, 85%-corr $p_T$ (indep. $M$ bins) | 6.15% | 2.43 | 4.27 | 1.42 | 7.92 | $2.81\sigma$ | 3.26x |
| `A3_6yr` uncorrelated systematics (diag.) | 3.69% | 4.68 | 7.67 | 1.74 | 11.10 | $3.33\sigma$ | 2.37x |
| `A3_6yr` nominal + $\sigma_{\rm pol,acc}=0.015$ / `0.050` | 6.00% | 5.21 | 7.02 | 1.55 / 0.98 | 9.22 / 8.13 | $3.04\sigma$ / $2.85\sigma$ | 1.77x / 1.56x |
| `A3_6yr` nominal + $b_{\rm bkg}=5\times 10^{-4}$ ($2.5\times$ worse) | 8.36% | 2.74 | 5.27 | 1.27 | 7.01 | $2.65\sigma$ | 2.56x |
| `A3_6yr` nominal + $\sigma_{\rm eff,loc}=4\%$ | 6.27% | 4.54 | 6.12 | 1.29 | 7.57 | $2.75\sigma$ | 1.67x |
| `A3_6yr` nominal + `syst_scale = 0.70` (30% better syst.) | 4.20% | 8.74 | 12.17 | 1.61 | 15.01 | $3.87\sigma$ | 1.72x |
| `A3_6yr` nominal + $L_{\rm int} = 100\text{ nb}^{-1}$ ($3\times$ stats) | 5.99% | 5.28 | 7.09 | 1.53 | 9.13 | $3.02\sigma$ | 1.73x |
| *Author extrap.* $\lvert\eta_e\rvert<1.75$, $35\text{ nb}^{-1}$ (constant LoI $S/B$, opt.) | 5.99% | 5.32 | 7.04 | 1.51 | 9.07 | $3.01\sigma$ | 1.70x |
| *Author extrap.* $\lvert\eta_e\rvert<1.75$, $\lvert\Delta\eta_{ee}\rvert<1.6$ (matched gap, MC $S/B$) | 6.20% | 4.78 | 6.67 | 1.49 | 8.69 | $2.95\sigma$ | 1.82x |
| *Author extrap.* $\lvert\eta_e\rvert<1.75$, $35\text{ nb}^{-1}$ (MC-scaled uncut $S/B$) | 6.44% | 3.68 | 5.82 | 1.41 | 7.90 | $2.81\sigma$ | 2.15x |
| *LoI Sec. 3.3.3.2* semi-central 30–50% ($\lvert\eta_e\rvert<1.75$, $35\text{ nb}^{-1}$, scaled LF/HF/$S/B$) | 5.89% | 3.31 | 3.92 | 0.65 | 4.57 | $2.14\sigma$ | 1.38x |
| **`A3_1yr` nominal** / conservative / block-$M$ / uncorr. | 6.03% | 4.76 / 4.10 / 2.38 / 4.38 | 6.57 / 5.83 / 4.11 / 7.25 | 0.80 / 0.86 / 0.97 / 1.09 | **7.44** / 6.71 / 5.93 / 8.80 | $2.73\sigma$ (nom.) | 1.56x–2.49x |
| *Diagnostic: diag. 8%/0.05 per 2D bin (consistent 1D prop.)* | *3.7–4.8%* | *5.90* | *11.13* | *2.10* | *14.98* | *$3.87\sigma$* | *2.54x* |
| *Diagnostic: 1D-8% $p_T$-shared const-rel + 0.05 pol* | *8.00%* | *2.36* | *3.91* | *2.10* | *7.12* | *$2.67\sigma$* | *3.01x* |
| *Diagnostic: 1D-8% $p_T$-shared Poisson + 0.05 pol* | *8.00%* | *2.36* | *2.45* | *2.10* | *4.65* | *$2.16\sigma$* | *1.97x* |
| *Diagnostic: 1D-8% $p_T$-shared const-rel + 1-yr real pol* | *8.00%* | *2.36* | *3.91* | *1.09* | *5.04* | *$2.24\sigma$* | *2.13x* |

**Key takeaway:** Once 1D and 2D observables are evaluated under one consistent covariance model, the apparent $6.3\times$ gap (`14.98 vs 2.36`) shrinks to **$1.6\times\text{--}1.8\times$** under nominal/conservative exponential correlations (`5.21 -> 8.66` in 6-yr $|\eta_e|<0.8$, `4.76 -> 7.44` in 1-yr) — and up to `2.4x–3.3x` when yield systematics are largely correlated across $p_T$ within each mass bin (`2.43 -> 7.92`) or for non-isotropic $\rho/\omega$ polarization (`5.21 -> 10.95 / 14.46`). Crucially, for conservative isotropic $\rho/\omega$, **$3\sigma$ is not robustly reached**: primary 6-year midrapidity $|\eta_e|<0.8$ sits below $3\sigma$ at `8.66` ($2.94\sigma$; `8.64` at Table 2's $33.6\text{ nb}^{-1}$), the published LoI Sec. 3.3.3.2 semi-central 30–50% configuration ($|\eta_e|<1.75$, $35\text{ nb}^{-1}$) reaches only `4.57` ($2.14\sigma$) owing to lower $T_0=375$ MeV, smaller QGP fraction (`0.43`), and larger cocktail-to-thermal ratios, conservative correlation/background/polarization-systematic variations fall to `7.01–8.13` ($2.65\text{--}2.85\sigma$), and our own $|\eta_e|<1.75$ central full-barrel extrapolation gives `7.90` ($2.81\sigma$) uncut, `8.69` ($2.95\sigma$) with a matched pair rapidity-gap cut $|\Delta\eta_{ee}|<1.6$, and only a marginal `9.07` ($3.01\sigma$) if $S/B$ stays optimistically constant. Additional parametric stability checks on primary `A3_6yr` ($|\eta_e|<0.8$) confirm robustness: varying $T_{\rm comb} \in [0.16, 0.25]$ GeV shifts combined $\Delta\chi^2_{\rm prof}$ only over `[8.94, 8.22]` ($2.99\text{--}2.87\sigma$), varying $\Delta\lambda_{BS} \in [0, 0.6]$ shifts it over `[8.58, 8.84]`, and dropping the low-acceptance $(M=0.30, p_T=0.30)$ polarization bin changes combined $\Delta\chi^2_{\rm prof}$ by `-0.0011`.

### 4.3 First-Principles Validation: Kinematic Combinatorial Pairing, Physical Factor Model, Rebinning Ladder, ITS3 Roadmap & Paired Toy MC (Fig. 6)

To ensure our findings do not depend on parametric correlation kernels, fine 72-bin granularity, or the Asimov approximation, we perform ten independent end-to-end checks in `error_model.py`, `run_analysis.py`, and `verify_checks.py` on our primary `ALICE3_6yr` ($|\eta_e|<0.8$, $35\text{ nb}^{-1}$) benchmark:

1. **Direct 2-body MC combinatorial pairing (`simulate_mc_combinatorial_bkg`, $3\times 10^6$ pairs):** Sampling uncorrelated $e^+e^-$ from a realistic Hagedorn single-electron $p_T$ spectrum ($p_{T,e}>0.2$ GeV, $|\eta_e|<0.8$) and boosting into the exact HX frame gives true angular profiles $b_{\rm MC}(\cos\theta^*;M,p_T)$ and exact WLS combinatorial polarization sensitivity $|\partial\lambda/\partial(b B/S)|$ (median `1.46`). Substituting both $K_{\rm pol}^{\rm MC}$ and `1.46` into primary `A3_6yr` ($|\eta_e|<0.8$) shifts `lambda_HX` slightly (`1.29 -> 1.19`) and lifts `combined` to `9.32` ($3.05\sigma$, via joint $Y$–$\lambda$ cancellation of the shared background mode). Repeating the same 3M-pair MC at $|\eta_e|<1.75$ quantifies the uncut wide-$\eta$ combinatorial $S/B$ degradation (`0.728x` at $0.70$, `0.630x` at $0.85$, `0.450x` at $1.20$, `0.338x` at $1.50$ GeV) used in our barrel extrapolation above.
2. **Zero-kernel Physical Factor covariance model (`build_physical_factor_covariance`, Fig. 6a):** Constructing $\Sigma_{\rm syst}$ at $|\eta_e|<0.8$ strictly from rank-1 physical experimental nuisance outer products (the 4 single-electron efficiency modes above, 3 MC-derived combinatorial $R$-bias shape modes, LF $\eta/\omega/\phi$ norm+slope modes, residual HF norm+slope modes) plus a local uncorrelated unfolding floor (`2.5%` yield, `0.02` polarization) reproduces `7.36%` 1D $dN/dM$ uncertainty at $M=0.70$ GeV, yet yields **`dNdM = 14.03`** ($3.75\sigma$), **`d2N/dMdpT = 20.64`** ($4.54\sigma$), and **`combined = 23.11`** ($4.81\sigma$; `comb/dNdM = 1.65x`). Because smooth low-rank detector modes cannot mimic a localized $\Gamma=0.35$ GeV mass dipole, this confirms that our nominal Ornstein–Uhlenbeck exponential model (`8.66`, $2.94\sigma$, `1.66x`) is **genuinely conservative** against bin-to-bin shape drifts, while preserving the exact same `~1.65x` 2D-over-1D ratio.
3. **LHC Experimental Roadmap — including ALICE Run 4 ITS3 (`build_its3_covariance`, Fig. 6a):** Modeling Run 4 ITS3 ($L_{\rm int}=10\text{ nb}^{-1}$, $|\eta_e|<0.8$, 30% prompt DCA efficiency $\epsilon_{\rm pair}=0.22$, and ITS3 residual charm from LoI Sec. 3.3.3.3 Fig. 60 right & Fig. 40: `1D` error `10.5%` at $0.70$ GeV climbing to `24.4%` at $1.20$ GeV, median $\sigma_\lambda=0.194$) gives `dNdM = 1.66`, `d2N/dMdpT = 2.26`, `lambda_HX = 0.45`, and **`combined = 2.68` ($1.64\sigma$)** — demonstrating explicitly why ALICE 3's $5\times$ better pointing resolution, lower inner-layer material budget, and higher integrated luminosity are needed beyond Run 2 (`y2d = 1.22`, `dNdM = 0.88`) and Run 4 ITS3 (`2.68`) even within the same $|\eta_e|<0.8$ midrapidity window.
4. **Consistent $p_T$-rebinning ladder (`evaluate_rebinning_ladder`, Fig. 6b):** Coarse-graining the same 144×144 primary `ALICE3_6yr` ($|\eta_e|<0.8$) covariance matrix monotonically in $p_T$ strictly obeys DPI and shows that ultra-fine 72-bin granularity is unnecessary — **3 coarse $p_T$ bins (`12x3 = 36` bins) already capture 91% of the 72-bin sensitivity** (and **2 $p_T$ bins capture 80%**):

| Binning Scheme (from one $\Sigma_{\rm 2D}$, $\lvert\eta_e\rvert<0.8$) | Bins | Median $\sigma_Y/Y$ | Median $\sigma_\lambda$ | Yield $\Delta\chi^2_{\rm prof}$ (OU) | Comb. $\Delta\chi^2_{\rm prof}$ (OU) | Comb. $\Delta\chi^2_{\rm prof}$ (Factor) |
|---|---:|---:|---:|---:|---:|---:|
| `12x1` (1D $p_T$-integrated) | 12 | 7.9% | 0.044 | 5.21 | 5.49 | 15.09 |
| `12x2` ($p_T < 1.25,\ \ge 1.25$ GeV) | 24 | 8.4% | 0.050 | 6.04 | 6.92 (80%) | 18.56 (80%) |
| `12x3` ($0.15\text{--}0.8\text{--}1.75\text{--}3.0$ GeV) | 36 | 8.6% | 0.055 | 6.60 | 7.85 (91%) | 20.95 (91%) |
| `12x6` (full grid) | 72 | 9.8% | 0.067 | 7.02 | 8.66 (100%) | 23.11 (100%) |

5. **Paired correlated pseudo-experiment (toy MC) validation (`run_paired_toy_mc_validation`, $N_{\rm toy}=400$, Fig. 6c):** Drawing 400 identical correlated 144-D noise vectors from $\mathcal{N}(0, \Sigma_{\rm 2D})$ (primary `ALICE3_6yr` $|\eta_e|<0.8$ OU nominal) under $H_0$ and $H_1^*$ and computing the exact nonlinear Cowan–Cranmer–Gross–Vitells profile-likelihood statistic $q_0 = \min_{\vec{\theta}}\chi^2(A=0,\vec{\theta}) - \min_{A\ge 0,\vec{\theta}}\chi^2(A,\vec{\theta})$ validates both Wilks calibration and the practical significance of the `1.66x` $\Delta\chi^2$ gain:

| Observable (`ALICE3_6yr` $\lvert\eta_e\rvert<0.8$ OU, 400 paired toys) | $H_0$ $q_{95}$ (Wilks `2.71`) | $H_1^*$ median $q_0$ $[16\%, 84\%]$ | $H_1^*$ median $Z$ $[16\%, 84\%]$ | Power $P(Z\ge 2\sigma)$ | Power $P(Z\ge 3\sigma)$ |
|---|---:|---:|---:|---:|---:|
| `dNdM` (1D) | 1.60 | `5.28` `[2.06, 9.67]` | `2.30σ` `[1.44, 3.11]` | 64.2% | **19.2%** |
| `d2N_dMdpT` (2D yield) | 2.40 | `6.89` `[3.22, 12.64]` | `2.63σ` `[1.79, 3.55]` | 77.0% | **37.0%** |
| `combined_yield_pol` (2D yield+pol) | 2.47 | `8.71` `[4.06, 15.49]` | `2.95σ` `[2.01, 3.94]` | 85.2% | **46.5%** |

   Empirical medians (`5.28`, `6.89`, `8.71`) match the Asimov values (`5.21`, `7.02`, `8.66`) to ~1%, $H_0$ $q_{95}=2.47$ is conservative relative to Wilks' half-$\chi^2_1$ (`2.71`), and $P(Z\ge 3\sigma) = \mathbf{46.5\%}$ confirms directly that $3\sigma$ is not robustly reached for isotropic $\rho/\omega$ (though 2D combined still more than doubles $3\sigma$ detection probability over 1D `dN/dM`'s `19.2%` and wins on **`84.5%`** of identical paired pseudo-experiments, `78.5%` for 2D yield alone).

6. **Direct 576-bin 3D $(M, p_T, |\cos\theta^*|)$ raw-count sufficiency test & exact nuisance-by-nuisance decomposition (`verify_checks.py`):** Evaluating the full 3D angular-binned count + correlated-systematics Fisher likelihood ($12\times 6\times 8 = 576$ bins, 508 active angular bins at $|\eta_e|<0.8$) directly without intermediate `(Y, lambda)` compression reproduces the 144-bin `(Y, lambda)` summary to **`0.41%`** in pure-stat Cramér–Rao raw $\Delta\chi^2$ (`3787.89` vs `3772.52`) and **`1.02%`** in full-covariance marginalized Fisher $\Delta\chi^2$ (`8.953` vs `8.862`), confirming statistical sufficiency. Decomposing the 5-nuisance posterior correlation matrix $\rho(A_\rho, \theta_k)$ and leave-one-nuisance-fixed gains (`ALICE3_6yr`, $|\eta_e|<0.8$) pinpoints the actual limiting theoretical nuisances:

| Observable (`ALICE3_6yr`, $\lvert\eta_e\rvert<0.8$) | $\rho(A_\rho, T_{\rm sw})$ / gain if fixed | $\rho(A_\rho, \alpha_{\rm QGP})$ / gain | $\rho(A_\rho, \alpha_{\rm had})$ / gain | $\rho(A_\rho, \Delta\Gamma_{\rm had})$ / gain | $\rho(A_\rho, \alpha_{\rm fo})$ / gain |
|---|---:|---:|---:|---:|---:|
| `dNdM` (`5.39`) | `+0.143` / `+0.11` | `+0.498` / `+1.78` | `-0.534` / `+2.16` | `+0.493` / `+1.73` | `-0.078` / `+0.03` |
| `d2N_dMdpT` (`7.26`) | `+0.245` / `+0.46` | `+0.415` / `+1.51` | `-0.475` / `+2.11` | `+0.559` / `+3.30` | `-0.053` / `+0.02` |
| `combined` (`8.86`) | `+0.239` / `+0.54` | `+0.437` / `+2.09` | **`-0.538` / `+3.61`** | **`+0.513` / `+3.16`** | `-0.033` / `+0.01` |

   Freeze-out vacuum $\rho$ ($\alpha_{\rm fo}$, gain `+0.01`) and even $T_{\rm sw}$ (`+0.54`) are **not** the primary bottlenecks; constraining in-medium hadronic normalization ($\alpha_{\rm had}$, `+3.61`) and broadening ($\Delta\Gamma_{\rm had}$, `+3.16`, whose correlation drops from `0.559 -> 0.513` when polarization is added!) is $6\text{--}7\times$ more impactful than narrowing $T_{\rm sw}$ alone.

7. **Nuisance prior-width sweep (down to flat/uninformative priors) & exact Bayesian model evidence (`verify_checks.py`):** Scaling all five Gaussian theoretical nuisance priors by $\kappa_{\rm prior}\in\{0.5, 1.0, 2.0, 5.0, \infty\}$ under the exact same primary `ALICE3_6yr` ($|\eta_e|<0.8$) covariance proves that the 2D gain is genuinely data-driven rather than prior-induced:

| Theoretical prior width $\kappa_{\rm prior}$ | 1D `dNdM` | 2D `d2N_dMdpT` | 2D `combined` | Ratio `comb / dNdM` |
|---|---:|---:|---:|---:|
| `0.5x` (tight theory priors) | 8.24 | 10.53 | 12.21 | `1.48x` |
| **`1.0x` (nominal)** | **5.39** | **7.26** | **8.86** | **`1.64x`** |
| `2.0x` | 3.98 | 5.60 | 7.38 | `1.85x` |
| `5.0x` | 3.39 | 4.86 | 6.70 | `1.98x` |
| **`flat` ($\infty$, zero theory priors!)** | **2.88** | **4.36** | **6.24** | **`2.17x`** |

   When all theoretical priors are removed completely, 1D `dN/dM` loses `47%` of its sensitivity (`5.39 -> 2.88`), whereas 2D combined retains `70%` (`6.24`), boosting the differential + polarization advantage from `1.64x` to **`2.17x`**. Evaluating the exact composite Bayesian evidence $\ln B_{10}$ for $H_1: A_\rho \sim \mathrm{Uniform}[0, 1.0]$ vs $H_0: A_\rho = 0$ (including the exact Occam penalty for the free spectral-strength parameter $A_\rho$, cross-checked with 10,000 correlated toys): 1D `dN/dM` stays at moderate evidence ($\ln B_{10}=2.06$, $B_{10}=7.8$, Occam `-0.64`, $P(\ln B_{10}>3)=32.7\%$), 2D yield reaches $\ln B_{10}=2.86$ ($B_{10}=17.4$, `47.6%`), and 2D combined reaches $\ln B_{10}=3.56$ ($B_{10}=35.3$, Occam `-0.87`, posterior `97.2%` for equal prior odds, $P(\ln B_{10}>3)=58.7\%$ at `0.1%` $H_0$ false-positive rate; P-wave reaches $\ln B_{10}=4.55$, $B_{10}=95.1$, `99.0%`).

8. **Mass-window & $\omega/\phi$ peak-masking ablation (`verify_checks.py`):** Extracting exact sub-blocks of the same primary `ALICE3_6yr` ($|\eta_e|<0.8$) $\Sigma_{\rm 2D}$ confirms robustness against masking out the narrow vector-meson peaks (ALICE 3 LoI p. 104) and isolates the sum-rule compensation dip:
   - Masking $\omega$ (`0.775`) and $\phi$ (`1.05` GeV) completely (10 clean bins): `dNdM = 4.93`, `y2d = 6.66`, `comb = 7.87` (`89%` of full `8.86`, `1.60x`, $\ln B_{10}=3.12$).
   - Restricting to `M <= 1.20 GeV` (`arXiv:2512.10597` Sec. 6 window, 10 bins): `dNdM = 5.16`, `y2d = 7.08`, `comb = 8.52` (`96%` of full `8.86`, `1.65x`).
   - Restricting to `M <= 1.05 GeV` (dropping the `M = 1.20 GeV` sum-rule compensation dip): `dNdM = 3.34`, `y2d = 4.25`, `comb = 5.97` (`1.79x`) — proving that the **`M = 1.20 GeV` sum-rule compensation dip alone supplies `+2.55` units of $\Delta\chi^2$ (`29%` of the total information)**, whereas `1.35–1.50 GeV` adds only `+0.34`.
   - Hardest clean LMR window (`0.40 <= M <= 1.20 GeV`, no $\omega/\phi$, 7 bins): `dNdM = 4.35`, `y2d = 6.26`, `comb = 7.16` (`1.64x`).

9. **Helicity (`HX`) vs Collins–Soper (`CS`) frame polarization (`verify_checks.py`):** Computing exact covariant `CS`-frame single-electron acceptance and Cramér–Rao $K_{\rm pol}^{\rm CS}$ at $|\eta_e|<0.8$ (verified against `HX` to $<10^{-6}$ at $p_T\to 0$) shows a sharp experimental trade-off: although `CS` has cleaner geometric acceptance leverage (median $K_{\rm pol}^{\rm CS}=3.71$ vs `4.77` in `HX`, median $\sigma_\lambda^{\rm CS}=0.068$ vs `0.067`), transverse radial flow aligns with the `HX` axis rather than the longitudinal `CS` bisector at midrapidity, so **`HX` yields $3.6\text{--}4.2\times$ larger polarization gain above 2D yield (`7.26`) than `CS`** across all three modes: `isotropic_vec` (`+1.60` -> `8.86` in `HX` vs `+0.44` -> `7.70` in `CS`), `pwave_pipi` (`+3.81` -> `11.06` vs `+0.93` -> `8.19`), and `inmed_split_L` (`+7.21` -> `14.47` vs `+1.72` -> `8.98`). ALICE 3 should therefore measure $\lambda_\theta(M, p_T)$ in the **`HX` frame**.

10. **Fireball-dynamics sensitivity & unmodeled-confounder false-positive audit (`verify_checks.py --dynamics`):** Varying radial acceleration $a_\perp \in \{0.065, 0.088, 0.115\}\ c^2/\text{fm}$, initial thermalization time $\tau_0 \in \{0.25, 0.40, 0.65\}\text{ fm}/c$ ($T_0=418\text{--}569$ MeV), and switching to a sharp `step` chiral-spin envelope keeps 6-year $|\eta_e|<0.8$ `isotropic_vec` combined reach stable across `7.57–10.38` (`1.43x–1.85x` over 1D `dN/dM`): weak/strong flow gives `8.69 / 10.38` (`1.68x / 1.85x`), early/late $\tau_0$ gives `8.29 / 7.57`, and `step` envelope gives `10.20` (confirming our smooth `tanh` envelope is conservative). Conversely, injecting pure-$H_0$ unmodeled confounders into the $H_1^*$ estimator shows that none can fake a $3\sigma$ signal on 2D combined (all $|Z_{\rm FP}| \le 0.71\sigma$): QGP $\mathcal{O}(g)$ `wexp` vs `full` leaks $+1.12\sigma$ (`a_bias = +0.48`) into 1D `dN/dM` but is reduced to $+0.71\sigma$ (`+0.24`) on 2D combined while triggering a large global goodness-of-fit residual ($\chi^2_{\rm resid}=17.59$); shifting $c_L\in\{0.5, 2.0\}$, $a_\perp\pm 15\%$, or $\tau_0+25\%$ produces $|Z_{\rm FP}| = 0.25\text{--}0.57\sigma$ with the mismatch isolated in $\chi^2_{\rm resid}$ (`2.48–5.11`).

### 4.4 Cocktail Subtraction Impact (Inclusive vs Prompt Excess)
Without DCA heavy-flavor rejection and light-flavor cocktail subtraction (using ALICE Run 2 Table 1 minus Table 2 cocktail, grid mean $f_{\rm exc}=0.333$, nuisance $\sigma_{\rm cock}=12\%$, unpolarized cocktail dilution in $\lambda_\theta^{\rm HX}$, under consistent primary `ALICE3_6yr` $|\eta_e|<0.8$ stat/eff/bkg/pol covariance):

| Inclusive Observable (`ALICE3_6yr` $\lvert\eta_e\rvert<0.8$, unsubtracted, $f_{\rm exc}=0.333$) | $\Delta\chi^2_{\rm raw}$ | $\Delta\chi^2_{\rm Fisher}$ | $\Delta\chi^2_{\rm prof}$ | $\kappa_{\rm req}^{(3\sigma)}$ ($\sigma_{\rm 1D,req}^{(3\sigma)}$) |
|---|---:|---:|---:|---:|
| `isotropic_vec`: `dNdM` | 2.42 | 1.36 | 1.33 | 0.30 (1.50%) |
| `isotropic_vec`: `d2N_dMdpT` / `slope_M` (`ln_y` = 3.21) | 5.60 / 5.51 | 3.24 / 3.26 | 3.19 / 3.19 | 0.55 (2.71%) |
| `isotropic_vec`: `lambda_HX` (diluted) | 1.55 | 1.08 | 1.08 | 0.16 (0.77%) |
| `isotropic_vec`: `combined_yield_pol` (diluted) | 7.15 | 4.19 | 4.13 | 0.64 (3.17%) |
| `pwave_pipi` / `inmed_split_L`: `combined_yield_pol` (diluted) | 8.87 / 10.85 | 5.47 / 7.03 | 5.41 / 6.99 | 0.75 (3.70%) / 0.87 (4.28%) |

DCA heavy-flavor rejection and light-flavor cocktail subtraction therefore remain indispensable.

---

## 5. Optimal $(M, p_T)$ Window, Parameter Reach, and Physics Ablations

### 5.1 Full-Covariance Leave-One-Bin-Out Optimal Kinematic Window (Fig. 4a)
Under the full-covariance primary `ALICE3_6yr` ($|\eta_e|<0.8$, $35\text{ nb}^{-1}$) model ($I_{\rm eff} = 8.89$):
- Full grid (`0.3–1.5` GeV, all $p_T$): `raw=22.66, fisher=8.89, prof=8.66, eta_deg=0.392`
- `peak+comp` (`0.60–1.50` GeV, $p_T\ge 1.0$ GeV): `raw=16.46, fisher=6.46, prof=6.29, eta_deg=0.393` (captures 73% of full information!)
- `LMR_peak` (`0.60–1.05` GeV, $p_T\ge 1.0$ GeV): `raw=11.23, fisher=4.37, prof=4.19, eta_deg=0.389`
- `low_pT` (`0.30–1.50` GeV, $p_T<1.0$ GeV): `raw=11.15, fisher=4.33, prof=4.19, eta_deg=0.389`
- **Top 8 individual bins by full-covariance leave-one-bin-out $\Delta I_{\rm eff}$ (`isotropic_vec`, $|\eta_e|<0.8$):**
  1. $(M=0.850,\ p_T=0.30)$: $\Delta I_{\rm eff}=0.323$ ($\Delta Y/Y=+8.14\%$, $\sigma_Y=9.1\%$)
  2. $(M=0.850,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.247$ ($\Delta Y/Y=+4.64\%$, $\sigma_Y=10.9\%$, $\Delta\lambda=-0.056$, $\sigma_\lambda=0.072$)
  3. $(M=0.850,\ p_T=0.60)$: $\Delta I_{\rm eff}=0.164$ ($\Delta Y/Y=+7.28\%$, $\sigma_Y=8.3\%$)
  4. $(M=0.700,\ p_T=2.60)$: $\Delta I_{\rm eff}=0.160$ ($\Delta Y/Y=+6.15\%$, $\sigma_Y=11.2\%$, $\Delta\lambda=-0.061$, $\sigma_\lambda=0.069$)
  5. $(M=1.200,\ p_T=1.50)$: $\Delta I_{\rm eff}=0.149$ ($\Delta Y/Y=-11.44\%$, $\sigma_Y=8.5\%$ — **sum-rule compensation dip!**)
  6. $(M=0.850,\ p_T=2.00)$: $\Delta I_{\rm eff}=0.130$ ($\Delta Y/Y=+4.75\%$, $\sigma_Y=8.2\%$, $\Delta\lambda=-0.044$, $\sigma_\lambda=0.059$)
  7. $(M=1.200,\ p_T=1.00)$: $\Delta I_{\rm eff}=0.123$ ($\Delta Y/Y=-11.44\%$, $\sigma_Y=8.6\%$)
  8. $(M=0.850,\ p_T=1.00)$: $\Delta I_{\rm eff}=0.105$ ($\Delta Y/Y=+6.15\%$, $\sigma_Y=7.4\%$)

Because the $\omega$ cocktail peak inflates yield errors at $M=0.775$ GeV (`16–20%`) and low-$M$ LF/acceptance errors penalize $M=0.30$ GeV, the optimal contrast pairs the **clean upper/lower $\rho$ shoulders ($M=0.70, 0.85$ GeV, across both low-$p_T$ yield and high-$p_T$ polarization)** directly against the **sum-rule-mandated IMR compensation dip ($M=1.20$ GeV)**!

### 5.2 Scan Over $(\Gamma_\rho, A_\rho)$ and Cross-Energy Comparison (Fig. 4b)

| $\Gamma_\rho$ [GeV] | $A_\rho/\rho_{H_0}$ | $\max\lvert\Delta G/G\rvert_{\rm Ding}$ (270 MeV) | `6-yr dNdM` | `6-yr y2d` | `6-yr comb` | `1-yr comb` | `Run2-like y2d` | $\sigma_{\rm 1D,req}^{(3\sigma)}$ (comb) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0001 / 0.0002 / 0.0004 / 0.0006 / 0.0010 | 0.47 / 1.88 / 5.23 / 13.39 / 30.12 | 0.58 / 2.33 / 6.46 / 16.55 / 37.23 | 0.64 / 2.57 / 7.12 / 18.20 / 40.98 | 0.58 / 2.30 / 6.38 / 16.32 / 36.70 | 0.11 / 0.42 / 1.18 / 3.02 / 6.80 | 1.27% / 2.72% / 5.11% / 9.88% / 17.13% |
| 0.35 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0006 / 0.0010 / 0.0014 | 0.49 / 1.95 / 5.41 / 13.84 / 31.14 | 0.66 / 2.62 / 7.29 / 18.65 / 41.97 | 0.81 / 3.21 / 8.89 / 22.69 / 50.97 | 0.69 / 2.77 / 7.67 / 19.58 / 43.95 | 0.11 / 0.44 / 1.23 / 3.14 / 7.06 | 1.57% / 3.29% / 5.95% / 10.87% / 18.33% |
| 0.50 | 0.15 / 0.30 / 0.50 / 0.80 / 1.20 | 0.0002 / 0.0004 / 0.0007 / 0.0012 / 0.0018 | 0.37 / 1.49 / 4.14 / 10.60 / 23.86 | 0.57 / 2.30 / 6.38 / 16.34 / 36.76 | 0.83 / 3.29 / 9.08 / 23.04 / 51.43 | 0.68 / 2.70 / 7.46 / 18.98 / 42.41 | 0.10 / 0.40 / 1.10 / 2.81 / 6.33 | 1.66% / 3.42% / 6.03% / 10.62% / 17.55% |

**Cross-energy reach (at fixed primary `ALICE3_6yr` $|\eta_e|<0.8$-equivalent fractional precision, fiducial $H_1^*$):** ALICE 5.02 TeV (`QGP_frac[0.6–1.0]=0.50`, `1D=5.41`, `y2d=7.29`, `comb=8.89` / `prof=8.66`) substantially outperforms STAR 54.4 (`0.36`, `2.14`, `3.44`, `4.43` / `4.40`), STAR 27 (`0.33`, `1.45`, `2.28`, `3.33` / `3.31`), and NA60 17.3 (`0.43`, `2.36`, `3.63`, `4.91` / `4.88`) because higher $T_0$ keeps the fireball longer inside $T_{\rm ch} < T < 3T_{\rm ch}$.

### 5.3 Physics Systematic Ablations (Unified 7-Point `Tsw` Grid & Primary `ALICE3_6yr` $|\eta_e|<0.8$ Covariance)

| Variation | `1D dNdM` | `y2d` | `lam` | `comb` (Fisher) | `comb` (prof) | `eta_deg` |
|---|---:|---:|---:|---:|---:|---:|
| Baseline (`full`, $c_L=1.0$, $T_{\max}=3T_{\rm ch}$, $\rho+\omega$) | 5.41 | 7.29 | 1.30 | 8.89 | 8.66 | 0.392 |
| $T_{\max}=2.5\,T_{\rm ch}$ (0.388 GeV) | 3.96 | 4.64 | 0.77 | 5.69 | 5.52 | 0.369 |
| $T_{\max}=2.0\,T_{\rm ch}$ (0.310 GeV) | 2.19 | 2.52 | 0.38 | 3.16 | 3.08 | 0.375 |
| $H_0$ + Ghiglieri–Moore $\mathcal{O}(g)$ (`wexp`) | 4.91 | 6.42 | 1.43 | 7.75 | 7.55 | 0.378 |
| $H_0$ strict NLO (`nlo`, no LPM) | 6.51 | 8.93 | 0.56 | 10.56 | 10.33 | 0.361 |
| Polarization $c_L=0.0$ / `0.5` / `2.0` | 5.41 | 7.29 | 0.06 / 0.99 / 1.59 | 7.57 / 8.47 / 9.25 | 7.28 / 8.22 / 9.04 | 0.400 / 0.394 / 0.390 |
| $\rho$ only (no $\mathrm{SU}(4)$ $\omega$ partner) | 4.38 | 5.90 | 1.07 | 7.21 | 7.04 | 0.392 |
| Dropped mass $m_\rho^* = 0.65$ GeV | 9.60 | 15.78 | 2.09 | 19.79 | 19.90 | 0.595 |

Crucially, `c_L=0.0` (no transverse NLO/LPM radiation) collapses the isotropic-$\rho$ polarization channel (`1.30 -> 0.06`, lowering `comb prof` from `8.66` to `7.28`), confirming that **separated $(\rho_T,\rho_L)$ NLO+LPM tables** are required to lock down the polarization contribution.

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

| $n_\omega$ | $\delta\rho(m_\rho^*)$ [GeV$^2$] | Rel. diff vs `800` | $\max\lvert\Delta G/G\rvert_{\rm Ding}$ | sum-rule err |
|---:|---:|---:|---:|---:|
| 150 | `0.097119` | `-1.336%` | `0.00059` | `1.53e-16` |
| 250 | `0.097946` | `-0.497%` | `0.00059` | `3.75e-16` |
| **400 (relied)** | `0.098259` | **`-0.179%`** | `0.00059` | `2.04e-16` |
| 800 (one beyond) | `0.098434` | `0.000%` | `0.00059` | `4.77e-16` |

3. **Acceptance & Cramér–Rao $K_{\rm pol}$ angular quadrature** (`|eta_e| < 0.8, pT_e > 0.2` GeV):

| Grid `(n_y, n_c, n_p)` | `(0.70, 1.50)` $\mathcal{A}$ | `(0.70, 1.50)` $K_{\rm pol}$ | `(0.85, 2.60)` $\mathcal{A}$ | `(0.85, 2.60)` $K_{\rm pol}$ |
|---|---:|---:|---:|---:|
| `(4, 24, 12)` | `0.74102` | `5.1981` | `0.95271` | `4.8234` |
| **`(6, 48, 24)` (relied)** | `0.75261` (`+0.74%`) | `5.4144` (`+0.90%`) | `0.94914` (`-0.06%`) | `4.8743` (`+0.24%`) |
| `(10, 80, 40)` (one beyond) | `0.74707` | `5.3660` | `0.94968` | `4.8624` |

4. **Full-covariance profile-likelihood global optimum (`ALICE3_6yr`, $|\eta_e|<0.8$):** `n_restarts = 1, 3, 6` all converge to **`8.662226`** (8-digit identical; linearized Fisher `8.890433`, equilibrated correlation condition number `177.2`).

---

## 7. Reproducibility and Files

All data, code, figures, and outputs live self-contained in this submission folder:
- `data/`: `alice_T{1..5}.json` (`ins2693299`), `star_T{3..5}.json` (`ins2755369`), `laine_rates_compact.npz` (`1407.7955` + `1310.0164` + `1410.4203`), `lattice_constraints.json` (`1012.4963`, `1604.06712`, `1512.07249`), `na60_and_benchmarks.json` (`0812.3100`, `2309.03189`, `2211.02491`, `2308.16704`, `2512.10597`).
- `spectral_models.py`, `fireball_and_pol.py`, `error_model.py`, `run_analysis.py`, `verify_checks.py`.
- `results_summary.json`, `fig1_spectral_and_lattice.png`, `fig2_data_calibration.png`, `fig3_observables_H1_vs_H0.png`, `fig4_fisher_and_precision.png`, `fig5_error_model_and_corr.png`, `fig6_validation_and_roadmap.png`.

Reproduce all tables and figures on 1 CPU core (~10–12 min, including 400 paired nonlinear profile-likelihood toys and $3\times 10^6$-pair combinatorial MC at $|\eta_e|<0.8$, $|\eta_e|<1.75$ uncut, and $|\Delta\eta_{ee}|<1.6$), or run the standalone verification & extended robustness suite (576-bin 3D sufficiency, nuisance decomposition, flat-prior/Bayesian evidence, $\omega/\phi$ masking, `HX` vs `CS` frame, 4,000-toy $K_{\rm pol}$, and DPI, plus fireball-dynamics & confounder false-positive audit in ~3.1 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_checks.py --dynamics
```

## 8. Prior Art, Scope Limits, and Weakest Step

- **Closest prior work:** Glozman (`2209.10235`, poses the problem qualitatively); Seck et al. (`2309.03189`, polarization formalism below/at $T_{\rm ch}$); Gao, Wu, Gale, Jackson, Jeon (`2412.15052`, `2605.30180`, 3+1D iEBE-MUSIC NLO dilepton polarization at LHC 5.02 TeV, without testing a broad $\rho/\omega$ above $T_{\rm ch}$); Wu et al. (`2611.23506`, SPS/RHIC iEBE-MUSIC + SMASH, flagging $\epsilon_{\rm sw}$ uncertainty); Stoecker, Satarov, Vovchenko (`2603.24219`, constant $T_{\rm IMR}$); ALICE (`2308.16704`, `2211.02491`), STAR (`2402.01998`), and Bailhache & Appelshäuser (`2512.10597`).
- **Weakest steps & open work:** (1) The exact bin-to-bin systematic correlation structure and polarization acceptance-unfolding systematic ($\sigma_{\rm pol,acc}$) of ALICE 3 are modeled parametrically from the LoI (`2211.02491`) and ALICE Run 2 (`2308.16704`) rather than full GEANT4/DelphesO2 detector unfolding (and central 0–10% wide-$\eta$ performance with $|\Delta\eta_{ee}|$ cuts or inner-TOF prefiltering across $|\eta_e|<1.75$ awaits full detector simulation); varying correlation assumptions, $b_{\rm bkg}$, and $\sigma_{\rm pol,acc}$ shifts the conservative isotropic 6-year $|\eta_e|<0.8$ reach over `7.01–13.10` ($2.65\text{--}3.62\sigma$). (2) Because Laine's public `mesh_full.dat` tabulates only $2\rho_T+\rho_L$, NLO+LPM polarization uses a Ward-identity-consistent ansatz parametrized by $c_L$ (ablating $c_L\in[0,2]$ shifts `comb prof` over `[7.28, 9.04]` and `lambda_HX` over `[0.06, 1.59]`). (3) Additional scope limits: calibrated 2+1D isentropic fireball (no viscosity, event-by-event fluctuations, or pre-equilibrium emission); $s/T^3$ slightly above HotQCD (`9.84/15.86` vs `~6.6/13`); finite-$k$ `eval_delta_rho_k` ansatz (`~25%` fixed-$M$ integral drift at $k=2$ GeV); unpolarized cocktail approximation in inclusive polarization dilution; and quenched Ding 2011/2016 + $N_f=2$ Brandt 2016 lattice inputs rather than physical-mass $N_f=2+1$ continuum correlators.
