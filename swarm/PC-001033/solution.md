# PC-001033: Lepton Universality Tests in Charged- and Neutral-Current Beauty Decays

**Verdict:** `partial` (comprehensive, fully reproducible dual-sector quantitative LFU test, systematics decomposition, HPQCD-2025 $B_c \to J/\psi$ NP master formula, post-April-2026 18-mode $b\to s\ell^+\ell^-$ global EFT fit, QED/non-local sensitivity analysis, and cross-sector SMEFT bridge on all public data through Dec 2026; flagged `partial` because decisive experimental resolution of the charged-current $\tau/\ell$ tension and first-principles lattice QCD+QED / non-local charm-loop calculations remain open).

---

## 1. Executive Summary & Answer to the Problem Statement

1. **Neutral-current $b \to s \ell^+\ell^-$ ($\mu$ vs $e$): NO nonuniversal term is called for.**
   Across **18 published LFU ratio measurements** spanning **6 beauty hadrons** ($B^+\to K^+$, $B^0\to K^{*0}$, $B^0\to K_S^0$, $B^+\to K^{*+}$, $B_s^0\to\phi$, $\Lambda_b^0\to pK^-$) and 3 $q^2$ regions through April 2026—adding `2604.08631` (high-$q^2$ $R_{K^{*0}}$), `2505.03483` (high-$q^2$ $R_K$), `2410.13748` ($R_\phi$, 3 bins), `2401.07090` (CMS $R_K$), `2110.09501` ($R_{K_S}, R_{K^{*+}}$), and `1912.08139` ($R_{pK}$) on top of `2212.09152` and Belle `1908.01848`/`1904.02440`—the pure LFU dataset gives
   $$\chi^2_{\rm SM}/\mathrm{dof} = 14.91/18 \quad (p = 0.6682), \qquad \Delta C_9^{\mu-e} = -0.064\ \text{ (95\% CL: } [-0.369,\,+0.219]\text{)},\quad \Delta C_{10}^{\mu-e} = +0.056\ ([-0.164,\,+0.283]).$$
   Adding the 5 high-$q^2$ bins pulls $\Delta C_9^{\mu-e}$ from $-0.190$ to $-0.064$ and shrinks the 95% CI width by **13.6%** ($0.676 \to 0.584$). In joint fits combining all 18 LFU ratios with $\mathcal{B}(B_s^0\to\mu^+\mu^-)$ (`3.38 ± 0.29 × 10^-9`) and 55 matched muon differential/angular observables (74 observables total), the 2-dof preference for $(\Delta C_9^{\mu-e}, \Delta C_{10}^{\mu-e}) \neq (0,0)$ is **$\Delta\chi^2_{\rm LFUV} = 0.18\text{–}0.24$ ($0.11\sigma\text{–}0.14\sigma$)** across both Model-Dependent (`MD`, $h_\lambda = 0$) and Data-Driven (`DD`, complex $h_\lambda$) setups and both LQCD-only and LQCD+LCSR Dispersive Matrix form factors. What persists in `MD` is a **lepton-flavor-universal** shift $\Delta C_9^U = -1.01$ ($\Delta\chi^2 = 148.84$ over SM, $p_{\rm bf} = 0.0107$; `0.0003` with CMS 2024), which is completely absorbed in our constant-$q^2$ `DD` proxy ($\chi^2/\mathrm{dof} = 58.87/65$, $p = 0.6903$, $\Delta\chi^2 = 41.2$ for 6 real hadronic nuisance parameters, with $\mathrm{Re}\,d_{\perp,\parallel,0} \in [-1.29, -0.75]$ and $\mathrm{Im}\,d_{\perp,0} \approx -0.25$).

2. **Charged-current $b \to c \ell^-\bar\nu_\ell$ ($\tau$ vs $e,\mu$): Suggestive ($\sim 3\sigma$) only under restricted FF sets and published-only data; NOT yet decisive ($0.7\sigma$–$4.1\sigma$ spanned by systematics).**
   Our unified $7 \text{ (FF/SM sets)} \times 4 \text{ (dataset choices)}$ GLS matrix quantitatively reconciles the stark late-2026 literature split between HFLAV Release 2026.2 / `2611.15869` ($3.4\sigma$), `2612.02076` ($3.73\sigma \to 2.00\sigma$), and Valli in `2610.19917` ("largely faded"):
   - **Published nominal (10 analyses, $f_{\rm corr}=0.05$):** $R(D) = 0.3550 \pm 0.0241$, $R(D^*) = 0.2819 \pm 0.0107$, $P_\tau(D^*) = -0.327 \pm 0.513$, $\rho_{12} = -0.313$, $\chi^2/\mathrm{dof} = 17.70/15$ ($p = 0.2790$), giving $Z_{\rm SM} = 3.24\sigma$ (2D: $3.56\sigma$) vs HFLAV 2026.2 SM.
   - **Form-factor spread alone shifts $Z_{\rm SM}$ by $2.3\sigma$:** from $4.10\sigma$ (`BLPRXP_2022`) and $3.63\sigma$ (`HQE_2025_LQCD_QCDSR`) down to $2.72\sigma$ (`HQE_2025_LQCD`), $2.28\sigma$ (`DM_2024_LQCD`), and $1.80\sigma$ (`FLAG_2024_2p1p1_mixed`).
   - **Adding the preliminary BaBar SL tag (`ICHEP 2026`)** drops internal consistency $p_{\rm int}: 0.2790 \to 0.0075$ ($\chi^2/\mathrm{dof} = 34.38/17$) and lowers $Z_{\rm SM}$ by **$-1.9\sigma$** ($3.24\sigma \to 1.33\sigma$ HFLAV; $0.75\sigma$ `HQE_2025_LQCD`; $0.72\sigma$ `DM_2024_LQCD`).
   - **Dropping BaBar** shifts $Z_{\rm SM}$ by **$-0.9\sigma$** ($3.24\sigma \to 2.36\sigma$ HFLAV; $1.85\sigma$ `HQE_2025_LQCD`).
   - **Cross-experiment systematic correlation over-estimation** induces a Peelle's-Pertinent-Puzzle downward pull on $R(D)$ ($0.3571 \to 0.3260$ for $f_{\rm corr}: 0 \to 0.70$), dropping $Z_{\rm SM}$ from $3.65\sigma$ to $1.39\sigma$.
   - **Unsubtracted QED (Coulomb + soft photon, $\Delta E = 200\text{ MeV}$, isospin-averaged `+2.15%` $R(D)$ / `+2.19%` $R(D^*)$, using $\mu$ in the denominator)** lowers the 1D $C_{V_L}$ pull from $3.82\sigma$ to $3.70\sigma$ (Coulomb only, half-weighted) and $3.22\sigma$ (Coulomb + soft).
   - **New first-principles update:** Using HPQCD 2025 direct lattice SM+tensor $B_c \to J/\psi$ form factors (`2503.15090`, 2000 MC draws), we recompute the $R(J/\psi)$ WET master formula (exact up to weak $m_c(\mu_b)$ dependence in $c_S, c_{VS}$) and find **$c_T = 16.49 \pm 0.46$** (**$+12.2\%$** above the HPQCD 2020/NRQCD value $14.7$ in `2405.06062`, cutting the theory error from $\sim 10\text{--}20\%$ to $2.8\%$) and **$c_{V_R T} = +6.84 \pm 0.10$** ($+4.1\%$ vs $6.57$). The weighted average of LHCb 2017, CMS 2025, and LHCb 2026 gives $R(J/\psi) = 0.548 \pm 0.113$, **$2.55\sigma$** above $R(J/\psi)^{\rm SM} = 0.2600 \pm 0.0034$.

3. **Cross-sector SMEFT implication:** Under dimension-6 $\mathcal{O}_{lq}^{(3)}$ with MFV/U(2) alignment ($C_{lq}^{(3)[2333]} = \xi V_{ts}^* C_{lq}^{(3)[3333]}$, $C_{lq}^{(1)} = 0$), matching our exact $b \to s \nu\bar\nu$ normalization (`2607.03531`) gives $\Delta C_L^{\nu_\tau} = +\xi (\pi/\alpha_0) C_{VL} = +430.5\,\xi\, C_{VL}$. Our CC best fit $C_{VL} = +0.0627$ predicts $R(K\nu\bar\nu) = R(K^{*0}\nu\bar\nu) = 4.23$ ($\xi = +1$, destructive with $C_L^{\rm SM} = -6.32$; $9.93$ for $\xi=-1$), violating Belle's 90% CL bound $R(K^{*0}\nu\bar\nu) < 2.02$ (`2607.03531` $\mathcal{B} < 1.8\times 10^{-5}$ vs SM $8.9\times 10^{-6}$). Exact tree-level cancellation requires $C_{lq}^{(1)} \approx +C_{lq}^{(3)}$ (as in the $U_1$ vector leptoquark), which leaves $b\to c\tau\bar\nu$ intact and predicts large $b\to s\tau^+\tau^-$ enhancements.

---

## 2. Reproducibility & File Layout

All inputs, code, figures, and JSON outputs live in `submission/PC-001033/`:

| File | Role |
|---|---|
| `data/cc_inputs.json` | 10 published + 3 preliminary $R(D)/R(D^*)/P_\tau(D^*)$ analyses, $R(J/\psi)$ (3), $R(\Lambda_c)$, $R(X_{\tau/\ell})$, $F_L(D^*)$, $R(X_{e/\mu})$, 7 SM/FF sets, physical constants |
| `data/hpqcd_2025_bcjpsi_ff.json` | Verbatim ancillary JSON from `arXiv:2503.15090` (`HPQCD_BcJpsi_FF.pydat`, 28 means + $28\times 28$ cov) |
| `data/nc_inputs.json` | 18 published NC LFU ratios (6 beauty hadrons), $B_s\to\mu^+\mu^-$ (3), $B^+\to K^+\nu\bar\nu$, matched $\mu\mu$ differential/angular tables, NNLL SM WCs |
| `data/nc_bgl_ffs_2607_03531.json` | Parsed BGL posterior means, stds, correlations, pole masses, and susceptibilities from `arXiv:2607.03531` App. B |
| `cc_formfactors_and_eft.py` | HPQCD 2025 $B_c\to J/\psi$ engine, QED Coulomb+YFS calculator, GLS combinations, correlation/LOCO/isospin scans, 7×4 SM matrix, 1-loop QCD RG, 1D/2D/5D/complex WET+LQ fits |
| `nc_bsll_global_fit.py` | BGL DM reconstruction, exact $B\to K^{(*)}/\phi\,\ell^+\ell^-$ & $\nu\bar\nu$ helicity engine, collinear-log QED migration, 18-obs pure LFU fits, cached joint MD vs DD fits + 1D profiles, SMEFT bridge |
| `run_all.py` | Master runner executing both engines and generating 4 figures (`figures/*.png`, `*.pdf`); accepts `--plots-only` |
| `results/cc_results.json`, `results/nc_results.json` | Complete numerical outputs referenced verbatim in this report |

**Exact single-core reproduction command** (approx. 5 min end-to-end; `--plots-only` takes ~3 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  <path> submission/PC-001033/run_all.py
```

---

## 3. Charged-Current Sector ($b \to c \ell^-\bar\nu_\ell$)

### 3.1 Effective Hamiltonian, QCD Running, and First-Principles HPQCD 2025 $B_c \to J/\psi$

At $\mu_b = m_b = 4.18\text{ GeV}$, allowing NP exclusively in the $\tau$ channel (justified by Belle II $R(X_{e/\mu}) = 1.007 \pm 0.021$, `2301.08266`, vs SM phase-space $\sim 1.004$),
$$\mathcal{H}_{\rm eff}^{b\to c\tau\bar\nu_\tau} = \frac{4 G_F}{\sqrt{2}} V_{cb}\Big[(1+C_{V_L})\mathcal{O}_{V_L} + C_{V_R}\mathcal{O}_{V_R} + C_{S_L}\mathcal{O}_{S_L} + C_{S_R}\mathcal{O}_{S_R} + C_T\mathcal{O}_T\Big] + \mathrm{h.c.}$$
Fixed 1-loop QCD RG running ($\alpha_s(m_Z)=0.1180$, $\gamma_S = -8$, $\gamma_T = +8/3$, matching thresholds $m_t = 172.76\text{ GeV}$, $m_b = 4.18\text{ GeV}$, $\mu_c = \sqrt{1.27\times 4.18}\text{ GeV}$) gives:
- $m_b \to 1\text{ TeV}$: $\rho_S = 1.5866$, $\rho_T = 0.8574$, $r = \rho_S/\rho_T = 1.8505$ (used for $R_2$: $C_{S_L} = +4rC_T$ and $S_1$: $C_{S_L} = -4rC_T$).
- $\sqrt{m_c m_b} \to m_t$: $\rho_S = 1.5528$, $\rho_T = 0.8636$, $r = 1.7982$.

We reconstruct all 7 $B_c \to J/\psi$ form factors (`A0, A1, A12, V, T1, T2, T23`) from the exact HPQCD 2025 covariance (`2503.15090`) and integrate the exact Sakaki et al. (`1309.0301`) helicity amplitudes including scalar/pseudoscalar ($H_t$) and tensor ($H_{T,\pm,0}$) terms. Kinematic constraints hold to `A0: 1.89e-7` and `T: 1.36e-7`. Gauss–Legendre quadrature and polynomial-degree convergence are exact to 5–6 significant digits:

| Setup | $R(J/\psi)$ | $F_L^\tau(J/\psi)$ | $P_\tau(J/\psi)$ | $A_{\rm FB}^\tau$ | $c_T$ | $c_{V_L T}$ | $c_{V_R T}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $n_q=16$, deg 3 | 0.260018 | 0.443368 | $-0.509323$ | $+0.058473$ | 16.4747 | $-5.3419$ | 6.8356 |
| $n_q=32$, deg 3 | 0.260121 | 0.443378 | $-0.509302$ | $+0.058478$ | 16.4751 | $-5.3418$ | 6.8357 |
| $n_q=64$, deg 3 | 0.260131 | 0.443380 | $-0.509299$ | $+0.058479$ | 16.4751 | $-5.3418$ | 6.8357 |
| $n_q=128$, deg 3 | 0.260130 | 0.443380 | $-0.509299$ | $+0.058479$ | 16.4751 | $-5.3418$ | 6.8357 |
| $n_q=64$, deg 2 | 0.259960 | — | — | — | 16.4753 | $-5.3412$ | 6.8358 |
| **Prod (2000 MC)** | **$0.2600\pm 0.0034$** | **$0.4434\pm 0.0071$** | **$-0.5092\pm 0.0048$** | **$+0.0584\pm 0.0076$** | **$16.49\pm 0.46$** | **$-5.343\pm 0.088$** | **$+6.837\pm 0.098$** |
| HPQCD 2025 (`2503.15090`) | $0.2597(27)$ | $0.4421(55)$ | $-0.5093(42)$ | $-0.0567(61)$* | — | — | — |
| Prior `2405.06062` (NRQCD) | $0.258(4)$ | — | — | — | $14.7$ ($\sim$10–20%) | $-5.39$ | $+6.57$ |

*\*Opposite $\cos\theta_\tau$ sign convention in $A_{\rm FB}^\tau$; magnitude agrees to $0.2\sigma$. Also $R(e/\mu) = 1/0.995956 = 1.00406 \pm 0.00010$ vs paper $1.003995(80)$.*

Our updated NP master formula at $\mu_b = 4.18\text{ GeV}$ (with weak $m_c(\mu_b)$ dependence in $c_S, c_{VS}$, e.g. $c_S: 0.0407\to 0.0398$ for $m_c: 0.919\to 1.000\text{ GeV}$, while $c_T$ is $m_c$-invariant) is:
$$\frac{R(J/\psi)}{R(J/\psi)^{\rm SM}} = |1+C_{V_L}|^2 + |C_{V_R}|^2 - (1.810\pm 0.014)\,\mathrm{Re}[(1+C_{V_L})C_{V_R}^*] + (0.0407\pm 0.0013)|C_{S_L}-C_{S_R}|^2$$
$$- (0.1117\pm 0.0038)\,\mathrm{Re}[(1+C_{V_L}-C_{V_R})(C_{S_L}^*-C_{S_R}^*)] + (16.49\pm 0.46)|C_T|^2 - (5.343\pm 0.088)\,\mathrm{Re}[(1+C_{V_L})C_T^*] + (6.837\pm 0.098)\,\mathrm{Re}[C_{V_R}C_T^*].$$
Replacing NRQCD tensor relations by direct lattice tensor form factors increases **$c_T$ by $+12.2\%$** (bringing $B_c \to J/\psi$ closely in line with $B\to D^*$'s $c_T = 16.0$) and **$c_{V_R T}$ by $+4.1\%$**. Combining LHCb 2017 (`1711.05623`, $0.71\pm 0.25$), CMS 2025 (`2510.21559`, $0.49\pm 0.26$), and LHCb 2026 (`2606.10018`, $0.51\pm 0.14$) yields **$R(J/\psi)^{\rm exp} = 0.548 \pm 0.113$**, a **$2.55\sigma$** excess over $0.2600 \pm 0.0034$.

### 3.2 QED Coulomb and Soft-Photon Radiative Corrections

Following de Boer, Kitahara, and Nisandzic (`1803.05881`), we compute the Gamow–Sommerfeld Coulomb factor ($+0.74\%$ on $R(D^+)$) plus the YFS soft-photon exponentiated correction for neutral ($B^-\to D^{(*)0}\ell^-\bar\nu$) and charged ($B^0\to D^{(*)+}\ell^-\bar\nu$) channels:

| $\Delta E_\gamma^{\max}$ | $\delta R(D^+)/R$ (Coul. only) | $\delta R(D^0)/R$ | $R(D^+)/R(D^0) - 1$ | $R(D^{*+})/R(D^{*0}) - 1$ | $\delta R_{\mu/e}(D^+)$ |
|---|---:|---:|---:|---:|---:|
| 20 MeV | $+5.45\%$ ($+0.74\%$) | $+3.88\%$ | $+1.51\%$ | $+1.60\%$ | $+9.63\%$ |
| 50 MeV | $+4.30\%$ ($+0.74\%$) | $+3.01\%$ | $+1.25\%$ | $+1.35\%$ | $+7.20\%$ |
| 100 MeV | $+3.44\%$ ($+0.74\%$) | $+2.36\%$ | $+1.05\%$ | $+1.17\%$ | $+5.40\%$ |
| 200 MeV | $+2.59\%$ ($+0.74\%$) | $+1.71\%$ | $+0.86\%$ | $+0.98\%$ | $+3.62\%$ |
| 500 MeV | $+1.47\%$ ($+0.74\%$) | $+0.86\%$ | $+0.60\%$ | $+0.73\%$ | $+1.33\%$ |

At $\Delta E = 20\text{ MeV}$, the Coulomb+soft shift matches `1803.05881` qualitatively and within $\sim 1\%$ quantitatively ($+4.4\%, +3.1\%$, isospin split $+1.3\%$), confirming that residual unsubtracted QED shifts $R(D^{(*)})/R(D^{(*)})$ by $\mathcal{O}(1\text{--}2.5\%)$ at realistic collider energy cuts.

### 3.3 GLS Combinations, Correlation Sweep, LOCO, Isospin Split, and 7×4 SM Tension Matrix

Using the 10 published analyses (`1205.5442`/`1303.0571` with operational HFLAV blocks from `2612.02076`, `1507.03233`, `1709.00129`, `1910.05864`, `1708.08856`, `2305.01463`, `2302.02886`, `2406.03387`, `2504.11220`, `2609.21947`) plus 3 preliminary results (`BaBar_2026_SL_prelim`, `LHCb_2026_had_tau_prelim`, `BelleII_2026_had_tau_prelim` from `2611.15869`/`2612.02076`), at nominal cross-experiment FF/$D^{**}$ systematic correlation fraction $f_{\rm corr} = 0.05$:

| Dataset | $R(D)$ | $R(D^*)$ | $P_\tau(D^*)$ | $\rho_{12}$ | $\chi^2/\mathrm{dof}$ ($p_{\rm int}$) | $Z_{\rm SM}$ (HFLAV 26.2, 3D) |
|---|---:|---:|---:|---:|---:|---:|
| **Published nominal (10)** | $0.3550\pm 0.0241$ | $0.2819\pm 0.0107$ | $-0.327\pm 0.513$ | $-0.313$ | $17.70/15$ ($0.2790$) | **$3.24\sigma$** (2D: $3.56\sigma$) |
| Pub + BaBar SL prelim (11) | $0.3304\pm 0.0222$ | $0.2631\pm 0.0095$ | $-0.396\pm 0.513$ | $-0.451$ | $34.38/17$ ($0.0075$) | **$1.33\sigma$** (2D: $1.70\sigma$) |
| Pub + all 3 prelims (13) | $0.3325\pm 0.0218$ | $0.2616\pm 0.0093$ | $-0.345\pm 0.476$ | $-0.437$ | $35.26/21$ ($0.0264$) | **$1.35\sigma$** (2D: $1.70\sigma$) |
| Published, no BaBar (8) | $0.3470\pm 0.0252$ | $0.2759\pm 0.0113$ | $-0.352\pm 0.513$ | $-0.321$ | $11.15/13$ ($0.5979$) | **$2.36\sigma$** (2D: $2.71\sigma$) |

**Comparison to prior averages:** HFLAV Release 2026.2 (`2611.15869` line 1145) quotes $R(D)=0.358(24)$, $R(D^*)=0.278(10)$, $3.4\sigma$. Serao et al. (`2612.02076` `baseline.tex`) find Nominal $0.3590(240), 0.2798(107), \rho=-0.371, Q_{\rm int}/\nu=17.656/15\ (p=0.2812), Z_{\rm SM}=3.730\sigma$ and Augmented $0.3369(223), 0.2619(95), \rho=-0.506, Q_{\rm int}/\nu=33.406/17\ (p=0.0100), Z_{\rm SM}=1.997\sigma$, isolating the BaBar tag contrast $Q_{\rm tag} = 18.00/2$ ($p=1.24\times 10^{-4}$; PSD-bounded worst-case $p \le 2.15\times 10^{-3}$). Our `f_corr=0.05` GLS matches both within $\sim 0.004$ in $R(D)$ and $\sim 0.002$ in $R(D^*)$ (residual from constant $f_{\rm corr}$ vs reconstructed off-diagonal blocks).

**Complete 3D (2D in parentheses) $Z_{\rm SM}$ tension matrix** (`cc_results.json: sm_matrix`; visualized in `figures/cc_rd_rdst_plane.png`):

| SM / FF scenario | Source | Pub. nominal | Pub. no BaBar | Pub + BaBarSL* | Pub + all prelim* |
|---|---|---:|---:|---:|---:|
| `BLPRXP_2022` | `2206.11281` | **4.10σ** (4.41) | 3.15σ (3.48) | 2.25σ (2.61) | 2.25σ (2.59) |
| `HQE_2025_LQCD_QCDSR` | `2507.03569` | **3.63σ** (3.95) | 2.68σ (3.02) | 1.64σ (2.01) | 1.63σ (1.98) |
| `HFLAV_2026_arith` | HFLAV 26.2 | **3.24σ** (3.56) | 2.36σ (2.71) | 1.33σ (1.70) | 1.35σ (1.70) |
| `FLAG_2024_2p1` | `2411.04268` | **2.98σ** (3.31) | 2.13σ (2.48) | 1.12σ (1.48) | 1.17σ (1.51) |
| `HQE_2025_LQCD` | `2507.03569` | **2.72σ** (3.05) | 1.85σ (2.21) | 0.75σ (1.09) | 0.79σ (1.11) |
| `DM_2024_LQCD` | `2310.03680` | **2.28σ** (2.61) | 1.58σ (1.93) | 0.72σ (1.05) | 0.82σ (1.12) |
| `FLAG_2024_2p1p1_mixed` | `2411.04268`/`2304.03137` | **1.80σ** (2.14) | 1.26σ (1.61) | 0.78σ (1.12) | 0.93σ (1.25) |

**Correlation sweep, leave-one-collaboration-out, and isospin test (Published nominal, HFLAV 26.2 SM; `figures/cc_systematics_and_eft.png`):**
- $f_{\rm corr} = 0.00 \to 0.70$: $R(D): 0.3571(231) \to 0.3260(301)$, $R(D^*): 0.2825(101) \to 0.2802(142)$, $\chi^2/15: 17.40 \to 24.74$, $Z_{\rm SM}: 3.65\sigma \to 3.24\sigma\ (0.05) \to 2.64\sigma\ (0.15) \to 1.91\sigma\ (0.35) \to 1.59\sigma\ (0.50) \to 1.39\sigma\ (0.70)$.
- LOCO: drop BaBar $2.36\sigma$ ($0.3470, 0.2759$), drop Belle II $2.94\sigma$ ($0.3396, 0.2887$), drop LHCb $3.18\sigma$ ($0.3625, 0.2821$), drop Belle $3.44\sigma$ ($0.3892, 0.2831$).
- Isospin split: $R(D^0) = 0.4152(568)$, $R(D^+) = 0.3105(443)$, $R(D^{*0}) = 0.2791(220)$, $R(D^{*+}) = 0.2811(171)$; consistency $\chi^2 = 1.469$ (2 dof, $p = 0.480$).

### 3.4 Charged-Current WET & Simplified-Model EFT Fits (8 Observables, $\mu = m_b$)

Combining the 3D GLS $(R(D), R(D^*), P_\tau(D^*))$ with $R(J/\psi)$ (`0.548±0.113`, HPQCD 2025 SM), $R(\Lambda_c)$ (`2201.03497`, $0.242\pm 0.076$), $R(X_{\tau/\ell})$ (`2311.07248`, $0.228\pm 0.039$), and $F_L(D^*)$ (Belle `1903.03102` $0.60\pm 0.09$ + LHCb `2311.05224` integrated $0.41\pm 0.07$), with $\mathcal{B}(B_c\to\tau\nu) < 0.60$ baseline:

| Scenario (`Published_nominal`, HFLAV 26.2; $\chi^2_{\rm SM} = 26.53/8$) | Best fit ($\mu = m_b$) | $1\sigma$ interval | $\chi^2_{\min}$ | Pull $\sqrt{\Delta\chi^2}$ |
|---|---|---|---:|---:|
| 1D real $C_{V_L}$ | $+0.0627$ | $[+0.0466,\,+0.0785]$ | 11.95 | $3.82\sigma$ |
| 1D real $C_{V_R}$ | $-0.0343$ | $[-0.0583,\,-0.0097]$ | 24.59 | $1.39\sigma$ |
| 1D real $C_{S_L}$ | $+0.1389$ | $[+0.0917,\,+0.1836]$ | 18.83 | $2.77\sigma$ |
| 1D real $C_{S_R}$ | $+0.1518$ | $[+0.1092,\,+0.1924]$ | 15.31 | $3.35\sigma$ |
| 1D real $C_T$ | $-0.0238$ | $[-0.0312,\,-0.0160]$ | 17.90 | $2.94\sigma$ |
| 1D real $R_2$ ($C_{S_L}=+4rC_T$) | $+0.0113$ | $[-0.0377,\,+0.0590]$ | 26.47 | $0.23\sigma$ (disfavored) |
| **1D real $S_1$ ($C_{S_L}=-4rC_T$)** | **$+0.1406$** | **$[+0.1062,\,+0.1736]$** | **11.77** | **$3.84\sigma$** |
| Complex $R_2$ ($C_{S_L}=+4rC_T$) | $-0.0375 + 0.4843\,i$ | ($\mathcal{B}(B_c\to\tau\nu)=0.113$) | 11.45 | $\Delta\chi^2 = 15.08$ |
| Complex $C_{S_L}$ | $-0.5234 - 0.8276\,i$ | ($\mathcal{B}(B_c\to\tau\nu)=0.521$) | 11.86 | $\Delta\chi^2 = 14.67$ |
| 2D $(C_{S_L}, C_{S_R})$ | $(-0.2909,\,+0.4081)$ | ($\mathcal{B}(B_c\to\tau\nu)=0.359$) | 11.80 | $\Delta\chi^2 = 14.73$ |
| 2D $(C_{V_L}, C_{S_R})$ | $(+0.0492,\,+0.0519)$ | — | 11.40 | $\Delta\chi^2 = 15.13$ |
| 2D $(C_{V_L}, C_T)$ | $(+0.0804,\,+0.0108)$ | — | 11.49 | $\Delta\chi^2 = 15.04$ |
| 5D real | $(-0.235, 0.048, -0.331, 0.705, -0.091)$ | — | 10.80 | $\Delta\chi^2 = 15.73$ |

**Sensitivity of $C_{V_L}$, $\mathcal{B}(B_c\to\tau\nu)$ upper bound, and QED:**
- **Dataset × FF spread in $C_{V_L}$:** Pub+`BLPRXP_2022`: $+0.0732\ (4.61\sigma)$; Pub+`HQE_2025_LQCD`: $+0.0529\ (3.34\sigma)$; Pub no BaBar + HFLAV: $+0.0516\ (3.02\sigma)$ (+ `HQE_2025_LQCD`: $+0.0419\ [2.54\sigma]$); Pub+BaBarSL* + HFLAV: $+0.0291\ (2.05\sigma)$ (+ `HQE_2025_LQCD`: $+0.0192\ [1.42\sigma]$); Pub+all prelim* + `HQE_2025_LQCD`: $+0.0181\ (1.35\sigma)$.
- **$\mathcal{B}(B_c\to\tau\nu)$ upper bound sweep (0.60 / 0.30 / 0.10 / none):** Leaves 1D real fits unchanged (since 1D real $C_{S_L}, C_{S_R}$ give $\mathcal{B} \lesssim 0.06$), but bites hard on opposite-sign **2D $(C_{S_L}, C_{S_R})$** ($\chi^2: 11.80 \to 11.89\ [\mathrm{UB}=0.30] \to 14.15\ [\mathrm{UB}=0.10]$) and **complex $C_{S_L}$** ($\chi^2: 11.86 \to 13.11\ [0.30] \to 16.44\ [0.10]$).
- **Unsubtracted QED ($\Delta E = 200\text{ MeV}$; half-weighted for Coulomb-only, full isospin average `0.5*(D+ + D0)` = `+2.15%` $R(D)$ / `+2.19%` $R(D^*)$ for Coulomb+soft, with $\mu$ in the denominator rather than the $e/\mu$ average where $\delta R_{\mu/e}(D^+)=+3.62\%$):** $C_{V_L}$ drops $+0.0627 (3.82\sigma) \to +0.0606 (3.70\sigma)$ (Coulomb only) $\to +0.0521 (3.22\sigma)$ (Coulomb+soft; $\chi^2_{\rm SM}=22.10$, $C_{S_L}=+0.1200\ [2.42\sigma]$, $C_{S_R}=+0.1306\ [2.90\sigma]$, $C_T=-0.0194\ [2.41\sigma]$, 2D $(C_{S_L},C_{S_R})$ $\chi^2=11.37$, $\mathcal{B}_{B_c}=0.274$).
- **Extra-observable checks:** Dropping $R(X_{\tau/\ell})$ shifts $C_{V_L}: +0.0627 \to +0.0646$; restricting to $R(D), R(D^*), P_\tau(D^*)$ only gives $C_{V_L}=+0.0656\ (3.87\sigma)$ and 2D $(C_{S_L}, C_{S_R})$ $\chi^2 = 0.00$. Grid convergence (`ng = 201, 601, 2401`): $C_{V_L} = +0.062679$, $1\sigma = [+0.046624, +0.078496]$, pull $= 3.8176\sigma$ to 7 digits (`ng=51` gave `hi_1s=NaN` on coarse bracket edge).

---

## 4. Neutral-Current Sector ($b \to s \ell^+\ell^-$)

### 4.1 BGL Dispersive Matrix Form Factors, Benchmarks, and Exact Identities

We load all 7 BGL posterior tables from `arXiv:2607.03531` App. B (repairing two tiny rounding eigenvalues: `Phi_LQCD: -0.00092`, `Phi_LCSR: -0.00049` via nearest-PSD projection) and use NNLL SM Wilson coefficients at $\mu_b = 4.18\text{ GeV}$: $C_7^{\rm eff,SM} = -0.292$, $C_9^{\rm SM} = +4.07$, $C_{10}^{\rm SM} = -4.31$, $C_{L,\nu}^{\rm SM} = -6.32$.

**Exact identity & literature benchmark verification (400 MC draws; FF-only uncertainties):**

| Observable | Our Engine | Benchmark | Reference |
|---|---:|---:|---|
| $\mathcal{B}(B^+\to K^+\nu\bar\nu)$ [$10^{-6}$] | $3.94 \pm 0.09$ | $3.95 \pm 0.14$ | `2607.03531` Table 1 |
| $\mathcal{B}(B^0\to K^0\nu\bar\nu)$ [$10^{-6}$] | $3.70 \pm 0.09$ | $3.71 \pm 0.13$ | `2607.03531` Table 1 |
| $\mathcal{B}(B^+\to K^{*+}\nu\bar\nu)$ LQCD / LCSR [$10^{-6}$] | $9.55(1.72)$ / $9.39(0.67)$ | $9.9(1.8)$ / $9.5(0.8)$ | `2607.03531` Table 1 |
| $\mathcal{B}(B^0\to K^{*0}\nu\bar\nu)$ LQCD / LCSR [$10^{-6}$] | $8.86(1.60)$ / $8.71(0.62)$ | $9.3(1.7)$ / $8.9(0.7)$ | `2607.03531` Table 1 |
| $\mathcal{B}(B^+\to K^+\mu\mu)[1.1,6.0]$ [$10^{-8}$] | $16.26 \pm 0.45$ | $17.1$ (`flavio`), $18.9$ (`eos`) | exp CMS `2401.07090`: $12.42(68)$ |
| $\mathcal{B}(B_s\to\phi\mu\mu)[1.1,6.0]$ LCSR [$10^{-8}$] | $5.19 \pm 0.62$ | $5.37 \pm 0.66$ | `2105.14007` (exp $2.88(22)$) |
| $P_5'(B^0\to K^{*0}\mu\mu)[4,6]$ LCSR / LQCD | $-0.729(31)$ / $-0.704(276)$ | — | exp `2003.04831`: $-0.439$ |
| $A_{\rm FB}[15,17]$ / $P_5'[15,17]$ | $+0.416$ / $-0.648$ | — | exp `2003.04831`: $+0.385$ / $-0.714$ |

*Exact massless limit check:* $3\times \Gamma(B\to K^{(*)}\ell^+\ell^-)|_{C_7=0,\,C_9=-C_{10}=C_{L,\nu},\,Y=0,\,m_\ell=0} / \Gamma(B\to K^{(*)}\nu\bar\nu) = 0.999994$ ($K$) and $1.000000$ ($K^*$). Quadrature convergence (`nq=16,32,64,128`): $R_K[1.1,6] = 1.000379005587063$ and $P_5'[4,6] = -0.733525641501603$ (15-digit stability). Our FF-only $\nu\bar\nu$ errors omit the subleading $|V_{tb}V_{ts}^*|^2$, $\tau_B$, and $C_{L,\nu}^{\rm SM}$ parametric uncertainties included in `2607.03531`.

### 4.2 Analytic Structure-Independent QED Collinear-Log Migration Matrix

Following Bordone–Isidori–Pattori (`1605.07633`) and Isidori–Nabeebaccus–Zwicky (`2007.06956`), for IR-safe $B$-factory $q_0^2$ collinear logs cancel identically ($\delta_{\rm QED} \sim \pm 0.3\%$). For hadron-collider $q^2_{\rm rec}$ with effective mass-loss window $\Delta m_B$, the non-cancelling double-ratio shift $\delta R_K$ (signal bin relative to the $J/\psi K$ normalization channel at $q^2 = 9.59\text{ GeV}^2$) is:

| Effective $\Delta m_B$ | Low $[0.1, 1.1]$ | Central $[1.1, 6.0]$ | High $[14.3, 22.9]$ |
|---|---:|---:|---:|
| 60 MeV | $-0.0149$ | $-0.0100$ | $+0.0138$ |
| 120 MeV | $-0.0164$ | $-0.0114$ | $+0.0180$ |
| 250 MeV | $-0.0197$ | $-0.0144$ | $+0.0271$ |

The sign flip in the high-$q^2$ bin ($+1.4\text{--}2.7\%$) arises because $\epsilon_B = \Delta m_B/(0.5 E_{\ell\ell})$ is smaller at high $q^2$ (making the radiative electron tail cut tighter than at $q^2 = 9.59\text{ GeV}^2$), so the $J/\psi$ normalization channel loses fewer electrons into the radiative tail than high-$q^2$ bins (and additionally no events migrate down from above $(m_B-m_K)^2$); conversely, at low/central $q^2$, `f_loss_in - f_loss_jpsi > 0` before bin migration pulls $\delta R_K$ negative—justifying our inflated `qed_sm_err = 0.020` on high-$q^2$ collider ratios (vs `0.010` central and `0.005` Belle).

### 4.3 Pure LFU-Ratios-Only Fits (18 Measurements, 6 Hadrons)

All 18 measurements (`figures/nc_lfu_18obs_summary.png`) use directly fitted $R_X^{-1}$ where published (`R_KS`, `R_K*+`, `R_phi`×3, `R_pK`, `CMS R_K`) for Gaussian likelihood fidelity. Pure SM gives **$\chi^2/\mathrm{dof} = 14.91/18$ ($p = 0.6682$)**.

| 1D operator ($\Delta C_X^{\mu-e} = C_X^\mu - C_X^e$) | Best fit | 68% CL | 95% CL | $\chi^2_{\min}$ | Pull |
|---|---:|---|---|---:|---:|
| $\Delta C_9^{\mu-e}$ | $-0.064$ | $[-0.213,\,+0.078]$ | $[-0.369,\,+0.219]$ | 14.71 | $0.44\sigma$ |
| $\Delta C_{10}^{\mu-e}$ | $+0.056$ | $[-0.054,\,+0.167]$ | $[-0.164,\,+0.283]$ | 14.66 | $0.50\sigma$ |
| $\Delta C_9^{\mu-e} = -\Delta C_{10}^{\mu-e}$ | $-0.030$ | $[-0.091,\,+0.028]$ | $[-0.157,\,+0.095]$ | 14.68 | $0.48\sigma$ |
| $\Delta C_9^{\prime\,\mu-e}$ | $-0.075$ | $[-0.222,\,+0.070]$ | $[-0.375,\,+0.216]$ | 14.65 | $0.51\sigma$ |
| $\Delta C_{10}^{\prime\,\mu-e}$ | $+0.056$ | $[-0.064,\,+0.178]$ | $[-0.187,\,+0.306]$ | 14.70 | $0.46\sigma$ |

2D $(\Delta C_9^{\mu-e}, \Delta C_{10}^{\mu-e})$ gives $\chi^2 = 14.60/16$ ($\Delta\chi^2 = 0.31$).

**Pure LFU sensitivity & charm-loop $\times$ LFUV cross-term (`figures/nc_eft_and_nonlocal.png`, left panel):**

| Variant | $n$ | $\chi^2_{\rm SM}$ | $\Delta C_9^{\mu-e}$ | 95% CL | Width vs baseline |
|---|---:|---:|---:|---|---:|
| Baseline (`LCSR+DM`, QED×1) | 18 | 14.91 | $-0.064$ | $[-0.367,\,+0.217]$ | 0.584 (ref) |
| LQCD-only DM FFs | 18 | 14.97 | $-0.071$ | $[-0.371,\,+0.210]$ | $-0.5\%$ |
| No QED error | 18 | 15.02 | $-0.065$ | $[-0.363,\,+0.213]$ | $-1.4\%$ |
| QED error ×3 | 18 | 14.21 | $-0.062$ | $[-0.402,\,+0.247]$ | $+11.1\%$ |
| Meson-only (drop $R_{pK}$) | 17 | 14.06 | $-0.049$ | $[-0.352,\,+0.232]$ | $0.0\%$ |
| **Drop high-$q^2$ (5 bins)** | 13 | 13.01 | **$-0.190$** | **$[-0.544,\,+0.132]$** | **$+15.8\%$** |
| Drop $R_\phi$ (3 bins) | 15 | 9.66 | $-0.075$ | $[-0.388,\,+0.214]$ | $+3.1\%$ |
| Drop Belle (5 bins) | 13 | 13.02 | $-0.086$ | $[-0.401,\,+0.206]$ | $+3.9\%$ |
| Drop LHCb (12 bins) | 6 | 2.22 | $+0.231$ | $[-1.262,\,+1.415]$ | $4.6\times$ |
| **Non-local $C_9^U = -1.0$** | 18 | 14.86 | $-0.066$ | **$[-0.428,\,+0.249]$** | **$+15.9\%$** |
| **Non-local $C_9^U = -1.5$** | 18 | 14.84 | $-0.072$ | **$[-0.501,\,+0.284]$** | **$+34.4\%$** |
| Non-local $C_9^U = +1.0$ | 18 | 14.98 | $-0.069$ | $[-0.355,\,+0.205]$ | $-4.1\%$ |

*Crucial physical result:* Even though $R_X \equiv 1$ in the exact universal limit, a negative universal charm-loop shift $C_9^U = -1.5$ reduces the denominator $|C_9^{\rm SM} + C_9^U|^2 + |C_{10}^{\rm SM}|^2$, inflating the allowed $\Delta C_9^{\mu-e}$ 95% interval by **$+34.4\%$**!

### 4.4 Joint Global Fits: Model-Dependent (`MD`) vs Data-Driven (`DD`)

Combining all 18 LFU ratios + $\mathcal{B}(B_s\to\mu^+\mu^-) = (3.38\pm 0.29)\times 10^{-9}$ (LHCb `2108.09283`, CMS `2212.10311`, ATLAS `1812.03017` cited in `2212.10311`; SM $3.66(14)\times 10^{-9}$) + LHCb `1403.8044` $B^+\to K^+\mu\mu$ (13 bins) + LHCb `2105.14007` $B_s\to\phi\mu\mu$ (6 bins) + LHCb `2003.04831` $B^0\to K^{*0}\mu\mu$ angular observables ($F_L, A_{\rm FB}, S_3, S_4, P_5', S_7$ × 6 bins = 36, omitting $S_5$ to avoid double counting $P_5'$) gives 74 observables (85 when adding CMS `2401.07090` $B^+\to K^+\mu\mu$, 11 bins). In `DD`, we add 6 real constant-$q^2$ non-local nuisance parameters ($\mathrm{Re},\mathrm{Im}\,d_{\perp,\parallel,0}$, with $d_0^{\rm Re}$ also shifting $B^+\to K^+\mu\mu$) and inflated non-local theory errors (10–12% BR, 8% angular).

| Fit | $n_{\rm obs}$ | $\chi^2_{\rm SM}$ | $\chi^2_{\rm bf}$ ($p_{\rm bf}$) | $\Delta C_9^U$ | $\Delta C_9^{\mu-e}$ [prof 68%] | $\Delta C_{10}^{\mu-e}$ [prof 68%] | $\Delta\chi^2_{\rm LFUV}$ (2 dof) |
|---|---:|---:|---:|---:|---|---|---:|
| `LFU + Bsmumu` (LCSR)* | 19 | 15.65 | 14.44 (0.492) | $+3.00$ (edge) | $+0.85$ (cond 0.15) | $+1.33$ (cond 0.16) | 0.37 ($0.22\sigma$) |
| **`MD` LQCD+LCSR DM** | 74 | 248.88 | 100.04 (**0.0107**) | **$-1.006$** $[-1.612,-0.424]$ | $+0.078$ $[-0.490,+0.671]$ | $+0.085$ $[-0.290,+0.380]$ | **0.21 ($0.13\sigma$)** |
| **`MD` LQCD-only DM** | 74 | 184.02 | 81.65 (0.161) | **$-0.823$** $[-1.546,-0.126]$ | $+0.077$ $[-0.591,+0.772]$ | $+0.094$ $[-0.403,+0.468]$ | **0.24 ($0.14\sigma$)** |
| `MD` LCSR + CMS 2024 | 85 | 316.99 | 132.30 (**0.0003**) | $-0.969$ $[-1.591,-0.369]$ | $+0.087$ $[-0.497,+0.695]$ | $+0.091$ $[-0.295,+0.395]$ | 0.22 ($0.13\sigma$) |
| `DD` free $C_9^U$ (LCSR)* | 74 | 121.93 | 58.87 (0.658) | $-0.90$ | $-0.02$ (cond 0.10) | $+0.03$ (cond 0.07) | 0.18 ($0.11\sigma$) |
| **`DD` $C_9^U=0$ (LCSR)** | 74 | 121.93 | **58.87 (0.690)** | 0 (fixed) | **$-0.015$** $[-0.545,+0.549]$ | $+0.031$ $[-0.352,+0.344]$ | **0.18 ($0.11\sigma$)** |
| **`DD` $C_9^U=0$ (LQCD)** | 74 | 94.17 | **51.03 (0.897)** | 0 (fixed) | **$-0.067$** $[-0.692,+0.613]$ | $+0.003$ $[-0.466,+0.374]$ | **0.22 ($0.13\sigma$)** |

*\*Note exact flat symmetry after propagating `d9_had = x[8]` into `lfu_cache` for $K$ modes as well as `bk_cache`: `DD` with free $C_9^U$ and `DD` with $C_9^U=0$ achieve identical $\chi^2_{\rm bf} = 58.87$, $\Delta C_9^{\mu-e} = -0.015$, $\Delta C_{10}^{\mu-e} = +0.031$, $\mathrm{Im}(d_\perp, d_\parallel, d_0) = (-0.262, +0.077, -0.236)$, and identical sums $C_9^U + \mathrm{Re}\,d_{\perp,\parallel,0} = (-0.963, -1.285, -0.753)$ (fixing $C_9^U=0$ removes only the trivial shift gauge). Without angular/BR data (`LFU+Bsmumu`), $C_9^{\rm eff}\to -C_9^{\rm eff}$ slips toward box edges.*

**Why true profiled intervals ($\pm 0.58$) are much wider than conditional errors ($\pm 0.08$):** In the 4WC fit, $b\to s\mu\mu$ and $B_s\to\mu\mu$ pin $(C_9^\mu, C_{10}^\mu)$, while $(C_9^e, C_{10}^e)$ remain free to slide together along the $|C_9^e|^2 + |C_{10}^e|^2 \approx \text{const}$ circle left nearly invariant by integrated $R_K, R_{K^*}$ rates! Direct diagnostic: fixing $\Delta C_9^{\mu-e} = -0.60$ lets $(C_9^U, C_{10}^U, \Delta C_{10}^{\mu-e})$ relax to $(-0.326, +0.604, -0.361)$ at only $\Delta\chi^2 = 1.431$. Breaking this degeneracy requires precision $b\to s e^+ e^-$ angular observables (not just LFU ratios). Similarly, in `MD_LQCD_only_DM`, the profiled 95% interval for $\Delta C_9^U$ reaches $[-2.305, +0.558]$, showing that zero is excluded at 95% only when LCSR inputs are added or LFUV is set to zero (`[-2.250, +0.151]` even with LCSR when profiling!).

**Direct comparison to Ciuchini et al. (`2607.03531`, Tables `tab:4WC_PMD` & `tab:4WC_FDD`, sign flip $C_{9,-} = -\Delta C_9^{\mu-e}$):**
- `MD` LQCD+LCSR: `2607.03531` (pre-April-2026 LFU subset, omitting `2604.08631`, `2505.03483`, `2410.13748`, `2401.07090`, `1912.08139`) found $C_{9,\mu}^{\rm NP}\in[-1.21,-0.95]$ and $C_{9,e}^{\rm NP}\in[-1.67,-1.04]$ (68% HPDI), corresponding to $\Delta C_9^{\mu-e} \approx +0.27 \pm 0.33$. Our post-April-2026 fit confirms $\Delta C_9^U = -1.01$ and moves $\Delta C_9^{\mu-e}$ to $+0.08$ (`MD`) / $-0.02$ (`DD`).
- `DD` LQCD+LCSR: `2607.03531` found $\Delta C_9^{\mu-e} = -C_{9,-}^{\rm NP} \in [-0.01, +0.57]$ (68%); our `DD_C9U0` yields **$[-0.55, +0.55]$** (95% $[-1.08, +1.18]$) centered squarely on zero ($-0.015$), with best-fit hadronic shifts $\mathrm{Re}(d_\perp, d_\parallel, d_0) = (-0.963, -1.285, -0.753)$ and $\mathrm{Im}(d_\perp, d_\parallel, d_0) = (-0.262, +0.077, -0.236)$ (absorbing the $S_7$ strong-phase hint noted in `2603.27753` and `2607.03531`!).

*(Note on `2512.18053` and `prof 95%` edges: LHCb's 8.4 fb$^{-1}$ $B^0\to K^{*0}\mu\mu$ angular HEPData table is gated behind Cloudflare and was not bypassed; we use exact published `2003.04831` tables and note `2512.18053` reports consistent anomalies including $S_7$. Two `LQCD`-only `dC10_mue` 95% lower edges extend below the profile grid boundary $-1.0$ due to the circle degeneracy and are drawn as open left arrows in Fig. 4b.)*

---

## 5. Cross-Sector SMEFT Bridge ($b\to c\tau\bar\nu$, $b\to s\ell^+\ell^-$, $b\to s\nu\bar\nu$)

Matching the Warsaw-basis operators $\mathcal{L} \supset \frac{C_{lq}^{(3)}}{\Lambda^2}(\bar Q\gamma_\mu\tau^A Q)(\bar L_3\gamma^\mu\tau^A L_3) + \frac{C_{lq}^{(1)}}{\Lambda^2}(\bar Q\gamma_\mu Q)(\bar L_3\gamma^\mu L_3)$ onto $\mathcal{H}_{\rm eff}^{b\to c\tau\nu} = \frac{2}{v^2}V_{cb}(1+C_{V_L})(\bar c_L\gamma_\mu b_L)(\bar\tau_L\gamma^\mu\nu_{\tau L})$ and $\mathcal{H}_{\rm eff}^{b\to s\nu\bar\nu} = -\frac{4G_F}{\sqrt{2}}V_{tb}V_{ts}^*\frac{\alpha_0}{4\pi}C_{L,\nu}(\bar s\gamma_\mu P_L b)(\bar\nu\gamma^\mu(1-\gamma_5)\nu)$ (`2607.03531`, `eq:Heff_b2snunu`) gives:
$$C_{V_L} = -\frac{v^2}{\Lambda^2}\frac{C_{lq}^{(3)[cb33]}}{V_{cb}}, \qquad \Delta C_L^{\nu_\tau} = +\frac{\pi}{\alpha_0}\frac{v^2}{\Lambda^2}\frac{C_{lq}^{(1)[2333]} - C_{lq}^{(3)[2333]}}{V_{tb}V_{ts}^*}.$$
Under MFV/$U(2)_q$ alignment ($C^{[2333]} = \xi V_{ts}^* C^{[3333]}$, $C^{[cb33]} = V_{cb} C^{[3333]}$, $V_{tb}\approx 1$) with $C_{lq}^{(1)}=0$:
$$\Delta C_L^{\nu_\tau} = +\xi\,\frac{\pi}{\alpha_0}\,C_{V_L} = +430.5\,\xi\,C_{V_L}, \qquad R(K\nu\bar\nu) = R(K^{*0}\nu\bar\nu) = \frac{2}{3} + \frac{1}{3}\left|1 + \frac{\Delta C_L^{\nu_\tau}}{C_{L,\nu}^{\rm SM}}\right|^2.$$
- Belle II (`2311.14647`): $\mathcal{B}(B^+\to K^+\nu\bar\nu) = (2.3\pm 0.7)\times 10^{-5}$, i.e., $R(K\nu\bar\nu) = 5.82 \pm 1.78$ ($2.72\sigma$ above `2607.03531` SM $3.95(14)\times 10^{-6}$).
- Belle (`1706.03813`, cited in `2607.03531`, `eq:exp_b2sstar_nunu`): $\mathcal{B}(B^0\to K^{*0}\nu\bar\nu) < 1.8\times 10^{-5}$ (90% CL), i.e., **$R(K^{*0}\nu\bar\nu) < 2.02$** vs SM $8.9(7)\times 10^{-6}$.
- At $C_{V_L} = +0.0627$ ($\Delta C_L^{\nu_\tau} = +27.0$, destructive vs $C_{L,\nu}^{\rm SM} = -6.32$): **$R(K\nu\bar\nu) = R(K^{*0}\nu\bar\nu) = 4.23$** ($\xi=+1$; $9.93$ for $\xi=-1$). At $C_{V_L} = +0.0500$: **$2.60$** ($\xi=+1$). Thus pure left-handed $\mathcal{O}_{lq}^{(3)}$ without right-handed currents is excluded by $B^0\to K^{*0}\nu\bar\nu$ unless $C_{lq}^{(1)} \approx +C_{lq}^{(3)}$ (as realized by the $U_1 \sim (\mathbf{3},\mathbf{1},2/3)$ vector leptoquark), which cancels tree-level $b\to s\nu\bar\nu$ while generating large $b\to s\tau^+\tau^-$—consistent with the comprehensive dimension-6 SMEFT correlation analysis of Baltà, Crivellin, Matias, and Novoa-Brunet (`2609.40072`).

---

## 6. Comparison to Closest Prior Work

| Prior work | Scope | How this work compares / adds |
|---|---|---|
| `2611.15869` (Prim & Robinson, Nov 2026) | Annual Review of CC & NC LFU (`R(D)=0.358(24), R(D*)=0.278(10), 3.4σ`) | Reproduces status quantitatively; adds unified 7×4 FF×dataset matrix, $f_{\rm corr}$ sweep, HPQCD-2025 $R(J/\psi)$ NP formula, QED table, and 18-mode NC global fit |
| `2612.02076` (Serao et al., Dec 2026) | Statistical audit of BaBar SL prelim tag ($Q_{\rm tag}=18.00/2$) & 2D $C_{V_L}$ | Matches nominal/augmented GLS to $\le 0.004$; extends to full 5D/complex/LQ WET, 7 FF sets, QED, HPQCD-2025 $R(J/\psi)$, and full NC sector |
| `2610.19917` (De Fazio et al., Oct 2026) | Workshop report incl. Valli's qualitative claim CC anomaly "largely faded" | Pinpoints exact drivers behind that view (DM/HQE25 LQCD + dropping BaBar + correlation choices) |
| `2610.17289` (Hu, Ye, Roberts, Yao, Oct 2026) | Continuum Schwinger function SM FFs: $\{R(D), R(D^*)\}=\{0.290(11), 0.267(5)\}$ ($2.8\sigma$ vs exp avg), $\{R(D_s), R(D_s^*)\}=\{0.283(11), 0.251(5)\}$ | Independent non-lattice SM benchmark sitting between `HQE_2025_LQCD` and `FLAG_2024_2p1p1_mixed`, consistent with our $1.8\text{--}3.0\sigma$ tension band |
| `2609.40072` (Baltà, Crivellin, Matias, Novoa-Brunet, Sep 2026) | Full dim-6 SMEFT correlation of $b\to s\tau^+\tau^-$, $R(D^{(*)})$, and $B\to K^{(*)}\nu\bar\nu$ | Complements our analytical MFV/$U(2)_q$ $\mathcal{O}_{lq}^{(1,3)}$ bridge showing why $C_{lq}^{(1)}\approx +C_{lq}^{(3)}$ is required by $B^0\to K^{*0}\nu\bar\nu < 1.8\times 10^{-5}$ |
| `2607.03531` (Ciuchini et al., Jul 2026) | DM $b\to s\ell\ell$ & $\nu\bar\nu$ global fit (no `2604.08631`, `2505.03483`, `2410.13748`, `2401.07090`, `1912.08139`) | Reuses App. B BGL posteriors (verified against Table 1); adds all 5 missing LFU analyses, collinear-log QED matrix, charm-loop×LFUV cross-term, and profiled $(C_9^e, C_{10}^e)$ circle degeneracy |
| `2405.06062` (Iguro et al., 2024) | CC NP master formulas (`R(J/psi)` $c_T=14.7$, NRQCD) | Updates $B_c\to J/\psi$ directly from HPQCD 2025 lattice tensor FFs: $c_T = 16.49\pm 0.46$ ($+12.2\%$), $c_{V_R T} = +6.84\pm 0.10$ ($+4.1\%$) |
| `2503.15090` (HPQCD 2025) | Direct LQCD SM+tensor $B_c\to J/\psi$ FFs | Matches all 5 SM observables; derives full NP master-formula coefficients with 2000-draw MC covariance |

---

## 7. Explicit Scope Limits, Open Items, and Weakest Step

- **Weakest steps:** (1) In the CC GLS fit, cross-experiment FF/$D^{**}$ systematic correlations are modeled by a single uniform fraction $f_{\rm corr}=0.05$ rather than reconstructed per-source nuisance blocks from unpublished experimental likelihoods (mitigated by scanning $f_{\rm corr}\in[0,0.70]$). (2) In the NC `DD` fit, non-local charm loops are modeled by 6 constant-$q^2$ parameters $(d_\perp, d_\parallel, d_0)$ shared across $B\to K^*$ and $B_s\to\phi$ (with $\mathrm{Re}\,d_0$ shifting $B^+\to K^+$), rather than per-channel $z$-expanded dispersion-relation correlators $h_\lambda(q^2)$ matched to LCSR at $Q^2 = -2\text{ GeV}^2$. (3) `R(X_{tau/ell})` and `R(Lambda_c)` use literature scaling expressions rather than newly derived HQE/lattice tensor covariance propagation. (4) `2512.18053` (LHCb 8.4 fb$^{-1}$ $B^0\to K^{*0}\mu\mu$ angular HEPData) and Zenodo archives (`19102822`, `24818702`) were access-gated (403/Cloudflare) and were **not** bypassed; `2003.04831` was used instead.
- **What remains genuinely open:** (i) Unambiguous experimental resolution of the CC $R(D)/R(D^*)$ excess (finalizing the BaBar SL tag discrepancy, full Belle II dataset, LHCb Run 3, $q^2$-binned and $P_\tau(D^*)/F_L(D^*)$ measurements, and $D^{**}$ lineshapes); (ii) full non-perturbative lattice QCD+QED radiative corrections for both $b\to c\ell\nu$ and $b\to s\ell^+\ell^-$ (beyond soft-photon/collinear-log approximations); (iii) first-principles lattice calculations of non-local $b\to s c\bar c$ correlators to disentangle $\Delta C_9^U \approx -1$ from charming penguins; (iv) precision $b\to s e^+e^-$ angular observables to break the $(C_9^e, C_{10}^e)$ circle degeneracy; and (v) experimental measurement of $B\to K^{*0}\nu\bar\nu$ and $B\to K^{(*)}\tau^+\tau^-$.

---

## 8. Primary Sources Opened and Cited

All arXiv e-prints/abstracts opened directly during this analysis (no unread citations; `ATLAS 1812.03017` and `Belle 1706.03813` quoted strictly via `2212.10311` and `2607.03531`):
- Reviews & 2026 syntheses: `2211.11084` (Snowmass), `2611.15869` (Prim & Robinson), `2612.02076` (Serao et al.), `2610.19917` (De Fazio et al., incl. Valli), `2610.13165` (LHCb BEAUTY 2026), `2610.16617` (Belle/Belle II BEACH 2026), `2612.28213` ($b\to d/s$ $Z'$), `2609.40072` (Baltà et al., abs), `2610.17289` (Hu et al., abs), HFLAV Release 2026.2 (`hflav.web.cern.ch`).
- Theory, FFs, QED, EFT: `1309.0301` (Sakaki et al.), `1605.07633` (Bordone–Isidori–Pattori), `1803.05881` (de Boer–Kitahara–Nisandzic), `2007.06956` (Isidori–Nabeebaccus–Zwicky), `2206.11281` (BLPRXP), `2310.03680` (DM $B\to D^{(*)}$), `2405.06062` (Iguro–Kitahara–Watanabe), `2503.15090` (HPQCD 2025 $B_c\to J/\psi$), `2507.03569` (HQE 2025), `2603.27753` (Altmannshofer et al.), `2607.03531` (Ciuchini et al. DM $b\to s\ell\ell$/$\nu\bar\nu$).
- CC experiments: `1205.5442`/`1303.0571` (BaBar), `1507.03233`, `1709.00129`, `1903.03102`, `1910.05864` (Belle), `1708.08856`, `1711.05623`, `2201.03497`, `2302.02886`, `2305.01463`, `2311.05224`, `2406.03387`, `2501.14943`, `2606.10018` (LHCb), `2301.08266`, `2311.07248`, `2504.11220`, `2609.21947` (Belle II), `2510.21559` (CMS).
- NC experiments: `1403.8044`, `1912.08139`, `2003.04831`, `2105.14007`, `2108.09283`, `2110.09501`, `2212.09152`, `2410.13748`, `2505.03483`, `2512.18053`, `2604.08631` (LHCb), `1904.02440`, `1908.01848` (Belle), `2311.14647` (Belle II), `2212.10311`, `2401.07090` (CMS).
