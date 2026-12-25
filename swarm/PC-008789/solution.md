# Independent Reanalysis, Apples-to-Apples N$^3$LO+HQE Benchmark, and Finite-Volume/Smearing Analysis for Inclusive $\bar B_s \to X_{\bar s c}\ell\bar\nu$ (`PC-008789`)

**Verdict:** `partial` (full controlled few-percent lattice QCD test still requires new GPU ensembles at $a < 0.05\text{ fm}$, multiple spatial volumes $L$ with data-driven $L\to\infty$ before $\sigma\to 0$, published full covariance matrices across $M_I$, and heavier $M_I > 4.33\text{ GeV}$).

## 1. Summary of Contributions
Because no raw Euclidean four-point correlators for $\bar B_s \to X_{\bar s c}\ell\bar\nu$ are publicly available through December 2026 (only $D_s$ bootstrap samples exist at Bonndata `doi:10.60507/FK2/VQFYKW`), this work performs four reproducible, checkable analyses on the state-of-the-art physical-point ETMC determination (`arXiv:2607.01116`, De Santis et al., July 2026, $\Gamma(B_s \to X_{\bar s c}\ell\bar\nu)/|V_{cb}|^2 = 2.47(13)(10)[17] \times 10^{-11}\text{ GeV}$), which **never** compared $\Gamma_{\text{latt}}/|V_{cb}|^2$ directly against the HQE prediction $\Gamma_{\text{HQE}}(B_s)/|V_{cb}|^2$:

1. **Exact vector-PDF data extraction & continuum cross-check** (`extract_etmc_2607.py`): extracts the 6-mass `CSI/SCI/SIC` continuum-extrapolated $\hat\Gamma(x)$ points, final comparison values, and 3-spacing `SICcont` points directly from the vector PDF content streams of `arXiv:2607.01116` (tick residuals $4.9\times 10^{-5}\text{ GeV}$ in $M_I$ and $4.0\times 10^{-6}$ in $\hat\Gamma$; independent linear-$a^2$ WLS matches `compareanalysisorders.pdf` to $\le 6\times 10^{-6}$).
2. **Apples-to-apples N$^3$LO+HQE+$\mathrm{SU}(3)_F$ benchmark & QED/EW mismatch fix** (`hqe_bs_prediction.py`): identifies a **$+0.853\%$ QED/EW normalization mismatch** between ETMC `arXiv:2607.01116` ($S_{\mathrm{EW}} = 1.023$, citing `arXiv:2309.02849` Eq. `eq:GammaOverGammaLO`: $1 + 1.43\% - 0.44\% + 1.32\% = 1.0231$) and the Sirlin-only factor $A_{\mathrm{ew}} = 1.01435$ used in `kolya` (`arXiv:2409.15007`), `BCG21` (`arXiv:2107.00604`), `FG23` (`arXiv:2310.20324`), and `Unified26` (`arXiv:2609.28752`). Computes updated $\Gamma_{\mathrm{HQE}}(B_s \to X_{\bar s c}\ell\bar\nu)/|V_{cb}|^2$ in the matched $S_{\mathrm{EW}}=1.023$ convention with full `kolya` N$^3$LO partonic + $\mathcal{O}(\alpha_s/m_b^{2,3})$ power corrections and updated $\mathrm{SU}(3)_F$ breaking following `arXiv:2203.13107`, finding agreement with ETMC `arXiv:2607.01116` at $+0.10\sigma$ (`BCG21`), $-0.02\sigma$ (`FG23`), and $-0.54\sigma$ (`Unified26`).
3. **No-experimental-HQE interpolation & cutoff-sensitivity stress test** (`reanalyze_interpolation.py`): reanalyzes the extracted ETMC data using **only** static-limit-exact perturbative/HQET constraints (zero fitted experimental $B$-meson moments). Tests OS, $\overline{\mathrm{MS}}$, and kinetic schemes in both Padé and Gaussian-process (GP) extrapolations, tests the exact static-limit HQET mass map, runs leave-heaviest-out (LHO) out-of-sample checks, swaps RBF for Matérn-$5/2,3/2,1/2$ kernels, sweeps the unpublished inter-mass correlation $\rho \in [0, 0.9]$, and quantifies $\mathcal{O}((a M_I)^4)$ discretization sensitivity at $M_I = 4.333\text{ GeV}$.
4. **Exact unequal-mass smeared finite-volume boundary analysis** (`fv_smearing_bs.py`): generalizes the Bresciani–Bruno–Hansen smeared finite-volume formalism (`arXiv:2606.14349`) to unequal-mass $S$-wave $D K$ ($M_{\text{th}}^{\text{iso}} = 2.36289\text{ GeV}$; $D_s\pi$ is forbidden in isoQCD), Lorentz-boosted recoil frames ($\sigma_{\text{cm}} = \gamma_{\text{boost}}\sigma_{\text{lab}}$ since $dW/d\omega_0 = \omega_0/W = \gamma_{\text{boost}} > 1$), flavour-twisted BCs, and ETMC's exact sigmoid and error-function ($s=2.5$) kernels. Verified against direct 3D discrete periodic-box sums to $5\times 10^{-7}$ (sigmoid) and $8\times 10^{-10}$ (erf) relative accuracy, plus a direct boosted-frame 3D box check quantifying Rummukainen–Gottlieb $L_\parallel = \gamma L$ anisotropy. Shows sigmoid poles at $W_{\max} \pm i\pi\sigma_{\text{cm}}$ give only $m_{\text{env}} L \simeq 0.73\text{--}1.90$ at $\sigma_{\text{lab}} = 20\text{ MeV}$ across ETMC's `B48/B64/C80/D96/B96` boxes — **not** deeply exponentially suppressed — while `erf` suppresses FV by roughly $5\times\text{--}48\times$ relative to sigmoid across `B48–C80` at $\sigma_{\text{lab}} = 200\text{ MeV}$.

## 2. Reproduction Commands (1 Core Each)
Default Python: `<path> (`numpy`, `scipy`). Scripts `hqe_bs_prediction.py` and `reanalyze_interpolation.py` additionally require `kolya-1.0.6` and `rundec-0.7`, installed in `.tmp/venv_lat_incl/`.
```bash
ENV="OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1"

# 1) Extract ETMC 2607.01116 vector PDF data (requires unpacked 2607.01116 source dir)
eval $ENV <path> \
  submission/PC-008789/extract_etmc_2607.py .tmp/lat-incl/papers/2607.01116 \
  submission/PC-008789/data/etmc_2607_extracted.json

# 2) FSS 2021 check, QED/EW matching, and N3LO+HQE+SU(3)_F B_s prediction (~1 s)
eval $ENV .tmp/venv_lat_incl/bin/python3 \
  submission/PC-008789/hqe_bs_prediction.py \
  submission/PC-008789/data/hqe_bs_prediction.json

# 3) No-experimental-HQE interpolation & cutoff stress tests (~14 s)
eval $ENV .tmp/venv_lat_incl/bin/python3 \
  submission/PC-008789/reanalyze_interpolation.py \
  submission/PC-008789/data/etmc_2607_extracted.json \
  submission/PC-008789/data/reanalysis_results.json

# 4) Exact unequal-mass DK FV & smearing-kernel boundary analysis (~5 s)
eval $ENV <path> \
  submission/PC-008789/fv_smearing_bs.py \
  submission/PC-008789/data/fv_smearing_bs.json
```

## 3. Extracted ETMC `arXiv:2607.01116` Data (`data/etmc_2607_extracted.json`)
`arXiv:2607.01116` simulates 3 completed $N_f=2+1+1$ twisted-mass ensembles (`B64`: $a=0.07948(11)\text{ fm}, L=5.09\text{ fm}$; `C80`: $a=0.06819(14)\text{ fm}, L=5.46\text{ fm}$; `D96`: $a=0.056850(90)\text{ fm}, L=5.46\text{ fm}$), with `E112` ($0.04892(11)\text{ fm}, 5.48\text{ fm}$) ongoing and `B48` ($3.82\text{ fm}$), `B96` ($7.63\text{ fm}$) planned. It fixes $r_{IF} = M_F/M_I = M_{D_s}/M_{\bar B_s} = 0.36676(1)$ and defines $\bar\Gamma(1) = M_{B_s}^5 G_F^2 S_{\mathrm{EW}}/(48\pi^4) = 1.325378\times 10^{-10}\text{ GeV}$ ($S_{\mathrm{EW}} = 1.023$, $M_{B_s}=5.36692\text{ GeV}$, $G_F=1.1663788\times 10^{-5}\text{ GeV}^{-2}$). The static limit is $\hat\Gamma(0) = (\pi/4) X_0(0.36676) = 0.2973618$ (paper Eq. 22: $0.29737(2)$).

**Extracted $\hat\Gamma(x = M_{B_s}/M_I)$ from `compareanalysisorders.pdf`:**

| $M_I$ (GeV) | $M_F$ (GeV) | $x = M_{B_s}/M_I$ | `CSI` | `SCI` | `SIC` |
|---:|---:|---:|---:|---:|---:|
| 1.9674(12) | 0.72216(58) | 2.7279 | 0.09026(315) | 0.08952(385) | 0.08824(373) |
| 2.2790(22) | 0.83545(63) | 2.3549 | 0.10855(380) | 0.10853(403) | 0.10834(530) |
| 2.6570(34) | 0.97457(65) | 2.0199 | 0.12416(542) | 0.12429(556) | 0.12320(560) |
| 3.1170(49) | 1.14308(68) | 1.7218 | 0.13504(714) | 0.13662(691) | 0.13665(667) |
| 3.6713(74) | 1.34744(74) | 1.4619 | 0.15383(962) | 0.15643(988) | 0.15759(1043) |
| 4.3330(120) | 1.59540(120) | 1.2386 | 0.17109(2349) | 0.17635(2216) | 0.19135(2005) |

**3-spacing `SICcont` cross-check (`linear a^2` WLS vs `compareanalysisorders.pdf`):**

| Index ($M_I$) | `D96` | `C80` | `B64` | WLS $y_0$ (err) | `compare` $y_0$ (err) | $\Delta y_0$ | $\chi^2/\text{dof}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `n0` (1.9674) | 0.08945(182) | 0.08845(165) | 0.09005(184) | 0.08823(408) | 0.08824(373) | $-0.000006$ | 0.369/1 |
| `n3` (3.1170) | 0.13399(298) | 0.13758(291) | 0.13276(334) | 0.13665(692) | 0.13665(667) | $-0.000002$ | 1.290/1 |
| `n5` (4.3330) | 0.18512(747) | 0.17502(777) | 0.18907(2076) | 0.19134(2408) | 0.19135(2005) | $-0.000002$ | 0.846/1 |

(Note: WLS uncertainties are slightly larger by 4–20% because `compareanalysisorders.pdf` uses the bootstrap/AIC fit including `a_fm` errors or slightly narrower error extraction from ETMC's continuum fit.) From `final_comparison.pdf`: combined band $\hat\Gamma(1) = 0.18658 \pm 0.01263$ (paper quotes $0.187(10)(8)[13]$); fit $n=3, \mu=M_I/2$: `CSI` $0.18146(1294)$, `SCI` $0.18463(1172)$, `SIC` $0.18799(994)$; GP $n=3$ NLL-opt: `CSI` $0.18440(1110)$, `SCI` $0.18740(1100)$, `SIC` $0.19330(1110)$.

## 4. Apples-to-Apples N$^3$LO+HQE+$\mathrm{SU}(3)_F$ Prediction (`data/hqe_bs_prediction.json`)
### 4.1 Perturbative & QED/EW Verification
- **Fael–Schönwald–Steinhauser 2021 (`arXiv:2011.13654`) cross-check via `kolya`:** $X_3(\rho=0.28) = -68.3704$ ($C_F X_3 = -91.1605$; paper: $-68.4 \pm 0.3$, $C_F X_3 = -91.2$); on-shell $r=1.3/4.7$: $(Y_1, Y_2, Y_3) = (-1.719, -13.11, -162.8)$ vs Table I $(-1.72, -13.09, -163.3)$; kinetic+$\overline{\mathrm{MS}}(2\text{ GeV})$: $0.648\times(1 - 0.0867 - 0.0178 - 0.0004) = 0.5801$ vs paper $0.580$.
- **QED/EW mismatch identified:** ETMC `arXiv:2607.01116` multiplies $\bar\Gamma$ by $S_{\mathrm{EW}} = 1.023$ from Bigi et al. `arXiv:2309.02849` Eq. `eq:GammaOverGammaLO` ($1 + 1.43\%\text{ [Sirlin log]} - 0.44\% + 1.32\% = 1.0231$). By contrast, `kolya` (`arXiv:2409.15007`, whose literal default argument is `Aew=1.014`, $+0.888\%$ vs $1.023$), `BCG21` (`arXiv:2107.00604`), `FG23` (`arXiv:2310.20324`), and `Unified26` (`arXiv:2609.28752`, appendix Eq. for $X$) normalize with Sirlin-only $A_{\mathrm{ew}} = 1.01435$. The ratio $1.023 / 1.01435 = 1.00853$ is a **$+0.853\%$ systematic shift** that must be matched before taking pulls.

### 4.2 Updated $\mathrm{SU}(3)_F$ Breaking & Direct Comparison vs ETMC `2607.01116`
Following Bordone & Gambino `arXiv:2203.13107` (who build on Bigi–Mannel–Uraltsev [2011] cited therein), we propagate full `kolya` `NLOpw=True` derivatives ($\mathcal{O}(\alpha_s/m_b^{2,3})$ Wilson coefficients) normalized to the full $X_B$ denominator (rather than $X_0$) with 50,000 MC draws using $\Delta\mu_\pi^2 = 0.10(10)\text{ GeV}^2$, $\mu_G^2(B_s)/\mu_G^2(B) = 1.14(10)$, $\rho_D^3(B_s)/\rho_D^3(B) = \frac{1}{2}(\text{VSA} + 1.30) = 1.393(150)$ (with $\text{VSA} = (f_{B_s}/f_B)^2 M_{B_s}/M_B = 1.4859$ at $f_{B_s}/f_B = 1.209(5)$, cf. `arXiv:2203.13107` which used $1.206(23) \to 1.48(6)$, a $<0.02\%$ difference in $\Gamma_{B_s}/\Gamma_B$), $\delta\rho_{LS}^3 = 0 \pm 30\%$, and $\pm 0.5\%$ residual for $1/m_b^{4,5}$ $\mathrm{SU}(3)_F$ breaking.

| HQE Fit | $m_b^{\text{kin}}$ / $\bar m_c$ (GeV) | $\Gamma_B/|V_{cb}|^2$ ($S_{\text{EW}}=1.023$) | $\delta_{\mathrm{SU}(3)_F}$ (%) | $\Gamma_{B_s}/|V_{cb}|^2$ ($S_{\text{EW}}=1.023$) | Rel. th. err | Pull vs ETMC `2.47(17)` (matched / Sirlin) | $|V_{cb}|$ repro / pub ($\times 10^{-3}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `BCG21` (`2107.00604`) | 4.573 / 1.092 | $2.5135\times 10^{-11}$ | $-2.47 \pm 1.00$ | $2.4515\times 10^{-11}$ | 2.22% | $+0.10\sigma$ / $+0.22\sigma$ | 42.25 / 42.16 |
| `FG23` (`2310.20324`) | 4.573 / 1.090 | $2.5323\times 10^{-11}$ | $-2.34 \pm 0.94$ | $2.4730\times 10^{-11}$ | 2.04% | $-0.02\sigma$ / $+0.10\sigma$ | 42.03 / 41.97 |
| `Unified26` (`2609.28752`) | 4.5054 / 1.1301* | $2.5988\times 10^{-11}$ | $-1.31 \pm 0.73$ | $2.5647\times 10^{-11}$ | 1.67% | $-0.54\sigma$ / $-0.42\sigma$ | 42.03 / 42.32† |

\*Evaluated at `Unified26`'s scales $\mu_{\text{kin}}=1.216, \mu_c=1.860, \mu_{\alpha_s}=9.130\text{ GeV}$ (giving larger $X_{\text{tot}}=0.59885$ vs $0.54162$ in `FG23`, compensated by $(4.5054/4.573)^5$, plus smaller fitted $\mu_G^2=0.134\text{ GeV}^2, \rho_D^3=0.110\text{ GeV}^3$, which halves $\delta_{\mathrm{SU}(3)_F}$). N$^3$LO shifts on $\Gamma_B$: $+1.34\%$ (`BCG21`/`FG23`, scale var $\pm 0.26\%/\pm 0.25\%$) and $+1.11\%$ (`Unified26`, scale var $\pm 1.33\%$).
†Honest discrepancy & error-floor notes: `Unified26` reproduces $|V_{cb}|=42.03$ vs published $42.32$ ($-0.7\%$); likely causes include `2609.28752` quoting $\mu_G^2(2.3\text{ GeV})$, omitted $1/m_b^4$ terms in our `TotalRate_SM` call, omitted parameter correlation matrix (treated uncorrelated in `hqe_bs_prediction.py`), and lifetime/BR input conventions. Moreover, `Unified26`'s $1.67\%$ total theory error hits the $0.015$ ($1.5\%$) floor in `rel_gB_th = sqrt(max(rel_vcb2 - rel_br2, 0.015**2))` because $2\times 0.30/42.32 = 1.42\% < 2.20\% = 0.24/10.91$, yielding $\sqrt{0.015^2 + (0.00727/0.98685)^2} = 1.67\%$ (comparable to its $1.33\%$ scale variation).

**PDG 2026 benchmarks (`rpp2026-rev-vcb-vub.pdf`):** $|V_{cb}|_{\text{incl}} = 42.0(5)\times 10^{-3}$ implies $\Gamma_{B_s}/|V_{cb}|^2 = 2.460(72)\times 10^{-11}\text{ GeV}$; $|V_{cb}|_{\text{excl}} = 39.5(5)\times 10^{-3}$ implies $2.781(85)\times 10^{-11}\text{ GeV}$. ETMC `2607.01116` sits $-1.64\sigma$ below the exclusive-implied value (not yet statistically decisive). Using the U-spin $X_u/X_c$ correction factor $f_{X_u/X_c} = 1.0181$ on Belle's $\Gamma(B_s \to X\ell\nu) = 4.14(35)\times 10^{-14}\text{ GeV}$ gives $\Gamma(B_s \to X_c\ell\nu) = 4.067(344)\times 10^{-14}\text{ GeV}$, yielding $|V_{cb}| = 40.58\times 10^{-3}$ (ETMC) vs $40.55\times 10^{-3}$ (`FG23` HQE).

## 5. No-Experimental-HQE Interpolation & Cutoff Stress Tests (`data/reanalysis_results.json`)
Zero experimental $B$-meson HQE parameters enter any fit below; only exact static-limit perturbative coefficients (`kolya` up to $\mathcal{O}(\alpha_s^3)$) and static-limit mass mappings are allowed.

- **Partonic perturbative convergence:** `OS_mu0.5` drops from $0.2974$ to $0.2125$ ($x=1$) and $0.0294$ ($x=2.728$), showing the pole-mass renormalon divergence at lighter $M_I$. `Kinetic_mu1.0` converges rapidly at $x=1$ ($0.2974 \to 0.2753 \to 0.2688 \to 0.2661$) but rises to $0.5781$ at $x=2.728$ because fixed $\mu_{\text{kin}}=1\text{ GeV}$ gives $\mu_{\text{kin}}/M_I = 0.51$ (note `ghat_part_kinetic` sets the charm kinetic cutoff piecewise via `pf.scale_mbkin = min(mu_kin, 0.5 * r * MI)`, switching below $M_I \simeq 5.45\text{ GeV}$ at $\mu_{\text{kin}}=1\text{ GeV}$). `MSbar_mu1.0` grows to $0.5097$ ($x=1$) and $0.7337$ ($x=2.728$) via $(m_b^{\text{OS}}/\bar m_b)^5$.
- **Test A (reproduction of ETMC at $\rho=0$):** `OS Padé n=3, mu=0.5` yields `CSI` $0.18095(923)$, `SCI` $0.18387(885)$, `SIC` $0.18692(858)$ (within $0.0005\text{--}0.0011$ of ETMC's `final_comparison.pdf`). `OS GP n=3 NLL-opt` at $\rho=0$ gives `CSI` $0.18947(1275)$, `SCI` $0.19375(1291)$, `SIC` $0.20147(1338)$ ($+0.4\text{--}0.6\sigma$ above ETMC; introducing inter-mass correlation $\rho\approx 0.5\text{--}0.7$ lowers GP onto ETMC's `0.1933`).
- **Test B (15 converged pole-free models across OS / $\overline{\mathrm{MS}}$ / kinetic, Padé & GP):** span $\hat\Gamma(1) \in [0.17269, 0.20147]$ (mean $0.18886$, full spread $0.02878$, half-spread $\pm 7.6\%$), corresponding to $\Gamma_{B_s}/|V_{cb}|^2 \in [2.289, 2.670]\times 10^{-11}\text{ GeV}$ (mean $2.503\times 10^{-11}\text{ GeV}$). Notably, **kinetic Padé ($n=3, \mu=1$)** lies systematically lower: `CSI` $0.17269(923)$, `SCI` $0.17603(972)$, `SIC` $0.18145(1120)$; **$\overline{\mathrm{MS}}$ Padé** has $\sim 3\times$ larger uncertainty ($\pm 0.027$, $14\%$) than OS Padé ($\pm 0.009$).
- **Test C (exact static-limit HQET mass map, free $\bar\Lambda_s$, no $c_1 x$ term):** **strongly rejected!** For `OS n=3, mu=1` with $c_2 x^2$ only, $\chi^2/\text{dof} = 29.53/4$ (`CSI`), $22.76/4$ (`SCI`), $21.44/4$ (`SIC`). Adding a $c_1 x$ term ($\mathcal{O}(1/m_f)$ and $\mathcal{O}(\alpha_s/M_I)$) restores $\chi^2/\text{dof} = 0.32/3, 0.43/3, 1.57/3$ with $c_1 \in [-0.230, -0.208]$ and $\hat\Gamma(1) = 0.18021(1017), 0.18361(1028), 0.18727(1081)$. (`MSbar` without $c_1$ hits the $\bar\Lambda_s$ upper bound $0.695\text{ GeV}$ with $\chi^2/\text{dof} = 739.5/4$ because $M_I - m_i^{\overline{\mathrm{MS}}} \sim 1.1\text{ GeV} > M_F(0) = 0.722\text{ GeV}$.)
- **Test D (Leave-Heaviest-Out, predicting `n5` $M_I=4.333\text{ GeV}$ from `n0..n4`):** $\overline{\mathrm{MS}}$ Padé pulls $(+0.06, -0.07, -0.61)$ outperform OS Padé $(-0.27, -0.41, -1.11)$ for (`CSI`, `SCI`, `SIC`), while static-limit `HQET OS n=3` gives $(+0.88, +0.66, +0.01)$.
- **Test E (GP kernel & correlation $\rho$ stress test, `SIC`):** At fixed $(\xi=0.2, \ell=1.5)$ on $\overline{\mathrm{MS}}$ $n=3$, switching RBF $\to$ Matérn-$5/2, 3/2, 1/2$ shifts $\hat\Gamma(1)$ from $0.2057(201)$ to $0.2267(331)$, $0.2316(453)$, $0.2452(1055)$; at NLL-opt, the error grows $5.5\times$ from $0.0088$ (RBF) to $0.0482$ (Matérn-$1/2$). Sweeping the unpublished inter-mass correlation $\rho$ from $0.0$ to $0.9$ shifts `SIC OS Padé n=3` from $0.1869(86)$ to $0.1710(64)$ ($-8.5\%$) and `MSbar GP n=3` from $0.1985(88)$ to $0.1713(87)$ ($-13.7\%$).
- **Test F (`SICcont` cutoff sensitivity):** At `n5` ($M_I=4.333\text{ GeV}$), $(a M_I)^2 = [1.558, 2.242, 3.046]$ and $(a M_I)^4 = [2.428, 5.027, 9.278]$ across `D96/C80/B64` (exceeding unity everywhere!). Even a tiny $c_4 = 0.005$ in $c_4 (a M_I)^4$ shifts the continuum intercept $y_0$ by $0.02134$ (**$11.2\%$**), matching the entire statistical error ($0.02005\text{--}0.02408$). Unconstrained quadratic $(a^2, a^4)$ yields $0.2839(1034)$.

## 6. Exact Unequal-Mass $DK$ Finite-Volume & Smearing Analysis (`data/fv_smearing_bs.json`)
Generalizing `arXiv:2606.14349` to unequal masses ($M_D^{\text{iso}} = 1.86725$, $M_K^{\text{iso}} = 0.49564$, $M_{\text{th}}^{DK} = 2.36289\text{ GeV}$; $D^*K$ at $2.50420\text{ GeV}$; $D_s\pi$ forbidden in isoQCD), lab-energy smearing at fixed $\vec\omega$ maps to an effective CM width $\sigma_{\text{cm}} = \gamma_{\text{boost}}\, \sigma_{\text{lab}}$ (broader in $W$ than in $\omega_0$, since $W = \sqrt{\omega_0^2 - \vec\omega^2}$ implies $dW/d\omega_0 = \omega_0/W = \gamma_{\text{boost}} > 1$ and $(\omega_0^{\max}-\omega_0)/\sigma_{\text{lab}} \approx (W_{\max}-W)/(\gamma_{\text{boost}}\sigma_{\text{lab}})$):

### 6.1 Exact Discrete Box vs 3D Poisson Summation Verification ($W_{\max} = 3.5\text{ GeV}$)
| Kernel | $L$ (fm) | $\sigma$ (MeV) | $\theta_z$ | Exact $\delta I_L/I_\infty$ | Rel. err ($n_{\max}=1$) | Rel. err ($n_{\max}=8$) |
|---|---:|---:|---:|---:|---:|---:|
| sigmoid | 5.46 | 80 | 0.00 | $+0.00770\%$ | $1.92$ | $4.97\times 10^{-7}$ |
| sigmoid | 5.46 | 80 | 0.25 | $+0.00092\%$ | $6.09$ | $4.05\times 10^{-6}$ |
| sigmoid | 3.82 | 60 | 0.00 | $+0.33451\%$ | $0.626$ | $1.64\times 10^{-7}$ |
| erf ($s=2.5$) | 5.46 | 80 | 0.00 | $+0.00345\%$ | $0.320$ | $8.09\times 10^{-10}$ |
| sigmoid | 7.63 | 40 | 0.00 | $+0.08920\%$ | $0.396$ | $1.68\times 10^{-8}$ |

### 6.2 Physical $B_s$ Non-Interacting $S$-Wave $DK$ Continuum FV Scan ($p=0$)
Because the sigmoid step has simple poles at $W_{\max} \pm i\pi\sigma_{\text{cm}}$, its asymptotic envelope is $\exp(-m_{\text{env}} L)$ with $m_{\text{env}} = \operatorname{Im} p_{\text{cm}}(W_{\max} + i\pi\sigma_{\text{cm}})$, whereas `erf` is entire (Gaussian saddle suppression $\exp[-(s\sigma_{\text{cm}} L / 2 v_{\text{rel}})^2]$).

| $|\vec\omega|/|\vec\omega|^{\max}$ ($W_{\text{cm}}$, $\gamma$) | Ensemble ($L$ fm) | $\sigma_{\text{lab}}$ (MeV) | $m_{\text{env}} L$ | Sigmoid FV (%) | Erf FV (%) |
|---|---|---:|---:|---:|---:|
| 0.3 (4.618 GeV, 1.011) | `B48` (3.82) | 20 / 60 / 200 | 0.73 / 2.20 / 7.29 | $-0.504$ / $-0.261$ / $-0.0041$ | — / $-0.225$ / $+1.6\times 10^{-4}$ |
| 0.3 (4.618 GeV, 1.011) | `B64` (5.09) | 20 / 60 / 200 | 0.98 / 2.93 / 9.72 | $-0.298$ / $-0.065$ / $-0.00015$ | — / $-0.044$ / $+9.0\times 10^{-6}$ |
| 0.3 (4.618 GeV, 1.011) | `C80/D96` (5.46) | 20 / 60 / 200 | 1.05 / 3.14 / 10.43 | $+0.423$ / $+0.060$ / $+0.00016$ | — / $+0.042$ / $+3.3\times 10^{-6}$ |
| 0.3 (4.618 GeV, 1.011) | `B96` (7.63) | 20 / 60 / 200 | 1.46 / 4.39 / 14.57 | $+0.155$ / $+0.018$ / $0.0000$ | — / $+0.0058$ / $+1\times 10^{-8}$ |
| 0.7 (3.369 GeV, 1.110) | `B48` (3.82) | 20 / 60 / 200 | 0.95 / 2.85 / 9.29 | $+2.283$ / $+0.602$ / $+0.0056$ | — / $+0.509$ / $+0.00103$ |
| 0.7 (3.369 GeV, 1.110) | `B64` (5.09) | 20 / 60 / 200 | 1.27 / 3.80 / 12.37 | $+1.045$ / $+0.323$ / $+0.00015$ | — / $+0.182$ / $+2.7\times 10^{-5}$ |
| 0.7 (3.369 GeV, 1.110) | `C80/D96` (5.46) | 20 / 60 / 200 | 1.36 / 4.07 / 13.27 | $-0.807$ / $-0.126$ / $-0.00005$ | — / $-0.067$ / $+9.6\times 10^{-6}$ |
| 0.7 (3.369 GeV, 1.110) | `B96` (7.63) | 20 / 60 / 200 | 1.90 / 5.69 / 18.55 | $+0.301$ / $+0.0011$ / $0.0000$ | — / $-0.0017$ / $+2\times 10^{-8}$ |

- **Boosted-frame 3D box anisotropy check (`boosted_box_anisotropy_check_om0p7_sig60`):** The isotropic CM formula with $\sigma_{\text{cm}} = \gamma_{\text{boost}}\sigma_{\text{lab}}$ neglects the Rummukainen–Gottlieb Lorentz elongation $L_\parallel = \gamma_{\text{boost}} L$ along $\vec\omega$. Directly summing the boosted 3D box ($\vec p_D + \vec p_K = -\vec\omega$, lab-energy sigmoid $\sigma_{\text{lab}}=60\text{ MeV}$) at $|\vec\omega|/|\vec\omega|^{\max}=0.7$ gives $+0.300\%$ (`B48`, $L=3.82\text{ fm}$) vs $+0.602\%$ isotropic CM, and $-0.164\%$ (`C80`, $L=5.46\text{ fm}$) vs $-0.126\%$ isotropic CM — same order of magnitude, confirming the phase-oscillation residual from $L_\parallel = \gamma L$.
- **Order of limits (`C80`, exact $|\vec\omega|/|\vec\omega|^{\max}=0.7$, $W_{\text{cm}}=3.36946\text{ GeV}$, $\gamma=1.11032$, $n_{\max}=10$):** as $\sigma_{\text{lab}}$ decreases $200 \to 100 \to 60 \to 40 \to 20 \to 10 \to 5 \to 2\text{ MeV}$, $m_{\text{env}} L$ drops $13.27 \to 0.14$ and $|\delta I_L/I_\infty|$ grows $-0.00005\% \to -0.0152\% \to -0.1265\% \to -0.3426\% \to -0.8074\% \to -1.2521\% \to -1.6997\% \to -1.9925\%$ (confirming `scan_table` $-0.8069\%$ at $n_{\max}=6$ to $0.0005\%$).
- **Kernel power $p=0,1,2$ (`C80`, $\sigma_{\text{lab}}=20\text{ MeV}$, $|\vec\omega|/|\vec\omega|^{\max}=0.7$, $n_{\max}=8$):** $-0.8073\%$ ($p=0$), $+0.3657\%$ ($p=1$), $+0.0250\%$ ($p=2$); boundary-vanishing weights strongly damp FV oscillations.
- **Erf vs sigmoid suppression at $\sigma_{\text{lab}}=200\text{ MeV}$:** $|\delta I_{\text{sig}}/\delta I_{\text{erf}}| = 26\times$ (`B48`), $16\times$ (`B64`), $48\times$ (`C80`) at $|\vec\omega|/|\vec\omega|^{\max}=0.3$, and $5.4\times, 5.5\times, 5.3\times$ at $|\vec\omega|/|\vec\omega|^{\max}=0.7$ (`B96` is $<10^{-7}\%$).
- **Simulated lighter-mass regime (`etmc_simulated_mass_fv_scan`):** at $M_I=1.9674\text{ GeV}$, $|\vec\omega|/|\vec\omega|^{\max}=0.3$, $\sigma_{\text{lab}}=20\text{ MeV}$, the continuum $D_f K$ FV oscillation reaches $-6.03\%$ (`B48`), $+6.06\%$ (`B64`), $-4.09\%$ (`C80`), dropping to $-0.06\%$ on `B96` ($L=7.63\text{ fm}$).
- **Important physical caveats (ground-state dilution & interactions):** these numbers represent the **non-interacting $S$-wave $DK$ continuum** component only. In physical $\bar B_s \to X_{\bar s c}\ell\bar\nu$, the narrow exclusive $D_s$ and $D_s^*$ poles saturate roughly $65\text{--}75\%$ of the total rate, diluting the continuum FV fraction in the total width by roughly $\sim 0.25\text{--}0.35\times$ (so a $0.8\text{--}2.3\%$ continuum effect contributes $\sim 0.2\text{--}0.8\%$ to the total width, though the $M_I=1.9674\text{ GeV}$ lighter-mass points may be larger depending on their continuum fraction!). In addition, $P$-wave $D^*K$ channels, interacting $DK$ scattering (including the subthreshold $D_{s0}^*(2317)$ pole), and inelastic multi-body channels are not included in the free-pair sum.

## 7. Weakest Steps & What Remains Open
- **Weakest step:** No raw four-point Euclidean correlator data or full $6\times 6$ inter-mass covariance matrix are published in `arXiv:2607.01116`; the interpolation stress tests rely on vector-extracted marginal errors with an assumed uniform correlation $\rho$, and the `FV` model omits interacting $DK$ phase shifts (e.g., $D_{s0}^*(2317)$), $P$-wave $D^*K$, and exact exclusive/inclusive branching fractions at unphysical $M_I$. Additionally, `Unified26` (`arXiv:2609.28752`) shows a $-0.7\%$ $|V_{cb}|$ offset ($42.03$ vs $42.32\times 10^{-3}$) relative to the published value due to missing correlation matrix / $\mu_G^2$ scale / $1/m_b^4$ terms.
- **Still open for a definitive few-percent lattice HQE test:**
  1. Finer lattice spacings ($a \lesssim 0.049\text{ fm}$, e.g. ETMC `E112` and finer) to bring $(a M_I)^2 < 1$ at $M_I \ge 4.3\text{ GeV}$ and control $\mathcal{O}((a M_I)^4)$ discretization terms.
  2. Data-driven multi-volume study (`B48/B64/B96` and finer-spacing equivalents) taking $L\to\infty$ **before** $\sigma\to 0$, especially at lighter $M_I$ and $p=0$ sigmoid smearing.
  3. Publication of full covariance matrices across $M_I$ and lattice ensembles (and raw smeared rates vs $\sigma$ and $L$).
  4. Direct simulation at heavier $M_I > 4.33\text{ GeV}$ (or physical $m_b$ with controlled heavy-quark action) to shrink the heavy-mass interpolation spread below $\sim 2\%$, matching the $1.7\text{--}2.2\%$ HQE theory uncertainty.

## 8. Sources Opened & Verified
1. De Santis et al. (ETMC), `arXiv:2607.01116` (`incbs.tex` + rendered vector PDFs).
2. Fael, Schönwald, Steinhauser, `arXiv:2011.13654` (`b2c_prd.tex` + `ttp20-042.tar.gz`).
3. Bordone, Capdevila, Gambino (`BCG21`), `arXiv:2107.00604` (`VcbInclusive.tex`).
4. Bordone & Gambino (`BG22`), `arXiv:2203.13107` (`skeleton.tex`).
5. Bigi, Bordone, Gambino, Hoffmann, Pitz (`BBGHP23`), `arXiv:2309.02849` (`BBGHP.tex`).
6. Finauri & Gambino (`FG23`), `arXiv:2310.20324` (`paper.tex`).
7. Fael, Usovitsch (`kolya`), `arXiv:2409.15007` (`main.tex` + `kolya-1.0.6` source).
8. Bresciani, Bruno, Hansen, `arXiv:2606.14349` (`main.tex`).
9. Fael, Milutin, Prim, Vos (`Unified26`), `arXiv:2609.28752` (`main.tex`, `section_results.tex`, `appendix.tex`, tables).
10. PDG 2026, `rpp2026-rev-vcb-vub.pdf` (`rpp2026.txt`).
11. Also opened during triage (confirming no raw $B_s$ 4-point data): `2005.13730`, `2203.11762` (+ ancillary `.m`), `2211.11833`, `2305.14092`, `2601.09480`, `2604.26381`, `2609.02239`, `2610.19917`, `2612.25859`, and Bonndata `doi:10.60507/FK2/VQFYKW` `README.txt` ($D_s$ only).
