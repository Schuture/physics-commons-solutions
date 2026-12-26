# PC-005333: Observational Discrimination Between a Soft Quark–Hadron Crossover (`QHC19-soft`) and a Weak Prompt First-Order Phase Transition in High-Mass Binary Neutron-Star Mergers

## 1. Executive Summary

**Problem scope & verdict (`partial`):** We address the open question raised by Huang et al. (2022, `arXiv:2203.04528`): when a smooth soft quark–hadron crossover (`QHC19-soft` = CompOSE `QHC19B`) and a weak prompt first-order phase transition (1PT) built on the **exact same hadronic baseline (`Togashi`)** produce indistinguishable tidal deformability $\tilde{\Lambda}$ and dominant post-merger peak frequency $f_2$ (with no separately resolved late-time frequency jump), what gravitational-wave (GW) observables—if any—can discriminate between the two EOS hypotheses once binary, EOS, thermal, conversion-kinetics, and detector-sensitivity uncertainties are propagated?

We combine **exact** computations on official CompOSE EOS tables (`Togashi`, `QHC19A–D`, `QHC21AT–DT`, `SFHo`, `DD2`), exact TOV + Hinderer Love number ($k_2, \Lambda$) with Takátsy & Kovács (2020) Maxwell junction conditions (correcting Postnikov+10 Eq. 15), exact Chandrasekhar general-relativistic (GR) radial oscillation eigenfrequencies ($f_0$) with Pereira+18 rapid/slow phase-conversion junctions, verbatim `NRPMw` (Breschi et al. 2024) post-merger and exact non-spinning 3.5PN+5PN/6PN tidal `TaylorF2` Fisher matrices across five real detector sensitivity curves (`A+`, `NEMO`, `CE-40`, `CE-wb`, `ET-tri`), and exact Monte-Carlo Bayesian model-selection / ROC curves, anchored against **published numerical-relativity (NR) tables** extracted directly from opened arXiv LaTeX sources (`2203.04528`, `2310.06025`, `2406.14669`, `2407.09446`, `2606.08522`, `2609.16330`). We do **not** run new 3D general-relativistic hydrodynamics (GRHD) simulations; every result that depends on the calibrated post-merger $f_2$ radius proxy or cold-to-hot radial-mode scaling is explicitly separated from exact results and bounded below.

### Principal Quantitative Conclusions

1. **Triage (unsolved through Sep 2026):** None of the 9 opened papers through September 2026 (`2203.04528`, `2310.06025`, `2406.14669`, `2407.09446`, `2408.10298`, `2503.23047`, `2508.10698`, `2606.08522`, `2609.16330`) solves the $f_2$-matched `QHC19-soft` vs weak-prompt-1PT discrimination problem with Bayesian/ROC statistics.
2. **Exact dichotomy across 84 $f_2$-matched weak prompt 1PTs on `Togashi` (28 sharp Maxwell + 56 smoothed Gibbs-like, $\Delta f_2(2.70\,M_\odot) = 54.40 \pm 0.52\text{ Hz}$ [range $+53.40$ to $+55.37\text{ Hz}$, half-range $1.0\text{ Hz}$], $\Delta\Lambda_{1.35}/\Lambda_{1.35}^{\rm QHC19B} \in [-1.27\%, -1.22\%]$ for all 28 sharp models; $[-1.28\%, +0.14\%]$ for smooth models where $w=0.50$ starts softening at $n_1=2.95\,n_0$):**
   - **High-stiffness quark branch ($c_{s,q}^2 \in \{0.85, 1.00\}$, $M_{\max} = 2.098\text{–}2.259\,M_\odot$):** These models survive pulsar mass bounds comfortably ($M_{\max} \ge 2.08\,M_\odot$), but **cannot** simultaneously match `QHC19-soft`'s proximity to $M_{\max} = 2.067\,M_\odot$. As a result, at $M_{\rm eff} = 0.730\,M_{\rm tot} = 1.971\,M_\odot$ (where `QHC19B` gives $f_0 = 2129\text{ Hz}$ and `Togashi` gives $2662\text{ Hz}$), sharp Maxwell 1PTs give $f_0^{\rm rapid} = 1949\text{–}3031\text{ Hz}$ and $f_0^{\rm slow} = 2796\text{–}3679\text{ Hz}$ (**$+667$ to $+1550\text{ Hz}$** excess in the frozen-composition slow-conversion limit!). Even after scaling cold $f_0$ down by $s=0.55$ to approximate hot rotating hypermassive neutron-star (HMNS) frequencies and adding the `166 Hz` empirical sideband-to-$f_0$ scatter measured from Huang & Baiotti (2026), a single $\rho_{\rm pm}=20$ event achieves **ROC AUC $= 0.981$** for `high-cs2 >= 0.85 (slow)` (vs `0.754` for rapid conversion). However, high thermal pressure ($e_{\rm th}=35\text{ MeV/baryon}$) suppresses the cold $c_{s,q}^2=0.85$ excess from `+599 Hz` down to `+48 Hz`.
   - **Low-stiffness doubly-degenerate branch ($c_{s,q}^2 = 0.55$, $M_{\max} = 2.021\text{–}2.051\,M_\odot$, $M_{\rm thres} = 2.925\text{–}2.937\,M_\odot$ vs `QHC19B` $2.954\,M_\odot$):** A weak prompt 1PT with soft quark matter masquerades as `QHC19-soft` across **every single-event observable**: $\Lambda(1.35)$ (`-1.2%`), $f_2(2.70)$ (`+54 Hz`), $M_{\max}$ (within $0.016\text{–}0.046\,M_\odot$), $M_{\rm thres}$ (within $0.017\text{–}0.029\,M_\odot$, smaller than the $\sim\pm 0.05\,M_\odot$ Bauswein+13 relation scatter), and cold $f_0^{\rm rapid} = 1718\text{–}2133\text{ Hz}$ / $f_0^{\rm slow} = 2216\text{–}2352\text{ Hz}$ (bracketed right around `QHC19B`'s $2129\text{ Hz}$). Under realistic HMNS scaling ($s=0.55$, $\sigma_{\rm sys}=166\text{ Hz}$), single-event $f_0$-sideband discrimination collapses to **AUC $= 0.623$ (rapid) / $0.610$ (slow)** at $\rho_{\rm pm}=20$ (and `0.627`/`0.614` at $\rho_{\rm pm}=30$, systematic-limited).
3. **Single-event $f_2$ and unequal-mass inspiral tidal parameters fail:**
   - **D1 ($f_2$-only, $M_{\rm tot}=2.70\,M_\odot$):** AUC $= 0.504\text{–}0.509$ at $\rho_{\rm pm}=10, 20, 50$ (strict degeneracy by construction).
   - **D3 (unequal-mass inspiral `1.55+1.20` $M_\odot$, exact 3.5PN+5PN/6PN tidal `TaylorF2`):** `QHC19B` minus `Togashi` gives $\Delta\tilde{\Lambda}=4.47$ and $\Delta\delta\tilde{\Lambda}=0.55$, yielding only **`0.057 sigma` (`0.00013 sigma`)** in `ET-tri` at $90\text{ Mpc}$ ($\rho_{\rm insp}=578.0$) and **`0.218 sigma` (`0.00046 sigma`)** even in `CE-40` at $40\text{ Mpc}$ ($\rho_{\rm insp}=3411.5$).
4. **Best surviving discriminator — D4: Multi-event mass scaling $\Delta f_2(M_{\rm tot})$ and low-mass sign reversal (anchored to the hadronic baseline):**
   - Across all **28/28 sharp Maxwell** models, $\Delta f_2(2.50\,M_\odot) \in [-0.01, +60.6]\text{ Hz}$ (essentially non-negative; **0** models produce a genuinely negative low-mass shift; 4 models at $n_{\rm on}=4.10\,n_0$ give `-0.0078 Hz`, zero within rounding). In **56/56 smooth Gibbs-like** models, $\Delta f_2(2.50) \in [-0.3, +60.7]\text{ Hz}$. A separate sweep of **low-$n_{\rm on}\in[2.0, 3.0]\,n_0$ pre-merger 1PTs** finds **0** models with both $\Delta f_2(2.50)<-5\text{ Hz}$ and $\Delta f_2(2.70)>+10\text{ Hz}$.
   - In stark contrast, `QHC19-soft` NR (`2203.04528` Table I) reverses sign across mass: $\Delta F_2 = (-57, +35, +55, +30)\text{ Hz}$ at $M_{\rm tot}=(2.50, 2.60, 2.70, 2.75)\,M_\odot$ (re-centered at `2.70`: `[-112, -20, 0, -25] Hz`).
   - **Apples-to-apples stacked Bayesian ROC (curves re-centered to `0` at $M_{\rm tot}=2.70\,M_\odot$, $\rho_{\rm pm}=10$; hybrid NR-vs-proxy caveat stated upfront!):**
     - Pairing `QHC19-soft` **NR $F_2$** (`[-112, -20, 0, -25] Hz`) against the 84 weak-1PT **cold radius-proxy** curves (`[-34.6, -17.3, 0, +13.5] Hz` median): at $\sigma_{\rm sys}=20\text{ Hz}$, **$N=5$ events gives AUC $=0.983$ ($\text{TPR}@5\%=0.89$)** and **$N=10$ gives AUC $=0.999$ ($\text{TPR}@5\%=1.00$, $P(\ln\mathcal{B}>3)=0.92$)**. Against the doubly-degenerate $c_{s,q}^2=0.55$ subset alone, $N=10$ gives AUC $=1.000$ ($P(\ln\mathcal{B}>3)=0.95$). At $\sigma_{\rm sys}=40\text{ Hz}$, $N=10$ retains AUC $=0.981$ ($\text{TPR}@5\%=0.90$); at the full Huang & Baiotti (2026) unanchored scatter $\sigma_{\rm sys}=102\text{ Hz}$, $N=10$ drops to AUC $=0.824$ ($N=20$: `0.907`).
     - **Critical proxy/extraction sensitivity:** Comparing `QHC19B`'s own **cold radius proxy** (`[-18.2, -9.1, 0, +17.9] Hz`) against the 1PT cold proxy drops `N=10, sys=20 Hz` to **AUC $=0.771$ ($\text{TPR}@5\%=0.22$, $P(\ln\mathcal{B}>3)=0.00$)**; using NR **`f2_mean`** (`[-31, -17, 0, +5] Hz` re-centered, scaling 1PTs by `14/55`) drops `N=10, sys=20 Hz` to **AUC $=0.853$ ($\text{TPR}@5\%=0.43$, $P(\ln\mathcal{B}>3)=0.10$)**.
     - **Unanchored hadronic-slope caveat (`2609.16330` Table I):** Soft hadronic EOSs also have steep raw slopes ($df_{\rm peak}/dM_{\rm tot}$: `APR` $+2813$, `BL` $+3152$, `TW99` $+2375\text{ Hz}/M_\odot$, comparable to `QHC19BT` $+2500\text{ Hz}/M_\odot$). Thus slope alone is degenerate without anchoring to the low-mass hadronic baseline ($\tilde{\Lambda}$ / $\Delta f_2<0$).
5. **Detector wait-time reality check (isotropic sky/inclination, raw `NRPMw`, $R_{\rm BNS}=320\text{ Gpc}^{-3}\text{ yr}^{-1}$):**
   - Broadband `ET-tri` reaches $V_{\rm eff}(\rho_{\rm pm}\ge 8)=2.584\times 10^{-4}\text{ Gpc}^3$ ($\sim 121\text{ yr}$ for 10 single-site events; `CE-wb` $145\text{ yr}$, `CE-40` $194\text{ yr}$, `NEMO` $357\text{ yr}$, `A+` $2.9\times 10^4\text{ yr}$).
   - Using the **matched** `nrpmw_fisher.py` calibration against Prakash+24 (`2310.06025` Table II: `BLh 1.363@97.3 Mpc` and `DD2F 1.289@93.3 Mpc` both give $\rho_{\rm pm}=7.40$ vs NR `10.0` $\to$ **`1.351x`** SNR, `2.466x` volume; cross-EOS `BLQ` `93.474/72.03` is a slightly more conservative `1.298x` $\to$ `2.186x`) and an optimistic coherent `ET-tri+CE-wb+CE-40` upper bound (`1.613x` SNR $\to$ `4.194x` volume) yields `10.34x` (`9.17x` using `BLQ`) volume: **$\sim 11.7\text{ yr}$** (`13.2 yr`) at $R_{\rm BNS}=320\text{ Gpc}^{-3}\text{ yr}^{-1}$, or **$\sim 2.2\text{ yr}$** (`2.5 yr`) at $1700\text{ Gpc}^{-3}\text{ yr}^{-1}$. Dedicated narrowband post-merger detectors (e.g., CE-20 kHz tuning cited in `2203.04528`) would further shorten this wait.

---

## 2. Literature Triage & Comparison with Prior Work

All 10 full arXiv LaTeX sources listed in Section 9 were downloaded locally and read before modeling. None resolves PC-005333:

| arXiv ID / Paper | What It Actually Does | Why PC-005333 Remains Open |
|---|---|---|
| `2203.04528` (Huang et al., PRL 129, 181101, 2022) | Simulates `Togashi`, `QHC19-soft (B)`, `QHC19-stiff (D)` across $M=1.25\text{–}1.375\,M_\odot$; identifies crossover stiffening dip and $\Delta F_2=(-57,+35,+55,+30)\text{ Hz}$. | Poses (does not solve) the high-mass `QHC19-soft` vs weak prompt 1PT degeneracy. |
| `2310.06025` (Prakash et al., PRD 109, 103008, 2024) | Full Bayesian `NRPMw` inference in ET/CE at $\rho_{\rm pm}=10$ on `BLh`/`BLQ`/`DD2F`/`DD2F-SF1` (delayed/strong 1PTs). | Does not match a smooth crossover (`QHC19-soft`) against a weak prompt 1PT on the same hadronic baseline and $\tilde{\Lambda}, f_2$. |
| `2406.14669` (Blacker & Bauswein, PRD 112, 123041, 2025) | 245 CFC+SPH simulations of CSS-Maxwell 1PTs on `DD2`/`DD2F`/`SFHo` at fixed $1.35+1.35\,M_\odot$; derives Eq. (1)–(2) fits. | No crossover comparison, no mass scan $\Delta f_2(M_{\rm tot})$, no Bayesian/ROC analysis. (We use Eq. (2) for independent cross-validation.) |
| `2407.09446` (Hensh et al., ApJL 991, L12, 2025) | `QHC21` (`AT/DT`, `Achi/Dchi`) vs low-$n_{\rm on}=1.8\,n_0$ pre-merger 1PT-NQS (`WhiskyTHC`, $\Gamma_{\rm th}=2.0$). | Compares against a low-density pre-merger 1PT, not a high-density $f_2$-matched weak prompt 1PT. |
| `2408.10298` (Fujimoto et al., PRD 111, 063054, 2025) | Crossover vs out-of-reach 1PT; uses BH-collapse shutdown at GW170817-like mass. | Does not analyze equal-$f_2$ surviving HMNS signals where no prompt/delayed collapse jump separates models. |
| `2503.23047` (Chatterjee et al., PRD 113, 123009, 2026) | Delayed Maxwell vs Gibbs 1PTs; mini-collapse spike and $f_2^q$ double peak. | Targets delayed transitions with visible collapse/frequency jumps, explicitly excluded by PC-005333. |
| `2508.10698` (Hammond et al., PRD 113, 044057, 2026) | 2nd/3rd-order percolated transitions matched at $(M,R,\Lambda)$; finds 3 ms HMNS vs prompt collapse. | Higher-order percolation vs prompt collapse, not `QHC19-soft` vs weak prompt 1PT at overlapping $f_2$. |
| `2606.08522` (Huang & Baiotti, CQG 43, 165006, 2026) | 82-EOS multi-messenger constrained BNS uncertainty study: $\sigma_{f_2}\simeq 102.3\text{ Hz}$ ($M\text{–}\ln\Lambda$) and $(f_1+f_3)/2\approx f_{2,\rm mean}$ ($\sigma_{\rm couple}=116.0\text{ Hz}$). | Does not perform crossover-vs-1PT hypothesis testing; we extract its Table I ($n=16$ runs with all $f_0, f_1, f_{2,\rm mean}, f_3$) to measure the empirical sideband-to-$f_0$ floor! |
| `2609.16330` (Sun, Mathews & Kedia, Sep 2026) | Tests universality relations for `QHC19/21` vs strong Blacker+20 FOPTs across masses. | No $f_2$-matched weak prompt 1PTs, no radial modes, no Bayesian/ROC detection thresholds. (We extract its Table I slopes to prove the soft-hadronic caveat.) |

**Empirical checks extracted directly from the opened LaTeX tables:**
- From `2606.08522` Table I ($n=16$ complete runs with $f_0, f_1, f_{2,\rm mean}, f_3$):
  - $(f_1+f_3)/2 - f_{2,\rm mean}$: mean $+86.4\text{ Hz}$, std $75.6\text{ Hz}$, RMSE **$114.8\text{ Hz}$** (reproducing the published $116.0\text{ Hz}$).
  - $(f_{2,\rm mean}-f_1) - f_0$: mean $-330.8\text{ Hz}$, std $150.9\text{ Hz}$, RMSE $363.5\text{ Hz}$.
  - $(f_3-f_{2,\rm mean}) - f_0$: mean $-157.9\text{ Hz}$, std $209.7\text{ Hz}$, RMSE $262.5\text{ Hz}$.
  - $(f_3-f_1)/2 - f_0$: mean $-244.3\text{ Hz}$, std **$166.3\text{ Hz}$**, RMSE $295.6\text{ Hz}$. This sets our realistic empirical systematic floor $\sigma_{\rm sys}=166\text{ Hz}$ when inferring $f_0$ from the $f_{1,3}$ sidebands.
- From `2609.16330` Table I mass slopes $df_{\rm peak}/dM_{\rm tot}$:
  - QHC family: `QHC19BT` $+2500$, `QHC19CT` $+1431$, `QHC19DT` $+798$, `QHC21AT` $+1833$, `QHC21BT` $+1173$, `QHC21CT` $+1190$, `QHC21DT` $+684\text{ Hz}/M_\odot$ (`_chi`: $+510\text{ to }+1067\text{ Hz}/M_\odot$).
  - Hadronic baselines: `APR` $+2813$, `BL` $+3152$, `XMLSLZ(TW99)` $+2375$, `XMLSLZ(MTVTC)` $+1739$, `DD-LZ1` $+806$, `GM1` $+755$, `TM1` $+423$, `PK1` $+366\text{ Hz}/M_\odot$.
- From `2203.04528` Table I (`QHC19-soft` minus `Togashi`):
  - $M_{\rm tot}=(2.50, 2.60, 2.70, 2.75)\,M_\odot$: $\Delta\Lambda/\Lambda=(+0.82\%, +1.04\%, +1.30\%, +1.39\%)$, $\Delta F_2=(-57, +35, +55, +30)\text{ Hz}$ (linear slopes $+1145$ vs $+783\text{ Hz}/M_\odot$; `QHC19-stiff`: $+818\text{ Hz}/M_\odot$), $\Delta f_{2,\rm mean}=(-17, -3, +14, +19)\text{ Hz}$ (slopes $+658$ vs $+510\text{ Hz}/M_\odot$).

---

## 3. Exact EOS, TOV, Love Number, and GR Radial-Mode Methodology

### 3.1 Real CompOSE EOS Tables and Weak-1PT Families (`code/eos_and_tov.py`)

We use official 1D cold $\beta$-equilibrated CompOSE tables archived under `submission/PC-005333/data/eos/`: `Togashi`, `QHC19A–D`, `QHC21AT–DT`, `QHC21Achi`, `QHC21Dchi`, `SFHo`, `DD2`, and `RDF17`. Thermodynamic consistency of all loaded tables satisfies $\max|\mu_{\rm tab}-(\varepsilon+P)/n_B|/\mu \le 2.8\times 10^{-4}$.

**Microstructure comparison (`QHC19B` vs `Togashi`, Fig. 1):** Identical for $n_B \le 2.0\,n_0$ ($n_0 = 0.16\text{ fm}^{-3}$). Across $2.0 < n_B/n_0 \le 3.4$, `QHC19B` is slightly stiffer ($c_s^2 = 0.435$ vs $0.399$ at $3.0\,n_0$; $0.511$ vs $0.506$ at $3.4\,n_0$), then crosses below `Togashi` at $3.5\,n_0$ ($0.516$ vs $0.531$), reaches a nonzero local minimum $c_s^2=0.481$ at $4.5\,n_0$ (vs `Togashi` $0.782$), and approaches conformality ($\Delta = 1/3 - P/\varepsilon = -0.003$, $c_s^2=0.580$ at $5.5\,n_0$; `Togashi` becomes acausal near $5.5\,n_0$, $c_s^2=0.998$, and $1.086$ at $6.0\,n_0$).

**Thermodynamically exact CSS weak-1PT construction on `Togashi` (and `SFHo`/`DD2`):**
- **Sharp Maxwell (`smooth_width_n0 = 0`):** Exact hadronic branch for $n_B \le n_{\rm on}$, constant $(P_t, \mu_t)$ jump to $n_{\rm fin}=n_{\rm on}+\Delta n$ with $\varepsilon_q = \mu_t n_{\rm fin} - P_t$, and exact constant-sound-speed (CSS) quark branch $\varepsilon(P) = \varepsilon_0 + P/c_{s,q}^2$, $n(P) = n_{\rm fin}\left[\frac{c_{s,q}^2\varepsilon_0 + (1+c_{s,q}^2)P}{c_{s,q}^2\varepsilon_0 + (1+c_{s,q}^2)P_t}\right]^{1/(1+c_{s,q}^2)}$ for $P \ge P_t$.
  - **Bug caught & fixed during audit:** An initial floating-point rounding of `p_q[0]` by $\sim 1\text{ ULP}$ below `p_trans` leaked the quark boundary point `(p_t - eps, eps_q)` into the hadronic PCHIP branch in 7 of 24 sharp models (producing spurious $\Delta\Lambda_{1.35}$ shifts up to $+1.30\%$ despite $n_c(1.35)=3.108\,n_0 < 3.20\,n_0$). Fixing both `EOS.__post_init__` branch masks (`p < p_trans*(1-1e-10)` & `nb < n_on*(1-1e-10)`) and explicitly setting `p_q[0]=p_t, e_q[0]=eps_q, mu_q[0]=mu_t`, with a runtime assertion against `eps_h`/`eps_q` contamination and `dL135` regression, eliminated the leak completely across all 28/28 rebuilt sharp models.
- **Smooth Gibbs-like (`smooth_width_n0 = 0.25, 0.50` $n_0$):** Exact $C^1$ cubic-Hermite interpolation of $P(\mu)$ between $n_1 = n_{\rm on} - \frac{w}{2}n_0$ and $n_2 = n_{\rm fin} + \frac{w}{2}n_0$ (enforcing $dP/d\mu = n(\mu) > 0$ and $d^2P/d\mu^2 > 0$, with an exact Legendre-convex fallback if needed). All 56 smooth models are strictly monotone ($dP>0, c_s^2>0$); caveat: **6 of the 56** models with $c_{s,q}^2=1.00$ exhibit a localized Hermite-boundary overshoot $c_s^2 \in [1.015, 1.524]$ in the tabulated interval (noted in Section 8, leaving `50/56` strictly causal).
- **Isentropic thermal extension (`build_thermal_eos_with_shift`):** Adds $P_{\rm th}=K_{\rm th} n_B^{\Gamma_{\rm th}}$, $\varepsilon_{\rm th}=P_{\rm th}/(\Gamma_{\rm th}-1)$ calibrated so $\varepsilon_{\rm th}/n_B = e_{\rm th} \in \{0, 20, 35\}\text{ MeV/baryon}$ at $n_{\rm ref}=3n_0$, giving exact $c_{s,\rm hot}^2 = [(\varepsilon_c+P_c)c_{s,c}^2 + \Gamma_{\rm th} P_{\rm th}]/(\varepsilon+P)$. On Maxwell plateaus, rising $P_{\rm th}(n_B)$ naturally yields a small positive mixed-phase sound speed (note: PCHIP re-interpolation at the plateau boundary can produce a localized spike $c_s^2\simeq 1.105$ in some hot profiles, without shifting $f_0$ by more than $\sim 1.3\text{ Hz}$ vs direct RK45 integration).

### 3.2 TOV, Love Number, and Exact GR Radial Oscillation Solver

`solve_tov` integrates $(m, P, \nu, M_b, y)$ with `RK45` ($r_{\rm tol}=10^{-8}, a_{\rm tol}=10^{-10}$, $dr_{\max}=0.03\text{–}0.04\text{ km}$ for final stars), stopping via event detection at $P=P_t$ on sharp Maxwell EOSs and applying the exact **Takátsy & Kovács (2020) PRD 102, 028501 (`arXiv:2007.01139`)** junction condition $y(r_d^+) - y(r_d^-) = -4\pi r_d^3 (\varepsilon_q - \varepsilon_h) / [m(r_d) + 4\pi r_d^3 P(r_d)]$. *(Audit fix: an initial draft used the incomplete Postnikov et al. 2010 Eq. 15 denominator $m(r_d)$, omitting $+4\pi r_d^3 P(r_d)$; fixing it shifted sharp-1PT `Lambda` at $M=1.85\,M_\odot$ from `32.7550` to **`32.5519`** [`-0.62%`], leaving `dL135` completely unchanged since $1.35\,M_\odot$ stars are purely hadronic, and updating all 9 affected `Lt_155_120`/`dLt_155_120` entries for `non=3.20, 3.35` by $\le 0.14$.)* `solve_radial_f0_hz` solves the exact Chandrasekhar / Chanmugam / Gondek–Haensel–Zdunik first-order $(\xi = \delta r/r, \Delta P)$ ODE with RK4 shooting over $\omega^2$ (including $\omega^2 < 0$ to detect instability), applying exact Pereira et al. (2018) junction conditions at $r_d$: $[\Delta P]=0$ and $[\xi_r]=(\Delta P/r_d)(1/P'_+ - 1/P'_-)$ (**rapid** equilibrium conversion) or $[\xi_r]=0$ (**slow** frozen conversion).

**Validation benchmarks:**
- **Kokkotas & Ruoff (2001) polytrope ($K=100, \Gamma=2$):** $M=1.40016\,M_\odot$, $R=14.1544\text{ km}$, $k_2=0.07389$, $\Lambda=740.81$, $f_0=1442.55\text{ Hz}$ (ref $\sim 1442\text{ Hz}$); $M_{\max}=1.63727\,M_\odot$, $f_0(M_{\max})=12.81\text{ Hz}$.
- **CompOSE `eos.mr` & Huang+22 Table I (12 models):** CompOSE `M_max` agrees to $0.014\text{–}0.27\%$ (SFHo's published `eos.mr` terminates early at $1.976\,M_\odot$; our $2.0586\,M_\odot$ matches published SFHo $2.059\,M_\odot$). Against all 12 models of `2203.04528` Table I: $\max|\Delta R|=0.017\text{ km}$, $\max|\Delta\Lambda/\Lambda|=0.50\%$.
- **Exact zero-mode theorem at $M_{\max}$:**
  - Smooth `QHC19B` ($M_{\max}=2.06689\,M_\odot$): $f_0 = 25.52\text{ Hz} \approx 0$.
  - Sharp Maxwell 1PT ($n_{\rm on}=3.30, \Delta n=0.35, c_{s,q}^2=0.70$, $M_{\max}=2.07972\,M_\odot$, $r_d=7.570\text{ km}$): $f_0^{\rm rapid} = 20.47\text{ Hz} \approx 0$, while $f_0^{\rm slow} = 750.02\text{ Hz} > 0$ (confirming the exact kinetics theorem).

### 3.3 Exact `QHC19B` vs `Togashi` Stellar Curves

| $M$ [$M_\odot$] | $n_c^{\rm Tog}/n_0$ | $R_{\rm 19B}-R_{\rm Tog}$ [km] | $\Delta\Lambda/\Lambda$ [%] | $f_0^{\rm Tog}$ [Hz] | $f_0^{\rm 19B}$ [Hz] | $\Delta f_0$ [Hz] |
|---:|---:|---:|---:|---:|---:|---:|
| 1.250 | 2.95 | $+0.0095$ | $+0.76\%$ | 3478 | 3531 | $+52.4$ |
| 1.300 | 3.03 | $+0.0122$ | $+0.98\%$ | 3454 | 3516 | $+62.0$ |
| 1.350 | 3.11 | $+0.0154$ | $+1.24\%$ | 3427 | 3498 | $+71.4$ |
| 1.375 | 3.15 | $+0.0172$ | $+1.38\%$ | 3412 | 3487 | $+75.6$ |
| 1.600 | 3.54 | $+0.0381$ | $+3.15\%$ | 3235 | 3315 | $+80.6$ |
| 1.800 | 3.98 | $+0.0528$ | $+4.47\%$ | 2987 | 2929 | $-58.0$ |
| 1.900 | 4.25 | $+0.0386$ | $+3.10\%$ | 2815 | 2549 | $-266.0$ |
| 1.950 | 4.41 | $+0.0108$ | $+0.43\%$ | 2711 | 2272 | $-439.7$ |
| 2.000 | 4.58 | $-0.0550$ | $-5.78\%$ | 2589 | 1903 | $-686.5$ |

Note the sharp physical insight at $M=1.95\,M_\odot$: even where $R_{\rm 19B} > R_{\rm Tog}$ by $+0.011\text{ km}$, $f_0^{\rm 19B}$ is already **$-439.7\text{ Hz}$ lower**, driven by proximity to $M_{\max}=2.0668\,M_\odot$ (vs `Togashi` $2.2252\,M_\odot$).

Reference quantities at $M_{\rm eff} = 0.730\,M_{\rm tot}$ for $(2.50, 2.70, 2.75)\,M_\odot$, i.e. $(1.825, 1.971, 2.0075)\,M_\odot$:

| EOS | $M_{\max}$ [$M_\odot$] | $M_{\rm thres}$ [$M_\odot$] | $R(M_{\rm eff})$ [km] | $f_0(M_{\rm eff})$ [Hz] | $\tilde{\Lambda}_{1.55,1.20}$ | $\delta\tilde{\Lambda}_{1.55,1.20}$ |
|---|---:|---:|---|---|---:|---:|
| `Togashi` | 2.2252 | 3.011 | `(11.420, 11.264, 11.208)` | `(2948, 2662, 2569)` | 357.29 | 65.11 |
| `QHC19B` | 2.0668 | 2.954 | `(11.472, 11.254, 11.137)` | `(2851, 2129, 1838)` | 361.76 | 64.56 |
| `QHC19D` | 2.2762 | 3.040 | `(11.581, 11.537, 11.519)` | `(3438, 3265, 3190)` | 363.88 | 63.83 |
| `QHC21AT` | 2.1332 | 3.044 | `(11.901, 11.750, 11.680)` | `(2782, 2253, 2095)` | 424.48 | 66.15 |
| `QHC21DT` | 2.3162 | 3.104 | `(11.962, 11.996, 11.997)` | `(3971, 3498, 3328)` | 403.15 | 61.89 |

*(Here $M_{\rm thres} = (-3.606\,GM_{\max}/(c^2 R_{1.6}) + 2.38)M_{\max}$ is the Bauswein, Baumgarte & Janka 2013 PRL 111, 131101 Eq. (1) relation, with $\sim\pm 0.05\,M_\odot$ EOS scatter.)*

---

## 4. Calibration and Cross-Validation of the Post-Merger $f_2$ Proxy

To map cold TOV sequences of 84 matched weak 1PTs onto post-merger $f_2$ shifts without running 84 new 3D GRHD simulations, we calibrate a differential radius proxy on the 12 published `QHC`–`Togashi` NR pairs sharing the same `WhiskyTHC` + $\Gamma_{\rm th}=2.0$ setup (`2203.04528` + `2407.09446`):
$$\Delta f_2(M_{\rm tot}) = S_R \left[R_{\rm EOS}(\alpha_M M_{\rm tot}) - R_{\rm Togashi}(\alpha_M M_{\rm tot})\right], \qquad \alpha_M = 0.730,\quad S_R = -293.1\text{ Hz/km}, \quad \text{RMSE} = 34.6\text{ Hz}.$$
The corresponding absolute dynamical-frequency fit across all 18 runs is $f_2 = 196.7 + 63403.6\sqrt{M_{\rm tot}/R(M_{\rm eff})^3}$ (in km$^{-3/2}M_\odot^{1/2}$ units), with **RMSE $= 27.3\text{ Hz}$**.

**Independent cross-validation vs Blacker & Bauswein (2025, `2406.14669`) Eq. (2):** Evaluating $n=33$ weak sharp-Maxwell 1PTs on `SFHo` and `DD2` at $1.35+1.35\,M_\odot$ gives:
- Mean bias (`proxy - BB25`) $= -24.5\text{ Hz}$, RMS diff $= 114.3\text{ Hz}$.
- Fitting BB25 Eq. (2) directly against $\Delta R(M_{\rm eff}=1.971\,M_\odot)$ gives a shallower slope $S_R^{\rm BB25} = -119.9\text{ Hz/km}$ (RMSE $= 77.3\text{ Hz}$), reflecting CFC+SPH vs full-GR `WhiskyTHC` and finite-$T$ `effPT` differences.
- **Slope sensitivity on `SFHo`:** Under the shallower BB25 slope ($-119.9\text{ Hz/km}$), matching `+55 Hz` requires $\Delta R \approx -0.461\text{ km}$, which **no** `SFHo` weak 1PT in our scan ($n_{\rm on}\in[3.10, 3.50]$, $\Delta n\in[0.10, 0.35]$, $c_{s,q}^2\in[0.55, 1.00]$) reaches while staying above $M_{\max}=2.00\,M_\odot$ (deepest is $n_{\rm on}=3.50, \Delta n=0.35, c_{s,q}^2=0.70$: $M_{\max}=2.041$, $\Delta R=-0.274\text{ km}$, giving $+80\text{ Hz}$ at `-293 Hz/km` or $+33\text{ Hz}$ at `-119.9 Hz/km`). Under `-293 Hz/km`, `SFHo` reproduces the exact same dichotomy as `Togashi` ($n_{\rm on}=3.10, \Delta n=0.20, c_{s,q}^2=0.55$: $M_{\max}=2.010$, $\Delta R=-0.180\text{ km}$, $+53\text{ Hz}$, $f_0^{\rm rapid}=1765\text{ Hz}$; $n_{\rm on}=3.30, \Delta n=0.35, c_{s,q}^2=0.70$: $M_{\max}=2.063$, $\Delta R=-0.194\text{ km}$, $+57\text{ Hz}$, $f_0^{\rm rapid}=2215\text{ Hz}$).

---

## 5. Complete $f_2$-Matched Weak Prompt 1PT Families (84 Models on `Togashi`)

Target at $M_{\rm tot}=2.70\,M_\odot$ ($M_{\rm eff}=1.971\,M_\odot$): $\Delta f_2 = +55\text{ Hz}$ ($\Delta R_{\rm target} = -0.1877\text{ km}$), $n_{\rm on} \ge 3.20\,n_0 > n_c^{\rm Tog}(1.375)=3.15\,n_0$ so inspiral stars remain purely hadronic. Every sharp Maxwell model was secant-refined to $\Delta f_2(2.70) \in [+53.46, +55.28]\text{ Hz}$ (`std=0.51 Hz`) and passes the leak-free check $\Delta\Lambda_{1.35}/\Lambda_{1.35}^{\rm QHC19B} \in [-1.27\%, -1.22\%]$ (residual `0.05%` at $3.20\,n_0$ is from PCHIP knot density just above $3.108\,n_0$). Smooth Gibbs-like models span $\Delta f_2(2.70)\in[+53.40, +55.37]\text{ Hz}$ (`std=0.52 Hz`) and $\Delta\Lambda_{1.35}/\Lambda_{1.35}^{\rm QHC19B} \in [-1.28\%, +0.14\%]$ (because $w=0.50\,n_0$ begins softening at $n_1=2.95\,n_0 < 3.108\,n_0$ for $n_{\rm on}=3.20\,n_0$).

### 5.1 Summary by Transition Sharpness and Quark Stiffness (Fig. 2)

| Family | $c_{s,q}^2$ | $N$ | $M_{\max}$ [$M_\odot$] | $M_{\rm thres}$ [$M_\odot$] | $\Delta f_2(2.50)$ [Hz] | $\Delta f_2(2.75)$ [Hz] | $f_0^{\rm rapid}(1.971)$ [Hz] | $f_0^{\rm slow}(1.971)$ [Hz] |
|---|---:|---:|---|---|---|---|---|---|
| Sharp Maxwell | 0.55 | 7 | `[2.021, 2.051]` | `[2.925, 2.937]` | `[0.0, +23.7]` | `[+76.1, +109.2]` | `[1718, 2133]` | `[2216, 2352]` |
| Sharp Maxwell | 0.70 | 7 | `[2.059, 2.127]` | `[2.944, 2.966]` | `[0.0, +43.1]` | `[+59.3, +86.5]` | `[1864, 2571]` | `[2627, 2907]` |
| Sharp Maxwell | 0.85 | 7 | `[2.098, 2.196]` | `[2.962, 2.991]` | `[0.0, +54.2]` | `[+53.8, +79.2]` | `[1949, 2844]` | `[2796, 3352]` |
| Sharp Maxwell | 1.00 | 7 | `[2.135, 2.259]` | `[2.978, 3.009]` | `[0.0, +60.6]` | `[+50.2, +76.2]` | `[2003, 3031]` | `[2911, 3679]` |
| Smooth Gibbs ($w=0.25,0.50$) | 0.55 | 14 | `[2.020, 2.051]` | `[2.924, 2.937]` | `[-0.1, +23.7]` | — | `[1748, 2134]` | same (smooth) |
| Smooth Gibbs ($w=0.25,0.50$) | 0.70 | 14 | `[2.059, 2.127]` | `[2.944, 2.966]` | `[-0.3, +43.1]` | — | `[1837, 2568]` | same |
| Smooth Gibbs ($w=0.25,0.50$) | 0.85 | 14 | `[2.097, 2.196]` | `[2.962, 2.991]` | `[-0.3, +54.2]` | — | `[1956, 2837]` | same |
| Smooth Gibbs ($w=0.25,0.50$) | 1.00 | 14 | `[2.134, 2.259]` | `[2.978, 3.010]` | `[-0.3, +60.7]` | — | `[2020, 3039]` | same |
| **`QHC19-soft` (`QHC19B`)** | — | — | **2.067** | **2.954** | **NR `-57` / prox `-15`** | **NR `+30` / prox `+24`** | **2129** | — |
| **`Togashi` baseline** | — | — | **2.225** | **3.011** | **0** | **0** | **2662** | — |

Of the 84 matched models, **19/28 sharp** and **38/56 smooth** satisfy $M_{\max} \ge 2.08\,M_\odot$ (all $c_{s,q}^2 \ge 0.85$ and the lower-$n_{\rm on}$ $c_{s,q}^2 = 0.70$ models). Every single sharp Maxwell model has **strictly monotonic** $M_{\max}, \Delta f_2(2.50), \Delta f_2(2.75), f_0^{\rm rapid}, f_0^{\rm slow}$ in both $n_{\rm on}$ and $c_{s,q}^2$. Representative endpoints (`non=3.20` and `non=4.10`):
- `non=3.20`: `cs2=0.55` ($\Delta n=0.099$, $M_{\max}=2.051$, $\Delta f_2=(+23.7,+54.4,+76.1)$, $f_0=(2133,2258)$); `cs2=0.70` ($0.245$, $2.127$, $(+43.1,+54.3,+59.3)$, $(2571,2907)$); `cs2=0.85` ($0.339$, $2.196$, $(+54.2,+54.8,+53.8)$, $(2844,3352)$); `cs2=1.00` ($0.403$, $2.259$, $(+60.6,+54.4,+50.2)$, $(3031,3679)$).
- `non=4.10`: `cs2=0.55` ($0.315$, $2.021$, $(0.0,+53.6,+109.2)$, $(1718,2352)$); `cs2=0.70` ($0.391$, $2.059$, $(0.0,+53.5,+86.5)$, $(1864,2627)$); `cs2=0.85` ($0.442$, $2.098$, $(0.0,+53.8,+79.2)$, $(1949,2796)$); `cs2=1.00` ($0.481$, $2.135$, $(0.0,+54.5,+76.2)$, $(2003,2911)$).
(Full 84-model JSON archived in `submission/PC-005333/data/matched_families_results.json`.)

**Low-$n_{\rm on}$ pre-merger and high-$n_{\rm on}$ step tests (`data/supplement_checks.json`):**
- Low-$n_{\rm on} \in \{2.0, 2.3, 2.6, 2.8, 3.0\}\,n_0$ ($\Delta n\in[0.05, 0.40]$, $c_{s,q}^2\in[0.55, 1.00]$, $M_{\max}\ge 2.02\,M_\odot$): **0 models** produce both $\Delta f_2(2.50)<-5\text{ Hz}$ and $\Delta f_2(2.70)>+10\text{ Hz}$.
- High-$n_{\rm on} \in \{4.10, 4.25, 4.40\}\,n_0$: zero shift at $M_{\rm tot}=2.50\,M_\odot$ (`0.0 Hz` in exact secant matching; `+0.2..+0.3 Hz` on coarse `n_pts=24` sweep) followed by a sharp upward step (`+36.6 to +67.8 Hz`) at $2.70\,M_\odot$ once $n_c$ crosses $n_{\rm on}$.

### 5.2 Thermal Shock-Heating Suppression of $f_0$ Contrast ($n_{\rm on}=3.35\,n_0$, Fig. 3a)

Difference $f_0^{\rm 1PT} - f_0^{\rm QHC19B}$ [Hz] at $M_{\rm eff}=1.971\,M_\odot$ (rapid conversion):

| Model ($\Delta n$, $c_{s,q}^2$, $M_{\max}$) | Cold ($e_{\rm th}=0$) | $\Gamma_{\rm th}=1.60, 20$ | $\Gamma_{\rm th}=1.75, 20$ | $\Gamma_{\rm th}=2.00, 20$ | $\Gamma_{\rm th}=1.75, 35$ |
|---|---:|---:|---:|---:|---:|
| `(0.089, 0.55, 2.049)` | $-28$ | $+74$ | $+57$ | $+30$ | $-106$ |
| `(0.228, 0.70, 2.118)` | $+356$ | $+400$ | $+456$ | $+188$ | $+176$ |
| `(0.313, 0.85, 2.184)` | $+599$ | $+582$ | $+530$ | $+415$ | **$+48$** |
| `(0.374, 1.00, 2.243)` | $+760$ | $+866$ | $+788$ | $+549$ | $+514$ |

Thermal pressure leaves the soft $c_{s,q}^2=0.55$ branch completely degenerate with `QHC19-soft` ($-106$ to $+74\text{ Hz}$), and collapses even the stiff $c_{s,q}^2=0.85$ excess from $+599\text{ Hz}$ down to $+48\text{ Hz}$ at $e_{\rm th}=35\text{ MeV/baryon}$. Only ultra-stiff $c_{s,q}^2=1.00$ retains a $>500\text{ Hz}$ excess across all tested thermal states (and notice `dR_1PT - dR_QHC` is $-0.177\text{ to }-0.247\text{ km}$ because the 1PT is matched to NR $+55\text{ Hz}$ rather than `QHC19B`'s cold proxy $+15\text{ Hz}$).

---

## 6. Detector Fisher Matrices, Bayesian Model Selection, and ROC Performance

### 6.1 Post-Merger `NRPMw` & Inspiral `TaylorF2` Sensitivity (`code/nrpmw_fisher.py`, Fig. 4a)

Optimal face-on `NRPMw` post-merger benchmark (`QHC19B` $1.35+1.35\,M_\odot$, $\Lambda=384.8$, $f_2=3005\text{ Hz}$, $f_0=1250\text{ Hz}$, $t_{\rm coll}=20\text{ ms}$, `include_fusion=True`). For 3-arm triangular `ET-tri`, $S_n^{\rm eff} = S_{n,\rm 1IFO}/2.25$ ($\sum_j(F_{j,+}^2+F_{j,\times}^2)=3\sin^2 60^\circ = 9/4$); isotropic MC antenna checks yield $\langle W_L^2\rangle = 0.15968$ and $\langle W_{\rm ET}^2\rangle = 0.16009$ (exact Finn & Chernoff value `0.16000`).

| Detector | $\rho_{\rm pm}^{\rm opt}@100\text{ Mpc}$ | $D_L^{\rm opt}(\rho=10)$ [Mpc] | $\sigma_{f_2}@\rho=10$ (CRLB) [Hz] | $\sigma_{f_0}@\rho=10$ ($\mu_{\rm sb}=0.15 / 0.45$) [Hz] | $V_{\rm eff}(\rho\ge 8)$ [Gpc$^3$] | Yr for 10 ev ($R=320$) |
|---|---:|---:|---:|---|---:|---:|
| `A+` | 1.15 | 11.5 | 9.8 | 76.2 (`77 / 74`) | $1.071\times 10^{-6}$ | 29,175 |
| `NEMO` | 4.99 | 49.9 | 9.7 | 82.1 (`84 / 79`) | $8.752\times 10^{-5}$ | 357.1 |
| `CE-40` | 6.13 | 61.3 | 10.4 | 67.1 (`67 / 66`) | $1.615\times 10^{-4}$ | 193.5 |
| `CE-wb` | 6.75 | 67.5 | 11.6 | 60.6 (`60 / 61`) | $2.158\times 10^{-4}$ | 144.8 |
| `ET-tri` | 7.20 | 72.0 | 9.9 | 75.6 (`76 / 74`) | $2.584\times 10^{-4}$ | 121.0 |

*(Note: Prakash+24 `2310.06025` Bayesian `NRPMw` gives $\sigma_{f_2}\approx 18\text{ Hz}$ at $\rho_{\rm pm}=10$, $\sim 1.9\times$ the Fisher CRLB `9.86 Hz`. On the **matched** `nrpmw_fisher.py` benchmarks, `BLh 1.363@97.3 Mpc` and `DD2F 1.289@93.3 Mpc` both give $\rho_{\rm pm}=7.40$ vs NR `10.0` $\to$ **`1.351x`** [`2.466x` volume]; cross-EOS `BLQ` `93.474/72.03=1.298x` [`2.186x` volume] is slightly more conservative. Coherent optimal `ET-tri+CE-wb+CE-40` gives `11.62` at `100 Mpc`, `1.613x` `ET-tri` $\to 4.194\times$ volume; combining with `1.351x` [`1.298x`] gives $10.34\times$ [$9.17\times$] volume $\to \sim 11.7\text{ yr}$ [$13.2\text{ yr}$] at $R_{\rm BNS}=320$ or $\sim 2.2\text{ yr}$ [$2.5\text{ yr}$] at $1700\text{ Gpc}^{-3}\text{ yr}^{-1}$. Notice $\sigma_{f_0}$ is insensitive to $\mu_{\rm sb}$ because frequency/phase modulation $D_2$ dominates! For conservative Bayesian tests below, we use $\sigma_{f_2,\rm det}(\rho) = 18\,(10/\rho)\text{ Hz}$ and $\sigma_{f_0,\rm det}(\rho) = 75.6\,(10/\rho)\text{ Hz}$.)*

### 6.2 Single-Event Discriminators: D1 ($f_2$-only), D2 ($f_0$ sidebands), D3 (unequal-mass inspiral)

- **D1 ($f_2$-only, $M_{\rm tot}=2.70\,M_\odot$, $\sigma_{\rm sys}=20\text{ Hz}$, $N_{\rm MC}=50{,}000$):** $\rho_{\rm pm}=10$: AUC $=0.5039$ ($\text{TPR}@5\%=0.051$, $\text{med}\,\ln\mathcal{B}=+0.000$); $\rho_{\rm pm}=20$: `0.5090` (`0.054`); $\rho_{\rm pm}=50$: `0.5043` (`0.050`).
- **D2 ($f_0$ sidebands, $\rho_{\rm pm}=20$, Fig. 4b):** Bayesian $\ln\mathcal{B}_{\rm QHC/1PT}$ against uniform mixture of subset $K$:

| 1PT Subset ($K$) | Ideal cold ($s=1.0, \sigma_{\rm sys}=40\text{ Hz}$) AUC / TPR@5% | Realistic HMNS ($s=0.55, \sigma_{\rm sys}=166\text{ Hz}$) AUC ($\rho=20$ / $\rho=30$) |
|---|---:|---:|
| `all_1pt_rapid` (84) | `0.891` / `0.28` | `0.646` / `0.650` |
| `sharp_rapid` (28) | `0.902` / `0.31` | `0.653` / `0.653` |
| `sharp_slow` (28) | `0.982` / `0.89` | `0.872` / `0.871` |
| `smooth_gibbs` (56) | `0.887` / `0.26` | `0.648` / `0.648` |
| `high_cs2>=0.85_rapid` (14) | `0.957` / `0.67` | `0.754` / `0.758` |
| `high_cs2>=0.85_slow` (14) | `1.000` / `1.00` | **`0.981`** / **`0.983`** |
| `low_cs2=0.55_rapid` (7) | `0.830` / `0.20` | **`0.623`** / **`0.627`** |
| `low_cs2=0.55_slow` (7) | `0.926` / `0.63` | **`0.610`** / **`0.614`** |

*(Notice AUC barely improves from $\rho_{\rm pm}=20$ to $30$ because $\sigma_{\rm sys}=166\text{ Hz}$ completely dominates.)*

- **D3 (unequal-mass inspiral $1.55+1.20\,M_\odot$, exact non-spinning 3.5PN+5PN/6PN tidal `TaylorF2`):** `QHC19B` minus `Togashi`: $\Delta\tilde{\Lambda}=4.47$, $\Delta\delta\tilde{\Lambda}=0.55$.
  - `ET-tri @ 90 Mpc` ($\rho_{\rm insp}=578.0$): $\sigma_{\tilde{\Lambda}}=78.18$ (`0.057 sigma`), $\sigma_{\delta\tilde{\Lambda}}=4303.5$ (`0.00013 sigma`).
  - `CE-40 @ 90 Mpc` ($\rho_{\rm insp}=1516.2$): $\sigma_{\tilde{\Lambda}}=46.23$ (`0.097 sigma`), $\sigma_{\delta\tilde{\Lambda}}=2722.1$ (`0.00020 sigma`).
  - `CE-40 @ 40 Mpc` ($\rho_{\rm insp}=3411.5$): $\sigma_{\tilde{\Lambda}}=20.55$ (`0.218 sigma`), $\sigma_{\delta\tilde{\Lambda}}=1209.8$ (`0.00046 sigma`).

### 6.3 Multi-Event Stacking D4: $\Delta f_2(M_{\rm tot})$ Re-Centered at $2.70\,M_\odot$ (Fig. 3b)

To eliminate artificial offsets at the matched mass $M_{\rm tot}=2.70\,M_\odot$, we subtract each curve's value at $M_{\rm tot}=2.70\,M_\odot$ (`rel270`), isolating pure mass-scaling/sign-reversal power ($N_{\rm MC}=20{,}000$, uniform across $M_{\rm tot}\in\{2.50,2.60,2.70,2.75\}\,M_\odot$, $\rho_{\rm pm}=10$, $\sigma_{\rm det}=18\text{ Hz}$):

| Scenario (`QHC` vs `1PT` median [Hz]) | $\sigma_{\rm sys}$ [Hz] | $N=5$ AUC (TPR@5%) | $N=10$ AUC (TPR@5%, $P(\ln\mathcal{B}>3)$) | $N=20$ AUC (TPR@5%) |
|---|---:|---|---|---|
| `NR_f2_rel270_vs_all1pt` `[-112,-20,0,-25]` vs `[-34.6,-17.3,0,+13.5]` | 20 | `0.983` (`0.89`) | **`0.999`** (`1.00`, `0.92`) | `1.000` (`1.00`) |
| `NR_f2_rel270_vs_all1pt` | 40 | `0.926` (`0.65`) | **`0.981`** (`0.90`, `0.65`) | `0.998` (`0.99`) |
| `NR_f2_rel270_vs_all1pt` (HB26 scatter) | 102 | `0.745` (`0.25`) | `0.824` (`0.38`, `0.07`) | `0.907` (`0.59`) |
| `NR_f2_rel270_vs_lowcs055` vs `[-40.5,-20.3,0,+28.0]` | 20 | `0.989` (`0.93`) | **`1.000`** (`1.00`, `0.95`) | `1.000` (`1.00`) |
| `NR_f2_rel270_vs_lowcs055` | 40 | `0.938` (`0.70`) | `0.986` (`0.92`, `0.71`) | `0.999` (`1.00`) |
| `NR_f2_rel270_vs_lowcs055` | 102 | `0.751` (`0.25`) | `0.831` (`0.39`, `0.08`) | `0.913` (`0.61`) |
| `NR_f2mean_rel270_scaled1pt` `[-31,-17,0,+5]` vs `[-8.8,-4.4,0,+3.4]` | 20 | `0.769` (`0.28`) | `0.853` (`0.43`, `0.10`) | `0.926` (`0.64`) |
| `NR_f2mean_rel270_scaled1pt` | 40 | `0.676` (`0.16`) | `0.741` (`0.23`, `0.01`) | `0.824` (`0.36`) |
| `proxy_rel270_vs_all1pt` `[-18.2,-9.1,0,+17.9]` vs `[-34.6,-17.3,0,+13.5]` | 20 | `0.689` (`0.13`) | `0.771` (`0.22`, `0.00`) | `0.855` (`0.34`) |

At fixed `sys=20 Hz`, conditioned on isotropic detections reaching $\rho_{\rm pm}\ge 8$ at $D_L=40, 60, 80\text{ Mpc}$: `ET-tri` detection fractions are `(25.9%, 7.3%, 0.7%)`, giving `N=10` AUC `(0.999, 0.998, 0.998)`; `CE-wb` gives `(23.9%, 5.2%, 0.1%)`, `N=10` AUC `(0.999, 0.998, 0.998)`; `CE-40` gives `(17.9%, 2.8%, 0.0%)`; `NEMO` gives `(8.7%, 0.1%, 0.0%)`; `A+` yields `0.0%` at all three distances.

*(Note: un-recentered `NR_f2_vs_all1pt` gives virtually identical AUC `0.999` at `N=10, sys=20 Hz`, confirming the discrimination comes genuinely from the low-mass sign reversal and shape, not an offset at `2.70`. Cosmetic JSON note: the `bayesian_roc_results.json` key `"D4_detector_sel_100Mpc"` stores the `40, 60, 80 Mpc` grids.)*

---

## 7. Convergence Verification (`data/convergence_tables.json` & `data/bayesian_roc_results.json`)

Every numerical stage includes one resolution beyond what our conclusions rely on (`dr=0.01 km`, `df=0.25 Hz`, `n_freq=12000`, `N_MC=200000`):

### 7.1 TOV + Love + GR Radial Mode ($M=1.85\,M_\odot$, sharp 1PT: $n_{\rm on}=3.30, \Delta n=0.35, c_{s,q}^2=0.70$)

| $dr_{\max}$ [km] | $r_{\rm tol}$ | `QHC19B` $R$ [km] | `QHC19B` $\Lambda$ | `QHC19B` $f_0$ [Hz] | 1PT $R$ [km] | 1PT $\Lambda$ | 1PT $f_0^{\rm rap}$ [Hz] | 1PT $f_0^{\rm slo}$ [Hz] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.16 | $10^{-6}$ | 11.448415 | 43.1685 | 2762.79 | 11.128289 | 32.5543 | 2629.52 | 3260.68 |
| 0.08 | $10^{-7}$ | 11.448383 | 43.1691 | 2762.57 | 11.128232 | 32.5518 | 2629.32 | 3260.47 |
| 0.04 | $10^{-8}$ | 11.448407 | 43.1695 | 2762.51 | 11.128240 | 32.5518 | 2629.19 | 3260.34 |
| 0.02 | $10^{-9}$ | 11.448416 | 43.1694 | 2762.49 | 11.128254 | 32.5518 | 2629.17 | 3260.32 |
| **0.01** | $10^{-10}$ | 11.448419 | 43.1694 | 2762.50 | 11.128256 | 32.5519 | 2629.17 | 3260.32 |

### 7.2 `NRPMw` Post-Merger Fisher (`ET-tri @ 100 Mpc`) & `TaylorF2` Fisher (`ET-tri @ 90 Mpc`, `1.55+1.20`)

| `NRPMw` $(df, f_{\max})$ [Hz] | $\rho_{\rm pm}^{\rm opt}$ | $\sigma_{f_2}$ [Hz] | $\sigma_{f_0}$ [Hz] | `TaylorF2` $n_{\rm freq}$ | $\rho_{\rm insp}$ | $\sigma_{\tilde{\Lambda}}$ | $\sigma_{\delta\tilde{\Lambda}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(4.00, 5120)` | 7.20114 | 13.6908 | 105.0231 | 500 | 577.96728 | 78.1766 | 4303.20 |
| `(2.00, 6144)` | 7.20271 | 13.6889 | 104.9222 | 1500 | 578.03988 | 78.1782 | 4303.41 |
| `(1.00, 6144)` | 7.20271 | 13.6889 | 104.9222 | 3000 | 578.03777 | 78.1791 | 4303.46 |
| `(0.50, 8192)` | 7.20382 | 13.6886 | 104.9085 | 6000 | 578.03301 | 78.1798 | 4303.50 |
| **`(0.25, 8192)`** | 7.20382 | 13.6886 | 104.9085 | **12000** | 578.03233 | 78.1800 | 4303.50 |

### 7.3 Bayesian Monte Carlo Convergence (`NR_f2_vs_all1pt`, $\sigma_{\rm sys}=20\text{ Hz}$, $\rho_{\rm pm}=10$, $N=10$)

| $N_{\rm MC}$ | 500 | 2,000 | 10,000 | 50,000 | **200,000** |
|---|---:|---:|---:|---:|---:|
| ROC AUC | 0.99847 | 0.99867 | 0.99873 | 0.99860 | 0.99867 |
| TPR@FPR=5% | 0.99400 | 0.99350 | 0.99610 | 0.99542 | 0.99567 |
| med $\ln\mathcal{B}_{\rm QHC/1PT}$ | $+10.3613$ | $+10.1490$ | $+10.1650$ | $+10.2285$ | $+10.2285$ |

*(Note: Section 7.2 `NRPMw` uses default `sig_f2=13.69` at `SNR=7.20`, matching `9.86 Hz` scaled to `SNR=10`!)*

---

## 8. Explicit Caveats and Separation of Exact Results vs Proxies

1. **No new 3D GRHD simulations:** Public `CoRe` GitLFS returned HTTP 403 (not bypassed). All EOS, TOV, Love-number, radial-mode, `NRPMw` Fisher, `TaylorF2` Fisher, antenna-pattern, and Bayesian/ROC numbers are **exact**; the mapping from 84 weak-1PT TOV sequences to $\Delta f_2(M_{\rm tot})$ relies on the differential radius proxy ($\text{RMSE}=34.6\text{ Hz}$ on `H22+H25`, $\text{RMS}=114.3\text{ Hz}$ vs `BB25`). Notice `QHC19-soft`'s unshifted cold proxy gives `[-15.2, +2.9, +20.9] Hz` vs NR `F_2` `[-57, +55, +30] Hz` (missing the sharp low-mass dip and turnover, likely due to dynamical core bounce, thermal pressure, and spectral peak-selection effects!). That gap is why Table 6.3 explicitly reports `NR F_2`, `NR f_{2,mean}`, **and** `proxy_rel270` separately (`AUC=0.999` vs `0.853` vs `0.771` at $N=10, \sigma_{\rm sys}=20\text{ Hz}$).
2. **Spectral definition sensitivity ($F_2$ vs $f_{2,\rm mean}$):** `QHC19-soft`'s dramatic `-57 -> +55 Hz` reversal appears in the dominant spectral peak $F_2$, whereas $f_{2,\rm mean}$ shifts by only `-17 -> +14 -> +19 Hz` (`AUC=0.853` at $N=10$).
3. **Cold barotrope + $\Gamma_{\rm th}$ vs full 3D finite-$T$ microphysics:** Our thermal check omits finite-$T$ shift of the phase-coexistence boundary $P_t(T)$, non-barotropic entropy/composition gradients, differential rotation, and neutrino/magnetic-field viscosity (note `2407.09446` explicitly notes MHD/viscous shifts can reach tens of Hz).
4. **Smooth Gibbs-like overshoot at $c_{s,q}^2=1.00$:** **6 of 56** smooth models (`w=0.25: non=3.20 [1.524], 3.35 [1.314]`; `w=0.50: non=3.20 [1.509], 3.35 [1.427], 3.50 [1.234], 3.65 [1.015]`) exhibit a narrow cubic-Hermite overshoot $c_s^2\in[1.015, 1.524]$ in the tabulated transition interval matching the causal boundary $c_{s,q}^2=1.00$ (3 additional `w=0.25` $c_{s,q}^2=1.00$ models show `1.001` rounding on dense query). All 28 sharp Maxwell models and all 50 remaining smooth models (including all 42 with $c_{s,q}^2\le 0.85$) are strictly causal ($c_s^2 \le 1.00$).
5. **Hadronic-baseline anchoring & mass-measurement uncertainty:** Our Bayesian stacking fixes the baseline to `Togashi` with known component masses and assumes uncorrelated systematic errors across events; in reality, correlated EOS/hadronic-baseline uncertainty (e.g., `2606.08522` $\sigma_{f_2}\simeq 102\text{ Hz}$) and soft hadronic slopes (`2609.16330`) substantially reduce discriminating power (from `AUC=0.999` at `20 Hz` to `0.824` at `102 Hz` for $N=10$).
6. **Narrowband detectors & NR SNR calibration:** Our `V_eff` uses broadband `bilby` PSDs (`ET-D`, `CE-40`, `CE-wb`, `NEMO`, `A+`) and raw `NRPMw`, which underpredicts Prakash+24's NR-injected SNR by `1.351x` on matched `BLh`/`DD2F` (`1.298x` cross-EOS `BLQ`). Dedicated narrowband kHz configurations (e.g., CE-20 cited in `2203.04528` via Srivastava et al. 2022) and multi-detector coherent networks substantially reduce wait times.
7. **Standard formulas not re-opened from raw arXiv `.tex`:** Classic formulas cited from standard literature include Takátsy & Kovács (2020) PRD 102, 028501 / `arXiv:2007.01139` (exact sharp-Maxwell `y(r)` junction, correcting Postnikov et al. 2010 PRD 82, 024016 Eq. 15), Pereira et al. (2018) (`xi_r` junction), Kokkotas & Ruoff (2001) (polytrope benchmark), Bauswein, Baumgarte & Janka (2013) PRL 111, 131101 Eq. (1) ($M_{\rm thres}$), Buonanno et al. (2009) & Wade et al. (2014) PRD 89, 103012 Eq. (6)–(7) (`TaylorF2` 3.5PN + tidal terms), Finn & Chernoff (1993) (`<W^2>=4/25`), and Srivastava et al. (2022) (cited inside `2203.04528`).

---

## 9. Opened Primary Sources & Self-Contained Reproduction

**Primary arXiv `.tex` sources opened and verified locally:**
1. `2203.04528` — Yong-Jia Huang et al., *Merger and post-merger of binary neutron stars with a quark-hadron crossover equation of state*, PRL 129, 181101 (2022).
2. `2205.09112` — Matteo Breschi et al., *Kilohertz Gravitational Waves From Binary Neutron Star Mergers: Numerical-relativity Informed Postmerger Model*, PRD 109, 064009 (2024) + verbatim `nrpmw.py` coefficients from `matteobreschi/bajes`.
3. `2310.06025` — Aviral Prakash et al., *Detectability of QCD phase transitions in binary neutron star mergers: Bayesian inference with the next generation gravitational wave detectors*, PRD 109, 103008 (2024).
4. `2406.14669` — Sebastian Blacker & Andreas Bauswein, *Comprehensive survey of hybrid equations of state in neutron star mergers and constraints on the hadron-quark phase transition*, PRD 112, 123041 (2025).
5. `2407.09446` — Sudipta Hensh et al., *Neutron-quark stars: Discerning viable alternatives for the higher-density part of the equation of state of compact stars*, ApJL 991, L12 (2025).
6. `2408.10298` — Yuki Fujimoto et al., *Signature of hadron-quark crossover in binary-neutron-star mergers*, PRD 111, 063054 (2025).
7. `2503.23047` — Sagnik Chatterjee et al., *Distinct Signatures of the Nature of Phase Transition in Binary Neutron Star Mergers*, PRD 113, 123009 (2026).
8. `2508.10698` — P. Hammond et al., *Investigating the Impact of Higher-Order Phase Transitions in Binary Neutron-Star Mergers*, PRD 113, 044057 (2026).
9. `2606.08522` — Yong-Jia Huang & Luca Baiotti, *Post-Merger Gravitational-Wave Uncertainties of Binary Neutron Stars under Multi-Messenger EOS Constraints*, CQG 43, 165006 (2026).
10. `2609.16330` — Wei Sun, Grant J. Mathews & Atul Kedia, *Neutron Star Merger Universality Relations for a Quark–Hadron Crossover Equation of State*, arXiv:2609.16330 (2026).

**Archived deliverables under `submission/PC-005333/`:**
- `code/`: `eos_and_tov.py`, `build_matched_families.py`, `convergence_checks.py`, `supplement_checks.py`, `nrpmw_fisher.py`, `gw_bayesian_roc.py`, `make_figures.py`
- `data/`: `eos/` (14 CompOSE EOS directories), `psd/` (6 PSD/ASD files), `nr_literature_benchmarks.json`, `matched_families_results.json`, `convergence_tables.json`, `supplement_checks.json`, `bayesian_roc_results.json`
- `figures/`: `fig1_eos_tov.png`, `fig2_df2_scaling_and_f0.png`, `fig3_thermal_and_stacking_roc.png`, `fig4_detectors_and_single_event_auc.png`

**Exact reproduction command (1 CPU core, `< 1 GB` RAM):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Fast verification of sharp Maxwell refresh + all downstream analyses + figures (~22 min total):
python3 -u submission/PC-005333/code/build_matched_families.py --refresh-sharp
python3 -u submission/PC-005333/code/convergence_checks.py
python3 -u submission/PC-005333/code/supplement_checks.py
python3 -u submission/PC-005333/code/gw_bayesian_roc.py
python3 -u submission/PC-005333/code/make_figures.py
# Or full EOS+smooth+sharp rebuild from scratch (omit --refresh-sharp; ~25-35 min with coarse bracket scan).
# Quick sanity benchmarks (~15 s):
python3 -u submission/PC-005333/code/eos_and_tov.py
python3 -u submission/PC-005333/code/nrpmw_fisher.py
```
