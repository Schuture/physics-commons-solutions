# PC-011337: Identifying Gluon Saturation via the Small-Angle Transition in Far-Forward Nucleon Energy Correlators

**Recommended verdict:** `partial` (quantitative analytic/numerical rcBK + Pythia 8.319 event-level answer; independent cluster/hybrid hadronization engines, native folded-GLR nonlinear multi-gluon ISR showering, and detector simulation/unfolding remain outside scope).

**Reproducible pipeline:** `bash submission/PC-011337/run_all.sh` (total runtime ~11.5 min on 1 CPU core: `nec_cgc_parton.py` 105.8 s, `pythia_nec_study.py` 584.2 s, `qs_identifiability.py` < 1 s; `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, `PYTHONUSERBASE="$PWD/.local"` with `pythia8mc==8.319.0`; zero NaN/inf; 4-momentum conservation checked over `(E, px, py, pz)` for `i < 200` gives `max_ep_err = 1.34e-10`).

---

## Executive Summary

Does the hadron-level far-forward Breit-frame nucleon/nuclear energy correlator (NEC) $\theta^2 \Sigma(Q^2, x_B, \theta)$ in $e+\mathrm{Au}$ versus $e+p$ DIS retain a measurable suppression-to-plateau transition that yields a quantitative determination of $Q_s(x_B, A)$?

**No for the inclusive, charged, meson, baryon-veto, $E_h < Q$, $E_h < Q/2$, and $p_T$-cut NEC at EIC ($\sqrt{s}=89, 140$ GeV), HERA ($318$ GeV), LHeC ($1300$ GeV), and FCC-eh ($3464$ GeV)** — within Pythia 8.319 Lund string hadronization, **three** compounding mechanisms defeat the extraction:

1. **Kinematic small-angle barrier (already at parton level, `nec_cgc_parton.py`):** In the exact small-angle LL CGC formula of Liu–Liu–Pan–Yuan–Zhu (`2301.01788` SM Eqs. (9), (12), (14)), the active-quark rapidity cut forces $\xi_{\rm cut} = 1/2$ and $k_t = \frac{1-\xi}{2\xi} Q\theta \le Q\theta/2$. Evaluating the plateau asymptote at $\theta_{\max} = 40.0\text{ rad}$ (eliminating the $\theta_{\max}=4.0\text{ rad}$ truncation bias), the true LL half-plateau sits at $\theta_{1/2}(\mathrm{Au}) = (3.12\text{–}5.07)\,Q_s/Q$ across all 23 facility points, with $\partial\ln\theta_{1/2}/\partial\ln Q_s$ falling from `0.696` at $x_B=3\times10^{-3}$ to `0.299` at $x_B=10^{-6}$. **Only `HERA_318` ($x_B=3\times10^{-3}, Q^2=100\text{ GeV}^2$) satisfies $\theta_{1/2}(\mathrm{Au}) \le 0.5\text{ rad}$ (`0.462 rad`)**; every EIC 140 GeV point with $x_B\le 3\times10^{-3}$ has $\theta_{1/2}(\mathrm{Au}) = 0.920\text{–}7.432\text{ rad}$, and **6 of 23 scan points exceed $\theta = \pi$** (never completing the LL transition within the physical hemisphere).
2. **Color-octet string flooding *plus* $2k^0 \ge Q$ hard-quark feed-down (`pythia_nec_study.py`):**
   - Because the incoming small-$x$ gluon is a color octet, Lund fragmentation of the color-connected $q\bar q$–remnant system floods $\theta \in [0.10, 0.25]\text{ rad}$ with **`bg_p/sig_p = 45–152×` (`bg_au/sig_au = 97–571×`)** relative to the $2E_q < Q$ hard pair across EIC–FCC-eh, driving the surviving suppression fraction $D_{\rm surv} = (1-R_{\rm had})/(1-R_{\rm det})$ down to **`-0.052` to `0.109`** for `had_EQ2`.
   - Event-by-event decomposition of `had_EQ2` into (`both hard 2k^0 < Q`) versus (`at least one hard 2k^0 >= Q`) reveals a second universal dilution channel: **in color-octet events, `67.7–95.3%` of `had_EQ2` energy comes from fragmented $2k^0 \ge Q$ quarks (and `98.1–100.0%` in color-singlet events!)**. At $Q_s^A = 5.0\text{ GeV}$ ($Q=10\text{ GeV}$, GBW), pure `both 2k^0 < Q` singlet events recover the hard dip (`R(lt)=0.251` vs `Rh_det=0.218`), yet `2k^0 >= Q` feed-down lifts total `had_EQ2_singlet` to `0.858` — while **on the very same pure `both 2k^0 < Q` events, color-octet string fragmentation alone drives `R(lt)` from `0.251` up to `0.915`**, proving Lund string flooding is genuine and irreducible even if $2k^0\ge Q$ events were vetoed.
   - Inside `[0.10, 0.25]` with $2k^0 < Q$, every signal particle obeys $p_T = E\sin\theta \le \frac{Q}{2}\sin(0.25)$ (`0.39 GeV` at EIC $Q=3.16\text{ GeV}$; `1.24 GeV` at LHeC $Q=10\text{ GeV}$), and at the saturation onset $\theta \sim Q_s/Q$, $p_T \lesssim Q_s/2 \approx 0.74\text{–}1.26\text{ GeV}$ independently of $\sqrt{s}$ (note that near $\theta_{1/2}\approx (3.1\text{–}5.1)Q_s/Q$, signal $p_T$ can exceed $Q_s/2$). Even at $Q_s^A=5.0\text{ GeV}$ ($Q=10\text{ GeV}$), octet `had_EQ2` remains `0.914 ± 0.004` ($D=0.110 \pm 0.006$, `bg_p=66.7×`, `bg_au=526.6×`) and `had_EQ2_pt05` remains `0.867 ± 0.011` ($D=0.169$).
3. **Systematics & color-topology degeneracy (`qs_identifiability.py`):** At EIC 140 GeV ($x_B=10^{-3}, Q^2=10\text{ GeV}^2$), the symmetric variation half-range across 11 remnant/Lund/FSR/CR/ISR variants is $\sigma_{\rm sym} = 0.0104$ (`had_all`) and $0.0152$ (`had_EQ2`), while switching color topology (`octet → singlet`) shifts `had_all` `0.962 → 0.805` (`0.157`, `15.1×` $\sigma_{\rm sym}$) and `had_EQ2` `0.962 → 0.835` (`0.127`, `8.4×` $\sigma_{\rm sym}$), swamping the $c_A=1.0\to0.5$ saturation shift (`0.962 → 0.984` and `0.962 → 0.983`). At high energy, `|R_sing - R_oct|` shrinks or flips sign (`+0.014` to `+0.102` at LHeC/FCC-eh) because `2k^0>=Q` feed-down dominates `singlet`.
4. **Narrow exception — charm-tagged ($D$-meson) NEC:** Disabling only weak decays of ground-state charm hadrons (allowing $D^*\to D\pi$ and light resonance decays) **eliminates octet-string flooding (`bg_p/sig_p = 0.84–1.19×` on `had_charm`, `1.89–2.05×` on `had_charm_EQ2`)**. However, $m_c=1.4\text{ GeV}$ closes `had_charm_EQ2` at EIC ($Q=3.16\text{ GeV}$, `cnt_p=0`) and suppresses the parton-level contrast (`R_charm(0.2) = 0.728` vs `R_full(0.2) = 0.511` at `318 GeV, Q^2=100`). At `LHeC_1300` ($Q=10\text{ GeV}, x_B=10^{-4}, N=30\text{k}$), `had_charm_EQ2` gives **`0.915 ± 0.056`** vs deterministic `R_det = 0.805` (`D = 0.437 ± 0.287`, `cnt = 744/644`), consistent with disabling all hadron decays (`0.916 ± 0.062`, `D = 0.430 ± 0.316`).

These results reinforce and generalize `2609.04964` (which advocated global hadronic recoil $C_T$, yielding unfolding $D_{\rm TV}=0.068\text{–}0.073$ across four hadronization models).

---

## 1. Literature Context & Exact Relation to Prior Work

| Source | Status in our check | Key content verified / relation to this work |
|---|---|---|
| Liu, Liu, Pan, Yuan & Zhu, *PRL* **130**, 181901 (2023), `arXiv:2301.01788` | Full `beam-eec.tex` + `sm.pdf` pp. 1–3 + Fig. 5 PDF opened | Defines Breit-frame NEC (`eq:eec-def1`), LL CGC (`eq:feecx`–`eq:Asmall-x`, SM Eq. (14)), exact full dipole (SM Eqs. (3)–(4) with $2k^0<Q$), and $\xi_{\rm cut}=1/2$ (SM Eqs. (9), (12)). Assumes energetic remnants do not hit $\theta>0.1$. We reproduce Fig. 5 to $\pm0.01\text{–}0.03$ (both Fig. 5 curves reach $\sim1.10$ at $\theta=1.0$). |
| Ke, Liu, Shi, Wang & Zhou (2026), `arXiv:2609.04964` | Full `main.tex` + Fig. 3 PDF opened | Exclusive `eHIJING` with folded GLR nonlinear ISR ($x_{\rm sw}=0.01, C_{\rm nl}=5$), PYTHIA/HERWIG 7/AHADIC++/JETSCAPE. Reports strong NEC dilution at $18\times110\text{ GeV}$ ($0.002<x_B<0.004, 15\le Q^2<23\text{ GeV}^2$) and proposes global recoil $C_T$ ($D_{\rm TV}=0.068\text{–}0.073$ for $e+\mathrm{Au}$, `0.0023–0.0045` for $e+p$ closure). Note source discrepancy: Eq. `eq:energy-angular` prose/caption write $\theta\widehat\Sigma(\theta)$, whereas Fig. 3 y-axis (`neec_hadron_vs_hard_unit_area.pdf`) reads `Normalized θ² Σ̂(θ)`. |
| `arXiv:2612.00729` | `main_v2.tex` lines 2065–2180 opened | Reviews NEC saturation probe, notes $\sqrt{s}=318\text{ GeV}$ exceeds EIC max $\sim140\text{ GeV}$. |
| Moult & Zhu (2025), `arXiv:2506.09119` | Metadata/web summary only | Review *"Energy Correlators: A Journey From Theory to Experiment"*. |
| Kang, Kao, Li & Penttala (2026), `arXiv:2603.02300` | Metadata/web summary only | One-point energy correlator (OPEC) in small-$x$ DIS within CGC. |
| Mäntysaari, Shi, Tawabutr & Tong (2026), `arXiv:2608.10955` | Metadata/web summary only | Gluonic NECs and fracture functions for CGC. |
| Pan (2026), `arXiv:2611.35376` | Metadata/web summary only | *"Energy-weighted inclusive DIS at NLO in the CGC"* (partonic NLO). |
| Gao, Li & Zhu (2025), `arXiv:2509.17596`; Huang, Tong & Wang (2025), `arXiv:2508.08516` | Metadata/web summary only | Spin-dependent energy correlators and light-quark dipole NEC operators at EIC. |

---

## 2. Part 1 — Exact Parton-Level rcBK & GBW NEC Calculations (`nec_cgc_parton.py`)

### 2.1 Numerical Method & Convergence
We solve the Balitsky running-coupling BK equation with the AAMQS MV-like initial condition ($x_0=0.01, \gamma=1.119, \Lambda=0.241\text{ GeV}, C^2=7.2, n_f=3, Q_{s0}^2=c_A A^{1/3}0.168\text{ GeV}^2, A=197, c_A\in\{0.5,1.0\}$), using RK4, smooth $C^\infty$ IR-frozen $\alpha_s(r)$ ($\alpha_{\max}=0.7$), and exact $r_1\le r_2$ symmetry. The Hankel transform $F_g(x, g_t)$ uses a log-log cubic spline of $-\ln S(r)$ and $J_0$-zero panel quadrature with Euler tail acceleration. For the full dipole (SM Eqs. (3)–(4)), we use the exact smooth $k_t$-Jacobian on $(0, \sin\theta\sqrt{Q^2/4 - m_f^2})$ with $|du/d\theta|_{k_t} = k_t\csc^2\theta(a/(k^0 Q))$, removing both the $2k^0<Q$ GL staircase and the massive-quark double root.

**rcBK grid convergence (Au, $c_A=1.0$):**

| $(N_r, N_\phi, \Delta Y)$ | $Q_s(Y=2.0)$ [GeV] | $Q_s(Y=4.6)$ [GeV] | $S(r=1, Y=4.6)$ |
|---|---:|---:|---:|
| (100, 16, 0.080) | 1.56581 | 1.97737 | 0.449781 |
| (160, 24, 0.040) [prod] | 1.56259 | 1.97568 | 0.449523 |
| (220, 32, 0.020) | 1.55989 | 1.97029 | 0.450656 |

**LL CGC quadrature convergence (`PRL_fig4L_105GeV`, Au):** `(24,24,12)` → ratio(0.2/0.8)=`0.140715`; `(48,48,20)` [prod] → `0.140513`; `(80,72,28)` → `0.140512` (`[0.00569, 0.02350, 0.07753, 0.16725]` at $\theta=0.1,0.2,0.4,0.8$). At $\theta_{\max}=40.0$, `(40,40,16)` vs `(64,64,20)` agree to `2.7–4.2e-5`.

### 2.2 Saturation Scales $Q_s(x)$ [GeV] ($S(\sqrt{2}/Q_s)=e^{-1/2}$)

| $x$ | $Y$ | rcBK $p$ | rcBK Au ($c_A=1.0$) | rcBK Au ($c_A=0.5$) | GBW $p$ | GBW Au |
|---|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 0.00 | 0.500 | 1.369 | 0.917 | 0.599 | 1.339 |
| $3\times10^{-3}$ | 1.20 | 0.547 | 1.473 | 0.992 | 0.704 | 1.575 |
| $2\times10^{-3}$ | 1.61 | 0.567 | 1.517 | 1.024 | 0.744 | 1.664 |
| $10^{-3}$ | 2.30 | 0.607 | 1.600 | 1.086 | 0.817 | 1.827 |
| $3\times10^{-4}$ | 3.51 | 0.695 | 1.777 | 1.218 | 0.961 | 2.150 |
| $10^{-4}$ | 4.61 | 0.794 | 1.977 | 1.368 | 1.115 | 2.493 |
| $3\times10^{-5}$ | 5.81 | 0.927 | 2.241 | 1.569 | 1.312 | 2.933 |
| $10^{-5}$ | 6.91 | 1.072 | 2.530 | 1.788 | 1.522 | 3.402 |
| $10^{-6}$ | 9.21 | 1.466 | 3.302 | 2.376 | 2.076 | 4.643 |

### 2.3 Validation Against `2301.01788` Fig. 5 & Charm Mass Effect

Normalized to $\theta=1.3\text{ rad}$ (parentheses divide by $R_{\rm full}(1.0)$ for comparison to `rpa_differentxb0003gn.pdf`, where both curves reach $\sim1.10$ at $\theta=1.0$):

| Benchmark | $y$ | $R_{\rm ll}(0.1/0.2/0.3/0.5/1.0)$ | $R_{\rm full}(0.1/0.2/0.3/0.5/1.0)$ | `2301.01788` Fig. 5 approx. | $R_{\rm charm}(0.1/0.2/0.5)$ |
|---|---:|---|---|---|---|
| `PRL_fig4L_105GeV` ($3\times10^{-3}, Q^2=25$) | 0.756 | 0.197/0.291/0.414/0.640/0.929 | 0.222/0.327/0.460/0.694/0.952 (÷$R(1.0)$: 0.233/0.344/0.484/0.729) | 0.23/0.34/0.49/0.75 | 0.770/0.785/0.863 |
| `PRL_fig4R_318GeV` ($3\times10^{-3}, Q^2=100$) | 0.330 | 0.262/0.481/0.654/0.836/0.971 | 0.280/0.511/0.688/0.866/0.981 (÷$R(1.0)$: 0.286/0.521/0.701/0.883) | 0.28/0.50/0.70/0.91 | 0.667/0.728/0.902 |
| `Review_318GeV_Q10` ($3\times10^{-4}, Q^2=10$) | 0.330 | 0.298/0.343/0.414/0.571/0.880 | 0.344/0.397/0.479/0.650/0.924 | — | 0.960/0.962/0.970 |
| `eHIJING_89GeV_Q18` ($3\times10^{-3}, Q^2=18$) | 0.757 | 0.196/0.269/0.372/0.586/0.911 | 0.226/0.310/0.425/0.650/0.940 | — | 0.826/0.835/0.886 |

Agreement with `2301.01788` Fig. 5 is $\pm0.01\text{–}0.03$ across $\theta=0.1\text{–}0.5$ (`PRL_fig4R` at $\theta=0.5$ is `0.883` vs `~0.91`). Sampled `full_p_norm[::3]` ($\theta=0.10\text{–}1.136\text{ rad}$) is smooth and monotonic: `PRL_fig4L` `[0.126, 0.241, 0.399, 0.568, 0.729, 0.903, 1.172]`, `PRL_fig4R` `[0.243, 0.360, 0.471, 0.575, 0.690, 0.857, 1.184]`. Charm mass $m_c=1.4\text{ GeV}$ screens $\Delta^2=z(1-z)Q^2+m_c^2$, reducing $1-R(0.2)$ from `0.673→0.215` (`105 GeV`) and `0.489→0.272` (`318 GeV`).

### 2.4 Full Facility Kinematic Scan (Converged LL Plateau $\theta_{\max} = 40.0\text{ rad}$)

`pf4` is the fraction of the $\theta=40.0$ asymptote reached at $\theta=4.0\text{ rad}$ (showing why a $\theta_{\max}=4.0$ cutoff previously biased low-$Q^2$ rows). Physical polar angles satisfy $\theta < \pi$; entries with $\theta_{1/2}(\mathrm{Au}) > \pi$ (6 of 23) never complete the LL transition in the physical hemisphere.

| Facility | $x_B$ | $Q^2$ | $y$ | $Q_s^{\rm Au}/Q$ | $\theta_{1/2}(\mathrm{Au})$ [rad] | `pf4` | $\theta_{1/2}/(Q_s/Q)$ | $\partial\ln\theta_{1/2}/\partial\ln Q_s$ | $\le 0.5$ | $>\pi$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `EIC_89` | $3\times10^{-3}$ | 18.0 | 0.76 | 0.35 | 1.083 | 0.843 | 3.12 | 0.696 | False | False |
| `EIC_89` | $2\times10^{-3}$ | 10.0 | 0.63 | 0.48 | 1.664 | 0.751 | 3.47 | 0.626 | False | False |
| `EIC_89` | $10^{-3}$ | 5.0 | 0.63 | 0.72 | 2.848 | 0.606 | 3.98 | 0.541 | False | False |
| `EIC_89` | $3\times10^{-4}$ | 2.0 | 0.84 | 1.26 | 5.609 | 0.387 | 4.46 | 0.450 | False | True |
| `EIC_140` | $3\times10^{-3}$ | 25.0 | 0.43 | 0.29 | 0.920 | 0.872 | 3.12 | 0.696 | False | False |
| `EIC_140` | $2\times10^{-3}$ | 25.0 | 0.64 | 0.30 | 1.059 | 0.851 | 3.49 | 0.628 | False | False |
| `EIC_140` | $10^{-3}$ | 10.0 | 0.51 | 0.51 | 2.034 | 0.703 | 4.02 | 0.541 | False | False |
| `EIC_140` | $3\times10^{-4}$ | 4.0 | 0.68 | 0.89 | 4.080 | 0.493 | 4.59 | 0.451 | False | True |
| `EIC_140` | $10^{-4}$ | 1.5 | 0.77 | 1.61 | 7.432 | 0.293 | 4.60 | 0.398 | False | True |
| `HERA_318` | $3\times10^{-3}$ | 100.0 | 0.33 | 0.15 | **0.462** | 0.957 | 3.13 | **0.695** | **True** | False |
| `HERA_318` | $10^{-3}$ | 25.0 | 0.25 | 0.32 | 1.296 | 0.819 | 4.05 | 0.541 | False | False |
| `HERA_318` | $3\times10^{-4}$ | 10.0 | 0.33 | 0.56 | 2.627 | 0.637 | 4.67 | 0.452 | False | False |
| `HERA_318` | $10^{-4}$ | 4.0 | 0.40 | 0.99 | 4.795 | 0.437 | 4.85 | 0.401 | False | True |
| `LHeC_1300` | $10^{-3}$ | 100.0 | 0.06 | 0.16 | 0.651 | 0.939 | 4.07 | 0.542 | False | False |
| `LHeC_1300` | $3\times10^{-4}$ | 100.0 | 0.20 | 0.18 | 0.844 | 0.923 | 4.75 | 0.453 | False | False |
| `LHeC_1300` | $10^{-4}$ | 100.0 | 0.59 | 0.20 | 0.994 | 0.912 | 5.03 | 0.403 | False | False |
| `LHeC_1300` | $10^{-4}$ | 25.0 | 0.15 | 0.40 | 1.975 | 0.740 | 5.00 | 0.402 | False | False |
| `LHeC_1300` | $3\times10^{-5}$ | 25.0 | 0.49 | 0.45 | 2.256 | 0.709 | 5.03 | 0.365 | False | False |
| `LHeC_1300` | $10^{-5}$ | 10.0 | 0.59 | 0.80 | 3.875 | 0.511 | 4.84 | 0.338 | False | True |
| `FCCeh_3464` | $10^{-4}$ | 100.0 | 0.08 | 0.20 | 0.994 | 0.912 | 5.03 | 0.403 | False | False |
| `FCCeh_3464` | $3\times10^{-5}$ | 100.0 | 0.28 | 0.22 | 1.136 | 0.901 | 5.07 | 0.366 | False | False |
| `FCCeh_3464` | $10^{-5}$ | 100.0 | 0.83 | 0.25 | 1.248 | 0.892 | 4.93 | 0.339 | False | False |
| `FCCeh_3464` | $10^{-6}$ | 10.0 | 0.83 | 1.04 | 4.486 | 0.452 | 4.30 | 0.299 | False | True |

Without the truncation bias, $\theta_{1/2}/(Q_s/Q)$ grows cleanly from `3.12` ($x_B=3\times10^{-3}$) to `5.07` ($x_B=3\times10^{-5}$) due to $k_t = \frac{1-\xi}{2\xi}Q\theta$ and rcBK's UV tail, while $\partial\ln\theta_{1/2}/\partial\ln Q_s$ falls from `0.696` to `0.299`.

---

## 3. Part 2 — Pythia 8.319 Hadronization, Remnants, Decomposition & $Q_s$-Barrier Scan (`pythia_nec_study.py`)

We sample $\gamma^* g^* \to q\bar q$ from `rcbk_dipoles.npz` (`n_pool >= 300,000`), build 4-momentum-conserving Breit-frame color-singlet chains (`max_ep_err = 1.34e-10` across `(E, px, py, pz)` for `i < 200`), run Pythia 8.319 `TimeShower` FSR + Lund fragmentation, and compute 10-block leave-one-out jackknife MC $1\sigma$ error bars on `R_lo` and `D_surv`. Hard references `Rh_lo` for all `EQ`/`EQ2` observables come deterministically from exact `nec_full_dipole` band integrals ($x_F = x_B$, zero MC spikes); `hard_qq` and `hard_ptw` use the $300\text{k}+$ pool. Note on `x_g > 0.01` dipole clipping in `eval_Fg_batch`: points with `x_g_max > 0.01` freeze the dipole at $x=0.01$ for `13.4–23.6%` of resampled events (`EIC_140_x2e-3_Q25`: `13.4%/19.9%` p/Au; `HERA_318_x3e-3_Q100`: `17.8%/23.6%`; `EIC_140_c_Q10`: `21.8%` p; `LHeC_1300_c_Q100`: `0.3%` p; all `x_g_max <= 0.01` points have `0.0%` clipped).

### 3.1 Benchmark Validation vs `eHIJING` (`2609.04964` Fig. 3: $18\times110\text{ GeV}, x_B=3\times10^{-3}, Q^2=18, x_g<0.01$)

| Observable | $R([0.20,0.35])$ | $R([0.35,0.60])$ | $R([0.60,1.00])$ | $R_{h,\rm lo}$ | $D_{\rm surv}$ | bg$_p$/sig$_p$ | $D_{\rm TV}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `hard_qq` | 0.708 ± 0.028 | 1.023 | 1.207 | 0.715 | 1.025 | 1.0 | 0.0856 |
| `hard_EQ2` ($2E<Q$) | 0.542 ± 0.047 | 0.936 | 1.271 | 0.583 | 1.100 | 1.0 | 0.1212 |
| `had_all` | 0.974 ± 0.005 | 1.017 | 1.037 | 0.715 | 0.092 | 9.7 | 0.0129 |
| `had_chg` | 0.991 ± 0.008 | 1.003 | 1.016 | 0.715 | 0.031 | 5.9 | 0.0043 |
| `had_meson` | 0.986 ± 0.008 | 1.009 | 1.020 | 0.715 | 0.050 | 5.8 | 0.0070 |
| `had_baryon` | 0.957 ± 0.030 | 1.014 | 1.092 | 0.715 | 0.152 | 0.9 | 0.0219 |
| `had_EQ` ($E<Q$) | 0.969 ± 0.006 | 1.020 | 1.040 | 0.583 | 0.074 | 35.9 | 0.0148 |
| `had_EQ2` ($2E<Q$) | 0.959 ± 0.008 | 1.017 | 1.044 | 0.583 | 0.099 | 24.5 | 0.0168 |
| `had_pt05` ($p_T>0.5$) | 0.962 ± 0.011 | 1.018 | 1.050 | 0.715 | 0.134 | 3.8 | 0.0175 |
| `had_pt10` ($p_T>1.0$) | 1.006 ± 0.085 | 0.964 | 1.031 | 0.715 | $-0.022$ | 0.4 | 0.0125 |
| `had_ptw` (vs `hard_ptw`) | 0.964 ± 0.007 | 1.006 | 1.027 | 0.684 | 0.114 | 9.3 | 0.0115 |

Matches `2609.04964` Fig. 3 dilution (`hard_qq` `0.708→1.207` vs `~0.69→1.12`; `had_all` `0.974→1.037` vs `~0.95→1.05`) and shape inversion (`hard` rises with $\theta$ while `hadrons` fall steeply).

### 3.2 Remnant & Hadronization Systematics at EIC 140 GeV ($x_B=10^{-3}, Q^2=10$, `[0.10, 0.25]`)

Common random numbers (`Rh_qq = 0.835`, deterministic `Rh_EQ2 = 0.513` except `cA_0p5_weak_sat`: `0.956`, `0.653`):

| Variant | $\langle N\rangle_{p/\rm Au}$ | `had_all` ($D$) | `had_EQ2` ($D$, bg$_p$, `ge_au`) | `had_meson` | `had_pt05` | `had_ptw` (bg$_p$) |
|---|---:|---|---|---|---|---|
| `baseline_beta05_1` | 37.2/39.1 | 0.962 ± 0.008 (0.229) | 0.962 ± 0.009 (0.078, 90.1, 0.886) | 0.962 | 0.939 | 0.938 (9.9) |
| `rem_hard_beta3_1` | 37.9/39.8 | 0.958 ± 0.007 (0.253) | 0.969 ± 0.009 (0.063, 90.7, 0.892) | 0.951 | 0.928 | 0.932 (10.0) |
| `rem_soft_beta1_3` | 37.8/39.8 | 0.968 ± 0.006 (0.196) | 0.979 ± 0.007 (0.043, 89.2, 0.889) | 0.964 | 0.956 | 0.943 (9.8) |
| **`color_singlet`** | **10.7/11.4** | **0.805 ± 0.022 (1.183)** | **0.835 ± 0.024 (0.340, 10.0, 0.997)** | **0.756** | **0.784** | **0.776 (0.8)** |
| `rem_kT_0p5_sym` | 37.3/39.2 | 0.964 ± 0.003 (0.216) | 0.967 ± 0.005 (0.068, 90.5, 0.888) | 0.965 | 0.937 | 0.938 (9.9) |
| `rem_kT_1p0_sym` | 37.3/39.2 | 0.975 ± 0.006 (0.149) | 0.983 ± 0.010 (0.036, 89.7, 0.882) | 0.968 | 0.955 | 0.955 (10.1) |
| `rem_kT_Au_asym03` | 37.2/39.2 | 0.962 ± 0.007 (0.232) | 0.975 ± 0.009 (0.052, 89.8, 0.886) | 0.963 | 0.936 | 0.936 (9.9) |
| `target_gluon_isr` | 39.3/41.0 | 0.967 ± 0.003 (0.198) | 0.958 ± 0.010 (0.087, 91.7, 0.887) | 0.973 | 0.948 | 0.948 (9.9) |
| `lund_hard` | 33.3/35.4 | 0.957 ± 0.010 (0.257) | 0.972 ± 0.008 (0.058, 81.0, 0.895) | 0.955 | 0.926 | 0.929 (7.6) |
| `lund_soft` | 39.1/40.8 | 0.974 ± 0.005 (0.160) | 0.980 ± 0.012 (0.041, 88.0, 0.886) | 0.977 | 0.964 | 0.958 (13.6) |
| `fsr_pTmin15` | 35.3/36.5 | 0.965 ± 0.008 (0.210) | 0.961 ± 0.008 (0.080, 82.5, 0.887) | 0.960 | 0.948 | 0.940 (8.8) |
| `fsr_off` | 35.0/35.9 | 0.955 ± 0.007 (0.275) | 0.969 ± 0.013 (0.064, 81.3, 0.879) | 0.957 | 0.914 | 0.926 (8.5) |
| `cr_mode1` | 37.4/39.1 | 0.975 ± 0.007 (0.149) | 0.988 ± 0.012 (0.024, 89.5, 0.890) | 0.969 | 0.950 | 0.955 (9.9) |
| **`cA_0p5_weak_sat`** | 37.3/38.2 | **0.984 ± 0.003 (0.370)** | **0.983 ± 0.006 (0.049, 90.6, 0.817)** | 0.988 | 0.968 | 0.972 (9.9) |

### 3.3 Facility Comparison, Rescue Cuts & $2k^0\ge Q$ Feed-Down Decomposition (`[0.10, 0.25]`)

`ge_au` is the fraction of Au `had_EQ2` energy in `[0.10, 0.25]` coming from events with at least one hard quark having $2k^0 \ge Q$; `lt` and `ge` give `R_lo` restricted to (`both 2k^0 < Q`) and (`at least one >= Q`) events separately:

| Facility point | $R_{h,\rm det}^{\rm EQ2}$ (pool, `ess_au`) | `had_all` (`s` / $c_A0.5$) | `had_EQ2` octet ($D$, bg$_p$/bg$_{\rm au}$, `ge_au`, `lt`/`ge`) | `had_EQ2` singlet (`ge_au`, `lt`/`ge`) | `had_EQ2_pt05` ($D$) |
|---|---:|---|---|---|---|
| `EIC_140_x3e-4_Q4` | 0.641 (0.739, 7) | 0.976±0.006 (0.941/0.979) | 1.019±0.011 ($-0.052$, 152/368×, 0.953, 1.066/1.013) | 0.953±0.031 (1.000, None/0.947) | None |
| `EIC_140_x1e-3_Q10` | **0.513** (0.446, 312) | 0.949±0.005 (0.826/0.978) | 0.947±0.009 (0.109, 95/323×, 0.893, 0.945/0.951) | 0.880±0.013 (0.997, 0.718/0.865) | None |
| `EIC_140_x2e-3_Q25`* | 0.474 (0.472, 249) | 0.976±0.004 (0.932/0.983) | 0.970±0.007 (0.057, 69/222×, 0.808, 0.969/0.985) | 0.885±0.025 (0.994, 0.688/0.865) | 1.073±0.055 ($-0.138$) |
| `HERA_318_x3e-4_Q10` | 0.554 (0.513, 178) | 0.963±0.005 (0.976/0.981) | 0.969±0.011 (0.070, 132/459×, 0.921, 0.987/0.968) | 0.987±0.026 (0.999, None/0.975) | None |
| `HERA_318_x3e-3_Q100`* | 0.571 (0.558, 2806) | 0.982±0.006 (0.973/0.999) | 0.960±0.006 (0.092, 45/97×, 0.677, 0.955/0.988) | 0.925±0.025 (0.981, 0.657/0.904) | 0.934±0.014 (0.155) |
| `LHeC_1300_x1e-4_Q25` | 0.560 (0.524, 250) | 0.974±0.009 (1.076/1.001) | 0.968±0.011 (0.073, 149/571×, 0.893, 0.980/0.977) | 1.024±0.018 (0.999, 0.436/1.014) | 0.839±0.033 (0.367) |
| `LHeC_1300_x1e-4_Q100` | 0.614 (0.639, 215) | 0.978±0.009 (1.038/0.984) | 0.961±0.006 (0.100, 97/225×, 0.839, 0.977/0.974) | 0.975±0.020 (0.996, 0.717/0.963) | 0.943±0.013 (0.148) |
| `FCCeh_3464_x1e-5_Q100` | 0.631 (0.612, 563) | 0.991±0.008 (1.006/1.008) | 0.971±0.004 (0.079, 139/312×, 0.870, 0.962/0.984) | 1.003±0.012 (0.997, 0.752/0.992) | 0.963±0.009 (0.100) |

*\*`x_g > 0.01` clipped at `x = 0.01` for `13.4%/19.9%` (`EIC_140_x2e-3_Q25`) and `17.8%/23.6%` (`HERA_318_x3e-3_Q100`) of p/Au events.* Notice `bg/sig` mixes **both** color-octet string flooding and `2k^0 >= Q` hard-quark fragmentation feed-down (`98.1–100.0%` of `had_EQ2_singlet`), explaining why `had_EQ2_singlet` rises to `0.975–1.024` at LHeC/FCC-eh while `lt` still shows `0.436–0.752`. Table 3.2 and Table 3.3 now share the exact same deterministic `Rh_det = 0.513` at `EIC_140 (xB=1e-3, Q2=10)`.

### 3.4 Explicit $Q_s$-Barrier Scan (GBW at $Q=10\text{ GeV}, x_B=10^{-4}, \sqrt{s}=1300\text{ GeV}, Q_s^p=0.8\text{ GeV}$)

| $Q_s^A$ [GeV] | $R_{\rm det}^{\rm EQ2}$ (pool, `ess_au`) | `had_EQ2` octet ($D$, bg$_p$/bg$_{\rm au}$, `ge_au`, `lt`/`ge`) | `had_EQ2` singlet (`ge_au`, `lt`/`ge`) | `had_EQ2_pt05` ($D$, bg$_p$/bg$_{\rm au}$) |
|---:|---:|---|---|---|
| 1.6 | 0.567 (0.567, 2230.4) | 0.970±0.007 (0.069±0.016, 66.7/140.6×, 0.758, 0.958/0.989) | 0.945 (0.994, 0.579/0.936) | 0.959±0.016 (0.094, 20.0/43.0×) |
| 2.5 | 0.368 (0.360, 630.3) | 0.971±0.007 (0.046±0.012, 66.7/274.3×, 0.829, 0.948/1.000) | 0.951 (0.997, 0.510/0.931) | 0.968±0.017 (0.050, 20.0/87.0×) |
| 3.5 | 0.275 (0.289, 141.1) | 0.942±0.008 (0.079±0.011, 66.7/407.1×, 0.882, 0.931/0.974) | 0.911 (0.999, 0.461/0.886) | 0.916±0.016 (0.116, 20.0/129.9×) |
| 5.0 | 0.218 (0.324, 8.8) | 0.914±0.004 (0.110±0.006, 66.7/526.6×, 0.939, 0.915/0.949) | 0.858 (1.000, **0.251**/0.831) | 0.867±0.011 (0.169, 20.0/170.4×) |

The `bg_p/sig_p = 66.7×` stays constant because $Q_s^p=0.8\text{ GeV}$ is fixed, while `bg_au/sig_au` climbs from `140.6×` to `526.6×`. Using deterministic `R_det` eliminates the `ess_au=8.8` pool spike at $Q_s^A=5.0\text{ GeV}$. Note that inside `[0.10, 0.25]` at $Q=10\text{ GeV}$, the `2k^0 < Q` cut limits $p_T \le (Q/2)\sin(0.25) = 1.24\text{ GeV}$ even when $Q_s^A/2 = 2.50\text{ GeV}$.

### 3.5 Charm-Tagged ($D$-Meson) Test — Weak Charm Decays Off vs All Decays Off

| Point (`N_mc`) | $N_{D,\rm reco}$ | $R_{h,cc}$ ($R_{h,\rm det}^{\rm EQ2}$, `ess_au`) | `had_charm` (`s`, bg$_p$/bg$_{\rm au}$, `cnt`) | `had_charm_EQ2` ($D$, bg$_p$/bg$_{\rm au}$, `cnt`) |
|---|---:|---|---|---|
| `EIC_140_c_Q10` (10k)* | $1.45\times10^5$ | 1.043 (0.982, 9.1) | 1.067±0.013 (1.027, 1.19/1.11×, 3678/3905) | N/A (closed, 0/0) |
| `HERA_318_c_Q25` (10k) | $5.03\times10^3$ | 0.994 (0.896, 57.0) | 0.992±0.023 (0.914, 0.96/0.94×, 2680/2774) | 1.070±0.189 ($-0.670$, 67/64) |
| `LHeC_1300_c_Q100` (30k, weak-off) | $6.06\times10^6$ | 1.266 (0.805, 789.2) | 1.130±0.026 (1.280, 0.84/0.71×, 6623/7042) | **0.915±0.056** (0.437±0.287, 2.05/3.03×, 744/644) |
| `LHeC_1300_c_Q100_allDecayOff` (30k) | $6.06\times10^6$ | 1.266 (0.805, 789.2) | 1.133±0.020 (1.276, 0.89/0.74×, 6685/7017) | 0.916±0.062 (0.430±0.316, 1.89/2.87×, 691/604) |

*\*`EIC_140_c_Q10` has `21.8%` of p events clipped at `x=0.01`; `LHeC_1300_c_Q100` has `0.3%`.* Weak-only charm stability (allowing $D^*\to D\pi$ and light resonance decays) agrees identically with disabling all hadron decays (`0.915±0.056` vs `0.916±0.062`). On `LHeC_1300`, the raw two-sample Poisson error for `cnt = 744/644` is `5.4%` (matching the jackknife `0.056`!), and the proof-of-principle dip is only `~1.5σ` below `1` in our `30k` MC sample (note `hcc=1.266` reflects finite `300k` pool noise on `hard_qq` without the `2k^0<Q` cut; `had_charm` tracks it at `1.130`).

### 3.6 MC Convergence & Native Pythia 8.319 $e+p$ DIS Cross-Check

**MC convergence (`EIC_140, xB=1e-3, Q2=10`, band `[0.10, 0.25]`):**

| $N_{\rm events}$ | `R_hard` | `R_hard_EQ2` (10k/N) | `R_had_all` | `R_had_EQ2` | $D_{\rm EQ2}$ (vs `Rh_det=0.513`) |
|---:|---:|---:|---:|---:|---:|
| 5,000 | 0.897 | 0.422 | 0.967 | 0.959 | 0.084 |
| 10,000 | 0.800 | 0.386 | 0.960 | 0.970 | 0.062 |
| 20,000 | 0.856 | 0.495 | 0.973 | 0.977 | 0.048 |
| 40,000 | 0.818 | 0.543 | 0.967 | 0.977 | 0.047 |

**Native Pythia 8.319 `e+p` DIS (`18×275 GeV, 60k` events):** `native_default` (`n_sel=16637`, `lo/hi all=3.193, EQ2=0.912`); `native_kT0` (`16428`, `3.177, 0.908`); `native_kT18` (`16636`, `3.092, 0.885`); `native_dipOff` (`17560`, `2.795, 0.841`).

---

## 4. Part 3 — $Q_s(x_B, A)$ Identifiability & Systematic Error Budget (`qs_identifiability.py`)

### 4.1 EIC 140 GeV Systematic Budget ($x_B=10^{-3}, Q^2=10$, band `[0.10, 0.25]`)

| Observable | $R_{\rm base}$ | $R_{\rm hard}$ | $D_{\rm surv}$ | bg$_p$/sig$_p$ | $\sigma_{\rm sym}$ | $\sigma_{\rm rem}$ | $\sigma_{\rm lund}$ | $\sigma_{\rm asym}$ | $R_{\rm sing}$ | $R_{c_A=0.5}$ | $\mathrm{SSR}_{\rm sym}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `had_all` | 0.962 | 0.835 | 0.229 | 10.9 | 0.0104 | 0.0086 | 0.0104 | 0.0006 | 0.805 | 0.984 | 3.63 |
| `had_chg` | 0.964 | 0.835 | 0.217 | 6.7 | 0.0135 | 0.0106 | 0.0107 | 0.0000 | 0.763 | 0.983 | 2.66 |
| `had_meson` | 0.962 | 0.835 | 0.228 | 6.5 | 0.0130 | 0.0110 | 0.0112 | 0.0011 | 0.756 | 0.988 | 2.90 |
| `had_baryon` | 0.968 | 0.835 | 0.193 | 0.9 | 0.0281 | 0.0187 | 0.0177 | 0.0235 | 0.875 | 0.968 | 1.13 |
| `had_EQ` | 0.948 | 0.513 | 0.108 | 235.0 | 0.0098 | 0.0084 | 0.0098 | 0.0018 | 0.786 | 0.972 | 5.33 |
| `had_EQ2` | 0.962 | 0.513 | 0.078 | 90.1 | 0.0152 | 0.0124 | 0.0135 | 0.0123 | 0.835 | 0.983 | 2.49 |
| `had_EQ2_mes` | 0.970 | 0.513 | 0.061 | 35.5 | 0.0202 | 0.0078 | 0.0202 | 0.0030 | 0.805 | 0.990 | 1.46 |
| `had_pt05` | 0.939 | 0.835 | 0.368 | 4.4 | 0.0249 | 0.0143 | 0.0249 | 0.0032 | 0.784 | 0.968 | 2.43 |
| `had_pt10` | 0.926 | 0.835 | 0.447 | 0.6 | 0.0662 | 0.0439 | 0.0426 | 0.0021 | 0.840 | 0.979 | 1.12 |
| `had_ptw` | 0.938 | 0.820 | 0.347 | 9.9 | 0.0161 | 0.0117 | 0.0161 | 0.0014 | 0.776 | 0.972 | 3.88 |

### 4.2 Facility Identifiability Summary

Using $F_2(x,Q^2)=0.18(x/10^{-3})^{-0.28}(Q^2/10)^{0.22}$, $\Delta\ln x_B=\Delta\ln Q^2=0.5$, $f_{q\bar q}=0.25$, variance penalty `1.5`, and luminosities $10\text{ fb}^{-1}/A$ (EIC), $0.5\text{ fb}^{-1}$ (HERA), and $1000\text{ fb}^{-1}/A$ (LHeC, assumed FCC-eh):

| Facility point | Observable | $N_{\rm evt}$ | $R_{\rm lo}$ | $\sigma_{\rm stat}$ | $Z_{\rm sym}$ | $Z_{\rm asym}$ | $\Delta Q_s/Q_s|_{\rm sym}$ | $\Delta Q_s/Q_s|_{\rm col}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `EIC_140_x1e-3_Q10` | `had_all` | $7.27\times10^6$ | 0.949 | 0.0016 | 4.80* | 4.79* | 0.14* | **1.66** |
| `EIC_140_x1e-3_Q10` | `had_EQ2` | $7.27\times10^6$ | 0.947 | 0.0016 | 3.47* | 2.70* | 0.23* | **1.04** |
| `HERA_318_x3e-3_Q100` | `had_all` | $5.18\times10^4$ | 0.982 | 0.0186 | 0.85 | 0.85 | 0.49* | **0.53** |
| `HERA_318_x3e-3_Q100` | `had_EQ2` | $5.18\times10^4$ | 0.960 | 0.0186 | 1.65 | 1.47 | 0.35* | **0.64** |
| `HERA_318_x3e-3_Q100` | `had_EQ2_pt05`† | $5.18\times10^4$ | 0.934 | 0.0236 | 2.37 | 2.17 | 0.19* | 0.20* |
| `LHeC_1300_x1e-4_Q25` | `had_EQ2_pt05`† | $9.44\times10^8$ | 0.839±0.033* | 0.0006 | 10.61* | 8.24* | 1.44 | **3.34** |
| `LHeC_1300_x1e-4_Q100` | `had_all` | $2.16\times10^8$ | 0.978 | 0.0003 | 2.07 | 2.07 | 0.65 | **3.79** |
| `LHeC_1300_x1e-4_Q100` | `had_EQ2` | $2.16\times10^8$ | 0.961 | 0.0003 | 2.54 | 1.97 | 0.60 | **0.80** |
| `LHeC_1300_x1e-4_Q100` | `had_EQ2_pt05`† | $2.16\times10^8$ | 0.943 | 0.0003 | 3.75 | 2.91 | 0.31* | **0.68** |
| `FCCeh_3464_x1e-5_Q100` | `had_all` | $3.63\times10^8$ | 0.991 | 0.0002 | 0.89 | 0.89 | 0.21* | 0.37* |
| `FCCeh_3464_x1e-5_Q100` | `had_EQ2` | $3.63\times10^8$ | 0.971 | 0.0002 | 1.91 | 1.49 | 0.41 | **0.96** |
| `FCCeh_3464_x1e-5_Q100` | `had_EQ2_pt05`† | $3.63\times10^8$ | 0.963 | 0.0002 | 2.42 | 1.88 | 0.53 | **0.63** |

*\*MC fluctuation caveat:* `qs_identifiability.py` propagates collider `sig_stat` + `sig_sym` + `sig_asym`/`sig_color_topo` without adding finite-MC `R_lo_err` (`0.004–0.033`). Thus `EIC_140` `had_all` (`0.949±0.005` vs Table 4.1's `0.962±0.008`, `SSR=3.63`) and `LHeC_1300_x1e-4_Q25` `had_EQ2_pt05` (`0.839±0.033`, `cnt=520/512` tail bin, vs `0.975` in an earlier seed draw) show inflated `Z_sym`, and `dQs_over_Qs` from a single $c_A=1.0\to0.5$ difference carries $\sim30\text{–}70\%$ MC slope uncertainty (e.g., `HERA_318 had_EQ2_pt05` `R_cA05` has `err=0.017`; `FCCeh had_all` has `R_cA05 err=0.008`).
*†Proxy caveat:* `had_EQ2_pt05` is empty at EIC $Q=3.16\text{ GeV}$, so `sig_sym`/`sig_asym` use `had_EQ2` (`sys_source: "proxy_had_EQ2"`).

Notice that even without `R_lo_err`, `EIC_140` gives `dQs_col = 1.04–1.66` (`>100%` uncertainty!) and `LHeC_1300` gives `dQs_col = 0.68–3.79`, far inferior to global hadronic recoil $C_T$ (`2609.04964`, $D_{\rm TV}=0.068\text{–}0.073$).

---

## 5. Weakest Steps & Scope Limitations

1. **Single hadronization engine (`Pythia 8.319` Lund string):** `Herwig 7` cluster, `Sherpa/AHADIC++`, and `JETSCAPE` hybrid hadronization are not installed here (bounded via Lund $a,b,\sigma_{p_T}$, FSR cutoffs, CR mode 1, remnant splitting, remnant $k_T$, and color topology).
2. **No native folded-GLR nonlinear multi-gluon backward ISR shower:** Unlike `eHIJING` (`2609.04964`), we inject solved rcBK dipole $k_T$ into $\gamma^* g^*\to q\bar q$ and approximate ISR with a single-gluon `target_gluon_isr` proxy.
3. **`x_g > 0.01` dipole clipping in `eval_Fg_batch`:** High-$Q^2$/high-$x_B$ points freeze `13.4–23.6%` of events at $x=0.01$ (`EIC_140_x2e-3_Q25`, `HERA_318_x3e-3_Q100`, `EIC_140_c_Q10`, and `0.3%` at `LHeC_1300_c_Q100`).
4. **Finite-MC noise & yield/detector idealizations:** `qs_identifiability.py` uses a HERA-like $F_2$ parameterization ($f_{q\bar q}=0.25$, variance factor `1.5`), no detector simulation/unfolding, `proxy_had_EQ2` for `had_EQ2_pt05`, and does not propagate MC `R_lo_err` into `Z_sym` or `dQs_over_Qs`. `hard_qq` (`pool`) at `LHeC_1300_c_Q100` fluctuated to `1.266`; `had_charm_EQ2` has `cnt = 744/644` (`±0.056` jackknife error).

---

## 6. Deliverables

- [nec_cgc_parton.py](file://nec_cgc_parton.py) → [nec_cgc_parton_results.json](file://nec_cgc_parton_results.json), [rcbk_dipoles.npz](file://rcbk_dipoles.npz)
- [pythia_nec_study.py](file://pythia_nec_study.py) → [pythia_nec_results.json](file://pythia_nec_results.json)
- [qs_identifiability.py](file://qs_identifiability.py) → [qs_identifiability_results.json](file://qs_identifiability_results.json)
- [run_all.sh](file://run_all.sh)
- [solution.md](file://solution.md)
