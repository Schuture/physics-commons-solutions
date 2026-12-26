# Delineating Comparable Functional Cities from Interaction Data (PC-014665)

## 1. Executive Summary and Main Findings

We construct, analyze mathematically, and benchmark a suite of **parameter-free and endogenous-threshold directed flow-clustering algorithms** for delineating functional settlements from origin–destination (OD) commuting data $W = (w_{ij})_{i,j=1}^N$, without manual country-specific cutoffs. We test them on primary official commuting and socioeconomic datasets from **three distinct countries**—United States (ACS 2016–2020, $N=3{,}144$ counties, $M=153.6\text{M}$ workers), United Kingdom / England & Wales (Census 2021, three nested scales: UTLA $N=174$, LTLA $N=331$, and MSOA $N=7{,}264$, separating in-person from work-from-home [WFH] workers), and Sweden (SCB RAMS 2019 pre-COVID and 2021, $N=290$ municipalities)—spanning $M \approx 5.1\times 10^6$ to $1.54\times 10^8$ workers and 3.0–4.6 orders of magnitude of functional city size.

**Core Verdict (`partial`):** **No single tested parameter-free algorithm simultaneously satisfies all four desiderata** of (i) zero free parameters, (ii) exact disjoint-union (system-size / resolution-limit-free) invariance, (iii) invariance to WFH diagonal inflation, and (iv) high, size-stable labor-market cohesion and urban-scaling recovery across countries. However, **applied per self-contained national mobility system on in-person commuting flows**, the **teleportation-free 2-step return-trip Map Equation ($L_{\text{ret}}$)**—which formalizes the time-geographic principle of return (Klapka & Halás 2026) via an exact reversible home–work–home Markov chain ($\pi_i = o_i/M$, $\tau=0$, $O(\mathrm{nnz}(W))$ optimization)—yields the most commensurable functional cities across all three countries and town-to-metro scales:

1. **Cross-country commensurability (`L_ret`, zero free parameters):** Across Sweden 2019 ($B=90$ vs. SCB *Lokala arbetsmarknader* $69$), Sweden 2021 ($B=87$), UK LTLA in-person ($B=55$), and US 2020 ($B=747$ vs. official USDA/Fowler `CZ2020` $B=583$), `L_ret` produces tightly aligned **inter-unit self-containment** ($\mathrm{SC}_{\text{off}} = 0.709, 0.700, 0.703, 0.797$), **10th-percentile unit self-containment** ($\mathrm{SC}_{p10} = 0.787, 0.780, 0.783, 0.810$), **worker–job balance** ($0.970, 0.967, 0.976, 0.964$), and **near-flat size dependence** ($\mathrm{dSC}_r / \mathrm{d}\log_{10} o_c = +0.038, +0.034, +0.042, +0.024$; smallest-to-largest quartile median shift $Q_4 - Q_1 = +0.042$ to $+0.057$ across 3.0–4.6 decades of workforce size). On the US, without ever seeing coordinates, adjacency, or `CZ2020`, `L_ret` achieves the highest benchmark agreement of all 9 tested algorithms ($\mathrm{AMI}=0.7921$, $\mathrm{NMI}=0.9401$ vs. `CZ2020`), **lower contiguity violation** ($\mathrm{CVM}=0.02$ vs. `CZ2020`'s $0.03$ and modularity `Q_dir`'s $0.20$), and matches `CZ2020` scaling exponents ($\beta_{\text{emp}}=1.0867\pm 0.006$ vs. $1.0885\pm 0.009$; $\beta_{\text{ap}}=1.1267\pm 0.009$ vs. $1.1410\pm 0.012$).
2. **Exact resolution-limit and asymptotic equivalence theorem (Theorem 1):** On a $K$-city ring with constant per-city inter-city leakage $\ell > 0$, directed modularity merges adjacent cities above $\ell^*_Q(K) = 2/K$, while **both** the reversible 1-step Map Equation ($L_{\text{sym}}$) and weighted Asymptotical Surprise ($S_a$, Traag et al. 2015) are **not resolution-limit-free** at fixed $\ell > 0$: they share the **exact same leading asymptotic threshold** $\frac{\ell}{2}\log_2(K/\ell) \sim 1$ ($\ell^*_{S_a}/\ell^*_{L_{\text{sym}}} \to 1^+$, reaching $1.0021$ at $K=10^{12}$). Because the 2-step walk doubles effective leakage ($2\ell - \frac{3}{2}\ell^2$), `L_ret` satisfies $\ell^*_{L_{\text{ret}}}(K)/\ell^*_{L_{\text{sym}}}(K) \to 1/2^+$ ($0.5114$ at $K=10^{12}$), explaining empirically why `L_ret` merges closely coupled twin metros such as Washington DC–Baltimore. Pooling disconnected countries ($\mathrm{SE}_{2019} \sqcup \mathrm{UK}_{\text{inp}} \sqcup \mathrm{US}_{2020}$, $N=3{,}765$, $M=173.7\text{M}$) confirms the theorem: `Q_dir` collapses Sweden $25\to 2$ ($\mathrm{AMI}=0.224$) and UK $22\to 5$ ($0.603$); `L_ret` shifts Sweden $90\to 55$ ($0.812$) and UK $55\to 36$ ($0.807$); `S_ao` splits Sweden $103\to 152$ ($0.753$); `CS_primary` shifts UK $93\to 163$ ($0.761$) because the US dominates the worker-weighted global $\mathrm{CS}_w$ curve.
3. **Failure modes of competing parameter-free rules:**
   - **Self-loop barrier in `S_a`:** On sparse-plus-diagonal commuting matrices, `S_a` with self-loops suffers a singleton local-maximum barrier ($1804.89 \to 1771.53$ on a 30-node planted graph vs. truth $2883.21$) and shatters real countries even after multi-start refinement (SE 2019: $B=240$, 212 singletons; UK ALL: $B=312$, 294 singletons; US: $B=2{,}652$, 2,402 singletons).
   - **Non-assortative collapse and $\lambda$-non-invariance of unconstrained SBM MDL (Morel-Balbi & Kirkley 2024, Eqs. 11–16):** Exact node-move refinement of `SBM_MG` and `SBM_W` achieves 19k–52k bits better compression than `Q_dir`/`S_ao`, yet **destroys functional cohesion** (Sweden 2019 `SC_off`: $0.796 \to 0.294$ [`SBM_W`] / $0.162$ [`SBM_MG`]; $\mathrm{CS}_w$: $0.042 \to 0.004$) by grouping stochastically equivalent roles rather than cohesive labor markets. Moreover, under flow-count rescaling $w_{ij}\mapsto \lambda w_{ij}$ (Sweden 2019, $\lambda=10\to 100$), `SBM_W` shifts strictly coarser ($\Delta(Q_{\text{dir}}-L_{\text{ret}})=-9{,}898$ bits vs. analytic $-9{,}903$ bits) while `SBM_MG` shifts in the **opposite direction** ($+22{,}762$ bits vs. analytic $+23{,}097$ bits) and flips winner from `Q_dir` ($B=25$) to `L_ret` ($B=90$).
   - **Zero-parameter Radiation-null modularity (`Q_rad`):** Subtracting local intervening-opportunities expectations leaves only distant anomalous ties, collapsing Sweden to $B=8$ ($\mathrm{CS}_w=0.008$, 2019 vs. 2021 $\mathrm{AMI}=0.331$) and UK LTLA to $B=6\text{--}7$ ($\mathrm{CS}_w=0.001\text{--}0.002$).
   - **WFH diagonal inflation & fixed EU-15% failure:** Including UK Census 2021 WFH ($\sigma: 0.551 \to 0.755$) shatters 1-step `L_dir`/`L_sym` ($B=97\to 269$, $\mathrm{AMI}=0.311$) and fixed `EU15_prim` ($B=234\to 311$, $\mathrm{AMI}=0.315$; at MSOA $N=7{,}264$, `EU15_prim` returns $6{,}084$ in-person / $7{,}077$ all clusters). `S_ao` is exactly WFH-invariant ($\mathrm{AMI}=1.000$), adaptive `CS_primary` stays near-invariant ($\mathrm{AMI}=0.944$, shifting $\theta^*: 0.075 \to 0.040$), and `L_ret` degrades moderately ($B=55\to 137$, $\mathrm{AMI}=0.678$).
4. **Urban scaling & denominator mismatch:** On UK LTLA in-person GDP, administrative units ($B=331$) and `EU15_prim` ($B=234$) yield severely biased, noisy sublinear slopes ($\beta_{\text{gdp21}}=0.806\,[0.477,1.028]$, $R^2=0.446$; $0.767\,[0.418,1.032]$, $R^2=0.500$) due to extreme job concentration (City of London $d_i/o_i = 58.6\times$). `L_ret` ($B=55$) recovers $\beta_{\text{gdp21}}=1.122\,[1.036,1.200]$ ($R^2=0.956$; workplace-based $\beta_{\text{gdp21}\sim d}=1.119$, $R^2=0.965$; small-half $1.094$, large-half $1.128$). Conversely, in the US, county-level CBP payroll/jobs against residential workforce ($1.191 / 1.135$) *exceed* `L_ret` ($1.127 / 1.087$) and `CZ2020` ($1.141 / 1.089$) due to workplace-vs-residence denominator mismatch across commuting counties (`ap~o` minus `ap~d` shrinks from $+0.021$ at county level to $-0.004$ in `L_ret` and $-0.001$ in `CZ2020`).
5. **22× Spatial Aggregation Convergence (UK MSOA $\to$ LTLA):** On England & Wales in-person flows (`MSOA` $N=7{,}264 \to$ `LTLA` $N=331$), `L_ret` converges monotonically toward `LTLA` ($B=55$) as disclosure-noise truncation lowers: $w\ge 10$ ($75.8\%$ workers) $\to B=100, \mathrm{AMI}=0.868$; $w\ge 5$ ($85.1\%$) $\to B=81, \mathrm{AMI}=0.889$; $w\ge 3$ ($91.0\%$) $\to B=69, \mathrm{SC}_g=0.854, \mathrm{AMI}=0.921, \mathrm{NMI}=0.926$, surpassing `Q_dir` ($0.901$), `CS_primary` ($0.734$, $\theta^*=0.020$ floor), and `EU15_prim` ($0.165$).

---

## 2. Literature Positioning and Primary Datasets

### 2.1 Literature (opened vs. secondary citations)

**Directly opened and verified:**
- **Bettencourt, Lobo & Youn (2013)**, `arXiv:1301.5919v1`: formalizes scale invariance $Y(N) = Y_0 N^\beta$ with socioeconomic prediction $\beta = 1 + \delta$, $\delta \sim 1/6$ ($\beta \approx 7/6$), and shows analytically (Eqs. 7–14) how disaggregating functional cities into partial administrative units biases OLS $\hat{\beta}$.
- **Morel-Balbi & Kirkley (2024)**, `arXiv:2405.04911v1` (*Phys. Rev. Research* 6, 033307): benchmarks microcanonical directed SBMs for US commuting flows using MDL (Eqs. 5–6, 10–16), introduces the Contiguity Violation Measure (CVM, Eqs. 20–21), and proposes fast contiguous greedy agglomeration. Key gap addressed here: no cross-country commensurability test, no external urban-scaling exponent evaluation, no comparison with return-trip flow compression or endogenous threshold rules, and no exact $\log_2\lambda$ scaling law for dense vs. sparse commuting matrices.
- **Klapka & Halás (2026)**, *Moravian Geographical Reports* 34(3): connects daily urban systems (DUSs) to time geography, emphasizing anchor points and the *principle of return* (HTML abstract and body excerpts opened).
- **OECD (2026)**, *The Geography of Choice* (`doi:10.1787/a5e46a1f-en`): defines evaluation criteria for functional areas (Ch. 3, pp. 37–38), including autonomy (`SC(D) = w_cc / max(o_c, d_c)`), worker–job balance ($1-\mathrm{Gini}(o_r/d_r)$), size/area homogeneity ($1-\mathrm{Gini}$), and the **Global Interaction Index $\mathrm{CS}$** (Box 3.1, p. 37, defined as an **unweighted unit mean** $1/N_i$; in our tables we compute the **worker-weighted** variant $\mathrm{CS}_w$ with weights $o_i/M$ and verify exact $1/N_i$ concordance in §4); benchmarks LMAs vs. FRAs+FUAs in Australia/Japan/Korea (Ch. 4, pp. 57–61).
- **Rosvall & Bergstrom (2008)**, `arXiv:0707.0609`: introduces the two-level Map Equation $L(\mathcal{M}) = q_\curvearrowright H(\mathcal{Q}) + \sum_c p_{c\circlearrowright} H(\mathcal{P}^c)$ (Eq. 1) with $\tau=0.15$ node teleportation, contrasted against directed modularity (Eq. 2).
- **Traag, Van Dooren & Nesterov (2011)**, `arXiv:1104.3083v2`: defines resolution-limit-free (subgraph-local) community detection and proves within additive Potts Hamiltonians that only constant local null terms avoid resolution limits.
- **Traag, Aldecoa & Delvenne (2015)**, `arXiv:1503.00445`: derives asymptotical Surprise $S_a \approx m D_{\mathrm{KL}}(q \parallel \langle q\rangle)$ (Eqs. 2–3), its weighted extension (pp. 3–4), and exponential $r \sim 2n_c^2$ ring-of-cliques scaling for the *unweighted* case (Eqs. 24–25; Theorem 1 extends this to exact *weighted* thresholds at fixed leakage and establishes the asymptotic equivalence ratios `1+` vs. `L_sym` and `1/2+` for `L_ret`).
- **Peixoto (2013)**, `arXiv:1212.4794v4`: derives microcanonical MDL detectability bounds and $B_{\max}\propto \sqrt{E}$ scaling analogous to modularity's resolution limit.

**Not directly opened (cited as context / search summaries only, no verbatim quotes):**
- Cattaneo et al. (2024), *Nature Cities* (`10.1038/s44284-024-00083-z`, HTTP 503 on publisher site); Dong et al. (2024), *Nature Cities* 1, 117–125 (`10.1038/s44284-023-00019-z`, TLS certificate error on MIT host); Moreno-Monroy, Schiavina & Veneri (2020), *J. Urban Econ.* 125, 103242 (note: the problem prompt lists "Dijkstra 2020" with this DOI; search results identify the JUE 103242 article as Moreno-Monroy et al. 2020 and the companion EU-OECD method paper as Dijkstra, Poelman & Veneri 2019, WP 2019/11); Kawamoto & Rosvall (2015), *Phys. Rev. E* 91, 012809 (`arXiv:1402.4385`, inter-module link resolution limit of the two-level Map Equation, added via verifier literature check); Simini et al. (2012) / Masucci et al. (2013) radiation model; Fowler (2024) *Scientific Data* (`county20.csv` downloaded directly from `csfowler/CommutingZones2020`); SCB *Lokala arbetsmarknader* (69 regions, 2018–2021) and ONS *TTWA 2011* counts.

### 2.2 Primary Open Datasets (stored compactly in `submission/PC-014665/data/`, 7.4 MB total)

| Dataset | Source | $N$ | Nonzero $E$ | Total flow $M$ | Self-loop $\sigma$ | External output $Y$ (coverage) | Spatial / Benchmark |
|---|---|---:|---:|---:|---:|---|---|
| **Sweden 2019** | SCB `AM0207PendlKomA04N` | 290 | 31,758 | 5,054,893 | 0.6609 | Earned income, emp (290/290) | 21 *län*, centroids, area |
| **Sweden 2021** | SCB `AM0207PendlKomA04N` | 290 | 32,756 | 5,104,179 | 0.6499 | Earned income, emp (290/290) | 21 *län*, centroids, area |
| **UK 2021 UTLA** | ONS `ODWP01EW_UTLA.csv` (all) | 174 | 24,906 | 27,671,767 | 0.8004 | GDP 2021 (150/174) | — |
| **UK 2021 LTLA (all)** | ONS `ODWP01EW_LTLA.csv` (`ind` $\in\{1,3\}$) | 331 | 69,983 | 27,671,593 | 0.7552 | GDP 2019/2021 (314/331) | Centroids, area |
| **UK 2021 LTLA (in-person)** | ONS `ODWP01EW_LTLA.csv` (`ind` $=3$) | 331 | 69,983 | 15,084,797 | 0.5509 | GDP 2019/2021 (314/331) | Centroids, area |
| **UK 2021 MSOA (in-person)** | ONS `ODWP01EW_MSOA.csv` (`ind` $=3$) | 7,264 | 1,821,636 | 15,085,108 | 0.0932 | — | Exact 7,264→331 LTLA map |
| **UK 2021 MSOA (all)** | ONS `ODWP01EW_MSOA.csv` (`ind` $\in\{1,3\}$) | 7,264 | 1,821,636 | 27,671,935 | 0.5057 | — | Exact 7,264→331 LTLA map |
| **US 2020 (50+DC)** | ACS 2016–2020 `table1.xlsx` | 3,144 | 119,161 | 153,579,419 | 0.7281 | CBP payroll, emp, est (3,131/3,144) | `CZ2020` (583), adj (9,240), area, MOE |

*Data notes:* (i) PR (1,873 rows) is excluded from US 2020 to keep a national 50+DC frame. (ii) 13 US units lack CBP 2020 (9 new 2022 CT planning regions, 2 new AK census areas, Kalawao HI, King TX); 17 UK LTLAs lack 2021 unitary GDP (2023 reorganizations such as Cumberland, Westmorland & Furness, North Yorkshire, Somerset). In every scaling regression we include **only clusters with 100% member coverage** of $Y$ (never partial sums), and confirm US robustness on CONUS excluding AK/HI/CT.

---

## 3. Algorithms and Mathematical Results

Let $o_i = \sum_j w_{ij}$ (resident workers), $d_j = \sum_i w_{ij}$ (jobs), $M = \sum_{i,j} w_{ij}$, and for a partition $\mathcal{P}=\{C_1,\dots,C_B\}$ let $w_{rs}=\sum_{i\in C_r,j\in C_s}w_{ij}$, $o_r=\sum_{i\in C_r}o_i$, $d_r=\sum_{j\in C_r}d_j$, $n_r=|C_r|$, and $e_{rs}=|\{(i,j)\in C_r\times C_s:w_{ij}>0\}|$.

### 3.1 Candidate Parameter-Free and Endogenous-Threshold Algorithms

1. **`Q_dir`** (Directed configuration-model modularity, $\gamma=1$; Rosvall & Bergstrom 2008 Eq. 2):
   $$Q_{\text{dir}}(\mathcal{P}) = \frac{1}{M}\sum_{r=1}^B \left(w_{rr} - \frac{o_r d_r}{M}\right).$$
2. **`L_dir`** (1-step directed Map Equation; Rosvall & Bergstrom 2008 Eq. 1): minimizes $L(\mathcal{P}) = q_\curvearrowright\log_2 q_\curvearrowright - 2\sum_c q_{c\curvearrowright}\log_2 q_{c\curvearrowright} + \sum_c (q_{c\curvearrowright}+p_c)\log_2(q_{c\curvearrowright}+p_c) - \sum_i \pi_i\log_2\pi_i$. Tested with node teleportation ($\tau=0.15$, `L_dir_n15`) and link teleportation ($v_j=o_j/M$, $\tau=0.05, 0.15$, plus full sweep $\tau\in[0.001, 0.500]$).
3. **`L_ret` (Proposed primary method — 2-step Return-Trip Map Equation, $\tau=0$):** Models a worker's home $\to$ workplace $\to$ co-worker's home cycle (time-geographic *principle of return*), with transition $T_{ij} = \sum_{k:d_k>0} \frac{w_{ik}}{o_i}\frac{w_{jk}}{d_k}$ and probability flux $F_{ij} = \frac{1}{M}\sum_{k:d_k>0} \frac{w_{ik} w_{jk}}{d_k}$.
   - **Lemma 1 (Exact Detailed Balance, Teleportation Freedom, and $O(\mathrm{nnz}(W))$ Evaluation):**
     (a) $F_{ij} = F_{ji} \ge 0$ and $\sum_j F_{ij} = \frac{1}{M}\sum_k w_{ik}\frac{\sum_j w_{jk}}{d_k} = \frac{o_i}{M} \equiv \pi_i$, so the Markov chain is strictly reversible with exact stationary distribution $\pi_i = o_i/M$ and requires no teleportation ($\tau=0$). Moreover, every active node satisfies $F_{ii} = \frac{1}{M}\sum_k w_{ik}^2/d_k > 0$, guaranteeing aperiodicity on every connected component.
     (b) The exact exit flux from module $c$ factors without materializing $W D^{-1} W^T$:
     $$q_{c\curvearrowright} = \sum_{i\in c,j\notin c} F_{ij} = \pi_c - \frac{1}{M}\sum_{k:d_k>0} \frac{w_{ck}^2}{d_k}, \qquad w_{ck} = \sum_{i\in c} w_{ik}.$$
     Numerically verified on a 30-node planted graph: $|F-F^T|_\infty = 8.67\times 10^{-19}$, $|F\mathbf{1}-\pi|_\infty = 6.94\times 10^{-18}$, and $|L_{\text{ret}}^{\text{fast}} - L_{\text{ret}}^{\text{matrix}}| = 1.95\times 10^{-14}$.
   - Control **`L_sym`**: 1-step Map Equation on $\frac{1}{2}(W+W^T)$ with $\tau=0$, isolating the effect of the 2-step return-trip operator from mere symmetrization.
   - WFH diagnostic **`L_ret_off`**: `L_ret` applied to off-diagonal flows ($w_{ii}=0$).
4. **`S_a` & `S_ao`** (Weighted directed Asymptotical Surprise; Traag et al. 2015 Eqs. 2–3): $S_a = M D_{\mathrm{KL}}(q\parallel \langle q\rangle)$ with $q = \sum_r w_{rr}/M$, $\langle q\rangle = \sum_r n_r^2 / N^2$; `S_ao` removes self-loops ($q_{\text{off}}, \langle q\rangle_{\text{off}} = \sum_r n_r(n_r-1)/[N(N-1)]$). Because `S_a` suffers a **self-loop local-maximum barrier** from singletons (30-node planted check: $S_{\text{sing}}=1804.89 > S_{\text{1-pair}}=1771.53 \ll S_{\text{truth}}=2883.21$), we report both naive Louvain and multi-start refined optima initialized from `Q_dir`/`L_ret`/`L_sym`/`L_dir_l05`.
5. **`SBM_MG` & `SBM_W`** (Microcanonical directed SBM MDL; Morel-Balbi & Kirkley 2024 Eqs. 11–16, base-2 bits):
   $$\Sigma^{\text{MG}} = -\log_2 P(b) + \log_2\binom{B^2+W-1}{W} + \sum_{r,s}\log_2\binom{n_r n_s + w_{rs}-1}{w_{rs}},$$
   $$\Sigma^{\text{W}} = -\log_2 P(b) + \log_2\binom{B^2+E-1}{E} + \log_2\binom{B^2+W-1}{W} + \sum_{r,s}\left[\log_2\binom{n_r n_s}{e_{rs}} + \log_2\binom{w_{rs}-1}{e_{rs}-1}\right].$$
   Evaluated across all candidate partitions plus exact scalar-delta local node-move refinement (verified exact to $\le 10^{-4}$ bits against `eval_sbm_mdl` for all 6 saved refined partitions).
6. **`Q_rad`** (Zero-parameter Radiation-null modularity): $Q_{\text{rad}} = \frac{1}{M_{\text{off}}}\sum_r \sum_{i\neq j\in C_r}(w_{ij} - W^{\text{rad}}_{ij})$ where $W^{\text{rad}}_{ij}$ is the finite-size-normalized radiation expectation using great-circle intervening jobs $s_{ij}$, preserving origin out-commuting $o_i^{\text{out}}$.
7. **`CS_primary` & `Perc_primary`** (Endogenous-threshold directed flow-share filtration): connect each $i$ to $\arg\max_{j\neq i} (w_{ij}/o_i)$ iff that primary share $\ge \theta$ (also tested `wcc`, all links $\ge\theta$), selecting $\theta^*$ endogenously by maximizing our worker-weighted Global Interaction Index $\mathrm{CS}_w(\theta)$ (`CS_primary`, adapting OECD 2026 Box 3.1 p. 37) or non-giant percolation susceptibility $\chi(\theta) = \sum_{c\neq c_{\max}} n_c^2 / \sum_{c\neq c_{\max}} n_c$ (`Perc_primary`). Compared against the ad-hoc EU-OECD `15%` threshold (`EU15_prim`).

### 3.2 Exact Resolution-Limit Theorem (K-City Ring)

Consider $K$ identical cities (even $K$, equal flow $f=M/K$) on a ring, each retaining $(1-\ell)f$ internally and sending $\frac{\ell}{2}f$ to each adjacent city. Comparing the true $K$-city partition against merging adjacent pairs into $K/2$ super-cities:

- **`Q_dir`**: $\Delta Q = \frac{\ell}{2} - \frac{1}{K} > 0 \iff \ell > \ell^*_Q(K) = \frac{2}{K}$.
- **`L_sym` ($\tau=0$)**: Exact difference (coarse minus true; merging wins when $\Delta L_1 < 0$):
  $$\Delta L_1 = \frac{\ell}{2}\log_2\ell - \frac{\ell}{2} - \frac{\ell}{2}\log_2 K + \left(1+\frac{\ell}{2}\right)\log_2(2+\ell) - (1+\ell)\log_2(1+\ell).$$
  Expanding for small $\ell$ gives $\Delta L_1 = 1 - \frac{\ell}{2}\log_2(K/\ell) - \frac{\ell}{2\ln 2} + O(\ell^2)$, so merging occurs at leading order when $\frac{\ell}{2}\log_2(K/\ell) \gtrsim 1$.
- **`L_ret` ($\tau=0$)**: Effective 2-step leakage is $r_t = 2\ell - \frac{3}{2}\ell^2$ (true) and $r_c = \ell - \frac{1}{2}\ell^2$ (coarse), giving exact difference (coarse minus true; merging wins when $\Delta L_2 < 0$):
  $$\Delta L_2 = r_t\log_2 r_t - r_c\log_2 r_c + (r_c - r_t)\log_2 K - 2r_c + (1+r_c)\log_2(2+2r_c) - (1+r_t)\log_2(1+r_t).$$
  Expanding for small $\ell$ (with $r_c - r_t = -\ell + \ell^2$ and $\ell^2\log_2 K = O(\ell)$ near threshold) gives $\Delta L_2 = 1 - \ell\log_2(K/(2\ell)) + \ell(1 - 1/\ln 2) + O(\ell^2)$, so merging occurs at leading order when $\ell\log_2(K/\ell) \gtrsim 1$ (equivalently $\ell\log_2(K/(2\ell)) \gtrsim 1$), half the threshold of `L_sym`.
- **`S_a`**: Exact difference (coarse minus true; merging wins when $\Delta S_a > 0$) is $\Delta S_a/M = D_{\mathrm{KL}}(1-\ell/2 \parallel 2/K) - D_{\mathrm{KL}}(1-\ell \parallel 1/K)$. Expanding for $K\to\infty$ yields $\frac{\ell}{2}\ln K - (1-\frac{\ell}{2})\ln 2 + H_e(\ell) - H_e(\ell/2) + O(1/K)$ (with $H_e(p)=-p\ln p-(1-p)\ln(1-p)$), which in bits for small $\ell$ is $\frac{\ell}{2}\log_2(K/\ell) - 1 + O(\ell)$—giving the **exact same leading asymptotic condition** $\frac{\ell}{2}\log_2(K/\ell) \sim 1$ as `L_sym`! *(Relation to prior work: Traag et al. 2015 Eqs. 24–25 derived exponential $r\sim 2n_c^2$ scaling for an unweighted ring of cliques; Kawamoto & Rosvall 2015 analyzed the two-level Map Equation's inter-module link limit. Theorem 1 provides the exact weighted thresholds at fixed per-city leakage and proves the asymptotic equivalence ratios $\ell^*_{S_a}/\ell^*_{L_{\text{sym}}}\to 1^+$ and $\ell^*_{L_{\text{ret}}}/\ell^*_{L_{\text{sym}}}\to 1/2^+$.)*

**Numerical verification at $K=20, \ell=0.25$:** $|\Delta Q_{\text{num}}-\Delta Q_{\text{ana}}| = 4.16\times 10^{-17}$, $|\Delta L_1|=4.44\times 10^{-16}$, $|\Delta L_2|=0.00$, $|\Delta S/M|=1.80\times 10^{-16}$.

| $K$ | $\ell^*_{Q_{\text{dir}}}$ | $\ell^*_{L_{\text{sym}}}$ | $\ell^*_{L_{\text{ret}}}$ | $\ell^*_{S_a}$ | $\ell^*_{S_a}/\ell^*_{L_{\text{sym}}}$ | $\ell^*_{L_{\text{ret}}}/\ell^*_{L_{\text{sym}}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.20000 | 0.29324 | 0.17756 | 0.33754 | 1.1511 | 0.6055 |
| 100 | 0.02000 | 0.18702 | 0.10431 | 0.19592 | 1.0476 | 0.5578 |
| 1,000 | 0.00200 | 0.13890 | 0.07506 | 0.14226 | 1.0242 | 0.5404 |
| $10^4$ | 0.00020 | 0.11101 | 0.05897 | 0.11266 | 1.0149 | 0.5312 |
| $10^6$ | $2\times 10^{-6}$ | 0.07966 | 0.04155 | 0.08024 | 1.0074 | 0.5216 |
| $10^9$ | $2\times 10^{-9}$ | 0.05626 | 0.02897 | 0.05646 | 1.0036 | 0.5149 |
| $10^{12}$ | $2\times 10^{-12}$ | 0.04360 | 0.02230 | 0.04369 | **1.0021** | **0.5114** |

### 3.3 Proposition: Opposite-Sign Flow-Count Scaling of Microcanonical `SBM_MG` vs. `SBM_W`

Under $w_{ij} \mapsto \lambda w_{ij}$ with fixed support $E$ (dense-weight regime $w_{rs} \gg n_r n_s$), Stirling expansion of the multiset and binomial coefficients yields exact leading $\log_2\lambda$ coefficients:
- `SBM_MG`: $\alpha_{\text{MG}}(\mathcal{P}) = (B^2 - 1) + \sum_{\text{active }(r,s)} (n_r n_s - 1)$.
- `SBM_W`: $\alpha_{\text{W}}(\mathcal{P}) = (B^2 - 1) + E - E_{\text{blk}}$, where $E_{\text{blk}}$ is the number of nonempty blocks.

Unlike multinomial/Poisson likelihoods (which scale as $O(\lambda M)$), both microcanonical MDLs scale as **$O(\log_2\lambda)$** in real commuting matrices ($\bar{w} \approx 159\text{--}1{,}289$). *(Note: in integer-rounded empirical tests on Sweden 2019, $\lambda=0.01$ and $0.1$ round weights $<0.5$ to $0$, shrinking $E$ from $31{,}758$ to $2{,}961$ and $9{,}540$; the fixed-support-$E$ Stirling formula strictly applies for $\lambda\ge 1$, where $E=31{,}758$ is unchanged.)* Moreover, on Sweden 2019 (`Q_dir` $B=25$ vs. `L_ret` $B=90$):
- `SBM_MG`: $\alpha_{\text{MG}}(Q_{\text{dir}}) = 84{,}099 > \alpha_{\text{MG}}(L_{\text{ret}}) = 77{,}146$ (sparse inactive blocks in `L_ret` save more node-pairs than $\Delta B^2$ costs!), predicting $\Delta(\lambda=10\to 100) = +23{,}097$ bits vs. exact $+22{,}762$ bits (1.45% finite-$w$ residual). Empirically, `SBM_MG` **flips sign** from preferring `Q_dir` at $\lambda=10$ ($-10{,}836$) to preferring `L_ret` at $\lambda=100$ ($+11{,}926$).
- `SBM_W`: $\alpha_{\text{W}}(Q_{\text{dir}}) = 31{,}757 < \alpha_{\text{W}}(L_{\text{ret}}) = 34{,}738$, predicting $\Delta(\lambda=10\to 100) = -9{,}903$ bits vs. exact $-9{,}898$ bits (0.04% residual), pushing monotonically **coarser** ($-31.2\text{k} \to -51.8\text{k} \to -57.3\text{k} \to -67.2\text{k} \to -77.1\text{k}$ bits across $\lambda=0.01\text{--}100$).

Thus neither `SBM_MG` nor `SBM_W` is invariant to census sample size / population count $\lambda$, and they fail in opposite directions.

![Analytical resolution limits and country-concatenation collapse](fig1_resolution_limits.png)

---

## 4. Quantitative Validation Criteria

To balance internal cohesion against cross-boundary leakage without favoring either $B=1$ or $B=N$, we evaluate every partition on:
1. **Global & Inter-Unit Cohesion / Leakage:** $\mathrm{SC}_g = \frac{1}{M}\sum_r w_{rr}$ ($\Lambda = 1-\mathrm{SC}_g$) and diagonal-stripped $\mathrm{SC}_{\text{off}} = \frac{\sum_r w_{rr}-\sum_i w_{ii}}{M-\sum_i w_{ii}} \in [0,1]$ (equals $0$ at $B=N$, $1$ at $B=1$).
2. **Tail Self-Containment:** Symmetric $\mathrm{SC}_r = \frac{2 w_{rr}}{o_r + d_r}$; median $\mathrm{SC}_m$ and 10th percentile $\mathrm{SC}_{p10}$ (penalizes leaky small towns hidden by high $\mathrm{SC}_g$). *(Note: OECD 2026 Box 3.1 p. 37 defines `SC(D) = w_cc / max(o_c, d_c)`, which is strictly bounded by the two directional ratios; we report symmetric $\mathrm{SC}_r$ in tables alongside `SC_min_rj_med` in JSON outputs.)*
3. **OECD (2026)-Style Structural Criteria:** **Worker-weighted** Global Interaction Index $\mathrm{CS}_w$ (adapting OECD 2026 Box 3.1 p. 37's unweighted $1/N_i$ unit mean to weights $o_i/M$; penalizes both singletons and over-merged weak aggregates), worker–job balance $\mathrm{Bal} = 1 - \mathrm{Gini}(o_r/d_r)$, and area/worker homogeneity $\mathrm{Hom}_a, \mathrm{Hom}_w = 1 - \mathrm{Gini}$. *Independent verification against the literal unweighted `1/N_i` OECD Box 3.1 formula confirms all qualitative rankings:* SE 2019: `L_ret 0.0159` (#1) $>$ `L_sym/L_dir_l05 0.0156` $>$ `CS_primary 0.0141` $>$ `S_ao 0.0135` $>$ `EU15 0.0129` $>$ `Q_dir 0.0102` $\gg$ refined `SBM_W/MG 0.0037/0.0044`; UK LTLA INP: `L_dir_l05 0.0338`, `L_sym 0.0331`, `CS_primary 0.0330`, `L_ret 0.0280`, `S_ao 0.0248`, `EU15 0.0236`, `Q_dir 0.0166`; US 2020: `L_sym 0.0189`, `L_dir_l05 0.0188`, `CS_primary 0.0168`, `EU15 0.0164`, `L_ret 0.0157` ($>$ `CZ2020 0.0150`), `S_ao 0.0151`, `Q_dir 0.0036`.
4. **Town-to-Metro Commensurability:** Dynamic range $\log_{10}(\max o_r / \min o_r)$, slope $\mathrm{SClp} = \mathrm{dSC}_r/\mathrm{d}\log_{10} o_r$, and quartile medians $Q_1\text{--}Q_4$.
5. **Spatial Contiguity:** Morel-Balbi & Kirkley (2024) $\mathrm{CVM}$ (Eqs. 20–21, US county adjacency).
6. **External Socioeconomic Scaling:** Log-log OLS $\beta$ with HC1 SE, 1,000-rep cluster bootstrap 95% CI, $R^2$, quadratic curvature, small-half vs. large-half $\beta$, and **both** residential ($o_c$) and workplace ($d_c$) denominators.

---

## 5. Cross-Country Empirical Results

### 5.1 Sweden 2019 (pre-COVID, $N=290$, $M=5.05\text{M}$, $\sigma=0.661$; 2021 stability noted)

| Method | $B$ | $\mathrm{SC}_g$ | $\mathrm{SC}_{\text{off}}$ | $\mathrm{SC}_m$ | $\mathrm{SC}_{p10}$ | $\mathrm{CS}_w$ | $\mathrm{Bal}$ | $\mathrm{Hom}_a$ | $\mathrm{Dec}$ | $\mathrm{SClp}$ | Sing | $\beta_{\text{inc}}$ (SE, $R^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Q_dir` | 25 | 0.931 | 0.796 | 0.940 | 0.863 | 0.042 | 0.975 | 0.482 | 1.63 | +0.046 | 2 | 1.030 (0.012, 0.998) |
| `L_dir_l05` | 158 | 0.855 | 0.572 | 0.798 | 0.649 | 0.048 | 0.931 | 0.504 | 2.98 | +0.054 | 98 | 1.011 (0.004, 0.998) |
| **`L_ret`** | **90** | **0.901** | **0.709** | **0.864** | **0.787** | **0.049** | **0.970** | **0.550** | **3.01** | **+0.038** | **35** | **1.006 (0.004, 0.999)** |
| `L_sym` | 160 | 0.854 | 0.568 | 0.796 | 0.636 | 0.048 | 0.926 | 0.495 | 2.98 | +0.059 | 98 | 1.011 (0.003, 0.998) |
| `S_a` (self) | 240 | 0.796 | 0.397 | 0.706 | 0.490 | 0.036 | 0.879 | 0.406 | 2.91 | +0.065 | 212 | 1.016 (0.004, 0.994) |
| `S_ao` | 103 | 0.908 | 0.729 | 0.842 | 0.597 | 0.041 | 0.923 | 0.453 | 3.06 | +0.099 | 50 | 1.008 (0.003, 0.998) |
| `Q_rad` | 8 | 0.810 | 0.440 | 0.809 | 0.748 | 0.008 | 0.979 | 0.577 | 1.45 | +0.014 | 0 | 1.026 (0.006, 1.000) |
| `CS_primary` ($\theta^*=0.120$) | 130 | 0.888 | 0.671 | 0.829 | 0.672 | 0.047 | 0.954 | 0.465 | 3.02 | +0.074 | 87 | 1.007 (0.003, 0.998) |
| `EU15_prim` | 157 | 0.873 | 0.625 | 0.792 | 0.640 | 0.047 | 0.943 | 0.443 | 3.01 | +0.072 | 119 | 1.007 (0.004, 0.998) |
| `Lan_21` | 21 | 0.935 | 0.809 | 0.944 | 0.860 | 0.036 | 0.976 | 0.507 | 1.63 | +0.007 | 1 | 1.031 (0.011, 0.999) |
| `Admin` | 290 | 0.661 | 0.000 | 0.683 | 0.409 | 0.000 | 0.870 | 0.393 | 2.65 | −0.039 | 290 | 1.021 (0.004, 0.993) |

*Note:* `L_ret` achieves the **#1 highest $\mathrm{CS}_w$ ($0.049$; unweighted OECD `1/N_i` also #1 at $0.0159$)**, **#1 highest $\mathrm{SC}_{p10}$** among labor-market partitions ($0.787$), **flattest $\mathrm{SClp}$** ($+0.038$), and recovers Stockholm (28 munis, 1.22M), Gothenburg (13, 521k), Malmö (14, 357k), Uppsala (5, 154k), and Kiruna (1, 12.3k). Sweden 2021 reproduces nearly identically: `L_ret` $B=87$ ($\mathrm{AMI}=0.984$ vs. 2019), $\mathrm{SC}_g=0.895$, $\mathrm{SC}_{\text{off}}=0.700$, $\mathrm{SC}_{p10}=0.780$, $\mathrm{CS}_w=0.049$, $\mathrm{Bal}=0.967$, $\mathrm{SClp}=+0.034$. Because SCB `SamForvInk1` is personal earned income (nearly proportional to workers), $\beta_{\text{inc}} \approx 1.01\text{--}1.03$ across all partitions.

### 5.2 UK (England & Wales) 2021 LTLA — In-Person ($M=15.1\text{M}$, $\sigma=0.551$) vs. All incl. WFH ($M=27.7\text{M}$, $\sigma=0.755$)

| Method (In-Person) | $B$ | $\mathrm{SC}_g$ | $\mathrm{SC}_{\text{off}}$ | $\mathrm{SC}_m$ | $\mathrm{SC}_{p10}$ | $\mathrm{CS}_w$ | $\mathrm{Bal}$ | $\mathrm{Hom}_a$ | $\mathrm{SClp}$ | Sing | $\beta_{\text{gdp21}\sim o}$ [95% boot CI] ($R^2$) | $\beta_{\text{gdp21}\sim d}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `Q_dir` | 22 | 0.909 | 0.798 | 0.917 | 0.841 | 0.020 | 0.984 | 0.726 | +0.042 | 0 | 1.274 [1.043, 1.461] (0.935) | 1.232 |
| `L_dir_l05` | 103 | 0.786 | 0.523 | 0.777 | 0.626 | 0.035 | 0.955 | 0.607 | +0.078 | 30 | 1.127 ($R^2=0.914$) | — |
| **`L_ret`** | **55** | **0.867** | **0.703** | **0.854** | **0.783** | **0.031** | **0.976** | **0.698** | **+0.042** | **5** | **1.122 [1.036, 1.200] (0.956)** | **1.119** |
| `L_sym` | 97 | 0.802 | 0.559 | 0.781 | 0.626 | 0.035 | 0.960 | 0.607 | +0.099 | 26 | 1.115 [1.032, 1.192] (0.920) | 1.101 |
| `S_a` (self) | 140 | 0.745 | 0.433 | 0.687 | 0.436 | 0.035 | 0.930 | 0.496 | +0.216 | 47 | 0.866 [0.581, 1.070] (0.692) | 1.015 |
| `S_ao` | 42 | 0.877 | 0.726 | 0.862 | 0.705 | 0.026 | 0.971 | 0.576 | +0.084 | 3 | 1.042 [0.994, 1.177] (0.967) | 1.027 |
| `Q_rad` | 7 | 0.729 | 0.397 | 0.729 | 0.659 | 0.002 | 0.987 | 0.672 | +0.047 | 0 | n/a ($n=3$ complete; 4/7 lack GDP) | n/a |
| `CS_primary` ($\theta^*=0.075$) | 93 | 0.791 | 0.534 | 0.778 | 0.536 | 0.036 | 0.955 | 0.548 | +0.157 | 13 | 1.026 [0.905, 1.143] (0.879) | 1.044 |
| `EU15_prim` | 234 | 0.644 | 0.208 | 0.602 | 0.347 | 0.025 | 0.917 | 0.441 | +0.244 | 169 | 0.767 [0.418, 1.032] (0.500) | 1.000 |
| `Admin` | 331 | 0.551 | 0.000 | 0.531 | 0.323 | 0.000 | 0.896 | 0.402 | +0.149 | 331 | 0.806 [0.477, 1.028] (0.446) | 1.042 |

`L_ret` recovers London (43 LTLAs, 2.14M in-person workers), Birmingham (13, 0.83M), Manchester (11, 0.76M), Leeds (8, 0.69M), Cardiff (10, 0.40M), and only 5 singletons (York, Herefordshire, Isle of Wight, Pembrokeshire, Powys; 1.34% of workers). It yields $\beta_{\text{gdp19}}=1.119\pm 0.047$ ($R^2=0.954$), excludes City of London sensitivity $\beta_{\text{noCoL}}=1.080$, and exhibits flat size scaling (small half $1.094$, large half $1.128$, vs. `Q_dir` $1.127 / 1.467$ and `Admin` $0.508 / 1.002$).

**WFH diagonal-inflation test (UK LTLA ALL vs. IN-PERSON):** Adding WFH shifts $\sigma$ from $0.551$ to $0.755$, yielding $\mathrm{AMI}_{\text{ALL vs. INP}}$ of: **`S_ao`: $1.000$** ($B=42\to 42$), **`CS_primary`: $0.944$** ($93\to 97$, adapting $\theta^*: 0.075\to 0.040$), `Q_dir`: $0.858$ ($22\to 33$), `L_ret`: $0.678$ ($55\to 137$, $\beta_{\text{gdp21}}=0.992$), `EU15_prim`: $0.315$ ($234\to 311$, 294 singletons), and `L_sym`: $0.311$ ($97\to 269$, 223 singletons). Stripping the diagonal (`L_ret_off`) restores exact WFH count invariance ($B=22$, $\mathrm{SC}_{\text{off}}=0.827$ in both) but over-merges (`SE`: $B=19$).

### 5.3 United States 2020 (50+DC, $N=3{,}144$, $M=153.6\text{M}$, $\sigma=0.728$)

| Method | $B$ | $\mathrm{SC}_g$ | $\mathrm{SC}_{\text{off}}$ | $\mathrm{SC}_m$ | $\mathrm{SC}_{p10}$ | $\mathrm{CS}_w$ | $\mathrm{Bal}$ | $\mathrm{Hom}_a$ | $\mathrm{SClp}$ | $\mathrm{CVM}$ | $\mathrm{AMI}_{\text{CZ20}}$ | $\beta_{\text{ap}\sim o}$ [95% CI] | $\beta_{\text{emp}\sim o}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `Q_dir` | 73 | 0.980 | 0.926 | 0.978 | 0.969 | 0.017 | 0.995 | 0.542 | +0.005 | 0.20 | 0.587 | 1.164 [1.117, 1.220] | 1.047 |
| `L_dir_l05` | 1,417 | 0.897 | 0.620 | 0.838 | 0.694 | 0.037 | 0.929 | 0.493 | +0.038 | 0.00 | 0.660 | 1.141 (SE 0.008) | 1.101 |
| **`L_ret`** | **747** | **0.945** | **0.797** | **0.906** | **0.810** | **0.034** | **0.964** | **0.527** | **+0.024** | **0.02** | **0.792** | **1.127 [1.110, 1.144]** | **1.087** |
| `L_sym` | 1,350 | 0.906 | 0.653 | 0.845 | 0.706 | 0.037 | 0.937 | 0.486 | +0.035 | 0.01 | 0.689 | 1.149 [1.136, 1.162] | 1.106 |
| `S_a` (self) | 2,652 | 0.899 | 0.629 | 0.709 | 0.492 | 0.033 | 0.854 | 0.440 | +0.078 | 0.00 | 0.235 | 1.176 (SE 0.007) | 1.136 |
| `S_ao` | 1,729 | 0.944 | 0.796 | 0.773 | 0.539 | 0.031 | 0.870 | 0.406 | +0.095 | 0.01 | 0.543 | 1.169 [1.156, 1.183] | 1.132 |
| `CS_primary` ($\theta^*=0.115$) | 1,411 | 0.912 | 0.675 | 0.830 | 0.680 | 0.036 | 0.938 | 0.441 | +0.048 | 0.00 | 0.657 | 1.131 [1.117, 1.146] | 1.091 |
| `Perc_primary` ($\theta^*=0.010$) | 408 | 0.954 | 0.832 | 0.930 | 0.838 | 0.031 | 0.977 | 0.453 | +0.026 | 0.03 | 0.712 | 1.100 (SE 0.013) | 1.059 |
| `EU15_prim` | 1,764 | 0.884 | 0.574 | 0.793 | 0.637 | 0.036 | 0.921 | 0.444 | +0.048 | 0.00 | 0.571 | 1.146 [1.131, 1.160] | 1.101 |
| `CZ2020` (official) | 583 | 0.926 | 0.727 | 0.909 | 0.820 | 0.034 | 0.967 | 0.532 | +0.007 | 0.03 | 1.000 | 1.141 [1.120, 1.167] | 1.089 |
| `Admin` | 3,144 | 0.728 | 0.000 | 0.684 | 0.479 | 0.000 | 0.850 | 0.461 | +0.014 | 0.00 | — | 1.191 [1.178, 1.203] | 1.135 |

`L_ret` reproduces NYC (9 counties, 5.85M vs. `CZ2020` 7, 5.33M), Chicago (9, 4.26M vs. 11, 4.43M), LA (4, 8.28M vs. 7, 8.76M), Seattle (7, 2.36M vs. 10, 2.56M), Houston (11, 3.30M vs. 13, 3.34M), and Boston (12, 3.56M vs. 7, 2.86M), while merging Washington DC–Baltimore (32, 4.75M vs. 13, 2.19M) and enlarging Atlanta (34, 3.06M vs. 16, 1.90M)—matching Theorem 1's tighter critical leakage. Its 190 singletons (6.0% of counties, median 6,047 workers) hold only **4.86%** of the US workforce. Scaling invariance is exact across size halves (`L_ret` `ap`: small half $1.145$, large half $1.147$, curvature $+0.000$; `CONUS-ex-CT` $n=713$: $\beta_{\text{ap}}=1.139\pm 0.008, R^2=0.983$, $\beta_{\text{emp}}=1.088\pm 0.007, R^2=0.990$; `CZ2020`: $1.156\pm 0.012$, $1.092\pm 0.010$). Establishments scale sublinearly (`L_ret` $\beta_{\text{est}}=0.944\pm 0.005$, `CZ2020` $0.947\pm 0.007$). Pure CBP internal payroll-vs-jobs gives $\beta_{\text{ap}\sim\text{cbpEmp}}=1.039$ (`L_ret`) vs. $1.050$ (`CZ2020`) and $1.113$ (`Q_dir`).

**`L_ret` Town-to-Metro Commensurability Quartiles ($\mathrm{SC}_r$ median):**
- SE 2019 ($B=90$, $1{,}190\text{--}1.22\text{M}$): $Q_1=0.847, Q_2=0.865, Q_3=0.859, Q_4=0.904$ ($Q_4-Q_1=+0.057$)
- SE 2021 ($B=87$, $1{,}137\text{--}1.23\text{M}$): $Q_1=0.841, Q_2=0.859, Q_3=0.843, Q_4=0.898$ ($Q_4-Q_1=+0.057$)
- UK INP ($B=55$, $31.6\text{k--}2.14\text{M}$): $Q_1=0.843, Q_2=0.837, Q_3=0.835, Q_4=0.885$ ($Q_4-Q_1=+0.042$)
- US 2020 ($B=747$, $217\text{--}8.28\text{M}$): $Q_1=0.894, Q_2=0.887, Q_3=0.897, Q_4=0.941$ ($Q_4-Q_1=+0.047$)

![Cross-country cohesion-leakage tradeoff and town-to-metro commensurability](fig2_cross_country_tradeoff.png)

![Urban scaling exponents, denominator check, and WFH robustness](fig3_scaling_and_wfh.png)

### 5.4 Unconstrained SBM MDL Collapse (Morel-Balbi & Kirkley 2024)

| Dataset | Candidate | Candidate $B$ | Candidate MDL (bits) | $\mathrm{SC}_{\text{off}}$ / $\mathrm{CS}_w$ | Refined $B$ | Refined MDL (bits) | Refined $\mathrm{SC}_{\text{off}}$ / $\mathrm{CS}_w$ |
|---|---|---:|---:|---|---:|---:|---|
| SE 2019 (`SBM_W`) | `Q_dir` | 25 | 233,927.5 | 0.796 / 0.042 | 25 | 203,014.7 | **0.294 / 0.004** |
| SE 2019 (`SBM_MG`) | `Q_dir` | 25 | 257,046.4 | 0.796 / 0.042 | 66 | 205,114.6 | **0.162 / 0.004** |
| SE 2021 (`SBM_W`) | `Q_dir` | 25 | 242,016.5 | 0.786 / 0.042 | 25 | 209,417.1 | **0.290 / 0.004** |
| UK INP (`SBM_MG`) | `S_ao` | 42 | 432,848.2 | 0.726 / 0.026 | 41 | 413,673.6 | **0.514 / 0.019** |
| UK INP (`SBM_W`) | `S_ao` | 42 | 436,363.6 | 0.726 / 0.026 | 41 | 416,883.2 | **0.474 / 0.016** |

In US 2020, even the trivial `One_block` ($B=1$, `MDL_W = 2,333,402`) beats `CZ2020` (`4,996,958`), `L_ret` (`6,887,183`), and `Perc_primary` (`3,460,398`), losing only to `Q_dir` (`1,767,696`). Thus without an assortative or spatial-contiguity constraint, microcanonical SBM MDL favors non-cohesive role blocks over functional cities.

### 5.5 Synthetic Planted Urban-Scaling Test (True $\beta = 7/6$)

We planted $K=60$ cities spanning 2.5 decades (2k–600k) split into $N=159$ core+suburb units with uniform inter-city ring leakage $\ell=0.10$ (true city $\beta=1.1779, R^2=0.9948$; split administrative $\beta=0.9504, R^2=0.5035$): `CS_primary` and `EU15_prim` recover $B=60$ ($\mathrm{AMI}=1.000, \beta=1.1779$); `L_dir_l05` gives $B=63$ ($\mathrm{AMI}=0.980, \beta=1.196, R^2=0.841$); `L_ret` merges neighboring low-size ring cities to $B=35$ ($\mathrm{AMI}=0.773$—matching Theorem 1's $\ell^*_{L_{\text{ret}}}(60)\approx 0.115$!) yet still recovers $\beta=1.1711\pm 0.023$ ($R^2=0.9894$); `Q_dir` over-merges to $B=23$ ($\mathrm{AMI}=0.662$); `L_sym` gives $B=52$ ($\beta=1.299$). This cleanly contrasts homogeneous planted rings (where threshold rules excel) against heterogeneous real countries (where `L_ret` excels).

![SBM MDL collapse, lambda-scaling, and finite-sample stability](fig4_sbm_lambda_and_stability.png)

---

## 6. Invariance, Spatial Aggregation, and Convergence Tables

### 6.1 Disjoint-Union / Country-Concatenation Invariance

| Test | `Q_dir` | `L_sym` | `L_ret` | `S_ao` | `CS_primary` | `EU15_prim` |
|---|---|---|---|---|---|---|
| $2\times$SE ($\ell_{\text{cross}}=0$): $B$ (AMI) | 17/25 (0.921) | 143/160 (0.916) | 84/90 (0.961) | 84/103 (0.852) | **130 (1.000)** | **157 (1.000)** |
| $4\times$SE ($\ell_{\text{cross}}=0$): $B$ (AMI) | 12/25 (0.824) | 132/160 (0.855) | 73/90 (0.898) | 74/103 (0.838) | **130 (1.000)** | **157 (1.000)** |
| $8\times$SE ($\ell_{\text{cross}}=0$): $B$ (AMI) | 7/25 (0.720) | 117/160 (0.782) | 65/90 (0.866) | 57/103 (0.763) | **130 (1.000)** | **157 (1.000)** |
| $8\times$SE (1% Stockholm bridge): $B$ (AMI) | 7 (0.720) | 117 (0.782) | 65 (0.866) | 57 (0.763) | **130 (1.000)** | **157 (1.000)** |
| $\mathrm{SE}\sqcup\mathrm{UK}_{\text{inp}}\sqcup\mathrm{US}$: SE | 25→2 (0.224) | 160→101 (0.737) | 90→55 (0.812) | 103→152 (0.753) | 130→128 (0.987) | **157 (1.000)** |
| $\mathrm{SE}\sqcup\mathrm{UK}_{\text{inp}}\sqcup\mathrm{US}$: UK | 22→5 (0.603) | 97→73 (0.871) | 55→36 (0.807) | 42→40 (0.954) | 93→163 (0.761) | **234 (1.000)** |
| $\mathrm{SE}\sqcup\mathrm{UK}_{\text{inp}}\sqcup\mathrm{US}$: US | 73→69 (0.958) | 1350→1328 (0.971) | 747→728 (0.974) | 1729→1506 (0.884) | 1411 (1.000) | **1764 (1.000)** |

*Note:* Adding a 1% Stockholm-to-Stockholm bridge keeps 1/8 capitals merged in every method; collapse is purely global-scale (resolution-limit) driven.

### 6.2 UK Spatial Aggregation (MSOA $N=7{,}264 \to$ LTLA $N=331$, 22× Resolution Change)

- **`Q_dir`** (full $w\ge 1$): in-person $B=22$ vs. $22$ ($\mathrm{AMI}=0.901$); all $B=34$ vs. $33$ ($\mathrm{AMI}=0.911$).
- **`CS_primary`** (full $w\ge 1$): hits grid floor $\theta^*=0.020$; in-person $B=579$ vs. $93$ ($\mathrm{AMI}=0.734$); all $B=1{,}080$ vs. $97$ ($\mathrm{AMI}=0.681$).
- **`EU15_prim`** (full $w\ge 1$): disintegrates; in-person $B=6{,}084$ vs. $234$ ($\mathrm{SC}_{\text{off}}=0.078, \mathrm{AMI}=0.165$); all $B=7{,}077$ vs. $311$ ($\mathrm{SC}_{\text{off}}=0.015, \mathrm{AMI}=0.026$).
- **`L_ret` in-person truncation convergence** (evaluated on full $w\ge 1$ flow matrix; LTLA target $B=55$):
  - $w\ge 10$ ($15.3\%$ edges, $75.8\%$ workers): $B=100$, $\mathrm{SC}_g=0.796$, $\mathrm{SC}_{\text{off}}=0.775$, $\mathrm{AMI}=0.868$
  - $w\ge 5$ ($27.1\%$ edges, $85.1\%$ workers): $B=81$, $\mathrm{SC}_g=0.813$, $\mathrm{SC}_{\text{off}}=0.793$, $\mathrm{AMI}=0.889$
  - $w\ge 3$ ($41.7\%$ edges, $91.0\%$ workers): **$B=69$, $\mathrm{SC}_g=0.854$, $\mathrm{SC}_{\text{off}}=0.839$, $\mathrm{AMI}=0.921$, $\mathrm{NMI}=0.926$**

### 6.3 Algorithmic, Teleportation, Grid, Subsampling, Null-Model, and MOE Convergence

- **1-step `L_dir` teleportation sweep ($\tau=0.001, 0.01, 0.05, 0.10, 0.15, 0.30, 0.50$, `link` & `node`):** SE 2019 stays $B=149\text{--}167$ (`link`) and $149\text{--}178$ (`node`); UK LTLA in-person stays $B=99\text{--}107$ (`link`) and $99\text{--}106$ (`node`)—confirming `L_ret`'s $B=90$ (SE) and $55$ (UK) arise from the **2-step return-trip operator**, not $\tau$ or teleportation choice.
- **20-seed convergence (Sweden 2019):** `L_ret` $B\in[86,90]$, pairwise $\mathrm{AMI}=0.9823$ (min $0.9633$), best $L$ at $1/5/10/20$ seeds $=3.86252 / 3.86229 / 3.86229 / 3.86229$; `Q_dir` $B=[25,25]$, $\mathrm{AMI}=0.9883$; `L_sym` $B\in[156,161]$, $\mathrm{AMI}=0.9813$; `S_ao` $B\in[97,112]$, $\mathrm{AMI}=0.9336$ (noisier landscape).
- **Threshold-grid convergence (`CS_primary`, $\Delta\theta=0.02\to 0.01\to 0.005\to 0.002\to 0.001$):** SE 2019 $\theta^*: 0.130\to 0.120\to 0.120\to 0.136\to 0.136$ ($\mathrm{CS}_w=0.0473\to 0.0475$); UK INP $0.070\to 0.070\to 0.075\to 0.072\to 0.071$ ($\mathrm{CS}_w=0.0355\to 0.0356$); US 2020 $0.130\to 0.130\to 0.115\to 0.114\to 0.114$ ($\mathrm{CS}_w=0.0359\to 0.0362$). Even converged, $\theta^*$ varies nearly $2\times$ across countries.
- **Binomial worker subsampling (Sweden 2019, 5 reps each):** `L_ret` $\mathrm{AMI}=0.905$ ($1\%$), $0.956$ ($5\%$), $0.957$ ($10\%$), $0.988$ ($50\%$), with mean $B=88.8, 88.6, 88.0, 88.8$ (outperforming `S_ao` $0.837\text{--}0.941$ and `CS_primary` $0.832\text{--}0.984$).
- **Permutation null convergence ($R=50,100,200,400$, fixed cluster sizes, Sweden 2019):** `L_ret` $\mathrm{SC}_{\text{off}}=0.709$ vs. null $0.0271\pm 0.0176$ ($R=50, z=38.7$), $0.0247\pm 0.0157$ ($100, z=43.5$), $0.0248\pm 0.0156$ ($200, z=43.9$), $0.0234\pm 0.0142$ ($400, z=48.2$); $\mathrm{CS}_w=0.049$ vs. null $0.00042$. (Null $Q_{\text{dir}}=0.621$ reflects preserved self-loops $\sigma=0.661$.)
- **US ACS Margin-of-Error perturbation (5 MC draws, $\sigma_{\text{MOE}}=\mathrm{MOE}/1.64485$):** `L_ret` $B=747\to 749.8\pm 6.0$, $\mathrm{AMI}=0.9318$ (min $0.9278$); `Q_dir` $73\to 74.4\pm 1.4$ ($\mathrm{AMI}=0.9392$); `CS_primary` $1411\to 1378.0\pm 28.7$ ($\mathrm{AMI}=0.9334$).

---

## 7. Summary Trade-off Matrix and Exact Reproduction

| Property | `Q_dir` | `L_dir`/`L_sym` | **`L_ret`** | `S_a` (self) | `S_ao` | `SBM_MG`/`W` | `Q_rad` | `CS_primary` | `EU15_prim` |
|---|---|---|---|---|---|---|---|---|---|
| Zero free parameters | Yes | $\tau$ (insensitive) | **Yes ($\tau=0$)** | Yes | Yes | Yes | Yes | Yes | **No** (15%) |
| Disjoint-union invariant | No ($2/K$) | No ($\sim 2/\log_2 K$) | No ($\sim 1/\log_2 K$) | No | No ($\sim 2/\log_2 K$) | No ($\log\lambda$) | Approx. | Copies only | Yes |
| WFH-robust (UK $\mathrm{AMI}$) | Good (0.86) | Poor (0.31) | Moderate (0.68) | Poor | **Exact (1.00)** | — | — | **High (0.94)** | Poor (0.32) |
| Cross-country $\mathrm{SC}_{p10}$ & Bal | Over-merged | Leaky/sing. | **Best (0.78–0.81, 0.96–0.98)** | Shattered | Uneven | **Collapses** | **Collapses** | Moderate | Fails UK |
| Town-to-metro $\mathrm{SClp}$ | Flat (merged) | Moderate | **Flat (0.02–0.04)** | Steep | Steep (0.08–0.10) | — | — | Steep (0.05–0.16) | Steep |
| UK/US scaling & `CZ2020` | Too coarse | Good | **UK 1.12, US 1.13, AMI 0.79** | Biased | Good/skewed | — | Fails | Good/noisy | Fails UK |

**Scope and open limitations:** We test **commuting flows** in **three high-income countries** (US, UK/E&W, Sweden) without explicit spatial-contiguity enforcement during optimization (though `L_ret` achieves $\mathrm{CVM}=0.02$ endogenously). Still open: (i) non-commuting daily mobility (mobile-phone/GPS/transit), (ii) low- and middle-income / rapidly urbanizing countries and 1 km gridded human-presence data beyond UK MSOA ($N=7{,}264$), (iii) exact non-Potts impossibility proof across all 4 desiderata simultaneously, (iv) sub-county US LODES / contiguous `L_ret` hybrid, and (v) official comparison against full UK 2011 TTWA polygons and Sweden 69 LA-region polygons (we verified counts only via public metadata).

**Reproduction commands (1 CPU core, all scripts self-contained inside `submission/PC-014665/`):**
- Quick verification of all analytical theorems, exact $\log_2\lambda$ coefficients, and all 6 saved refined SBM MDLs (~0.3 s):
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/reproduce_all.py --verify-existing`
- **Full rerun of theory checks + 6 country/scale benchmark datasets from `submission/PC-014665/data/` (~11 min; measured 674.8 s on 1 CPU core):**
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/reproduce_all.py`
  *(Note: running `reproduce_all.py` overwrites `results/theory_verification.json` without the 3 appended diagnostic keys `conus_ex_ct`, `lret_size_quartiles`, and `uk_msoa_lret_w3`; `uk_msoa_lret_w3` is reproduced separately by `scripts/run_msoa_lret_w3.py`, and the other two are recomputable directly from `data/` + `results/*_parts.npz`.)*
- Companion analyses reproducing `sbm_mdl_summary.json`, `deep_diagnostics.json`, `invariance_convergence.json`, and `uk_msoa_lret_w3` (in `submission/PC-014665/scripts/`, reading `./data/` and `./results/`):
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/scripts/sbm_analysis.py` (~3 min)
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/scripts/deep_diagnostics.py` (~2 min)
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/scripts/run_rest_convergence.py` (~19 min; includes MSOA $w\ge 1$ `Q_dir`/`CS_primary`/`EU15_prim` + $w\ge 10, 5$ `L_ret`)
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/scripts/run_msoa_lret_w3.py` (~2.5 min)
- Regenerate all 4 figures from `results/` (~5 s):
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014665/make_figures.py`
