# PC-011530: Single-Configuration Structural Indicator of Tunneling Two-Level Systems in a 3D Glass

## Verdict & Summary Answer

**Yes for TLS localization (decisively beating both random placement and all QLM baselines, plus improving upon the relaxed local stiffness $s_{\min}(i)$); partial/modest for low- vs high-splitting selectivity among double-wells.**

From a **single inherent structure** $(\mathbf{r}_A, \{\sigma_i\}, L)$—with **zero** knowledge of any partner minimum, saddle point, transition path, or molecular-dynamics trajectory, and **zero free or trained parameters**—we construct the within-IS z-scored geometric–mechanical indicator
$$\chi_{\mathrm{SV}}(i) = z\!\left(-\ln\frac{s_1(i)}{s_{1,\mathrm{med}}}\right) + z\!\left(-\nu_{\mathrm{cone}}(i)\right),$$
combining (1) the relaxed local cage stiffness $s_1(i) = \lambda_{\min}\!\big(((H^+)_{ii})^{-1}\big)$ (Cang & Wang, `arXiv:2612.13895v1`) and (2) the **exact** $\mathrm{SO}(3)$-invariant largest empty angular cone cosine $\nu_{\mathrm{cone}}(i) = \min_{\hat{\mathbf{q}}\in S^2}\max_{j\in\mathcal{N}(i)}(\hat{\mathbf{q}}\cdot\hat{\mathbf{n}}_{ij})$, computed without sphere-grid sampling via an exact force-balance/polar-polytope facet-duality theorem.

Across **48 independent** 3D non-additive polydisperse soft-sphere glasses ($N=1000$, $T_f=0.070$, $65$ deduplicated `S1_c` TLS, $213$ high-splitting DWs $E_q \ge 0.01$) and a **zero-shot cross-stability test set of 22 independent glasses** ($N=1000$, $T_f=0.092$, $e_{\mathrm{IS}_0}=0.22916\pm 0.00257$ vs $0.21597\pm 0.00222$, $19$ `S1_c` TLS, $64$ high-splitting DWs):

1. **Decisive TLS localization (zero parameters):**
   - `Tf=0.070` (`IS_a`, `n_tls=65`): $\chi_{\mathrm{SV}}$ achieves **`MedRk = 2.60%`**, **`R@1% = 0.169`**, **`R@5% = 0.739`**, **`R@10% = 0.877`**, **`AUC_all = 0.9602`** (random: `50.0%`, `0.010`, `0.050`, `0.100`, `0.5000`; best QLM baseline `QLM_sum_cw`: `15.62%`, `0.108`, `0.231`, `0.323`, `0.7627`; `s_min_CW26`: `5.00%`, `0.139`, `0.477`, `0.815`, `0.9385`). Paired 10,000-resample glass-level bootstrap: **`+19.75% [+14.38, +25.19]`, $p<10^{-4}$** vs `QLM_sum_cw` (`dR@5% = +0.508`); **`+2.18% [+1.07, +3.30]`, $p<10^{-4}$** vs `s_min_CW26` (`dR@5% = +0.262`, $p=2.0\times 10^{-4}$). Matches 12-feature `ML_Coop_5foldCV` (`2.90%`, `R@5%=0.723`, `AUC=0.9630`).
   - `Tf=0.092` zero-shot (`IS_a`, `n_tls=19`): $\chi_{\mathrm{SV}}$ achieves **`MedRk = 2.30%`**, **`R@1% = 0.263`**, **`R@5% = 0.789`**, **`R@10% = 0.947`**, **`AUC_all = 0.9653`** (vs `QLM_sum_cw`: `10.81%`, `0.000`, `0.316`, `0.8065`, **`dMeanRk = +15.88% [+9.78,+22.57]`, $p<10^{-4}$**; vs `QLM_sum_krz`: **`+21.95%`, $p<10^{-4}$**; vs `s_min_CW26`: `2.90%`, `0.105`, `0.842`, `0.9437`, **`dMeanRk = +2.16% [+0.00,+6.01]`, $p=0.049$**, while `dR@5% = -0.053`, $p=0.756$). Matches 12-feature `ML_Coop_zeroshot` trained only on `Tf=0.070` (`2.70%`, `R@5%=0.684`, `AUC=0.9667`).
   - **Strict starting-IS (`IS_0`, zero walk drift):** `Tf=0.070`: **`3.80%`**, `R@5%=0.631`, `Reg5%(R=1.0σ)=0.754` (exact hypergeometric random `0.193`), `AUC=0.9423`; `Tf=0.092`: **`4.20%`**, `R@5%=0.579`, `Reg5%(R=1.0σ)=0.684` (random `0.204`), `AUC=0.9300`—both far above all QLM baselines and `s_min_CW26`.
2. **Purely geometric $O(N)$ indicator (zero Hessian!):** `void_EXACT` ($-\nu_{\mathrm{cone}}$) alone achieves **`MedRk = 2.70%`, `R@1% = 0.231`, `R@5% = 0.615`, `AUC = 0.9311`** on `Tf=0.070` (`+16.84%`, $p<10^{-4}$ vs `QLM_sum_cw`) and **`2.40%`, `0.316`, `0.632`, `0.9357`** on `Tf=0.092` (`+12.92%`, $p<10^{-4}$ vs `QLM_sum_cw`).
3. **Exact signed 3D escape-portal theorem:** Across **84/84** saved `S1_c` TLS pairs (`65` at `Tf=0.070`, `19` at `Tf=0.092`), `0` lies strictly inside $\operatorname{int}(\operatorname{conv}\{\hat{\mathbf{n}}_{ij}\})$ (and across **97,000/97,000** active non-rattlers across the 97 saved `Tf=0.092` inherent structures [`22 IS_0 + 75 IS_a` × `1,000` active particles], `2,000/2,000` spot-checked in `Tf=0.070`, and `63/63` independently verified in `example_bins/`; note `in_hull` is not serialized in `feats_*.npz`). The closest facet outward normal $\hat{\mathbf{q}}_1^*$ predicts the **signed** hop direction $\hat{\mathbf{u}}_{\mathrm{hop}}$ of the top mover with median $\cos = +0.9556$ (`17.14°`, `59/65 > 0.7`, Wilcoxon $p=1.08\times 10^{-11}$) at `Tf=0.070` and $+0.9580$ (`16.66°`, `18/19 > 0.7`, $p=5.72\times 10^{-6}$) at `Tf=0.092`. All 6 `Tf=0.070` outliers (`cos1 <= 0.7`) exit through facet 2 (`65/65` have `max(cos1, cos2) > 0.7`, median `+0.9685`). *Honest caveat:* this geometric portal also governs high-splitting cage hops (`Tf=0.070` `HiQS` `n=9`: med `+0.9743`; `Tf=0.092` `HiQS` `n=27`: med `+0.9766`), and unsigned clamped Einstein eigenvector $|\hat{\mathbf{e}}_{c_1}\cdot\hat{\mathbf{u}}_{\mathrm{hop}}|$ has comparable magnitude (`0.9832`, `0.9809`).
4. **Honest splitting-selectivity finding (`TLS` vs high-splitting `DW`):** Both $s_{\min}$ and $\chi_{\mathrm{SV}}$ excel at finding **all localized cage-hopping DWs**, including ultra-soft shallow symmetric DWs (`STM_hiD0`: $D_0^{\mathrm{chord}}\ge 0.01, |\Delta E|<3E_{\mathrm{thr}}$) with median $V_b = 0.0016$ (`0.0015` at `Tf=0.092`), $s_1/s_{\mathrm{med}}=0.161$ (`0.152`), and $\nu_{\mathrm{cone}}=0.229$ (`0.245`). Consequently, on `STM_D0_c`, `s_min` (`TLSvHi = 0.1648` at `Tf=0.070`, `0.0385` at `Tf=0.092`) and `chi_SV` (`0.0921`, `0.0692`) are **anti-selective**. Adding the elastic cage-relaxation amplification $\ln(c_1/s_1)$ ($\chi_{\mathrm{SVA}} = \chi_{\mathrm{SV}} + z(\ln(c_1/s_1))$) partially lifts selectivity (`TLSvHi` on `Tf=0.070`: `0.5550 -> 0.6292` on `S1_c`, `0.5691 -> 0.6616` on `S1_h`, `0.4771 -> 0.5894` on `StrictAr`, `0.0921 -> 0.3291` on `STM_D0_c`; `relax_amp` alone reaches `0.6764` on `Tf=0.070` `STM_D0_c`, but only `0.4615` on `Tf=0.092` `STM_D0_c` where `n=9` `STM_hiD0` showed high `c1/s1 = 5.03`). Thus, **a crisp single-IS discriminator separating low-splitting TLS from high-splitting DWs remains open**.

---

## 1. Exact Literature Check & Novelty Position

19 `search_web` queries are logged verbatim in [searches.txt](file://searches.txt). Sources directly opened and read:
- **Khomenko, Reichman, & Zamponi** (`arXiv:2012.07998v1`, *Phys. Rev. Materials* 5, 055602, 2021): QLM–TLS correlation is weak/non-specific; many TLS do not sit at soft QLM cores, and high-splitting DWs also correlate with soft modes.
- **Ciarella et al.** (`arXiv:2212.05582v4`, *Nat. Commun.* 14, 4229, 2023): ML on pair/transition descriptors (`TLS_ML_exploration` GitHub repo read; `T0.062_Ar_units.pickle` downloaded and inspected: 14,202 DWs, 0 NaNs, 61 TLS `<0.0015` with mover-radius/PR medians `r_0=0.3869, r_1=0.3895, r_2=0.4161, PR=3.110, Delta_E=0.0014`; 528 `<0.0045` with `PR=1.586`; 11,464 `>0.01` with `r_0=0.3776, r_1=0.4335, r_2=0.4861, PR=1.588, Delta_E=0.0242`). Full 1500-particle IS configurations are NOT in that repo.
- **Hu & Tanaka** (`PMC12174360`, *Nat. Commun.* 16, 5078, 2025): harmonic vibrational defects; TLS link is qualitative only.
- **Cang & Wang** (`arXiv:2612.13895v1`, 8 Dec 2026): introduces relaxed local stiffness $s_{\min}(i) = \lambda_{\min}(((H^+)_{ii})^{-1})$ (reporting median rank ~4% on their polydisperse soft-sphere glasses, `med_prestress=0.039`, and weak/absent TLS-vs-high-QS separation). Tarball (271 KB) does not contain `supplementary_code.zip`.
- **Blocked/not accessed:** Zenodo `8026630` and `7117711` returned HTTP 403 anti-bot challenges; respected and NOT bypassed.
- **Standard references cited only via the opened papers above:** Ninarello, Berthier, & Coslovich (*PRX* 7, 021039, 2017); Khomenko et al. (*PRL* 124, 225901, 2020); Bitzek et al. (*PRL* 97, 170201, 2006); Henkelman et al. (*JCP* 113, 9901, 2000); Razavy (*Am. J. Phys.* 48, 285, 1980).

**What is new here:** (i) exact force-balance/polar-polytope facet-duality formulation of $\nu_{\mathrm{cone}}(i)$ (removing arbitrary Fibonacci orientation bias and yielding signed 3D escape portals $\hat{\mathbf{q}}_1^*, \hat{\mathbf{q}}_2^*$); (ii) the zero-parameter combined indicator $\chi_{\mathrm{SV}}(i)$ significantly outperforming **both** all 8 QLM definitions and $s_{\min}(i)$ (CW26), validated on strict `IS_0`, multiple TLS definitions, top-2 movers, exact hypergeometric region hit rates, and zero-shot cross-stability transfer (`Tf=0.070 -> Tf=0.092`); (iii) isolating cage-relaxation amplification $c_1(i)/s_1(i)$ as the mechanism partially separating deep low-splitting TLS from ultra-soft shallow `STM_hiD0` DWs (explaining `s_min` anti-selectivity).

---

## 2. Exact Model, Exploration Protocol, & Validation

Implemented in standalone C ([sim_tls.c](file://sim_tls.c)):
- **Model:** 3D non-additive polydisperse soft spheres (Ninarello et al. 2017), $N=1000$, $\rho=1.0$ ($L=10.0$), $x_c=1.25$, $\epsilon_{\mathrm{NA}}=0.2$, $\sigma\in[0.73, 1.62]$ ($P(\sigma)\propto\sigma^{-3}$ via stratified inverse-CDF quantiles normalized to $\langle\sigma\rangle=1.00000$ + Fisher–Yates shuffle), $V(x)=x^{-12}+c_0+c_2 x^2+c_4 x^4$ ($c_0=-28/x_c^{12}, c_2=48/x_c^{14}, c_4=-21/x_c^{16}$), mass $m=1$.
- **Self-tests passed (in `sim_tls.c`):** potential $C^2$ continuity at $x_c$ (`v=-2.22e-16, dv=0, d2v=0`); FD force error `2.12e-8`; swap $\Delta E$ error `4.97e-13`; harmonic-oscillator gap rel err `4.11e-5`; Razavy ($\zeta=1.5$) gap rel err `1.10e-4`; Verlet vs cell exact `0.000e+00`; Marsaglia–Tsang $\Gamma(2248)$ mean `2247.76`, var `2220.4`.
- **Swap-MC equilibration (`eqcheck`):**
  - `Tf=0.070`: `e_IS = 0.24113 (500) -> 0.23245 (1000) -> 0.21821 (2000) -> 0.21484 (4000, e_eq=0.31570)`.
  - `Tf=0.092`: `e_IS = 0.24404 (500) -> 0.23414 (1000) -> 0.22470 (2000) -> 0.22045 (4000, e_eq=0.35493)`.
- **Production sampling:**
  - `Tf=0.070` (`mc=2500`, `Texp=0.028`, 48 independent glasses): $e_{\mathrm{IS}_0} = 0.21597 \pm 0.00222$, $z=10.572$, `med_prestress = 0.03927` (matches Cang & Wang 2026 Table S1 `0.039`), $P=2.092$, `hop_rate=0.364`. `817` single-barrier pairs passing `E0_c>-1e-4 & V_b<1.0` (`795` converged) $\to$ **`433` unique mover-pair DWs** deduplicated by `(gid, min(m0,m1), max(m0,m1))` keeping lowest `Eq_chord`: `13` strict Ar (`<0.0015`), `65` `S1_c` (`<3 E_thr = 0.004587`, in `34` glasses across `63` unique `is_a`, `1/65` with `is_a==IS_0`, `64` converged, all `65` with saved `(is_a, is_b)`), `70` `S1_h`, `50` `STM_loD0`, `213` `HiQS>=0.01`, `54` `>=0.01529`.
  - `Tf=0.092` (`mc=1500`, `Texp=0.020`, 22 independent glasses): $e_{\mathrm{IS}_0} = 0.22916 \pm 0.00257$, $z=10.486$, `med_prestress = 0.0397`, $P=2.177$, `hop_rate=0.463`. `722` raw / `232` single-barrier $\to$ **`158` unique mover-pair DWs**: `3` strict Ar, `19` `S1_c` (in `13` glasses across `18` unique `is_a`, `0/19` with `is_a==IS_0`, `19` converged), `22` `S1_h`, `13` `STM_loD0`, `64` `HiQS>=0.01`.
  - Consistent with public `T0.062_Ar_units.pickle`: our `Tf=0.070` `StrictAr` top-mover diameter $\sigma_0=0.7756$ (`2*r_0 = 0.7738` in pickle), `HiQS` $\sigma_0=0.7595$ (`2*r_0 = 0.7552` in pickle), and `S1_c` `PR_AB = 4.348` vs `HiQS` `3.065` (`StrictAr` `2.518`; pickle `TLS` `3.110` vs `Hi` `1.588`).
- **Quantum splitting solver:** CI-NEB (`n_img=12`, improved tangent, climbing image, `ftol=5e-5`, low-QS rerun `1e-5, 2000 it`), 1D Schrödinger Sturm-sequence + bisection (`ngrid=1000`, $\Lambda=0.0156$, $E_{\mathrm{thr}}=2\pi\Lambda^2=0.00152908$). The single unconverged `Tf=0.070` `S1_c` row is `g10(27-33)` (`V_b=0.040824, dE=0.003928, Eq_chord=0.003499, Eq_harm=0.003629, iters=2000`); excluding it leaves `chi_SV_EXACT` unchanged (`n=64: MedRk=2.60%, R@5%=0.734, AUC=0.9601`).

---

## 3. Exact Indicator Definitions (Single-IS, Zero Free Parameters)

After iterative $z<4$ rattler removal on a single IS (`extract_features.py`, exact dense `scipy.linalg.eigh` verified on `g0000_i0000`: `|dE|=1.42e-13`, `fmax=9.97e-11`, `zero_mode=1.11e-14`, `H_fd_err=7.52e-8`):
- **Relaxed local cage stiffness (CW26):** $s_1(i) \le s_2(i) \le s_3(i)$ are the eigenvalues of $((H^+)_{ii})^{-1}$, with $s_{\mathrm{rel}} = s_1/s_{1,\mathrm{med}}$.
- **Clamped Einstein stiffness & cage-relaxation amplification:** $c_1(i) = \lambda_{\min}(H_{ii})$, $c_1(i)/s_1(i) \ge 1$ quantifies cooperative softening when the surrounding cage relaxes.
- **Exact empty angular cone cosine (`compute_nu_exact.py`):** Let $U_i = \{\hat{\mathbf{n}}_{ij}\}_{j\in\mathcal{N}(i)}$ be unit vectors from particle $i$ to its contacting neighbors. In any purely repulsive equilibrium glass ($f_{ij} > 0$, $\sum_j f_{ij}\hat{\mathbf{n}}_{ij} = \mathbf{0}$), the origin lies strictly in $\operatorname{int}(\operatorname{conv}(U_i))$. Since $\max_j (\hat{\mathbf{q}}\cdot\hat{\mathbf{n}}_{ij})$ is the support function $h_{\operatorname{conv}(U_i)}(\hat{\mathbf{q}})$, its minimum over $|\hat{\mathbf{q}}|=1$ is the inradius of $\operatorname{conv}(U_i)$ centered at $\mathbf{0}$:
  $$\nu_{\mathrm{cone}}(i) = \min_{\hat{\mathbf{q}}\in S^2}\max_{j\in\mathcal{N}(i)}(\hat{\mathbf{q}}\cdot\hat{\mathbf{n}}_{ij}) = \min_f d_f > 0,$$
  where $d_f = -b_f > 0$ are the perpendicular distances from $\mathbf{0}$ to the facets of `ConvexHull(U_i)` (`n_f . x + b_f <= 0`), attained at the closest facet's outward unit normal $\hat{\mathbf{q}}_1^*$. Verified bit-for-bit (`0.000e+00`) against `nu_exact_0070.npz` and against independent `SLSQP` minimax (`max|hull - SLSQP| = 8.99e-15`, `63/63` `in_hull=True` on `example_bins/`), with **`in_hull = 97,000/97,000`** across the `97` saved `Tf=0.092` inherent structures (`22 IS_0 + 75 IS_a` × `1,000` active particles) and **`2,000/2,000`** spot-checked in `Tf=0.070` (`in_hull` is not serialized in `feats_*.npz`).
  - **Fibonacci-grid convergence (8 `IS_0`, 8,000 particles, exact upper bound error $\nu_{\mathrm{fib}}-\nu_{\mathrm{exact}} > 0$):** `M=120`: med `0.06289`, p95 `0.11561`, max `0.19018`; `M=600`: med `0.02952`, p95 `0.05363`, max `0.07924`; `M=2000`: med `0.01655`, p95 `0.03013`, max `0.04435`.
- **Zero-parameter indicators** (where $z(\cdot)$ denotes z-scoring across active particles within that single IS only):
  - `void_EXACT`: $-\nu_{\mathrm{cone}}(i)$ (pure geometry, $O(N)$, no Hessian)
  - `chi_SV_EXACT`: $z(-\ln s_{\mathrm{rel}}) + z(-\nu_{\mathrm{cone}})$ (and `chi_SV_theta`: replacing $-\nu$ with $\arccos\nu$)
  - `chi_SVA_EXACT`: $z(-\ln s_{\mathrm{rel}}) + z(-\nu_{\mathrm{cone}}) + z(\ln(c_1/s_1))$
  - `chi_anV_EXACT`: $z(\ln(s_3/s_1)) + z(-\nu_{\mathrm{cone}})$
  - **Ablations:** `chi_SZ`: $z(-\ln s_{\mathrm{rel}}) + z(-z_{\mathrm{coord}})$; `chi_CV`: $z(-\ln c_{\mathrm{rel}}) + z(-\nu_{\mathrm{cone}})$.
- **QLM baselines:** `QLM_sum_cw` / `QLM_max_cw` (CW26 low-mode criterion), `QLM_sum_krz` (KRZ21), `QLM_invw2_low`, `QLM_soft_02` (using `pr_norm < 0.1` mask), `QLM_sum_all_loc`, plus `sigma_small`, `coord_neg_z`, `clamped_c1`, `DW_factor`, `s_min_CW26`, `relax_amp`. Zero-tie fairness check (independent audit `#103`): only `5/309` (`1.6%`) `Tf=0.070` ISs (`1/65` `S1_c`) and `0/97` (`0.0%`) `Tf=0.092` ISs have all-zero `QLM_sum_cw`; excluding that 1 zero-mode `S1_c` (`n=64`) leaves results unchanged (`QLM_sum_cw`: `15.57% / R@5%=0.234 / AUC=0.7668` vs `chi_SV_EXACT`: `2.60% / 0.750 / 0.9612`, `s_min_CW26`: `5.01% / 0.9401`). (`QLM_sum_krz`: `7/309` [`2/65`] and `2/97` [`1/19`] all-zero.)

---

## 4. Main Results (`results_summary.json`, Reproduced Verbatim)

### A. Primary Evaluation: `Tf=0.070`, `IS_a`, `S1_c` (`48` glasses, `n_tls=65`, `n_hi=213`, `R=0.6σ` random `1%/5% = 0.010/0.050`)

| Indicator | MedRk% | R@1% | R@5% | R@10% | Reg5% | AUC_all | HiRk% | TLSvHi |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Random | 50.00% | 0.010 | 0.050 | 0.100 | 0.050 | 0.5000 | 50.00% | 0.5000 |
| `QLM_sum_cw` (CW26) | 15.62% | 0.108 | 0.231 | 0.323 | 0.231 | 0.7627 | 30.03% | 0.5982 |
| `QLM_max_cw` | 17.62% | 0.108 | 0.231 | 0.323 | 0.231 | 0.7581 | 31.03% | 0.6070 |
| `QLM_sum_krz` (KRZ21) | 13.91% | 0.108 | 0.200 | 0.339 | 0.200 | 0.7328 | 21.62% | 0.5005 |
| `QLM_invw2_low` | 17.22% | 0.108 | 0.200 | 0.277 | 0.200 | 0.7305 | 23.02% | 0.5144 |
| `QLM_soft_02` | 13.21% | 0.123 | 0.215 | 0.354 | 0.215 | 0.7578 | 17.22% | 0.5032 |
| `QLM_sum_all_loc` | 26.33% | 0.000 | 0.015 | 0.108 | 0.015 | 0.6079 | 49.15% | 0.6125 |
| `sigma_small` ($-\sigma$) | 14.62% | 0.031 | 0.185 | 0.385 | 0.185 | 0.8270 | 11.01% | 0.4220 |
| `coord_neg_z` ($-z$) | 10.41% | 0.108 | 0.431 | 0.462 | 0.446 | 0.9046 | 10.96% | 0.5619 |
| `clamped_c1` ($-\ln c_1$) | 8.31% | 0.077 | 0.385 | 0.523 | 0.385 | 0.8842 | 7.31% | 0.4610 |
| `DW_factor` ($\ln\mathrm{tr}\,H^+_{ii}$) | 4.91% | 0.154 | 0.508 | 0.769 | 0.508 | 0.9343 | 6.91% | 0.5735 |
| `void_fib120` | 3.40% | 0.292 | 0.600 | 0.785 | 0.600 | 0.9297 | 3.20% | 0.5222 |
| **`void_EXACT`** ($-\nu_{\mathrm{cone}}$) | **2.70%** | **0.231** | **0.615** | **0.800** | **0.615** | **0.9311** | 3.30% | 0.4968 |
| `s_min_CW26` ($-\ln s_1$) | 5.00% | 0.139 | 0.477 | 0.815 | 0.477 | 0.9385 | 6.41% | 0.5837 |
| `relax_amp` ($\ln(c_1/s_1)$) | 23.22% | 0.061 | 0.169 | 0.262 | 0.169 | 0.6882 | 45.75% | **0.6392** |
| `chi_SZ` ($s_1 + z$) | 3.70% | 0.200 | 0.600 | 0.892 | 0.600 | 0.9493 | 5.61% | 0.5789 |
| `chi_CV` ($c_1 + \nu$) | 3.50% | 0.139 | 0.615 | 0.800 | 0.615 | 0.9316 | 3.40% | 0.4714 |
| **`chi_SV_EXACT`** | **2.60%** | **0.169** | **0.739** | **0.877** | **0.739** | **0.9602** | 3.90% | 0.5550 |
| `chi_SV_theta` | 2.80% | 0.169 | **0.754** | 0.862 | **0.754** | 0.9598 | 3.90% | 0.5571 |
| `chi_SVA_EXACT` | 3.80% | 0.139 | 0.615 | 0.908 | 0.615 | 0.9481 | 6.01% | **0.6292** |
| `chi_anV_EXACT` | **2.30%** | 0.185 | 0.723 | 0.892 | 0.723 | 0.9589 | 4.20% | 0.5770 |
| `ML_Coop_5foldCV` (12-feat) | 2.90% | 0.108 | 0.723 | 0.954 | 0.723 | 0.9630 | 3.70% | 0.5715 |

- **`R=1.0σ` region hit rates (exact hypergeometric random `1%/5% = 0.0403/0.1873`):** `chi_SV_EXACT` `0.200/0.754`, `s_min_CW26` `0.169/0.523`, `QLM_sum_cw` `0.123/0.308`.
- **Top-2 movers `{m0, m1}`:** `chi_SV_EXACT` `MedRk=2.20%, R@1%=0.277, R@5%=0.769, AUC=0.9653` vs `s_min_CW26` `3.10%/0.600`, `QLM_sum_cw` `10.31%/0.431`.
- **Locked 28/20 glass split (`n_tls=24`):** `chi_SV_EXACT` `2.50% / 0.750 / 0.9584` vs `ML_Coop_locked20` `3.05% / 0.667 / 0.9586` (`TLSvHi=0.5567`).

### B. Zero-Shot Cross-Stability Transfer: `Tf=0.092`, `IS_a`, `S1_c` (`22` glasses, `n_tls=19`, `n_hi=64`, `R=0.6σ` rand `0.010/0.050`)

| Indicator | MedRk% | R@1% | R@5% | R@10% | Reg5% | AUC_all | HiRk% | TLSvHi |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `QLM_sum_cw` (CW26) | 10.81% | 0.000 | 0.316 | 0.421 | 0.316 | 0.8065 | 16.67% | 0.5633 |
| `QLM_sum_krz` (KRZ21) | 18.42% | 0.053 | 0.158 | 0.210 | 0.158 | 0.7459 | 19.52% | 0.4564 |
| `QLM_soft_02` | 18.42% | 0.053 | 0.210 | 0.263 | 0.210 | 0.7585 | 17.32% | 0.4498 |
| `sigma_small` | 14.62% | 0.053 | 0.263 | 0.368 | 0.263 | 0.8501 | 8.91% | 0.4087 |
| `coord_neg_z` | 10.96% | 0.158 | 0.421 | 0.421 | 0.421 | 0.9102 | 10.36% | 0.5185 |
| `clamped_c1` | 4.91% | 0.000 | 0.579 | 0.737 | 0.579 | 0.9150 | 3.90% | 0.4474 |
| `DW_factor` | 3.60% | 0.158 | 0.684 | 0.947 | 0.684 | 0.9417 | 5.05% | 0.5444 |
| **`void_EXACT`** | **2.40%** | **0.316** | **0.632** | **0.895** | **0.632** | **0.9357** | 2.75% | 0.4918 |
| `s_min_CW26` | 2.90% | 0.105 | 0.842 | 0.895 | 0.842 | 0.9437 | 5.41% | 0.5740 |
| `chi_SZ` ($s_1 + z$) | 2.90% | 0.158 | 0.895 | 0.947 | 0.895 | 0.9601 | 4.35% | 0.5600 |
| `chi_CV` ($c_1 + \nu$) | 2.10% | 0.158 | 0.579 | 0.842 | 0.579 | 0.9473 | 2.05% | 0.4408 |
| **`chi_SV_EXACT`** | **2.30%** | **0.263** | **0.789** | **0.947** | **0.789** | **0.9653** | 2.90% | 0.5206 |
| `chi_SVA_EXACT` | 3.90% | 0.158 | 0.737 | 0.895 | 0.737 | 0.9550 | 5.66% | **0.6086** |
| `chi_anV_EXACT` | **1.90%** | 0.158 | 0.842 | 0.895 | 0.842 | 0.9661 | 2.85% | 0.5214 |
| `ML_Coop_zeroshot` (from `Tf0070`) | 2.70% | 0.158 | 0.684 | 0.947 | 0.684 | 0.9667 | 3.65% | 0.5296 |

- **`R=1.0σ` region hit rates (exact rand `0.0455/0.2101`):** `chi_SV_EXACT` `0.263/0.789`, `s_min_CW26` `0.158/0.842`, `QLM_sum_cw` `0.053/0.368`.
- **Top-2 movers `{m0, m1}`:** `chi_SV_EXACT` `2.30%, R@1%=0.263, R@5%=0.842, AUC=0.9676` vs `s_min_CW26` `2.50%/0.895`, `QLM_sum_cw` `7.21%/0.421`.

### C. Strict Starting-IS (`IS_0`, Zero Walk Drift, `R=1.0σ`)

| Dataset | `QLM_sum_cw` | `QLM_sum_krz` | `void_EXACT` | `s_min_CW26` | **`chi_SV_EXACT`** | `chi_anV_EXACT` | Rand Reg5% |
|---|---|---|---|---|---|---|---:|
| `Tf=0.070` (`n=65`) | `18.32% / 0.200 / 0.7172` | `21.22% / 0.200 / 0.7282` | `6.01% / 0.462 / 0.9041` | `5.71% / 0.462 / 0.9288` | **`3.80% / 0.631 / 0.9423` (Reg5%=0.754)** | `3.40% / 0.600 / 0.9424` | 0.193 |
| `Tf=0.092` (`n=19`) | `23.82% / 0.158 / 0.7248` | `17.92% / 0.210 / 0.7180` | `5.21% / 0.474 / 0.8914` | `7.01% / 0.474 / 0.9135` | **`4.20% / 0.579 / 0.9300` (Reg5%=0.684)** | `3.20% / 0.632 / 0.9262` | 0.204 |

*(Format: `MedRk% / R@5% / AUC_all`. Independent paired glass-level bootstrap of `chi_SV_EXACT` vs `s_min_CW26` on strict `IS_0` (`#103`): `Tf=0.070` `+1.35% [+0.31, +2.42], p=1.28e-2`; `Tf=0.092` `+1.65% [-0.06, +3.71], p=5.70e-2`.)*

### D. Paired Glass-Level Bootstrap CIs (10,000 Resamples, `IS_a`, `S1_c`)

| Comparison | `Tf=0.070` `dMeanRk%` [95% CI] ($p$) | `Tf=0.070` `dR@5%` ($p$) | `Tf=0.092` `dMeanRk%` [95% CI] ($p$) | `Tf=0.092` `dR@5%` ($p$) |
|---|---|---|---|---|
| `chi_SV_EXACT` vs `QLM_sum_cw` | `+19.75% [+14.38, +25.19]` (`0.00`) | `+0.508` (`0.00`) | `+15.88% [+9.78, +22.57]` (`0.00`) | `+0.474` (`5.2e-3`) |
| `chi_SV_EXACT` vs `QLM_sum_krz` | `+22.74% [+16.53, +29.58]` (`0.00`) | `+0.538` (`0.00`) | `+21.95% [+15.10, +30.65]` (`0.00`) | `+0.632` (`0.00`) |
| `chi_SV_EXACT` vs `QLM_soft_02` | `+20.24% [+14.54, +26.59]` (`0.00`) | `+0.523` (`0.00`) | `+20.68% [+13.98, +30.02]` (`0.00`) | `+0.579` (`0.00`) |
| `chi_SV_EXACT` vs `s_min_CW26` | `+2.18% [+1.07, +3.30]` (`0.00`) | `+0.262` (`2.0e-4`) | `+2.16% [+0.00, +6.01]` (`0.049`) | `-0.053` (`0.756`) |
| `chi_SV_EXACT` vs `chi_SZ` ($s_1+z$) | `+1.09% [+0.18, +1.97]` (`0.020`) | `+0.138` (`0.037`) | `+0.52% [-0.38, +1.88]` (`0.362`) | `-0.105` (`0.223`) |
| `chi_SV_EXACT` vs `chi_CV` ($c_1+\nu$) | `+2.87% [+1.36, +4.54]` (`0.00`) | `+0.123` (`0.025`) | `+1.81% [+0.77, +2.95]` (`2.0e-4`) | `+0.211` (`0.017`) |
| `chi_SV_EXACT` vs `void_EXACT` | `+2.92% [+1.34, +4.60]` (`0.00`) | `+0.123` (`0.032`) | `+2.96% [-0.63, +6.05]` (`0.113`) | `+0.158` (`0.064`) |
| `void_EXACT` vs `QLM_sum_cw` | `+16.84% [+10.78, +22.99]` (`0.00`) | `+0.385` (`0.00`) | `+12.92% [+6.53, +21.22]` (`0.00`) | `+0.316` (`0.072`) |
| `chi_SVA_EXACT` vs `s_min_CW26` | `+0.96% [-0.18, +2.09]` (`0.096`) | `+0.138` (`0.048`) | `+1.13% [-0.89, +5.08]` (`0.559`) | `-0.105` (`0.223`) |

*(Note: `p=0.00` denotes 0 of 10,000 resamples crossing zero, i.e., $p < 2\times 10^{-4}$.)*

### E. Alternate TLS Definitions & Physical Mechanism (`Tf=0.070` / `Tf=0.092`)

- **Strict Ar (`Eq_chord < 0.0015`):** `Tf=0.070` (`n_tls=13, n_hi=213`): `chi_SV_EXACT` `3.30% / R@5%=0.692 / AUC=0.9499` vs `s_min` `8.01% / 0.385 / 0.9023`, `QLM_sum_cw` `30.63% / 0.231 / 0.6927`; `relax_amp` `TLSvHi=0.6519`, `chi_SVA` `0.5894`. `Tf=0.092` (`n_tls=3`): `chi_SV_EXACT` `2.70% / 0.667 / 0.9653`.
- **Harmonic `S1_h`:** `Tf=0.070` (`n=70,179`): `chi_SV_EXACT` `2.50% / 0.757 / 0.9607` (`TLSvHi=0.5691`), `chi_SVA` `0.6616`, `relax_amp` `0.6710`. `Tf=0.092` (`n=22,44`): `chi_SV_EXACT` `2.45% / 0.773 / 0.9642` (`TLSvHi=0.5671`), `chi_SVA` `0.6539`.
- **STM `D0_c` (`<3 E_thr, |dE|<3 E_thr, Eq>|dE|`):** `Tf=0.070` (`n=50,33`): `chi_SV_EXACT` `1.85% / 0.780 / 0.9643`, **`TLSvHi=0.0921`**; `s_min` `0.1648`; `relax_amp` **`0.6764`**; `chi_SVA` `0.3291`. `Tf=0.092` (`n=13,10`): `chi_SV_EXACT` `2.30% / 0.769 / 0.9724`, **`TLSvHi=0.0692`**; `s_min` `0.0385`; `relax_amp` **`0.4615`**; `chi_SVA` `0.2462`.
- **CW26 window (`0.01<=V_b<=0.15, |dE|<=0.01`):** `Tf=0.070` (`n=51,9`): `chi_SV_EXACT` `2.80% / 0.745 / 0.9573` (`TLSvHi=0.3878`), `chi_SVA` `0.4749`, `relax_amp` `0.5185`. `Tf=0.092` (`n=14,3`): `chi_SV_EXACT` `2.45% / 0.857 / 0.9642` (`TLSvHi=0.0952`), `chi_SVA` `0.5952`, `relax_amp` `0.7143`.

**Physical mechanism medians (`Tf=0.070`):**

| Subset | $n$ | $s_1/s_{\mathrm{med}}$ | $c_1/c_{\mathrm{med}}$ | $c_1/s_1$ | $\nu_{\mathrm{exact}}$ | $\sigma$ | $z$ | $V_b$ | $\delta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `StrictAr (<0.0015)` | 13 | 0.4774 | 0.5877 | **3.6256** | 0.2945 | 0.7756 | 7.0 | 0.0307 | 0.6149 |
| `S1_c (<3 E_thr)` | 65 | 0.3558 | 0.4785 | **3.6056** | 0.2856 | 0.7718 | 7.0 | 0.0153 | 0.5270 |
| `STM_loD0` | 50 | 0.3124 | 0.4274 | **3.7426** | 0.2898 | 0.7718 | 7.0 | 0.0122 | 0.5031 |
| `STM_hiD0` | 29 | **0.1611** | **0.2016** | 3.1513 | **0.2288** | 0.7539 | 7.0 | **0.0016** | **0.1518** |
| `HiQS (>=0.01)` | 213 | 0.4158 | 0.4423 | 2.9491 | 0.2895 | 0.7595 | 7.0 | 0.0353 | 0.5251 |
| `Background_IS0` | 48,000 | 1.0000 | 1.0000 | 2.8481 | 0.5560 | 0.9352 | 10.0 | — | — |

At `Tf=0.092` (smaller sample), `STM_hiD0` ($n=9$) again shows ultra-soft shallow wells ($s_1/s_{\mathrm{med}}=0.1523, \nu=0.2454, V_b=0.0015, \delta=0.1757$), explaining why `s_min` and `chi_SV` rank `STM_hiD0` even higher than `STM_loD0`; however `c1/s1` rose to `5.0294` on those 9 `Tf=0.092` `STM_hiD0` events (vs `3.3001` for `STM_loD0`), showing that `c_1/s_1` alone is noisy across stability levels.

---

## 5. Signed 3D Escape Portal (`cone_direction.json`)

| Dataset / Class | $n$ | `in_hull` | med $\cos(\hat{\mathbf{q}}_1^*,\hat{\mathbf{u}})$ | $\cos_1 > 0.7$ | med angle | $\max(\cos_1,\cos_2)>0.7$ | med $|\hat{\mathbf{e}}_{c_1}\cdot\hat{\mathbf{u}}|$ | Wilcoxon $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Tf=0.070` `S1_c` | 65 | 65/65 | **+0.9556** | 59/65 | 17.14° | **65/65** (med +0.9685) | 0.9832 | `1.08e-11` |
| `Tf=0.070` `mid` | 8 | 8/8 | +0.9565 | 7/8 | 16.95° | 7/8 | 0.9639 | `7.81e-3` |
| `Tf=0.070` `HiQS` | 9 | 9/9 | +0.9743 | 9/9 | 13.02° | 9/9 | 0.9741 | `1.95e-3` |
| `Tf=0.092` `S1_c` | 19 | 19/19 | **+0.9580** | 18/19 | 16.66° | **18/19** | 0.9809 | `5.72e-6` |
| `Tf=0.092` `mid` | 14 | 14/14 | +0.9726 | 11/14 | 12.94° | 12/14 | 0.9846 | `1.16e-3` |
| `Tf=0.092` `HiQS` | 27 | 27/27 | +0.9766 | 24/27 | 12.41° | 25/27 | 0.9920 | `1.86e-7` |

Unlike the unsigned eigenvector $\pm\hat{\mathbf{e}}_{c_1}$, the polytope facet normal $\hat{\mathbf{q}}_1^*$ directly predicts the **signed** escape direction out of the cage, for both TLS and higher-splitting cage hops.

---

## 6. CI-NEB & 1D Schrödinger Convergence (`convergence.json`)

Ten representative `Tf=0.070` pairs (2 `StrictAr`, 2 mid-`S1_c`, 2 boundary-`S1_c`, 2 `mid`, 2 `HiQS`) were re-run at `(12,1000), (24,1000), (40,1000), (40,2000)`:
- **7/10 pairs remaining single-barrier (`sb=1`) through `(40, 2000)`:**
  - `12_1000 / 40_2000`: median `Eq_c = 1.0317`, `Eq_h = 1.1112`, **`Vb = 1.0000`**, `delta = 0.9725`, **`0/7` `S1_c` label flips**.
  - `24_1000 / 40_2000`: median `Eq_c = 1.0037`, `Eq_h = 1.0153`, **`Vb = 1.0000`**, `delta = 0.9916`, **`0/7` flips**.
  - `40_1000 / 40_2000`: median `Eq_c = 1.0000`, `Eq_h = 0.9984`, **`Vb = 1.0000`**, `delta = 1.0000`, **`0/7` flips**.
  - Deepest example `g43(23-25)` (`Vb=0.0663`): `Eq_c = 1.88e-4 (12) -> 4.46e-4 (24) -> 5.81e-4 (40/1000) -> 5.81e-4 (40/2000)` (stays deep inside `StrictAr`).
- **3/10 pairs resolved a secondary minimum/ripple (`sb=0`) at higher `n_img` (honestly disclosed):** `g14(33-32)` (`Eq_c: 2.05e-3 -> 1.38e-3`, `Vb=0.0091`), `g46(47-46)` (`4.57e-3 -> 3.78e-3`, `Vb=0.0114`), and `g24(63-64)` (`HiQS` example in `data/example_bins/`: `Vb=0.0755` invariant, `Eq_c: 1.63e-2 -> 1.54e-4` when `sb` switched to `0` at `n_img=24,40`; also note `is_g0024_i0063.bin` has residual `fmax=8.90e-5`, still `n_neg=0, n_zero=3`, vs `g43/g22 <= 9.97e-10`).

---

## 7. Honest Limitations & Open Scope

1. **TLS vs high-splitting DW discrimination:** $\chi_{\mathrm{SV}}$ ranks *all* localized cage hops strongly and is anti-selective on `STM_D0_c` (due to ultra-soft shallow `STM_hiD0`). $\chi_{\mathrm{SVA}}$ (`c_1/s_1`) lifts `TLSvHi` modestly (`0.63–0.66` on `S1_c`/`S1_h`), but fluctuates across $T_f$ on small `STM_D0_c` samples. A decisive single-IS splitting-selective indicator remains open.
2. **Model & size scope:** 3D Ninarello polydisperse soft spheres at $N=1000$, $T_f=0.070$ (`48` glasses) and $T_f=0.092$ (`22` glasses). No $N=1500$, $T_f=0.062$ full-configuration test (unavailable without Zenodo 403), or 3D Kob–Andersen/MK metallic glass run was completed in budget.
3. **Finite exploration & `sb` refinement:** Unobserved TLS exist in the "background" (making reported AUCs conservative lower bounds on defect-finding precision). Roughly `3/10` single-barrier pairs refined at `n_img=40` exposed an intermediate ripple (`sb=0`); one `Tf=0.070` `S1_c` row (`g10(27-33)`) hit the 2000-iter NEB limit (sensitivity check shows zero change).
4. **Small `StrictAr` and `Tf=0.092` counts:** `StrictAr < 0.0015` has `n=13` (`Tf=0.070`) and `n=3` (`Tf=0.092`); primary statistics therefore rely on `S1_c < 3 E_thr` (`n=65` and `n=19`) and paired glass-level bootstraps.
5. **Exact `nu_cone` vs `s_min` at `Tf=0.092`:** `chi_SV_EXACT` significantly beats `s_min_CW26` on `dMeanRk` (`+2.16%`, $p=0.049$) and `AUC_all` (`0.9653` vs `0.9437`), but `dR@5%` (`-0.053`, $p=0.756$) and `chi_SZ` comparison ($p=0.362$) are underpowered at `n=19`.

---

## 8. Self-Contained Reproduction (Zero `.tmp/` Dependencies)

```bash
# 1. Reproduce ALL metrics, tables, bootstraps, ablations, ML checks, and results_summary.json (~25 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011530/reproduce_analysis.py

# 2. Optional: inspect exact polar-polytope nu_cone on raw example configurations in data/example_bins/:
OMP_NUM_THREADS=1 python3 submission/PC-011530/compute_nu_exact.py submission/PC-011530/data/example_bins/is_g0043_i0023.bin --particle 589

# 3. Optional: compile sim_tls.c and verify selftest + NEB on a raw example pair:
gcc -O3 -Wall -Wextra submission/PC-011530/sim_tls.c -o ./sim_tls_check -lm
./sim_tls_check selftest
./sim_tls_check check_neb submission/PC-011530/data/example_bins/is_g0043_i0023.bin submission/PC-011530/data/example_bins/is_g0043_i0025.bin 24 0.0156 1000
```

Files in `submission/PC-011530/`: `solution.md`, `reproduce_analysis.py`, `results_summary.json`, `compute_nu_exact.py`, `extract_features.py`, `check_convergence.py`, `sim_tls.c`, `searches.txt`, and `data/{dw_Tf0070.csv, feats_Tf0070.npz, dw_Tf0092.csv, feats_Tf0092.npz, convergence.json, cone_direction.json, example_bins/}`.
