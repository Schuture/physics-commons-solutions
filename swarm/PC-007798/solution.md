# PC-007798: Mass and Order Dependence of Mammalian Basal Metabolic Scaling

## 1. Executive Summary and Scope

**Answer.** Yes — across three independently curated, basal-condition-screened mammalian basal metabolic rate (BMR) datasets and two independent time-scaled mammalian phylogenies, a **statistically significant convex (positive) within-order quadratic curvature remains** after simultaneously allowing order-specific intercepts, order-specific linear slopes, body temperature ($T_b$), and phylogenetic non-independence (Pagel's $\lambda$, Ornstein–Uhlenbeck, Brownian motion, and OLS). The curvature is **not** merely an artifact of mixing orders of different intercepts, slopes, and mass ranges.

- **Primary basal-screened dataset with measured $T_b$** — **Genoud et al. (2018)** species-level compilation (reproduced in Gavrilov et al. 2023, *ZooKeys* 1148, `PMC10208811`; 816 named species audited against primary papers for basal conditions, matched to **AnAge Build 15** measured $T_b$ and **Upham et al. 2019** MCC tree; $N = 385$ species, $K = 16$ orders with $n \ge 5$, mass range $2.2\text{ g} \text{–} 383\text{ kg}$):
  $$\beta_2 = +0.0367 \pm 0.0102 \quad (t = 3.59,\ p = 3.79 \times 10^{-4},\ \Delta\mathrm{AICc}_{\mathrm{M5}-\mathrm{M4}} = -11.40,\ \hat\lambda = 0.812\ [0.652, 0.898]).$$
  Here $y = \log_{10}(B/\mathrm{W})$ and $x = \log_{10}(M/\mathrm{g})$, so the local scaling exponent $\beta(M) = d\log_{10} B / d\log_{10} M$ increases at $2\beta_2 = +0.073 \pm 0.020$ per decade of mass ($\Delta\beta = +0.293 \pm 0.082$ over 4 decades).
- **Full Genoud et al. (2018) sample without $T_b$** ($N = 788$, $K = 17$ orders, $2.2\text{ g} \text{–} 388.5\text{ kg}$):
  $$\beta_2 = +0.0246 \pm 0.0087 \quad (p = 4.86 \times 10^{-3},\ \Delta\mathrm{AICc}_{\mathrm{M5}-\mathrm{M4}} = -6.08,\ \hat\lambda = 0.805\ [0.720, 0.865]),$$
  corresponding to $+0.049 \pm 0.017$ per decade ($\Delta\beta = +0.197 \pm 0.070$ over 4 decades).
- **Independent AnAge Build 15 + $T_b$** ($N = 359$, $K = 16$ orders): $\beta_2 = +0.0291 \pm 0.0101$ ($p = 4.23 \times 10^{-3}$, $\Delta\mathrm{AICc} = -6.56$, $\hat\lambda = 0.737$).
- **Independent PanTHERIA 1.0 (cleaned of 2 confirmed unit/mass errors, no $T_b$)** ($N = 544$, $K = 16$ orders): $\beta_2 = +0.0241 \pm 0.0096$ ($p = 0.0127$, $\Delta\mathrm{AICc} = -4.32$, $\hat\lambda = 0.82$).
- **Mass range over which it acts.** Contrary to summaries placing curvature strictly below $\sim 150\text{ g}$ (Clarke 2025, p. 5), the within-order convex bend acts **smoothly across roughly $50\text{ g}\text{–}10\text{ kg}$**: in **full-sample piecewise quadratic fits split at $150\text{ g}$** (inside M4), $\beta_{2,>150\mathrm{g}}$ is statistically significant in all three primary datasets (Genoud+$T_b$: $+0.0447 \pm 0.0150$, $p = 0.0032$; Genoud-All: $+0.0302 \pm 0.0125$, $p = 0.0157$; AnAge+$T_b$: $+0.0301 \pm 0.0149$, $p = 0.0440$), whereas $\beta_{2,\le 150\mathrm{g}}$ is positive but noisy ($+0.010\text{–}0.026 \pm 0.025\text{–}0.032$). In the **strict subset $M > 150\text{ g}$** (M5), curvature is significant in Genoud+$T_b$ ($N=220$: $+0.0570 \pm 0.0186$, $p = 0.00256$; excluding Carnivora drops power and yields $+0.0191 \pm 0.0264$, $p = 0.471$) and positive but insignificant in Genoud-All ($N=344$: $+0.0276 \pm 0.0170$, $p = 0.105$) and AnAge+$T_b$ ($N=199$: $+0.0181 \pm 0.0186$, $p = 0.331$). Best single hinge knots lie at $500\text{ g}\text{–}3\text{ kg}$. Because small-mass lever arms are short, mild curvature below $150\text{ g}$ cannot be excluded either.
- **Resolution of the prior contradiction (Griebeler & Werner 2016, PMC5167101).** Two effects fully explain why that 519-species study favored straight lines:
  1. **Optimizer / nested-ML AICc failure:** In their published Supporting Information (`ECE3-6-8352-s001.docx`, Tables S1–S20), **11 of 40** PGLS linear-vs-quadratic comparisons have finite AICc values violating the mathematically necessary nested-ML AICc bound (plus **2 of 40** reporting $\mathrm{AICc}_{\text{quad}} = +\infty$ at $N-k-1=0$ in Tables S13 and S16, **15 `div.`** failures, and **33** $\hat\lambda \notin [0,1]$). For instance, Table S1 `All mammals` ($N=519$) reports `C_PGLS` with $\beta_2 = +0.021\ (p = 0.001)$ yet $\mathrm{AICc} = -384.7$ vs `L_PGLS` $\mathrm{AICc} = -544.9$ ($\Delta\mathrm{AICc} = +160.2$, while $\hat\lambda$ collapsed $0.772 \to 0.167$); and `C_T,PGLS` reports $\beta_2 = +0.028\ (p < 10^{-6})$ yet $\Delta\mathrm{AICc} = +32.9$ ($\hat\lambda: 0.606 \to 0.060$).
  2. **Severe underpowering of single-order tests:** Parametric GLS power analysis at the Kolokotrones (2010) curvature $\beta_2 = 0.0294$ ($\alpha = 0.05$) shows that even in the larger Genoud (2018) sample ($N=788$), **0 of 17 individual orders** reach 80% power (Rodentia 63.2%, Diprotodontia 41.7%, Carnivora 23.5%, Dasyuromorphia 20.5%, remaining 13 orders 5.0–11.8%), whereas pooled **M5** reaches **91.9%** (Genoud-All) and **80.6%** (Genoud+$T_b$).

- **Full Genoud (2018) sample note:** On the alternative Álvarez-Carretero (2022) timetree (exact-tips check by independent verifier, $N=709$), even BM is positive and significant ($+0.0289 \pm 0.0116$, $p=0.0125$). Random-slope M3+RE checks give $+0.0216$ ($p=3.0\times 10^{-4}$) on Genoud+$T_b$, $+0.0240$ ($p=2.2\times 10^{-4}$) on AnAge+$T_b$, and $+0.0107 \pm 0.0057$ ($p=0.061$) on Genoud-All.
- **Explicit scope and caveats.** Our claim applies to the tested species-level basal-screened datasets (Genoud 2018, AnAge Build 15, PanTHERIA 1.0), two mammal timetrees (Upham et al. 2019; Álvarez-Carretero et al. 2022), and the model classes OLS / Pagel's $\lambda$ / stationary OU / BM. We do **not** claim universal identical curvature inside every individual mammalian order: simultaneous exclusion of both Rodentia and Carnivora leaves $\beta_2$ positive ($+0.0138\text{ to }+0.0146$) but underpowered ($p = 0.30\text{–}0.36$, power $49\text{–}56\%$), Marsupialia alone is weaker and insignificant ($+0.013\text{–}0.015 \pm 0.013$, $p = 0.24\text{–}0.32$), family-level M5 preserves magnitude ($+0.022\text{–}0.029$) with wider SE ($0.018\text{–}0.025$), BM on Genoud-All without $T_b$ is insignificant ($+0.0115 \pm 0.0115$, $p = 0.32$), and study-level paired $T_b$ is unavailable for all 816 Genoud species (only 402 match AnAge Build 15 $T_b$, though the disjoint non-$T_b$ half agrees within $0.69\sigma$).

---

## 2. Literature Triage (2010–2026)

We opened and checked:
- **Kolokotrones et al. (2010)**, *Nature* 464, 753–756 (`nature08920.pdf`): McNab (2008) 636 spp (no $T_b$): $\beta_2 = +0.0322 \pm 0.0053$ ($p = 9.0 \times 10^{-10}$); 447 spp with $T_b$: $\beta_2 = +0.0294 \pm 0.0057$ ($p = 2.6 \times 10^{-7}$), $E_a = 0.95 \pm 0.14\text{ eV}$ (95% CI). Local slope rises $0.57 \to 0.87$. Did not fit order-specific slopes + shared within-order $\beta_2$ with power analysis.
- **Griebeler & Werner (2016)**, *Ecol. Evol.* 6, 8352–8365 (`PMC5167101`, plus Tables S1–S20 in `ECE3-6-8352-s001.docx`): Sieg et al. (2009) 519 spp, 17 orders, Bininda-Emonds (2007) tree, R `nlme`/`ape`. Concluded linear models beat quadratic in all mammals, marsupials, eutherians, and 16/17 orders. Audited in Section 7 below.
- **Packard (2017)**, *J. Exp. Zool. A* (`10.1002/jez.2129`, abstract/summary): argued log-log curvature is an artifact of fitting without a non-zero arithmetic intercept ($B = c_0 + c_1 M^{0.75}$). Tested directly in Section 6.
- **Ballesteros et al. (2018)**, *Sci. Rep.* 8, 1442 (`PMC5780499`, summary/abstract): proposed additive thermodynamic scaling $B = aM + bM^{2/3}$. Tested directly in Section 6.
- **Genoud, Isler & Martin (2018)**, *Biol. Rev.* 93, 404–438 (`10.1111/brv.12350`, abstract + species table reproduced in Gavrilov et al. 2023 `PMC10208811`): 817-row species compilation audited from original literature for strict basal conditions (adult, resting, post-absorptive, thermoneutral).
- **Kozłowski, Konarzewski & Czarnoleski (2020)**, *Biol. Rev.* 95, 1373–1396 (`PMC7540708`): life-history review; cites Kolokotrones (2010) and Griebeler & Werner (2016), does not test pooled M5.
- **Gavrilov, Golubeva & Warren (2022)**, *Biology* 11, 1067 (`PMC9312277`, plus Suppl. Table S1) and **Gavrilov, Golubeva & Bushuev (2023)**, *ZooKeys* 1148, 1–27 (`PMC10208811`, Suppl. Material 1): analyze divergence-time scaling across major endothermic clades using Genoud (2018); do not test within-order curvature.
- **Altmann (2024)**, `arXiv:2407.19874` (HTML opened): monograph on statistical laws; mentions Kleiber's law, does not resolve within-order mammalian curvature.
- **Clarke (2025)**, *Ecol. Monogr.* (`ecm.70030`, PDF opened, pp. 4–5): states mammalian BMR curvature is most evident below $150\text{ g}$ and effectively linear above $150\text{ g}$ (slope $0.75 \pm 0.017$, $n=279$, non-phylogenetic GLM).

EuropePMC searches (2016–2026) and web searches returned no paper resolving PC-007798 via pooled M5 PGLS + $T_b$ + basal-screened datasets + power analysis.

---

## 3. Data, Data-Integrity Audit, and Phylogenies

All raw inputs are downloaded reproducibly via [`download_and_verify.sh`](download_and_verify.sh) with SHA-256 verification:

| File | Source | SHA-256 (first 16 hex) | Bytes |
|---|---|---|---|
| `genoud_2018.xlsx` | Genoud et al. (2018) via Gavrilov et al. (2023) `PMC10208811` (NCBI PMC OA S3) | `dd95fe4556d13085` | 78,564 |
| `anage_data.txt` | AnAge Build 15 (July 2023; `genomics.senescence.info/species/dataset.zip`) | `98867969fbd4d0be` | 786,146 |
| `pantheria.txt` | PanTHERIA 1.0 WR05 (Jones et al. 2009; `esapubs.org/archive/ecol/E090/184/`) | `36e64314cae0394a` | 2,359,096 |
| `griebeler_s001.docx` | Griebeler & Werner (2016) Tables S1–S20 (`PMC5167101`, NCBI PMC OA S3) | `25fdd9f912baae3f` | 139,406 |
| `upham2019_mcc.tre` | Upham, Esselstyn & Jetz (2019) 5,911-sp MCC tree (GitHub `n8upham/MamPhy_v1`) | `480017aa53a78685` | 4,430,334 |
| `alvarez2022_4705sp.tree` | Álvarez-Carretero et al. (2022) 4,705-sp *Nature* timetree (GitHub `sabifo4/mammals_dating`) | `c2914c4f99742bda` | 515,160 |

Conversion: PanTHERIA and Genoud values in $\mathrm{mL\ O_2/h}$ are converted to watts via $20.1\ \mathrm{J/mL\ O_2} / 3600\ \mathrm{s} = 0.0055833\ \mathrm{W/(mL\ O_2/h)}$ (RQ $= 0.8$). Empirical cross-check against AnAge (W) over 342 overlapping species gives median ratio $0.0055785$ (0.09% agreement). Any constant RQ shift changes only intercepts, never slopes or $\beta_2$.

**Critical data-integrity catches.**
1. **Genoud (2018) spreadsheet (`genoud_2018.xlsx`, 817 rows):**
   - Data row 398 (0-indexed; Excel row 402) has a missing species name (`Species = 'NA'`, `RodHystricomorpha`, 140.7 g) and is dropped (816 named species).
   - **9 armadillos (`Dasypodidae`, Cingulata, up to *Priodontes maximus* at 45,190 g) were mislabeled `RodSciuromorpha`** in Gavrilov et al.'s Excel sheet! Cross-checking every species against Upham (2019) tip labels (`Genus_species_FAMILY_ORDER`) caught and reassigned all 9 rows to `Cingulata`/`Dasypodidae`.
   - 27 verified taxonomic synonyms/spellings (e.g., *Taurotragus oryx* $\to$ *Tragelaphus oryx*, *Hydrochoeris hydrochaeris* $\to$ *Hydrochoerus hydrochaeris*, *Erethizon dorsata* $\to$ *Erethizon dorsatum*, *Cryptomys* $\to$ *Fukomys*, *Manis* $\to$ *Phataginus*, *Myotomys* $\to$ *Otomys*) yield **810 / 816** matched species in Upham (2019) (only 6 unmatched: *Artibeus cinereus*, *Micoureus paraguayanus*, and four *Spalax* species).
   - 402 / 816 species match measured body temperatures $T_b$ (K) in AnAge Build 15.
2. **PanTHERIA 1.0 transcription errors (confirmed against both AnAge and Genoud 2018):**
   - *Acrobates pygmaeus* (14.0 g): PanTHERIA reports $14{,}938\ \mathrm{mL\ O_2/h} = 83.40\ \mathrm{W}$ ($\sim 1000\times$ unit typo; AnAge: $0.084\ \mathrm{W}$, Genoud: $0.0844\ \mathrm{W}$).
   - *Capreolus capreolus*: PanTHERIA reports $190{,}000\ \mathrm{g},\ 438.1\ \mathrm{W}$ ($\sim 9\times$ too large for roe deer; AnAge: $21{,}500\ \mathrm{g},\ 46.3\ \mathrm{W}$; Genoud: $21{,}500\ \mathrm{g},\ 48.1\ \mathrm{W}$).
   - Retaining these two rows inflates PanTHERIA M5 $\hat\beta_2$ by $+68\%$ (from $+0.0241$ to $+0.0405$)!
3. **AnAge vs PanTHERIA Rodentia discrepancy:** On 121 shared rodents, AnAge gave $\hat\beta_2 = +0.0401 \pm 0.0156$ ($p=0.012$) vs PanTHERIA $+0.0190 \pm 0.0174$ ($p=0.28$). Restricting to the 111 rodents agreeing within $0.10\ \mathrm{dex}$ (removing e.g. *Micromys minutus* 7.6 g: AnAge $0.201\ \mathrm{W}$ vs PanTHERIA $0.118\ \mathrm{W}$ vs Genoud $0.118\ \mathrm{W}$, and *Gerbillus gerbillus* 29.7 g: AnAge $0.237\ \mathrm{W}$ vs PanTHERIA $0.087\ \mathrm{W}$ vs Genoud $0.237\ \mathrm{W}$) snaps them into exact agreement: AnAge $+0.0340 \pm 0.0153$ ($p=0.029$) vs PanTHERIA $+0.0328 \pm 0.0147$ ($p=0.028$).
4. **AnAge `Data quality` caveat:** Per AnAge `help.html`, `Data quality` primarily rates longevity curation; we still test restricting to `high`/`acceptable` as a sensitivity check.
5. **Phylogenies:** Both trees are strictly ultrametric after pruning the outgroup stem: Upham (2019) crown depth $= 180.85\ \mathrm{Ma}$ (relative tip spread $3.9 \times 10^{-7}$, min eigenvalue of $C$ is $2.8 \times 10^{-3}$); Álvarez-Carretero (2022) crown depth $= 2.023$ ($\times 100\ \mathrm{Ma}$, relative spread $3.5 \times 10^{-5}$, min eigenvalue $3.8 \times 10^{-3}$).

Compact processed CSVs are saved in [`data/`](data/) for direct verification.

---

## 4. Statistical Framework and Model Hierarchy

Let $y_i = \log_{10}(B_i/\mathrm{W})$, $x_i = \log_{10}(M_i/\mathrm{g})$, $o(i)$ denote taxonomic order, and $T_i$ be body temperature in K (centered $1/T_i - \overline{1/T}$, yielding effective Arrhenius activation energy $E_a = -\beta_T (\ln 10) k_B$; linear $T_i$ in $^\circ\mathrm{C}$ giving $Q_{10} = 10^{10\beta_T}$ and order-specific $1/T_i$ are also tested).

For normalized phylogenetic covariance $C$ ($\max_i C_{ii} = 1$) and distance $d_{ij} = C_{ii} + C_{jj} - 2C_{ij}$, we fit exact GLS (QR-stabilized Cholesky with diagonal jitter $10^{-8}$; verified invariant over $10^{-10}\text{–}10^{-6}$ in Section 9) under four covariance models:
- **OLS**: $V = I$;
- **BM**: $V = C$;
- **Pagel's $\lambda$**: $V(\lambda)_{ij} = \lambda C_{ij}$ ($i \ne j$), $V_{ii} = C_{ii}$, $\lambda \in [0, 1]$ (coarse 41-point grid + bounded scalar refinement + endpoint check, ML for AICc/LRT and REML cross-check, plus 95% profile-likelihood CI);
- **Stationary OU**: $V(\alpha)_{ij} = e^{-\alpha d_{ij}}$, $\alpha \in [10^{-4}, 200]$ (45-point log-spaced grid + refinement).

Nested fixed-effect hierarchy (all models include the temperature term when $T_b$ is used):
- **M0**: $y = \beta_0 + \beta_1 x + \dots$ (pooled linear)
- **M1**: $y = \beta_0 + \beta_1 x + \beta_2 x^2 + \dots$ (pooled quadratic; Kolokotrones 2010)
- **M2**: $y = \alpha_{o(i)} + \beta_1 x + \dots$ (order intercepts, common slope)
- **M3**: $y = \alpha_{o(i)} + \beta_1 x + \beta_2 x^2 + \dots$ (order intercepts, common slope + quadratic)
- **M4**: $y = \alpha_{o(i)} + \beta_{1,o(i)}(x - \bar{x}_{o(i)}) + \dots$ (order intercepts + order slopes)
- **M5**: $y = \alpha_{o(i)} + \beta_{1,o(i)}(x - \bar{x}_{o(i)}) + \beta_2 x^2 + \dots$ (**primary test**: note $\beta_2 x^2$ spans the exact same residual column space as $\beta_2 (x - \bar{x}_o)^2$ because the linear difference lies inside M4, so $\hat\beta_2$, SE, $t$, $p$, and AICc are centering-invariant!).

Parameter count for ML AICc is $k = p + 1 + d_\theta$ ($d_\theta = 0$ for OLS/BM, $1$ for $\lambda$/OU); finite-sample unbiased $\hat\sigma^2 = \mathrm{RSS}/(n-p)$ is used for SEs, $t$-tests, and Wald $F$-tests. Unit tests of [`pgls.py`](pgls.py) confirm OLS vs $\lambda=0$ ($\max|\Delta\beta| = 4.5\times 10^{-9}$), BM vs $\lambda=1$ ($0.0$), BM vs OU($10^{-4}$) ($2.4\times 10^{-4}$), and OLS vs OU($500$) ($1.2\times 10^{-4}$). Every single nested comparison across our runs satisfies $\ell(\text{quad}) \ge \ell(\text{lin})$ and $\mathrm{AICc}(\text{quad}) \le \mathrm{AICc}(\text{lin}) + 2.5$.

---

## 5. Primary Results

### 5.1 Model hierarchy on Genoud (2018) + AnAge $T_b$ ($N=385, K=16$, Upham 2019)

| Cov. | Model | $k$ | $\hat\lambda$ or $\hat\alpha$ | AICc | $\Delta\mathrm{AICc}_{\text{best}}$ | RSE | $\hat\beta_2 \pm \mathrm{SE}$ | $p(\beta_2)$ | $E_a$ (eV) |
|---|---|---|---|---|---|---|---|---|---|
| OLS | M0 | 4 | 0 | -350.39 | +102.95 | 0.1525 | — | — | 1.061 |
| OLS | M1 | 5 | 0 | -410.16 | +43.17 | 0.1409 | $+0.0399 \pm 0.0049$ | $5.4\times 10^{-15}$ | 1.066 |
| OLS | M2 | 19 | 0 | -431.86 | +21.47 | 0.1343 | — | — | 0.596 |
| OLS | M3 | 20 | 0 | -453.34 | 0.00 | 0.1304 | $+0.0270 \pm 0.0056$ | $2.1\times 10^{-6}$ | 0.712 |
| OLS | M4 | 34 | 0 | -429.47 | +23.86 | 0.1315 | — | — | 0.627 |
| OLS | **M5** | 35 | 0 | -442.27 | +11.07 | 0.1291 | **$+0.0398 \pm 0.0106$** | **$2.0\times 10^{-4}$** | 0.657 |
| **$\lambda$** | M0 | 5 | 0.8732 | -487.53 | +14.01 | 0.2376 | — | — | 0.407 |
| **$\lambda$** | M1 | 6 | 0.8457 | -501.54 | 0.00 | 0.2218 | $+0.0237 \pm 0.0058$ | $5.0\times 10^{-5}$ | 0.505 |
| **$\lambda$** | M2 | 20 | 0.8151 | -473.19 | +28.35 | 0.2148 | — | — | 0.357 |
| **$\lambda$** | M3 | 21 | 0.7827 | -484.70 | +16.84 | 0.2020 | $+0.0216 \pm 0.0059$ | $2.6\times 10^{-4}$ | 0.454 |
| **$\lambda$** | M4 | 35 | 0.7995 | -459.77 | +41.77 | 0.2086 | — | — | 0.399 |
| **$\lambda$** | **M5** | 36 | **0.8120** | **-471.17** | +30.37 | 0.2089 | **$+0.0367 \pm 0.0102$** | **$3.8\times 10^{-4}$** | 0.413 |
| OU | M4 | 35 | 12.248 | -470.75 | +18.87 | 0.1334 | — | — | 0.441 |
| OU | **M5** | 36 | 12.079 | -483.94 | +5.68 | 0.1311 | **$+0.0410 \pm 0.0107$** | **$1.6\times 10^{-4}$** | 0.465 |
| BM | M4 | 34 | — | -339.96 | +33.97 | 0.4244 | — | — | 0.278 |
| BM | **M5** | 35 | — | -355.72 | +18.21 | 0.4150 | **$+0.0485 \pm 0.0118$** | **$4.7\times 10^{-5}$** | 0.303 |

- REML check on M5 ($\lambda$): $\hat\lambda = 0.887$, $\hat\beta_2 = +0.0379 \pm 0.0103$ ($p = 2.82\times 10^{-4}$).
- 95% profile-likelihood CI for $\lambda$ in M5: $[0.652, 0.898]$.
- Temperature parameterization check (Genoud+$T_b$, M5, $\lambda$): no $T_b$: $+0.0354 \pm 0.0104$ ($p=7.5\times 10^{-4}$, AICc=$-459.67$); Arrhenius $1/T_b$: $+0.0367 \pm 0.0102$ ($p=3.8\times 10^{-4}$, AICc=$-471.17$); linear $T_b$ ($Q_{10}=1.65$): $+0.0367 \pm 0.0102$ ($p=3.8\times 10^{-4}$, AICc=$-471.30$); order-specific $1/T_b$: $+0.0342 \pm 0.0103$ ($p=9.6\times 10^{-4}$, AICc=$-452.76$).
- Equal-slopes test (**M5 vs M3**): Wald $F_{15,351} = 1.36$ ($p = 0.163$), LRT $= 21.58$ ($df=15, p = 0.119$), $\mathrm{AICc}_{\mathrm{M5}} - \mathrm{AICc}_{\mathrm{M3}} = +13.53$. Thus, once phylogeny, order intercepts, and shared curvature are included, among-order slope differences are not strongly supported.

### 5.2 Full Genoud (2018) sample without $T_b$ ($N=788, K=17$, Upham 2019)

| Cov. | M1 $\hat\beta_2$ ($p$) | M4 AICc | M5 AICc | $\Delta\mathrm{AICc}_{\mathrm{M5}-\mathrm{M4}}$ | M5 $\hat\beta_2 \pm \mathrm{SE}$ | $p(\beta_2)$ | Param. |
|---|---|---|---|---|---|---|---|
| OLS | $+0.0234 \pm 0.0045$ ($2.5\times 10^{-7}$) | -784.82 | -795.21 | -10.39 | $+0.0313 \pm 0.0090$ | $5.3\times 10^{-4}$ | 0 |
| **$\lambda$ (ML)** | $+0.0102 \pm 0.0049$ ($0.038$) | -965.36 | -971.43 | **-6.08** | **$+0.0246 \pm 0.0087$** | **$4.9\times 10^{-3}$** | 0.805 |
| $\lambda$ (REML) | — | — | — | — | $+0.0241 \pm 0.0088$ | $6.2\times 10^{-3}$ | 0.851 |
| OU | $+0.0151 \pm 0.0056$ ($0.0074$) | -859.01 | -863.23 | -4.22 | $+0.0239 \pm 0.0096$ | $0.0129$ | $\alpha=19.3$ |
| BM | $+0.0036 \pm 0.0066$ ($0.59$) | -498.97 | -497.82 | +1.15 | $+0.0115 \pm 0.0115$ | $0.318$ | — |

Equal-slopes test (M5 vs M3): $F_{16,753} = 1.39$ ($p = 0.141$), LRT $= 22.89$ ($df=16, p = 0.117$), $\Delta\mathrm{AICc}_{\mathrm{M5}-\mathrm{M3}} = +11.65$. Disjoint split check (without $T_b$): the 385 species with AnAge $T_b$ give M5 $\hat\beta_2 = +0.0354 \pm 0.0104$ ($p = 7.5\times 10^{-4}$), and the disjoint 390 species without AnAge $T_b$ give $+0.0228 \pm 0.0150$ ($p = 0.128$; difference $0.69\sigma$, $p = 0.49$).

### 5.3 Cross-Dataset, Cross-Tree, and Taxonomic Replication (M5, Pagel's $\lambda$ unless noted)

| Dataset | Tree | $T_b$ | $N$ | $K$ | $\hat\lambda$ | M1 $\hat\beta_2$ ($p$) | M5 $\hat\beta_2 \pm \mathrm{SE}$ ($p$) | $\Delta\mathrm{AICc}_{\mathrm{M5}-\mathrm{M4}}$ | OU M5 $\hat\beta_2$ ($p$) |
|---|---|---|---|---|---|---|---|---|---|
| Genoud (2018), MSW05 ord. | Upham 2019 | $1/T_b$ | 385 | 16 | 0.81 | $+0.0237$ ($5.0\times 10^{-5}$) | $+0.0367 \pm 0.0102$ ($3.8\times 10^{-4}$) | -11.40 | $+0.0410$ ($1.6\times 10^{-4}$) |
| Genoud (2018), Upham ord. | Upham 2019 | $1/T_b$ | 387 | 15 | 0.82 | $+0.0227$ ($2.8\times 10^{-5}$) | $+0.0329 \pm 0.0099$ ($9.7\times 10^{-4}$) | -9.45 | $+0.0357$ ($6.2\times 10^{-4}$) |
| Genoud (2018), MSW05 ord. | Álvarez 2022 | $1/T_b$ | 371 | 16 | 0.79 | $+0.0239$ ($7.9\times 10^{-5}$) | $+0.0368 \pm 0.0103$ ($3.9\times 10^{-4}$) | -11.37 | $+0.0383$ ($4.2\times 10^{-4}$) |
| Genoud (2018), Upham ord. | Álvarez 2022 | $1/T_b$ | 373 | 15 | 0.79 | $+0.0229$ ($3.6\times 10^{-5}$) | $+0.0332 \pm 0.0100$ ($9.6\times 10^{-4}$) | -9.49 | $+0.0344$ ($9.7\times 10^{-4}$) |
| Genoud (2018), no marine | Upham 2019 | $1/T_b$ | 381 | 16 | 0.79 | $+0.0194$ ($7.8\times 10^{-4}$) | $+0.0344 \pm 0.0100$ ($6.5\times 10^{-4}$) | -10.27 | $+0.0388$ ($3.1\times 10^{-4}$) |
| Genoud (2018), MSW05 ord. | Upham 2019 | none | 788 | 17 | 0.80 | $+0.0102$ ($0.038$) | $+0.0246 \pm 0.0087$ ($4.9\times 10^{-3}$) | -6.08 | $+0.0239$ ($0.013$) |
| Genoud (2018), Upham ord. | Upham 2019 | none | 792 | 16 | 0.81 | $+0.0072$ ($0.11$) | $+0.0195 \pm 0.0084$ ($0.020$) | -3.42 | $+0.0182$ ($0.050$) |
| Genoud (2018), MSW05 ord. | Álvarez 2022 | none | 719 | 16 | 0.81 | $+0.0128$ ($0.016$) | $+0.0284 \pm 0.0089$ ($1.6\times 10^{-3}$) | -8.29 | $+0.0273$ ($0.005$) |
| Genoud (2018), no marine | Upham 2019 | none | 778 | 17 | 0.78 | $+0.0078$ ($0.12$) | $+0.0253 \pm 0.0088$ ($4.0\times 10^{-3}$) | -6.47 | $+0.0255$ ($0.010$) |
| AnAge Build 15 | Upham 2019 | $1/T_b$ | 359 | 16 | 0.74 | $+0.0277$ ($2.4\times 10^{-6}$) | $+0.0291 \pm 0.0101$ ($4.2\times 10^{-3}$) | -6.56 | $+0.0323$ ($2.9\times 10^{-3}$) |
| AnAge Build 15 | Álvarez 2022 | $1/T_b$ | 347 | 16 | 0.62 | $+0.0290$ ($8.7\times 10^{-7}$) | $+0.0300 \pm 0.0102$ ($3.5\times 10^{-3}$) | -6.94 | $+0.0277$ ($0.010$) |
| AnAge (`high`+`acceptable`) | Upham 2019 | $1/T_b$ | 286 | 14 | 0.53 | $+0.0326$ ($1.8\times 10^{-6}$) | $+0.0271 \pm 0.0110$ ($0.014$) | -4.08 | $+0.0278$ ($0.018$) |
| AnAge∩PanTHERIA (AnAge vals) | Upham 2019 | $1/T_b$ | 269 | 16 | 0.55 | $+0.0351$ ($2.9\times 10^{-7}$) | $+0.0313 \pm 0.0115$ ($7.0\times 10^{-3}$) | -5.67 | $+0.0306$ ($0.012$) |
| AnAge∩PanTHERIA (PanTH vals) | Upham 2019 | $1/T_b$ | 269 | 16 | 0.60 | $+0.0370$ ($5.7\times 10^{-8}$) | $+0.0312 \pm 0.0111$ ($5.4\times 10^{-3}$) | -6.19 | $+0.0310$ ($8.6\times 10^{-3}$) |
| PanTHERIA clean (no 2 errors) | Upham 2019 | none | 544 | 16 | 0.82 | $+0.0220$ ($9.2\times 10^{-5}$) | $+0.0241 \pm 0.0096$ ($0.013$) | -4.32 | $+0.0271$ ($7.3\times 10^{-3}$) |
| PanTHERIA clean (no 2 errors) | Álvarez 2022 | none | 510 | 16 | 0.77 | $+0.0216$ ($3.7\times 10^{-4}$) | $+0.0230 \pm 0.0101$ ($0.023$) | -3.22 | $+0.0201$ ($0.057$) |
| PanTHERIA **raw** (w/ 2 typos) | Upham 2019 | none | 546 | 16 | 0.96 | $+0.0308$ ($1.3\times 10^{-5}$) | $+0.0405 \pm 0.0116$ ($5.2\times 10^{-4}$) | -10.54 | $+0.0454$ ($2.0\times 10^{-4}$) |
| Merged AnAge+PanTHERIA clean | Upham 2019 | none | 611 | 16 | 0.81 | $+0.0179$ ($3.1\times 10^{-4}$) | $+0.0245 \pm 0.0089$ ($6.1\times 10^{-3}$) | -5.71 | $+0.0259$ ($8.1\times 10^{-3}$) |
| Merged AnAge+PanTHERIA clean | Álvarez 2022 | none | 574 | 16 | 0.78 | $+0.0201$ ($1.4\times 10^{-4}$) | $+0.0271 \pm 0.0092$ ($3.3\times 10^{-3}$) | -6.90 | $+0.0228$ ($0.020$) |

Diagnostic partial-residual plots are shown in [`figures/within_order_curvature.png`](figures/within_order_curvature.png).

---

## 6. Mixing Decomposition, Mass Range, and Mechanistic Alternatives

### 6.1 Exact FWL-aware mixing vs within-order decomposition

At fixed $V(\hat\lambda)$, GLS projection onto $X_{\mathrm{M1}} = [1, x, x^2, T]$ is linear, giving the exact identity (checked to $<2\times 10^{-15}$):
$$\hat\beta_2^{\mathrm{M1}}(y) = \hat\beta_2^{\mathrm{M1}}(\hat{y}^{\mathrm{M2}}) + \hat\beta_2^{\mathrm{M1}}(\hat{y}^{\mathrm{M4}}-\hat{y}^{\mathrm{M2}}) + \hat\beta_2^{\mathrm{M1}}(r^{\mathrm{M4}}), \qquad \hat\beta_2^{\mathrm{M1}}(r^{\mathrm{M4}}) = R_{\mathrm{ret}} \hat\beta_2^{\mathrm{M5}},$$
where $R_{\mathrm{ret}} = \|M_{\mathrm{M4}} \tilde{x}^2\|^2 / \|M_{\mathrm{M1}} \tilde{x}^2\|^2$ is the fraction of whitened $x^2$ variance surviving order intercepts & slopes. Note carefully that $\hat\beta_2^{\mathrm{M1}}(\hat{y}^{\mathrm{M4}})$ absorbs $(1 - R_{\mathrm{ret}})\beta_2^{\mathrm{true}}$ of any genuine within-order curvature; the **pure between-order excess** is $\hat\beta_2^{\mathrm{M1}} - \hat\beta_2^{\mathrm{M5}}$:

| Sample / Cov. | $\hat\beta_2^{\mathrm{M1}}$ | $\hat\beta_2^{\mathrm{M5}}$ | Pure excess (M1$-$M5) | $R_{\mathrm{ret}}$ | FWL err |
|---|---|---|---|---|---|
| AnAge+$T_b$, OLS | $+0.0439$ | $+0.0295$ | $+0.0144$ (33% inflation) | 0.18 | $4.2\times 10^{-17}$ |
| AnAge+$T_b$, $\lambda=0.737$ | $+0.0285$ | $+0.0291$ | $-0.0006$ | 0.31 | $8.3\times 10^{-17}$ |
| Genoud+$T_b$, $\lambda=0.812$ | $+0.0244$ | $+0.0367$ | $-0.0123$ (mixing *masks* curvature!) | 0.31 | $1.9\times 10^{-15}$ |
| Genoud-All, OLS | $+0.0234$ | $+0.0313$ | $-0.0079$ | 0.17 | $8.3\times 10^{-16}$ |
| Genoud-All, $\lambda=0.805$ | $+0.0113$ | $+0.0246$ | $-0.0132$ (mixing *masks* curvature!) | 0.30 | $2.0\times 10^{-16}$ |

Thus, under **naive OLS** on AnAge+$T_b$, grade shifts inflate $\hat\beta_2$ by $\sim 33\%$. Once phylogeny is accounted for via Pagel's $\lambda$, between-order mixing does **not** create the observed curvature — in Genoud (2018), order-level heterogeneity actually **attenuates** pooled M1 relative to within-order M5!

### 6.2 Mass range over which curvature acts

- **Hinge (piecewise-linear change of slope $\gamma (x - x_c)_+$ inside M4, Pagel's $\lambda$):**
  - Genoud+$T_b$ ($N=385$): $15\text{ g}$ ($\Delta\mathrm{AICc}=+2.20$), $50\text{ g}$ ($-4.11$), $150\text{ g}$ ($-5.26$), $500\text{ g}$ ($-7.15$), $1\text{ kg}$ ($-7.91$), **$3\text{ kg}$** ($\gamma = +0.168 \pm 0.050$, $p = 8.4\times 10^{-4}$, **$-9.82$**), $10\text{ kg}$ ($-4.79$).
  - Genoud-All ($N=788$): $50\text{ g}$ ($-1.33$), $150\text{ g}$ ($-4.08$), **$500\text{ g}$** ($\gamma = +0.120 \pm 0.037$, $p = 1.3\times 10^{-3}$, **$-8.58$**), $1\text{ kg}$ ($-7.15$), $3\text{ kg}$ ($-6.05$), $10\text{ kg}$ ($+0.88$).
- **Piecewise quadratic split at $150\text{ g}$ inside M4:**
  - Genoud+$T_b$: $\beta_{2,\le 150\mathrm{g}} = +0.0149 \pm 0.0316$ ($p=0.64$), **$\beta_{2,>150\mathrm{g}} = +0.0447 \pm 0.0150$ ($p=0.0032$)**, $\Delta\mathrm{AICc}=-9.53$.
  - Genoud-All: $\beta_{2,\le 150\mathrm{g}} = +0.0100 \pm 0.0248$ ($p=0.69$), **$\beta_{2,>150\mathrm{g}} = +0.0302 \pm 0.0125$ ($p=0.0157$)**, $\Delta\mathrm{AICc}=-4.28$.
  - AnAge+$T_b$: $\beta_{2,\le 150\mathrm{g}} = +0.0264 \pm 0.0316$ ($p=0.40$), **$\beta_{2,>150\mathrm{g}} = +0.0301 \pm 0.0149$ ($p=0.044$)**, $\Delta\mathrm{AICc}=-4.08$.
- **Strict subset above/below $150\text{ g}$ (M5, Pagel's $\lambda$):**
  - Genoud+$T_b$: $M \le 150\text{ g}$ ($N=153, K=6$): $-0.0206 \pm 0.0638$ ($p=0.75$); **$M > 150\text{ g}$ ($N=220, K=13$): $+0.0570 \pm 0.0186$ ($p=0.00256$)**.
  - Genoud-All: $M > 150\text{ g}$ ($N=344, K=14$): $+0.0276 \pm 0.0170$ ($p=0.105$).
  - AnAge+$T_b$: $M > 150\text{ g}$ ($N=199, K=13$, `analyze_bmr.py` synonym set): $+0.0181 \pm 0.0186$ ($p=0.331$).
  - **Carnivora sensitivity above $150\text{ g}$:** Dropping Carnivora from the strict $M > 150\text{ g}$ subset leaves $\beta_2$ insignificant across all three datasets (Genoud+$T_b$, $N=165$: $+0.0191 \pm 0.0264$, $p=0.471$; Genoud-All, $N=270$: $+0.0078 \pm 0.0229$, $p=0.735$; AnAge+$T_b$, $N=157$ w/ expanded synonyms: $-0.0053 \pm 0.0214$, $p=0.805$), and similarly in full-sample piecewise-quadratic splits at $150\text{ g}$ (Genoud+$T_b$: $\beta_{2,>150\mathrm{g}} = +0.0226 \pm 0.0179$, $p=0.208$; Genoud-All: $+0.0192 \pm 0.0156$, $p=0.218$; AnAge+$T_b$: $+0.0078 \pm 0.0166$, $p=0.639$). Thus, the evidence for curvature specifically above $150\text{ g}$ is consistent with a smooth bend extending beyond $150\text{ g}$, but depends substantially on Carnivora (and statistical power falls at $M > 300\text{ g}$).
- **4-knot restricted cubic spline (AnAge+$T_b$, knots 15 g / 150 g / 1.5 kg / 15 kg):** $F_{2,324} = 5.81$ ($p=0.0033$, $\Delta\mathrm{AICc}=-7.64$). Local slope relative to $150\text{ g}$ increases smoothly: $-0.029 \pm 0.034$ (5–10 g), $0$ (150 g), $+0.040 \pm 0.021$ (500 g), $+0.071 \pm 0.024$ (1 kg), $+0.125 \pm 0.039$ (3 kg), $+0.155 \pm 0.053$ (10 kg).

**Local pooled-M1 slope trajectory** (Pagel's $\lambda$, Genoud+$T_b$, $N=385$): $0.630 \pm 0.028$ (5 g), $0.644 \pm 0.025$ (10 g), $0.677 \pm 0.018$ (50 g), $0.700 \pm 0.014$ (150 g), $0.739 \pm 0.011$ (1 kg), $0.786 \pm 0.016$ (10 kg), $0.834 \pm 0.026$ (100 kg), $0.856 \pm 0.031$ (300 kg).

### 6.3 Ballesteros (2018) $aM + bM^{2/3}$ vs Packard (2017) $c_0 + c_1 M^{0.75}$ vs Quadratic

Analytically, $B = c(M^{2/3} + M_*^{-1/3} M)$ yields $\frac{1}{2} d\beta / d\log_{10} M = \frac{\ln 10}{18} \frac{u}{(1+u)^2} \le \frac{\ln 10}{72} = 0.0320$ (with $u = (M/M_*)^{1/3}$), closely matching the observed empirical $\beta_2 \approx 0.025\text{–}0.037$. Comparing 1-parameter nonlinear deformations inside order-intercept PGLS($\lambda$):

| Model ($k=20$ for curved, $19\text{–}20$ linear) | AnAge+$T_b$ AICc | Genoud+$T_b$ AICc | Genoud-All AICc | Fitted $\log_{10}(M_*/\mathrm{g})$ (Genoud+$T_b$) |
|---|---|---|---|---|
| M2 (order int, linear) | -462.38 | -473.19 | -981.53 | — |
| M3 (order int, quadratic) | **-478.06** | -484.70 | **-983.09** | — |
| Ballesteros (2018) $aM + bM^{2/3}$ | -476.30 | **-487.17** | -980.26 | $4.76$ ($M_* \approx 57\text{ kg}$) |
| Packard (2017) $c_0 + c_1 M^{0.75}$ | -474.60 | -477.40 | -981.91 | $-0.09$ ($M_* \approx 0.81\text{ g}$) |

In AnAge+$T_b$, free-exponent Packard gives $b = 0.753$ (AICc $= -472.40$). With measured $T_b$, both quadratic M3 and Ballesteros strongly beat Packard (by $\Delta\mathrm{AICc} = -7.3$ and $-9.8$ in Genoud+$T_b$); without $T_b$ (Genoud-All), all three curved forms sit within $\Delta\mathrm{AICc} \le 2.8$. Notice a positive-intercept $c_0 + c_1 M^{0.75}$ cannot exceed local slope $0.75$ at high mass, whereas the empirical M1 slope reaches $0.786 \pm 0.016$ at $10\text{ kg}$ and $0.834 \pm 0.026$ at $100\text{ kg}$ (Genoud+$T_b$).

---

## 7. Audit of Griebeler & Werner (2016) Tables S1–S20

Parsing all 20 model-comparison tables in `ECE3-6-8352-s001.docx` (from PMC5167101; their Methods cite R 3.0.2 `nlme` 3.1.111 and `ape` 3.1.4) shows **40** PGLS linear-vs-quadratic pairs (`L_PGLS`$\to$`C_PGLS`, `L_T,PGLS`$\to$`C_T,PGLS`):
- **11 / 40 have finite AICc values violating the exact nested-ML AICc upper bound** $\mathrm{AICc}(\text{quad}) - \mathrm{AICc}(\text{lin}) \le \Delta\mathrm{pen}(k, N)$ ($\approx +2.04$ at $N=519$);
- **2 / 40** report $\mathrm{AICc}_{\text{quad}} = +\infty$ because $N - k - 1 = 0$ (Table S13 `L_T,PGLS`$\to$`C_T,PGLS`, $N=7$, $\hat\lambda: 1.156 \to -1.149$; Table S16 `L_PGLS`$\to$`C_PGLS`, $N=6$, $\hat\lambda: -0.940 \to 1.261$);
- **15 / 40** are reported as `div.` (non-convergence);
- **33** reported $\hat\lambda$ values fall outside $[0, 1]$ (e.g., Cingulata $\lambda = 4.69, 4.98$; Macroscelidea $\lambda = 1.71, 2.01$).

Representative violations (copied verbatim from `ECE3-6-8352-s001.docx`):

| Table | Taxon ($N$) | Comparison | $\hat\lambda_{\text{lin}} \to \hat\lambda_{\text{quad}}$ | Reported $\hat\beta_2$ ($p$) | Reported $\mathrm{AICc}_{\text{lin}} \to \mathrm{AICc}_{\text{quad}}$ | $\Delta\mathrm{AICc}$ | Max valid ML $\Delta\mathrm{AICc}$ |
|---|---|---|---|---|---|---|---|
| S1 | All mammals (519) | `L_PGLS`$\to$`C_PGLS` | $0.772 \to 0.167$ | $+0.021$ ($0.001$) | $-544.9 \to -384.7$ | **+160.2** | $+2.04$ |
| S1 | All mammals (519) | `L_T,PGLS`$\to$`C_T,PGLS` | $0.606 \to 0.060$ | $+0.028$ ($<10^{-6}$) | $-582.7 \to -549.8$ | **+32.9** | $+2.05$ |
| S3 | Eutheria (456) | `L_PGLS`$\to$`C_PGLS` | $0.690 \to 0.132$ | $+0.031$ ($<10^{-16}$) | $-456.8 \to -351.8$ | **+105.0** | $+2.04$ |
| S12 | Rodentia (236) | `L_PGLS`$\to$`C_PGLS` | $0.521 \to 0.094$ | $+0.036$ ($0.025$) | $-271.0 \to -235.7$ | **+35.3** | $+2.09$ |
| S12 | Rodentia (236) | `L_T,PGLS`$\to$`C_T,PGLS` | $0.471 \to 0.049$ | $+0.035$ ($0.025$) | $-272.0 \to -247.2$ | **+24.8** | $+2.11$ |
| S7 | Diprotodontia (23) | `L_T,PGLS`$\to$`C_T,PGLS` | $1.115 \to 0.395$ | $+0.015$ ($0.451$) | $-55.4 \to -31.5$ | **+23.9** | $+3.67$ |
| S19 | Carnivora (43) | both | $0.847, 0.771 \to$ `div.` | — | — | `div.` | — |

Because `L_PGLS` is nested inside `C_PGLS` at $\beta_2 = 0$, exact global maximum likelihood cannot produce $\Delta\mathrm{AICc} \gg +2.1$ when $\hat\beta_2$ is nonzero; the systematic collapse of $\hat\lambda$ toward $0$ under uncentered $x^2$ (consistent with local-minimum trapping or improper fixed-effect REML comparison) invalidates their AICc rejection of curvature.

---

## 8. Order-by-Order, Clade, Outlier, and Sensitivity Checks

### 8.1 Individual wide orders and heterogeneity (Genoud 2018, Upham 2019, PGLS $\lambda$)

See also [`figures/order_forest_and_power.png`](figures/order_forest_and_power.png).

| Order | Genoud-All $n$ | Span (dex) | Genoud-All $\hat\beta_2 \pm \mathrm{SE}$ ($p$) | Genoud+$T_b$ $n$ | Genoud+$T_b$ $\hat\beta_2 \pm \mathrm{SE}$ ($p$) | Power at $\beta_2=0.0294$ (All) |
|---|---|---|---|---|---|---|
| Rodentia | 336 | 3.56 | $+0.0225 \pm 0.0127$ ($0.077$) | 133 | $+0.0343 \pm 0.0154$ ($0.028$) | 63.2% |
| Diprotodontia | 31 | 3.78 | $+0.0137 \pm 0.0164$ ($0.411$) | 22 | $+0.0217 \pm 0.0152$ ($0.171$) | 41.7% |
| Carnivora | 75 | 3.64 | $+0.0323 \pm 0.0234$ ($0.172$) | 55 | $+0.0669 \pm 0.0326$ ($0.045$) | 23.5% |
| Dasyuromorphia | 26 | 2.95 | $+0.0260 \pm 0.0248$ ($0.306$) | 20 | $+0.0093 \pm 0.0227$ ($0.688$) | 20.5% |
| Chiroptera | 122 | 2.44 | $+0.0245 \pm 0.0385$ ($0.525$) | 36 | $+0.0239 \pm 0.0475$ ($0.618$) | 11.8% |
| Artiodactyla | 26 | 2.38 | $-0.0327 \pm 0.0402$ ($0.424$) | 20 | $-0.0178 \pm 0.0516$ ($0.735$) | 10.9% |
| Primates | 47 | 2.87 | $+0.0603 \pm 0.0424$ ($0.163$) | 22 | $+0.1359 \pm 0.0832$ ($0.120$) | 10.3% |
| Didelphimorphia | 15 | 2.40 | $+0.0374 \pm 0.0577$ ($0.530$) | 10 | $+0.1188 \pm 0.0883$ ($0.227$) | 7.7% |
| Pilosa | 7 | 2.11 | $-0.0352 \pm 0.0584$ ($0.579$) | 5 | $-0.0817 \pm 0.0629$ ($0.418$) | 7.1% |
| Soricomorpha | 33 | 1.77 | $-0.0749 \pm 0.0883$ ($0.403$) | 18 | $-0.3811 \pm 0.2237$ ($0.110$) | 6.3% |
| Cingulata | 10 | 1.61 | $-0.1968 \pm 0.0747$ ($0.034$) | 9 | $-0.1469 \pm 0.0819$ ($0.133$) | 5.8% |
| **POOLED M5** | **788** | **5.25** | **$+0.0246 \pm 0.0087$ ($0.0049$)** | **385** | **$+0.0367 \pm 0.0102$ ($0.00038$)** | **91.9%** (Tb: 80.6%) |

- **Homogeneity test (`M5_het` vs `M5`)** across wide orders ($n \ge 10$, span $\ge 1.5$ dex):
  - Genoud-All (11 orders): $F_{10,743} = 0.70$, $p = 0.726$ ($\Delta\mathrm{AICc} = +15.0$ favors shared $\beta_2$!).
  - Genoud+$T_b$ (7 orders): $F_{6,345} = 0.92$, $p = 0.481$ ($\Delta\mathrm{AICc} = +7.21$ favors shared $\beta_2$!).
  - AnAge+$T_b$ (7 orders): $F_{6,319} = 2.00$, $p = 0.066$ (driven by Artiodactyla $-0.107$ vs Carnivora $+0.090$).
- **Suborder checks (Genoud 2018, no $T_b$):**
  - Rodentia (after removing the 9 mislabeled armadillos): Myomorpha ($n=196$): $+0.055 \pm 0.035$; Sciuromorpha ($n=54$): $+0.128 \pm 0.048$ ($p=0.011$); Hystricomorpha ($n=53$): $+0.022 \pm 0.036$; Castorimorpha ($n=32$): $-0.013 \pm 0.019$; pooled Rodentia suborder M5 ($n=335$): $+0.0282 \pm 0.0191$ ($p=0.141$). Dropping *Hydrochoerus* (26.4 kg) and *Castor* (15.3 kg) leaves Rodentia at $+0.0214 \pm 0.0148$.
  - Carnivora: all ($n=75$): $+0.032 \pm 0.023$; **terrestrial only (drop pinnipeds + *Enhydra*, $n=65$): $+0.0591 \pm 0.0259$ ($p=0.026$)**; drop Ursidae too ($n=61$): $+0.0686 \pm 0.0291$ ($p=0.022$); drop Mustelidae + marine ($n=51$): $+0.0411 \pm 0.0407$ ($p=0.318$); terrestrial Caniformia ($n=41$): $+0.0558 \pm 0.0334$; Feliformia ($n=24$): $+0.1170 \pm 0.0636$.
  - Artiodactyla ($n=26$): $-0.0327 \pm 0.0402$; dropping *Camelus dromedarius*: $-0.0068 \pm 0.0366$ ($p=0.855$).

### 8.2 Leave-One-Order-Out, Subsets, and Robust Estimators

- **Genoud+$T_b$ LOO (all 16 orders):** EVERY single leave-one-order-out run remains positive with $p \le 0.012$! Most influential: dropping **Carnivora** gives $+0.0268 \pm 0.0105$ ($p=0.0116$); dropping **Rodentia** *increases* $\hat\beta_2$ to $+0.0379 \pm 0.0136$ ($p=0.0059$).
- **Genoud-All LOO (all 17 orders):** EVERY single run remains positive with $p \le 0.041$! Dropping **Carnivora**: $+0.0191 \pm 0.0094$ ($p=0.0411$); dropping **Rodentia**: $+0.0266 \pm 0.0120$ ($p=0.0275$).
- **AnAge+$T_b$ LOO:** dropping Rodentia gives $+0.0154 \pm 0.0135$ ($p=0.254$); dropping Carnivora gives $+0.0203 \pm 0.0104$ ($p=0.052$). (As shown in Section 3, AnAge's higher Rodentia curvature reflects *Micromys minutus* and *Gerbillus*/*Spalacopus* differences.)
- **Key subset checks (Genoud+$T_b$ / Genoud-All, M5 $\lambda$):**
  - Drop **both** Rodentia + Carnivora: $+0.0138 \pm 0.0150$ ($p=0.360$, $N=197$) / $+0.0146 \pm 0.0140$ ($p=0.296$, $N=377$).
  - Drop Chiroptera + Soricomorpha: $+0.0370 \pm 0.0105$ ($p=4.8\times 10^{-4}$) / $+0.0257 \pm 0.0089$ ($p=4.1\times 10^{-3}$).
  - Eutheria only: $+0.0454 \pm 0.0125$ ($p=3.5\times 10^{-4}$) / $+0.0266 \pm 0.0100$ ($p=8.2\times 10^{-3}$).
  - Marsupialia only: $+0.0152 \pm 0.0128$ ($p=0.242$, $N=60$) / $+0.0131 \pm 0.0131$ ($p=0.319$, $N=81$).
  - Wide orders ($\ge 2.5$ dex): $+0.0376 \pm 0.0113$ ($p=1.0\times 10^{-3}$) / $+0.0283 \pm 0.0093$ ($p=2.5\times 10^{-3}$).
  - Wide orders ($\ge 3.0$ dex): $+0.0398 \pm 0.0121$ ($p=1.2\times 10^{-3}$) / $+0.0264 \pm 0.0099$ ($p=8.0\times 10^{-3}$).
  - Family-level M5 ($n \ge 5$): $+0.0291 \pm 0.0233$ ($p=0.212$, 23 fam.) / $+0.0266 \pm 0.0179$ ($p=0.137$, 43 fam.).
- **Robust estimation (Huber IRLS in whitened space, $k=1.345$):**
  - Genoud+$T_b$: $\hat\beta_2 = +0.0354 \pm 0.0087$ ($p = 6.1\times 10^{-5}$).
  - Genoud-All: $\hat\beta_2 = +0.0223 \pm 0.0075$ ($p = 3.0\times 10^{-3}$).
  - AnAge+$T_b$: $\hat\beta_2 = +0.0290 \pm 0.0087$ ($p = 9.2\times 10^{-4}$); trimming $|r_{\text{stud}}| > 3$ (drops 4 species): $+0.0336 \pm 0.0095$ ($p = 4.8\times 10^{-4}$). No single species moves $\hat\beta_2$ by more than $0.0047$ (DFBETAS on AnAge+$T_b$: *Mustela erminea* $-0.0047$).

---

## 9. Numerical Convergence and Measurement-Error Checks

- **Cholesky jitter convergence (AnAge+$T_b$, M5, Pagel's $\lambda$):**
  - jitter $10^{-10}$: $\hat\lambda = 0.7367661$, $\hat\beta_2 = 0.0291391 \pm 0.0101152$, $\ln L = 273.08108$
  - jitter $10^{-8}$: $\hat\lambda = 0.7367661$, $\hat\beta_2 = 0.0291391 \pm 0.0101152$, $\ln L = 273.08108$
  - jitter $10^{-6}$: $\hat\lambda = 0.7367668$, $\hat\beta_2 = 0.0291391 \pm 0.0101152$, $\ln L = 273.08108$
- **Power-analysis Monte Carlo convergence (AnAge+$T_b$, M5, exact noncentral-$t$ power $= 0.818$ at $\beta_2=0.0294$, Type I $= 0.050$):**
  - $B = 200$: Type I $= 0.035$, power $= 0.770$ ($\Delta\mathrm{AICc}<-2$: $0.755$)
  - $B = 500$: Type I $= 0.048$, power $= 0.784$ ($\Delta\mathrm{AICc}<-2$: $0.774$)
  - $B = 1000$: Type I $= 0.059$, power $= 0.817$ ($\Delta\mathrm{AICc}<-2$: $0.800$)
  (At $B=500$ on Genoud-All M5: exact power $= 0.919$, MC $= 0.938$, $\Delta\mathrm{AICc}<-2$ rate $= 0.932$, Type I $= 0.036$.)
- **Errors-in-variables (mass measurement error in $\log_{10} M$, 200 MC trials, true $\beta_2 = 0$, AnAge+$T_b$ M5):**
  - Uniform $\sigma_x = 0.03\text{ dex}$ ($\pm 7\%$ mass): bias $+0.0010 \pm 0.0007$
  - Uniform $\sigma_x = 0.06\text{ dex}$ ($\pm 15\%$ mass): bias $+0.0017 \pm 0.0007$
  - Heteroscedastic $0.08 \to 0.01\text{ dex}$ (small $\to$ large): bias $+0.0052 \pm 0.0007$
  - Extreme heteroscedastic $0.12 \to 0.01\text{ dex}$ ($\pm 32\%$ small): bias $+0.0094 \pm 0.0008$
  Even extreme heteroscedastic mass error accounts for $< 1/3$ of the measured $\hat\beta_2 \approx +0.029\text{–}0.037$.

---

## 10. Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=$PWD/.tmp/PC-007798
bash submission/PC-007798/download_and_verify.sh .tmp/PC-007798/data
python3 submission/PC-007798/analyze_bmr.py --data-dir .tmp/PC-007798/data --out-dir submission/PC-007798 --n-sim 500
python3 submission/PC-007798/analyze_genoud_and_audit.py --data-dir .tmp/PC-007798/data --out-dir submission/PC-007798 --n-sim 500
```

Outputs: [`pgls.py`](pgls.py), [`analyze_bmr.py`](analyze_bmr.py), [`analyze_genoud_and_audit.py`](analyze_genoud_and_audit.py), [`results_summary.json`](results_summary.json), [`results_genoud_and_audit.json`](results_genoud_and_audit.json), compact CSVs in [`data/`](data/), and figures in [`figures/`](figures/).
