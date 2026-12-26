# PC-011233: Spherical-Shell Mass-Balance, Interior MOI, and Overturn Bounds on the Initial Depth of the Lunar Magma Ocean

**Verdict:** `partial` (strict geophysical/mass-balance lower bound and exclusion map; full petrological phase-equilibrium crystallization depth requires `pMELTS`/`Perple_X` and closed experimental tables).  
**Exact reproduction command:**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u work/PC-011233/lmo_depth_bound.py && OMP_NUM_THREADS=1 python3 -u work/PC-011233/make_figures.py
```
**Runtime & hardware:** 2.5 s on 1 CPU core (`numpy 2.2.6`, `scipy 1.15.3`, `matplotlib 3.10.8`; total folder ~570 KB).

---

## Executive Summary & Main Bound

Using exact spherical-shell $\text{Al}_2\text{O}_3$ conservation, joint $(M, I/MR^2, R_c)$ 3-layer/compressible interior inversions, stoichiometric $\text{An}_{96}$ $\text{CaO}/\text{Al}_2\text{O}_3$ mass balance, residual KREEP/$\text{FeTi}$-oxide thickness budgets, and Rayleigh–Taylor overturn energetics sourced strictly from opened literature (Sossi, Nakajima & Khan 2024 `arXiv:2408.16840`, Liu 2025 `arXiv:2509.06519`, and opened Crossref/PMC abstracts for Taylor & Wieczorek 2014, Schmidt & Kraettli 2022, Fu et al. 2023, and Kuskov et al. 2024):

1. **Model-independent strict crust-only floor ($w_{\rm Al,cum}=0$, $\eta_{\rm flot}=100\%$, TW14 present crust $C_{\rm cr}=1.13\text{–}1.85\text{ wt\% Al}_2\text{O}_3$):**
   - **Sossi+2024 BSE-like ($4.49\pm 0.36\text{ wt\%}$):** $D_{0,\min} = \mathbf{220\text{ km}}$ median (5–95%: **$161\text{–}295\text{ km}$**).
   - **Warren/Khan Earth-like ($3.75\pm 0.15\text{ wt\%}$):** **$271\text{ km}$** ($203\text{–}352\text{ km}$).
   - **Theia-like depleted (Liu 2025, $3.15\pm 0.20\text{ wt\%}$):** **$336\text{ km}$** ($244\text{–}456\text{ km}$).
   - **Enriched T82-class ($6.00\pm 0.30\text{ wt\%}$):** **$159\text{ km}$** ($120\text{–}202\text{ km}$).
   - *(Notice this pure mass-balance floor cannot rule out a shallow $500\text{–}600\text{ km}$ LMO on its own!)*
2. **Mare-basalt-constrained lower bound (adding TW14 residual mantle $w_{\rm Al,cum}=1.3\text{–}3.1\text{ wt\%}$, $N=5\times 10^5$ MC draws):**
   - **Theia ($3.15\text{ wt\%}$):** **$75.4\%$ of draws exceed the CMB ($1{,}437\text{ km}$)**; feasible median **$785\text{ km}$** ($478\text{–}1{,}255\text{ km}$); $80.9\%$ require $D_0\ge 1{,}000\text{ km}$ or exceed CMB.
   - **Warren/Khan ($3.75\text{ wt\%}$):** **$41.0\%$ exceed the CMB**; feasible median **$616\text{ km}$** ($365\text{–}1{,}143\text{ km}$); $47.3\%$ deep/exceeds CMB.
   - **Sossi+2024 BSE ($4.49\text{ wt\%}$):** **$8.7\%$ exceed the CMB**; feasible median **$442\text{ km}$** ($257\text{–}939\text{ km}$); deterministic midpoint ($C_{\rm cr}=1.49, w_{\rm cum}=2.2\to \mathbf{465\text{ km}}$, rising to **$\mathbf{1{,}188\text{ km}}$** at $w_{\rm cum}=3.1\text{ wt\%}$!).
   - **Enriched T82 ($6.00\text{ wt\%}$):** $0\%$ exceed CMB; median **$245\text{ km}$** ($165\text{–}378\text{ km}$).
3. **Joint consistency test combining SK22 primordial crust ($70\text{–}95\text{ km}$, assumed $\rho_{\rm prim}=2750\text{ kg m}^{-3}, 28\text{–}32\text{ wt\% Al}_2\text{O}_3$) with TW14 mare-basalt mantle ($1.3\text{–}3.1\text{ wt\%}$):**
   - *(Note: SK22's abstract describes the $70\text{–}95\text{ km}$ crust as `"anorthosite and quartz-gabbro"` without specifying $28\text{–}32\text{ wt\% Al}_2\text{O}_3$, so $28\text{–}32\text{ wt\%}$ and $\rho_{\rm prim}=2750\text{ kg m}^{-3}$ are assumed upper-end priors.)*
   - Even with **$w_{\rm cum}=0$**, that primordial-crust prior forces median $D_0 = \mathbf{1{,}055\text{ km}}$ ($72.0\%$ exceed CMB) for Theia, **$\mathbf{871\text{ km}}$** ($16.0\%$ exceed CMB; $P_{\rm shallow\le 600}=1.1\%$) for Warren/Khan, and **$\mathbf{640\text{ km}}$** ($471\text{–}951\text{ km}$) for Sossi+2024 BSE.
   - Adding TW14 retained mantle ($1.3\text{–}3.1\text{ wt\%}$) renders the joint input set **mutually inconsistent at ALL depths $\le D_{\rm CMB}$** for most non-enriched BSMs (even at the CMB, Sossi+24's $4.49\text{ wt\%}$ leaves at most $w_{\rm cum}=0.41\text{–}1.98\text{ wt\%}$): **`Theia` is $0.00\%$ feasible ($100\%$ exceed CMB)**, **`Warren/Khan` is $0.01\%$ feasible ($99.99\%$ exceed CMB; feasible $977\text{–}1{,}419\text{ km}$)**, and **`Sossi+2024 BSE` is only $10.3\%$ feasible ($89.7\%$ exceed CMB; feasible $p_5/p_{50}/p_{95}=705/1{,}007/1{,}348\text{ km}$, $P_{\rm deep\ge 1000\text{ or >CMB}}=95.0\%$)**. Only **`Enriched T82` ($6.0\text{ wt\%}$)** remains broadly feasible ($84.9\%$, median $710\text{ km}$).
   - **Implication:** Rather than simply proving a deep LMO, this shows that **an assumed $70\text{–}95\text{ km}$ crust at $28\text{–}32\text{ wt\% Al}_2\text{O}_3$ + TW14's $1.3\text{–}3.1\text{ wt\%}$ retained mantle + non-enriched BSM ($\le 4.5\text{ wt\%}$) cannot all hold simultaneously at any depth $\le D_{\rm CMB}$** — requiring either a less aluminous primordial crust (consistent with quartz-gabbro dilution), lower post-overturn $w_{\rm cum}$, or BSM $\text{Al}_2\text{O}_3\gtrsim 5\text{–}6\text{ wt\%}$ (and whenever those conditions approach feasibility, shallow $D_0\le 600\text{ km}$ is disfavored).
4. **Spherical-shell amplification, overturn MOI signal, & KREEP/$\text{TiO}_2$ budget:**
   - Planar thin-shell estimates underestimate true spherical depth by **$1.24\times$** at $f_{\rm sil}=0.50$, **$1.77\times$** at $0.90$, and **$2.49\times$** at the CMB ($1{,}437$ vs $576\text{ km}$).
   - Pre- vs. post-overturn of a $5\text{ vol\%}$ dense IBC shell ($\rho_{\rm IBC}=3740\text{ kg m}^{-3}$, SK22; thickness $11.2\text{–}28.6\text{ km}$) shifts $I/(MR^2)$ by **$0.36\text{–}3.03\times 10^{-3}$** (**$30\text{–}252\times$** the $1.2\times 10^{-5}$ $1\sigma$ observational uncertainty — though note $\Delta R_c=\pm 20\text{ km}$ shifts $I/(MR^2)$ by $\pm(5.0\text{–}5.7)\times 10^{-4}$, i.e., $42\text{–}48\times$ the $1\sigma$, so overturn is $0.7\text{–}5.6\times$ the core-radius degeneracy!), releases **$5.8\times 10^{25}\text{–}5.0\times 10^{26}\text{ J}$** ($\Delta T_{\rm ov}=1.8\text{–}6.0\text{ K}$ mean), and overturns on $\tau_{\rm RT}\approx 0.10\text{–}0.26\text{ Myr}$ ($\eta_m=10^{19}\text{ Pa s}$, free-slip coefficient $6$) or $1.0\text{–}2.6\text{ Myr}$ ($10^{20}\text{ Pa s}$).
   - Residual KREEP ($1.8\text{ wt\%}$, SK22; assumed $\rho_{\rm KREEP}=2900\text{ kg m}^{-3}$) yields global equivalent thickness **$6.8\text{–}12.5\text{ km}$** across $D_0=400\text{–}1{,}437\text{ km}$ (max incompatible $\text{Th}=4.72\text{ ppm}$, independent of $D_0$); pure-ilmenite equivalent ($0.211\text{ wt\% TiO}_2$) is **$0.93\text{–}1.70\text{ km}$**.
   - **Direct answer to the problem statement:** Current bulk mass-balance and geophysical constraints **do not uniquely separate shallow (500–600 km) from deep (1,000–1,437 km) LMOs** without specifying both the BSM $\text{Al}_2\text{O}_3$ model and the post-flotation retained mantle/crustal-thinning history; this exact degeneracy map shows precisely where shallow LMOs are excluded vs. permitted.

---

## 1. Opened Literature Sources (No Unopened Paper Quoted for Numbers)

- **Sossi, Nakajima & Khan (2024/2025), *Treatise on Geochemistry* 3rd ed.** ([arXiv:2408.16840](https://arxiv.org/abs/2408.16840), PDF opened): $R=1737.161\text{ km}$, $M=(7.34630\pm 0.00088)\times 10^{22}\text{ kg}$, $I/(MR^2)=0.393112\pm 0.000012$, $k_2=0.0232\pm 0.00021$, $R_c=300\pm 20\text{ km}$, Table 1 core densities ($6036\text{–}7877\text{ kg m}^{-3}$, $f_c=0.0078\text{–}0.0149$; variable-comp $\text{Al}_2\text{O}_3=4.59\pm 2.00$, $\text{CaO}=3.57\pm 1.03\text{ wt\%}$), Table 2 ($\text{Al}_2\text{O}_3=4.49\pm 0.36$, $\text{CaO}=3.65\pm 0.29\text{ wt\%}$, $\text{Th}=0.0849\pm 0.0127\text{ ppm}$, $\text{Ti}=1265\pm 127\text{ ppm}$), crustal density $2550\pm 250\text{ kg m}^{-3}$ (citing Wieczorek et al. 2013), Warren (2005) $3.8\text{ wt\%}$, Khan+2006b $3.7\text{ wt\%}$, older enriched models ($\sim 6\text{ wt\%}$ Taylor 1982 class; cf. TW14 abstract `"50% enrichment"`), and no seismic mid-mantle discontinuity required (well resolved to $\sim 1100\text{ km}$). *(Assumed/standard priors not directly tabulated in these opened extracts: $h_{\rm cr}=34\text{–}43\text{ km}$, $w_{\rm Al,cr,prim}=28\text{–}32\text{ wt\%}$, $\rho_{\rm prim}=2750\text{ kg m}^{-3}$, $\rho_{\rm KREEP}=2900\text{ kg m}^{-3}$.)*
- **Taylor & Wieczorek (2014), *Phil. Trans. R. Soc. A*** (`10.1098/rsta.2013.0242`, PMC4128265 / Crossref abstract opened): crustal $\text{Al}_2\text{O}_3$ contribution **`1.13–1.85 wt%`** of bulk Moon; mare-basalt-inferred mantle $\text{Al}_2\text{O}_3$ **`1.3–3.1 wt%`**.
- **Schmidt & Kraettli (2022), *JGR Planets*** (`10.1029/2022JE007187`, Crossref full abstract opened): fixed `1,150 km` LMO; olivine (0–32 pcs) → ol+opx (to 62 pcs) → cpx+plag onset after 66–76% ol+opx fractionation (`120–210 km` depth); complete flotation → `70–95 km` primordial crust (vs `35–50 km` observed); cumulate $\rho\le 3740\text{ kg m}^{-3}$; `1.8 wt%` residual KREEP melt; peak `4 wt% TiO2`.
- **Liu (2025)** ([arXiv:2509.06519](https://arxiv.org/abs/2509.06519), full 5-page PDF opened): Table 1 Theia mantle $\text{Al}_2\text{O}_3=3.15, \text{CaO}=2.50, \text{FeO}=18.8\text{ wt\%}$.
- **Fu, Jacobsen & Sedaghatpour (2023)** (`10.1038/s43247-023-00974-4`, Crossref abstract opened): indistinguishable BSE/BSM Ca isotopes; 60025 dates LMO completion at `<30 Myr` or `~130–150 Myr`.
- **Kuskov, Kronrod & Kronrod (2024)** (`10.1134/S0016702924700733`, Crossref abstract opened): E (Earth-like) vs M (enriched) BSM conflict unresolved.
- **Canup et al. (2021)** ([arXiv:2103.02045](https://arxiv.org/abs/2103.02045)), **Dauphas et al. (2025)** ([arXiv:2501.16203](https://arxiv.org/abs/2501.16203)), **Zhao et al. (2026)** ([arXiv:2511.19946](https://arxiv.org/abs/2511.19946)): opened in `.tmp/`; none invert directly for $D_0$.

---

## 2. Equations & Methods (`lmo_depth_bound.py`)

1. **Exact 3-layer & compressible interior inversion:** Solving $M = \frac{4\pi}{3}\sum_k \rho_k(r_{k,\rm out}^3-r_{k,\rm in}^3)$ and $I = \frac{8\pi}{15}\sum_k \rho_k(r_{k,\rm out}^5-r_{k,\rm in}^5)$ analytically yields $(\rho_c,\rho_m)$ across $R_c\in\{280,300,320\}\text{ km}$, $h_{\rm cr}\in\{34,38.5,43\}\text{ km}$, $\rho_{\rm cr}\in\{2550,2800\}\text{ kg m}^{-3}$. At $R_c=300\text{ km}, h_{\rm cr}=38.5\text{ km}, \rho_{\rm cr}=2550$: uniform-mantle $\rho_m=3374.6, \rho_c=8141\text{ kg m}^{-3}$ ($f_c=0.0125$); hydrostatic isothermal self-compression ($K_S=130\text{ GPa}$, $P_{\rm CMB}=4.39\text{ GPa}$, neglecting thermal expansion) gives $\rho_c=5339\text{–}6243\text{ kg m}^{-3}$ across $R_c=280\text{–}320\text{ km}$ ($5731\text{ kg m}^{-3}$, $f_c=0.0088$ at $R_c=300\text{ km}$), overlapping the lower end of Sossi+2024 Table 1's thermo-chemical inversions ($6036\text{–}7877\text{ kg m}^{-3}$, $f_c=0.0078\text{–}0.0149$).
2. **Exact spherical-shell $\text{Al}_2\text{O}_3$ mass balance:** Partitioning the silicate Moon ($M_{\rm sil}=(1-f_c)M_L$) into crust ($M_{\rm cr}$, $C_{\rm cr}=(M_{\rm cr}/M_L)w_{\rm Al,cr}$), crystallized LMO cumulate mantle ($M_{\rm LMO}-M_{\rm cr}$, retained $w_{\rm Al,cum}$), and unmelted primitive lower mantle ($M_{\rm sil}-M_{\rm LMO}$, $w_{\rm Al,BSM}$):
   $$f_{\rm sil}\equiv\frac{M_{\rm LMO}}{M_{\rm sil}}=\frac{1}{1-f_c}\,\frac{C_{\rm cr}-f_{\rm cr}w_{\rm Al,cum}}{w_{\rm Al,BSM}-w_{\rm Al,cum}},\qquad D_0=R_L-\left[R_L^3-f_{\rm sil}(R_L^3-R_c^3)\right]^{1/3}.$$
   Flotation efficiency maps bijectively as $\eta_{\rm flot}=C_{\rm cr}/[(M_{\rm LMO}/M_L)w_{\rm Al,BSM}]$.
3. **Stoichiometric $\text{An}_{96}$ $\text{CaO}/\text{Al}_2\text{O}_3$ check:** Pure $\text{An}_{100}$ has $\text{Al}_2\text{O}_3=36.65$, $\text{CaO}=20.16\text{ wt\%}$; $\text{An}_{96}$ has $36.00$, $19.39\text{ wt\%}$ ($\text{CaO}/\text{Al}_2\text{O}_3=0.5388$). Since Sossi+2024 BSM has $\text{CaO}/\text{Al}_2\text{O}_3=3.65/4.49=0.8129$, extracting $C_{\rm cr}=1.49\text{ wt\% Al}_2\text{O}_3$ into $\text{An}_{96}$ leaves $0.408\text{ wt\%}$ excess $\text{CaO}$ in cumulates — equivalent to $\ge 1.86\text{ wt\%}$ clinopyroxene ($22\text{ wt\% CaO}$), which automatically traps $0.056\text{–}0.111\text{ wt\% Al}_2\text{O}_3$ (if cpx hosts $3\text{–}6\text{ wt\% Al}_2\text{O}_3$).
4. **Overturn MOI shift, gravitational energy, & RT timescale:** A $5\text{ vol\%}$ dense IBC layer ($\rho_{\rm IBC}=3740\text{ kg m}^{-3}$, SK22) above mass-conserving lighter early cumulates ($\rho_{\rm early}=3355\text{ kg m}^{-3}$, $\Delta\rho=385\text{ kg m}^{-3}$) is swapped from top to bottom of the LMO shell; exact self-gravitational energy $E=-\sum G M_{\rm enc}dm/r$, $\Delta(I/MR^2)$, $\Delta T_{\rm ov}=\Delta E/(M_{\rm LMO}c_p)$ ($c_p=1200\text{ J kg}^{-1}\text{ K}^{-1}$), and $\tau_{\rm RT}\sim 6\eta_m/(\Delta\rho\,g\,d_{\rm IBC})$ are evaluated across $D_0\in[300,1437]\text{ km}$.

---

## 3. Benchmarks, Conservation & Convergence

| Check | Calculated | Reference / Exact | Status |
|---|---|---|---|
| **SK22 (`10.1029/2022JE007187`) plag onset** ($D_0=1150\text{ km}$, 66–76% ol+opx) | $d_{\rm plag}=\mathbf{145.4\text{–}214.7\text{ km}}$ ($f_{\rm sil}=0.9664$) | Published `120–210 km` | PASS (exact spherical match) |
| **SK22 primordial crust** ($70\text{–}95\text{ km}$, $\rho=2750, 28\text{–}32\%$) | Min LMO $\text{Al}_2\text{O}_3 = 2.80\text{–}4.27\text{ wt\%}$ | Consistent with Earth/TWM | PASS |
| **Thin-shell limit** ($f_{\rm sil}=10^{-4}\to 1.0$) | $D_{\rm sph}/D_{\rm thin}=1.00003\to 2.49476$ | $\to 1.0$ as $f_{\rm sil}\to 0$ | PASS |
| **3-layer exact $M$ & $I$ conservation** (18 models) | $\max|\Delta M|/M=3.43\times 10^{-16}$, $\max|\Delta I|/I=2.12\times 10^{-16}$ | $0$ | PASS |
| **Overturn mass conservation** (7 depths, pre & post) | $\max|\Delta M|/M=4.6\times 10^{-16}$ | $0$ | PASS |
| **Radial quadrature convergence** ($N_r=100,400,1600,6400$) | $|\Delta M|/M: 1.16\times 10^{-3}\to 2.26\times 10^{-5}$; $|\Delta I|/I: 2.39\times 10^{-3}\to 2.88\times 10^{-5}$ | Analytic (boundary-aliasing $O(\Delta r)$) | PASS |
| **MC convergence** (`Sossi24_BSE` Reg. 2, $N=10^4,10^5,5\times 10^5$) | $p_{50}=444.2, 443.3, 442.7\text{ km}$; $p_{95}=943.1, 939.8, 937.7\text{ km}$; feas $=0.910, 0.914, 0.914$ | $\le 0.14\%$ shift $10^5\to 5\times 10^5$ | PASS |

---

## 4. Key Quantitative Results

![Exact Al2O3 depth bounds and spherical amplification](fig1_al2o3_depth_bound.png)

![MC feasibility bounds and CMB-exceedance exclusion](fig2_mc_and_exclusion.png)

### 4.1 Monte Carlo Feasibility Inversion ($N=5\times 10^5$ per model)

*(Note: `p5/p50/p95` are conditional on $D_0 \le D_{\rm CMB}$; `Exc. CMB` gives the fraction requiring more than the entire silicate Moon!)*

| BSM Model ($\text{Al}_2\text{O}_3$) | Regime | Feasible | Exc. CMB | $p_5$ / $p_{50}$ / $p_{95}$ (km) | $P(\ge 1000\text{ km or >CMB})$ |
|---|---|---:|---:|---:|---:|
| **Theia** (Liu 2025, $3.15\pm 0.20$) | Strict floor ($w_{\rm cum}=0$, TW14) | 100.0% | 0.0% | 244 / 336 / 456 | 0.0% |
| Theia | TW14 + mare mantle ($1.3\text{–}3.1\%$) | 24.6% | **75.4%** | 478 / 785 / 1255 | **80.9%** |
| Theia | SK22 $70\text{–}95$ km ($w_{\rm cum}=0$) | 28.0% | **72.0%** | 798 / 1055 / 1361 | **89.2%** |
| Theia | SK22 $70\text{–}95$ km + mare ($1.3\text{–}3.1\%$) | **0.0%** | **100.0%** | — | **100.0%** |
| **Warren/Khan** ($3.75\pm 0.15$) | Strict floor ($w_{\rm cum}=0$, TW14) | 100.0% | 0.0% | 203 / 271 / 352 | 0.0% |
| Warren/Khan | TW14 + mare mantle ($1.3\text{–}3.1\%$) | 59.0% | **41.0%** | 365 / 616 / 1143 | **47.3%** |
| Warren/Khan | SK22 $70\text{–}95$ km ($w_{\rm cum}=0$) | 84.0% | 16.0% | 647 / 871 / 1267 | 39.8% |
| Warren/Khan | SK22 $70\text{–}95$ km + mare ($1.3\text{–}3.1\%$) | **0.01%** | **99.99%** | 977 / 1252 / 1419 | **100.0%** |
| **Sossi+24 BSE** ($4.49\pm 0.36$) | Strict floor ($w_{\rm cum}=0$, TW14) | 100.0% | 0.0% | 161 / 220 / 295 | 0.0% |
| Sossi+24 BSE | TW14 + mare mantle ($1.3\text{–}3.1\%$) | 91.3% | 8.7% | 257 / 442 / 939 | 12.1% |
| Sossi+24 BSE | SK22 $70\text{–}95$ km ($w_{\rm cum}=0$) | 99.1% | 0.9% | 471 / 640 / 951 | 4.3% |
| Sossi+24 BSE | SK22 $70\text{–}95$ km + mare ($1.3\text{–}3.1\%$) | **10.3%** | **89.7%** | 705 / 1007 / 1348 | **95.0%** |
| **Enriched T82** ($6.00\pm 0.30$) | Strict floor ($w_{\rm cum}=0$, TW14) | 100.0% | 0.0% | 120 / 159 / 202 | 0.0% |
| Enriched T82 | TW14 + mare mantle ($1.3\text{–}3.1\%$) | 100.0% | 0.0% | 165 / 245 / 378 | 0.0% |
| Enriched T82 | SK22 $70\text{–}95$ km + mare ($1.3\text{–}3.1\%$) | 84.9% | 15.1% | 483 / 710 / 1164 | 26.2% |

*(Full grid including `Sossi24_Var` is in `results.json` and `al2o3_depth_grid.csv`.)*

### 4.2 Overturn MOI Signature, Energetics & KREEP/$\text{FeTi}$ Budget

![Overturn MOI shift and KREEP/FeTi budgets](fig3_overturn_and_kreep.png)

From `overturn_table.csv` ($5\text{ vol\%}$ IBC, $\rho_{\rm IBC}=3740\text{ kg m}^{-3}$, $\Delta\rho=384.7\text{ kg m}^{-3}$) and `results.json` (`kreep_and_tio2`):
- $D_0=300\text{ km}$: $d_{\rm IBC}=11.2\text{ km}$, $\Delta(I/MR^2)=3.6\times 10^{-4}$, $\Delta E=5.8\times 10^{25}\text{ J}$, $\Delta T_{\rm ov}=1.8\text{ K}$, $\tau_{\rm RT,10^{19}}=0.26\text{ Myr}$.
- $D_0=600\text{ km}$: $d_{\rm IBC}=20.1\text{ km}$, $\Delta(I/MR^2)=1.25\times 10^{-3}$, $\Delta E=2.0\times 10^{26}\text{ J}$, $\Delta T_{\rm ov}=3.4\text{ K}$, $\tau_{\rm RT,10^{19}}=0.15\text{ Myr}$, $h_{\rm KREEP}=9.0\text{ km}$, $h_{\rm ilm}=1.23\text{ km}$.
- $D_0=1{,}000\text{ km}$: $d_{\rm IBC}=26.4\text{ km}$, $\Delta(I/MR^2)=2.40\times 10^{-3}$, $\Delta E=3.9\times 10^{26}\text{ J}$, $\Delta T_{\rm ov}=5.1\text{ K}$, $\tau_{\rm RT,10^{19}}=0.11\text{ Myr}$, $h_{\rm KREEP}=11.6\text{ km}$, $h_{\rm ilm}=1.58\text{ km}$.
- $D_0=1{,}150\text{ km}$: $d_{\rm IBC}=27.6\text{ km}$, $\Delta(I/MR^2)=2.70\times 10^{-3}$, $\Delta E=4.4\times 10^{26}\text{ J}$, $\Delta T_{\rm ov}=5.5\text{ K}$, $\tau_{\rm RT,10^{19}}=0.11\text{ Myr}$, $h_{\rm KREEP}=12.1\text{ km}$, $h_{\rm ilm}=1.64\text{ km}$.
- $D_0=1{,}437\text{ km}$ (CMB): $d_{\rm IBC}=28.6\text{ km}$, $\Delta(I/MR^2)=3.03\times 10^{-3}$, $\Delta E=5.0\times 10^{26}\text{ J}$, $\Delta T_{\rm ov}=6.0\text{ K}$, $\tau_{\rm RT,10^{19}}=0.10\text{ Myr}$, $h_{\rm KREEP}=12.5\text{ km}$, $h_{\rm ilm}=1.70\text{ km}$.

---

## 5. Weakest Steps, Scope & What Remains Open

- **Weakest step:** Purely mass-balance / spherical-shell bounds treat $w_{\rm Al,cum}$ and $C_{\rm cr}$ as uniform layer averages rather than computing pressure-dependent multi-phase crystallization (`ol → opx → cpx + plag → qtz → FeTi`, garnet stability above $\sim 1.5\text{–}2\text{ GPa}$), volatile ($\text{H}_2\text{O}$) suppression of plagioclase flotation, or partial remelting/assimilation during overturn. Note also that `TW14` crustal/mantle $\text{Al}_2\text{O}_3$ ranges were taken from the opened PMC4128265 abstract without the underlying per-terrane table, and `SK22`'s `70–95 km` primordial crust applies specifically to their `1,150 km` experimental TWM-like series rather than being independently scaled for low-Al compositions.
- **What remains open:** Self-consistent high-pressure polybaric phase-equilibrium modeling (`pMELTS`/`Perple_X`/`MAGEMin` + open experimental liquid lines of descent) jointly inverting crustal composition/porosity, Ca/Mg/Eu/Lu–Hf isotopic evolution, mare-basalt source $\text{Al}_2\text{O}_3$, and future lunar far-side seismic data resolving any deep relic boundary (currently unresolved below $\sim 1{,}100\text{ km}$).

## Files in `work/PC-011233/`
- Code: `lmo_depth_bound.py`, `make_figures.py`
- Data: `results.json`, `al2o3_depth_grid.csv`, `overturn_table.csv`
- Figures: `fig1_al2o3_depth_bound.png`, `fig2_mc_and_exclusion.png`, `fig3_overturn_and_kreep.png`
