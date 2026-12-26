# PC-013877: Spectroscopic Identifiability and AT2017gfo Upper Limits for `Th III` Against the 2026 Calibrated Lanthanide Line List

## 1. Exact Scoped Answer and Scope Boundaries

**Strict scope:** This study evaluates whether **thorium (`Th III`, $Z=90$)**—plus **`Ac III` ($Z=89$)** and **`Ra II` ($Z=88$)** as controls—can be uniquely identified from absorption features in early-time (1.5–4.9 d) kilonova photospheric spectra (0.3–5.0 $\mu$m), using the **GSI March 2026 experimentally calibrated lanthanide database** (`zenodo.19335084`, Flörs et al. 2025/2026), **Domoto et al. (2024/2025) Table 2** empirical NIR `Th III` $\log gf$ values, **NIST ASD** atomic data, **Deprince et al. (2025)** HFR opacity tables for $Z=91\text{--}103$ continuum blanketing, and the **ENGRAVE v1.0 / ERDA** `AT2017gfo` VLT/X-Shooter and HST spectra.

**What we do *not* claim:** We make **no spectroscopic line-identification claim for `Pa` ($Z=91$), `U` ($Z=92$), or trans-uranium actinides ($Z=93\text{--}103$)**. Public experimental/calibrated energy levels exist in NIST ASD only for `Ra I–II`, `Ac II–III`, and `Th I–III` (whereas `Th IV`, `Pa I–III`, and `U I–IV` have only ground/2 levels in NIST ASD, the SCASA database DNS failed to resolve, and Deprince et al. 2025 line lists are uncalibrated). For `Th II`, NIST ASD provides 409 NIR line positions ($1\text{--}5\,\mu$m, $E_{\rm lo}<2\,\text{eV}$) but zero $A_{ki}/\log gf$ values. For lanthanides, the downloaded GSI March 2026 release (`zenodo.19335084`) contains **27** calibrated ions (`La–Yb II–III` **excluding `Pm III`**, which is absent; `Lu II/III`, $Z=71$, lies outside the GSI $Z=57\text{--}70$ range).

**Headline findings:**
1. **Single-feature (`1.5–2.2 µm`) vs. multi-line (`1.0–5.0 µm` JWST) identifiability of `Th III`:**
   - In the isolated `1.5–2.2 µm` window highlighted by Domoto et al. (2024), **5 calibrated lanthanide ions reach cosine similarity $\ge +0.79$ with `Th III`** when $(T, v_{\rm ph})$ float: `Dy II` ($+0.881$), `Gd III` ($+0.876$), `La III` ($+0.818$), **`Ce III` ($+0.796$, dip $=0.28$ at $T=5000\,\text{K}, v=0.08c$)**, and `Pr II` ($+0.795$). In addition, at $T=4000\,\text{K}$, newly calibrated **`Ce II` (dip $0.264$) and `Nd II` (dip $0.194$)** dominate `1.5–2.2 µm` while `Th III` collapses.
   - Under an adversarial Generalized Likelihood Ratio Test (GLRT; $H_1$: 27 GSI ions + `Th III` vs. $H_0$: 27 GSI ions with floating $T, v_{\rm ph}, X_{\rm lan}$, **8 individually free lanthanide abundances `La, Ce, Pr, Nd, Sm, Gd, Dy, Yb`**, degree-2 continuum, and non-thermal ionization $\eta_{\rm nt}$ at S/N = 50 per 50–100 Å bin, $X_{\rm lan}=5.8\times 10^{-4}, X_{\rm Th}=10^{-5}$), `Th III` significance in `1.5–2.2 µm` drops from $15.0\text{--}16.3\sigma$ (solar-ratio float) to **$9.0\text{--}13.9\sigma$** (and as low as **$6.7\sigma$** at $T=5000\,\text{K}$ in an earlier multi-modal optimizer pass that reached $T_0=4316\,\text{K}, v_0=0.06c$).
   - Expanding to **`1.0–5.0 µm` (JWST NIRSpec)** breaks the `Ce III`, `La III`, `Gd III`, and `Pr II` degeneracies (`cos`: $+0.081, -0.180, +0.065, +0.011$), maintaining **$48.9\text{--}54.0\sigma$** adversarial GLRT significance for $X_{\rm Th}=10^{-5}$—and **$30.1\text{--}39.6\sigma$ even when `1.5–2.2 µm` is completely masked out**—driven by `Th III`'s multi-line pattern (`10261, 10533, 21102, 20993, 24475, 40587 Å`). Under $3\times$ $\log gf$ scatter ($N_{\rm MC}=1000$, **fixed baseline, `n_p=16`**—not directly comparable to the adversarial GLRT $30.1\text{--}39.6\sigma$), JWST excluding `1.5–2.2 µm` spans $91.4\sigma$ ($16\text{--}84\%: 70.9\text{--}119.2\sigma$).
   - **False-positive caveat:** If rigid *solar* lanthanide ratios are assumed when fitting a truly `Th`-free spectrum with extreme element enhancements, `Gd-rich 10×` ($6000\,\text{K}$) and `Dy-rich 30×/10×` ($4000/4500\,\text{K}$) trigger spurious `Th III` signals of $42.0\sigma$, $30.1\sigma$, and $12.6\sigma$ in `1.0–5.0 µm` (though with catastrophically poor $\chi^2_0 = 471\text{--}6086$). Freeing individual lanthanides is mandatory before claiming `Th III`.
   - **Uncalibrated-lanthanide caveat (`Nd III` in `18000–18100 Å`):** Median GSI non-`xmatch` 100-Å-binned expansion optical depth in `1.5–2.2 µm` at $7000\,\text{K}$ is $\tau_{\rm exp,100\text{Å}}=0.015\text{--}0.028$. One 100 Å bin (`18000–18100 Å`) contains 3 semi-calibrated/uncalibrated **`Nd III`** transitions summing to a **100-Å-binned Eastman–Pinto expansion depth $\tau_{\rm exp,100\text{Å}}=0.641$** (amplified by $\Delta v\,\lambda/\Delta\lambda=30.7\times$); the **local Sobolev optical depth per line is only $\max\tau_{\rm sob}=0.0204$** ($\sim 2\%$ dip per isolated line). On an apples-to-apples basis at $7000\,\text{K}$, `Th III 21101.5 Å` has $\tau_{\rm sob}=0.479$ (100-Å-equivalent $\tau_{\rm exp}\approx 13.7$, **$21\times$ larger** than the `Nd III` bin, with $\sum\tau_{\rm sob}=1.542$ in `1.5–2.2 µm`).
2. **Non-thermal ionization has a two-sided effect on `Th III` (ion-independent toy model):** Motivated by Brethauer et al. (2025/2026), sweeping an **ion-independent** additive quasi-NLTE rate floor $n_{j+1}/n_j = (n_{j+1}/n_j)_{\rm LTE} + \eta_{\rm nt}$ (applied uniformly to every ion and the bulk $n_e$ background, so $n_e$ at $4000\,\text{K}$ shifts $7.08\times 10^7\to 1.85\times 10^8\,\text{cm}^{-3}$) **rescues** `Th III` at cool temperatures ($3500\text{--}4000\,\text{K}$: $\max|\Delta F_{\rm Th}|/F_c$ rises from $0.000\text{--}0.007$ to **$0.146\text{--}0.150$** at $\eta_{\rm nt}=1.0$, pushing $x_{\rm Th\,III}$ from $0.00\text{--}0.02$ to $0.33$), but **suppresses** `Th III` at warm early epochs ($5000\text{--}7000\,\text{K}$: drops from $0.264\text{--}0.299$ to **$0.099\text{--}0.116$** at $\eta_{\rm nt}=3.0$). Crucially, in this ion-independent parameterization, the suppression at $\eta_{\rm nt}=3.0$ is **not** driven by Th's lower III$\to$IV ionization energy ($18.32\,\text{eV}$ vs. Ce $20.20\,\text{eV}$, Nd $22.09\,\text{eV}$): **`Th III`, `Ce III`, and `Nd III` all saturate identically at $1/(1+\eta_{\rm nt})=0.250$** ($5000\,\text{K}: 0.244/0.247/0.248$; $6000\,\text{K}: 0.250/0.250/0.250$; $7000\,\text{K}: 0.245/0.250/0.250$; $3500\text{--}4000\,\text{K}: 0.231$). True IE-dependent non-thermal photoionization/recombination rates are required to test differential Th-vs-Ce III$\to$IV depletion.
3. **`Ac III` and `Ra II` controls are overwhelmed:** In the L-model at $T=5500/4000\,\text{K}$, `Ac III` ($0.30\text{--}0.55\,\mu$m) and `Ra II` ($0.35\text{--}1.10\,\mu$m) have isolated dips of $0.304$ and $0.589$, which collapse to **$0.030$** and **$0.012$** once embedded in the 27 calibrated lanthanide ions.
4. **Quantitative `AT2017gfo` upper limits (no `Th III` detection):**
   - Importantly, the ENGRAVE/Tanvir et al. (2017) **HST WFC3 spectra terminate at `1.63 µm` (+4.9 d) and `1.66 µm` (+9.4 d)**, so HST does **not** cover the `1.8 µm` telluric gap.
   - Using telluric-masked (`T_tell >= 0.7`) VLT/X-Shooter spectra binned to 50 Å with unsmoothed pixel MAD errors and variance inflation ($\chi^2_\nu=1$), full-band (`1.0–2.24 µm`) fits at `+2.42 d` ($\chi^2_\nu=12.7, v=0.111c$) and `+3.41 d` ($\chi^2_\nu=62.3, v=0.067c$) show no significant `Th III` preference ($1.26\sigma$ and $1.72\sigma$), yielding **95% CL upper limits** $X_{\rm Th}<3.14\times 10^{-5}$ ($X_{\rm Th\,III}<7.74\times 10^{-6}$, $X_{\rm Th}/X_{\rm lan}<0.014$) at `+2.42 d`, and $X_{\rm Th}<1.01\times 10^{-5}$ ($X_{\rm Th\,III}<1.14\times 10^{-6}$, $X_{\rm Th}/X_{\rm lan}<0.016$) at `+3.41 d`.
   - At `+1.43 d`, restricting to `H+K` (`1.45–2.24 µm`, $T=5500\,\text{K}$) or `K`-band alone (`1.96–2.24 µm`) drops $\chi^2_\nu$ from $64.8\to 13.8\to 6.2$, recovers realistic $v_{\rm ph}=0.09\text{--}0.12c$, eliminates the spurious J-band residual preference ($7.57\sigma\to 1.09\text{--}1.31\sigma$), and gives **$X_{\rm Th}<1.08\times 10^{-5}$ ($X_{\rm Th\,III}<1.05\times 10^{-5}$)** in `H+K` and **$X_{\rm Th}<1.25\times 10^{-5}$** in `K`. Propagating Domoto+2024's $3\times$ $\log gf$ scatter at `+1.43 d` ($T=5500\,\text{K}$) with fixed $H_0$ nuisance parameters (`n_p=12`, $N_{\rm MC}=200$) on the **full `1.0–2.24 µm` band** (J-band contaminated, nominal $5.07\times 10^{-5}$) yields median $\text{UL}_{95}(X_{\rm Th})=2.28\times 10^{-5}$ ($68\%: [9.86\times 10^{-6}, 6.37\times 10^{-5}]$; $90\%: [3.28\times 10^{-6}, 2.26\times 10^{-4}]$); an independent `N=100` fixed-$H_0$ check on the clean **`H+K` (`1.45–2.24 µm`)** band gives median $\text{UL}_{95}(X_{\rm Th})=3.11\times 10^{-6}$ ($68\%: [1.09\times 10^{-6}, 6.65\times 10^{-6}]$, $p_{95}=1.10\times 10^{-5}$).

---

## 2. Data Provenance and Verification

All compact datasets and SHA256 hashes are archived in [provenance.json](file://data/provenance.json) and [gsi_manifest.json](file://data/gsi_manifest.json). Total submission size is ~13 MB; `run_all.sh` runs **100% offline**. (Note: `zenodo.org` began returning an anti-bot HTTP 403 gate after the GSI and Deprince archives were already downloaded; no further Zenodo requests were made and the raw 873.46 MB GSI zip was deleted after verified extraction.)

| Dataset | Source / DOI | Verified Audit |
|---|---|---|
| GSI calibrated lanthanides | Flörs et al. (2025/2026), `arXiv:2507.07785`, `zenodo.19335084`, `10.1103/jxqw-7ynk` | **27 ions** (`La–Yb II–III`, **`Pm III` absent**, `Lu` outside range); **28,539,678** E1 transitions; **66,722** both-`xmatch` (**58,689** in `2000–60000 Å`); `WV_Transition` verified vacuum Å ($10^8/E_{\rm trans}=\lambda_{\rm vac}$). Raw zip SHA256 `683ec5dd...74b3dc`. |
| `Th III` NIR lines | Domoto et al. (2024/2025), `arXiv:2411.16998v1`, Table 2 | **88/88** lines parsed & matched to NIST `Th_III_lines.tsv`: max $|\lambda_{\rm Ritz}-\lambda_{\rm vac}|=0.1004\,\text{Å}$, max $|\lambda_{\rm air}^{\rm Morton}-\lambda_{\rm air}^{\rm tab}|=0.1000\,\text{Å}$, Boltzmann check at $T_{\rm cal}=6000\,\text{K}$ gives $\log_{10}(b\,\text{const})=12.8232$, **std $=0.0004$ dex, max $|\Delta|=0.0010$ dex**. |
| NIST ASD levels, lines, IEs | `physics.nist.gov/cgi-bin/ASD/` | Levels: `Th I` (768), `Th II` (494), `Th III` (175), `Th IV` (1), `Ac II` (83), `Ac III` (7), `Ra I` (81), `Ra II` (29), `La III` (41), `Ce III` (214), `Gd III` (25). Lines w/ $A_{ki}$: `Ac III` (10), `Ra II` (6). `Th II` NIR ($1\text{--}5\,\mu$m, $E_{\rm lo}<2\,\text{eV}$): 409 positions (0 with $A_{ki}$). IEs verified: Ce II/III $10.956/20.197$, Th II/III $12.100/18.320$, La II $11.185$, Gd II $12.076$, Ac II/III $11.750/17.436$, Ra II/III $10.147/31.0\,\text{eV}$. |
| Mons/Brussels HFR opacities v1 | Deprince et al. (2025), `A&A` 696, A32, `zenodo.14017953` | Compact `exp-opacity-table.tar` for `Ra`, `Ac–Lr`, and ref lanthanides (`La, Ce, Nd, Gd, Sm, Yb`). Units verified: Å and $\text{cm}^2/\text{g}$ (`table_planck_opacity.txt` `Z=90` at 1 d, $10^{-14}\,\text{g cm}^{-3}$, 5000 K $=27.8\,\text{cm}^2/\text{g}$ vs $46.1\,\text{cm}^2/\text{g}$ Planck integral of the binned expansion opacity). |
| `AT2017gfo` spectra | ENGRAVE v1.0 / ERDA `df1fMhon6Z` (Pian+2017; Smartt+2017; Tanvir+2017) | Dereddened rest-frame (ENGRAVE uses $z=0.009787$ vs. NED $0.009727$, $\Delta\lambda\approx 1\,\text{Å}$, negligible vs. $50\,\text{Å}$ bin) X-Shooter `+1.43, +2.42, +3.41, +4.40 d` binned to 50 Å with unsmoothed NIR MAD errors and `T_tell = f_ntc/f_tc` mask. HST `+4.9 d` covers **`8923–16327 Å`** (no error column; 2nd-diff MAD $=1.12\times 10^{-18}$); `+9.4 d` covers `11089–16601 Å`. |

**`Gd III` cross-check vs. Rahmouni et al. (2024):** GSI 2026 contains `Gd III 14336.79 Å` ($E_{\rm lo}=0.295\,\text{eV}$) with $\log gf=-1.354$ (vs. VALD empirical $-1.521$, $+0.167$ dex) and `17479.49 Å` with $-1.617$ (vs. VALD $-1.791$, $+0.174$ dex). Both variants are tested in Stage 3.

---

## 3. Physical Model, Validation, and Convergence

### 3.1 Equations ([physics.py](file://code/physics.py))
- **Sobolev optical depth (CGS, $\lambda$ in Å):**
  $$\tau_{{\rm sob}, l} = \frac{\pi e^2}{m_e c}\times 10^{-8}\, t_{\rm s}\, \lambda_{\rm\AA}\, (g_l f_l)\, \frac{n_{i,j}}{Z_{i,j}(T)}\, e^{-E_l/(k_B T)}\left(1 - e^{-hc/(\lambda k_B T)}\right),$$
  with $\frac{\pi e^2}{m_e c}\times 10^{-8} = 2.6540088\times 10^{-10}\,\text{cm}^3\,\text{s}^{-1}\,\text{Å}^{-1}$. (We note Rahmouni et al. 2024 Eq. 1 prints $m_e c^2$ in the denominator, which is dimensionally off by $c$; Domoto et al. 2024 Eq. 2 has the exact $m_e c$.) Stimulated emission reduces `Ce III`/`Th III` optical depths at $7000\,\text{K}$ in `1.5–2.2 µm` by ~25–35% ($\sum\tau_{\rm Th\,III}: 2.388\to 1.542$).
- **Saha-Boltzmann LTE & quasi-NLTE shift:** Solves charge neutrality $n_e = \sum_i n_i\sum_j j\,x_{i,j}$ by bisection with exact GSI/NIST partition functions $Z_{i,j}(T)$ (note: NIST ASD `Th IV` lists only the ground level $5f\,^2F^\circ_{5/2}, g=6$, omitting $5f\,^2F^\circ_{7/2}$ at $4325.5\,\text{cm}^{-1}, g=8$; including it shifts $x_{\rm Th\,III}$ by $\le 0.0003$ at $T\le 6000\,\text{K}$, $0.8990\to 0.8518$ [$-5.2\%$] at $7000\,\text{K}$, and $0.1578\to 0.1041$ at $8000\,\text{K}$ in LTE) and a bulk light $r$-process background ($\bar{A}_{\rm bulk}=85$, $\chi_{1,2,3}=6.8,13.5,24.0\,\text{eV}$; sensitivity to $\bar{A}_{\rm bulk}=130$ at $5000\,\text{K}$ shifts $x_{\rm Th\,III}$ from $0.941$ to $0.967$). Non-thermal ionization adds an **ion-independent** floor $n_{j+1}/n_j = (n_{j+1}/n_j)_{\rm LTE} + \eta_{\rm nt}$ ($\eta_{\rm nt}=0$ is pure LTE), which drives all III-stage ions toward $1/(1+\eta_{\rm nt})$ at large $\eta_{\rm nt}$.
- **Exact 1D multi-line overlapping Sobolev P-Cygni transfer:** Ray-by-ray formal integral on impact-parameter area-weighted midpoint grids (`p < v_ph` core, `v_ph <= p < v_max` limb), sorting resonant lines strictly back-to-front by $z_l = 1 - \lambda_{\rm obs}/\lambda_l$ (ascending $\lambda_l \Rightarrow$ ascending $z_l$), with dilution source function $S_l = (1-\epsilon_{\rm th})W(r) + \epsilon_{\rm th}$ ($\epsilon_{\rm th}=0$ pure scattering default; $\epsilon_{\rm th}=0.2, 0.5$ tested in Stage 4). Also implemented in a multi-zone radial shell integrator (`n_z = 1..32`).
- **Solar $r$-process lanthanide weights & actual `sum(X_lan)` note:** Normalized from approximate solar $r$-process residuals (`SOLAR_R_LAN_NUMBER_REL` gives raw $X_{\rm Ce}/X_{\rm lan}=0.2004$, i.e. $X_{\rm Ce}=1.162\times 10^{-4}$ before override—$2.77\times$ Domoto Table 1's $4.2\times 10^{-5}$). Overriding `X_L[58] = 4.2e-5` to match Domoto+2024 Table 1 leaves **actual `sum(X_lan) = 5.058e-4` (`-12.8%` vs. the nominal `5.8e-4` label stored in JSON summaries)**; uniform lanthanide weights (which sum to exactly `5.8e-4`) are also tested in Stage 3.

### 3.2 Benchmark & Convergence Tables ([stage1_benchmarks.json](file://results/stage1_benchmarks.json), [stage2_identifiability.json](file://results/stage2_identifiability.json))

**Exact 1D Ray-Integral vs. Independent Monte Carlo P-Cygni** ($\lambda_0=18000\,\text{Å}$, $v_{\rm ph}=0.13c$, $v_{\max}=0.30c$, $\tau\propto r^{-3}$, $1.5\times 10^6$ photons, Poisson noise $\sim 0.0082$/bin):

| $\tau_0$ | RMS diff | Max $|\Delta|$ | Min $F$ (Ray / MC) | Max $F$ (Ray / MC) |
|---:|---:|---:|---:|---:|
| 0.5 | 0.0085 | 0.0200 | 0.840 / 0.827 | 1.087 / 1.092 |
| 2.0 | 0.0081 | 0.0198 | 0.575 / 0.570 | 1.246 / 1.257 |
| 10.0 | 0.0085 | 0.0240 | 0.295 / 0.288 | 1.447 / 1.446 |

**Ray/line-cutoff convergence** (full 27 GSI + `Th III`, $T=6000\,\text{K}, v_{\rm ph}=0.13c$, ref: $n_p=192, \tau_{\min}=10^{-5}$):

| $n_p$ | $\tau_{\min}$ | Active lines | RMS vs. ref | Max $|\Delta|$ vs. ref |
|---:|---:|---:|---:|---:|
| 16 | $10^{-2}$ | 157 | $5.28\times 10^{-3}$ | $1.86\times 10^{-2}$ |
| 24 | $10^{-3}$ | 376 | $1.46\times 10^{-3}$ | $6.33\times 10^{-3}$ |
| 48 | $10^{-4}$ | 678 | $7.47\times 10^{-4}$ | $3.90\times 10^{-3}$ |
| 96 | $10^{-4}$ | 678 | $4.31\times 10^{-4}$ | $2.69\times 10^{-3}$ |
| 96 | $10^{-5}$ | 1478 | $4.26\times 10^{-4}$ | $2.79\times 10^{-3}$ |

**Multi-zone radial convergence** ($M_{\rm ej}=0.03\,M_\odot$, $\rho\propto r^{-3}$ giving $\rho(0.13c, 1.5\,\text{d})=2.056\times 10^{-14}\,\text{g cm}^{-3}$, $T(v)=7200\,(v/0.11)^{-0.638}\,\text{K}$): `n_zones=1`: $\max|\Delta F_{\rm Th}|=0.3807$ (`@18700 Å`), $F(18000)=0.6966$; `4`: `0.4359` (`@21550 Å`), `0.5292`; `8`: `0.4324`, `0.5068`; `16`: `0.4322` (`@21500 Å`), `0.5008`; `32`: **`0.4295` (`@21500 Å`), `0.4999`**. Notice the cooler outer `Th III` + `Ce II`/`Nd II` absorption shifts the peak differential `Th III` feature from `18700 Å` to **`21500 Å`** (K-band window).

**$3\times$ $\log gf$ Monte Carlo convergence** ($T=6000\,\text{K}, X_{\rm Th}=10^{-5}$, S/N=50/bin, fixed baseline):
- $N_{\rm MC}=100$: `1.8 µm` $=33.6\,[23.9,49.0]\sigma$; `JWST` $=167.9\,[130.2,237.4]\sigma$
- $N_{\rm MC}=250$: `1.8 µm` $=32.4\,[23.9,46.0]\sigma$; `JWST` $=165.8\,[125.4,232.7]\sigma$
- $N_{\rm MC}=500$: `1.8 µm` $=33.0\,[23.2,46.8]\sigma$; `JWST` $=161.4\,[123.1,227.6]\sigma$
- $N_{\rm MC}=1000$: `1.8 µm` $=33.0\,[22.9,46.0]\sigma$; `JWST` $=161.1\,[119.7,224.1]\sigma$; `JWST excl. 1.8 µm` $=91.4\,[70.9,119.2]\sigma$. Dip-wavelength 5–95% range: **`[17700, 21202] Å`** (median `18400 Å`).

**Benchmark vs. Domoto+2024:** With `La III + Ce III` only ($t=1.5\,\text{d}, \rho=10^{-14}, X_{\rm Th}=10^{-5}$), `Th III` produces $\max|\Delta F_{\rm Th}|=0.280$ at `18350 Å` ($7000\,\text{K}, v=0.13c$) and $0.393$ at `18750 Å` ($5000\,\text{K}, v=0.11c$), collapsing to $0.016$ at $4000\,\text{K}$ (because `Th II` dominates: $x_{\rm Th\,III}=0.016$ vs. $x_{\rm Ce\,III}=0.070$; note Domoto+2024 Sec. II.3 quoted $x_{\rm Ce\,III}\sim 0.30$ at $4000\,\text{K}$ depending on bulk $n_e$). Adding **all 27 GSI calibrated ions** barely alters `1.5–2.2 µm` at $5000\text{--}7000\,\text{K}$ ($\max|\Delta F_{\rm Th}|=0.264\text{--}0.360$, $|\text{GSI27}-\text{LaCe}|=0.069\text{--}0.084$), but **dramatically alters $4000\,\text{K}$** ($|\text{GSI27}-\text{LaCe}|=0.622$ due to `Ce II` dip $0.264$, `Nd II` dip $0.194$ at $v=0.13c$ [$0.161$ at $v=0.08c$ in the confusion-matrix scan], `Pr II` dip $0.029$).

---

## 4. Identifiability, Confusion Matrix, and Non-Thermal Effects

![Domoto vs 27 GSI Calibrated Lanthanides](figures/fig1_domoto_vs_gsi27.png)

### 4.1 Single-Ion Confusion Matrix and Adversarial GLRT
![Confusion Matrix and Adversarial GLRT](figures/fig2_confusion_and_glrt.png)

| Injection ($X_{\rm lan}, X_{\rm Th}$, S/N=50/bin) | `1.5–2.2 µm` (sol / free) | `JHK` no tell. (sol / free) | `JWST 1–5 µm` (sol / free) | `JWST excl. 1.8 µm` (sol / free) |
|---|---:|---:|---:|---:|
| $T=6000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $16.3 / 13.7\sigma$ | $27.9 / 25.3\sigma$ | $83.0 / 53.5\sigma$ | $44.8 / 35.0\sigma$ |
| $T=6000\,\text{K}, 5.8\times 10^{-4}, 3\times 10^{-5}$ | $24.0 / 16.2\sigma$ | $69.0 / 61.5\sigma$ | $157.7 / 118.5\sigma$ | $94.6 / 91.5\sigma$ |
| $T=7000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $15.0 / 9.0\sigma$ | $24.3 / 21.8\sigma$ | $85.2 / 48.9\sigma$ | $36.0 / 30.1\sigma$ |
| $T=5000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $16.0 / 13.9\sigma$* | $29.1 / 26.3\sigma$ | $79.6 / 54.0\sigma$ | $51.1 / 39.0\sigma$ |
| $T=6000\,\text{K}, 1.9\times 10^{-4}, 10^{-5}$ | $19.6 / 12.5\sigma$ | $43.5 / 40.2\sigma$ | $94.5 / 91.9\sigma$ | $41.5 / 39.6\sigma$ |
| $T=6000\,\text{K}, 1.7\times 10^{-3}, 3\times 10^{-5}$ | $22.2 / 19.2\sigma$ | $39.4 / 28.4\sigma$ | $137.9 / 94.8\sigma$ | $92.0 / 87.8\sigma$ |

*\*Multi-modal caveat:* An earlier optimization pass (`task-144`, `maxiter=260`) located a deeper null minimum at $T_0=4316\,\text{K}, v_0=0.06c$ for $T=5000\,\text{K}$ in `1.5–2.2 µm` giving **$6.7\sigma$** (vs. $13.9\sigma$ here at $T_0=4454\,\text{K}, v_0=0.09c$). The global-minimum null $\chi^2$ is therefore $\le$ the reported values above; `1.5–2.2 µm` alone is vulnerable to cool `Ce II + Nd II + Pr II` mimicry.

**False-positive test (true $X_{\rm Th}=0$, fitted by solar-ratio lanthanides + `Th III`, S/N=50/bin):** `Ce 5×`, `La 5×`, `Nd 10×`, `Ce+Nd 5×`, `Pr 10×`, and pure solar L (`4000/6000 K`) give $0.0\text{--}1.1\sigma$ false `Th III`. However, **`Gd 10×` ($6000\,\text{K}$)** triggers **$42.0\sigma$** ($\chi^2_0=6086$), **`Dy 30×` ($4000\,\text{K}$)** triggers **$30.1\sigma$** ($\chi^2_0=3655$), and **`Dy 10×` ($4500\,\text{K}$)** triggers **$12.6\sigma$** ($\chi^2_0=471$; JHK $2.3\sigma$).

**Minimum $5\sigma$ detectable $X_{\rm Th}$ (fixed-template floor, S/N=50/bin; inflate by $\sim 1.3\text{--}2.2\times$ for free lanthanides):** Across $T=4500\text{--}7000\,\text{K}$ and $X_{\rm lan}=2\times 10^{-4}\text{--}10^{-2}$, `JWST 1–5 µm` reaches $X_{\rm Th}^{\min}=3.3\times 10^{-7}\text{--}2.7\times 10^{-6}$ ($X_{\rm Th}/X_{\rm lan}=10^{-4}\text{--}3.5\times 10^{-3}$), vs. $1.2\times 10^{-6}\text{--}3.1\times 10^{-5}$ in `1.5–2.2 µm` alone.

### 4.2 Non-Thermal Ionization Shift and Atomic-Data Uncertainties
![Non-thermal Ionization and 3x log gf Uncertainty](figures/fig3_nonthermal_and_loggf.png)

- **Correlated $T_{\rm cal}$ shift in Domoto+2024 Eq. (1)** (fixed reference optical upper level $E_{\rm ref}=35{,}000\,\text{cm}^{-1}$): shifting $T_{\rm cal}=5000/6000/7000\,\text{K}$ shifts median NIR `Th III` $\log gf$ by $-0.51 / 0.00 / +0.36$ dex and $\max|\Delta F_{\rm Th}|$ (`1.5–2.2 µm`) across **$0.110 / 0.298 / 0.486$** (`@18350 Å`).
- **Thermalization source function:** Setting $\epsilon_{\rm th}=0.2, 0.5$ in an isothermal outer shell produces net emission above continuum (`min F = 1.33, 2.05`), illustrating that line emission/fluorescence assumptions alter contrast (Domoto+2024 Sec. III.2 noted the same Kirchhoff-law sensitivity redward of $2\,\mu$m).
- **Deprince+2025 uncalibrated actinide background ($Z=91\text{--}103$):** At $t=1.5\,\text{d}, \rho=10^{-14}\,\text{g cm}^{-3}, T=5000\,\text{K}$, `Pa, U, Np, Pu` have NIR expansion opacities $9\text{--}34\,\text{cm}^2/\text{g}$ (`1.5–2.0 µm`). In the L-model ($X_{Z>90}\sim 1.2\times 10^{-5}$), their shell optical depth is negligible ($\tau_{\rm cont}=0.0023$ at $7000\,\text{K}$), whereas in an actinide-rich S-model ($X_{Z>90}\sim 1.7\times 10^{-3}$), it reaches $\tau_{\rm cont}=0.216$ at $5000\,\text{K}$ (blanketing/veiling).

---

## 5. AT2017gfo Observational Upper Limits ([stage3_at2017gfo.json](file://results/stage3_at2017gfo.json))

![AT2017gfo Fits and Upper Limits](figures/fig4_at2017gfo_fit.png)

| Epoch / Band | $n_{\rm bins}$ | $\chi^2_\nu$ (infl.) | $T$ (K) | $v_{\rm ph}/c$ | $X_{\rm lan}$ | $x_{\rm Th\,III}$ | `pref` ($\sigma$) | $\text{UL}_{95}(X_{\rm Th})$ | $\text{UL}_{95}(X_{\rm Th\,III})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| X-Shooter `+1.43 d` (`1.0–2.24 µm`) | 178 | 21.7 (4.7×) | 4593 | 0.061 | $1.29\times 10^{-4}$ | 0.07 | 7.42* | $1.05\times 10^{-5}$ | $6.92\times 10^{-7}$ |
| X-Shooter `+1.43 d` **`H+K` (`1.45–2.24 µm`)** | — | **13.8** | 5500 (fix) | 0.09 | $4.98\times 10^{-3}$ | 0.97 | **1.09** | **$1.08\times 10^{-5}$** | **$1.05\times 10^{-5}$** |
| X-Shooter `+1.43 d` **`K` (`1.96–2.24 µm`)** | — | **6.2** | 5500 (fix) | 0.12 | $1.92\times 10^{-3}$ | 0.98 | **1.31** | **$1.25\times 10^{-5}$** | **$1.23\times 10^{-5}$** |
| X-Shooter `+1.43 d` `J` (`1.0–1.35 µm`) | — | 46.7 | 5500 (fix) | 0.13 | $5.80\times 10^{-4}$ | 0.99 | 5.79* | $5.98\times 10^{-4}$ | $5.89\times 10^{-4}$ |
| X-Shooter `+2.42 d` (`1.0–2.24 µm`) | 171 | **12.7** (3.6×) | 4336 | 0.111 | $2.20\times 10^{-3}$ | 0.25 | **1.26** | **$3.14\times 10^{-5}$** | **$7.74\times 10^{-6}$** |
| X-Shooter `+3.41 d` (`1.0–2.24 µm`) | 173 | 62.3 (7.9×) | 4277 | 0.067 | $6.19\times 10^{-4}$ | 0.11 | **1.72** | **$1.01\times 10^{-5}$** | **$1.14\times 10^{-6}$** |
| X-Shooter `+4.40 d` (`1.0–2.24 µm`) | 174 | 80.1 (8.9×) | 7495* | 0.091 | $1.72\times 10^{-4}$ | 0.21 | 6.10* | $3.07\times 10^{-4}$ | $6.57\times 10^{-5}$ |
| HST `+4.9 d` (`0.99–1.63 µm`) | 173 | 27.7 | 7657* | 0.071 | $1.69\times 10^{-4}$ | 0.19 | 10.36* | $1.07\times 10^{-4}$ | $1.98\times 10^{-5}$ |

*\*Diagnostic of template mismatch, NOT a `Th III` detection:* In `+1.43 d` (`1.0–2.24 µm`), unmodeled `1.0–1.45 µm` residuals (`Sr II`/`He I` wing, `La III`/`Gd III` shape, and missing lines) drive $\chi^2_\nu=21.7\text{--}77.0$ and pin $v_{\rm ph}=0.06c$; restricting to `H+K` or `K` collapses `pref` to $1.09\text{--}1.31\sigma$. Similarly, `+4.40 d` and HST `+4.9 d` hit unphysical $T\approx 7500\text{--}7657\,\text{K}$ (true AT2017gfo photosphere is $\sim 3200\text{--}3800\,\text{K}$ at 4.4–4.9 d).

**+1.43 d systematic sensitivities ($T=5500\,\text{K}$):** `T_tell>=0.5/0.85` gives $\text{UL}_{95}(X_{\rm Th})=4.02\times 10^{-5} / 1.08\times 10^{-4}$; continuum `deg=1/3` gives $1.89\times 10^{-4} / 1.35\times 10^{-4}$; `uniform` lanthanides $4.48\times 10^{-5}$; `VALD Gd III` $4.40\times 10^{-5}$; `eta_nt=0.2/1.0` $7.92\times 10^{-5} / 1.14\times 10^{-4}$; `v_max=0.40c` $1.20\times 10^{-4}$; no stimulated emission $1.17\times 10^{-4}$; relativistic $\gamma$ $5.56\times 10^{-5}$. **Three** cases hit the `3.0e-3` grid upper bound: `T_fixed=6000 K` (`pref=3.83σ`), steeper `tau~r^-5` (`pref=7.61σ`), and `Band: 1.15–2.24 µm` excluding the Sr II wing (`chi2_nu=64.4, pref=7.13σ`; even after verifier `free4` coordinate descent, `chi2_nu=41.05, pref=3.14σ`, $\text{UL}_{95}\ge 1.0\times 10^{-3}$ at the CD cap).

**Implementation note on `free4` in `run_at2017gfo.py`:** `scipy.optimize.minimize(..., method="Nelder-Mead")` defaulted to an initial simplex step of `0.00025` for zero-initialized `elem_log10_mults`, so `La/Ce/Nd/Gd` moved by $\le 0.006$ dex across all 5 primary epochs and $\le 0.004$ dex across all 22 sensitivity rows in Stage 3 (unlike Stage 2, which ran a $\pm 0.4$ dex coordinate-descent sweep first). Independent `±0.5/0.25 dex` coordinate-descent spot checks (author + verifier) lower $\chi^2_\nu$ substantially without changing the non-detection conclusion:
- `+1.43 d` (`1.45–2.24 µm`, $T=5500\,\text{K}$): $\chi^2_\nu: 14.06\to 12.37$ (`La=-0.75, Ce=-0.75, Nd=-0.25, Gd=0.0` dex), `pref` $=2.54\sigma$, **$\text{UL}_{95}(X_{\rm Th})=1.09\times 10^{-5}$** (vs. $1.08\times 10^{-5}$).
- `+1.43 d` (`1.0–2.24 µm`, $T=5500\,\text{K}$, verifier check): $\chi^2_\nu: 61.20\to 37.43$, `pref` $=2.18\sigma$, **$\text{UL}_{95}(X_{\rm Th})=1.21\times 10^{-5}$** (vs. $5.07\times 10^{-5}$).
- `+2.42 d` (`1.0–2.24 µm`, $T=4336\,\text{K}$): $\chi^2_\nu: 12.23\to 8.01$ (`La=-0.50, Ce=0.0, Nd=-0.25, Gd=+0.25` dex), `pref` $=2.42\sigma$, **$\text{UL}_{95}(X_{\rm Th})=1.58\times 10^{-5}$** (vs. $3.14\times 10^{-5}$).
- `+3.41 d` (`1.0–2.24 µm`, verifier check): $\chi^2_\nu: 62.34\to 43.82$, `pref` $=1.90\sigma$, **$\text{UL}_{95}(X_{\rm Th})=1.11\times 10^{-5}$** (vs. $1.01\times 10^{-5}$).

*(Note: in Stage 3 `X_lan` labels use the nominal `5.8e-4` scaling before the `X_L[58]=4.2e-5` override, so actual `sum(X_lan)` for `solar_r` runs is `0.872×` the printed `X_lan`, i.e., `Th/lan` upper limits shift upward by `+14.7%`.)*

---

## 6. Weakest Steps, What Remains Open, and Prior Literature Compared

- **Weakest steps:** (1) `Th III` NIR $\log gf$ values carry a $\sim 3\times$ scatter plus correlated $T_{\rm cal}$ uncertainty (Domoto+2024 Fig. 1); (2) **uncalibrated `Nd III` (3 lines in `18000–18100 Å` with $\tau_{\rm exp,100\text{Å}}=0.641$, $\max\tau_{\rm sob}=0.0204$ at $7000\,\text{K}$)** plus `Pr III`/`Pm III`/`Lu II–III`/other `1-xmatch` GSI transitions remain uncalibrated in wavelength; (3) single-shell/1D LTE Sobolev transfer omits full 3D ejecta geometry, line fluorescence, IE-dependent non-LTE photoionization/recombination (our `eta_nt` is an ion-independent toy floor), and `Sr II/He I/Y II` in `1.0–1.35 µm`, producing $\chi^2_\nu=6.2\text{--}80.1$ on `AT2017gfo`; (4) Stage-2 GLRT optimization is multi-modal in 12D, and Stage-3 `Nelder-Mead` barely moved `free4` from zero (spot-checked separately with CD); (5) `Th II` has no public $A_{ki}/\log gf$ in NIST ASD.
- **Still open:** Experimental NIR $\log gf$ measurements for `Th III` and `Th II`; experimentally calibrated energy levels and $\log gf$ values for `Pa`, `U`, `Pm III`, `Lu II–III`, and the remaining `Nd III`/`Gd III` levels; full 3D non-LTE fluorescence transfer with `Sr II/He I` + calibrated lanthanides + calibrated actinides; and space-based JWST/NIRSpec `1.0–5.0 µm` observations of an early ($1\text{--}3\,\text{d}$), low-$X_{\rm lan}$ kilonova.
- **Closest prior result:** Domoto et al. (2024/2025, `arXiv:2411.16998v1`) identified `Th III` `~18000 Å` in a 1D LTE MC model using only `La III` and `Ce III` calibrated, with no formal confusion/GLRT test, no non-thermal ionization sweep, no $3\times$ $\log gf$ propagation, and no `AT2017gfo` upper limit. Here we replace the uncalibrated lanthanides with all 27 GSI March 2026 calibrated ions (`zenodo.19335084`), quantify `Ce II/Nd II/Ce III/Gd III/Dy II` confusion and false positives, test the multi-line `1.0–5.0 µm` JWST pattern, evaluate non-thermal ionization and $3\times$ $\log gf$ uncertainties, verify multi-zone convergence, and derive `AT2017gfo` upper limits.
- **Papers opened in this work:** Domoto et al. (2024/2025, `arXiv:2411.16998v1` HTML); Rahmouni et al. (2024/2025, `arXiv:2412.14597v1` HTML); Flörs et al. (2025/2026, `arXiv:2507.07785` HTML); Brethauer et al. (2025/2026, `arXiv:2508.18364` HTML); Deprince et al. (2025, `arXiv:2412.16688` abstract + Zenodo `14017953` tables); Pognan et al. (2025, `arXiv:2409.16210v2` HTML via triage); van den Berg & Hotokezaka (2026, `arXiv:2605.26613v3` HTML via triage); Holmbeck et al. (2023, `arXiv:2304.01850` abstract via triage).

## 7. Reproduction Command

Offline, $\le 2$ CPU cores (~25–35 min total for full Stage 1–4 + figures; ~10 min if Stage 3 `run_at2017gfo.py` is run independently):
```bash
bash submission/PC-013877/code/run_all.sh
```
Outputs land in `submission/PC-013877/results/` (`stage1_benchmarks.json`, `stage2_identifiability.json`, `stage3_at2017gfo.json`, `stage4_extras.json`, `*.npz`) and `submission/PC-013877/figures/` (`fig1_*.png`–`fig4_*.png`).
