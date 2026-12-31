# PC-013877: Simulated Spectroscopic Identifiability of `Th III` Against the 2026 Calibrated Lanthanide Line List and Diagnostic Fits to `AT2017gfo`

## 1. Exact Scoped Answer and Scope Boundaries

**Strict scope:** This study evaluates whether **thorium (`Th III`, $Z=90$)**—plus **`Ac III` ($Z=89$)** and **`Ra II` ($Z=88$)** as controls—can be uniquely identified from absorption features in simulated early-time (1.5–4.9 d) kilonova photospheric spectra (0.3–5.0 $\mu$m), using the **GSI March 2026 experimentally calibrated lanthanide database** (`zenodo.19335084`, Flörs et al. 2025/2026), **Domoto et al. (2024/2025) Table 2** empirical NIR `Th III` $\log gf$ values, **NIST ASD** atomic data, **Deprince et al. (2025)** HFR opacity tables for $Z=91\text{--}103$ continuum blanketing, and the **ENGRAVE v1.0 / ERDA** `AT2017gfo` VLT/X-Shooter and HST spectra as an observational diagnostic test.

**What we do *not* claim:** We make **no spectroscopic line-identification claim for `Pa` ($Z=91$), `U` ($Z=92$), or trans-uranium actinides ($Z=93\text{--}103$)**, and we **withdraw all previously claimed `AT2017gfo` `Th III` upper limits and non-detection significances** because properly converged multi-start fits to `AT2017gfo` remain severely misspecified ($\chi^2_\nu=3.5\text{--}32.2$) and exhibit large spurious preferences for nonzero $X_{\rm Th}$. Public experimental/calibrated energy levels exist in NIST ASD only for `Ra I–II`, `Ac II–III`, and `Th I–III` (whereas `Th IV`, `Pa I–III`, and `U I–IV` have only ground/2 levels in NIST ASD, the SCASA database DNS failed to resolve, and Deprince et al. 2025 line lists are uncalibrated). For `Th II`, NIST ASD provides 409 NIR line positions ($1\text{--}5\,\mu$m, $E_{\rm lo}<2\,\text{eV}$) but zero $A_{ki}/\log gf$ values. For lanthanides, the downloaded GSI March 2026 release (`zenodo.19335084`) contains **27** calibrated ions (`La–Yb II–III` **excluding `Pm III`**, which is absent; `Lu II/III`, $Z=71$, lies outside the GSI $Z=57\text{--}70$ range).

**Headline findings:**
1. **Single-feature (`1.5–2.2 µm`) vs. multi-line (`1.0–5.0 µm` JWST) simulated identifiability of `Th III`:**
   - In the isolated `1.5–2.2 µm` window highlighted by Domoto et al. (2024), **5 calibrated lanthanide ions reach cosine similarity $\ge +0.79$ with `Th III`** when $(T, v_{\rm ph})$ float: `Dy II` ($+0.881$), `Gd III` ($+0.876$), `La III` ($+0.818$), **`Ce III` ($+0.796$, dip $=0.28$ at $T=5000\,\text{K}, v=0.08c$)**, and `Pr II` ($+0.795$). At $T=4000\,\text{K}$, newly calibrated **`Ce II` (dip $0.264$) and `Nd II` (dip $0.194$)** dominate `1.5–2.2 µm` while `Th III` collapses.
   - Under a **multi-start adversarial Generalized Likelihood Ratio Test** (GLRT; $H_1$: 27 GSI ions + `Th III` vs. $H_0$: 27 GSI ions with floating $T\in[3500,8500]\,\text{K}$, $v_{\rm ph}\in[0.06,0.25]c$, $X_{\rm lan}$, **8 individually free lanthanide abundances `La, Ce, Pr, Nd, Sm, Gd, Dy, Yb`** within $\pm 2$ dex, degree-2 continuum, and non-thermal ionization $\eta_{\rm nt}\in[0,5]$ at S/N = 50 per 50–100 Å bin, nominal $X_{\rm lan}=5.8\times 10^{-4}$ [actual sum $5.058\times 10^{-4}$ after Ce override], $X_{\rm Th}=10^{-5}$, $T=5000\text{--}7000\,\text{K}$), `Th III` significance in **`1.5–2.2 µm` alone** drops from **$11.1\text{--}12.2\sigma$** (multi-start solar-ratio float) to a **marginal $4.9\text{--}5.2\sigma$** (`4.91σ` at 5000 K, `5.20σ` at 6000 K, `4.99σ` at 7000 K; and `4.67σ` at $X_{\rm lan}=1.9\times 10^{-4}$), because cool low-velocity lanthanide mixtures ($T_0\approx 4350\text{--}4390\,\text{K}, v_0\approx 0.060\text{--}0.064c$) closely mimic the single `~1.8 µm` feature. Thus `1.5–2.2 µm` alone does **not** robustly identify `Th III` at $X_{\rm Th}=10^{-5}$ once individual lanthanide abundances are allowed to vary.
   - Expanding to **`1.0–5.0 µm` (JWST NIRSpec)** breaks the `Ce III`, `La III`, `Gd III`, and `Pr II` degeneracies (`cos`: $+0.081, -0.180, +0.065, +0.011$), preserving **$39.6\text{--}51.0\sigma$** multi-start adversarial GLRT significance for $X_{\rm Th}=10^{-5}$ (`50.99σ` at 5000 K, `46.78σ` at 6000 K, `39.65σ` at 7000 K)—and **$24.6\text{--}36.3\sigma$ even when `1.5–2.2 µm` is completely masked out** (`21.3–23.7σ` in telluric-masked ground `JHK`)—driven by `Th III`'s multi-line pattern (`10261, 10533, 21102, 20993, 24475, 40587 Å`). Under $3\times$ $\log gf$ scatter ($N_{\rm MC}=1000$, **fixed baseline, `n_p=16`**—not directly comparable to the adversarial GLRT $24.6\text{--}36.3\sigma$), JWST excluding `1.5–2.2 µm` spans $91.4\sigma$ ($16\text{--}84\%: 70.9\text{--}119.2\sigma$).
   - **False-positive caveat:** If rigid *solar* lanthanide ratios are assumed when fitting a truly `Th`-free spectrum with extreme element enhancements, multi-start fits in `1.0–5.0 µm` trigger spurious `Th III` signals of **$50.1\sigma$** for `Gd-rich 10×` ($6000\,\text{K}$, $\chi^2_0=4744$), **$32.5\sigma$ / $13.6\sigma$** for `Dy-rich 30× / 10×` ($4000/4500\,\text{K}$, $\chi^2_0=3026/443$), **$7.9\sigma$** for `Nd-rich 10×` ($4200\,\text{K}$, $\chi^2_0=1032$), and **$4.7\sigma$** for `Pr-rich 10×` ($4500\,\text{K}$, $\chi^2_0=107$). Freeing individual lanthanides is mandatory before claiming `Th III`.
   - **Uncalibrated-lanthanide caveat (`Nd III` in `18000–18100 Å`):** Median GSI non-`xmatch` 100-Å-binned expansion optical depth in `1.5–2.2 µm` at $7000\,\text{K}$ is $\tau_{\rm exp,100\text{Å}}=0.015\text{--}0.028$. One 100 Å bin (`18000–18100 Å`) contains 3 semi-calibrated/uncalibrated **`Nd III`** transitions summing to a **100-Å-binned Eastman–Pinto expansion depth $\tau_{\rm exp,100\text{Å}}=0.641$** (amplified by $\Delta v\,\lambda/\Delta\lambda=30.7\times$); the **local Sobolev optical depth per line is only $\max\tau_{\rm sob}=0.0204$** ($\sim 2\%$ dip per isolated line). On an apples-to-apples basis at $7000\,\text{K}$, `Th III 21101.5 Å` has $\tau_{\rm sob}=0.479$ (100-Å-equivalent $\tau_{\rm exp}\approx 13.7$, **$21\times$ larger** than the `Nd III` bin, with $\sum\tau_{\rm sob}=1.542$ in `1.5–2.2 µm`).
2. **Non-thermal ionization has a two-sided effect on `Th III` (ion-independent toy model):** Motivated by Brethauer et al. (2025/2026), sweeping an **ion-independent** additive quasi-NLTE rate floor $n_{j+1}/n_j = (n_{j+1}/n_j)_{\rm LTE} + \eta_{\rm nt}$ **rescues** `Th III` at cool temperatures ($3500\text{--}4000\,\text{K}$: $\max|\Delta F_{\rm Th}|/F_c$ rises from $0.000\text{--}0.007$ to **$0.146\text{--}0.150$** at $\eta_{\rm nt}=1.0$, pushing $x_{\rm Th\,III}$ from $0.00\text{--}0.02$ to $0.33$), but **suppresses** `Th III` at warm early epochs ($5000\text{--}7000\,\text{K}$: drops from $0.264\text{--}0.300$ to **$0.099\text{--}0.116$** at $\eta_{\rm nt}=3.0$). In this ion-independent parameterization, the suppression at $\eta_{\rm nt}=3.0$ drives **`Th III`, `Ce III`, and `Nd III` uniformly toward $1/(1+\eta_{\rm nt})=0.250$** ($0.244\text{--}0.250$); true IE-dependent non-thermal photoionization/recombination rates are required to test differential Th-vs-Ce III$\to$IV depletion.
3. **`Ac III` and `Ra II` controls are overwhelmed:** In the L-model at $T=5500/4000\,\text{K}$, `Ac III` ($0.30\text{--}0.55\,\mu$m) and `Ra II` ($0.35\text{--}1.10\,\mu$m) have isolated dips of $0.304$ and $0.589$, which collapse to **$0.030$** and **$0.012$** once embedded in the 27 calibrated lanthanide ions.
4. **`AT2017gfo` diagnostic fits (all upper limits and non-detection significances withdrawn):**
   - Importantly, the ENGRAVE/Tanvir et al. (2017) **HST WFC3 spectra terminate at `1.63 µm` (+4.9 d) and `1.66 µm` (+9.4 d)**, so HST does **not** cover the `1.8 µm` telluric gap.
   - Re-running all 5 primary epochs and all 22 `+1.43 d` sensitivity cases with a multi-start bounded adaptive Nelder-Mead optimizer that genuinely varies `La, Ce, Nd, Gd` across their full $\pm 1.5$ dex bounds reduces null $\chi^2$ by factors of $1.3\text{--}5.0\times$ relative to the frozen single-start fits (e.g., `+3.41 d`: $10148.8\to 4629.6$ at $H_0$, and $2800.9$ at $X_{\rm Th}=3\times 10^{-4}$; `+2.42 d`: $2046.7\to 1106.9$; `+1.43 d`: $3652.4\to 2747.2$; `+4.40 d`: $13131.4\to 5272.6$; HST `+4.9 d`: $4508.6\to 906.2$).
   - Despite these large improvements, **every converged epoch remains severely misspecified ($\chi^2_\nu=3.5\text{--}32.2$)** and four of five primary epochs—plus almost every `+1.43 d` sensitivity row—exhibit **strong spurious preferences for nonzero $X_{\rm Th}$ ($5\text{--}15\sigma$ even after $\chi^2_\nu$ inflation)** because `Th III` absorbs residuals from unmodeled species (`Sr II`, `He I`, `Y II`, uncalibrated lines) and 1D LTE approximations. Therefore, **this 1D LTE Sobolev model cannot support valid `AT2017gfo` `Th III` upper limits or non-detection significances**, and all such claims are withdrawn.

---

## 2. Data Provenance and Verification

All compact datasets and SHA256 hashes are archived in [provenance.json](data/provenance.json) and [gsi_manifest.json](data/gsi_manifest.json).

| Dataset | Source / DOI | Verified Audit |
|---|---|---|
| GSI calibrated lanthanides | Flörs et al. (2025/2026), `arXiv:2507.07785`, `zenodo.19335084`, `10.1103/jxqw-7ynk` | **27 ions** (`La–Yb II–III`, **`Pm III` absent**, `Lu` outside range); **28,539,678** E1 transitions; **66,722** both-`xmatch` (**58,689** in `2000–60000 Å`); `WV_Transition` verified vacuum Å ($10^8/E_{\rm trans}=\lambda_{\rm vac}$). Raw zip SHA256 `683ec5dd...74b3dc`. |
| `Th III` NIR lines | Domoto et al. (2024/2025), `arXiv:2411.16998v1`, Table 2 | **88/88** lines parsed & matched to NIST `Th_III_lines.tsv`: max $|\lambda_{\rm Ritz}-\lambda_{\rm vac}|=0.1004\,\text{Å}$, max $|\lambda_{\rm air}^{\rm Morton}-\lambda_{\rm air}^{\rm tab}|=0.1000\,\text{Å}$, Boltzmann check at $T_{\rm cal}=6000\,\text{K}$ gives $\log_{10}(b\,\text{const})=12.8232$, **std $=0.0004$ dex, max $|\Delta|=0.0010$ dex**. |
| NIST ASD levels, lines, IEs | `physics.nist.gov/cgi-bin/ASD/` | Levels: `Th I` (768), `Th II` (494), `Th III` (175), `Th IV` (1), `Ac II` (83), `Ac III` (7), `Ra I` (81), `Ra II` (29), `La III` (41), `Ce III` (214), `Gd III` (25). Lines w/ $A_{ki}$: `Ac III` (10), `Ra II` (6). `Th II` NIR ($1\text{--}5\,\mu$m, $E_{\rm lo}<2\,\text{eV}$): 409 positions (0 with $A_{ki}$). IEs verified: Ce II/III $10.956/20.197$, Th II/III $12.100/18.320$, La II $11.185$, Gd II $12.076$, Ac II/III $11.750/17.436$, Ra II/III $10.147/31.0\,\text{eV}$. |
| Mons/Brussels HFR opacities v1 | Deprince et al. (2025), `A&A` 696, A32, `zenodo.14017953` | Compact `exp-opacity-table.tar` for `Ra`, `Ac–Lr`, and ref lanthanides (`La, Ce, Nd, Gd, Sm, Yb`). Units verified: Å and $\text{cm}^2/\text{g}$ (archived in `stage4_extras.json`). |
| `AT2017gfo` spectra | ENGRAVE v1.0 / ERDA `df1fMhon6Z` (Pian+2017; Smartt+2017; Tanvir+2017) | Dereddened rest-frame (ENGRAVE uses $z=0.009787$) X-Shooter `+1.43, +2.42, +3.41, +4.40 d` binned to 50 Å with unsmoothed NIR MAD errors and `T_tell = f_ntc/f_tc` mask. HST `+4.9 d` covers **`8923–16327 Å`** (2nd-diff MAD $=1.12\times 10^{-18}$); `+9.4 d` covers `11089–16601 Å`. |

**`Gd III` cross-check vs. Rahmouni et al. (2024):** GSI 2026 contains `Gd III 14336.79 Å` ($E_{\rm lo}=0.295\,\text{eV}$) with $\log gf=-1.354$ (vs. VALD empirical $-1.521$, $+0.167$ dex) and `17479.49 Å` with $-1.617$ (vs. VALD $-1.791$, $+0.174$ dex). Both variants are tested in Stage 3.

---

## 3. Physical Model, Validation, and Convergence

### 3.1 Equations ([physics.py](code/physics.py))
- **Sobolev optical depth (CGS, $\lambda$ in Å):**
  $$\tau_{{\rm sob}, l} = \frac{\pi e^2}{m_e c}\times 10^{-8}\, t_{\rm s}\, \lambda_{\rm\AA}\, (g_l f_l)\, \frac{n_{i,j}}{Z_{i,j}(T)}\, e^{-E_l/(k_B T)}\left(1 - e^{-hc/(\lambda k_B T)}\right),$$
  with $\frac{\pi e^2}{m_e c}\times 10^{-8} = 2.6540088\times 10^{-10}\,\text{cm}^3\,\text{s}^{-1}\,\text{Å}^{-1}$. Stimulated emission reduces `Ce III`/`Th III` optical depths at $7000\,\text{K}$ in `1.5–2.2 µm` by ~25–35% ($\sum\tau_{\rm Th\,III}: 2.388\to 1.542$).
- **Saha-Boltzmann LTE & quasi-NLTE shift:** Solves charge neutrality $n_e = \sum_i n_i\sum_j j\,x_{i,j}$ by 60-step bisection (`fast_solve_saha_numba`, verified machine-precision equivalent to Python `solve_saha` to `max|dx| = 0.0` on `T_pf` grid nodes and `< 1e-15` off-grid, with `max|df| = 0.0`) with exact GSI/NIST partition functions $Z_{i,j}(T)$ and a bulk light $r$-process background ($\bar{A}_{\rm bulk}=85$, $\chi_{1,2,3}=6.8,13.5,24.0\,\text{eV}$). Non-thermal ionization adds an **ion-independent** floor $n_{j+1}/n_j = (n_{j+1}/n_j)_{\rm LTE} + \eta_{\rm nt}$ ($\eta_{\rm nt}=0$ is pure LTE).
- **Exact 1D multi-line overlapping Sobolev P-Cygni transfer:** Ray-by-ray formal integral on impact-parameter area-weighted midpoint grids (`p < v_ph` core, `v_ph <= p < v_max` limb), sorting resonant lines strictly back-to-front by $z_l = 1 - \lambda_{\rm obs}/\lambda_l$, with dilution source function $S_l = (1-\epsilon_{\rm th})W(r) + \epsilon_{\rm th}$ ($\epsilon_{\rm th}=0$ pure scattering default). Also implemented in a multi-zone radial shell integrator (`n_z = 1..32`).
- **Solar $r$-process lanthanide weights & actual `sum(X_lan)` note:** Normalized from approximate solar $r$-process residuals (`SOLAR_R_LAN_NUMBER_REL`); overriding `X_L[58] = 4.2e-5` to match Domoto+2024 Table 1 leaves **actual `sum(X_lan) = 5.058e-4` (`-12.8%` vs. the nominal `5.8e-4` label)**.

### 3.2 Benchmark & Convergence Tables ([stage1_benchmarks.json](results/stage1_benchmarks.json), [stage2_identifiability.json](results/stage2_identifiability.json))

**Exact 1D Ray-Integral vs. Independent Monte Carlo P-Cygni** ($\lambda_0=18000\,\text{Å}$, $v_{\rm ph}=0.13c$, $v_{\max}=0.30c$, $\tau\propto r^{-3}$, $1.5\times 10^6$ photons):

| $\tau_0$ | RMS diff | Max $|\Delta|$ | Min $F$ (Ray / MC) | Max $F$ (Ray / MC) |
|---:|---:|---:|---:|---:|
| 0.5 | 0.0085 | 0.0200 | 0.840 / 0.827 | 1.087 / 1.092 |
| 2.0 | 0.0081 | 0.0198 | 0.575 / 0.570 | 1.246 / 1.257 |
| 10.0 | 0.0085 | 0.0240 | 0.295 / 0.288 | 1.448 / 1.446 |

**Ray/line-cutoff convergence** (full 27 GSI + `Th III`, $T=6000\,\text{K}, v_{\rm ph}=0.13c$, ref: $n_p=192, \tau_{\min}=10^{-5}$):

| $n_p$ | $\tau_{\min}$ | Active lines | RMS vs. ref | Max $|\Delta|$ vs. ref |
|---:|---:|---:|---:|---:|
| 16 | $10^{-2}$ | 157 | $5.28\times 10^{-3}$ | $1.85\times 10^{-2}$ |
| 24 | $10^{-3}$ | 376 | $1.46\times 10^{-3}$ | $6.33\times 10^{-3}$ |
| 48 | $10^{-4}$ | 678 | $7.46\times 10^{-4}$ | $3.90\times 10^{-3}$ |
| 96 | $10^{-4}$ | 678 | $4.31\times 10^{-4}$ | $2.69\times 10^{-3}$ |
| 96 | $10^{-5}$ | 1478 | $4.26\times 10^{-4}$ | $2.79\times 10^{-3}$ |

**Multi-zone radial convergence** ($M_{\rm ej}=0.03\,M_\odot$, $\rho\propto r^{-3}$, $T(v)=7200\,(v/0.11)^{-0.638}\,\text{K}$): `n_zones=1`: $\max|\Delta F_{\rm Th}|=0.3807$ (`@18700 Å`), $F(18000)=0.6966$; `4`: `0.4359` (`@21550 Å`), `0.5292`; `8`: `0.4324`, `0.5068`; `16`: `0.4322` (`@21500 Å`), `0.5008`; `32`: **`0.4295` (`@21500 Å`), `0.4999`**.

**$3\times$ $\log gf$ Monte Carlo convergence** ($T=6000\,\text{K}, X_{\rm Th}=10^{-5}$, S/N=50/bin, fixed baseline):
- $N_{\rm MC}=100$: `1.8 µm` $=33.6\,[23.9,49.0]\sigma$; `JWST` $=167.9\,[130.2,237.4]\sigma$
- $N_{\rm MC}=250$: `1.8 µm` $=32.4\,[23.9,46.0]\sigma$; `JWST` $=165.8\,[125.4,232.7]\sigma$
- $N_{\rm MC}=500$: `1.8 µm` $=33.0\,[23.2,46.8]\sigma$; `JWST` $=161.4\,[123.1,227.6]\sigma$
- $N_{\rm MC}=1000$: `1.8 µm` $=33.0\,[22.9,46.0]\sigma$; `JWST` $=161.1\,[119.7,224.1]\sigma$; `JWST excl. 1.8 µm` $=91.4\,[70.9,119.2]\sigma$. Dip-wavelength 5–95% range: **`[17700, 21202] Å`** (median `18400 Å`).

**Benchmark vs. Domoto+2024:** With `La III + Ce III` only ($t=1.5\,\text{d}, \rho=10^{-14}, X_{\rm Th}=10^{-5}$), `Th III` produces $\max|\Delta F_{\rm Th}|=0.280$ at `18350 Å` ($7000\,\text{K}, v=0.13c$) and $0.393$ at `18750 Å` ($5000\,\text{K}, v=0.11c$), collapsing to $0.016$ at $4000\,\text{K}$. Adding **all 27 GSI calibrated ions** barely alters `1.5–2.2 µm` at $5000\text{--}7000\,\text{K}$ ($\max|\Delta F_{\rm Th}|=0.264\text{--}0.360$, $|\text{GSI27}-\text{LaCe}|=0.069\text{--}0.084$), but dramatically alters $4000\,\text{K}$ ($|\text{GSI27}-\text{LaCe}|=0.622$ due to `Ce II` dip $0.264$, `Nd II` dip $0.194$).

---

## 4. Identifiability, Confusion Matrix, and Non-Thermal Effects

![Domoto vs 27 GSI Calibrated Lanthanides](figures/fig1_domoto_vs_gsi27.png)

### 4.1 Single-Ion Confusion Matrix and Multi-Start Adversarial GLRT
![Confusion Matrix and Adversarial GLRT](figures/fig2_confusion_and_glrt.png)

All null-hypothesis (`X_Th = 0`) significances below were re-minimized using multi-start bounded adaptive Nelder-Mead with explicit scaled initial simplices and monotonic coordinate refinement (4 diverse starts for 3D solar-ratio float; 7 diverse starts spanning cool low-$v$, cool mid-$v$/non-thermal, mid-$T$/non-thermal, high-$v$ Dy/Gd, solar-warm, and randomized basins for 12D free-8-element + $\eta_{\rm nt}$), with final evaluation and polishing at $n_p=32, \tau_{\min}=10^{-4}$ ([stage2_identifiability.json](results/stage2_identifiability.json)):

| Injection (nom. $X_{\rm lan}, X_{\rm Th}$, S/N=50/bin) | `1.5–2.2 µm` (sol / free) | `JHK` no tell. (sol / free) | `JWST 1–5 µm` (sol / free) | `JWST excl. 1.8 µm` (sol / free) |
|---|---:|---:|---:|---:|
| $T=6000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $11.8 / 5.2\sigma$ | $26.5 / 22.9\sigma$ | $81.3 / 46.8\sigma$ | $35.5 / 30.1\sigma$ |
| $T=6000\,\text{K}, 5.8\times 10^{-4}, 3\times 10^{-5}$ | $24.2 / 14.6\sigma$ | $65.2 / 43.6\sigma$ | $162.0 / 101.1\sigma$ | $88.7 / 73.5\sigma$ |
| $T=7000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $11.1 / 5.0\sigma$ | $23.9 / 21.3\sigma$ | $74.9 / 39.6\sigma$ | $29.5 / 24.6\sigma$ |
| $T=5000\,\text{K}, 5.8\times 10^{-4}, 10^{-5}$ | $12.2 / 4.9\sigma$ | $27.2 / 23.7\sigma$ | $79.5 / 51.0\sigma$ | $39.3 / 36.3\sigma$ |
| $T=6000\,\text{K}, 1.9\times 10^{-4}, 10^{-5}$ | $18.3 / 4.7\sigma$ | $43.4 / 39.7\sigma$ | $94.5 / 69.5\sigma$ | $38.3 / 34.8\sigma$ |
| $T=6000\,\text{K}, 1.7\times 10^{-3}, 3\times 10^{-5}$ | $17.3 / 5.2\sigma$ | $62.6 / 27.0\sigma$ | $123.1 / 84.6\sigma$ | $81.4 / 61.1\sigma$ |

*Optimization caveat:* Because the 12D null objective is non-convex, these multi-start values remain upper bounds on the true global-minimum significance (e.g., an even longer 12-start diagnostic pass at $T=6000\,\text{K}$ in `1.5–2.2 µm` reached $4.76\sigma$ at $T_0=4390\,\text{K}, v_0=0.0606c$). The key physical result is robust: in `1.5–2.2 µm` alone, $X_{\rm Th}=10^{-5}$ drops to a marginal $\approx 4.7\text{--}5.2\sigma$ (and $5.2\sigma$ even for $X_{\rm Th}=3\times 10^{-5}$ when $X_{\rm lan}=1.7\times 10^{-3}$), whereas full `1.0–5.0 µm` JWST coverage retains $39.6\text{--}51.0\sigma$ ($24.6\text{--}36.3\sigma$ excluding `1.5–2.2 µm`).

**Multi-start false-positive test (true $X_{\rm Th}=0$, fitted by solar-ratio lanthanides + floating $T, v_{\rm ph}, X_{\rm lan}$ vs. adding `Th III`, S/N=50/bin):** `Ce 5×`, `Ce+Nd 5×`, and pure solar L (`4000/6000 K`) give $0.0\sigma$ false `Th III`, and `La 5×` gives $2.0\sigma$ in `1.5–2.2 µm` ($0.0\sigma$ in JWST). However, in `1.0–5.0 µm`, **`Gd 10×` ($6000\,\text{K}$)** triggers **$50.1\sigma$** ($\chi^2_0=4744$), **`Dy 30×` ($4000\,\text{K}$)** triggers **$32.5\sigma$** ($\chi^2_0=3026$), **`Dy 10×` ($4500\,\text{K}$)** triggers **$13.6\sigma$** ($\chi^2_0=443$; JHK $4.3\sigma$), **`Nd 10×` ($4200\,\text{K}$)** triggers **$7.9\sigma$** ($\chi^2_0=1032$; JHK $2.6\sigma$), and **`Pr 10×` ($4500\,\text{K}$)** triggers **$4.7\sigma$** ($\chi^2_0=107$; JHK $2.8\sigma$).

**Minimum $5\sigma$ detectable $X_{\rm Th}$ (fixed-template floor, S/N=50/bin; inflate substantially when lanthanides float):** Across $T=4500\text{--}7000\,\text{K}$ and $X_{\rm lan}=2\times 10^{-4}\text{--}10^{-2}$, `JWST 1–5 µm` reaches $X_{\rm Th}^{\min}=3.3\times 10^{-7}\text{--}2.7\times 10^{-6}$ ($X_{\rm Th}/X_{\rm lan}=10^{-4}\text{--}3.5\times 10^{-3}$), vs. $1.2\times 10^{-6}\text{--}3.1\times 10^{-5}$ in `1.5–2.2 µm` alone.

### 4.2 Non-Thermal Ionization Shift and Atomic-Data Uncertainties
![Non-thermal Ionization and 3x log gf Uncertainty](figures/fig3_nonthermal_and_loggf.png)

- **Correlated $T_{\rm cal}$ shift in Domoto+2024 Eq. (1)** ($E_{\rm ref}=35{,}000\,\text{cm}^{-1}$): shifting $T_{\rm cal}=5000/6000/7000\,\text{K}$ shifts median NIR `Th III` $\log gf$ by $-0.51 / 0.00 / +0.36$ dex and $\max|\Delta F_{\rm Th}|$ (`1.5–2.2 µm`) across **$0.110 / 0.298 / 0.486$** (`@18350 Å`).
- **Thermalization source function:** Setting $\epsilon_{\rm th}=0.2, 0.5$ in an isothermal outer shell produces net emission above continuum (`min F = 1.33, 2.05`), showing line emission/fluorescence sensitivity.
- **Deprince+2025 uncalibrated actinide background ($Z=91\text{--}103$):** At $t=1.5\,\text{d}, \rho=10^{-14}\,\text{g cm}^{-3}, T=5000\,\text{K}$, `Pa, U, Np, Pu` have NIR expansion opacities $9\text{--}34\,\text{cm}^2/\text{g}$ (`1.5–2.0 µm`). Shell optical depth is negligible in the L-model ($\tau_{\rm cont}=0.0023$ at $7000\,\text{K}$) but reaches $\tau_{\rm cont}=0.216$ in an actinide-rich S-model at $5000\,\text{K}$.

---

## 5. AT2017gfo Multi-Start Diagnostic Fits: Why Upper Limits Are Withdrawn ([stage3_at2017gfo.json](results/stage3_at2017gfo.json))

![AT2017gfo Diagnostic Fits](figures/fig4_at2017gfo_fit.png)

All five primary epochs (telluric-masked `T_tell >= 0.7` VLT/X-Shooter `+1.43, +2.42, +3.41, +4.40 d` and HST `+4.9 d`) and all 22 `+1.43 d` sensitivity rows were re-run with multi-start bounded adaptive Nelder-Mead optimization genuinely varying `T_ph`, `v_ph`, `X_lan`, and individual `La, Ce, Nd, Gd` multipliers across their full $\pm 1.5$ dex bounds at every point of the `X_Th` profile (including `X_Th = 2e-4`), with bidirectional basin continuation and final evaluation at $n_p=32, \tau_{\min}=10^{-4}$:

| Epoch / Band | $n_{\rm bins}$ (dof) | Old $\chi^2_{H_0}$ | New $\chi^2_{H_0}$ ($\chi^2_\nu$) | Best $\chi^2_{\min}$ ($\chi^2_\nu$) | $X_{\rm Th,best}$ | $H_0$ `La/Ce/Nd/Gd` mults | `pref` ($\sigma$, infl.) | Status |
|---|---:|---:|---:|---:|---:|---|---:|---|
| X-Shooter `+1.43 d` (`1.0–2.24 µm`) | 178 (168) | 3652.4 | **2747.2 (16.4)** | **2342.3 (13.9)** | $1\times 10^{-4}$ | `0.25 / 1.57 / 0.07 / 0.06` | $5.39$ ($4.98$) | Misspecified; limit withdrawn |
| X-Shooter `+2.42 d` (`1.0–2.24 µm`) | 171 (161) | 2046.7 | **1106.9 (6.9)** | **1095.3 (6.8)**\* | $1\times 10^{-5}$\* | `0.63 / 1.82 / 0.08 / 0.06` | $1.31$\* | Misspecified; limit withdrawn |
| X-Shooter `+3.41 d` (`1.0–2.24 µm`) | 173 (163) | 10148.8 | **4629.6 (28.4)** | **2800.9 (17.2)** | $3\times 10^{-4}$ | `0.47 / 2.07 / 0.06 / 0.11` | $10.32$ ($8.02$) | Misspecified; limit withdrawn |
| X-Shooter `+4.40 d` (`1.0–2.24 µm`) | 174 (164) | 13131.4 | **5272.6 (32.2)** | **2200.4 (13.4)** | $2\times 10^{-4}$ | `0.34 / 0.46 / 18.8 / 0.19` | $15.13$ ($9.78$) | Misspecified; limit withdrawn |
| HST `+4.9 d` (`0.99–1.63 µm`) | 173 (163) | 4508.6 | **906.2 (5.6)** | **568.3 (3.5)** | $1\times 10^{-5}$ | `0.10 / 0.95 / 0.41 / 4.39` | $9.84$ ($7.80$) | Misspecified; limit withdrawn |

*\*Note on `+2.42 d` and `+3.41 d` deeper local checks:* A heavier multi-start pass on `+2.42 d` found an even deeper nonzero-$X_{\rm Th}$ minimum at $\chi^2_{\min}=870.2$ ($\chi^2_\nu=5.4$, $X_{\rm Th}=3\times 10^{-5}$, `pref` $=5.7\text{--}6.4\sigma$ vs. $\chi^2_{H_0}=1093.4$), and deeper checks at `+3.41 d` reached $\chi^2=2754$ at $X_{\rm Th}=2\times 10^{-4}$ (and $\chi^2=4163$ at $X_{\rm Th}=10^{-5}$), confirming that the original `X_Th < 1.01e-5` and `X_Th < 3.14e-5` upper limits were optimization artifacts.

**Why the 1D LTE Sobolev model does not support `AT2017gfo` upper limits:**
1. **Severe model misspecification ($\chi^2_\nu \gg 1$ everywhere):** Even when `La, Ce, Nd, Gd` vary freely by $\pm 1.5$ dex, every primary epoch retains $\chi^2_\nu = 3.5\text{--}32.2$, all 18 full-band `+1.43 d` sensitivity rows retain $\chi^2_\nu = 19.6\text{--}63.1$ at $H_0$ ($12.9\text{--}44.5$ at best $X_{\rm Th}$, with spurious `pref` $=4.2\text{--}12.7\sigma$), and even restricted sub-bands remain severely misspecified (`H+K` `1.45–2.24 µm`: $\chi^2_\nu=10.7\to 9.1$, `pref` $=4.32\sigma$; `1.15–2.24 µm`: $\chi^2_\nu=13.9\to 13.6$; `K`-band `1.96–2.24 µm`: $\chi^2_\nu=5.6$; `J`-band `1.0–1.35 µm`: $\chi^2_\nu=10.5$). Missing light-$r$-process lines (`Sr II`, `He I`, `Y II`), uncalibrated lanthanide lines, 3D geometry, non-LTE ionization, and fluorescence dominate the residuals.
2. **Large spurious `Th III` preference:** Across `+1.43 d`, `+3.41 d`, `+4.40 d`, HST `+4.9 d`, and nearly all `+1.43 d` sensitivity cases (full table in [stage3_at2017gfo.json](results/stage3_at2017gfo.json)), adding $X_{\rm Th}=10^{-5}\text{--}3\times 10^{-4}$ drops $\chi^2$ by hundreds to thousands ($5\text{--}15\sigma$ even after $\chi^2_\nu$ inflation) by partially absorbing unmodeled spectral features. Variance inflation cannot rescue a profile likelihood under this level of structural mismatch.
3. Consequently, **we withdraw all `AT2017gfo` `Th III` upper limits and non-detection significances**. Quantitative observational constraints on thorium in `AT2017gfo` require a radiative-transfer model that includes `Sr II/He I/Y II`, calibrated lanthanides, non-LTE ionization, and fluorescence and achieves $\chi^2_\nu \approx 1$.

---

## 6. Weakest Steps, What Remains Open, and Prior Literature Compared

- **Weakest steps:** (1) `Th III` NIR $\log gf$ values carry a $\sim 3\times$ scatter plus correlated $T_{\rm cal}$ uncertainty (Domoto+2024 Fig. 1); (2) **uncalibrated `Nd III` (3 lines in `18000–18100 Å` with $\tau_{\rm exp,100\text{Å}}=0.641$, $\max\tau_{\rm sob}=0.0204$ at $7000\,\text{K}$)** plus `Pr III`/`Pm III`/`Lu II–III` remain uncalibrated in wavelength; (3) 1D LTE Sobolev transfer omits `Sr II/He I/Y II`, 3D ejecta geometry, line fluorescence, and IE-dependent non-LTE photoionization/recombination, causing severe misspecification ($\chi^2_\nu = 3.5\text{--}32.2$) on `AT2017gfo` and preventing valid observational limits; (4) 12D GLRT null optimization is non-convex (multi-start values are upper bounds on true global-minimum significance); (5) `Th II` has no public $A_{ki}/\log gf$ in NIST ASD.
- **Still open:** Experimental NIR $\log gf$ measurements for `Th III` and `Th II`; experimentally calibrated energy levels and $\log gf$ values for `Pa`, `U`, `Z=93–103`, `Pm III`, `Lu II–III`, and uncalibrated `Nd III`/`Gd III`/`Pr III` levels; 3D non-LTE fluorescence transfer including `Sr II/He I/Y II` capable of fitting `AT2017gfo` to $\chi^2_\nu\approx 1$; and early ($1\text{--}3\,\text{d}$) space-based JWST/NIRSpec `1.0–5.0 µm` observations of a low-$X_{\rm lan}$ kilonova.
- **Closest prior result:** Domoto et al. (2024/2025, `arXiv:2411.16998v1`) identified `Th III` `~18000 Å` in a 1D LTE MC model using only `La III` and `Ce III` calibrated, with no formal confusion/GLRT test, non-thermal ionization sweep, or $3\times$ $\log gf$ propagation. Here we replace uncalibrated lanthanides with all 27 GSI March 2026 calibrated ions (`zenodo.19335084`), quantify single-ion and multi-start adversarial GLRT confusion (showing `1.5–2.2 µm` drops to marginal $4.9\text{--}5.2\sigma$ while `1.0–5.0 µm` preserves $39.6\text{--}51.0\sigma$) and `Gd/Dy/Nd/Pr` false positives, test multi-zone convergence, $3\times$ $\log gf$ uncertainty, and non-thermal ionization, and demonstrate via multi-start `AT2017gfo` diagnostic fits why 1D LTE Sobolev transfer cannot yet place valid observational limits.

## 7. Reproduction Command

Offline, $\le 2$ CPU cores:
```bash
bash code/run_all.sh
```
(Run from the submission root directory.) Outputs land in `results/` (`stage1_benchmarks.json`, `stage2_identifiability.json`, `stage3_at2017gfo.json`, `stage4_extras.json`, `*.npz`) and `figures/` (`fig1_*.png`–`fig4_*.png`).
