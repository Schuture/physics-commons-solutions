# PC-007012: Projected CDM Subhalo Abundance Near Strong Lenses and the Galacticus–Symphony Discrepancy

**Verdict:** `partial` (quantitative factor-by-factor sensitivity decomposition using a verified `SatGen` pipeline and audited primary-paper values; matched-catalog significance testing, an additive attribution of the discrepancy, and a `<0.1 dex` determination of $\Sigma_{\rm sub}$ remain open because raw `SymphonyGroup` `Rockstar` and `Symfind` catalogs are access-gated behind a Google Form at `s3df.slac.stanford.edu/data/kipac/symphony/`).

---

## 1. Executive Summary

At $M_{\rm host} = 10^{13}\,M_\odot$ and $z = 0.5$, [Gannon et al. (2025, `2501.17362`)](https://arxiv.org/abs/2501.17362) report a dark-matter-only `Galacticus` evolved projected subhalo mass function normalization of $f_s \cdot \Sigma_{\rm sub} = (10.7 \pm 3.81) \times 10^{-3}\,\mathrm{kpc}^{-2}$ in a $10\text{–}20\,\mathrm{kpc}$ annulus (Table 2; $1\sigma$ halo-to-halo scatter across 224 hosts per $(M_h, z)$ grid point; $\Sigma_{\rm sub} = 387 \pm 71.2 \times 10^{-3}\,\mathrm{kpc}^{-2}$, $f_s = 0.0282 \pm 0.0105$, $\alpha = -1.93$, $\alpha_b = -1.94$), roughly **$2\times$** higher than `SymphonyGroup` ($5\text{–}6 \times 10^{-3}\,\mathrm{kpc}^{-2}$, Table 3 & Sec. IV.2) within $50\,\mathrm{kpc}$ projected. Over the full virial volume, Sec. IV.1 text writes that `Symphony` predicts "around 40% the number of subhalos as `galacticus`" ($\sim 2.5\times$), whereas Fig. 5's lower-left ratio panel plots `Symphony / Galacticus` $\approx 0.60$ (`0.599–0.628` across $1.84\times 10^{-4} \le m/M_h \le 3.96\times 10^{-3}$, i.e., $\sim 40\%$ fewer / $1.67\times$), while the lower-right `<50 kpc` ratio panel plots `0.444–0.518` ($\sim 2\times$).

Using a verified, Numba-accelerated implementation of `SatGen` (commit `7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21`) paired with audited results from primary papers through late 2026, our findings are:

1. **Expected 49-host precision & provisional unmatched check (formal matched-sample significance remains open):** Under `SatGen`'s host-to-host scatter (`35.5%` per host in `<50 kpc` at $m_b \ge 10^8\,M_\odot$, `45.1%` at $m_b \ge 9.9\times 10^8\,M_\odot$; `16.8%` / `19.7%` in `<R_vir`), a single host has large scatter, but the **expected statistical precision of a 49-host sample mean** is **`5.07%`** (`6.44%` at $9.9\times 10^8\,M_\odot$) in `<50 kpc` and **`2.41%`** (`2.81%` at $9.9\times 10^8\,M_\odot$) in `<R_vir`. These numbers characterize sampling precision under `SatGen` and do **not** test the `Galacticus`–`Symphony` difference. As a separate, caveated secondary check on the **published unmatched** comparison in `Gannon et al. (2025)` Fig. 5 ($N_{\rm gal}=224$ vs $N_{\rm sym}=49$, assuming the ratio-panel shaded bands represent $1\sigma$ per-host scatter divided by the `Galacticus` mean, verified against the central-galaxy panel), a two-sample Welch test at the lowest resolved mass bin ($m/M_h = 1.84\times 10^{-4}$) yields $t = 11.64$ ($\text{df}=114.6$) in `<50 kpc` (`ratio = 0.444`) and $t = 21.38$ ($\text{df}=72.6$) in `<R_vir` (`ratio = 0.599`). Because `Gannon+2025`'s `Galacticus` ($10^{13.0}\,M_\odot$, Planck 2018, unisolated) and `SymphonyGroup` ($10^{12.86 \pm 0.10}\,M_\odot$ at $z=0.5$, Chinchilla, isolated) samples are unmatched and raw catalogs are access-gated, a formal matched-definition significance test remains open (§3.1).
2. **Host-mass & cosmology mismatch at $z=0.5$:** [Nadler et al. (2023, `2209.02675`, Table 1 note & Sec. 2.2.3)](https://arxiv.org/abs/2209.02675) report `SymphonyGroup`'s host mass as $10^{13.12 \pm 0.11}\,M_\odot$ at $z=0$, but **$10^{12.86 \pm 0.10}\,M_\odot$ at $z=0.5$**. In `SatGen` at $z=0.5$, switching cosmology alone (`Planck 2018` vs `Chinchilla` at fixed $10^{13.0}\,M_\odot$) is negligible (`1.016×` in `<50 kpc`, `1.023×` in `<R_vir` at $m_b \ge 9.9\times 10^8\,M_\odot$). Including the actual $z=0.5$ host-mass difference (`Planck18/10^13.0` vs `Chinchilla/10^12.86`) raises `Galacticus`-like expectations over `SymphonyGroup` by **`1.217×`** in `<50 kpc` (`1.165×` at $\ge 10^8\,M_\odot$) and **`1.398×`** in `<R_vir` at fixed physical $m_b \ge 9.9\times 10^8\,M_\odot$ (relevant to Table 3's $f_s\Sigma_{\rm sub}$ if unscaled), while at fixed sub-to-host ratio $m_b/M_h \ge 1.37\times 10^{-4}$ (as plotted in Fig. 5) the ratio is `0.988×` in `<R_vir` and `0.893×` in raw `<50 kpc` counts (§3.1).
3. **Why `2501.17362` jumped above `2209.02675` (`1.25×`):** [Nadler et al. (2023, `2209.02675`, Sec. 5.1 & 5.3)](https://arxiv.org/abs/2209.02675) calibrated `Galacticus` to **Yang et al. (2020)** on `Caterpillar` (`Rockstar`, cosmological zoom-in with finite resolution and artificial disruption), leaving only an $\approx 25\%$ excess over `Symphony`. [Gannon et al. (2025, `2501.17362`, Sec. II.1)](https://arxiv.org/abs/2501.17362) switched `Galacticus` to [Du et al. (2024, `2403.09597`)](https://arxiv.org/abs/2403.09597), calibrated on **idealized spherical $N = 10^7 \to 10^4$ particle simulations** without `Rockstar` loss, artificial disruption, or outside-$R_{\rm vir}$ pre-infall stripping.
4. **Separation of the two pre-infall stripping mechanisms:** We explicitly separate (A) **parent-halo stripping of indirect infallers (sub-subhalos)** prior to main-host infall — which [Du et al. (2025, `2503.07728v2`, Sec. II–III)](https://arxiv.org/abs/2503.07728) confirm is **already modeled in full `Galacticus`** (and whose omission doubles `SatGen`'s `<50 kpc` amplitude, `twostage / w_eff=0 = 0.4928 ± 0.0294`) — from (B) **outside-$R_{\rm vir}$ tidal stripping and accretion shutoff** at $R \sim 1.4\text{–}2\,R_{\rm vir,host}$ ([Behroozi et al. 2014, `1310.2239`](https://arxiv.org/abs/1310.2239), cited by `Gannon+2025` Sec. IV.1; quantified in `Symphony` by `Nadler+2023` Sec. 5.1 as $M_{\rm peak} \approx 1.30\,M_{\rm acc}$), which `Galacticus` **does not** model. New paired `SatGen` tests of Mechanism B yield a minor **`0.982×`** (`-1.8%`) shift from smooth extended-NFW host gravity starting at $1.8\text{–}2.0\,R_{\rm vir}$, and **`0.825 ± 0.007×`** (outer-shell stripping along the Green+19 track) to **`0.780 ± 0.009×`** (full peak-mass rescaling upper bound) when imposing `Symphony`'s empirical $M_{\rm acc}/M_{\rm peak} = 0.77$ — a **secondary `~18–22%` effect** (`1.21–1.28×` if omitted), not a factor-of-2 driver (§3.5).
5. **No reconciled band or derived $\Sigma_{\rm sub}$ claimed:** We do **not** construct a reconciled overlap band, midpoint, or derived $\Sigma_{\rm sub}$ estimate. Published baselines remain $f_s\Sigma_{\rm sub} = (10.7 \pm 3.81)\times 10^{-3}\,\mathrm{kpc}^{-2}$ (`Galacticus`, Table 2) vs $5\text{–}6\times 10^{-3}\,\mathrm{kpc}^{-2}$ (`Symphony`, Table 3), while individual non-orthogonal effects pull in competing directions: `Symfind`/`Rockstar` (`1.15–2.20×` on `Symphony` at fixed $m_{\rm peak}$ in MW hosts, smaller at fixed $m_{\rm bound}$), artificial disruption (`1.0–2.8×` depending on radius/particle count), outside-$R_{\rm vir}$ pre-infall stripping (`0.78–0.98×` on `Galacticus`), and tidal-stripping calibration ([He, Han & Li 2025, `2408.04470`, Eq. 4](https://arxiv.org/abs/2408.04470) raises `SatGen`'s `<50 kpc` amplitude by **`1.58–1.83×`** to `17.24–19.97 × 10^-3 kpc^-2`). Reaching `<0.1 dex` requires direct matched analysis of `SymphonyGroup` `Rockstar`/`Symfind` catalogs.

---

## 2. Method, Code Validation, and Convergence

### 2.1 Reproduction Command
From the directory containing the submission scripts:
```bash
git clone https://github.com/shergreen/SatGen SatGen
(cd SatGen && git checkout 7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21)
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_satgen_budget.py && python3 plot_budget.py
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_extensions.py
```
Total runtime on 2 CPU cores (`OMP_NUM_THREADS=1`): **`2467.0 s` (`41m07s`)** for the primary 12-ensemble pipeline (`run_satgen_budget.py`), `~2 s` for plotting, and **`806.3 s` (`13m26s`)** for the targeted extension checks (`run_extensions.py`). `run_satgen_budget.py` copies `SatGen` to a sibling working directory `SatGen_fast` with only `cosmo.sigmaR` vectorized (`np.trapezoid`, 4096 points over $\ln k \in [-18, 12]$). Missing `cosmolopy`/`fast_histogram`/`lmfit` and removed `scipy.interpolate.interp2d` are handled by [cosmolopy_shim.py](cosmolopy_shim.py) (exact flat-$\Lambda$CDM growth cached from `scipy.integrate.quad` + Eisenstein & Hu 1998 transfer function).

### 2.2 Numba Kernel Verification Against Unmodified Python `SatGen`
[numba_satgen.py](numba_satgen.py) compiles the exact Parkinson+08 (Benson+21 parameters: $G_0=0.943, \gamma_1=-0.158, \gamma_2=0.0488, \gamma_3=0.202$) merger-tree loop, Zhao+09 concentration-from-MAH (`c2_Zhao09`), Li+2020 infall orbit sampler (`ZZLi2020`), Green & van den Bosch (2019) tidal mass transfer (`gvdb_mm` trilinear lookup), `King62` tidal radius, Chandrasekhar dynamical friction (`lnL_pref=0.75, lnL_type=0`) with RK4 orbital integration, and `evolve_sub_from_outer_numba` for extended-NFW pre-infall orbits starting outside $R_{\rm vir}$. `cfg.Mres` is explicitly reset to `None` after verification so `SatGen` never artificially floors stripped subhalo masses. Runtime checks in [satgen_budget_results.json](satgen_budget_results.json):

| Verification check | Result |
|---|---|
| `sigmaR(8 Mpc/h)` vectorized vs `scipy.integrate.quad` | `rel = 2.48e-7` |
| Numba `pch08_step_quantities` vs Python `UpdateGlobalVariables` (4 `(M0,z0)` states) | `max rel = 1.96e-7` |
| Numba `evolve_sub_numba` vs Python `ev.msub + orb.integrate` (8 random orbits, `m_final`) | `med = 3.51e-4`, `max = 1.55e-3` |
| Numba `evolve_sub_numba` vs Python (8 random orbits, `r_final`) | `med = 1.50e-4`, `max = 7.67e-3` |
| RK4 `1 substep` vs `4 substeps` (`dt <= 0.06 Gyr`, `max |Δm|/m`) | `2.15e-3` |
| `evolve_sub_from_outer_numba` (`r_start = 1.0 R_vir`) & `evolve_sub_ext_numba` (`M_*=0, df_mode=0`) vs `evolve_sub_numba` | `max rel = 0.0` (exact) |
| Limiting cases: zero stripping (`use_infall_mass=True`); `w_eff=0` identity; no disruption cut | `1.0000` / `1.0000` / `1.0000` |
| Merger-tree branch truncations / step caps (all 12 primary + 3 extension ensembles) | `0` / `0` (`max_br` up to `26,950`) |

### 2.3 Baseline Calibration Check Against `Gannon+2025`, `Du+2025`, and `Nadler+2023`
Our baseline (`Planck 2018`: $h=0.6736, \Omega_m=0.3153, \Omega_b=0.0493, \Omega_\Lambda=0.6847, \sigma_8=0.8111, n_s=0.9649$; $\log_{10} M_0 = 13.0, z_0 = 0.5, \psi_{\rm res}=10^{-5.0}, \phi_{\rm res}=10^{-4}$; two-stage parent-host stripping for indirect infallers) reproduces key benchmarks without free amplitude fitting:

| Quantity | `SatGen` (here) | Literature benchmark |
|---|---|---|
| $f_s \cdot \Sigma_{\rm sub}$ (`10–20 kpc`, $10^{13}\,M_\odot, z=0.5$, $10^{-3}\,\mathrm{kpc}^{-2}$) | $11.458 \pm 0.319$ (SE, 224 trees) | $10.7 \pm 3.81$ (scatter; `2501.17362` Table 2) |
| $f_s \cdot \Sigma_{\rm sub}$ (`<50 kpc`, $10^{13}\,M_\odot, z=0.5$, $10^{-3}\,\mathrm{kpc}^{-2}$) | $10.993 \pm 0.261$ (scatter $3.904$, $35.5\%$) | $3.81/10.7 = 35.6\%$ fractional scatter |
| Evolved slope $\alpha_b$ ($dN/dm_b$, $m_b \ge 10^8$) | $-1.966$ (trunc. Pareto bias $\approx -0.058$)* | $-1.94$ (`2501.17362` Table 2) |
| Mass scaling $k_1$ ($\log_{10} M_h = 12.5 \to 13.5$, $z=0.5$) | `0.325` | `0.37` (`2501.17362` Table 4, evolved) |
| Redshift scaling $k_2$ ($z = 0.0 \to 0.5$, Planck 2018 $10^{13.0}$) | `1.154` ($10^8$) / `1.188` ($9.9\times 10^8$) | `1.05` (`2501.17362` Table 4, evolved) |
| Direct fraction ($10^8 \le m_b < 3\times 10^8$, $<R_{\rm vir}$) | `36.1%` (224 trees; `35.6%` in 150 trees) | `46%` (`2503.07728` App. B, $m_b/M_h \sim 10^{-5}$) |
| $z=0$ Group $\tilde{N}_{\rm vir}$ (`Chin/10^13.12`, $m_b/M_h \ge 2.7\times 10^{-4}$) | $38.78 \pm 9.77$ (scatter, 64 trees) | $37 \pm 8$ (`2209.02675` Table 2, `SymphonyGroup`) |
| $z=0$ Group $N_{\rm vir}$ (`Chin/10^13.12`, $m_b \ge 9.9\times 10^8$) | $181.64 \pm 32.03$ (scatter, 64 trees) | $136 \pm 55$ (`2209.02675` Table 2; ratio `1.34×`) |

\* The simple Pareto MLE $-1/\langle \ln(m/m_{\rm lo})\rangle - 1$ over finite $[m_{\rm lo}, 10^{10}\,M_\odot]$ is biased steeper: for a true $\alpha_b = -1.94$, its exact expectation is $-1.998$ at $m_{\rm lo}=10^8$ and $-2.304$ at $m_{\rm lo}=9.9\times 10^8$, explaining our observed $-2.281$ at $9.9\times 10^8$ (implying true underlying slope $\approx -1.91$ to $-1.92$). Note also that $f_{s,10\text{–}20} = 0.0515$ and $\Sigma_{\rm sub,infall,10\text{–}20} = 222.5 \times 10^{-3}\,\mathrm{kpc}^{-2}$ differ individually from `2501.17362` ($0.0282$ and $387$) because our unevolved count tracks surviving subhalos referenced to $m_{\rm first}$ with $M_{\rm res}=10^8\,M_\odot$ (vs `Gannon+2025`'s $8\times 10^7\,M_\odot$ infall floor), whereas their invariant product $f_s\cdot\Sigma_{\rm sub}$ agrees within $+7.1\%$ ($0.20\sigma$ of host scatter).

### 2.4 Convergence Tables
Tree-count convergence (`psi_res = 10^-5.0`, `m_b >= 1e8`, stepping `56 -> 112 -> 150 -> 224`):

| $N_{\rm tree}$ | $N_{\rm vir}$ | $f_s\Sigma_{\rm sub}$ (`<50 kpc`, $10^{-3}$) | SE | $f_s\Sigma_{\rm sub}$ (`10–20 kpc`, $10^{-3}$) | $f_{s,50}$ |
|---:|---:|---:|---:|---:|---:|
| 56 | 1489.1 | 10.251 | 0.390 | 10.660 | 0.0692 |
| 112 | 1509.8 | 10.734 | 0.336 | 11.202 | 0.0718 |
| 150 | 1533.1 | 10.911 | 0.283 | 11.273 | 0.0732 |
| **224** | **1522.9** | **10.993** | **0.261** | **11.458** | **0.0731** |

Drift from `150 -> 224`: `+0.75%` (`<50 kpc`), `+1.64%` (`10–20 kpc`), `-0.67%` ($N_{\rm vir}$).

Mass-resolution convergence (stepping `10^-4.5 -> 10^-5.0 -> 10^-5.3`):

| $\psi_{\rm res}$ | $N_{\rm tree}$ | $N_{\rm vir}$ ($m_b\ge 9.9\times 10^8$) | $f_s\Sigma_{50}$ ($9.9\times 10^8$) | $N_{\rm vir}$ ($10^8$) | $f_s\Sigma_{50}$ ($10^8$) |
|---|---:|---:|---:|---:|---:|
| $10^{-4.5}$ | 64 | 164.30 | 9.995 | — | — |
| **$10^{-5.0}$** | **150** | **171.27** | **11.356** | **1533.1** | **10.911** |
| $10^{-5.3}$ (primary) | 24 | 172.46 | 11.457 | 1573.2 | 11.845 (SE $\approx 0.80$) |
| **$10^{-5.3}$ (expanded, [extensions_results.json](extensions_results.json))** | **48** | **172.92** | **11.287 ± 0.600** | **1552.5** | **11.408 ± 0.581** |

At $m_b \ge 9.9\times 10^8\,M_\odot$, stepping $\psi_{\rm res}: 10^{-4.5}\to 10^{-5.0}\to 10^{-5.3}$ (48 trees) shifts $f_s\Sigma_{50}$ by **`+13.62%` then `-0.61%`** ($N_{\rm vir}$: **`+4.24%` then `+0.96%`**). At $m_b \ge 10^8\,M_\odot$, expanding $\psi_{\rm res}=10^{-5.3}$ to 48 trees narrows the shift from $10^{-5.0}$ (224 trees: `10.993 ± 0.261`) to **`+3.78%`** ($0.65\sigma$ of the combined MC SE; $N_{\rm vir}$: `+1.94%`), confirming clean mass-resolution convergence.

---

## 3. Factor-by-Factor Discrepancy Decomposition

![Individual Discrepancy Factors and Unreconciled Model Variations](fig_discrepancy_budget.png)

### 3.1 Sample Precision, Unmatched Fig. 5 Check, Cosmology, Host Mass, and Selection

**1. Expected precision of a 49-host sample (`SatGen`, not a `Galacticus`–`Symphony` test):**
Across 224 `SatGen` baseline hosts ($10^{13.0}\,M_\odot, z=0.5$), single-host fractional scatter is large (`35.5%` in `<50 kpc` at $m_b \ge 10^8\,M_\odot$, `45.1%` at $m_b \ge 9.9\times 10^8\,M_\odot$; `16.8%` and `19.7%` in `<R_vir`), confirming `Gannon+2025`'s observation that individual hosts overlap within $1\sigma$ halo-to-halo scatter. Under this same `SatGen` scatter, the **expected fractional standard error of a 49-host ensemble mean** ($\sigma_{\rm host}/\sqrt{49}$) is:

| Aperture & mass cut (`SatGen`, 224 hosts) | Mean per host | $1\sigma$ host scatter | Fractional scatter | Expected 49-host mean SE (frac) |
|---|---:|---:|---:|---:|
| `<50 kpc`, $m_b \ge 10^8\,M_\odot$ | 90.635 | 32.191 | 35.5% | 4.599 (**5.07%**) |
| `<50 kpc`, $m_b \ge 9.9\times 10^8\,M_\odot$ | 9.746 | 4.397 | 45.1% | 0.628 (**6.44%**) |
| `<R_vir`, $m_b \ge 10^8\,M_\odot$ | 1522.85 | 256.38 | 16.8% | 36.63 (**2.41%**) |
| `<R_vir`, $m_b \ge 9.9\times 10^8\,M_\odot$ | 169.96 | 33.43 | 19.7% | 4.78 (**2.81%**) |

Thus, if `Galacticus` and `Symphony` have comparable host-to-host scatter, a 49-host ensemble mean has $\sim 5\text{–}6.5\%$ sampling precision in `<50 kpc` and $\sim 2.4\text{–}2.8\%$ in `<R_vir` — far smaller than a factor-of-two offset. Adding `SymphonyGroup`'s actual $0.10\,\mathrm{dex}$ host-mass spread ($\log_{10} M_h \sim \mathcal{N}(12.86, 0.10^2)$, 64 Chinchilla hosts at $z=0.5$, [extensions_results.json](extensions_results.json)) raises the 49-host fractional SE at fixed $m_b \ge 9.9\times 10^8\,M_\odot$ to **`4.09%`** in `<R_vir` (`28.6%` per host), **`6.75%`** in `<50 kpc` (3 projections, `47.3%` per host), and **`8.18%`** for a single projection (`57.3%` per host, skewness `+1.74`, closely matching Fig. 5's `59.5%` Symphony scatter); at fixed $m_b/M_h \ge 1.37\times 10^{-4}$, normalizing by $M_h$ restores `<R_vir` precision to **`2.46%`** (`17.2%` per host; `<50 kpc`: `7.08%` 3-proj / `7.67%` 1-proj). A 20,000-draw null bootstrap of the two-sample Welch $t$-statistic ($N_1=224$ vs $N_2=49$) on this skewed single-projection count distribution yields $P(|t|>2)=0.0542$, $P(|t|>3)=0.0067$, and $\max|t|=5.33$, confirming only mild tail thickening at moderate $|t|$. However, these `SatGen`-only numbers do **not** test the `Galacticus`–`Symphony` difference.

**2. Provisional secondary check on `Gannon et al. (2025)` Fig. 5 (unmatched published samples):**
Because raw `SymphonyGroup` catalogs are access-gated, we cannot run a matched-definition significance test. As a transparent check on the **published unmatched comparison**, we vector-extracted the plotted `Symphony / Galacticus` means and shaded bands from `2501.17362v2` Fig. 5 (page 10). Checking the central-galaxy ratio panel against the upper-panel `Galacticus` DMO scatter confirms within $\sim 5\%$ that the ratio-panel shaded half-width equals $1\sigma$ per-host scatter of the numerator divided by the `Galacticus` DMO mean (and at $m/M_h = 1.84\times 10^{-4}$ in `<R_vir`, Symphony's fractional band half-width `0.118/0.599 = 19.7%` independently matches `Nadler+2023` Table 2's `SymphonyGroup` fractional host-to-host scatter `8/37 = 21.6%`). Assuming independent samples of $N_{\rm gal}=224$ and $N_{\rm sym}=49$ hosts, a two-sample Welch $t$-test across the four lowest resolved bins gives:

| Panel (`Gannon+25` Fig. 5) | $m/M_h$ | `Sym/Gal` mean | `Sym` $1\sigma$ band hw | `Gal` rel $1\sigma$ | Welch $t$ ($\text{df}$) |
|---|---:|---:|---:|---:|---:|
| Entire virial volume | $1.84\times 10^{-4}$ | **0.599** | 0.118 | 0.123 | `21.38` (`72.6`) |
| Entire virial volume | $5.12\times 10^{-4}$ | **0.606** | 0.181 | 0.186 | `13.73` (`71.9`) |
| Entire virial volume | $1.42\times 10^{-3}$ | **0.621** | 0.207 | 0.270 | `10.94` (`87.8`) |
| Entire virial volume | $3.96\times 10^{-3}$ | **0.628** | 0.318 | 0.435 | `6.90` (`92.0`) |
| Inner `50 kpc` projected | $1.84\times 10^{-4}$ | **0.444** | 0.264 | 0.439 | `11.64` (`114.6`) |
| Inner `50 kpc` projected | $5.12\times 10^{-4}$ | **0.481** | 0.399 | 0.707 | `7.01` (`124.0`) |
| Inner `50 kpc` projected | $1.42\times 10^{-3}$ | **0.518** | 0.696 | 1.113 | `3.88` (`109.4`) |
| Inner `50 kpc` projected | $3.96\times 10^{-3}$ | **0.334** | 0.851 | 1.640 | `4.07` (`138.1`) |

Two findings stand out: (i) in Fig. 5's virial ratio panel, `Symphony / Galacticus` is **`0.60–0.63`** ($\sim 40\%$ fewer, i.e., `~1.67×`), rather than `0.40` (`2.5×`) as loosely phrased in `2501.17362` Sec. IV.1 text, whereas `<50 kpc` is genuinely `0.44–0.52` (`~2×`); (ii) *Caveats*: the Fig. 5 caption does not explicitly specify the ratio-band construction, and the two samples are **not matched** in host mass ($10^{13.0}$ vs $10^{12.86}\,M_\odot$), cosmology, or environmental isolation, so this is a provisional check on the published figure rather than a formal matched-sample significance test.

**3. Cosmology, actual $z=0.5$ host mass, and host-concentration selection (`SatGen`, measured here):**
`SymphonyGroup` ([Nadler et al. 2023, `2209.02675`](https://arxiv.org/abs/2209.02675), Table 1 note & Sec. 2.2.3) consists of 49 hosts in Chinchilla cosmology ($h=0.70, \Omega_m=0.286, \Omega_\Lambda=0.714, \sigma_8=0.82, n_s=0.96$, $m_p=3.3\times 10^6\,M_\odot$, $\epsilon=360\,\mathrm{pc}/h$, $M_{\rm sub,min}=9.9\times 10^8\,M_\odot$) selected at $z=0.5$ with virial mass **$10^{12.86 \pm 0.10}\,M_\odot$** (growing to $10^{13.12 \pm 0.11}\,M_\odot$ at $z=0$), subject to an isolation cut (no halo $>10^{13}\,M_\odot\,h^{-1}$ within $3\,\mathrm{Mpc}\,h^{-1}$ at $z=0$; 69% of parent-box halos pass).
- **Pure cosmology (`Planck18` vs `Chinchilla` at fixed $10^{13.0}\,M_\odot, z=0.5$):** `base / sym_Chin_13p00` = **`1.016`** (`<50 kpc`, $m_b \ge 9.9\times 10^8$; `0.985` at $\ge 10^8$) and **`1.023`** (`<R_vir`, $\ge 9.9\times 10^8$; `1.015` at $\ge 10^8$) — negligible ($\lesssim 2\%$).
- **Cosmology + actual $z=0.5$ host mass (`Planck18/10^13.0` vs `Chinchilla/10^12.86` at $z=0.5$):**
  - At **fixed physical $m_b \ge 9.9\times 10^8\,M_\odot$** (relevant to `Gannon+25` Table 3's $f_s\Sigma_{\rm sub}$ if Symphony is not rescaled from $10^{12.86}$ to $10^{13.0}$): `base / sym_Chin_12p86` = **`1.217×`** in `<50 kpc` (`1.165×` at $\ge 10^8\,M_\odot$, consistent with $(10^{0.14})^{0.37}=1.13\times$ within MC SE) and **`1.398×`** in `<R_vir` (`1.406×` at $\ge 10^8$, matching $10^{0.14}=1.38\times$). Thus, comparing unscaled $10^{13.0}\,M_\odot$ `Galacticus` to $10^{12.86}\,M_\odot$ `SymphonyGroup` moves the ratio in the **same direction** as the published excess by $\sim 15\text{–}22\%$ in `<50 kpc` and $\sim 40\%$ in `<R_vir`.
  - At **fixed sub-to-host ratio $m_b/M_h \ge 1.37\times 10^{-4}$** (relevant to `Gannon+25` Fig. 5, where the x-axis is $m/M_h$): `N_vir` ratio = **`0.988×`** (self-similar), while raw `<50 kpc` count ratio `N_50` = **`0.893×`** (slightly below unity because fixed $m/M_h$ probes a $1.38\times$ higher physical subhalo mass in the $10^{13.0}$ host, scaling as $M_h^{k_1 - 0.94} \approx M_h^{-0.57}$).
- **Host concentration selection:** Comparing top vs bottom host-concentration quartiles across 224 trees ($c_{\rm host} \ge 7.77$ vs $\le 5.49$) gives $N_{50} = 65.91$ vs $121.79$ (`ratio = 0.541`). However, `Nadler+2023` (Sec. 3.2 & Fig. 3) show that `SymphonyGroup`'s isolation cut slightly *lowers* host concentration relative to average cosmological halos (consistent with Erebos isolated hosts via KS test $p > 0.01$), which would *increase* rather than suppress Symphony's subhalo abundance; only an extreme high-concentration bias could cause a factor-of-2 drop.

### 3.2 Halo Finder: `Symfind` vs `Rockstar` (`2308.10926`, major contributor)
[Mansfield et al. (2024, `2308.10926`, v2 May 2026)](https://arxiv.org/abs/2308.10926) ran particle-tracking `Symfind` alongside `Rockstar + consistent-trees` (RCT) on `Symphony` ($n_{\rm peak} > 300$). In **`SymphonyMilkyWay`** at fixed $m_{\rm peak}$ (Sec. V.1, Fig. 10):
- Within $R_{\rm vir}$: `Symfind` recovers **`15%–40%`** more subhalos (`1.15–1.40×`, $\alpha_{\rm sym}-\alpha_{\rm RCT}=-0.04$).
- Within $R_{\rm vir}/4$: `Symfind` recovers **`35%–120%`** more subhalos (`1.35–2.20×`, $\alpha_{\rm sym}-\alpha_{\rm RCT}=-0.11$).
- At $8\times$ higher resolution (`SymphonyMilkyWayHR`, Sec. V.1 & App. G), `Symfind` gains **`25%–130%`** within $R_{\rm vir}$ (`60%` to `>250%` within $R_{\rm vir}/4$), and increasing resolution raises `Symfind` abundances by `~20%` ($R_{\rm vir}$) / `~50%` ($R_{\rm vir}/4$) while RCT *decreases* by `5%–10%` (false convergence).

**Two critical caveats:** (1) Sec. V.1 reports curves for `SymphonyMilkyWay`, not separately for `SymphonyGroup` (extrapolating relies on App. F showing survival depends primarily on $n_{\rm peak}$ across $m_p = 5.0\times 10^4$ to $2.2\times 10^8\,M_\odot$); (2) Sec. VI (Fig. 12) shows that $m_{\rm peak}$-selected samples are more heavily stripped than present-day $m_{\rm bound}$-selected samples, so the `Symfind`/`Rockstar` boost at fixed $m_{\rm bound}$ is **smaller** than at fixed $m_{\rm peak}$ by an amount that cannot be measured without the gated `SymphonyGroup` catalogs.

### 3.3 Artificial Disruption & Resolution Floor (`2206.01842` vs `2408.04470` + `SatGen` toggles)
- **300-particle mass threshold:** `SymphonyGroup`'s $m_{\rm sub,min} = 9.9\times 10^8\,M_\odot$ is $\sim 10\times$ above $10^8\,M_\odot$. Normalized as $f_s\cdot\Sigma_{\rm sub}$ using $\alpha_b = -1.94$, cutting at $9.9\times 10^8$ leaves the amplitude essentially unchanged (`1.041×` in `<50 kpc`, `0.963×` in `10–20 kpc`), while lowering raw $N_{\rm vir}$ to `11.17%`.
- **Artificial disruption in the 100–300 particle regime:** [Benson & Du (2022, `2206.01842`, Sec. 3.2)](https://arxiv.org/abs/2206.01842) calibrated finite-resolution artificial cores to `Caterpillar LX14` ($m_p = 2.9845\times 10^4\,M_\odot$) and found that at **100 particles** ($3\times 10^6\,M_\odot$), subhalo abundance is suppressed by **`1.8×` at $0.10\,r_v$** and **`2.8×` at $0.02\,r_v$** (vs negligible at $3{,}300$ particles). Conversely, [He, Han & Li (2025, `2408.04470`, Sec. IV.1 & VI)](https://arxiv.org/abs/2408.04470) analyzed `Aquarius` with `HBT+` and argued that most apparent disruptions reflect physical high-$z$ sub-subhalo pre-processing/mergers rather than numerical disruption.
- **Inner-radius & surviving-fraction cuts (`SatGen`, [disruption_toggles.csv](disruption_toggles.csv)):** Removing subhalos with $r_{\min} < 0.02\,r_v$ barely changes the amplitude (`0.995×`), whereas cutting $r_{\min} < 0.05\,r_v$ reduces `10–20 kpc` to **`0.865×`** (`<50 kpc`: `0.943×`, `<R_vir`: `0.987×`) and $r_{\min} < 0.10\,r_v$ lowers `10–20 kpc` to **`0.603×`** (`<50 kpc`: `0.697×`, `<R_vir`: `0.917×`). Removing heavily stripped remnants with $m_b/m_{\rm in} < 0.01 / 0.05 / 0.10$ suppresses `<50 kpc` to **`0.974 / 0.872 / 0.778×`** (`10–20 kpc`: **`0.963 / 0.852 / 0.752×`**). Artificial disruption and finder loss at small pericenters and low $m_b/m_{\rm in}$ can therefore produce `~1.3–2.0×` suppression in strong-lensing projection while changing `<R_vir` by `<10–25%`.

![Projected Radial Profile, Disruption Toggles, and Convergence](fig_toggles_convergence.png)

### 3.4 Semi-Analytic Model Calibration Switch (`Yang+20` → `Du+24`, plus `He+25` Eq. 4)
- `2209.02675` (Sec. 5.3) found only $\approx 25\%$ excess over `Symphony` because `Galacticus` used **Yang et al. (2020)** calibrated to `Caterpillar` (`Rockstar`, cosmological context, finite resolution).
- `2501.17362` (Sec. II.1) switched to [Du et al. (2024, `2403.09597`)](https://arxiv.org/abs/2403.09597), calibrated to **idealized $N=10^7 \to 10^4$ particle** runs (fitting tracks for $m_b/m_0 > 10^{-3}$).
- Meanwhile, [He, Han & Li (2025, `2408.04470`, Eq. 4)](https://arxiv.org/abs/2408.04470) found that **even `SatGen`** (DASH-calibrated) *underpredicts* `HBT+` surviving bound masses in `Aquarius`, fitted by $m_{\rm satgen}^{\rm corr}/m_{\rm peak} = (m_{\rm satgen}/m_{\rm peak})^{0.65}$ (approximately $\alpha \to 0.65\alpha$). Testing both directly in `SatGen` **raises** evolved $f_s\Sigma_{\rm sub}$ in `<50 kpc` by **`1.58×`** (`alpha*0.65`, to `17.24 × 10^-3 kpc^-2`) to **`1.83×`** (`exp=0.65`, to `19.97 × 10^-3 kpc^-2`; `1.415×` in $N_{\rm vir}$)! Conversely, strengthening stripping (`exp=1.30`) lowers `<50 kpc` to `7.54 × 10^-3 kpc^-2` (`0.69×`). Calibration uncertainty alone therefore spans roughly a factor of `1.6–1.8×` *above* baseline `SatGen`/`Galacticus`, preventing any tight reconciled amplitude without direct calibration against particle-tracking (`Symfind`/`HBT+`) Group zoom-ins.

### 3.5 Pre-Infall Stripping: Separating Parent-Halo Stripping (Mechanism A) from Outside-$R_{\rm vir}$ Stripping (Mechanism B)

Two physically distinct processes are frequently conflated under "pre-infall stripping" and must be evaluated separately:

#### Mechanism A: Tidal stripping of indirect infallers (sub-subhalos) inside an intermediate parent halo (ALREADY modeled in full `Galacticus`)
Before entering the main $10^{13}\,M_\odot$ host at $z_{\rm rec}$, higher-order ($\text{order} \ge 2$) subhalos orbit inside a smaller parent halo since $z_{\rm first} > z_{\rm rec}$. [Du et al. (2025, `2503.07728v2`, Sec. II–III)](https://arxiv.org/abs/2503.07728) confirm that the **full-physics `Galacticus` model** (the same framework used in `Gannon+2025`) **already models this parent-halo tidal evolution** forward from the merger-tree leaves. Their effective-infall-redshift prescription ($z_{\rm infall,eff} = w\,z_{\rm first} + (1-w)\,z_{\rm rec}$ with $w=0.25$, Eq. 18) and its `0.7×` infall-amplitude rescaling are an emulator correction mapping a simplified direct-infaller proxy (`pyHalo`) back down to **full `Galacticus`** — they do **not** represent an unmodeled deficit in `Gannon+2025`'s `Galacticus` runs.

Our 32-tree paired `SatGen` toggle ([preinfall_comparison.csv](preinfall_comparison.csv)) quantifies Mechanism A (with delta-method paired ratio SEs):

| Mechanism A mode (32 paired trees) | $N_{\rm vir}$ | $f_s\Sigma_{50}$ ($10^{-3}$) | $f_s\Sigma_{10\text{–}20}$ ($10^{-3}$) | Ratio `<50 kpc` vs `w=0` | Ratio $N_{\rm vir}$ vs `w=0` | Indirect frac `<50` |
|---|---:|---:|---:|---:|---:|---:|
| `w_eff = 0.00` (unstripped at $z_{\rm rec}$) | 3621.6 | 21.273 | 22.330 | `1.0000` | `1.0000` | 0.826 |
| `w_eff = 0.25` (`Du+25` Eq. 18 proxy) | 2253.4 | 18.163 | 18.750 | `0.8538 ± 0.0649` | `0.6222 ± 0.0212` | 0.797 |
| `w_eff = 0.50` | 1747.3 | 15.787 | 17.287 | `0.7421 ± 0.0629` | `0.4825 ± 0.0211` | 0.766 |
| `w_eff = 1.00` (start at $z_{\rm first}$ in main host) | 1314.9 | 12.902 | 14.508 | `0.6065 ± 0.0508` | `0.3631 ± 0.0192` | 0.714 |
| `twostage_parent_strip` (baseline) | 1436.9 | 10.483 | 11.139 | `0.4928 ± 0.0294` | `0.3968 ± 0.0169` | 0.647 |
| `direct_only_order1` | 584.2 | 3.697 | 3.948 | `0.1738 ± 0.0230` | `0.1613 ± 0.0139` | 0.000 |

Moving `w_eff = 0 -> 0.25` reproduces `Du+2025` footnote 5 (depositing subhalos at smaller $R_{\rm vir}(z_{\rm eff})$ partially offsets stronger stripping in projection: `0.854×` in `<50 kpc` vs `0.622×` in $N_{\rm vir}$), while full two-stage parent-halo stripping (`twostage_parent_strip`) matches `Gannon+2025` Table 2 (`11.14` vs `10.7`) and cuts `w=0` in half (`0.493×`). Higher-order ($\text{order}\ge 2$) subhalos supply `66.2%` of `<50 kpc` subhalos (`all/direct = 2.931×` in `<50 kpc`, `2.562×` in `<R_vir`). Because full `Galacticus` already incorporates Mechanism A, this toggle does **not** justify applying a reduction to `Gannon+2025`'s `Galacticus` prediction.

#### Mechanism B: Tidal stripping & accretion shutoff outside the host's virial radius (OMITTED in `Galacticus`)
When [Gannon et al. (2025, Sec. IV.1)](https://arxiv.org/abs/2501.17362) state that *"Our `galacticus` model does not include a model of pre-infall tidal stripping [66]"*, reference `[66]` is [Behroozi et al. (2014, `1310.2239`)](https://arxiv.org/abs/1310.2239), which shows that infalling halos cease smooth accretion and reach peak mass at median distance $1.8^{+2.3}_{-1.0}\,R_{\rm vir,host}$ (near the $\sim 1.4\,R_{\rm vir,host}$ Hill-radius boundary) before slowly losing mass outside $R_{\rm vir,host}$. [Nadler et al. (2023, `2209.02675`, Sec. 5.1)](https://arxiv.org/abs/2209.02675) directly quantify this difference between `Symphony` and `Galacticus`: in `Symphony`, $M_{\rm peak,sub}$ is typically **$\approx 30\%$ higher than $M_{\rm acc,sub}$** ($M_{\rm acc}/M_{\rm peak} \approx 1/1.30 = 0.77$) and occurs $\approx 2\,\mathrm{Gyr}$ before virial crossing across all suites, whereas `Galacticus` sets $M_{\rm acc,sub} \equiv M_{\rm peak,sub}$.

To quantify Mechanism B independently of Mechanism A, we added three controlled paired tests on the exact same 32 baseline merger trees ([outside_rvir_preinfall.csv](outside_rvir_preinfall.csv)):
- **B2 (Dynamical extended-NFW infall from $1.8\,R_{\rm vir}$ or $2.0\,R_{\rm vir}$):** Back-integrates each infalling orbit from $R_{\rm vir}$ out to $1.8\,R_{\rm vir}$ ($\Delta t \le 2.0\,\mathrm{Gyr}$) or $2.0\,R_{\rm vir}$ ($\Delta t \le 2.5\,\mathrm{Gyr}$) in the growing host's extended NFW potential, then evolves forward with `King62` stripping enabled outside $R_{\rm vir}$.
- **B1a (Empirical outer-shell pre-stripping on the Green+19 tidal track):** Enforces `Symphony`'s measured $M_{\rm acc}/M_{\rm peak} = 0.77$ (plus brackets `0.85` and `0.65`) at first virial crossing while preserving each subhalo's peak NFW inner density profile (`ma, c_sub, rh_sub_init`).
- **B1b (Full peak-mass rescaling upper bound):** Rescales $m_a \to 0.77\,m_a$ and $r_h \to 0.77^{1/3}\,r_h$ (representing early accretion shutoff at $1.8\,R_{\rm vir}$ preventing growth of the final $30\%$ of halo mass altogether; analytic expectation $0.77^{0.94} = 0.782$).

| Mechanism B mode (32 paired trees) | $N_{\rm vir}$ | $f_s\Sigma_{50}$ ($10^{-3}$) | Ratio `<50 kpc` vs base | Ratio $N_{\rm vir}$ vs base | Ratio `10–20` | Med. $m(R_{\rm vir})/m_{\rm peak}$ |
|---|---:|---:|---:|---:|---:|---:|
| `baseline_no_outside_strip` | 1436.9 | 10.483 | `1.0000` | `1.0000` | `1.0000` | `1.0000` |
| `B2_extNFW_1p8Rvir` (smooth NFW) | 1416.4 | 10.300 | `0.9825 ± 0.0066` | `0.9857 ± 0.0012` | `0.9971` | `0.9945` |
| `B2_extNFW_2p0Rvir` (smooth NFW) | 1415.0 | 10.296 | `0.9822 ± 0.0069` | `0.9848 ± 0.0014` | `1.0019` | `0.9945` |
| `B1a_track_fpre_0p85` (outer strip) | 1287.5 | 9.321 | `0.8892 ± 0.0069` | `0.8960 ± 0.0020` | `0.9102` | `0.85` |
| **`B1a_track_fpre_0p77`** (`Nadler+23`) | **1201.0** | **8.644** | **`0.8246 ± 0.0069`** | **`0.8358 ± 0.0023`** | **`0.8478`** | **`0.77`** |
| `B1a_track_fpre_0p65` (stronger) | 1059.3 | 7.590 | `0.7240 ± 0.0081` | `0.7372 ± 0.0027` | `0.7458` | `0.65` |
| **`B1b_fullscale_fpre_0p77`** (shutoff) | **1146.8** | **8.171** | **`0.7795 ± 0.0086`** | **`0.7981 ± 0.0023`** | **`0.8005`** | **`0.77`** |

Three clear conclusions emerge: (1) Smooth spherical NFW host tides outside $R_{\rm vir}$ strip `<1%` of mass before virial crossing (`0.982–0.986×`), confirming that large-scale environmental tides and accretion shutoff drive the $\sim 23\%$ pre-infall mass drop seen in cosmological simulations (`Behroozi+2014`, `Nadler+2023`); (2) Imposing `Symphony`'s measured $M_{\rm acc}/M_{\rm peak} = 0.77$ lowers evolved subhalo abundances by **`17.5%`** (`0.8246 ± 0.0069×`, outer-shell track) to **`22.1%`** (`0.7795 ± 0.0086×`, full shutoff rescaling) in `<50 kpc` (`16.4%–20.2%` in `<R_vir`), corresponding to a **`1.21–1.28×`** excess when omitted; (3) Mechanism B is therefore a genuine but **secondary** contributor (~18–22%), far smaller than a factor of 2. Independent 32-tree robustness checks ([physics_toggles.csv](physics_toggles.csv)) further confirm that (a) adding realistic per-subhalo scatter to $f_{\rm pre}$ ($\mathcal{N}(0.77, 0.15^2)$ clipped to $[0.35, 1.0]$) shifts `<50 kpc` to **`0.8316 ± 0.0076×`** (`0.8291 ± 0.0020×` in `<R_vir`), within `1.2%` of the uniform `0.8433 ± 0.0069×` test on the same trees, and (b) restricting Mechanism B strictly to direct infallers reduces the shift to **`0.9535 ± 0.0058×`** in `<50 kpc` (`0.9364 ± 0.0029×` in `<R_vir`), showing that most of the `~17%` shift arises from pre-stripping indirect infallers before parent-halo entry.

### 3.6 Central Galaxy, Dynamical Friction, and Late-2026 Lensing Context
- **Central massive elliptical (`2501.17362` Sec. III.3 & direct `SatGen` Hernquist test):** `Gannon+2025` report suppression of `~15%` (`0.85×`) in `10–20 kpc`, `~10%` in `<50 kpc`, and `<5%` (`0.95×`) in `<R_vir`. Independently embedding an evolving Hernquist central elliptical ($M_* = 2.0\times 10^{11}\,M_\odot, a_H = 5.3\,\mathrm{kpc}$ at $z=0.5$, without adiabatic halo contraction) into `SatGen` on 32 paired trees ([physics_toggles.csv](physics_toggles.csv)) directly reproduces all three apertures within 1.5 percentage points: **`0.8639×`** (`-13.6%`) in `10–20 kpc`, **`0.8969 ± 0.0117×`** (`-10.3%`) in `<50 kpc`, and **`0.9530 ± 0.0019×`** (`-4.7%`) in `<R_vir` — confirming that central-galaxy stripping is minor relative to the DMO discrepancy.
- **Dynamical friction (`Du+2025` Sec. II.1.3 & `Gannon+2025` Sec. IV.1 open check):** Switching from `SatGen`'s $\ln\Lambda = 0.75\ln(M_h/m_{\rm sub})$ to `Du+2025`'s fixed $\ln\Lambda = 4.0$ shifts abundances by only **`+1.3%`** in `<R_vir` (`1.0129 ± 0.0019×`) and **`+3.8%`** in `<50 kpc` (`1.0382 ± 0.0101×`), while turning dynamical friction off completely raises abundances by **`+11.0%`** in `<R_vir` (`1.1099 ± 0.0040×`) and **`+14.9%`** in `<50 kpc` (`1.1488 ± 0.0131×`; [physics_toggles.csv](physics_toggles.csv)). Thus, DF prescription differences contribute `<4%`.
- **Late-2025/2026 lensing papers:** [Gilman et al. (`2511.07513`)](https://arxiv.org/abs/2511.07513) and [Keeley/Gilman et al. (`2606.05277`)](https://arxiv.org/abs/2606.05277) continue to treat `Galacticus` and `Symphony` as separate priors; `2606.05277` infers $\Sigma = 1.7_{-1.2}^{+2.6}\times 10^7\,M_\odot\,\mathrm{kpc}^{-2}$ (`95%` CL, $f_{\rm sub}=3.2_{-2.3}^{+5.1}\%$). [Zhang et al. (`2610.31881`, App. C)](https://arxiv.org/abs/2610.31881) compares `SatGen` against `pyHalo` (both semi-analytic) rather than reconciling `Galacticus` with `Symphony`.

---

## 4. Why No Reconciled Band Is Claimed & Path to `<0.1 dex`

We deliberately omit any reconciled $f_s\cdot\Sigma_{\rm sub}$ band, midpoint, or derived $\Sigma_{\rm sub}$ because:
1. **Gated raw `SymphonyGroup` catalogs (primary blocker):** Credentials for `s3df.slac.stanford.edu/data/kipac/symphony/` require submitting a Google Form (not bypassed). Without direct catalog access, we cannot run a matched-definition significance test, measure `Symfind`-vs-`Rockstar` on `SymphonyGroup` at **fixed $m_{\rm bound}$** (rather than extrapolating `SymphonyMilkyWay` at fixed $m_{\rm peak}$), or verify exact host-mass and concentration matching at $z=0.5$.
2. **Competing, non-orthogonal systematic effects:** While outside-$R_{\rm vir}$ pre-infall stripping (`0.78–0.82×` for `Nadler+23`'s $M_{\rm peak}/M_{\rm acc}=1.30$) and unscaled host-mass mismatch (`1.22×` at fixed $m_b$) push `Galacticus` closer to `Symphony`, the `He+2025` `HBT+` calibration test raises `SatGen` by **`1.58–1.83×`** (`17.24–19.97 × 10^-3 kpc^-2`), and `Symfind`/`Rockstar` overlaps physically with artificial disruption. Multiplying or intersecting ad-hoc brackets across non-orthogonal factors would produce an arbitrary interval rather than a model-derived constraint.
3. **Additional `SatGen` modeling caveats:** `SatGen` uses DASH-calibrated `Green+19` spherical NFW evolution rather than `Du+24`'s `Galacticus` code (second-order tidal heating + adiabatic contraction around the central elliptical); Stage 1 skips parent-halo stripping for $\text{order}\ge 3$ subhalos whose `order=1` ancestor does not exist at $z_{\rm first}$; and Stage 2 draws fresh uncoupled `ZZLi2020` orbits.

## 5. Deliverables & Data Files
- [numba_satgen.py](numba_satgen.py), [cosmolopy_shim.py](cosmolopy_shim.py), [run_satgen_budget.py](run_satgen_budget.py), [run_extensions.py](run_extensions.py), [plot_budget.py](plot_budget.py)
- [satgen_budget_results.json](satgen_budget_results.json), [extensions_results.json](extensions_results.json), [disruption_toggles.csv](disruption_toggles.csv), [preinfall_comparison.csv](preinfall_comparison.csv), [outside_rvir_preinfall.csv](outside_rvir_preinfall.csv), [physics_toggles.csv](physics_toggles.csv), [radial_profile.csv](radial_profile.csv)
- [fig_discrepancy_budget.png](fig_discrepancy_budget.png), [fig_toggles_convergence.png](fig_toggles_convergence.png)
