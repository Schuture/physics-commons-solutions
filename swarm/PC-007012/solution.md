# PC-007012: Projected CDM Subhalo Abundance Near Strong Lenses and the Galacticus–Symphony Discrepancy

**Verdict:** `partial` (rigorous quantitative decomposition and `SatGen` reproduction of the `Galacticus` amplitude, scalings, host-sample significance, and controlled toggles; exact `<0.1 dex` reconciliation on matched hosts remains blocked because raw `SymphonyGroup` `Rockstar` and `Symfind` catalogs are password-gated behind a Google Form at `s3df.slac.stanford.edu/data/kipac/symphony/`).

---

## 1. Executive Summary

At $M_{\rm host} = 10^{13}\,M_\odot$ and $z = 0.5$, [Gannon et al. (2025, `2501.17362`)](https://arxiv.org/abs/2501.17362) report an evolved projected subhalo mass function normalization of $f_s \cdot \Sigma_{\rm sub} = (10.7 \pm 3.81) \times 10^{-3}\,\mathrm{kpc}^{-2}$ in a $10\text{–}20\,\mathrm{kpc}$ annulus (Table 2; $\Sigma_{\rm sub} = 387 \pm 71.2 \times 10^{-3}\,\mathrm{kpc}^{-2}$, $f_s = 0.0282 \pm 0.0105$, $\alpha = -1.93$, $\alpha_b = -1.94$), nearly **$2\times$** higher than `SymphonyGroup` ($5\text{–}6 \times 10^{-3}\,\mathrm{kpc}^{-2}$, Table 3) within $50\,\mathrm{kpc}$ projected and **$\sim 2.5\times$** higher over the full virial volume (Sec. IV.1, Fig. 5; `Symphony` $\approx 40\%$ of `Galacticus`).

Using a verified, Numba-accelerated exact implementation of `SatGen` (commit `7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21`) combined with verbatim audited results from opened papers through late 2026, we obtain:

1. **Statistical significance (YES — overwhelming for ensemble means, though single hosts overlap):** Because of $\sim 36\%$ single-host scatter in `<50 kpc` ($35.5\%$ here vs $35.6\%$ in `2501.17362` Table 2; $66.9\%$ in `10–20 kpc` at $m_b \ge 10^9\,M_\odot$), an *individual* host at half the mean is only **`1.41σ`** (`0.5/0.355`), matching `Gannon+2025`'s statement that the two agree within halo-to-halo scatter. For the **49-host ensemble mean** (`SymphonyGroup`'s size), however, a factor-of-$2$ drop is excluded at **$9.85\sigma$** (1-sample $z$-test, `<50 kpc`, $m_b \ge 10^8\,M_\odot$, $p_{\rm bootstrap} < 5\times 10^{-5}$ over 20,000 draws; **2-sample**: $6.97\sigma$ for 49v49 equal-variance, $8.93\sigma$ for 224v49 equal-variance, $14.39\sigma$ for 224v49 scaled-variance with $\sigma_{\rm sym}=0.5\,\sigma_{\rm gal}$), **$8.40\sigma$** (1-sample, `10–20 kpc`), and **$9.11\sigma$** (1-sample, `<50 kpc`, $m_b \ge 9.9\times 10^8\,M_\odot$); the $2.5\times$ virial deficit is **$24.95\sigma$** ($m_b \ge 10^8$) and **$21.37\sigma$** ($m_b \ge 9.9\times 10^8$, 1-sample).
2. **Why `2501.17362` ($2.5\times$) jumped above `2209.02675` ($1.25\times$):** [Nadler et al. (2023, `2209.02675`, Sec. V.1 & V.3)](https://arxiv.org/abs/2209.02675) calibrated `Galacticus` to **Yang et al. (2020)** on `Caterpillar` (a cosmological zoom-in run with `Rockstar`, finite resolution, and artificial disruption), leaving only an $\approx 25\%$ excess over `Symphony`. [Gannon et al. (2025, `2501.17362`, Sec. II.1)](https://arxiv.org/abs/2501.17362) **switched `Galacticus`** to [Du et al. (2024, `2403.09597`)](https://arxiv.org/abs/2403.09597), calibrated on **idealized spherical $N = 10^7 \to 10^4$ particle simulations** with no `Rockstar` loss, no artificial disruption, and no cosmological pre-infall stripping.
3. **Reconciled amplitude & honest uncertainty:** Applying the opened-paper `Symfind`/`Rockstar` bracket (`1.15–2.20×` on `Symphony`, noting the `m_peak` and `MW`-to-`Group` extrapolation caveats) and an illustrative `[0.70, 1.00]×` pre-infall-stripping bracket on `Galacticus` (bounded by our paired `SatGen` toggles: `w_eff=0→0.25` gives `0.854×` and `w_eff=0→twostage` gives `0.493×` in `<50 kpc`; see §3.5 for the exact `2503.07728v2` attribution) gives overlapping bands $[0.0063, 0.0132]\,\mathrm{kpc}^{-2}$ (`Symphony` baseline `0.0055–0.0060`) and $[0.0075, 0.0107]\,\mathrm{kpc}^{-2}$ (`Galacticus` corrected), with overlap **$f_s \cdot \Sigma_{\rm sub} \in [0.0075, 0.0107]\,\mathrm{kpc}^{-2}$** (geometric midpoint **$0.0090\,\mathrm{kpc}^{-2}$**, exact `0.008952`). The full bracket spans **$0.160\,\mathrm{dex}$ half-width** (`0.5 log10(0.0132/0.006325)`) — or **`0.141 dex`** if using `2501.17362` Table 3's rounded `Symphony` scaled entry `6` (`0.006×1.15 = 0.0069`, overlap `[0.0075, 0.0107]` unchanged). Both exceed `0.1 dex`; the `<0.1 dex` target is **not** achieved without un-gating `SymphonyGroup` catalogs. Using `Gannon+2025` Table 2's $f_s = 0.0282$, the exact midpoint corresponds to $\Sigma_{\rm sub} \approx 0.317\,\mathrm{kpc}^{-2}$ (full bracket $[0.224, 0.468]\,\mathrm{kpc}^{-2}$); using our `SatGen` two-stage $f_{s,10\text{–}20} = 0.0515$, it corresponds to $\Sigma_{\rm sub} \approx 0.174\,\mathrm{kpc}^{-2}$ ($[0.123, 0.256]\,\mathrm{kpc}^{-2}$), underscoring that $f_s$ and $\Sigma_{\rm sub}$ individually are convention-dependent while $f_s \cdot \Sigma_{\rm sub}$ is the invariant observable.

---

## 2. Method, Code Validation, and Convergence

### 2.1 Reproduction Command
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-007012/run_satgen_budget.py && python3 submission/PC-007012/plot_budget.py
```
Total runtime: **`1129.35 s` (`18m51s`)** on 2 CPU cores (`OMP_NUM_THREADS=1`), plus `~2 s` for plotting. Requires `./.tmp/PC-007012/SatGen` (commit `7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21`), automatically copied to `./.tmp/PC-007012/SatGen_fast` with only `cosmo.sigmaR` vectorized (`np.trapezoid`, 4096 points over $\ln k \in [-18, 12]$). Missing `cosmolopy`/`fast_histogram`/`lmfit` and removed `scipy.interpolate.interp2d` are handled by [cosmolopy_shim.py](file://cosmolopy_shim.py) (exact flat-$\Lambda$CDM growth cached from `scipy.integrate.quad` + Eisenstein & Hu 1998 transfer function).

### 2.2 Numba Kernel Verification Against Unmodified Python `SatGen`
[numba_satgen.py](file://numba_satgen.py) compiles the exact Parkinson+08 (Benson+21 parameters: $G_0=0.943, \gamma_1=-0.158, \gamma_2=0.0488, \gamma_3=0.202$) merger-tree loop, Zhao+09 concentration-from-MAH (`c2_Zhao09`), Li+2020 infall orbit sampler (`ZZLi2020`), Green & van den Bosch (2019) tidal mass transfer (`gvdb_mm` trilinear lookup), `King62` tidal radius, and Chandrasekhar dynamical friction (`lnL_pref=0.75, lnL_type=0`) with RK4 orbital integration. Note that `cfg.Mres` is explicitly reset to `None` after verification so `SatGen` never artificially floors stripped subhalo masses. Runtime checks in [satgen_budget_results.json](file://satgen_budget_results.json):

| Verification check | Result |
|---|---|
| `sigmaR(8 Mpc/h)` vectorized vs `scipy.integrate.quad` | `rel = 2.48e-7` |
| Numba `pch08_step_quantities` vs Python `UpdateGlobalVariables` (4 `(M0,z0)` states) | `max rel = 1.96e-7` |
| Numba `evolve_sub_numba` vs Python `ev.msub + orb.integrate` (8 random orbits, `m_final`) | `med = 3.51e-4`, `max = 1.55e-3` |
| Numba `evolve_sub_numba` vs Python (8 random orbits, `r_final`) | `med = 1.50e-4`, `max = 7.67e-3` |
| RK4 `1 substep` vs `4 substeps` (`dt <= 0.06 Gyr`, `max |Δm|/m`) | `2.15e-3` |
| Limiting cases: zero stripping (`use_infall_mass=True`) | `f_s_vir = f_s_50 = f_s_1020 = 1.0000` |
| Limiting cases: `w_eff = 0` identity; no disruption cut | `ratio = 1.0000` |
| Merger-tree branch truncations / step caps (all 10 ensembles) | `0` / `0` (`max_br` up to `26,950`) |

### 2.3 Baseline Calibration Check Against `Gannon et al. (2025)` & `Du et al. (2025)`
Our baseline (`Planck 2018`: $h=0.6736, \Omega_m=0.3153, \Omega_b=0.0493, \Omega_\Lambda=0.6847, \sigma_8=0.8111, n_s=0.9649$; $\log_{10} M_0 = 13.0, z_0 = 0.5, \psi_{\rm res}=10^{-5.0}, \phi_{\rm res}=10^{-4}$; two-stage parent-host pre-infall stripping for indirect infallers) reproduces `Gannon+2025` Tables 2 & 4 and `Du+2025` Appendix B without any free amplitude fitting:

| Quantity ($10^{13}\,M_\odot, z=0.5$) | `SatGen` (224 trees, here) | Literature benchmark |
|---|---|---|
| $f_s \cdot \Sigma_{\rm sub}$ (`10–20 kpc`, $10^{-3}\,\mathrm{kpc}^{-2}$) | $11.458 \pm 0.319$ (SE) | $10.7 \pm 3.81$ (scatter; `2501.17362` Table 2) |
| $f_s \cdot \Sigma_{\rm sub}$ (`<50 kpc`, $10^{-3}\,\mathrm{kpc}^{-2}$) | $10.993 \pm 0.261$ (scatter $3.904$, $35.5\%$) | $3.81/10.7 = 35.6\%$ fractional scatter |
| Evolved slope $\alpha_b$ ($dN/dm_b$, $m_b \ge 10^8$) | $-1.966$ (trunc. Pareto bias $\approx -0.058$)* | $-1.94$ (`2501.17362` Table 2) |
| Mass scaling $k_1$ ($\log_{10} M_h = 12.5 \to 13.5$) | `0.325` | `0.37` (`2501.17362` Table 4, evolved) |
| Redshift scaling $k_2$ ($z = 0.0 \to 0.5$, Chinchilla $10^{13.12}$) | `0.987` ($10^8$) / `1.132` ($9.9\times 10^8$) | `1.05` (`2501.17362` Table 4, evolved) |
| Direct fraction ($10^8 \le m_b < 3\times 10^8$, $<R_{\rm vir}$) | `36.1%` (`35.6%` in 150 trees) | `46%` (`2503.07728` App. B, $m_b/M_h \sim 10^{-5}$) |

\* The simple Pareto MLE $-1/\langle \ln(m/m_{\rm lo})\rangle - 1$ over finite $[m_{\rm lo}, 10^{10}\,M_\odot]$ is biased steeper: for a true $\alpha_b = -1.94$, its exact expectation is $-1.998$ at $m_{\rm lo}=10^8$ and $-2.304$ at $m_{\rm lo}=9.9\times 10^8$, explaining our observed $-2.281$ at $9.9\times 10^8$ (`100%` truncation bias, implying true underlying slope $\approx -1.91$ to $-1.92$). Note also that $f_{s,10\text{–}20} = 0.0515$ and $\Sigma_{\rm sub,infall,10\text{–}20} = 222.5 \times 10^{-3}\,\mathrm{kpc}^{-2}$ differ individually from `2501.17362` ($0.0282$ and $387$) because our unevolved count tracks surviving subhalos referenced to $m_{\rm first}$ with $M_{\rm res}=10^8\,M_\odot$ (vs `Gannon+2025`'s $8\times 10^7\,M_\odot$ infall floor), whereas their product $f_s\cdot\Sigma_{\rm sub}$ agrees within $+7.1\%$ ($0.20\sigma$ of host scatter).

### 2.4 Convergence Tables
Tree-count convergence (`psi_res = 10^-5.0`, `m_b >= 1e8`, one step beyond `150 -> 224`):

| $N_{\rm tree}$ | $N_{\rm vir}$ | $f_s\Sigma_{\rm sub}$ (`<50 kpc`, $10^{-3}$) | SE | $f_s\Sigma_{\rm sub}$ (`10–20 kpc`, $10^{-3}$) | $f_{s,50}$ |
|---:|---:|---:|---:|---:|---:|
| 56 | 1489.1 | 10.251 | 0.390 | 10.660 | 0.0692 |
| 112 | 1509.8 | 10.734 | 0.336 | 11.202 | 0.0718 |
| 150 | 1533.1 | 10.911 | 0.283 | 11.273 | 0.0732 |
| **224** | **1522.9** | **10.993** | **0.261** | **11.458** | **0.0731** |

Drift from `150 -> 224`: `+0.75%` (`<50 kpc`), `+1.64%` (`10–20 kpc`), `-0.67%` ($N_{\rm vir}$).

Mass-resolution convergence (one step beyond `10^-5.0 -> 10^-5.3`):

| $\psi_{\rm res}$ | $N_{\rm tree}$ | $N_{\rm vir}$ ($m_b\ge 9.9\times 10^8$) | $f_s\Sigma_{50}$ ($9.9\times 10^8$) | $N_{\rm vir}$ ($10^8$) | $f_s\Sigma_{50}$ ($10^8$) |
|---|---:|---:|---:|---:|---:|
| $10^{-4.5}$ | 64 | 164.30 | 9.995 | — | — |
| **$10^{-5.0}$** | **150** | **171.27** | **11.356** | **1533.1** | **10.911** |
| $10^{-5.3}$ | 24 | 172.46 | 11.457 | 1573.2 | 11.845 (SE $\approx 0.80$) |

At $m_b \ge 9.9\times 10^8\,M_\odot$, stepping $\psi_{\rm res}: 10^{-4.5}\to 10^{-5.0}\to 10^{-5.3}$ shifts $f_s\Sigma_{50}$ by **`+13.62%` then `+0.89%`** ($N_{\rm vir}$: **`+4.24%` then `+0.70%`**). At $m_b \ge 10^8\,M_\odot$, `10^-5.0 -> 10^-5.3` shifts `N_vir` by `+2.61%` and `f_s Sigma_50` by `+8.56%`, which is $1.1\sigma$ consistent with the 24-tree Monte Carlo SE ($\approx \pm 0.80$ assuming $3.90/\sqrt{24}$).

---

## 3. Factor-by-Factor Discrepancy Decomposition

![Discrepancy Factor Decomposition and Reconciled Amplitude](file://fig_discrepancy_budget.png)

### 3.1 Cosmology, Host Mass, Redshift, and Sample Selection (`SatGen`, measured here)
`SymphonyGroup` ([Nadler et al. 2023, `2209.02675`](https://arxiv.org/abs/2209.02675), Table 1 & Sec. II/III) contains 49 hosts mass-selected at $z = 0.5$ with $M_{\rm host} = 10^{13.12 \pm 0.11}\,M_\odot$, $m_p = 3.3\times 10^6\,M_\odot$, $\epsilon = 360\,\mathrm{pc}/h$, $M_{\rm sub,min} = 9.9\times 10^8\,M_\odot$ (300 particles), in Chinchilla cosmology ($h=0.70, \Omega_m=0.286, \Omega_\Lambda=0.714, \sigma_8=0.82, n_s=0.96$).
- Matching `P18 / 10^13.0` vs `Chinchilla / 10^13.12` at $z=0.5$ gives `base / sym05` = **`0.767`** ($N_{\rm vir}$, $m_b \ge 9.9\times 10^8$) and **`0.904`** (`<50 kpc`, $m_b \ge 9.9\times 10^8$; at $10^8$: `0.798` vir, `0.935` `<50 kpc`). That is **opposite in sign** to `Gannon+2025`'s excess — at matched cosmology and host mass, the discrepancy grows slightly (by $\sim 1.1\times$ in `<50 kpc`, $\sim 1.3\times$ in $<R_{\rm vir}$). Note `sym05` `10–20 kpc` at $9.9\times 10^8$ shows $14.867 \pm 1.244$ (Poisson noise from $N_{10\text{–}20} = 1.53$ across 64 trees), so `<50 kpc` is used for the factor above.
- **Host concentration bias (strong!):** Comparing top vs bottom host-concentration quartiles across 224 trees ($c_{\rm host} \ge 7.77$ vs $\le 5.49$) gives $N_{50} = 65.91$ vs $121.79$, a ratio of **`0.541`** (early-forming, high-$c$ hosts have nearly $2\times$ fewer surviving subhalos). However, a *random* 49-host sample still excludes a $2\times$ deficit at **$9.85\sigma$** (1-sample `<50 kpc`, $p_{\rm bootstrap} = 0/20{,}000$; 2-sample: `6.97σ` 49v49 equal-var, `8.93σ` 224v49 equal-var, `14.39σ` 224v49 scaled-var) and **$24.95\sigma$** (1-sample $<R_{\rm vir}$); only a *strongly* concentration-biased selection (equivalent to drawing solely from the top quartile!) could produce a factor of $\sim 2$. `SymphonyGroup`'s parent box selection ($10^{13.12 \pm 0.11}$ at $z=0.5$) does not enforce such an extreme concentration cut (`2209.02675` Sec. II).

### 3.2 Halo Finder: `Symfind` vs `Rockstar` (`2308.10926`, **major** contributor)
[Mansfield et al. (2024, `2308.10926`, v2 May 2026)](https://arxiv.org/abs/2308.10926) ran particle-tracking `Symfind` alongside `Rockstar + consistent-trees` (RCT) on `Symphony` ($n_{\rm peak} > 300$). In **`SymphonyMilkyWay`** at fixed $m_{\rm peak}$ (Sec. V.1, Fig. 10):
- Within $R_{\rm vir}$: `Symfind` recovers **`15%–40%`** more subhalos (`1.15–1.40×`, $\alpha_{\rm sym}-\alpha_{\rm RCT}=-0.04$).
- Within $R_{\rm vir}/4$: `Symfind` recovers **`35%–120%`** more subhalos (`1.35–2.20×`, $\alpha_{\rm sym}-\alpha_{\rm RCT}=-0.11$).
- At $8\times$ higher resolution (`SymphonyMilkyWayHR`, Sec. V.1 & App. G), `Symfind` gains **`25%–130%`** within $R_{\rm vir}$ (`60%` to `>250%` within $R_{\rm vir}/4$), and increasing resolution in `Symfind` raises abundances by `~20%` ($R_{\rm vir}$) / `~50%` ($R_{\rm vir}/4$) while RCT *decreases* by `5%–10%` (false convergence).

**Two critical caveats (explicitly reflected in our uncertainty band):**
1. Sec. V.1 quotes curves for `SymphonyMilkyWay`, **not** separately for `SymphonyGroup`; applying them to `SymphonyGroup` relies on App. F showing that survival curves depend on $n_{\rm peak}$ alone across $m_p = 5.0\times 10^4$ to $2.2\times 10^8\,M_\odot$ (spanning `SymphonyGroup`'s $3.3\times 10^6\,M_\odot$).
2. Sec. VI (Fig. 12) notes that $m_{\rm peak}$-selected samples are more heavily stripped than present-day $m_{\rm bound}$-selected samples, so the `Symfind`/`Rockstar` ratio at fixed $m_{\rm bound}$ is **smaller** than at fixed $m_{\rm peak}$.

### 3.3 Artificial Disruption & Resolution Floor (`2206.01842` vs `2408.04470` + `SatGen` toggles)
- **300-particle mass threshold:** `SymphonyGroup`'s $m_{\rm sub,min} = 9.9\times 10^8\,M_\odot$ is $\sim 10\times$ above $10^8\,M_\odot$ (where a `10^8 M_sun` clump has only $\sim 30$ particles!). When normalized as $f_s\cdot\Sigma_{\rm sub}$ using $\alpha_b = -1.94$, cutting at $9.9\times 10^8$ leaves the amplitude virtually unchanged (`1.041×` in `<50 kpc`, `0.963×` in `10–20 kpc`), while reducing raw $N_{\rm vir}$ to `11.17%`.
- **Artificial disruption in the 100–300 particle regime:** [Benson & Du (2022, `2206.01842`, Sec. 3.2)](https://arxiv.org/abs/2206.01842) calibrated finite-resolution artificial cores to `Caterpillar LX14` ($m_p = 2.9845\times 10^4\,M_\odot$) and found that at **100 particles** ($3\times 10^6\,M_\odot$), subhalo abundance is suppressed by **`1.8×` at $0.10\,r_v$** and **`2.8×` at $0.02\,r_v$** (vs negligible at $3{,}300$ particles). `SymphonyGroup`'s minimum resolved subhalos ($300$ particles, $9.9\times 10^8\,M_\odot$) sit right near that $100\text{–}300$ particle transition. Conversely, [He, Han & Li (2025, `2408.04470`, Sec. IV.1 & VI)](https://arxiv.org/abs/2408.04470) analyzed `Aquarius` with `HBT+` and argued that most apparent disruptions are high-$z$ sub-subhalos undergoing physical pre-processing/major mergers.
- **Inner-radius & surviving-fraction cuts (`SatGen`, [disruption_toggles.csv](file://disruption_toggles.csv)):** Removing subhalos that pass inside $r_{\min} < 0.02\,r_v$ barely moves the amplitude (`0.995×`), whereas cutting $r_{\min} < 0.05\,r_v$ reduces `10–20 kpc` to **`0.865×`** (`<50 kpc`: `0.943×`, $<R_{\rm vir}$: `0.987×`) and $r_{\min} < 0.10\,r_v$ slashes `10–20 kpc` to **`0.603×`** (`<50 kpc`: `0.697×`, $<R_{\rm vir}$: `0.917×`). Removing heavily stripped remnants with $m_b/m_{\rm in} < 0.01 / 0.05 / 0.10$ suppresses `<50 kpc` to **`0.974 / 0.872 / 0.778×`** (`10–20 kpc`: **`0.963 / 0.852 / 0.752×`**). Thus, artificial disruption + finder loss at low $m_b/m_{\rm in}$ and small pericenters easily explains **`1.3–2.0×`** in strong-lensing projection, while remaining consistent with `<25%` change over $R_{\rm vir}$.

![Projected Radial Profile, Disruption Toggles, and Convergence](file://fig_toggles_convergence.png)

### 3.4 Semi-Analytic Model Calibration Switch (`Yang+20` → `Du+24`, plus `He+25` Eq. 4)
- `2209.02675` (Sec. V.3) found only $\approx 25\%$ excess over `Symphony` because `Galacticus` used **Yang et al. (2020)** calibrated to `Caterpillar` (`Rockstar`, cosmological context, finite resolution).
- `2501.17362` (Sec. II.1) switched to [Du et al. (2024, `2403.09597`)](https://arxiv.org/abs/2403.09597), calibrated to **idealized $N=10^7 \to 10^4$ particle** runs (fitting tracks for $m_b/m_0 > 10^{-3}$).
- Meanwhile, [He, Han & Li (2025, `2408.04470`, Eq. 4)](https://arxiv.org/abs/2408.04470) found that **even `SatGen`** (DASH-calibrated) *underpredicts* `HBT+` surviving masses by $\sim 40\%$, fitted by $m_{\rm satgen}^{\rm corr}/m_{\rm peak} = (m_{\rm satgen}/m_{\rm peak})^{0.65}$ (approximately $\alpha \to 0.65\alpha$). Testing both directly in `SatGen` shows that calibration choices alone shift evolved $f_s\Sigma_{\rm sub}$ by **`1.58×` (`alpha*0.65`) to `1.83×` (`exp=0.65`)** in `<50 kpc` (`1.415×` in $N_{\rm vir}$)!

### 3.5 Pre-Infall Stripping & Higher-Order Substructure (`Du+25` Eq. 18 + paired `SatGen`)
In [Du et al. (2025, `2503.07728`, v2, Eq. 18 & App. B)](https://arxiv.org/abs/2503.07728), only **`46%`** of subhalos at $m_b/M_h \sim 10^{-5}$ are direct infallers. Note carefully the exact `2503.07728v2` attribution: the paper's `0.7×` rescaling ($\sim 40\%$ high in $D < 30\,\mathrm{kpc}$) adjusts the *simplified $w=0.25$ effective-infall-redshift approximation* ($z_{\rm infall,eff} = w\,z_{\rm first} + (1-w)\,z_{\rm recent}$, which places indirect infallers closer to the main host center) back down to the **full `Galacticus` model** — it does **not** directly measure omitting pre-infall stripping in `2501.17362` (which notes explicitly that it *"does not include a model of pre-infall tidal stripping"*). We therefore treat `[0.70, 1.00]×` as an illustrative bracket on `Galacticus`, bounded by our own paired 32-tree `SatGen` toggles below ([preinfall_comparison.csv](file://preinfall_comparison.csv)):

| Mode (32 paired trees) | $N_{\rm vir}$ | $f_s\Sigma_{50}$ ($10^{-3}$) | $f_s\Sigma_{10\text{–}20}$ ($10^{-3}$) | Ratio `<50 kpc` vs `w=0` | Ratio $N_{\rm vir}$ vs `w=0` | Indirect frac `<50 kpc` |
|---|---:|---:|---:|---:|---:|---:|
| `w_eff = 0.00` (unstripped at $z_{\rm rec}$) | 3621.6 | 21.273 | 22.330 | 1.000 | 1.000 | 0.826 |
| `w_eff = 0.25` (`Du+25` Eq. 18) | 2253.4 | 18.163 | 18.750 | 0.854 | 0.622 | 0.797 |
| `w_eff = 0.50` | 1747.3 | 15.787 | 17.287 | 0.742 | 0.483 | 0.766 |
| `w_eff = 1.00` (start at $z_{\rm first}$ in main host) | 1314.9 | 12.902 | 14.508 | 0.607 | 0.363 | 0.714 |
| `twostage_parent_strip` (baseline) | 1436.9 | 10.483 | 11.139 | 0.493 | 0.397 | 0.647 |
| `direct_only_order1` | 584.2 | 3.697 | 3.948 | 0.174 | 0.161 | 0.000 |

Two key physics confirmations emerge:
1. Moving `w_eff = 0 -> 0.25` suppresses $N_{\rm vir}$ by `0.622×` (`1.61×` if omitted) but `<50 kpc` by only `0.854×` (`1.17×`), directly reproducing `2503.07728` footnote 5 (at earlier $z_{\rm eff}$, the smaller $R_{\rm vir}(z_{\rm eff})$ deposits subhalos closer to the host center, partially offsetting stronger tidal stripping!).
2. Real two-stage parent-host stripping (`twostage_parent_strip`) matches `Gannon+2025` Table 2 directly (`11.14` vs `10.7`), lowers `N_vir` to `0.397×` of `w=0` (`0.493×` in `<50 kpc`), and shows that higher-order ($\text{order}\ge 2$) subhalos supply **`66.2%`** of `<50 kpc` subhalos (`all / direct_only = 2.931×` in `<50 kpc`, `2.562×` in $N_{\rm vir}$). *Caveat:* for $\text{order}\ge 3$ branches whose `order=1` ancestor had not yet formed at $z_{\rm first}$, Stage 1 skips stripping (`pM[iz_first]==0`), making `twostage` a mild upper bound on $\text{order}\ge 3$ survival.

### 3.6 Central Galaxy & Late-2026 Lensing Context
- **Central massive elliptical (`2501.17362` Sec. III.3):** Suppresses `10–20 kpc` by `~15%` (`0.85×`) and $<R_{\rm vir}$ by `<5%` (`0.95×`) — minor and does not explain the `2.5×` virial gap.
- **Late-2025/2026 lensing papers:** [Gilman et al. (`2511.07513`)](https://arxiv.org/abs/2511.07513) and [Keeley/Gilman et al. (`2606.05277`)](https://arxiv.org/abs/2606.05277) (28 JWST strong lenses) continue to carry `Galacticus` and `Symphony` as separate priors; `2606.05277` infers $\Sigma = 1.7_{-1.2}^{+2.6}\times 10^7\,M_\odot\,\mathrm{kpc}^{-2}$ (`95%` CL, $f_{\rm sub}=3.2_{-2.3}^{+5.1}\%$), in $\sim 1.8\sigma$ tension above `Symphony` ($0.6\times 10^7$) and consistent with `Galacticus` ($0.9\times 10^7$). [Zhang et al. (`2610.31881`, App. C)](https://arxiv.org/abs/2610.31881) compares `SatGen` against `pyHalo` (both semi-analytic) rather than reconciling `Galacticus` with `Symphony`.

---

## 4. Weakest Steps & Path to `<0.1 dex`

1. **Gated raw `SymphonyGroup` catalogs (primary blocker):** Credentials for `s3df.slac.stanford.edu/data/kipac/symphony/` require submitting a Google Form (not bypassed). Direct measurement of `Symfind`-vs-`Rockstar` on `SymphonyGroup` at **fixed $m_{\rm bound}$** (rather than extrapolating `SymphonyMilkyWay` at fixed $m_{\rm peak}$), matched in host mass, concentration, and $z=0.5$ projection, is required to shrink the band below `0.1 dex`.
2. **No full `Galacticus` or hydrodynamical central-galaxy simulation:** `SatGen` uses `Green+19` (DASH) spherical NFW tidal evolution rather than `Du+24`'s `Galacticus` code (second-order tidal heating + idealized $N=10^7\to 10^4$ tracks + Hernquist elliptical potential), and uncoupled fresh `ZZLi2020` orbits are drawn at Stage 2 entry into the main host.
3. **24-tree Monte Carlo noise at $\psi_{\rm res}=10^{-5.3}$:** At $m_b \ge 10^8\,M_\odot$, the 24-tree SE is $\approx \pm 0.80\times 10^{-3}\,\mathrm{kpc}^{-2}$ (though $m_b \ge 9.9\times 10^8$ already converges to `0.89%`).
4. **Indirect-infaller `order>=3` Stage 1 & individual `f_s` definition:** Stage 1 skips stripping when the `order=1` ancestor does not exist at $z_{\rm first}$; and `f_s` vs $\Sigma_{\rm sub}$ individually depend on unevolved mass definition (`m_first` vs `m_main_infall`).
5. **Non-orthogonal error factors:** `Symfind`/`Rockstar`, artificial disruption, and `He+25` (`HBT+` vs `DASH`) partially overlap physically and must **not** be multiplied together naively; our overlap bracket `[0.0075, 0.0107] kpc^-2` (full range `[0.0063, 0.0132]`, $\pm 0.160\,\mathrm{dex}$ — or `0.141 dex` with `2501.17362` Table 3's rounded `Symphony` scaled entry `6`!) treats them as competing corrections to `Symphony` and `Galacticus`, respectively. Note also that `satgen_budget_results.json`'s `error_budget` entry and `fig_discrepancy_budget.png` retain the label `lit_du25_30kpc_factor: 1.40` from the `2503.07728v2` `0.7×` rescaling, which strictly rescales the simplified `w=0.25` approximation to full `Galacticus` rather than directly quantifying omitted pre-infall stripping in `2501.17362` (see §3.5).

## 5. Deliverables & Data Files
- [numba_satgen.py](file://numba_satgen.py), [cosmolopy_shim.py](file://cosmolopy_shim.py), [run_satgen_budget.py](file://run_satgen_budget.py), [plot_budget.py](file://plot_budget.py)
- [satgen_budget_results.json](file://satgen_budget_results.json), [disruption_toggles.csv](file://disruption_toggles.csv), [preinfall_comparison.csv](file://preinfall_comparison.csv), [radial_profile.csv](file://radial_profile.csv)
- [fig_discrepancy_budget.png](file://fig_discrepancy_budget.png), [fig_toggles_convergence.png](file://fig_toggles_convergence.png)
