# PC-007012: Projected CDM Subhalo Abundance Near Strong Lenses and the Galacticus–Symphony Discrepancy

**Verdict:** `partial` — quantitative factor-by-factor sensitivity decomposition and 49-host sampling-precision analysis using a verified Numba-accelerated `SatGen` pipeline (commit `7f76cf86`) paired with audited primary-paper benchmarks through late 2026.

No matched-catalog statistical significance claim, reconciled amplitude band, or derived $\Sigma_{\rm sub}$ value is claimed, and the `<0.1 dex` goal remains open because raw `SymphonyGroup` `Rockstar` and `Symfind` catalogs are access-gated (`s3df.slac.stanford.edu/data/kipac/symphony/`) and no controlled `Galacticus` run isolates its calibration changes under matched conditions.

---

## Summary of Verified Results

- **Baseline `SatGen` calibration (`Planck 2018`, $M_h = 10^{13.0}\,M_\odot$, $z=0.5$, 224 trees, two-stage parent-halo stripping):**
  - $f_s\Sigma_{\rm sub} = (11.458 \pm 0.319\text{ SE}) \times 10^{-3}\,\mathrm{kpc}^{-2}$ in `10–20 kpc` (Gannon et al. 2025 Table 2: $10.7 \pm 3.81$ host scatter) and $(10.993 \pm 0.261\text{ SE}) \times 10^{-3}\,\mathrm{kpc}^{-2}$ in `<50 kpc`.
  - Mass/redshift scaling: $k_1 = 0.325$ (vs `0.37`), $k_2 = 1.154\text{–}1.188$ (vs `1.05`), $\alpha_b = -1.966$ (vs `-1.94`).
  - Central elliptical cross-check (32 paired trees, embedded Hernquist potential): `0.864×` (`10–20 kpc`), `0.897×` (`<50 kpc`), `0.953×` (`<R_vir`), matching Gannon et al. (2025) Sec. III C (`~0.85 / 0.90 / 0.95×`).
  - $z=0$ Group cross-check (`Chinchilla`, $10^{13.12}\,M_\odot$, 64 trees, uncapped per Nadler et al. 2023 Table 2): $\tilde{N}_{\rm vir} = 64.23 \pm 14.57$ (vs `SymphonyGroup` $37 \pm 8$, Fig. 18 `Galacticus` `47.7`; $38.78 \pm 9.77$ if capped at $m_b < 10^{10}\,M_\odot$) and $N_{\rm vir} = 201.61 \pm 38.31$ (vs $136 \pm 55$, `1.48×`; $181.64 \pm 32.03$ if capped $<10^{10}\,M_\odot$).

- **Expected 49-host sampling precision & provisional unmatched Fig. 5 check (matched-catalog significance remains open):**
  - Under `SatGen`'s host-to-host scatter (`35.5%` in `<50 kpc` at $m_b \ge 10^8\,M_\odot$, `45.1%` at $\ge 9.9\times 10^8\,M_\odot$; `16.8%` / `19.7%` in `<R_vir`), the expected fractional standard error of a 49-host mean is **`5.07%`** (`6.44%` at $9.9\times 10^8\,M_\odot$) in `<50 kpc` and **`2.41%`** (`2.81%`) in `<R_vir`. Including `SymphonyGroup`'s $0.10\,\mathrm{dex}$ host-mass spread at $z=0.5$ raises the 49-host fractional SE at fixed $m_b \ge 9.9\times 10^8\,M_\odot$ to `6.75%` (3-proj) / `8.18%` (1-proj) in `<50 kpc` and `4.09%` in `<R_vir` (`2.46%` in `<R_vir` at fixed $m_b/M_h \ge 1.37\times 10^{-4}$). These characterize sampling precision under `SatGen` and do **not** test the `Galacticus`–`Symphony` difference.
  - As a caveated secondary check on the published *unmatched* Gannon et al. (2025) Fig. 5 curves ($N_{\rm gal}=224$ vs $N_{\rm sym}=49$, assuming ratio-panel bands represent $1\sigma$ host scatter divided by the `Galacticus` mean), a two-sample Welch test at $m/M_h = 1.84\times 10^{-4}$ yields $t = 11.64$ ($\text{df}=114.6$) in `<50 kpc` (`ratio = 0.444`) and $t = 21.38$ ($\text{df}=72.6$) in `<R_vir` (where Fig. 5 plots `ratio = 0.599–0.628`, i.e., `~40%` fewer / `1.67×`, rather than `0.40` / `2.5×` as phrased in Sec. IV A text).

- **Cosmology and actual $z=0.5$ `SymphonyGroup` host mass ($10^{12.86 \pm 0.10}\,M_\odot$, Nadler et al. 2023 Table 1 note & Sec. 2.2.3):**
  - Pure cosmology (`Planck 2018` vs `Chinchilla` at fixed $10^{13.0}\,M_\odot, z=0.5$): **`1.016×`** (`<50 kpc`) and **`1.023×`** (`<R_vir`) at $m_b \ge 9.9\times 10^8\,M_\odot$ (`0.985×` / `1.015×` at $\ge 10^8\,M_\odot$) — negligible.
  - Cosmology + actual $z=0.5$ host mass (`Planck 2018 / 10^13.0` vs `Chinchilla / 10^12.86`): **`1.217×`** (`<50 kpc`, `1.165×` at $\ge 10^8\,M_\odot$) and **`1.398×`** (`<R_vir`) at fixed $m_b \ge 9.9\times 10^8\,M_\odot$; **`0.988×`** (`<R_vir`) and **`0.893×`** (raw $N_{50}$) at fixed $m_b/M_h \ge 1.37\times 10^{-4}$.

- **Separated pre-infall stripping mechanisms (32 paired trees):**
  - **Mechanism A (parent-halo stripping of indirect infallers):** `twostage / w_eff=0 = 0.4928 ± 0.0294×` in `<50 kpc` (`0.3968 ± 0.0169×` in `<R_vir`). Per Du et al. (2025, Sec. II–III), full `Galacticus` already includes this mechanism, so it does not reduce Gannon et al.'s amplitude.
  - **Mechanism B (outside-$R_{\rm vir}$ stripping and accretion shutoff, Behroozi et al. 2014; Nadler et al. 2023 Sec. 5.1 $M_{\rm peak} \approx 1.30\,M_{\rm acc}$, omitted in `Galacticus`):** smooth extended-NFW host tides from $2\,R_{\rm vir}$ give `0.9822 ± 0.0069×` (`<50 kpc`); enforcing $M_{\rm acc}/M_{\rm peak} = 0.77$ gives **`0.8246 ± 0.0069×`** (outer-shell track; `0.8316 ± 0.0076×` with $\sigma=0.15$ scatter; `0.9535 ± 0.0058×` direct-only) to **`0.7795 ± 0.0086×`** (full accretion-shutoff rescaling) in `<50 kpc` (`0.8358–0.7981×` in `<R_vir`) — a secondary `~18–22%` effect.

- **Semi-analytic calibration, published radial decomposition, & unbinding sensitivity (scoping):**
  - Attributing the increase from Nadler et al.'s `~25%` (`Sym/Gal = 0.803` at $z=0$, host-matched, `<R_vir`, `Yang+2020/Caterpillar`) to Gannon et al.'s `~1.67–2×` ($z=0.5$, unmatched, `<R_vir` & `<50 kpc`, `Du+2024` idealized runs) to the `Yang+2020 → Du+2024` calibration switch is an **untested hypothesis**: no `Galacticus` run isolates that switch under matched conditions, and the two comparisons also differ in redshift, host matching/cosmology, higher-order substructure treatment, and aperture. Moreover, an exact zero-extrapolation 2D Abel projection of `Nadler+2023` Fig. 19 (`verify_published_curves.py`) shows that inner-halo radial depletion **already** produced a `0.740` (`1.35×`) 2D projection factor inside $R_{\rm proj} < 0.1172\,R_{\rm vir}$ (total 2D `Sym/Gal = 0.594`, i.e. **`1.68×`**; `1.64–1.73×` across $0.10\text{–}0.25\,R_{\rm vir}$) under `Yang+2020` with matched hosts at $z=0$ — matching `Gannon+2025` Fig. 5's `<50 kpc`/`<R_vir` factor (`0.444/0.599 = 0.741`) — a pattern that holds across all five Symphony suites in `Nadler+2023` Fig. 19 (`0.714–0.806` normalized 2D, `1.41–1.77×` total 2D) — leaving a residual `1.28–1.34×` virial-volume shift confounded across calibration, redshift, host matching, and higher-order substructure (while `Gannon+2025` Fig. 1 3D $n_{\rm sub}$ rises from `0.384–0.555` at $0.11\text{–}0.28\,r_v$ to `0.866` at $0.943\,r_v$, and its 3D→2D Abel projection reproduces Fig. 5 [`0.600–0.602` `<R_vir`, `0.481–0.499` `<50 kpc` at matched $R_{\rm vir}$] while dropping to `0.431–0.432` [`~40%`] at `SymphonyGroup`'s actual $z=0.5$ $R_{\rm vir}=382.1\,\mathrm{kpc}$).
  - Applying He, Han & Li (2025, `2408.04470`, Sec. 4.1 Eq. 4) raises `SatGen`'s `<50 kpc` amplitude by **`1.58×`** (`alpha*0.65`, unpaired 64-vs-150 trees, to `17.24 × 10^-3 kpc^-2`; paired 32-tree ratio `1.758 ± 0.024×`) to **`1.83×`** (`exp=0.65`, to `19.97 × 10^-3 kpc^-2`; `1.415×` in `<R_vir`). A paired 32-tree local sweep (`alpha_sensitivity.csv`) gives `SatGen` log-log elasticity `-1.326` in `<50 kpc` vs `-0.823` in `<R_vir` (`+23.6%/-17.2%` at $\pm 15\%$ in $\alpha$). Because all of these tests vary only DASH-calibrated `SatGen` (and He et al. attribute the `Aquarius` `HBT+` offset probably to the BO18 vs `HBT+` unbinding algorithm), they do **not** measure the calibration uncertainty of `Galacticus`. Direct 3D validation (`radial_alpha_audit.json`) also confirms `SatGen` closely tracks `Gannon+2025` Fig. 1's `Galacticus` radial density (`Han+16` slope $\gamma = 0.958$ vs `0.98`, shell-integrated `0.1–1 r_v` ratio `1.006×`, median ratio `0.907`).

- **Other candidate drivers (literature & `SatGen` toggles):**
  - `Symfind` vs `Rockstar` (Mansfield et al. 2024, `2308.10926`): `1.15–1.40×` (`<R_vir`) and `1.35–2.20×` (`<R_vir/4`) in `SymphonyMilkyWay` at fixed $m_{\rm peak}$, smaller at fixed $m_{\rm bound}$ (Sec. VI Fig. 12).
  - Artificial disruption (Benson & Du 2022, `2206.01842`): `1.8×` at $0.10\,r_v$ and `2.8×` at $0.02\,r_v$ at 100p in `Caterpillar`; in `SatGen`, removing $r_{\min} < 0.05 / 0.10\,r_v$ reduces `10–20 kpc` to `0.865 / 0.603×` (`<50 kpc`: `0.943 / 0.697×`).
  - Dynamical friction (`physics_toggles.csv`): switching to `Du+2025`'s fixed $\ln\Lambda = 4.0$ shifts `<50 kpc` by `+3.8%` (`+14.9%` with DF off).
  - 3D radial-gradient fingerprint (`radial_fingerprint.csv`): `Gannon+2025` Fig. 1 has inner ($0.1\text{–}0.3\,r_v$) / outer ($0.7\text{–}1.0\,r_v$) ratio `0.442 / 0.746` (`tilt = 0.593`); host mass cancels in physical $n_{\rm sub}(r/r_v)$ [$\mathrm{kpc}^{-3}$] (`1.039/1.080`, `tilt = 0.961`) and Mechanism B is radially flat (`0.80–0.85`, `tilt = 1.003–1.027`), whereas inner disruption/finder cuts (`r_min<0.10 r_v`: `tilt = 0.844`; `m_b/m_in<0.10`: `tilt = 0.840`) and stronger stripping (`alpha*1.50`: `tilt = 0.762`) drive inward tilts.

- **Convergence & kernel verification:**
  - Zero branch truncations and zero step caps across all 12 primary and 3 extension ensembles (`sigmaR` rel `2.48e-7`, `PCH08` max rel `1.96e-7`, orbit median `m` rel `3.51e-4`, outer-infall & extended-kernel identities `0.0`).
  - Tree-count convergence (`56 → 112 → 150 → 224` at $\psi_{\rm res}=10^{-5.0}$): `+0.75%` drift from 150 to 224 in `<50 kpc`.
  - Mass-resolution convergence (`10^-4.5 → 10^-5.0 → 10^-5.3`): expanded **`48`-tree** $\psi_{\rm res}=10^{-5.3}$ ensemble (`run_extensions.py`) gives `11.408 ± 0.581` at $m_b \ge 10^8\,M_\odot$ (`+3.78%`, $0.65\sigma$ vs 224-tree $10^{-5.0}$) and `11.287 ± 0.600` at $m_b \ge 9.9\times 10^8\,M_\odot$ (`-0.61%` vs $10^{-5.0}$).

---

## Reproduction

```bash
git clone https://github.com/shergreen/SatGen SatGen
(cd SatGen && git checkout 7f76cf86ead6fc8e1e608e0353c2c8e05d4bff21)
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_satgen_budget.py
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_extensions.py
python3 verify_published_curves.py
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_radial_and_alpha_audit.py
SATGEN_DIR="$PWD/SatGen" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_radial_fingerprint.py
python3 plot_budget.py
```

## Files

- `solution.md` — full write-up, validation/convergence tables, factor-by-factor analysis, and caveats.
- `result.json` — structured claim, verification summary, and open blockers.
- `README.md` — this overview.
- `numba_satgen.py`, `cosmolopy_shim.py` — Numba-compiled `SatGen` kernels and pure-SciPy cosmology shim.
- `run_satgen_budget.py`, `run_extensions.py`, `verify_published_curves.py`, `run_radial_and_alpha_audit.py`, `run_radial_fingerprint.py`, `plot_budget.py` — primary 12-ensemble budget, 3 targeted extensions (48-tree $\psi_{\rm res}=10^{-5.3}$, host-mass scatter, DF, central elliptical), exact 2D Abel projection check on published `Nadler+2023` & `Gannon+2025` curves, 3D radial validation & paired `SatGen` $\alpha$-elasticity audit, 3D radial-gradient fingerprint test, and plotting script.
- `satgen_budget_results.json`, `extensions_results.json`, `published_curves_check.json`, `radial_alpha_audit.json`, `radial_fingerprint.json`, `disruption_toggles.csv`, `preinfall_comparison.csv`, `outside_rvir_preinfall.csv`, `physics_toggles.csv`, `alpha_sensitivity.csv`, `radial_fingerprint.csv`, `radial_profile.csv` — reproducible numerical outputs.
- `fig_discrepancy_budget.png`, `fig_toggles_convergence.png`, `fig_radial_calibration_audit.png` — diagnostic figures.
