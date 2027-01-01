# PC-011259: Model-Conditional Dipole $\Delta\chi^2$ Ranges on the Aligned-Blazar Contribution to UHECRs at Earth ($E \ge 8\text{ EeV}$)

**Reproduction command (self-contained offline, 1 CPU core, ~13 min with cached UF23 `.bin` tables; +~3 min to generate them from bundled BSD-licensed `uf23_src/`):**
```bash
bash run_all.sh
```
*(Run from inside this folder, or via `bash /path/to/folder/run_all.sh` from anywhere; `run_all.sh` resolves its own directory, compiles `uf23_backtrack.cc` + `uf23_src/UF23Field.cc`, generates all UF23 deflection tables into `.uf23_cache/` [overrideable via `UF23_BIN_DIR`], and runs `analyze_pc011259.py`. Cleaned offline CSVs and SHA-256 provenance are bundled in `data/`; optional step 0 to re-parse raw FITS/HTML inputs is `data_prepare_59.py`.)*

---

## 1. Executive Summary & Exact Scope

We derive **model-conditional profile-$\Delta\chi^2$ ranges** (constant-with-energy for $E \ge 8\text{ EeV}$ across bins `8–16`, `16–32`, `≥32 EeV`, plus an all-4-bin `4–100 EeV` cross-check and per-bin profiles) on the fraction of **Auger-observed** ultra-high-energy cosmic rays (UHECRs) contributed by **resolved Fermi-LAT 4LAC-DR3 aligned blazars**—strictly separating **BL Lac objects (`BLL`, $N=870$)** and **flat-spectrum radio quasars (`FSRQ`, $N=792$)** from **misaligned radio galaxies (`RDG`, $N=41$: Cen A, M 87, Fornax A, Cen B, NGC 1275, etc.)** and the top-4 starburst galaxies (`SBG`: M82, NGC 253, NGC 4945, M83).

In our **primary joint 4-component dipole model (`BLL + FSRQ + RDG + SBG + ISO`)**, **both** aligned blazar classes float simultaneously together with `RDG`, `SBG`, and an isotropic component (`f_c ≥ 0`, `f_ISO = 1 − ∑ f_c ≥ 0`), so the `BLL` profile marginalizes over `FSRQ` and the `FSRQ` profile marginalizes over `BLL`. We also report fixed-other-class (`f_FSRQ = 0` or `f_BLL = 0`) profiles and compare the independent combined fraction `f_BLL + f_FSRQ` against a fixed-proxy-ratio pooled `BLZ` catalog.

This study addresses **four methodological gaps** (plus exact partial-sky exposure, an upstream 4LAC-DR3 redshift-corruption bug, and a strict $z > 0.9$ attenuation cutoff) relative to the global dipole fit of **Sarmah, Chakraborty & Goswami (`arXiv:2608.23107v2`)**, which reported $f_{\rm AGN} = 0\%, 23\%, 15\%, 20\%$ (`4–8, 8–16, 16–32, ≥32 EeV`):
1. **Aligned blazars separated from misaligned RDGs** (Cen A, M 87, NGC 1275, etc.), with `BLL` and `FSRQ` both floating freely in the primary model.
2. **Doppler de-beaming sweep** (`raw F_gamma`, `D^-2 F_gamma`, `D^-4 F_gamma`, `equal_L ~ 1/d_L^2`) using `arXiv:2408.11624` Table 2 (26 nearby AGNs) + Rodrigues et al. (2024, `arXiv:2307.13024`, 310 matched blazars) + class-median sensitivity.
3. **Exact Liouville backtracking across all 8 official UF23 GMF models** (`base, twistX, expX, spur, neCL, cre10, synCG, nebCor`; Unger & Farrar 2024, `arXiv:2311.12120`) plus rigidity-dependent von Mises–Fisher turbulent scattering $\sigma_{\rm turb}(R) = \sigma_{10}(10\text{ EV}/R)$, contrasted directly against `no_GMF`.
4. **Joint fit to Pierre Auger energy spectrum (`2008.06486`), $X_{\max}$ moments (`1409.4809`), and 19-year 3D Cartesian dipole vectors (`2408.05292`, Table 1)** with a 1D mixed-nuclear (`H, He, N, Si, Fe`) cascade propagator and Auger's exact Sommers (2001) partial-sky exposure $\omega(\delta)$ (`theta_max = 80°`, checked against `60°`).

**Statistical interpretation (why these are model-conditional $\Delta\chi^2$ ranges, not 95% CL upper limits):**
Every joint 4-component (`BLL + FSRQ + RDG + SBG + ISO`) dipole fit across the 8 UF23 models and 4 weighting proxies at $\sigma_{10} = 15^\circ$ remains **strongly rejected** by the 19-year Auger 3D dipole data: $\chi^2_{\min} = 29.38\text{--}54.30$ for $\mathrm{ndof} = 9 - 4 = 5$ ($p = 1.8\times 10^{-10}$ to $2.0\times 10^{-5}$; still $p \le 5.6\times 10^{-4}$ even at the upper-bound $\mathrm{ndof}=9$). Allowing per-bin fractions (`8–16 EeV` alone gives $\chi^2_{\min} = 8.7\text{--}33.2$) or sweeping $\sigma_{10}$ up to $60^\circ$ (`raw`, `D^-2`, `D^-4`: $\chi^2_{\min} = 20.2\text{--}54.4$; `equal_L` at $60^\circ$: $\chi^2_{\min} = 11.46\text{--}13.42$, $p = 0.009\text{--}0.022$ for $\mathrm{ndof}=4$ when $\sigma_{10}$ is tuned) still does not yield an acceptable fit. As shown by our Monte Carlo misspecification-coverage check (Section 4.4), injecting an unmodeled dipole matching the observed Auger residual ($\chi^2_{\min} \approx 50$) causes nominal $\Delta\chi^2 \le 2.71$ coverage to collapse from $99.8\text{--}100\%$ to $1.6\%$ (`D^-4`) and $20.4\%$ (`equal_L`). Accordingly, all intervals below are presented strictly as **model-conditional profile-$\Delta\chi^2$ ranges** at the reference thresholds $\Delta\chi^2 = 2.706$ and $\Delta\chi^2 = 3.841$, together with a heuristic dispersion-scaled range at $\Delta\chi^2_{\rm scaled} = 2.706 \times \max(1, \chi^2_{\min}/5)$—not as frequentist 95% CL upper limits.

**Headline model-conditional profile-$\Delta\chi^2$ ranges ($E \ge 8\text{ EeV}$, joint `BLL + FSRQ + RDG + SBG + ISO`, $\sigma_{10} = 15^\circ$, EPOS-LHC, full 8-UF23 ensemble, strict `right = 0.0` cutoff at $z > 0.9$):**
- **Resolved BL Lacs (`BLL`, with `FSRQ + RDG + SBG + ISO` free; best-fit $f_{\rm BLL} = 0$ in all 32 UF23 × proxy models):**
  - `raw F_gamma`: $\Delta\chi^2 \le 2.71$ spans **`0` to `0.5%–1.0%`** (`0.51%–0.97%`, `base: 0.58%`; $\Delta\chi^2 \le 3.84$: `0.7%–1.4%`; scaled $\Delta\chi^2$: **`4.0%–5.4%`**). *(For comparison, fixing `f_FSRQ = 0` artificially tightens this to `0.28%–0.33%`.)*
  - `D^-2 F_gamma`: $\Delta\chi^2 \le 2.71$ spans **`0` to `0.4%–0.6%`** (`0.39%–0.55%`, `base: 0.44%`; $\Delta\chi^2 \le 3.84$: `0.6%–0.8%`; scaled: **`3.4%–4.0%`**). *(Barely changed from `0.34%–0.55%` at `f_FSRQ = 0`.)*
  - `D^-4 F_gamma`: $\Delta\chi^2 \le 2.71$ spans **`0` to `0.2%–0.3%`** (`0.22%–0.32%`, `base: 0.27%`; $\Delta\chi^2 \le 3.84$: `0.3%–0.5%`; scaled: **`2.2%–2.5%`**). *(Unchanged vs `f_FSRQ = 0`.)*
  - `equal_L (1/d_L^2)`: freeing `FSRQ` substantially **tightens** the `BLL` range from `3.8%–11.4%` (`f_FSRQ = 0`) down to **`0` to `0.8%–3.4%`** (`0.75%–3.40%`, `base: 1.52%`; $\Delta\chi^2 \le 3.84$: `1.1%–4.7%`; scaled: **`4.4%–19.3%`**, `base: 11.5%`), because `FSRQ` absorbs the southern dipole component (`χ²_min` drops by `8–22` units) and pushes $f_{\rm BLL}$ to zero across all 8 UF23 models.
- **Resolved FSRQs (`FSRQ`, with `BLL + RDG + SBG + ISO` free; unchanged relative to `f_BLL = 0`):**
  - `raw F_gamma` (strong UF23 Liouville lensing degeneracy): omitting GMF gives `[0, 1.3%]` (`no_GMF`, $\chi^2_{\min} = 20.19/5, p = 1.2\times 10^{-3}$), whereas coherent UF23 lensing deflects and magnifies southern-sky FSRQs onto Auger's dipole, yielding $\Delta\chi^2 \le 2.71$ ranges of **`[16.5%–36.9%, 32.6%–67.9%]`** across the 8 UF23 models (`base`: best `33%`, range `[21.7%, 45.1%]`, $\chi^2_{\min}=43.74/5$; `nebCor`: best `52%`, range `[36.9%, 67.9%]`, $\chi^2_{\min}=29.38/5$; scaled upper edges **`50.5%–89.6%`**).
  - Doppler de-beaming shrinks the `FSRQ` $\Delta\chi^2 \le 2.71$ upper edges to **`1.4%–20.6%`** (`D^-2`; lower edges `0–3.1%`; scaled upper edges `8.2%–37.5%`), **`0.9%–13.7%`** (`D^-4`; lower edges `0`; scaled `6.9%–28.1%`), and **`3.7%–6.2%`** (`equal_L`; lower edges `0.9%–3.1%`, `base: [1.8%, 4.8%]`; scaled upper edges `6.7%–8.8%`).
- **Combined aligned blazars (`f_BLL + f_FSRQ` independent vs pooled `BLZ`):** Letting `f_BLL` and `f_FSRQ` float independently, the combined $\Delta\chi^2 \le 2.71$ upper edge follows the `FSRQ` ceiling: **`32.6%–67.9%`** (`raw`), **`1.4%–20.6%`** (`D^-2`), **`0.9%–13.7%`** (`D^-4`), and **`4.2%–6.3%`** (`equal_L`; scaled `8.9%–19.4%`). Only if BLLs and FSRQs are forced to share a single fixed gamma-proxy proportionality constant (pooled `BLZ`) do the flux-weighted upper edges collapse to `0.23%–0.56%`.
- **Misaligned RDGs & Cen A ablation:** Under `D^-4`, `RDG` carries the best-fit dipole component (`f_RDG = 4.4%–6.0%` for `E ≥ 8 EeV`; per-bin at `base`: `3.6%`, `3.8%`, `1.5%`, `4.0%`). With `f_FSRQ = 0` fixed, removing Cen A worsens $\chi^2_{\min}$ from `50.26 → 61.36` ($\Delta\chi^2 = +11.1$); however, once `FSRQ` is free, removing Cen A yields $\chi^2_{\min} = 49.86$ because `FSRQ` (`9.0%`, $\Delta\chi^2 \le 2.71$ range `[4.7%, 13.3%]`) and the remaining RDGs (`12.3%`, led by Fornax A) compensate.

**Scope caveat:** These model-conditional ranges probe **resolved Fermi-LAT 4LAC-DR3 aligned blazars** under the stated beaming proxies, EPOS-LHC hadronic model, and UF23/turbulent-scattering priors; they do **not** bound an isotropic unresolved high-$z$ blazar background, faint sub-threshold blazars, or event-by-event arrival-direction/$X_{\max}$ likelihoods, and they are conditional on dipole models that are statistically rejected by the data.

---

## 2. Data Provenance & Upstream 4LAC-DR3 Redshift Bug Caught

All bundled CSVs and SHA-256 checksums live in [`data/provenance.json`](data/provenance.json):

1. **Fermi-LAT 4LAC-DR3** (FSSC: `table-4LAC-DR3-h.fits` 3407 rows + `table-4LAC-DR3-l.fits` 407 rows; `3814` valid fluxes, `1874` raw valid $z>0$).
   - **Critical upstream redshift-contamination bug caught:** 8 sources in `BLL`/`BCU` carry spurious $z < 0.005$ redshifts in the official 4LAC-DR3 FITS table—5 `BLL`s (`LEDA 571171`: FITS `z=0.00002`, actual `0.091`, 6dF foreground star; `1RXS J071939.2-401153`: FITS `z=0.00004`, actual `0.237`; `PMN J0601-7238`: FITS `z=0.00093` = LMC velocity, actual unknown; `B3 0824+420`: FITS `z=0.00132`, actual `0.223` [`0.225` in MMDC]; `RX J1311.1+0035`: FITS `z=0.00231`, actual `0.30452`) and 3 `BCU`s (`PMN J0511-6806` & `PKS 0542-735`: `z=0.00093` LMC; `B3 1510+472`: `z=0.00126`). (`SUMSS J142047-461431`, `bcu` at `z=0.005515`, lies just above the `0.005` cut and only enters `ALL_AGN`.) Because `LEDA 571171` `(103.5°, -41.9°)` and `1RXS J071939.2-401153` `(109.9°, -40.2°)` sit directly on top of Auger's 19-year dipole `(97°, -38°)`, omitting the filter created a spurious `equal_L` BL Lac excess ($\chi^2 = 58.33 \to 20.64$ at $f_{\rm BLL} = 3\%$ with $f_{\rm FSRQ}=0$; unconstrained $\Delta\chi^2 = 41.4$); filtering `grp in ("BLL","FSRQ","BCU") and z < 0.005` (while retaining real nearby RDGs `Cen A` `z=0.001800`, `M 87` `z=0.004283`, `Fornax A` `z=0.005871`, and `Circinus` `z=0.001448`) removes the artifact completely.
   - **Doppler factor matching & bright unmatched sources** (within `0.25°`, preferring `arXiv:2408.11624` Table 2 [26 AGNs] over Rodrigues et al. 2024 `Gamma` [310 blazars, keyed on `(RA, dec)`]): `BLL: 77/870` ($\mathcal{D}_{\rm med}=8.26$, IQR `5.90–12.00`), `FSRQ: 232/792` ($\mathcal{D}_{\rm med}=17.40$, IQR `11.78–22.35`), `RDG: 9/41` ($\mathcal{D}_{\rm med}=2.20$, IQR `1.30–3.40`). Unmatched faint sources receive fiducial class medians `(BLL, FSRQ, RDG) = (6.0, 15.0, 1.5)`, swept across `(4,10,1.0)` and `(10,20,2.5)`. Top 8–16 EeV weights (`right = 0.0`):
     - `BLL raw`: `Mkn 421 (14.5%, D=14.5)`, **`BL Lac (7.3%, unmatched)`**, `PKS 2155-304 (4.3%, D=4.01)`, `S5 0716+71 (4.2%, D=10.4)`.
     - `BLL D^-4`: **`Mkn 180 (52.5%, D=1.40)`**, `1ES 2344+514 (9.8%, D=2.7)`, `PKS 2155-304 (8.4%, D=4.01)`, **`BL Lac (2.8%, unmatched)`**.
     - `FSRQ raw`: **`PKS 1510-089 (17.5%, unmatched)`**, `3C 273 (11.7%, D=4.59)`, `PKS 0736+01 (6.7%, D=17.6)`, `OX 169 (5.1%, D=7.78)`. *(Also note `CTA 102` and `PKS 1830-211` lack matched Doppler factors.)*
     - `FSRQ D^-4`: **`3C 273 (72.3%, D=4.59)`**, `PMN J0017-0512 (6.8%, D=4.26)`, `OX 169 (3.8%, D=7.78)`, `4C +49.22 (3.1%, D=4.96)`.
     - `RDG raw`: **`NGC 1275 (57.9%, D=7.5)`**, `Cen A (10.6%, D=1.0)`, `Cen B (3.9%, D=2.3)`, `M 87 (3.1%, D=1.3)`.
     - `RDG D^-4`: **`Cen A (63.4%, D=1.0)`**, `Fornax A (7.0%, D=1.0)`, `M 87 (6.4%, D=1.3)`, **`3C 120 (3.3%, unmatched)`**.
   - **$z > 0.9$ propagation-table cutoff:** `analyze_pc011259.py` uses `right = 0.0` in `np.interp`, cleanly zeroing the 501 `FSRQ`s beyond $z = 0.9$ rather than clamping them to $z = 0.9$.
2. **Pierre Auger 19-year 3D dipole** ([`arXiv:2408.05292`](https://arxiv.org/html/2408.05292), Table 1): `4–8 EeV` (`d=1.7%, RA=92°, Dec=-52°`), `8–16 EeV` (`6.5%, 93°, -29°`), `16–32 EeV` (`9.4%, 93°, -51°`), `≥32 EeV` (`17%, 144°, -51°`), `≥8 EeV` (`7.4%, 97°, -38°`). Full-efficiency sky combines vertical (`θ < 60°`) + inclined (`60° < θ < 80°`) events (`θ_max = 80°`, `lat = -35.2°`, sky fraction `0.854`).
3. **Pierre Auger energy spectrum >2.5 EeV** ([`arXiv:2008.06486`](https://arxiv.org/html/2008.06486), 20 bins incl. 2 upper limits) and **$X_{\max}$ moments** ([`arXiv:1409.4809`](https://arxiv.org/html/1409.4809), 18 bins).
4. **Top-4 starburst galaxies (`SBG`)** from `arXiv:2608.23107v2` Table 2 / Auger `2305.16693`: M82 (`18.6%`), NGC 253 (`13.6%`), NGC 4945 (`16.0%`), M83 (`6.3%`).

---

## 3. Physical Formulation, Validation & Convergence Tests

### 3.1 1D Mixed-Nuclear Propagation Kernel (`uhecr_prop.py`)

Five species `(H, He, N, Si, Fe)` evolve on a uniform $\log_{10}(E/\text{eV}) \in [17.8, 21.2]$ grid ($n_E = 120$, $n_z = 80$, $z_{\max} = 1.0$) with flat $\Lambda$CDM ($H_0=67.4$, $\Omega_m=0.315$):
- **Bethe–Heitler pair production on CMB:** exact Chodorowski, Zdziarski & Sikora (1992, ApJ 400, 181) Eq. (3.11), (3.14), (3.16), (3.18) $\varphi(k)$ fit (continuous across $k=25$: `669.368 → 670.525`, `0.17%`), scaled by $(Z^2/A)(1+z)^3 \beta_p((1+z)E/A)$. Verified proton loss lengths: `l_BH = 25,616 / 3,122 / 1,360 / 1,189 / 1,466 / 2,156 Mpc` at `1e18 / 3e18 / 1e19 / 3e19 / 1e20 / 3e20 eV`.
- **Photopion production on CMB:** Planck-averaged $\Delta(1232)$ Breit–Wigner + near-threshold direct $\pi^+ n$ + higher resonances + multi-pion continuum: `l_pg = 138.1 Mpc` at `1e20 eV`, `22.3 Mpc` at `3e20 eV` (`l_tot = 122.8 / 21.9 Mpc`).
- **Nuclear photodisintegration on CMB + local EBL** (GDR Lorentzian + quasi-deuteron plateau; CMB scales strictly `(1+z)^3`, EBL $u_{\rm EBL}\approx 0.017\text{ eV cm}^{-3}$ matching Franceschini+ 2008 / Domínguez+ 2011 scales `(1+z)^1.5`). 100 Mpc horizons: `He: 19.37`, `N: 19.78`, `Si: 20.04`, `Fe: 20.27` ($\log_{10} E/\text{eV}$). Fragment cascade `Fe→Si+28p, Si→N+14p, N→He+10p, He→4p` preserves Lorentz factor $E/A$ and **nucleon number to `rel_err = 4.82e-14`**. *(Caveat: this lumped 5-species cascade omits intermediate $A=1\text{--}56$ isotopes from single-nucleon stripping, which slightly broadens predicted $\sigma(X_{\max})$.)*
- **Hadronic interaction model:** exact **De Domenico et al. (2013, [`arXiv:1305.2331`](https://arxiv.org/html/1305.2331), Tables 24–26)** generalized Gumbel EPOS-LHC parametrization. At $10^{19}$ eV: `H (806.9 / 59.4)`, `He (773.4 / 38.3)`, `N (745.8 / 28.1)`, `Si (728.4 / 22.6)`, `Fe (709.1 / 17.0) g/cm²`.
- **Grid convergence** (`z=0.08` mixed spectrum): `(40, 30) → 0.1794`, `(80, 60) → 0.0803` vs `(160, 120)`; production `(120, 80)` vs `(200, 160)` achieves `max_rel_err = 2.75%`.

### 3.2 Exact UF23 C++ RK4 Liouville Backtracker (`uf23_backtrack.cc` + `uf23_src/`)

Both source files (`uf23_backtrack.cc` and BSD-licensed `uf23_src/UF23Field.cc`, alongside `UF23Field.h` and `Vector3.h`) are included directly in this folder and compiled automatically by `run_all.sh`. Anti-particles ($\kappa_L = 0.9250627743\text{ rad}/(\text{kpc}\,\mu\text{G}/\text{EV})$, Earth at `(-8.2, 0, 0) kpc`) are backtracked to **`R_GAL = 30.0 kpc`** across 11 rigidities `1.5–100 EV` on a Fibonacci sphere (`N_pix = 3072` prod.; `768` and `12288` for convergence).
- **Test 1 (`UF23::base(1,3,2)`):** `(-1.7697, 0.8571, 0.6636) µG` — exact README match.
- **Test 2 (uniform-$B$ cyclotron):** `rel_err = 1.29e-13`.
- **Test 3 (forward–backward round-trip at `R=10 EV`, `defl=14.48°`):** `path = 25.0000/25.0000 kpc`, `miss_dist_to_Sun = 5.977e-11 kpc`, `ang_err = 4.301e-05°`.
- **Test 3b (`R_GAL = 20` vs `30 kpc` at `R=5 EV`):** `mean_err = 0.8160°, max_err = 4.7517°` — motivating `R_GAL = 30.0 kpc` for **all 8 UF23 models**.
- **Test 4 (step-size convergence at `R=5 EV` vs `ds=0.0125 kpc`):** `ds=0.2 → 0.0030°`, **`ds=0.1 → 0.0012° (max 0.0209°)` [prod.]**, `ds=0.05 → 0.0007°`, `ds=0.025 → 0.0003°`.
- **Strong-lensing mechanism for `raw FSRQ`:** in `UF23::base` at `R = 3.14 EV`, northern/equatorial bright FSRQs `PKS 1510-089` (`0` pix within `10°`), `3C 273` (`1` pix), and `3C 279` (`0` pix) are strongly demagnified relative to `23.3` isotropic pixels, whereas `PKS 0736+01` (`6.7%` of `raw FSRQ` at `8–16 EeV`) is magnified **`2.2×`** (`52` pix) and deflected onto `(158.2°, -38.2°)` near Auger's southern dipole.

### 3.3 Exact Partial-Sky Exposure, Mixture Dipole & Optimization Convergence (`analyze_pc011259.py`)

- **IAU J2000 eq↔gal matrix:** `GC = (0.0000°, -0.0001°)`, `NGP = (+90.0000°)`, `NCP = (122.9319°, +27.1282°)`.
- **Weighted LSQ monopole+dipole recovery on Auger FoV:** `θ_max = 80°` (`max_err = 4.65e-16`), `θ_max = 60°` (`3.40e-16`).
- **vMF analytic dipole check** ($\sigma=15^\circ$, no GMF): `|d| = 2.79438` vs exact $3(\coth\kappa - 1/\kappa) = 2.79438$ (`rel_err = 1.58e-07`).
- **Exact partial-sky mixture linearity (zero `c0` bias):** Single localized southern components (e.g., `RDG` dominated by Cen A at `≥32 EeV`) yield LSQ monopole coefficient $c_{0,c} = 0.43 \ne 1$. We compute exact $(c_{0,c}, \vec{c}_c)$ per class and evaluate
  $$\vec{d}_{\rm mix}^{\,\rm exact}(f) = \frac{\sum_c f_c \vec{c}_c}{1 - \sum_c f_c + \sum_c f_c c_{0,c}},$$
  verified against direct LSQ on a mixed sky containing a South-Pole hotspot (`c0 = -0.096`): **`|d_direct - d_lin| = 8.33e-17`**.
- **Exact analytic-gradient profile optimization & refined `f_grid`:** Profile minimizations over the 3 nuisance fractions (`[FSRQ, RDG, SBG]` or `[BLL, RDG, SBG]`) use exact analytical gradients of $\chi^2(f)$ with multi-start SLSQP on a refined non-uniform grid (`0.0005` step on `[0, 0.02]`, `0.002` on `[0.02, 0.10]`, `0.01` on `[0.10, 1.0]`, 171 points), agreeing with brute-force 6-start optimization to `<1.3e-4` in $\chi^2$ (`0.0000` in range edges).
- **Angular-resolution & Galactic-plane infilling MC convergence (`base, D^-4, σ_10=15°`, joint `BLL+FSRQ+RDG+SBG+ISO`):**
  - `N_pix = 768 / 3072 / 12288`: `BLL Δχ²=2.71 hi = 0.0026 / 0.0027 / 0.0027`, `FSRQ hi = 0.0239 / 0.0221 / 0.0223`, `|c_RDG|(16–32) = 101.24% / 101.93% / 102.11%` (`c0 = 0.661 / 0.658 / 0.658`).
  - `|b|<10°` Galactic-plane infilling MC (`N_mc = 10 / 50 / 200`): `BLL hi = 0.0028 [0.0018,0.0043] / 0.0031 [0.0027,0.0043] / 0.0029 [0.0025,0.0042]`, `FSRQ hi = 0.0277 [0.0195,0.0898] / 0.0235 [0.0203,0.0778] / 0.0246 [0.0181,0.0607]`.

---

## 4. Results

### 4.1 Joint Auger Spectrum + $X_{\max}$ Fit (`outputs/spectrum_xmax_fit.json`, [`figures/fig1_spectrum_xmax_fit.png`](figures/fig1_spectrum_xmax_fit.png))

| Scenario | $\gamma_{\rm inj}$ | $\log_{10}(R_{\rm cut}/\text{V})$ | $f_{\rm inj}$ `[H, He, N, Si, Fe]` | $\chi^2_{\rm tot} / 27$ (`J`, `⟨Xmax⟩`, `σ`) | $p$-value |
|---|---|---|---|---|---|
| **`m = 0` (fiducial)** | `+0.20` | `18.80` | `[0.111, 0.496, 0.365, 0.021, 0.007]` | **`51.1`** (`8.8`, `23.1`, `19.1`) | `0.0034` |
| `m = 3` (SFR-like) | `-0.80` | `18.60` | `[0.000, 0.862, 0.125, 0.013, 0.000]` | `58.5` (`10.5`, `30.0`, `18.0`) | `0.0004` |
| `Xmax +8 g/cm²` | `-0.20` | `18.80` | `[0.000, 0.685, 0.313, 0.000, 0.003]` | `82.9` (`9.9`, `40.7`, `32.3`) | — |
| `Xmax −8 g/cm²` | `0.00` | `18.60` | `[0.000, 0.811, 0.133, 0.055, 0.001]` | `39.6` (`10.4`, `13.8`, `15.4`) | — |
| `E +14%` | `-0.20` | `18.70` | `[0.000, 0.784, 0.179, 0.035, 0.002]` | `53.6` (`11.4`, `24.6`, `17.6`) | — |
| `E −14%` | `+0.20` | `18.80` | `[0.000, 0.628, 0.368, 0.000, 0.005]` | `48.3` (`8.5`, `18.7`, `21.1`) | — |

The **arriving species mix** (`m=0` fiducial) transitions steadily to Nitrogen (`4–8 EeV`: `[27.4% H, 29.3% He, 39.9% N, 2.5% Si, 0.9% Fe]`; `8–16 EeV`: `[12.3%, 27.7%, 54.0%, 4.5%, 1.6%]`; `16–32 EeV`: `[2.3%, 15.0%, 72.0%, 7.5%, 3.2%]`; `≥32 EeV`: `[0.2%, 2.1%, 80.0%, 11.1%, 6.6%]`), giving typical rigidities $R = E/Z \approx 1.6\text{--}6.3\text{ EV}$ where UF23 deflects arrival directions by $35^\circ\text{--}70^\circ$.

### 4.2 Class-Specific UF23 Dipole Trajectories & `2608.23107v2` Check

See [`figures/fig2_dipole_sky_uf23.png`](figures/fig2_dipole_sky_uf23.png) and [`outputs/dipole_trajectories.json`](outputs/dipole_trajectories.json).
- **Reproducing `2608.23107v2`'s northern `ALL_AGN` dipole (`no_GMF`, `raw`, full-sky, `right=0.0`):** `40.6% (139.6°, +79.8°)` [`4–8`], `43.9% (138.0°, +77.3°)` [`8–16`], `46.3% (135.0°, +74.6°)` [`16–32`], `78.8% (140.7°, +66.0°)` [`≥32 EeV`]. Separating classes exposes why: `BLL` pulls strongly north (`(203°, +68°)`), `RDG` raw pulls toward `NGC 1275` (`(65°, +36°)`), and under `D^-4` `RDG` shifts to `Cen A` (`166°, -58°` after UF23 lensing—near Auger's `≥32 EeV` dipole at `(144°, -51°)`).

### 4.3 Joint Model-Conditional Profile-$\Delta\chi^2$ Ranges (`outputs/uf23_doppler_sweep.csv`, [`fig3`](figures/fig3_profile_likelihood_bounds.png), [`fig4`](figures/fig4_bounds_envelope_and_perbin.png))

Constant-with-energy fraction of Auger-observed events for **`E ≥ 8 EeV`** (`8–16, 16–32, ≥32 EeV`; isotropic null $\chi^2_{\rm iso} = 72.63/9, p = 4.64\times 10^{-12}$), under the **joint 4-component model `BLL + FSRQ + RDG + SBG + ISO`** ($\mathrm{ndof} = 9 - 4 = 5$, $\sigma_{10}=15^\circ$, `right = 0.0`). In every UF23 × proxy combination, the best-fit BL Lac fraction is $f_{\rm BLL} = 0$, so the `BLL` $\Delta\chi^2$ ranges start at `0`; for `FSRQ` we list full `[lo, hi]` intervals across the 8 UF23 models:

| Weighting Proxy | 8-UF23 $\chi^2_{\min}/5$ ($p$-value) | **`BLL` (`FSRQ` free)** $\Delta\chi^2 \le 2.71$ hi (`base`; `no_GMF`) | **`BLL` (`FSRQ` free)** $\Delta\chi^2 \le 3.84$ / **scaled** hi | `BLL` (`f_FSRQ=0`) $\Delta\chi^2 \le 2.71$ hi | **`FSRQ` (`BLL` free)** $\Delta\chi^2 \le 2.71$ `[lo, hi]` (`base`; `no_GMF`) | **`FSRQ` (`BLL` free)** **scaled** `[lo, hi]` | `f_BLL+f_FSRQ` free / pooled `BLZ` ($\Delta\chi^2 \le 2.71$ hi) |
|---|---|---|---|---|---|---|---|
| **`raw F_gamma`** | `29.38–48.49` (`2.8e-9`–`2.0e-5`) | **`0.51%–0.97%`** (`0.58%`; `0.87%`) | `0.72%–1.35%` / **`3.96%–5.43%`** | `0.28%–0.33%` | **`[16.5–36.9%, 32.6–67.9%]`** (`[21.7, 45.1%]`; `[0, 1.3%]`) | `[0–17.4%, 50.5–89.6%]` | `32.6–67.9%` / `0.31–0.37%` |
| **`D^-2 F_gamma`** | `41.52–51.27` (`7.6e-10`–`7.4e-8`) | **`0.39%–0.55%`** (`0.44%`; `0.71%`) | `0.55%–0.78%` / **`3.41%–3.99%`** | `0.34%–0.55%` | **`[0–3.1%, 1.4–20.6%]`** (`[0, 6.1%]`; `[0, 0.9%]`) | `[0, 8.2–37.5%]` | `1.4–20.6%` / `0.35–0.56%` |
| **`D^-4 F_gamma`** | `43.97–54.30` (`1.8e-10`–`2.4e-8`) | **`0.22%–0.32%`** (`0.27%`; `0.59%`) | `0.32%–0.45%` / **`2.15%–2.48%`** | `0.22%–0.32%` | **`[0, 0.9–13.7%]`** (`[0, 2.2%]`; `[0, 0.6%]`) | `[0, 6.9–28.1%]` | `0.9–13.7%` / `0.23–0.32%` |
| **`equal_L` ($1/d_L^2$)** | `35.75–52.26` (`4.8e-10`–`1.1e-6`) | **`0.75%–3.40%`** (`1.52%`; `4.74%`) | `1.05%–4.73%` / **`4.40%–19.29%`** | `3.80%–11.43%` | **`[0.9–3.1%, 3.7–6.2%]`** (`[1.8, 4.8%]`; `[6.0, 10.2%]`) | `[0–0.3%, 6.7–8.8%]` | `4.2–6.3%` / `4.22–11.43%` |

*(Notes: "scaled" uses the heuristic dispersion-scaled threshold $\Delta\chi^2_{\rm scaled} = 2.706 \times \max(1, \chi^2_{\min}/5)$. Individual UF23 models for `raw` `BLL` $\Delta\chi^2 \le 2.71$ upper edge: `expX 0.51%`, `cre10 0.54%`, `synCG 0.54%`, `base 0.58%`, `spur 0.70%`, `twistX 0.75%`, `neCL 0.80%`, `nebCor 0.97%`; for `equal_L` `BLL`: `twistX 0.75%`, `cre10 1.08%`, `neCL 1.37%`, `synCG 1.46%`, `base 1.52%`, `expX 1.94%`, `spur 2.16%`, `nebCor 3.40%`. Note why freeing `FSRQ` shifts `BLL` in opposite directions for `raw` vs `equal_L`: in `raw`, `FSRQ` drops $\chi^2_{\min}$ from `72.63 → 29.38–48.49` and partially re-adjusts as $f_{\rm BLL}$ increases from 0, relaxing `BLL` from `0.3%` to `0.5–1.0%`; in `equal_L`, `FSRQ` captures the southern dipole signal (`f_FSRQ = 2.4–4.6%`, dropping $\chi^2_{\min}$ by `8–22` units), eliminating the mild nonzero `f_BLL` preference seen when `f_FSRQ = 0` and tightening `BLL` from `3.8–11.4%` to `0.8–3.4%`.)*

- **All-4-bin (`4–100 EeV`, $\mathrm{ndof}=8$) joint cross-check (`UF23::base`):** `raw`: `BLL [0, 0.63%]`, `FSRQ [21.7%, 42.4%]` ($\chi^2_{\min}=47.29/8, p=1.4\times 10^{-7}$); `D^-2`: `BLL [0, 0.30%]`, `FSRQ [0.8%, 7.8%]` ($\chi^2_{\min}=51.87/8$); `D^-4`: `BLL [0, 0.26%]`, `FSRQ [0, 1.1%]` ($\chi^2_{\min}=52.01/8$); `equal_L`: `BLL [0, 1.81%]`, `FSRQ [0.9%, 2.9%]` ($\chi^2_{\min}=53.05/8$).
- **Per-bin joint $\Delta\chi^2 \le 2.71$ ranges (`UF23::base, D^-4, σ_10=15°`, `BLL+FSRQ+RDG+SBG+ISO`):**
  - `4–8 EeV` ($\chi^2_{\min}=1.13$): `BLL [0, 1.2%]`, `FSRQ [0, 2.0%]`, `RDG = 3.6% [1.1%, 7.5%]`
  - `8–16 EeV` ($\chi^2_{\min}=33.24$): `BLL [0, 0.3%]`, `FSRQ [0, 1.6%]`, `RDG = 3.8% [1.6%, 6.1%]`
  - `16–32 EeV` ($\chi^2_{\min}=2.07$): `BLL [0, 3.8%]`, `FSRQ = 19.0% [8.3%, 29.4%]`, `RDG = 1.5% [0, 6.0%]`
  - `≥32 EeV` ($\chi^2_{\min}=0.81$): `BLL [0, 6.0%]`, `FSRQ = 57.0% [0, 100%]`, `RDG = 4.0% [0, 12.6%]`
  *(Under `equal_L`, per-bin `BLL` upper edges are `6.3%, 1.6%, 13.7%, 10.9%` and `8–16 EeV` still has $\chi^2_{\min} = 28.10$; under `raw`, `8–16 EeV` has $\chi^2_{\min} = 8.68$ and `≥32 EeV` has $\chi^2_{\min} = 14.85$.)*
- **Turbulent scattering $\sigma_{10}$, class-median $\mathcal{D}$, composition, FoV, & source ablations (`outputs/sensitivities_and_bounds.json`, all joint `BLL+FSRQ+RDG+SBG+ISO`):**
  - `σ_10 = 5° → 60°` (`base, D^-4`): `BLL` $\Delta\chi^2 \le 2.71$ hi rises `0.21% → 1.64%`, `FSRQ` `[0, 6.5%] → [0, 16.8%]` ($\chi^2_{\min} = 47.08\text{--}50.26$ throughout); under `raw`, `BLL` rises `0.60% → 2.00%` and `FSRQ` upper edge rises `21.7% → 97.4%` ($\chi^2_{\min} = 31.88\text{--}43.74$); under `equal_L`, `BLL` rises `1.22% → 13.93%` and `FSRQ` `[0, 1.7%] → [22.3%, 40.7%]` while $\chi^2_{\min}$ drops from `54.52` (`5°`) to `12.39` (`60°`).
  - Class-median $\mathcal{D}$ (`low (4,10,1.0)` → `mid (6,15,1.5)` → `hi (10,20,2.5)`, `base D^-4`): `BLL` hi `0.46% → 0.27% → 0.22%`, `FSRQ` hi `7.7% → 2.2% → 2.1%`.
  - `m=3` SFR composition (`base, D^-4`): `BLL [0, 0.22%]`, `FSRQ [0, 1.9%]` ($\chi^2_{\min} = 52.23$).
  - Vertical-only Auger FoV (`θ_max=60°`): `BLL [0, 0.26%]`, `FSRQ [0, 2.2%]` ($\chi^2_{\min} = 51.36$).
  - Source ablations (`base`): removing `Mkn 421` leaves `BLL [0, 0.27%]` (`D^-4`) and `[0, 0.56%]` (`raw`); removing `AT20G J071043-385037` leaves `BLL [0, 0.50%]` and `FSRQ [19.6%, 43.6%]` (`raw`). Removing `Cen A` (`D^-4`) raises $\chi^2_{\min}$ from `50.26 → 61.36` when `f_FSRQ = 0`, but leaves $\chi^2_{\min} = 49.86$ when `FSRQ` is free (`f_FSRQ = 9.0% [4.7%, 13.3%]`, `BLL [0, 0.24%]`).

### 4.4 Goodness-of-Fit Residuals & Monte Carlo Misspecification-Coverage Diagnostic

Why do all fitted dipole models remain strongly rejected, and why can we not claim 95% CL frequentist coverage?
1. **Dominant `8–16 EeV` `+d_y` residual (`outputs/sensitivities_and_bounds.json`, `residuals_base_sig15`):** Auger's `8–16 EeV` dipole is $\vec{d}_{\rm obs} = (-0.30\%, +5.69\%, -3.10\%)$ (`RA = 93°, Dec = -29°`, $\sigma_{d_\perp} = 0.95\%$). Under `UF23::base` at $\sigma_{10} = 15^\circ$, the best-fit joint models predict only $d_y = +0.48\%$ (`D^-4`), $+0.56\%$ (`D^-2`), $+0.96\%$ (`equal_L`), or $+2.24\%$ (`raw`), leaving a `+3.5%` to `+5.2%` unmodeled residual in `8–16 EeV` alone ($\chi^2_{8\text{–}16} = 20.99\text{--}34.11$). Even when all 4 fractions float independently in every bin, `8–16 EeV` alone has $\chi^2_{\min} = 8.68$ (`raw`), `28.10` (`equal_L`), and `33.24` (`D^-4`) because none of the four catalogs under UF23 supplies the required `+d_y` vector at $8\text{--}16\text{ EeV}$ (where local large-scale structure / 2MRS galaxies deflected by the GMF point in Auger's dipole studies). Across all 8 UF23 models even at large $\sigma_{10} = 40^\circ\text{--}60^\circ$, `raw` ($\chi^2_{\min} \ge 20.24$) and `D^-4` ($\chi^2_{\min} \ge 40.92$) remain strongly rejected, and `equal_L` at extreme $\sigma_{10} = 60^\circ$ still yields $\chi^2_{\min} = 11.46\text{--}13.42$ ($p = 0.009\text{--}0.022$ for $\mathrm{ndof}=4$ once $\sigma_{10}$ is tuned).
2. **Monte Carlo coverage collapse under misspecification (`N_toy = 500`, `UF23::base`, joint model):** Generating synthetic Auger 3D dipole datasets from the exact covariance matrices around `f_BLL^true` (`0.5%` for `D^-4`, `2.0%` for `equal_L`) plus an unmodeled residual vector $\vec{\delta}_{\rm unmod}$:

| Scenario (`UF23::base`, `N_toy = 500`) | Mean $\chi^2_{\min}$ | Coverage of $\Delta\chi^2 \le 2.71$ | Coverage of $\Delta\chi^2 \le 3.84$ | Coverage of $\Delta\chi^2_{\rm scaled}$ |
|---|---|---|---|---|
| `D^-4` (`f_BLL = 0.5%`): well-specified ($\vec{\delta}=0$) | `6.5` | `99.8%` | `100.0%` | `100.0%` |
| `D^-4` (`f_BLL = 0.5%`): actual Auger residual $\vec{\delta}_{\rm obs}$ | `53.6` | **`1.6%`** | **`15.8%`** | `100.0%` |
| `D^-4` (`f_BLL = 0.5%`): anti-BLL residual ($\chi^2=45$) | `27.4` | **`6.4%`** | **`41.8%`** | `100.0%` |
| `equal_L` (`f_BLL = 2.0%`): well-specified ($\vec{\delta}=0$) | `6.1` | `100.0%` | `100.0%` | `100.0%` |
| `equal_L` (`f_BLL = 2.0%`): actual Auger residual $\vec{\delta}_{\rm obs}$ | `49.4` | **`20.4%`** | **`76.0%`** | `100.0%` |
| `equal_L` (`f_BLL = 2.0%`): anti-BLL residual ($\chi^2=45$) | `14.0` | **`29.8%`** | **`58.0%`** | `97.4%` |

Because the observed residual has a negative inner product with the northern `BLL` dipole, it systematically biases the profile slope at $f_{\rm BLL} = 0$ and destroys nominal frequentist coverage (`1.6%` and `20.4%` instead of `≥95%`). Even $\Delta\chi^2_{\rm scaled}$ is only a heuristic dispersion-scaled sensitivity range rather than a guaranteed frequentist confidence limit, since an unknown unmodeled component opposing a class could cancel its signal without enlarging $\chi^2_{\min}$.

### 4.5 Extragalactic Background Extension: Fixed 2MRS vs. Smooth UF23-Deflected $\vec{d}_{\rm EG}$

To test directly whether adding a physically motivated extragalactic background achieves an acceptable 3D dipole fit—and how `BLL`/`FSRQ` ranges respond when it does—`analyze_pc011259.py` evaluates two extensions (`background_extension_diagnostic` in [`outputs/sensitivities_and_bounds.json`](outputs/sensitivities_and_bounds.json)):

1. **Fixed 2MRS direction $(l, b) = (255^\circ, +50^\circ)$ (Auger `arXiv:2408.05292` Sec. V, deflected coherently through `UF23::base`, `ndof = 4`):** Adding one free amplitude $f_{\rm LSS}$ along $(255^\circ, +50^\circ)$ (with `<120 Mpc` horizon growth from `uhecr_prop.py`) sharply improves `equal_L` from $\chi^2_{\min} = 45.72/5$ down to **`9.61/4`** ($p = 0.048$; `BLL [0, 4.2%]`, `FSRQ [3.7%, 7.6%]`; `flat`: `10.45/4`, `BLL [0, 3.8%]`), while `raw` (`27.01/4`, `BLL [0, 0.73%]`), `D^-2` (`35.76/4`, `BLL [0, 0.69%]`), and `D^-4` (`39.11/4`, `BLL [0, 0.34%]`) remain rejected because at `8–16 EeV` under `m = 0` EPOS-LHC, UF23 deflects $(255^\circ, +50^\circ)$ to `RA ~ 145°` rather than Auger's `93°`.
2. **Smooth UF23-deflected extragalactic dipole background $\vec{d}_{\rm EG}$ (`I_EG = 1 + d_EG · u_eg`, $\sigma_{10} = 15^\circ$, 3 parameters):** With **zero blazars**, a smooth extragalactic dipole deflected through UF23 achieves a **statistically acceptable fit across all 8 UF23 models**: $\chi^2_{\min} = 9.52\text{--}10.91$ for $\mathrm{ndof} = 6$ (**$p = 0.091\text{--}0.147$**, $|\vec{d}_{\rm EG}| = 0.168\text{--}0.292$, pointing near $l = 226^\circ\text{--}244^\circ, b = -22^\circ$ to $-41^\circ$). Profiling `BLL + FSRQ + d_EG` ($\mathrm{ndof} = 4$) on `UF23::base` exposes the direct dipole-cancellation trade-off with the prior cap on $|\vec{d}_{\rm EG}|$:

| `UF23::base` (`BLL + FSRQ + d_EG`, `ndof = 4`) | $|\vec{d}_{\rm EG}| \le 0.25$ (physical LSS scale) | $|\vec{d}_{\rm EG}| \le 0.35$ | $|\vec{d}_{\rm EG}| \le 1.00$ (unconstrained) |
|---|---|---|---|
| **`raw F_gamma`** | $\chi^2_{\min}=9.76$ ($p=0.045$): `BLL [0, 6.1%]`, `FSRQ [0, 12.6%]` | $\chi^2_{\min}=8.56$ ($p=0.073$): `BLL [0, 10.3%]`, `FSRQ [0, 13.8%]` | $\chi^2_{\min}=6.88$ ($p=0.142$): `BLL [3.6, 28.2%]`, `FSRQ [0, 22.0%]` |
| **`D^-2 F_gamma`** | $\chi^2_{\min}=10.40$ ($p=0.034$): `BLL [0, 6.3%]`, `FSRQ [0, 10.3%]` | $\chi^2_{\min}=9.95$ ($p=0.041$): `BLL [0, 11.0%]`, `FSRQ [0, 11.2%]` | $\chi^2_{\min}=9.87$ ($p=0.043$): `BLL [0, 27.4%]`, `FSRQ [0, 12.0%]` |
| **`D^-4 F_gamma`** | $\chi^2_{\min}=9.97$ ($p=0.041$): `BLL [0, 4.0%]`, `FSRQ [0, 6.8%]` | $\chi^2_{\min}=8.87$ ($p=0.064$): `BLL [0, 7.1%]`, `FSRQ [0, 6.7%]` | $\chi^2_{\min}=6.71$ ($p=0.152$): `BLL [3.5, 21.7%]`, `FSRQ [0, 6.2%]` |
| **`equal_L`** | $\chi^2_{\min}=7.24$ ($p=0.124$): `BLL [0, 10.2%]`, `FSRQ [0, 7.6%]` | $\chi^2_{\min}=6.22$ ($p=0.183$): `BLL [0, 14.0%]`, `FSRQ [0, 9.8%]` | $\chi^2_{\min}=5.14$ ($p=0.273$): `BLL [0, 27.4%]`, `FSRQ [0, 21.0%]` |

Two physical consequences stand out: (i) adding a smooth UF23-deflected background collapses the `raw FSRQ` preference (`33% [21.7%, 45.1%]` $\to$ `0% [0, 12.6%–22.0%]`), confirming that the raw-FSRQ signal in the 4-catalog fit was absorbing unmodeled southern dipole power; and (ii) at a physically realistic background dipole cap ($|\vec{d}_{\rm EG}| \le 0.25$), `BLL` upper edges (`4.0%–10.2%`) closely mirror the heuristic dispersion-scaled catalog ranges (`2.4%–11.5%`), whereas allowing an unconstrained background ($|\vec{d}_{\rm EG}| \le 1$) lets $\vec{d}_{\rm EG}$ grow to `0.68–0.93` opposing the northern `BLL` dipole and widens `BLL` to `21.7%–28.2%`. This independently confirms why the tight `0.2%–1.0%` / `0.8%–3.4%` numbers from the rejected 4-catalog fit are strictly model-conditional $\Delta\chi^2$ ranges.

---

## 5. Comparison to Closest Prior Results

- **Sarmah, Chakraborty & Goswami (`arXiv:2608.23107v2`, 17 Dec 2026):** 4LAC-DR3 lumped `ALL_AGN` + 4 SBGs + isotropic smearing (no GMF, no Doppler de-beaming, no spectrum/$X_{\max}$, old Auger dipole data, non-Cartesian `amp+θ_sep` $\chi^2$) → $f_{\rm AGN} = 0, 23, 15, 20\%$. **New here:** separates `BLL`, `FSRQ`, and `RDG` (with both blazar classes free), adds Doppler de-beaming, all 8 coherent UF23 models, exact Sommers partial-sky exposure, spectrum+$X_{\max}$ propagation, the 4LAC-DR3 `z<0.005` corruption fix, and explicit goodness-of-fit/coverage diagnostics; finds model-conditional $\Delta\chi^2 \le 2.71$ `BLL` upper edges of `0.2%–1.0%` (flux-weighted) and `0.8%–3.4%` (`equal_L`, scaled up to `19.3%`), while exposing the `UF23 × raw-FSRQ` strong-lensing degeneracy (`32.6%–67.9%` unscaled, `50.5%–89.6%` scaled).
- **Sherman, Fang, Alves Batista & Menezes de Almeida (`arXiv:2404.17631`, 2024, ApJL, `doi:10.3847/2041-8213/ad4359`):** Demonstrated that gamma-ray-bright Fermi-LAT source populations overshoot the Auger large-scale dipole unless UHECR sources are largely gamma-ray dim. **New here:** resolves `BLL`, `FSRQ`, and `RDG` jointly across Doppler de-beaming proxies and all 8 coherent UF23 models, isolating the `raw FSRQ` strong-lensing degeneracy, the 4LAC-DR3 `z<0.005` bug, and the residual misspecification at `8–16 EeV`.
- **de Oliveira, Lang & Batista (`arXiv:2408.11624v2`, 2025):** 26 nearby AGNs (RGs + blazars combined) with Doppler de-beaming, no coherent GMF. **New here:** full 4LAC-DR3 (`1703` clean `BLL+FSRQ+RDG` AGNs), strict `BLL`/`FSRQ`/`RDG` separation, all 8 UF23 models, exact partial-sky mixture dipole.
- **Pierre Auger Collaboration (`arXiv:2305.16693`, JCAP01(2024)022):** Raw $\gamma$-AGN gave negative TS (`-2.1, -3.0`) dominated by Mkn 421, with no coherent GMF. Consistent with our tight model-conditional `BLL` ranges and extended across Doppler proxies and UF23.

---

## 6. Weakest Step & What Remains Open

**Weakest step:** The **strong rejection of every fitted 3D dipole model** ($\chi^2_{\min}/5 = 5.9\text{--}10.9$, $p = 1.8\times 10^{-10}$ to $2.0\times 10^{-5}$, driven by an unmodeled `+d_y` residual at `8–16 EeV`), which prevents interpreting profile-$\Delta\chi^2$ crossings as frequentist 95% CL upper limits; compounded by **Doppler-factor incompleteness** (`77/870` BLL, `232/792` FSRQ measured—including bright unmatched drivers `PKS 1510-089` [`17.5%` raw FSRQ] and `BL Lac` [`7.3%` raw BLL], plus `CTA 102`, `PKS 1830-211`, `3C 120`, while single matched sources `Mkn 180` [`52.5%` `D^-4 BLL`] and `3C 273` [`72.3%` `D^-4 FSRQ`] dominate de-beamed weights), unknown extragalactic turbulent deflections ($\sigma_{10}$ / IGMF), and the `UF23 × raw-FSRQ` strong-lensing degeneracy.

**Still open:**
1. Obtaining a statistically acceptable 3D dipole fit—for example by incorporating a realistic **local large-scale structure / galaxy-survey component (e.g., 2MRS)** deflected through UF23/turbulent GMF—so that calibrated frequentist confidence limits (rather than model-conditional $\Delta\chi^2$ ranges) can be derived.
2. Constraining an **unresolved isotropic high-$z$ blazar background**, sub-threshold faint BL Lacs below Fermi 4LAC-DR3 flux limits, or duty-cycle-averaged misaligned/flaring states, which dipole anisotropy alone cannot bound.
3. **Event-by-event Auger arrival-direction + $X_{\max}$ likelihoods**, hadronic interaction models beyond EPOS-LHC (Sibyll 2.3d, QGSJetII-04), an **exact $A=1\text{--}56$ nuclear cascade** (removing the lumped 5-species approximation), **3D turbulent+coherent IGMF/GMF backtracking**, and complete VLBI/variability Doppler factors plus spectroscopic redshift cleanup for 4LAC-DR3.

---

## 7. Files in This Folder

- `run_all.sh` — self-contained offline reproduction entry point (compiles `uf23_backtrack.cc` + `uf23_src/UF23Field.cc`, generates all UF23 maps, and runs `analyze_pc011259.py`).
- `uhecr_prop.py` — 1D mixed-nuclear propagator (exact CZS92 BH, photopion, CMB+EBL GDR cascade, exact De Domenico+ 2013 EPOS-LHC Gumbel $X_{\max}$ moments, built-in unit tests).
- `uf23_backtrack.cc` + `uf23_src/` (`UF23Field.cc`, `UF23Field.h`, `Vector3.h`) — C++ RK4 Liouville backtracker wrapping official BSD-licensed UF23 source.
- `analyze_pc011259.py` — full joint spectrum+$X_{\max}$+19-yr 3D dipole analysis, exact partial-sky mixture operator, `right=0.0` $z>0.9$ cutoff, analytic-gradient joint `BLL+FSRQ+RDG+SBG+ISO` profile-$\Delta\chi^2$ ranges, sweeps, ablations, convergence checks, Monte Carlo misspecification-coverage diagnostic, and 4 figures.
- `data_prepare_59.py` — optional pure-Python FITS/HTML builder with SHA-256 provenance.
- `data/` — `4lac_dr3_clean.csv`, `doppler_2408_table2.csv`, `auger_dipole_2408_05292.csv`, `auger_spectrum_2008_06486.csv`, `auger_xmax_1409_4809.csv`, `sbg_top4.csv`, `provenance.json`.
- `outputs/` — `spectrum_xmax_fit.json`, `uf23_doppler_sweep.csv`, `sensitivities_and_bounds.json`, `dipole_trajectories.json`.
- `figures/` — `fig1_spectrum_xmax_fit.png`, `fig2_dipole_sky_uf23.png`, `fig3_profile_likelihood_bounds.png`, `fig4_bounds_envelope_and_perbin.png`.
