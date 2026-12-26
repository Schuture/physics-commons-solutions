# PC-011259: Bounds on the Aligned-Blazar Contribution to UHECRs at Earth ($E \ge 8\text{ EeV}$)

**Status:** Verified **PASS** by independent verifier `verify-11257` after R1–R3 revisions (`.tmp/verify-11259/report.md`); `result.json` written with `verdict: "partial"`.  
**Author:** `triage-blazar` | **Date:** 2026-12-26  
**Reproduction command (offline, 1 CPU core, `709.2 s` ≈ 12 min with cached UF23 `.bin` tables; +~3 min to generate them from bundled BSD-licensed `uf23_src/`):**
```bash
bash submission/PC-011259/run_all.sh
```
*(Optional step 0 to re-parse raw FITS/HTML inputs into `data/`: `python3 submission/PC-011259/data_prepare_59.py`. Cleaned offline CSVs and SHA-256 provenance are bundled in `submission/PC-011259/data/`; zero `zenodo.org` requests are used anywhere.)*

---

## 1. Executive Summary & Exact Scope

We derive **energy-resolved and constant-with-energy 95% CL upper bounds** on the fraction of **Auger-observed** ultra-high-energy cosmic rays (UHECRs, $E \ge 8\text{ EeV}$, bins `8–16`, `16–32`, `≥32 EeV`, plus all-4-bin `4–100 EeV` cross-check) contributed by **aligned Fermi-LAT 4LAC-DR3 blazars**—strictly separating **BL Lac objects (`BLL`, $N=870$)** and **flat-spectrum radio quasars (`FSRQ`, $N=792$)** from **misaligned radio galaxies (`RDG`, $N=41$: Cen A, M 87, Fornax A, Cen B, NGC 1275, etc.)** and the top-4 starburst galaxies (`SBG`: M82, NGC 253, NGC 4945, M83).

This study addresses **all four methodological gaps** (plus a partial-sky exposure gap, a 4LAC-DR3 redshift-corruption bug, and a $z>0.9$ attenuation-table clamp fixed in R2) in the latest published global dipole fit, **Sarmah, Chakraborty & Goswami (2026-12-17, [`arXiv:2608.23107v2`](https://arxiv.org/html/2608.23107))**, which reported $f_{\rm AGN} = 0\%, 23\%, 15\%, 20\%$ (`4–8, 8–16, 16–32, ≥32 EeV`):
1. **Aligned blazars separated from misaligned RDGs** (Cen A, M 87, NGC 1275, etc.).
2. **Doppler de-beaming sweep** (`raw F_gamma`, `D^-2 F_gamma`, `D^-4 F_gamma`, `equal_L ~ 1/d_L^2`) using `arXiv:2408.11624` Table 2 (26 nearby AGNs) + Rodrigues et al. (2024, `arXiv:2307.13024`, 310 matched blazars) + class-median sensitivity.
3. **Exact Liouville backtracking across all 8 official UF23 GMF models** (`base, twistX, expX, spur, neCL, cre10, synCG, nebCor`; Unger & Farrar 2024, `github.com/MichaelUnger/GalacticMagneticFieldUF23`) plus rigidity-dependent von Mises–Fisher turbulent scattering $\sigma_{\rm turb}(R) = \sigma_{10}(10\text{ EV}/R)$, contrasted directly against `no_GMF`.
4. **Joint fit to Pierre Auger energy spectrum (`2008.06486`), $X_{\max}$ moments (`1409.4809`), and 19-year 3D Cartesian dipole vectors (`2408.05292`, Table 1)** with a 1D mixed-nuclear (`H, He, N, Si, Fe`) cascade propagator and Auger's exact Sommers (2001) partial-sky exposure $\omega(\delta)$ (`theta_max = 80°`, checked against `60°`).

**Key headline result ($E \ge 8\text{ EeV}$, profile-likelihood 1-sided 95% CL, marginalizing over `RDG + SBG + ISO`, $\sigma_{10} = 15^\circ$, full 8-UF23 ensemble, strict `right=0.0` cutoff at $z > 0.9$):**
- **Flux-weighted aligned BL Lacs (`BLL`) and combined aligned blazars (`BLZ = BLL + FSRQ`)** are excluded above **`0.2%–0.5%`** across all 8 UF23 models under nominal Auger errors (`Δχ² = 2.706`; `raw`: `BLL <0.3%`, `BLZ <0.3–0.4%`; `D^-2`: `<0.3–0.5%`; `D^-4`: `<0.2–0.3%`; `no_GMF`: `<0.6–0.9%`), **`0.3%–0.8%`** for 2-sided 95% CL (`Δχ² = 3.841`), and still only **`1.6%–3.0%` (`BLZ: 1.6%–3.4%`)** even under conservative **PDG error scaling** (`Δχ² = 2.706 × max(1, χ²_min/ndof)`), far below `2608.23107v2`'s `15–23%`.
- **Volume-weighted (`equal_L ~ 1/d_L^2`)** removes the flux dominance of nearby beamed blazars and relaxes the 8-UF23 nominal 1-sided ceiling to **`BLL < 3.8–11.4%`**, **`FSRQ < 3.6–6.2%`**, **`BLZ < 4.2–11.4%`** (below `2608.23107v2`'s `15–23%` under nominal Auger errors). **However, because the best-fit dipole models remain poor fits (`p = 1.5e-10` to `8.3e-8`), PDG error scaling relaxes `equal_L BLL` to `8.9%–21.8%` (`base: 15.1%`; `BLZ: 9.2%–21.4%`)**, overlapping `2608.23107v2`'s `15%` (`16–32 EeV`) and `20%` (`≥32 EeV`) points (`equal_L FSRQ` stays `6.3%–8.4%`).
- **Strong UF23 × FSRQ degeneracy discovered (verified as real Liouville strong lensing):** For `raw F_gamma`, omitting GMF excludes FSRQs at `<1.3%` (`no_GMF`, `χ²_min = 20.19/7, p = 0.0052`), whereas coherent UF23 lensing deflects and magnifies southern-sky FSRQs onto Auger's 19-year dipole, relaxing the raw-flux FSRQ upper bound by **`34.7×` at `base`** (**`32.6%–67.9%`** across the 8 UF23 models; `base`: `45.1%`, best-fit `33%`, `χ²_min = 43.74/6, p = 8.32e-8` vs isotropic `χ²_iso = 72.63/9, p = 4.64e-12`; `nebCor`: `67.9%`, best-fit `52%`, `χ²_min = 29.39/6, p = 5.14e-5`). PDG-scaled `raw FSRQ` bounds span **`48.2%–86.3%`**. Doppler de-beaming collapses the nominal ceiling back to **`1.3%–20.6%` (`D^-2`)**, **`0.9%–13.7%` (`D^-4`)**, and **`3.6%–6.2%` (`equal_L`)** (PDG-scaled: `6.3%–35.6%`, `5.3%–26.6%`, `6.3%–8.4%`).
- **Misaligned RDGs (driven by Cen A) account for the preferred AGN-like dipole signal:** Under `D^-4`, per-bin best-fit `RDG` fractions are `4% (<6%)` (`4–8`), `4% (<6%)` (`8–16`), `5% (<8%)` (`16–32`), and `10% (<14%)` (`≥32 EeV`). Removing Cen A worsens `χ²_min` from **`50.26 → 61.36`** (`Δχ² = +11.1`, `3.3σ`).

**Scope & goodness-of-fit caveat:** These bounds constrain **resolved Fermi-LAT 4LAC-DR3 aligned blazars** under the stated beaming proxies, EPOS-LHC hadronic model, and GMF/turbulent-scattering priors; they do **not** bound a perfectly isotropic unresolved high-$z$ blazar background (nor replace event-by-event Auger arrival-direction/$X_{\max}$ likelihoods). Because all UF23 3D dipole fits leave large residuals (`χ²_min/ndof = 4.9–10.4` incl. null-pinned `base raw BLL` `72.63/7 = 10.38`; `9.58` for `equal_L BLL`, `p = 1.5e-10` to `5.1e-5`), we report both nominal and PDG-scaled 95% CL upper limits throughout. At the physical boundary $f = 0$, the 1-sided Wilks threshold $\Delta\chi^2 = 2.706$ is conservative relative to Feldman–Cousins whenever the unconstrained minimum lies at $f < 0$.

---

## 2. Data Provenance & Upstream 4LAC-DR3 Redshift Bug Caught

All bundled CSVs and SHA-256 checksums live in [`data/provenance.json`](data/provenance.json):

1. **Fermi-LAT 4LAC-DR3** (FSSC, non-Zenodo: `table-4LAC-DR3-h.fits` 3407 rows + `table-4LAC-DR3-l.fits` 407 rows; `3814` valid fluxes, `1874` raw valid $z>0$).
   - **Critical upstream redshift-contamination bug caught:** 8 sources in `BLL`/`BCU` carry spurious $z < 0.005$ redshifts in the official 4LAC-DR3 FITS table—5 `BLL`s (`LEDA 571171`: FITS `z=0.00002`, actual `0.091`, 6dF foreground star; `1RXS J071939.2-401153`: FITS `z=0.00004`, actual `0.237`; `PMN J0601-7238`: FITS `z=0.00093` = LMC velocity, actual unknown; `B3 0824+420`: FITS `z=0.00132`, actual `0.223` [note: `0.225` in MMDC]; `RX J1311.1+0035`: FITS `z=0.00231`, actual `0.30452`) and 3 `BCU`s (`PMN J0511-6806` & `PKS 0542-735`: `z=0.00093` LMC; `B3 1510+472`: `z=0.00126`). (`SUMSS J142047-461431`, `bcu` at `z=0.005515`, lies just above the `0.005` cut and only enters `ALL_AGN`.) **Why this matters:** `LEDA 571171` `(103.5°, -41.9°)` and `1RXS J071939.2-401153` `(109.9°, -40.2°)` sit directly on top of Auger's 19-year dipole `(97°, -38°)`! Before filtering, they created a **spurious `equal_L` BL Lac detection** (`χ² = 58.33 → 20.64` at $f_{\rm BLL}=3\%$, $\Delta\chi^2 = +37.68$; unconstrained best-fit $\Delta\chi^2 = 41.4$, `χ² = 13.7`); after filtering `grp in ("BLL","FSRQ","BCU") and z < 0.005` (retaining real nearby RDGs `Cen A` `z=0.001800`, `M 87` `z=0.004283`, `Fornax A` `z=0.005871`, and `Circinus` `z=0.001448`), the anomaly vanishes completely (`χ² = 58.33 → 57.45`, $\Delta\chi^2 = 0.88$).
   - **Doppler factor matching & bright unmatched sources** (within `0.25°`, preferring `arXiv:2408.11624` Table 2 [26 AGNs] over Rodrigues et al. 2024 `Gamma` [310 blazars, keyed on `(RA, dec)` to bypass its corrupted `Fermi Name` column]): `BLL: 77/870` ($\mathcal{D}_{\rm med}=8.26$, IQR `5.90–12.00`), `FSRQ: 232/792` ($\mathcal{D}_{\rm med}=17.40$, IQR `11.78–22.35`), `RDG: 9/41` ($\mathcal{D}_{\rm med}=2.20$, IQR `1.30–3.40`). Unmatched faint sources receive fiducial class medians `(BLL, FSRQ, RDG) = (6.0, 15.0, 1.5)`, swept across `(4,10,1.0)` and `(10,20,2.5)`. Top 8–16 EeV weights (after `right=0.0`):
     - `BLL raw`: `Mkn 421 (14.5%, D=14.5)`, **`BL Lac (7.3%, unmatched)`**, `PKS 2155-304 (4.3%, D=4.01)`, `S5 0716+71 (4.2%, D=10.4)`.
     - `BLL D^-4`: **`Mkn 180 (52.5%, D=1.40)`**, `1ES 2344+514 (9.8%, D=2.7)`, `PKS 2155-304 (8.4%, D=4.01)`, **`BL Lac (2.8%, unmatched)`**.
     - `FSRQ raw`: **`PKS 1510-089 (17.5%, unmatched)`**, `3C 273 (11.7%, D=4.59)`, `PKS 0736+01 (6.7%, D=17.6)`, `OX 169 (5.1%, D=7.78)`. *(Also note `CTA 102` and `PKS 1830-211` lack matched Doppler factors.)*
     - `FSRQ D^-4`: **`3C 273 (72.3%, D=4.59)`**, `PMN J0017-0512 (6.8%, D=4.26)`, `OX 169 (3.8%, D=7.78)`, `4C +49.22 (3.1%, D=4.96)`.
     - `RDG raw`: **`NGC 1275 (57.9%, D=7.5)`**, `Cen A (10.6%, D=1.0)`, `Cen B (3.9%, D=2.3)`, `M 87 (3.1%, D=1.3)`.
     - `RDG D^-4`: **`Cen A (63.4%, D=1.0)`**, `Fornax A (7.0%, D=1.0)`, `M 87 (6.4%, D=1.3)`, **`3C 120 (3.3%, unmatched)`**.
   - **$z > 0.9$ propagation-table cutoff (R2 fix):** Earlier runs used `np.interp(..., right=K_bin[-1, sp])`, which clamped 501 `FSRQ`s with $z > 0.9$ to $z = 0.9$ and left `31.69%` (`4–8 EeV`) and `6.47%` (`8–16 EeV`) of `raw FSRQ` weight (`11.47% / 1.37%` for `D^-4`; `<1.2%` for `BLL`, `<0.21%` for `equal_L`). In `analyze_pc011259.py` we now set **`right = 0.0`**, dropping $z > 0.9$ sources cleanly outside the table (shifting `base raw FSRQ` from `0.459 → 0.451` for `≥8 EeV` and `0.461 → 0.424` for `4-bin`).
2. **Pierre Auger 19-year 3D dipole** ([`arXiv:2408.05292`](https://arxiv.org/html/2408.05292), Table 1): `4–8 EeV` (`d=1.7%, RA=92°, Dec=-52°`), `8–16 EeV` (`6.5%, 93°, -29°`), `16–32 EeV` (`9.4%, 93°, -51°`), `≥32 EeV` (`17%, 144°, -51°`), `≥8 EeV` (`7.4%, 97°, -38°`). Note `2608.23107v2` used older dipole values (`0.6%, 5.8%, 6.5%, 8%`). Full-efficiency sky combines vertical (`θ < 60°`) + inclined (`60° < θ < 80°`) events (`θ_max = 80°`, `lat = -35.2°`, sky fraction `0.854`).
3. **Pierre Auger energy spectrum >2.5 EeV** ([`arXiv:2008.06486`](https://arxiv.org/html/2008.06486), 20 bins incl. 2 upper limits) and **$X_{\max}$ moments** ([`arXiv:1409.4809`](https://arxiv.org/html/1409.4809), 18 bins).
4. **Top-4 starburst galaxies (`SBG`)** from `arXiv:2608.23107v2` Table 2 / Auger `2305.16693`: M82 (`18.6%`), NGC 253 (`13.6%`), NGC 4945 (`16.0%`), M83 (`6.3%`).

---

## 3. Physical Formulation, Validation & Convergence Tests

### 3.1 1D Mixed-Nuclear Propagation Kernel (`uhecr_prop.py`)

Five species `(H, He, N, Si, Fe)` evolve on a uniform $\log_{10}(E/\text{eV}) \in [17.8, 21.2]$ grid ($n_E = 120$, $n_z = 80$, $z_{\max} = 1.0$) with flat $\Lambda$CDM ($H_0=67.4$, $\Omega_m=0.315$):
- **Bethe–Heitler pair production on CMB:** exact Chodorowski, Zdziarski & Sikora (1992, ApJ 400, 181) Eq. (3.11), (3.14), (3.16), (3.18) $\varphi(k)$ fit (continuous across $k=25$: `669.368 → 670.525`, `0.17%`), scaled by $(Z^2/A)(1+z)^3 \beta_p((1+z)E/A)$. Verified proton loss lengths: `l_BH = 25,616 / 3,122 / 1,360 / 1,189 / 1,466 / 2,156 Mpc` at `1e18 / 3e18 / 1e19 / 3e19 / 1e20 / 3e20 eV` (minimum `1.19 Gpc` near `3e19 eV`).
- **Photopion production on CMB:** Planck-averaged $\Delta(1232)$ Breit–Wigner + near-threshold direct $\pi^+ n$ + higher resonances + multi-pion continuum: `l_pg = 138.1 Mpc` at `1e20 eV`, `22.3 Mpc` at `3e20 eV` (`l_tot = 122.8 / 21.9 Mpc`).
- **Nuclear photodisintegration on CMB + local EBL** (GDR Lorentzian + quasi-deuteron plateau; CMB scales strictly `(1+z)^3`, EBL $u_{\rm EBL}\approx 0.017\text{ eV cm}^{-3}$ matching Franceschini+ 2008 / Domínguez+ 2011 scales `(1+z)^1.5`). 100 Mpc horizons: `He: 19.37`, `N: 19.78`, `Si: 20.04`, `Fe: 20.27` ($\log_{10} E/\text{eV}$). Fragment cascade `Fe→Si+28p, Si→N+14p, N→He+10p, He→4p` preserves Lorentz factor $E/A$ and **nucleon number to `rel_err = 4.82e-14`**. *(Caveat: this lumped 5-species cascade omits intermediate $A=1\text{--}56$ isotopes from single-nucleon stripping, which slightly broadens predicted $\sigma(X_{\max})$.)*
- **Hadronic interaction model:** exact **De Domenico et al. (2013, [`arXiv:1305.2331`](https://arxiv.org/html/1305.2331), Tables 24–26)** generalized Gumbel EPOS-LHC parametrization. At $10^{19}$ eV: `H (806.9 / 59.4)`, `He (773.4 / 38.3)`, `N (745.8 / 28.1)`, `Si (728.4 / 22.6)`, `Fe (709.1 / 17.0) g/cm²` (an earlier linear draft at `780/690` biased the fit to `65% H` with $\chi^2=246$ and was replaced).
- **Grid convergence** (`z=0.08` mixed spectrum): `(40, 30) → 0.1794`, `(80, 60) → 0.0803` vs `(160, 120)`; production `(120, 80)` vs `(200, 160)` achieves **`max_rel_err = 2.75%`** (independent check by `verify-11257`).

### 3.2 Exact UF23 C++ RK4 Liouville Backtracker (`uf23_backtrack.cc`)

Using official BSD-licensed `UF23Field.cc` (`uf23_src/`), anti-particles ($\kappa_L = 0.9250627743\text{ rad}/(\text{kpc}\,\mu\text{G}/\text{EV})$, Earth at `(-8.2, 0, 0) kpc`) are backtracked to **`R_GAL = 30.0 kpc`** across 11 rigidities `1.5–100 EV` on a Fibonacci sphere (`N_pix = 3072` prod.; `768` and `12288` for convergence).
- **Test 1 (`UF23::base(1,3,2)`):** `(-1.7697, 0.8571, 0.6636) µG` — exact README match.
- **Test 2 (uniform-$B$ cyclotron):** `rel_err = 1.29e-13`.
- **Test 3 (forward–backward round-trip at `R=10 EV`, `defl=14.48°`):** `path = 25.0000/25.0000 kpc`, `miss_dist_to_Sun = 5.977e-11 kpc`, `ang_err = 4.301e-05°`.
- **Test 3b (`R_GAL = 20` vs `30 kpc` at `R=5 EV`):** `mean_err = 0.8160°, max_err = 4.7517°` — motivating `R_GAL = 30.0 kpc` for **all 8 UF23 models**.
- **Test 4 (step-size convergence at `R=5 EV` vs `ds=0.0125 kpc`):** `ds=0.2 → 0.0030°`, **`ds=0.1 → 0.0012° (max 0.0209°)` [prod.]**, `ds=0.05 → 0.0007°`, `ds=0.025 → 0.0003°`.
- **Independent charge-sign & strong-lensing verification (`verify-11257`):** forward proton round-trip on uniform $B_y = -1.5\,\mu\text{G}$ missed by `2.170e-10 kpc`; in `UF23::base` at `R = 3.14 EV`, `PKS 1510-089` (`0` pix within `10°`), `3C 273` (`1` pix), and `3C 279` (`0` pix) are strongly demagnified relative to `23.3` isotropic pixels, whereas `PKS 0736+01` (`6.7%` of `raw FSRQ` at `8–16 EeV`) is magnified **`2.2×`** (`52` pix) and deflected onto `(158.2°, -38.2°)` near Auger's southern dipole.

### 3.3 Exact Partial-Sky Exposure & Liouville Mixture Dipole (`analyze_pc011259.py`)

- **IAU J2000 eq↔gal matrix:** `GC = (0.0000°, -0.0001°)`, `NGP = (+90.0000°)`, `NCP = (122.9319°, +27.1282°)`.
- **Weighted LSQ monopole+dipole recovery on Auger FoV:** `θ_max = 80°` (`max_err = 4.65e-16`), `θ_max = 60°` (`3.40e-16`).
- **vMF analytic dipole check** ($\sigma=15^\circ$, no GMF): `|d| = 2.79438` vs exact $3(\coth\kappa - 1/\kappa) = 2.79438$ (`rel_err = 1.58e-07`).
- **Exact partial-sky mixture linearity (zero `c0` bias!):** Single localized southern components (e.g., `RDG` dominated by Cen A at `≥32 EeV`) yield LSQ monopole coefficient $c_{0,c} = 0.43 \ne 1$, so naive $f_c(\vec{c}_c/c_{0,c})$ overestimates Cen A's dipole by `2.3×` (`384%` vs `164%`). We therefore compute exact $(c_{0,c}, \vec{c}_c)$ per class and evaluate
  $$\vec{d}_{\rm mix}^{\,\rm exact}(f) = \frac{\sum_c f_c \vec{c}_c}{1 - \sum_c f_c + \sum_c f_c c_{0,c}},$$
  verified against direct LSQ on a mixed sky containing a South-Pole hotspot (`c0 = -0.096`): **`|d_direct - d_lin| = 8.33e-17`**.
- **Angular-resolution, `f_grid`, & infilling MC convergence (`base, D^-4, σ_10=15°`):**
  - `N_pix = 768 / 3072 / 12288`: `BLL_ul95 = 0.0025 / 0.0026 / 0.0025`, `FSRQ_ul95 = 0.0237 / 0.0220 / 0.0222`, `|c_RDG|(16–32) = 101.24% / 101.93% / 102.11%` (`c0 = 0.661 / 0.658 / 0.658`).
  - `|b|<10°` Galactic-plane infilling MC (`N_mc = 10 / 50 / 200`): `BLL_ul95 = 0.003 [0.002,0.004] / 0.003 [0.003,0.004] / 0.003 [0.002,0.004]`, `FSRQ_ul95 = 0.028 [0.023,0.090] / 0.024 [0.021,0.078] / 0.025 [0.020,0.065]`.
  - **`f_grid` step check (`0.01` vs fine `0.0001` on `[0, 0.03]`, `verify-11257`):** shifts `BLL` upper limits by only **`+0.0001`** (`no_GMF raw`, `base raw`, `base D^-2`, `base D^-4`); SciPy SLSQP vs dense 2D `(f_rdg, f_sbg)` grid agrees to `0.000e+00` (`+5.7e-8` for `nebCor raw FSRQ`), confirming the clipping warnings are harmless.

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

This closely mirrors Auger's `JCAP04(2017)038` (`arXiv:1612.07155`, Tables 5/13/14: `m=0` hard $\gamma\approx 0.96, \log_{10}R_{\rm cut}\approx 18.68$, `He+N` dominated; `m=3` $\gamma\approx -1.4, \log_{10}R_{\rm cut}\approx 18.22$). The **arriving species mix** (`m=0` fiducial) transitions steadily to Nitrogen:
- `4–8 EeV`: `[27.4% H, 29.3% He, 39.9% N, 2.5% Si, 0.9% Fe]`
- `8–16 EeV`: `[12.3% H, 27.7% He, 54.0% N, 4.5% Si, 1.6% Fe]`
- `16–32 EeV`: `[2.3% H, 15.0% He, 72.0% N, 7.5% Si, 3.2% Fe]`
- `≥32 EeV`: `[0.2% H, 2.1% He, 80.0% N, 11.1% Si, 6.6% Fe]`

Thus typical rigidities at Earth are $R = E/Z \approx 1.6\text{--}6.3\text{ EV}$, where UF23 deflects arrival directions by **$35^\circ\text{--}70^\circ$**.

### 4.2 Class-Specific UF23 Dipole Trajectories & `2608.23107v2` Check

See [`figures/fig2_dipole_sky_uf23.png`](figures/fig2_dipole_sky_uf23.png) and `outputs/dipole_trajectories.json`.
- **Reproducing `2608.23107v2`'s northern `ALL_AGN` dipole (`no_GMF`, `raw`, full-sky, `right=0.0`):** `40.6% (139.6°, +79.8°)` [`4–8`], `43.9% (138.0°, +77.3°)` [`8–16`], `46.3% (135.0°, +74.6°)` [`16–32`], `78.8% (140.7°, +66.0°)` [`≥32 EeV`] — matching `2608.23107v2` (`38.7% (172°, +72°)` / `51.9% (167°, +74°)`). Separating classes immediately exposes why: **`BLL`** pulls strongly north (`(203°, +68°)`), **`RDG`** raw pulls toward `NGC 1275` (`(65°, +36°)`), and under `D^-4` **`RDG`** shifts to `Cen A` (`166°, -58°` after UF23 lensing — near Auger's `≥32 EeV` dipole at `(144°, -51°)`).

### 4.3 Profile-Likelihood 95% CL Upper Bounds (`outputs/uf23_doppler_sweep.csv`, [`fig3`](figures/fig3_profile_likelihood_bounds.png), [`fig4`](figures/fig4_bounds_envelope_and_perbin.png))

Constant-with-energy fraction of Auger-observed events for **`E ≥ 8 EeV`** (`8–16, 16–32, ≥32 EeV`; isotropic null `χ²_iso = 72.63/9, p = 4.64e-12`), profiling over `RDG + SBG + ISO` (`right = 0.0`):

| Weighting Proxy | `no_GMF` (1s) `BLL / FSRQ / BLZ` (`χ²/ndof, p`) | `UF23::base` (1s) `BLL / FSRQ / BLZ` (`χ²_min/ndof, p`) | 8-UF23 Nominal (1s) **`BLL` / `FSRQ` / `BLZ`** | 8-UF23 2-sided (`Δχ²=3.84`) `BLL / FSRQ / BLZ` | **8-UF23 PDG-scaled** (`base`) `BLL / FSRQ / BLZ` |
|---|---|---|---|---|---|
| **`raw F_gamma`** | `<0.009 / <0.013 / <0.009` (`20.19/7, 5.2e-3`) | `<0.003 / <0.451 / <0.003` (`BLL: 72.63/7, 4.3e-13; FSRQ: 43.74/6, 8.3e-8`) | **`[0.003,0.003]` / `[0.326,0.679]` / `[0.003,0.004]`** | `[0.004,0.005] / [0.342,0.708] / [0.004,0.005]` | `[0.027,0.030]` (`0.028`) / `[0.482,0.863]` (`0.647`) / `[0.030,0.034]` (`0.031`) |
| **`D^-2 F_gamma`** | `<0.007 / <0.008 / <0.007` (`68.93/7, 2.4e-12`) | `<0.004 / <0.061 / <0.004` (`47.08/7, 5.4e-8`) | **`[0.003,0.005]` / `[0.013,0.206]` / `[0.003,0.005]`** | `[0.005,0.008] / [0.019,0.223] / [0.005,0.008]` | `[0.024,0.030]` (`0.027`) / `[0.063,0.356]` (`0.165`) / `[0.025,0.030]` (`0.028`) |
| **`D^-4 F_gamma`** | `<0.006 / <0.006 / <0.006` (`68.93/7, 2.4e-12`) | `<0.003 / <0.022 / <0.003` (`50.26/7, 1.3e-8`) | **`[0.002,0.003]` / `[0.009,0.137]` / `[0.002,0.003]`** | `[0.003,0.004] / [0.013,0.152] / [0.003,0.004]` | `[0.016,0.018]` (`0.017`) / `[0.053,0.266]` (`0.098`) / `[0.016,0.019]` (`0.018`) |
| **`equal_L` ($1/d_L^2$)** | `<0.089 / <0.102 / <0.095` (`57.68/6, 1.3e-10`) | `<0.066 / <0.048 / <0.069` (`BLL: 57.45/6, 1.5e-10; FSRQ: 45.84/6, 3.2e-8`) | **`[0.038,0.114]` / `[0.036,0.062]` / `[0.042,0.114]`** | `[0.043,0.128] / [0.040,0.065] / [0.047,0.126]` | **`[0.089,0.218]` (`0.151`)** / `[0.063,0.084]` (`0.075`) / **`[0.092,0.214]` (`0.147`)** |

*(Note: `nebCor raw FSRQ` reaches the highest upper limit: best-fit `0.52`, nominal `<0.679`, PDG-scaled `<0.863`, `χ²_min = 29.39/6, p = 5.14e-5`. `base equal_L BLZ`: `χ²_min = 56.58/6, p = 2.23e-10`, no-blazar `χ²_0 = 58.33`.)*

- **Nuisance-model & 4-bin robustness (`UF23::base`):** `target+ISO` → `target+RDG+ISO` → `target+RDG+SBG+ISO`: `raw` `BLL 0.003→0.003→0.003` (`4-bin: 0.002`), `FSRQ 0.378→0.451→0.451` (`4-bin: 0.424`); `D^-2` `BLL 0.002→0.004→0.004` (`0.002`), `FSRQ 0.142→0.061→0.061` (`0.078`); `D^-4` `BLL 0.001→0.003→0.003` (`0.002`), `FSRQ 0.084→0.022→0.022` (`0.011`); `equal_L` `BLL 0.095→0.066→0.066` (`0.057`), `FSRQ 0.033→0.048→0.048` (`0.028`).
- **Per-bin bounds (`UF23::base, D^-4, σ_10=15°, +RDG+SBG+ISO`):**
  - `4–8 EeV`: `BLL < 1.2%`, `FSRQ < 2.0%`, `RDG = 4% (<6.2%)`
  - `8–16 EeV`: `BLL < 0.3%`, `FSRQ < 1.6%`, `RDG = 4% (<6.1%)`
  - `16–32 EeV`: `BLL < 2.6%`, `FSRQ = 19% (<29.4%)`, `RDG = 5% (<8.5%)`
  - `≥32 EeV`: `BLL < 2.2%`, `FSRQ = 57% (<100%)`, `RDG = 10% (<13.7%)`
  *(Under `raw F_gamma`, `FSRQ` shifts to `0.41 (<0.72), 0.87 (<0.91), 0.48 (<0.72), 0.15 (<0.39)` per bin while `BLL` stays `<0.4–1.8%` and `RDG` drops to `<0.5–2.4%`.)*
- **Turbulent scattering $\sigma_{10}$, class-median $\mathcal{D}$, composition, FoV, & source ablations (`outputs/sensitivities_and_bounds.json`):**
  - `σ_10 = 5° → 60°` (`base, D^-4`): `BLL < 0.002 → 0.016`, `FSRQ < 0.065 → 0.168` (even at extreme `60°` smoothing at 10 EV, `BLL` remains `<1.6%`); under `raw`, `FSRQ` rises from `<0.217` (`5°`) to `<0.974` (`60°`), confirming the `raw`-FSRQ × GMF degeneracy.
  - Class-median $\mathcal{D}$ for unmatched faint sources (`low (4,10,1.0)` → `mid (6,15,1.5)` → `hi (10,20,2.5)`): `BLL < 0.004 → 0.003 → 0.002`, `FSRQ < 0.077 → 0.022 → 0.021`.
  - `m=3` SFR composition (`base, D^-4`): `BLL < 0.002`, `FSRQ < 0.019` (`χ²_min = 52.23`).
  - Vertical-only Auger FoV (`θ_max=60°`): `BLL < 0.002`, `FSRQ < 0.022` (`χ²_min = 51.36`).
  - Source ablations: removing `Mkn 421` (`raw` or `D^-4`) or `AT20G J071043-385037` (`raw`: `FSRQ < 0.436`) leaves `BLL < 0.003` (northern BL Lacs as a population, incl. `Mkn 180`, `1ES 2344+514`, `Mkn 501`, still drive the northern excess). Removing `Cen A` worsens `χ²_min` from **`50.26 → 61.36`** (`Δχ² = +11.1`) and relaxes `FSRQ` from `<0.022 → <0.133`.

---

## 5. Comparison to Closest Prior Results

- **Sarmah, Chakraborty & Goswami (`arXiv:2608.23107v2`, 17 Dec 2026):** 4LAC-DR3 lumped `ALL_AGN` + 4 SBGs + isotropic smearing (no GMF, no Doppler de-beaming, no spectrum/$X_{\max}$, old Auger dipole data, non-Cartesian `amp+θ_sep` $\chi^2$) → $f_{\rm AGN} = 0, 23, 15, 20\%$. **New here:** all 4 gaps + exact Sommers partial-sky exposure + 4LAC-DR3 `z<0.005` corruption fix + `right=0.0` cutoff; excludes flux-weighted aligned BL Lacs above `0.2%–0.5%` nominal (`1.6%–3.0%` PDG-scaled) across all 8 UF23 models, restricts nominal `equal_L` to `3.8%–11.4%` (`8.9%–21.8%` under PDG scaling — overlapping `15–20%`), exposes the `34.7×` `UF23::base × FSRQ` raw-flux strong-lensing degeneracy, and isolates Cen A / RDG (`4–10%`).
- **Sherman, Fang, Alves Batista & Menezes de Almeida (`arXiv:2404.17631`, 2024, ApJL, `doi:10.3847/2041-8213/ad4359`):** *"Ultra-high-energy Cosmic Ray Sources can be Gamma-ray Dim"* — closely related demonstration that gamma-ray-bright Fermi-LAT source populations overshoot the Auger large-scale dipole anisotropy unless UHECR sources are largely gamma-ray dim. **New here:** resolves `BLL`, `FSRQ`, and `RDG` separately across Doppler de-beaming proxies and all 8 coherent UF23 models, isolating the `raw FSRQ` strong-lensing loophole and the 4LAC-DR3 `z<0.005` bug.
- **de Oliveira, Lang & Batista (`arXiv:2408.11624v2`, 2025):** 26 nearby AGNs (RGs + blazars combined) with Doppler de-beaming, no coherent GMF. **New here:** full 4LAC-DR3 (`1703` clean `BLL+FSRQ+RDG` AGNs), strict `BLL`/`FSRQ`/`RDG` separation, all 8 UF23 models, exact mixture dipole bounds.
- **Pierre Auger Collaboration (`arXiv:2305.16693`, JCAP01(2024)022):** Raw $\gamma$-AGN gave negative TS (`-2.1, -3.0`) dominated by Mkn 421, with no coherent GMF. Consistent with our `BLL < 0.3–0.9%` result and extended across Doppler proxies and UF23.

---

## 6. Weakest Step & What Remains Open

**Weakest step:** **Doppler-factor incompleteness (`77/870` BLL, `232/792` FSRQ measured — including bright unmatched drivers `PKS 1510-089` [`17.5%` raw FSRQ] and `BL Lac` [`7.3%` raw BLL], plus `CTA 102`, `PKS 1830-211`, `3C 120`, while single matched sources `Mkn 180` [`52.5%` `D^-4 BLL`] and `3C 273` [`72.3%` `D^-4 FSRQ`] dominate de-beamed weights) and unknown extragalactic turbulent field ($\sigma_{10}$ / IGMF)** — together with the strong **`raw` FSRQ × UF23 degeneracy** (`<1.3%` no-GMF vs `<32.6–67.9%` nominal / `<48.2–86.3%` PDG across UF23 models) and the fact that **every UF23 dipole fit remains statistically poor (`χ²_min = 29.39–57.45` for `6–7` dof, `p = 1.5e-10` to `5.1e-5`)**, leaving substantial unexplained residual dipole power near `(RA ~ 95°, Dec ~ -40°)`. (Under PDG scaling, `equal_L BLL` relaxes to `8.9%–21.8%`.)

**Still open:**
1. Constraining an **unresolved isotropic high-$z$ blazar background** (and faint BL Lacs below Fermi 4LAC-DR3 flux limits, or duty-cycle-averaged misaligned/flaring states) cannot be done with dipole anisotropy alone.
2. **Event-by-event Auger arrival-direction + $X_{\max}$ likelihoods** (currently gated behind Zenodo anti-bot 403 `/unblock` in this environment), hadronic models beyond EPOS-LHC (Sibyll 2.3d, QGSJetII-04), an **exact $A=1\text{--}56$ nuclear cascade** (removing the lumped 5-species approximation), and **3D turbulent+coherent IGMF/GMF backtracking** (including non-Gaussian lensing caustics and source-specific $R_{\rm cut}$ / evolution).
3. Complete VLBI/variability Doppler-factor measurements for the remaining 4LAC-DR3 blazars (especially `PKS 1510-089`, `BL Lac`, `CTA 102`, `PKS 1830-211`, `3C 120`) and spectroscopic redshift cleanup of automated NED cross-matches (such as the 8 spurious $z<0.005$ sources caught here, plus verifying `SUMSS J142047-461431` at `z=0.005515` and `B3 0824+420` `0.223` vs `0.225`).

---

## 7. Files in `submission/PC-011259/`

- `data_prepare_59.py` — pure-Python FITS/HTML builder with SHA-256 provenance.
- `uhecr_prop.py` — 1D mixed-nuclear propagator (exact CZS92 BH, photopion, CMB+EBL GDR cascade, exact De Domenico+ 2013 EPOS-LHC Gumbel $X_{\max}$ moments, built-in unit tests).
- `uf23_backtrack.cc` + `uf23_src/` — C++ RK4 Liouville backtracker wrapping official BSD-licensed UF23 source.
- `analyze_pc011259.py` — full joint spectrum+$X_{\max}$+19-yr 3D dipole analysis, exact partial-sky mixture operator, `right=0.0` $z>0.9$ cutoff, dipole $p$-values & PDG-scaled upper limits, top-4 bright-source weight audit, sweeps, ablations, convergence checks, and 4 figures.
- `run_all.sh` — single offline reproduction entry point.
- `data/` — `4lac_dr3_clean.csv`, `doppler_2408_table2.csv`, `auger_dipole_2408_05292.csv`, `auger_spectrum_2008_06486.csv`, `auger_xmax_1409_4809.csv`, `sbg_top4.csv`, `provenance.json`.
- `outputs/` — `spectrum_xmax_fit.json`, `uf23_doppler_sweep.csv`, `sensitivities_and_bounds.json`, `dipole_trajectories.json`.
- `figures/` — `fig1_spectrum_xmax_fit.png`, `fig2_dipole_sky_uf23.png`, `fig3_profile_likelihood_bounds.png`, `fig4_bounds_envelope_and_perbin.png`.
