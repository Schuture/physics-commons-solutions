# PC-007003: Predictive Excess Surface-Mass-Density Profile $\Delta\Sigma(R)$ for Void–Galaxy Weak Lensing

## Executive Summary

We develop and test a **zero-free-profile-parameter** analytical framework predicting the stacked weak-lensing excess surface-mass-density profile $\Delta\Sigma(R)$ and exact beyond-thin-lens tangential shear $\Sigma_c \langle \gamma_t(\theta) \rangle$ for specified void catalogues and flat-$\Lambda$CDM cosmologies (plus massive-neutrino suppression at fixed $A_s$). The framework separates **three physical ingredients** that standard empirical fits (e.g. HSW / tanh templates) conflate with free parameters:
1. **3D spherical void-selection profile** (`void_theory.py`): exact Lagrangian conditional density profile — comparing 1-point top-hat Gaussian regression (`1pt`), BBKS (1986) minimum profile (`arXiv:2601.14362` Eq. 17), and a correlated-step excursion-peak Langevin Monte Carlo solver (avoiding void-in-cloud and void-in-void, with exact enclosed-mass conservation $\Delta_L(<R_L) = \delta_{v,L}$) — mapped into Eulerian space by exact flat-$\Lambda$CDM spherical evolution ODE integration (or self-consistent 1LPT/Zel'dovich inversion as an ablation) with exact enclosed-mass conservation, plus a cosmology-fixed peak-background-split 2-void tail $b_v(R_v)\xi_{\rm mm}(r)$.
2. **Exact beyond-thin-lens projection** (`void_theory.py`): line-of-sight integration of the full lensing kernel $q(\chi) = \frac{3}{2}\Omega_{m0}(H_0/c)^2 \chi(\chi_s-\chi)/\chi_s\,(1+z(\chi))$ over arbitrary axisymmetric 3D profiles $\delta(r_\perp, r_\parallel)$, reproducing the Boschetti et al. (2024, `arXiv:2311.14586`) App. A benchmark.
3. **2D projected-slab void LOS elongation and nonlinear axisymmetric evolution** (`void_theory.py`): both the linear anisotropic 2D-to-3D conditional profile $\delta_{\rm vm}^{(2D)}(r_\perp, r_\parallel)$ for a top-hat cylinder of radius $R_{v,\rm 2D}$ and comoving slab thickness $\Delta\chi$ (`arXiv:2311.14586` App. B) and an exact-Jacobian 3D axisymmetric 1LPT (Zel'dovich) Eulerian mapping (`projected_slab_2d_1lpt_profile_3d`) whose Lagrangian cylinder $(R_{L,\perp}, \Delta\chi_L)$ and depth $\delta_{v,L}$ are uniquely fixed by the Eulerian cylinder geometry and measured mean slab density $\bar{\Delta}_{\rm 2D}$.

We validate all predictions out-of-sample (zero parameters tuned to simulation stacks) against a Numba-accelerated 2LPT ($z_i=49$) + DKD leapfrog particle-mesh (PM) simulation suite (`pm_sim_validate.py`) at both the fiducial Planck-like cosmology ($\Omega_m=0.3153, \sigma_8=0.8111$) and an out-of-sample shifted cosmology ($\Omega_m=0.25, \sigma_8=0.90$), with mesh sizes up to $N=256^3$ ($L=500$ and $1000\,h^{-1}\mathrm{Mpc}$).

### Scope Statement
All numerical validations use **collisionless dark-matter PM simulations** ($\Delta x = 1.95\text{–}7.81\,h^{-1}\mathrm{Mpc}$) with **Eulerian-grid spherical top-hat and 2D slab-projected void finders**, exact analytical beyond-thin-lens integration, and linear Eisenstein–Hu (1998) no-wiggle + massive-neutrino suppression power spectra (`cosmology_pk.py`). Analytical $\Delta\Sigma(R)$ accuracy at the few-percent level is demonstrated for **unconstrained thresholded 3D spherical regions** (`1pt+Sph`: `4.2%` over $0.4\text{–}1.5\,R_v$ and `5.7%` over $0.4\text{–}2.5\,R_v$ at $\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$; improving at $\Delta x = 1.95\,h^{-1}\mathrm{Mpc}$, 2 boxes each, to `1.15%` fiducial and `2.54%` shifted cosmology over $0.4\text{–}1.5\,R_v$, or `1.19%` and `2.22%` over $0.4\text{–}2.5\,R_v$) and **unconstrained thresholded 2D projected-slab regions** (`1pt+1LPT` at $\Delta x = 1.95\,h^{-1}\mathrm{Mpc}$, 2 boxes each across three slab geometries: `2.7–5.4%` RMS fiducial and `4.3–10.9%` RMS shifted cosmology over $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=12$ and $R = 12\text{–}45\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=18$, i.e. $0.65\text{–}2.55\,R_{v,\rm 2D}$; inner bins below $0.65\,R_{v,\rm 2D}$, where $|\Delta\Sigma|$ is $\le 13\%$ of peak and noisy, show much larger fractional residuals such as `+68.6%` at $R=3$ for fiducial `R18_D50` and `+87.4%` at $R=4$ plus a sign flip at $R=2$ for fiducial `R12_D100`, though all inner-bin differences stay $\le 2.9\%$ of peak $|\Delta\Sigma|$ and full-range peak-normalized RMS is `1.7–3.7%` fiducial and `2.9–7.3%` shifted). By contrast, **greedy non-overlapping 3D and 2D finders** retain `7.6–16.1%` at $\Delta x = 3.91$ and `14.6–16.7%` at $\Delta x = 1.95$ (`7.6–16.7%` overall for 3D `EP+Sph+2v` over $0.4\text{–}1.5\,R_v$; corrected `EP+Zel+2v` ablation `7.6–10.7%` at $3.91$ and `4.6–9.9%` at $1.95$) and **`9.8–35.9%`** across all three slab geometries and both cosmologies at $\Delta x = 1.95$ over $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$ ($12\text{–}45$ for $R_{v,\rm 2D}=18$) (`9.8–27.4%` linear 2D-peak and `22.1–35.9%` `1LPT` 2D-peak in Table 1.3D; `9.1%`/`22.7%` in the 1-box shifted-cosmology check of Table 1.3A) due to unmodeled greedy deepest-first exclusion, and show substantial PM mesh-resolution sensitivity (`+12.3%` in 3D, up to `+52.5%`–`+62.7%` in 2D from $\Delta x = 3.91 \to 1.95$). We do **not** include tracer/galaxy HOD bias or redshift-space distortions (RSD), baryonic feedback, full multi-plane ray tracing, watershed/ZOBOV/tunnel void finders, or public UNIONS weak-lensing shear catalogues. Hence the overall verdict is **`partial`**.

---

## 1. Key Quantitative Results

### 1.1 Zero-Free-Parameter 3D Void Validation & Finder-Selection Diagnosis
Full results: `results/theory_vs_pm.json` and `results/supplement_selection_and_bias.json`. All theory inputs are fixed strictly from cosmology and the measured catalogue mean enclosed density $\bar{\Delta}_E(<R_v)$ — zero profile-shape parameters are fitted. Both `EP+Sph` and the corrected `EP+Zel` ablation now use consistent evolution-matched inversion (`invert_delta_E_to_delta_L(..., mode=mode)`) and mass-conserving inner matching inside $r < R_L$, reproducing the stated input $\bar{\Delta}_E(<R_v)$ to $< 2 \times 10^{-4}$ in every case.

1. **Unconstrained thresholded 3D spherical regions ($\Delta_{18}(<R_v) \le -0.5$, random-grid centers, no greedy deepest-first bias; evaluated on $R/R_v = [0.4, 0.6, 0.8, 1.0, 1.2, 1.5]$ for $\le 1.5\,R_v$ and up to $2.5\,R_v$):**
   - At $N=128^3, L=500\,h^{-1}\mathrm{Mpc}$ (6 boxes, $\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$, `mean_d = -0.5674`):
     - Parameter-free **`1pt+Sph`** ($\Delta_E(<18) = -0.5674$) matches PM $\Delta\Sigma(R)$ to **`4.16%` fractional RMS over $0.4\text{–}1.5\,R_v$** and **`5.74%` over $0.4\text{–}2.5\,R_v$**.
     - Self-consistent **`1pt+Zel`** ($\Delta_E(<18) = -0.5673$) yields **`9.73%` RMS over $0.4\text{–}1.5\,R_v$** (`11.52%` over $0.4\text{–}2.5\,R_v$), confirming that exact flat-$\Lambda$CDM spherical evolution outperforms 1LPT/Zel'dovich by more than a factor of two when the finder matches the conditional operator.
     - Mass-conserving **`EP+Sph`** ($\Delta_E(<18) = -0.5674$) gives `13.51%` RMS ($\le 1.5\,R_v$) / `15.86%` ($\le 2.5\,R_v$); mass-conserving **`EP+Zel`** gives `23.04%` / `25.36%`.
   - At $N=256^3, L=500\,h^{-1}\mathrm{Mpc}$ ($\Delta x = 1.95\,h^{-1}\mathrm{Mpc}$, 2 boxes each in `results/extended_n256_validation.json`; Fig. 4d):
     - **Fiducial** (`mean_d = -0.5719`): **`1pt+Sph`** matches PM $\Delta\Sigma(R)$ to **`1.15%` RMS over $0.4\text{–}1.5\,R_v$** and **`1.19%` over $0.4\text{–}2.5\,R_v$** (vs `4.88%` / `5.77%` for self-consistent `1pt+Zel`, with PM $\Delta\Sigma(18)$ shifting `+6.06%` from $N=128^3\to 256^3$; single-box check in `supplement_selection_and_bias.json`: `2.01%` / `2.10%` and `+7.40%` shift, partially reflecting the deeper `mean_d` on the sharper mesh).
     - **Out-of-sample shifted cosmology** ($\Omega_m=0.25, \sigma_8=0.90$, `mean_d = -0.5858`, zero retuning): **`1pt+Sph`** matches PM $\Delta\Sigma(R)$ to **`2.54%` RMS over $0.4\text{–}1.5\,R_v$** and **`2.22%` over $0.4\text{–}2.5\,R_v$** (vs `3.89%` / `4.89%` for `1pt+Zel`).
   - Pointwise $\delta_{\rm vm}(r)$ comparison at $N=128^3$ for $r/R_v = [0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.2, 2.8]$:
     - PM: `[-0.657, -0.630, -0.570, -0.476, -0.379, -0.240, -0.156, -0.092, -0.046]`
     - `1pt+Sph`: `[-0.655, -0.631, -0.567, -0.476, -0.351, -0.209, -0.127, -0.068, -0.030]`
     - `EP+Sph` (mass-conserving): `[-0.662, -0.637, -0.571, -0.438, -0.280, -0.161, -0.098, -0.050, -0.026]`
   - Excursion-peak MC PBS bias check (`void_theory.py` conditional barrier shift $\delta_{\rm traj} \pm \delta_{\rm bg}(1 - C_{rL}/\sigma_0^2)$): **`b_v_mc = -2.473`** vs analytic Sheth–van de Weygaert `b_v_pbs = -1.775` (same sign and magnitude; `d_bg = 0.02`).
   - Mass compensation note: these are **thresholded** (uncompensated) regions, with $\int_0^{81} r^2 \delta(r)\,dr = -6,966$ (`1pt+Sph`) and $-5,765$ (`EP+Sph`) $(h^{-1}\mathrm{Mpc})^3$, not compensated ridges.

2. **Greedy non-overlapping 3D spherical voids ($\Delta(<R_v) \le \Delta_{\rm th}$, $\mathrm{sep} \ge 2 R_v$, seeded deepest-first; Fig. 1 & Fig. 3b):**

| Case | Input $\bar{\Delta}_E$ | Model $\Delta_E(<R_v)$ (Sph / Zel) | $b_v^{\rm PBS}$ | `EP+Sph+2v` RMS ($\le 1.5 R_v$) | `EP+Sph+1v` | `EP+Zel+2v` (corrected) | `EP+Zel+1v` (corrected) | `BBKS+Sph` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Fid `Rv=15, d=-0.5` | −0.6193 | −0.6192 / −0.6192 | −1.371 | 12.8% | 11.5% | 9.8% | 9.3% | 38.1% |
| Fid `Rv=18, d=-0.5` | −0.6048 | −0.6047 / −0.6047 | −2.215 | 13.8% | 12.7% | 8.4% | 7.5% | 39.6% |
| Fid `Rv=22, d=-0.5` | −0.5869 | −0.5869 / −0.5869 | −3.512 | 12.8% | 11.9% | 7.6% | 6.9% | 39.4% |
| Fid `Rv=15, d=-0.7` | −0.7404 | −0.7404 / −0.7404 | −2.666 | **7.6%** | **5.3%** | 10.7% | 11.2% | 41.2% |
| Alt `Rv=18, d=-0.5` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.6228 | −0.6228 / −0.6228 | −1.449 | 16.1% | 14.6% | 9.3% | 8.3% | 40.6% |
| Alt `Rv=15, d=-0.7` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.7487 | −0.7486 / −0.7486 | −1.906 | 12.0% | 8.6% | 8.6% | 8.7% | 43.0% |

   - **Correction of the `EP+Zel` ablation and exact enclosed-density audit (`point2_zel_audit` in `results/supplement_selection_and_bias.json`):**
     - An earlier draft inadvertently inverted $\bar{\Delta}_E$ with spherical evolution even when `mode="zeldovich"`, producing voids `0.044–0.071` deeper than the input (`-0.651` vs `-0.605` at `Fid Rv=18, d=-0.5`, `-0.812` vs `-0.740` at `Fid Rv=15, d=-0.7`) and artificially lowering the `EP+Zel+2v` RMS to `4.1–11.2%`. In addition, the earlier inner continuity patch inside $r < R_L$ shifted $\Delta_L(<R_L)$ shallower by `0.03–0.06` (`0.005–0.014` in $\Delta_E$ for `EP+Sph` and `0.011–0.023` for simple Zel'dovich inversion).
     - Across the six cases: (i) switching only to the exact Zel'dovich inverse $\Delta_L^{\rm zel} = 3[1 - (1+\Delta_E)^{-1/3}]$ without the inner mass-conservation fix gives `8.1–12.5%` RMS (with $\Delta_E(<R_v)$ shallow by `0.011–0.023`); (ii) root-finding $\delta_{v,L}$ on the uncompensated inner blend so $\Delta_E(<R_v) = \bar{\Delta}_E$ exactly gives **`7.0–11.6%` RMS** (`9.98, 10.02, 9.20, 8.71, 11.62, 7.03%`); (iii) restoring exact Lagrangian enclosed mass inside $r < R_L$ (`preserve_enclosed_mass=True`, default) makes **both** `EP+Sph` and `EP+Zel` match $\bar{\Delta}_E(<R_v)$ to $< 2 \times 10^{-4}$, giving **`7.6–16.1%` for `EP+Sph+2v`** (`5.3–14.6%` `1v`) and **`7.6–10.7%` for `EP+Zel+2v`** (`6.9–11.2%` `1v`).
     - Physically, `EP+Zel` is retained only as a secondary 1LPT ablation, **not** as a preferred model: once inverted self-consistently, it is worse than `EP+Sph` on the deepest voids (`Fid Rv=15, d=-0.7`: `10.7%` vs `7.6%`, `1v`: `11.2%` vs `5.3%`) and more than $2\times$ worse on unconstrained regions (`1pt+Zel`: `9.7%` vs `1pt+Sph`: `4.2%`). On moderate greedy voids (`d=-0.5`), Zel'dovich requires a smaller $|\delta_{v,L}|$ to reach the same $\bar{\Delta}_E$ (`-1.088` vs `-1.257` at `Rv=18`), which weakens the outer linear tail and partially cancels the unmodeled greedy edge-sharpening.
   - **Void-finder selection diagnosis (saved in `linear_gaussian_greedy_control`):** Running the exact same greedy finder on a pure linear Gaussian field ($R_v=18, \Delta_{\rm th}=-0.5, n=856, \bar{\Delta}=-0.863$) yields a profile jumping from `-0.929` ($0.8\,R_v$) to `-0.422` ($1.0\,R_v$) to `-0.078` ($1.2\,R_v$) to **`+0.017`** ($1.5\,R_v$), whereas single-scale `BBKS` top-hat stays at `-0.198` at $1.5\,R_v$. Thus the residual `~8–16%` RMS against greedy catalogues is dominated by the **global deepest-inside-$2R_v$ centering selection**, not nonlinear evolution error.
   - **Resolution check for 3D greedy voids at $N=256^3$** (2 fiducial boxes, $\Delta x = 1.95\,h^{-1}\mathrm{Mpc}$, `results/extended_n256_validation.json`; Fig. 4d): at `Rv=18, d=-0.5` ($n=1{,}673, \bar{\Delta}_E=-0.6190$) and `Rv=15, d=-0.7` ($n=858, \bar{\Delta}_E=-0.7477$), mass-conserving `EP+Sph+2v` gives **`16.7%` and `14.6%` RMS** (`1v`: `16.2%` and `12.6%`), while corrected `EP+Zel+2v` gives `9.9%` and `4.6%` (`1v`: `9.6%` and `3.3%`). Thus, unlike unconstrained regions (where `1pt+Sph` improves from `4.2%` to `1.15%`), the greedy 3D residual increases on the sharper mesh because sharper void walls amplify the unmodeled greedy selection effect.
   - Out-of-sample transfer to $(\Omega_m=0.25, \sigma_8=0.90)$ succeeds with zero retuning (`16.1%`/`12.0%` `EP+Sph+2v`, vs `40.6%–43.0%` for naive Gaussian-filter `BBKS+Sph`).

---

### 1.2 Beyond-Thin-Lens Breakdown (`arXiv:2311.14586` App. A Benchmark)
Full 15-case table: `results/thin_lens_benchmark.json` (Fig. 2a). Using the exact OCVF tanh profile ($s=0.25, \delta_c=-0.9$) at $z_l=0.48$ ($\chi_l = 1269.48\,h^{-1}\mathrm{Mpc}$):

| $R_v$ [$h^{-1}\mathrm{Mpc}$] | $z_s$ | $R_v/\chi_{ls}$ | rel. diff at $R_v$ | $\max\lvert\Sigma_c\gamma_t/\Delta\Sigma_{\rm thin}-1\rvert$ ($R/R_v\in[0.4,1.3]$) |
|---:|---:|---:|---:|---:|
| 5 | 0.50 / 1.50 | 0.11 / 0.003 | −0.07% / −0.05% | 0.07% / 0.05% |
| 20 | 0.50 / 1.50 | 0.44 / 0.011 | −0.41% / −0.09% | 1.76% / 0.09% |
| **50** | **0.50** / 0.80 / 1.50 | **1.10** / 0.075 / 0.029 | **−1.16%** / −0.31% / −0.22% | **6.38%** (at $0.4\,R_v$) / 0.31% / 0.22% |
| 100 | **0.50** / 0.80 / 1.50 | **2.19** / 0.150 / 0.057 | **+8.17%** / −1.12% / −0.77% | **14.54%** / 1.29% / 0.77% |
| 150 | **0.50** / 0.80 / 1.50 | **3.29** / 0.225 / 0.086 | **+22.85%** / −2.33% / −1.54% | **32.98%** / 2.92% / 1.54% |

This quantitatively confirms Boschetti et al. (2024, `arXiv:2311.14586`) App. A: the thin-lens approximation remains valid to $<3\%$ whenever $R_v / \chi_{ls} \lesssim 0.25$ (all typical background source bins $z_s \ge 0.8$), but breaks down sharply above **5%** for giant voids ($R_v \ge 50\,h^{-1}\mathrm{Mpc}$) lensed by closely behind source slices ($z_s - z_l \approx 0.02$, where the void intersects the source plane).

---

### 1.3 2D Projected-Slab Voids: Direct $\Delta\Sigma(R)$ Validation, LOS Elongation & Error Separation
Full 3D anisotropic grids, same-projection $\Delta\Sigma(R)$ arrays, and resolution/cosmology checks: `results/slab_2d_elongation.json` and `results/supplement_selection_and_bias.json` (Fig. 2b–d). For 2D top-hat projected slab voids with $R_{v,\rm 2D} = 12\,h^{-1}\mathrm{Mpc}$, nominal slab thickness $\Delta\chi = 50\,h^{-1}\mathrm{Mpc}$ (discrete mesh thickness $\Delta\chi_{\rm eff} = 50.78\,h^{-1}\mathrm{Mpc}$ at $N=128^3, 256^3$ and $49.48\,h^{-1}\mathrm{Mpc}$ at $N=192^3$), and threshold $\Delta_{\rm th,2D} = -0.35$, we project both PM and theory grids with the **identical** thin-lens operator (`slab_grid_to_deltasigma`, integrating $|r_\parallel| \le 72\,h^{-1}\mathrm{Mpc}$ and computing area-weighted $\bar{\Sigma}(<R_k) - \Sigma(R_k)$ at bin edges $R_k = 2, 4, \dots, 34\,h^{-1}\mathrm{Mpc}$):

#### A. Same-Projection $\Delta\Sigma(R)$ Summary for `R12_D50` Resolution Ladder (Zero Free Parameters)
Table A summarizes the single-geometry ($R_{v,\rm 2D}=12, \Delta\chi\approx 50$) resolution ladder from `run_void_lensing_study.py` (`max_per_slice=400`) and `supplement_checks.py` ($N=192^3$ and 1-box shifted cosmology); the higher-statistics (`max_per_slice=1000`, 2 boxes each) multi-geometry $N=256^3$ ensemble is in Section 1.3D.

| PM Catalogue & Mesh | Theory Model | $\bar{\Delta}_{\rm 2D}$ | RMS ($R=8\text{–}30$) | Range ($R=8\text{–}30$) | Diff at $R=4$ | Diff at $R=12$ |
|---|---|---:|---:|---:|---:|---:|
| **Fid $N=128^3$ greedy** (6 boxes, $n=5{,}408$) | Linear 2D-peak (lattice-binned) | −0.4839 | **17.8%** | **−22.0% to +28.3%** | **−67.8%** | +24.0% |
| Fid $N=128^3$ greedy (6 boxes) | Linear 2D-peak (bin midpoints) | −0.4839 | 25.4% | −20.8% to +54.0% | −58.2% | +54.0% |
| Fid $N=128^3$ greedy (6 boxes) | `1LPT` 2D-peak | −0.4839 | 15.4% | −23.5% to +18.4% | −67.3% | +13.1% |
| Fid $N=128^3$ unconstrained (6 boxes) | `1pt+1LPT` (axisymmetric) | −0.4561 | 14.1% | +0.5% to +31.4% | −18.2% | +26.5% |
| Fid $N=192^3$ unconstrained (2 boxes, $\Delta x=2.60$) | `1pt+1LPT` (axisymmetric) | −0.4587 | **5.3%** | +0.5% to +12.2% | −31.5% | +5.1% |
| **Fid $N=256^3$ unconstrained** (2 boxes, $\Delta x=1.95$) | Linear `1pt` | −0.4617 | 23.5% | −8.0% to +61.5% | +73.7% | +28.1% |
| **Fid $N=256^3$ unconstrained** (2 boxes, $\Delta x=1.95$) | **`1pt+1LPT` (axisymmetric)** | −0.4617 | **3.4%** | **−6.1% to +4.1%** | **+5.1%** | **−5.5%** |
| **Alt $N=256^3$ unconstrained** (1 box, $\Omega_m=0.25,\sigma_8=0.90$) | **`1pt+1LPT` (axisymmetric)** | −0.4857 | **7.0%** | −12.1% to +1.8% | +26.9% | −12.1% |
| Fid $N=256^3$ greedy (2 boxes, $n=2{,}265$) | Linear 2D-peak | −0.4967 | 12.2% | −14.6% to +24.7% | +0.6% | +3.0% |
| Fid $N=256^3$ greedy (2 boxes) | `1LPT` 2D-peak | −0.4967 | 22.1% | −28.0% to +35.5% | −25.5% | −25.7% |
| Alt $N=256^3$ greedy (1 box, $n=1{,}258$) | Linear 2D-peak / `1LPT` 2D-peak | −0.5189 | 9.1% / 22.7% | −16.0 to +11.1% / −31.5 to +28.0% | −20.6% / −42.5% | +4.5% / −28.3% |

Pointwise relative differences of lattice-binned linear 2D-peak vs the $N=128^3$ greedy PM stack at $R = [4, 8, 12, 14, 16, 20, 24, 28, 30]\,h^{-1}\mathrm{Mpc}$: `[-67.8, -10.5, +24.0, +28.3, +3.0, -21.6, -21.8, -13.3, -10.2]%`. Pointwise differences of `1pt+1LPT` vs the $N=256^3$ unconstrained PM stack at $R = [4, 6, 8, 12, 16, 20, 24, 28, 30]\,h^{-1}\mathrm{Mpc}$: `[+5.1, +19.1, +4.1, -5.5, -4.8, -0.4, +0.9, -0.4, +0.3]%`.

#### B. Error Separation (Three Distinct Effects)
1. **Severe PM mesh-resolution and lattice-aliasing error at $N=128^3$ ($\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$):** At $R_{v,\rm 2D} = 12\,h^{-1}\mathrm{Mpc}$, the $N=128^3$ cell spacing is $R_{v,\rm 2D}/3.07$ and exceeds the $2\,h^{-1}\mathrm{Mpc}$ radial bin width (placing cell `(0,0)` in `[0,2]` and `(±1,0)` at $r_\perp=3.91$ in `[2,4]`, which drives the `-67.8%` mismatch at $R=4$). Refining $N=128^3 \to 192^3 \to 256^3$ shifts the **greedy** PM stack by **`+52.5%` at $R=12$** and **`+62.7%` at $R=14$** overall (`+18.0%` and `+14.9%` between $192^3 \to 256^3$), and shifts the greedy axis ratio from `1.86` to `2.26`. For **unconstrained** slabs, refining $N=128^3 \to 256^3$ shifts $\Delta\Sigma(12\text{–}14)$ by `+34.8%–39.0%`, while $N=192^3 \to 256^3$ shifts $\Delta\Sigma(12\text{–}14)$ by `+11.8%–13.4%` (`+2.1%–13.4%` across $R=12\text{–}30$; partly due to the `+2.6%` discrete slab thickness change $\Delta\chi_{\rm eff}: 49.48 \to 50.78\,h^{-1}\mathrm{Mpc}$). Thus neither 2D slab PM stack is fully resolution-converged at $N=256^3$, and $N=128^3$ is strongly under-resolved at $R_{v,\rm 2D}=12$.
2. **Nonlinear axisymmetric evolution (`1pt+1LPT` vs Linear `1pt`):** On unconstrained $N=256^3$ slabs (`R12_D50`), pure linear 1-point theory misses $\Delta\Sigma(R)$ over $R=8\text{–}30\,h^{-1}\mathrm{Mpc}$ by **`23.5%` RMS** (`+73.7%` at $R=4$, `+28.1%` at $R=12$) because it omits nonlinear transverse/longitudinal expansion. Adding zero-free-parameter exact-Jacobian 3D axisymmetric 1LPT (`projected_slab_2d_1lpt_profile_3d`) reduces the RMS error over $R=8\text{–}30\,h^{-1}\mathrm{Mpc}$ to **`3.4%`** (fiducial, 2 boxes) and **`7.0%`** out-of-sample at $(\Omega_m=0.25, \sigma_8=0.90)$ (1 box; see Table 1.3D for the 2-box, 3-geometry ensemble).
3. **Greedy 2D non-overlapping selection (`sep >= 2 R_v2d`):** Just as in 3D, greedy deepest-first selection narrows the transverse profile (`r_perp` drops from `17.56` unconstrained to `13.36` greedy at $N=256^3$ for `R12_D50`) and truncates the outer tail. Consequently, across the three slab geometries and two cosmologies at $N=256^3$ over $R=8\text{–}30$ ($12\text{–}45$ for $R_{v,\rm 2D}=18$) $h^{-1}\mathrm{Mpc}$ (Table 1.3D), nonlinear `1LPT` 2D-peak retains **`22.1–35.9%` RMS** and linear 2D-peak retains **`9.8–27.4%` RMS** (spanning **`9.8–35.9%`** overall; linear 2D-peak's lower figure on `R12_D50` reflects partial cancellation between omitted nonlinear expansion and omitted greedy narrowing).

#### C. Intrinsic LOS Elongation & Lensing Amplitude Boost (`arXiv:2311.14586` App. B)
- **Half-depth axis ratio $r_\parallel(\delta=0.5\,\delta_0) / r_\perp(\delta=0.5\,\delta_0)$:**
  - Unconstrained $N=256^3$ PM: **`AR = 1.70`** ($r_\parallel = 29.80$, $r_\perp = 17.56\,h^{-1}\mathrm{Mpc}$) vs zero-free-parameter **`1pt+1LPT`: `AR = 1.61`** ($28.54 / 17.73\,h^{-1}\mathrm{Mpc}$, `-5.1%`).
  - Greedy PM: **`AR = 1.86`** ($28.50 / 15.33$) at $N=128^3$ and **`2.26`** ($30.14 / 13.36$) at $N=256^3$, vs linear 2D-peak **`AR = 2.06`** ($25.66 / 12.48$).
- **Lensing amplitude boost vs an isotropic 3D profile of identical transverse slice $\delta(r_\perp, 0)$** (exact beyond-thin-lens $\Sigma_c \gamma_t$ at $z_l=0.48, z_s=0.80, L_{\rm los}=120\,h^{-1}\mathrm{Mpc}$):
  - Nonlinear `1pt+1LPT` (unconstrained): **`1.58×` at $R = 12\,h^{-1}\mathrm{Mpc}$**, ranging **`1.45–1.70×`** over $R = 12.8\text{–}30.0\,h^{-1}\mathrm{Mpc}$ (peak `1.70×` at $R=15.3$).
  - Linear 2D-peak (greedy depth): **`1.81×` at $R = 12\,h^{-1}\mathrm{Mpc}$**, ranging **`1.82–2.38×`** over $R = 12.8\text{–}30.0\,h^{-1}\mathrm{Mpc}$ (peak `2.38×` at $R=15.3$).

#### D. Multi-Geometry $N=256^3$ 2D Slab Validation, Inner-Bin Audit & Beyond-Thin-Lens Slab Breakdown
Full 2-box fiducial and 2-box shifted-cosmology ($N=256^3, \Delta x = 1.95\,h^{-1}\mathrm{Mpc}$, `max_per_slice=1000`) results across three slab geometries (`results/extended_n256_validation.json`, `results/slab_inner_bin_audit.json`; Fig. 4a–c). Headline fractional RMS values are evaluated over **$R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=12$ and $R = 12\text{–}45\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=18$ ($0.65\text{–}2.55\,R_{v,\rm 2D}$)**, giving **`2.7–5.4%` RMS fiducial** and **`4.3–10.9%` RMS shifted** for unconstrained `1pt+1LPT` (vs `17.5–26.8%` and `18.2–25.2%` linear `1pt`), and **`9.8–27.4%` (linear 2D-peak) / `22.1–35.9%` (`1LPT` 2D-peak), i.e., `9.8–35.9%` overall**, for greedy 2D slabs:

| Geometry & Cosmology | $\bar{\Delta}_{\rm 2D,u}$ | Eval $R$ range [$h^{-1}\mathrm{Mpc}$] | Unconstr `1pt+1LPT` RMS (2-box SE) | Unconstr Linear `1pt` RMS | Axis Ratio PM vs `1pt+1LPT` | Greedy `LinPk` / `1LPT_pk` RMS |
|---|---:|---|---:|---:|---|---:|
| Fid `R12_D50` ($\Delta\chi_{\rm eff}=50.8$) | −0.4608 | 8–30 | **3.5%** (2.4%) | 26.8% | 1.67 vs 1.61 | 12.2% / 22.1% |
| Fid `R18_D50` ($\Delta\chi_{\rm eff}=50.8$) | −0.4043 | 12–45 | **2.7%** (1.6%) | 17.5% | 1.35 vs 1.30 | 22.0% / 30.0% |
| Fid `R12_D100` ($\Delta\chi_{\rm eff}=99.6$) | −0.3574 | 8–30 | **5.4%** (1.3%) | 19.3% | 3.23 vs 2.93 | 15.6% / 28.4% |
| Alt `R12_D50` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.4828 | 8–30 | **5.4%** (5.2%) | 25.2% | 1.55 vs 1.51 | 9.8% / 23.9% |
| Alt `R18_D50` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.4280 | 12–45 | **4.3%** (4.0%) | 18.6% | 1.30 vs 1.25 | 27.4% / 35.9% |
| Alt `R12_D100` ($\Omega_m=0.25,\sigma_8=0.90$) | −0.3747 | 8–30 | 10.9% (4.4%) | 18.2% | 3.01 vs 2.65 | 18.2% / 30.7% |

- **Inner-bin ($R < 0.65\,R_{v,\rm 2D}$), outer-bin, and peak-normalized audit (`results/slab_inner_bin_audit.json`):** Because $\Delta\Sigma(R) \propto R^2$ near a smooth void center, the signal in the inner core ($R = 2, 4, 6\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=12$ and $R = 3, 6, 9\,h^{-1}\mathrm{Mpc}$ for $R_{v,\rm 2D}=18$) is only `0.3–3.4%` of the profile peak at the innermost bin (`<=13.0%` across all inner bins) and has large 2-box fractional uncertainty (`28–139%` at the innermost bin). Unweighted fractional differences $(\Delta\Sigma_{\rm th}/\Delta\Sigma_{\rm PM} - 1)$ are therefore much larger in the inner core than in the $0.65\text{–}2.55\,R_{v,\rm 2D}$ evaluation band, whereas every inner-bin absolute difference remains $\le 2.9\%$ of the profile peak $|\Delta\Sigma_{\rm PM}|_{\max}$ (and including the outer bins $R = 32, 34$ or $48, 51\,h^{-1}\mathrm{Mpc}$ leaves the fractional RMS virtually unchanged):

| Geometry & Cosmology | Inner bins $R$ [$h^{-1}\mathrm{Mpc}$] | Inner `1pt+1LPT` rel. diff [%] | Inner $\lvert\Delta\Sigma_{\rm PM}\rvert$/peak [%] | Inner 2-box SE/$\lvert\Delta\Sigma_{\rm PM}\rvert$ [%] | Max inner $\lvert\Delta\rvert$/peak | Full-range peak-norm RMS (`1pt+1LPT` / `Lin 1pt`) | Eval+outer frac. RMS ($R \ge 8$ or $12$) |
|---|---|---|---|---|---:|---:|---:|
| Fid `R12_D50` | 2, 4, 6 | +1.6, +1.7, +21.2 | 2.1, 5.6, 9.8 | 4.9, 16.3, 17.2 | 2.08% | **1.80%** / 9.27% | 3.41% |
| Fid `R18_D50` | 3, 6, 9 | **+68.6**, +4.1, +1.2 | 1.5, 6.1, 13.0 | 75.9, 2.3, 2.6 | 1.01% | **1.73%** / 6.97% | 2.79% |
| Fid `R12_D100` | 2, 4, 6 | **−792.5***, **+87.4**, +26.8 | 0.3, 3.1, 9.6 | 40.7, 27.2, 16.6 | 2.74% | **3.71%** / 7.66% | 5.16% |
| Alt `R12_D50` | 2, 4, 6 | +28.5, +36.3, +33.5 | 1.7, 4.1, 8.6 | 139.1, 64.2, 32.3 | 2.88% | **4.33%** / 8.21% | 5.82% |
| Alt `R18_D50` | 3, 6, 9 | −18.8, −5.7, +1.7 | 3.0, 6.7, 12.8 | 27.9, 3.6, 7.6 | 0.57% | **2.90%** / 5.74% | 4.29% |
| Alt `R12_D100` | 2, 4, 6 | −37.0, +5.1, +23.0 | 3.4, 5.2, 9.1 | 101.0, 57.6, 11.8 | 2.09% | 7.26% / 5.56% | 10.10% |

*\*At $R=2\,h^{-1}\mathrm{Mpc}$ for fiducial `R12_D100`, the 2-box PM stack flips sign (`+3.64e9 ± 1.48e9`, $0.3\%$ of peak) vs `1pt+1LPT` (`-2.52e10`); at $R=3\,h^{-1}\mathrm{Mpc}$ for fiducial `R18_D50`, the `+68.6%` difference is $0.90\sigma$ of the 2-box SE (`-1.27e10 ± 9.64e9` vs `-2.14e10`). Re-binning `1pt+1LPT` onto the exact $N=256^3$ lattice (`bin_slab_profile_lattice`) gives similar evaluation-band RMS (`2.3–5.2%` Fid, `4.9–10.2%` Alt) and cuts the $R=6\,h^{-1}\mathrm{Mpc}$ excess by $\sim 10$ percentage points across all four $R_{v,\rm 2D}=12$ cases (since $[6,8)$ has discrete $\langle r_\perp\rangle_{\rm lat}=6.85$ vs continuous $7.05\,h^{-1}\mathrm{Mpc}$), while retaining the innermost deviations (`+75.5%` at $R=3$ for Fid `R18_D50`, `+75.1%` at $R=4$ and sign flip at $R=2$ for Fid `R12_D100`). In a 2-box $N=256^3$ pure linear Gaussian 2D-slab null test (`slab_inner_bin_audit.py`, where linear `1pt` is exact), the stacks still show `2.2–3.5%` lattice-binned (`2.0–5.0%` area-binned) RMS in the evaluation band and up to `-26.7%` (`R18_D50` at $R=3$) and `-15.8%` (`R12_D100` at $R=2$, `29.1%` 2-box SE) in the innermost bin, but with no sign flip and no positive excess at $R=4, 6$ (`-12.4%, -7.6%` for `R12_D100`); thus the nonlinear PM inner-bin fractional deviations reflect combined small-signal 2-box variance, discrete-lattice bin shifts, and nonlinear/mesh-scale inner-core sensitivity at $R \sim 1\text{–}3\,\Delta x$, while every inner-bin residual stays $\le 2.9\%$ of peak $|\Delta\Sigma_{\rm PM}|$. Note also that on `R12_D50`/`R18_D50`/`R12_D100`, the binned `slab_grid_to_deltasigma` edge operator differs from continuous $\Delta\Sigma(R)$ by `+95%` to `+106%` at the first edge $R_1=\Delta R$ (dropping to $\le 2.5\%$ for $R \ge R_{v,\rm 2D}$), which cancels in identical PM-vs-theory projection but makes $R_1$ a delicate finite difference of the two innermost bins. On Alt `R12_D100`, linear `1pt` has slightly lower full-range peak-normalized RMS (`5.56%` vs `7.26%`) because `1pt+1LPT` sits below the 2-box PM trough by `11–17%` where the 2-box SE is `7–10%`.*

- **Beyond-thin-lens breakdown of elongated 2D slab voids** ($R_{v,\rm 2D} = 12\,h^{-1}\mathrm{Mpc}, z_l = 0.48$): even though a spherical 3D void of radius $12\,h^{-1}\mathrm{Mpc}$ has $< 0.5\%$ thin-lens error at $z_s = 0.50$, the intrinsic LOS elongation of projected slab voids causes exact beyond-thin-lens $\Sigma_c \gamma_t$ to deviate from thin-lens $\Delta\Sigma$ at $R = 12\,h^{-1}\mathrm{Mpc}$ by **`-1.77%`** for $\Delta\chi \approx 51\,h^{-1}\mathrm{Mpc}$ (`+0.48%` at $z_s = 0.80$) and **`-4.55%`** for $\Delta\chi \approx 100\,h^{-1}\mathrm{Mpc}$ (`+0.32%` at $z_s = 0.80$).

---

### 1.4 Cosmological Derivatives ($\Omega_m, \sigma_8, M_\nu$) & Parameter Biases
Full table: `results/cosmo_derivatives_and_bias.json` (Fig. 3a). Finite-difference derivatives of mass-conserving zero-free-param `EP+Sph+2v` $\Delta\Sigma(R)$ at $R_v = 18\,h^{-1}\mathrm{Mpc}, \Delta_{\rm th}=-0.5$ over $R/R_v = [0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]$:
- **$\Delta\Omega_m = +0.05$:** shifts $\Delta\Sigma$ by `−18.4%` to `−19.5%` inside $R \le R_v$ and `−12.2%` at $2.0\,R_v$ (dominant mean-density scaling $\propto \bar{\rho}_m \propto \Omega_m$).
- **$\Delta\sigma_8 = +0.05$:** tilts the profile shape (`−1.4%` to `−2.3%` for $R \le R_v$, crossing zero near $1.3\,R_v$, **`+1.7%`** at $2.0\,R_v$).
- **Massive neutrinos $M_\nu: 0 \to 0.4\,\mathrm{eV}$ at fixed primordial $A_s$** (matching the exact `1 - 8 f_nu = 0.7600` small-scale suppression at $k=0.5\,h\,\mathrm{Mpc}^{-1}$ in `cosmology_pk.py`): shifts $\Delta\Sigma(R/R_v = 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0)$ by **`[−3.17, −3.32, −3.68, −4.61, −1.86, +1.12, +3.41]%`** — qualitatively matching the sign reversal near the void edge reported by Xu et al. (2026, `arXiv:2603.09278`).
- **Cosmological response ratio check on $N=256^3$ PM stacks ($\Delta\Sigma_{\rm Alt}/\Delta\Sigma_{\rm Fid}$, `results/convergence_and_ratio_check.json`):** Across the jump from $(\Omega_m=0.3153, \sigma_8=0.8111)$ to $(0.25, 0.90)$ (which shifts $\Delta\Sigma$ by $-24\%$ inside $R_v$ and tilts to $-9\%$ at $2.5\,R_v$), parameter-free `1pt+Sph` tracks the scale-dependent ratio $\Delta\Sigma_{\rm Alt}/\Delta\Sigma_{\rm Fid}$ of unconstrained 3D voids to **`2.04%` RMS ($0.4\text{–}1.5\,R_v$)** and **`1.81%` RMS ($0.4\text{–}2.5\,R_v$)**, while `1pt+1LPT` tracks unconstrained 2D slab ratios over $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$ (`R12_D50` mean `0.768` vs PM `0.780`) and $R = 12\text{–}45\,h^{-1}\mathrm{Mpc}$ (`R18_D50` mean `0.805` vs PM `0.793`) to **`4.0%–4.1%` RMS** (within the `4–5%` 2-box cosmic-variance SE). At fixed $\bar{\Delta}_{\rm 2D}$ without a 2-void PBS term, `1pt+1LPT` shifts by only `-0.10%` to `-0.29%` for $M_\nu: 0 \to 0.4\,\mathrm{eV}$ (since uniform amplitude damping cancels in 1-point regression, leaving only the $k_{\rm fs}$ tilt).
- **Illustrative Stage-IV Fisher projection** (diagonal $5\%$ fractional error on $\Delta\Sigma$ over the 7 radial bins, marginalizing $(\Omega_m, \sigma_8)$ only): $\sigma(\Omega_m) = 0.0068$, $\sigma(\sigma_8) = 0.078$.
  - Thin-lens bias at $R_v=50, z_l=0.48, z_s=0.50$: **`ΔΩ_m = −0.0033` (~0.48$\sigma$)**, **`Δσ_8 = −0.0551` (~0.71$\sigma$)** — non-negligible when source bins sit close behind large voids.
  - Ignoring 2D slab LOS elongation (`1.81×` linear factor at $R_v$): **`ΔΩ_m = −0.137`, `Δσ_8 = +0.223`** (~20$\sigma$ / 2.9$\sigma$ catastrophic bias; even using the milder `1.58×` nonlinear `1pt+1LPT` factor gives an order-unity bias).

---

## 2. Explicit Convergence Tables (One Step Beyond Relied-Upon Settings)

Full tables: `results/convergence_tables.json`.

### 2.1 Theory Convergence
- **Mass-conserving Excursion-Peak Langevin MC** ($R_v = 18\,h^{-1}\mathrm{Mpc}, \Delta_{\rm th} = -0.5$, relied-upon `n_traj=30,000–50,000, n_steps=40`):

| `n_traj` | `n_steps` | `acc_frac` | $\Delta\Sigma(10)$ | $\Delta\Sigma(18)$ | $\Delta\Sigma(27)$ |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 40 | 0.5734 | −1.6671e11 | −6.1196e11 | −6.5746e11 |
| 30,000 | 40 | 0.5793 | −1.6616e11 | −6.0913e11 | −6.5163e11 |
| **100,000** (+1) | 40 | 0.5791 | −1.6691e11 | −6.1319e11 (`+0.67%`) | −6.5083e11 (`−0.12%`) |
| 30,000 | 20 | 0.5889 | −1.6797e11 | −6.0848e11 (`−0.11%`) | −6.5440e11 |
| 30,000 | **80** (+1) | 0.5648 | −1.6393e11 | −6.1528e11 (`+1.01%`) | −6.5243e11 |

- **Beyond-thin-lens LOS quadrature `n_chi`** ($R_v = 50, z_l=0.48, z_s=0.50$, relied-upon `800`):
  - `200: -3.001704e12` (`3.66e-5`) $\to$ `400: -3.001786e12` (`8.99e-6`) $\to$ `800: -3.001807e12` (`2.13e-6`) $\to$ `1600: -3.001812e12` (`4.27e-7`) $\to$ **`3200: -3.001813e12`** ($O(\Delta\chi^2)$ 4× error reduction per doubling).
- **2D slab linear Fourier grid `nk`** (`nk_perp = nk_par`, relied-upon `240`):
  - `120: (-0.5723, -0.4358, -0.3364)` $\to$ `240: (-0.5819, -0.4452, -0.3364)` $\to$ **`480: (-0.5867, -0.4500, -0.3362)`** (`<= 1.1%` from `240 -> 480`).
- **2D slab axisymmetric 1LPT solver `(nk, nq)`** ($R_{v,\rm 2D}=12, \Delta\chi_{\rm eff}=50.78, \bar{\Delta}_{\rm 2D}=-0.4605$, relied-upon `nk=200, nq=241`):
  - `(120, 161)`: $\Delta\Sigma(12) = -4.18389\times 10^{11}$ (`-0.028%`), $\Delta\Sigma(20) = -7.88817\times 10^{11}$ (`-0.008%`)
  - `(200, 241)`: $\Delta\Sigma(12) = -4.18506\times 10^{11}$, $\Delta\Sigma(20) = -7.88879\times 10^{11}$
  - **`(320, 321)` (+1)**: $\Delta\Sigma(12) = -4.18543\times 10^{11}$ (`+0.009%`), $\Delta\Sigma(20) = -7.88913\times 10^{11}$ (`+0.004%`).

### 2.2 PM Simulation Convergence
- **3D spherical greedy voids (`R_v = 18, Delta_th = -0.5`):**

| Label | $N^3$ | $L$ [$h^{-1}\mathrm{Mpc}$] | $\Delta x$ | Steps | Seeds | $N_{\rm voids}$ | $\delta_{\min}$ | $\Delta\Sigma(18)$ [$h M_\odot \mathrm{Mpc}^{-2}$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `N128_L500_st25_s6` (prod) | $128^3$ | 500 | 3.91 | 25 | 6 | 3,844 | −0.714 | **`−7.407e11`** (SE `0.52%`*) |
| `N128_L500_st15_s2` | $128^3$ | 500 | 3.91 | 15 | 2 | 1,312 | −0.712 | `−7.519e11` (`+1.5%`) |
| `N128_L500_st40_s2` (+1) | $128^3$ | 500 | 3.91 | 40 | 2 | 1,252 | −0.710 | `−7.356e11` (`−0.7%`) |
| `N128_L1000_st25_s1` | $128^3$ | 1000 | 7.81 | 25 | 1 | 2,000† | −0.675 | `−4.450e11` (`−39.9%` — under-resolved) |
| `N256_L1000_st25_s1` | $256^3$ | 1000 | 3.91 | 25 | 1 | 2,000† | −0.762 | **`−7.205e11`** (`−2.7%` vs `N128 L500`) |
| `N256_L500_st25_s2` (+1) | $256^3$ | 500 | **1.95** | 25 | 2 | 1,673 | −0.705 | **`−8.315e11`** (**`+12.3%`** sharper mesh) |

*\*Independent 6-seed rerun in `supplement_selection_and_bias.json`: mean `−7.396e11`, box std `9.41e9` (`1.27%`), SE `3.84e9` (`0.52%`). †Capped at `max_voids = 2,000` deepest voids per box. For unconstrained 3D regions ($\Delta_{18}\le -0.5$), halving $\Delta x: 3.91 \to 1.95$ shifts $\Delta\Sigma(18)$ by `+6.06%` (2-box ensemble in `extended_n256_validation.json`, where `1pt+Sph` improves from `4.16%` to `1.15%`) and `+7.40%` (single-box check in `supplement_selection_and_bias.json`, `2.01%`).*

- **2D projected slabs (`R_v2d = 12, Delta_chi ~ 50, delta_th2d = -0.35`, $L=500\,h^{-1}\mathrm{Mpc}$):**
  - Greedy slab PM $\Delta\Sigma(R)$ shifts `+52.5%` at $R=12$ and `+62.7%` at $R=14$ from $N=128^3 \to 256^3$, and still `+18.0%` at $R=12$ and `+14.9%` at $R=14$ from $N=192^3 \to 256^3$.
  - Unconstrained slab PM $\Delta\Sigma(R)$ shifts `+34.8%–39.0%` at $R=12\text{–}14$ from $N=128^3 \to 256^3$, and `+11.8%–13.4%` at $R=12\text{–}14$ (`+2.1%–13.4%` across $R=12\text{–}30$; including the `+2.6%` discrete slab-thickness step $\Delta\chi_{\rm eff}: 49.48 \to 50.78\,h^{-1}\mathrm{Mpc}$) from $N=192^3 \to 256^3$, while `1pt+1LPT` RMS over $R=8\text{–}30\,h^{-1}\mathrm{Mpc}$ improves monotonically from `14.1%` ($128^3$) $\to$ `5.3%` ($192^3$) $\to$ `3.4%` ($256^3$).
  - At the larger radius `R_v2d = 18, Delta_chi ~ 50` ($R_{v,\rm 2D}/\Delta x = 9.2$ at $N=256^3$, `results/convergence_and_ratio_check.json`), mesh shifts drop substantially: unconstrained PM shifts drop from `10.4%` RMS ($128^3 \to 256^3$) to **`5.0%` RMS ($192^3 \to 256^3$)** (`+1.3%` at $R=12$, `-0.3%` at $R=18$, including the `+2.6%` discrete $\Delta\chi_{\rm eff}$ step), and greedy PM shifts near the edge/peak ($R=12, 18, 24$) drop to `-1.5%, -3.4%, +2.2%` from $192^3 \to 256^3$ (`9.2%` RMS over $R=12\text{–}45$).

---

## 3. Exact Reproduction Commands & Figures

```bash
# 1. Self-checks on cosmology/P(k) and analytical void theory
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 cosmology_pk.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 void_theory.py

# 2. Full study (6x N=128^3 L=500 + steps=15/40 + L=1000 + 2x N=256^3 + alt cosmo + 2D slab + derivatives; ~10.5 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u run_void_lensing_study.py --pm-N 128 --pm-seeds 6 --do-256

# 3. Supplemental checks (unconstrained 3D at N=128 & N=256, Gaussian greedy control, Point-2 Zel'dovich audit, N=192 & alt-cosmo N=256 2D slabs, N=256 L=1000, n_chi=3200; ~6.7 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u supplement_checks.py

# 4. Extended N=256^3 multi-geometry 2D slab, beyond-thin-lens slab, and 3D unconstrained/greedy checks (2x Fid + 2x Alt; ~10.5 min on 2 cores)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u extended_n256_validation.py

# 5. Larger-radius (R_v2d=18) 2D slab convergence ladder & N=256^3 cosmological response ratio check (~1.8 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u convergence_and_ratio_check.py

# 6. Inner-bin, outer-bin, peak-normalized, lattice-binning, and pure-Gaussian null-test audit for N=256^3 2D slabs (~2 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u slab_inner_bin_audit.py
```

Figures generated in `figures/` (all scripts also support `--replot-only` where applicable to regenerate plots from saved JSONs):
- `fig1_3d_void_profile_and_deltasigma.png` — 3D greedy void density profiles $\delta_{\rm vm}(r)$ (with `EP+Sph+2v` and corrected consistent `EP+Zel+2v`) and zero-free-param $\Delta\Sigma(R)$ vs PM (RMS over $0.4\text{–}1.5\,R_v$) at both fiducial and out-of-sample ($\Omega_m=0.25, \sigma_8=0.90$) cosmologies.
- `fig2_thinlens_and_2d_elongation.png` — Four-panel figure: (a) beyond-thin-lens breakdown (`2311.14586` App. A, 5% threshold), (b) 2D slab-void LOS elongation (`N=256^3` unconstrained PM `AR = 1.70` vs `1pt+1LPT AR = 1.61`), (c) same-projection 2D slab $\Delta\Sigma(R)$ for unconstrained regions (`1pt+1LPT` `3.4%` RMS vs linear `1pt` `23.5%` RMS over $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$, with shaded inner core $R < 8\,h^{-1}\mathrm{Mpc}$), and (d) same-projection 2D slab $\Delta\Sigma(R)$ for greedy voids across $N=128^3$ and $N=256^3$ (RMS over $R = 8\text{–}30\,h^{-1}\mathrm{Mpc}$).
- `fig3_cosmo_derivs_and_ablation.png` — Relative $\Delta\Sigma(R)$ shifts for $\Delta\Omega_m=+0.05$, $\Delta\sigma_8=+0.05$, and $M_\nu: 0 \to 0.4\,\mathrm{eV}$ (fixed $A_s$), plus zero-free-param model-component ablation with corrected `EP+Zel+2v` (RMS over $0.4\text{–}1.5\,R_v$).
- `fig4_multigeom_2d_and_n256.png` — Multi-geometry $N=256^3$ 2D slab validation across $(R_{v,\rm 2D}, \Delta\chi) = (12, 51), (18, 51), (12, 100)$ for both fiducial and shifted cosmologies (showing all bins down to $R=2$ or $3\,h^{-1}\mathrm{Mpc}$ with shaded inner core $R < 0.65\,R_{v,\rm 2D}$ and explicit evaluation-band RMS labels $R = 8\text{–}30$ / $12\text{–}45\,h^{-1}\mathrm{Mpc}$), plus $N=256^3$ 3D unconstrained (`1pt+Sph`: `1.15%` Fid, `2.54%` Alt) vs greedy (`EP+Sph+2v`: `16.7%`) comparison over $0.4\text{–}1.5\,R_v$.

### Methodological Notes
- 3D top-hat $\sigma_2$ grows logarithmically with UV cutoff (regulated by `max(25/R_L, 8.0)` in `void_theory.py`), and `w_acc = (-x)^1.5` is a milder heuristic proxy than exact BBKS $F(|x|)$.
- `run_pm` steps linearly in scale factor $a$ (`15/25/40` steps converged to `-0.7%`).

## 4. References
- **Boschetti et al. (2024)**, `arXiv:2311.14586` — OCVF weak-lensing profile, App. A thin-lens validity, App. B intrinsic LOS alignment around projected voids.
- **Martin et al. (2025)**, `arXiv:2507.13450` — UNIONS spectroscopic void-lensing detection ($6.2\sigma$) and empirical profile fits.
- **Xiong et al. (2025)**, `arXiv:2511.04099` — Photometric CSST void–lensing angular cross-correlation modeling.
- **Contarini et al. (2026)**, `arXiv:2601.14362` — Void cosmology review; BBKS minimum profile (Eq. 17) and excursion-peak formalism (Sec. 3.2.4).
- **Xu et al. (2026)**, `arXiv:2603.09278` — Simulated void weak-lensing ray-tracing and neutrino-mass forecasts ($M_\nu = 0.4\,\mathrm{eV}$).
