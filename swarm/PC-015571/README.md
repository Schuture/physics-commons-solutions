# PC-015571: Observational Viability of a Very Late Step in Newton's Constant

Unified, zero-double-counting joint observational likelihood over $(\Delta G / G_0, t_t) \in [-0.12, +0.20] \times [25, 305]\,\mathrm{Myr}$ combining:

1. **Distance ladder (exact full covariance):** SH0ES R22 ($3492 \times 3492$, 47 parameters) *or* Pantheon+SH0ES `STAT+SYS` ($1657$ released $z_{\rm HD} > 0.01$ light curves, plus `no62` $1595$, `all` $1701$, and `hf` $1442$ subsets; never combined simultaneously).
2. **Detached eclipsing red-dwarf binaries:** 8 stars using the public MESA mass–radius grids of Sakstein & Desmond (2026, `arXiv:2610.04048`, Zenodo `23093223`) with node-by-node thermal relaxation calibrated between $73$ and $130\,\mathrm{Myr}$.
3. **Solar helioseismic age:** $n_\odot \in \{4.0, 5.6, 7.0\}$ verified with Lane-Emden $n=3$ / mixed-opacity models, using conservative ($\sigma_{\rm helio} = 0.30\,\mathrm{Gyr}$, Bétrisey et al. 2024) and nominal ($0.12\,\mathrm{Gyr}$) uncertainties.
4. **CMB + BAO (+ BBN):** Lamine et al. (2025, `arXiv:2407.15553`, Table 1) coupled $\lambda_G = \sqrt{1+\delta}$ and $H_0^{\rm CMB}(\lambda_G)$, both with and without BBN, plus decoupled-$G_{\rm cosmo}$ stress tests.
5. **Earth geochronometry (LOY/LOD):** 2-shell compressible 3rd-order Birch-Murnaghan Earth ($\eta_R = -0.0691, \eta_I = -0.1891, \eta_N = -1.8109$; soft mantle $-0.2274$) with Hut/Kaula constant-time-lag tidal spindown ($p_{\rm tide} = 5.033$, fixed $k_2$; constant-$Q$ $4.844$ cross-checked) anchored at $0$, $70$, and $250\,\mathrm{Myr}$.
6. **Paleoclimate (PhanDA + 1D Budyko-Sellers EBM):** Judd et al. (2024) PhanDA GMST + $\mathrm{CO}_2$ compared against a 1D diffusive EBM anchored to modern insolation **post-step** ($S_{\rm post} = S_0$ for $t_{\rm LB} < t_t$, including today) and elevated/reduced insolation **pre-step** ($S_{\rm pre} = S_0(1+\delta)^{n_\odot+2}$ for $t_{\rm LB} \ge t_t$) on an unclipped `s_grid` $\in [0.30, 5.20]$, bracketed across $B \in \{1.70, 2.09, 2.50\}\,\mathrm{W\,m^{-2}\,K^{-1}}$, $S_{\rm pre} \le 1.25\,S_0$ capping, faint-young-Sun evolution, 1D Stefan-Boltzmann ($\epsilon\sigma T^4$), 0D gray-body ($T \propto S^{1/4}$), and 1D Simpson-Nakajima water-vapor-saturating OLR.

See [`solution.md`](solution.md) for the complete analysis and tables, and [`result.json`](result.json) for the machine-readable summary.

---

## Summary of Main Results ($H_0^{\rm DL} \le 68.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$)

- **Literature benchmarks (`Core`, no Earth probes):** All major Hubble-tension-resolving benchmarks are strongly disfavored even without terrestrial data (`exclH0` = internal tension excluding $H_0$ relief): OGSM ($+11\%, 130\,\mathrm{Myr}$): $+203.0$ ($14.2\sigma, n_\odot=5.6$) / $+124.2$ ($11.1\sigma, n_\odot=4.0$); MP21 ($-10\%, 145\,\mathrm{Myr}$, Ch): $+88.2$ ($9.4\sigma$) / $+70.6$ ($8.4\sigma$); GSM-130 ($+5\%, 130\,\mathrm{Myr}$): $+31.6$ ($5.6\sigma$); PP-step ($+10\%, 182\,\mathrm{Myr}$): $+134.2$ ($11.6\sigma$); screened Cepheid core $B=0$ at $\beta_{\rm SN}=+1.46$: $+112.0$ ($10.6\sigma, n=5.6$) / $+61.1$ ($7.8\sigma, n=4.0$).
- **Full joint fits at $\beta_{\rm SN} = +1.46$ (Wright & Li 2018; remaining disfavored across $\beta_{\rm SN} \in [-2, +3]$):**
  - Primary 1D EBM ($\sigma_{\rm sys} = 5\,\mathrm{K}$): `exclH0` $= +55.57$ ($7.45\sigma$, `V8`, $n=5.6$; exact host-interval $+51.43$ [$7.17\sigma$]), $+32.29$ ($5.68\sigma$, `V9`, $n=4.0$; continuous $+29.75$), $+83.17$ ($9.12\sigma$, `V10`, `PP1657`), $+25.97$ ($5.10\sigma$, `V18`, no J2343+29, $-1\%\,R$, $n=4.0$, soft mantle; continuous $+23.70$), and $+19.38$ ($4.40\sigma$, `V23`, $\sigma_{\rm sys} = 10\,\mathrm{K}$, $n=4.0$; continuous $+18.43$).
  - Positive steps ($\delta > 0$) do **not** trigger a post-step Snowball Earth in the fixed-$\mathrm{CO}_2$ 1D EBM (confirmed by explicit time-dependent PDE and 2D seasonal-cycle relaxation), but subject pre-step Earth to $S_{\rm pre}/S_0 \ge 1.265$ (EGSM, $n=4.0$) to $2.210$ (OGSM, $n=5.6$), exceeding 3D GCM moist/runaway greenhouse thresholds ($1.10\text{--}1.21\,S_0$). Negative steps $\delta \le -1.62\%$ ($n=4.0$) / $-1.28\%$ ($n=5.6$) enter pre-step Snowball Earth (MP21 Full vs. GR $+284.85$).
  - High-insolation EBM validity brackets at $\beta_{\rm SN} = +1.46$ preserve $\ge 3.41\sigma$ internal tension across `V8`–`V23`: $B = 1.70$ ($+23.36$ to $+99.26$), $S_{\rm pre} \le 1.25$ capping ($+19.33$ to $+55.76$, $4.40\text{--}7.47\sigma$), $B = 2.50$ ($+17.03$ to $+67.69$, $4.13\text{--}8.23\sigma$), faint-young-Sun ($\le 0.65$ shift), 1D Stefan-Boltzmann ($+11.61$ to $+47.49$, $3.41\text{--}6.89\sigma$), and 0D gray-body floor ($+12.35$ to $+49.50$, $3.51\text{--}7.04\sigma$).
  - Across $\beta_{\rm SN} \in [-2, +3]$, R22 Full ($n=4.0, 5\,\mathrm{K}$) maintains $\Delta\chi^2_{\rm vs\,GR} \ge +6.16$ (`exclH0` $\ge +21.30$, $4.62\sigma$).
- **High-$\beta_{\rm SN}$ Full-fit survivors ($\beta_{\rm SN} \in [4, 8]$, including empirical $\beta_{\rm SN} = +6.36$ from `arXiv:2408.03875`):**
  - The Full-fit exclusion is conditional on $\beta_{\rm SN}$. For $\beta_{\rm SN} \in [4, 8]$ ($>3\sigma$ steeper than Wright & Li's $+1.46$, with no known first-principles SN Ia standardization model), R22 Full ($n=4.0, 5\,\mathrm{K}$) yields $\Delta\chi^2_{\rm vs\,GR} = -1.10$ to $-14.05$ (`exclH0` $= +13.65$ [$3.70\sigma$] down to $+1.04$ [$1.02\sigma$]) identically for $B \in \{0, 4\}$.
  - At $\beta_{\rm SN} = +6.36$, R22 Full ($n=4.0, 5\,\mathrm{K}$) gives $\delta = +2.2\%$ at $277.5\,\mathrm{Myr}$ ($H_0 = 68.16$) with $\Delta\chi^2_{\rm vs\,GR} = -12.03$, `exclH0` $= +3.08$ ($1.75\sigma$; fine continuous $+2.10\%$ at $278.0\,\mathrm{Myr}$: $-12.95$ / $+2.36$ [$1.54\sigma$]; $10\,\mathrm{K}$: $+2.15$ [$1.47\sigma$]), rising to $+7.57$ ($2.75\sigma$) at $n=5.6$ and $+11.37$ ($3.37\sigma$) / $+24.75$ ($4.98\sigma$) at nominal $\sigma_{\rm helio} = 0.12\,\mathrm{Gyr}$. Pantheon+1657 Full gives $\delta = +2.4\%$ at $172.5\,\mathrm{Myr}$ ($z_t = 0.0120$, riding the 62-LC pull `DL = -6.02`) with `dcGR = -16.94`, `exclH0` $= +1.12$ ($1.06\sigma, n=4.0$) / $+6.74$ ($2.60\sigma, n=5.6$), rising to $+7.10$ ($2.66\sigma$) / $+12.73$ ($3.57\sigma$) in `PPno62`.
  - Key caveats: all $\beta_{\rm SN} = 4\text{--}6.36$ survivors still exceed Kopparapu+13 ($1.06\,S_0$) and Leconte+13 ($1.10\,S_0$) runaway thresholds ($S_{\rm pre} = 1.139/1.180\,S_0$ at $\beta_{\rm SN}=6.36$ R22, $1.112/1.152\,S_0$ with Early Permian FYS; $1.153/1.198\,S_0$ in `PP1657`; $1.222\text{--}1.289\,S_0$ at $\beta_{\rm SN}=4$ exceeding Wolf & Toon $1.21\,S_0$), and globally re-optimizing $(\delta, t_t)$ over $[25, 305]\,\mathrm{Myr}$ under 1D Simpson-Nakajima OLR ($285\text{--}310\,\mathrm{W/m^2}$) raises R22 $\beta_{\rm SN}=6.36$ `exclH0` to $+9.29\text{--}19.78$ ($+6.69\text{--}12.64$ FYS, $2.59\text{--}3.56\sigma$) at $n=4.0$ and $+20.37\text{--}129.97$ ($+16.02\text{--}40.92$ FYS) at $n=5.6$ (`PP1657`: $+9.13\text{--}53.75$ at $n=4.0$; coupled 1D MSE transport retains $\Delta\chi^2_{\rm Clim}=+6.0\text{--}16.6$ [`+4.0\text{--}7.6` FYS] in R22 and $+9.5\text{--}59.5$ [`+6.7\text{--}24.8` FYS] in `PP1657`, and $\mathrm{CO}_2$ drawdown fails at $1.2\text{--}4.0\,\mathrm{ppm} \ll 29.0\,\mathrm{ppm}$ Snowball limit, though Wolf & Toon-level cloud albedo $0.371\text{--}0.393$ could offset the $n=4.0$ excess and 1D Stefan-Boltzmann lowers R22 `exclH0` to $+0.95/+3.23$); evaluating $\beta_{\rm SN}=+6.36$ at `arXiv:2408.03875`'s own $\mu_t = 32.0$ ($81.2\,\mathrm{Myr}$) epoch yields $+15.43$ ($3.93\sigma$) / $+22.45$ ($4.74\sigma$), while R22's $277.5\,\mathrm{Myr}$ ($z=0.0194$) survivor lies past our $250\,\mathrm{Myr}$ geochronometry anchor (`Geo = 0`; restricting to $t_t \le 250\,\mathrm{Myr}$ gives `+5.38` [$2.32\sigma$] / `+9.32` [$3.05\sigma$]; adding a Devonian $380\,\mathrm{Myr}$ $400\pm 10\,\mathrm{d/yr}$ anchor shifts `Geo` by $+0.50$) and $>2\times$ past the $130\,\mathrm{Myr}$ MESA red-dwarf grid, is excluded by Pantheon+1657 (`PPno62`) $0.01 < z < 0.0233$ Hubble-flow SNe at $\Delta\chi^2_{\rm DL} = +53.92$ (`+36.55`), and **no single $(\delta, t_t)$ simultaneously keeps both R22 Full and Pantheon+1657 Full below $2.5\sigma$ even under linear OLR** (double-counting-free minimax $\max(\text{R22}, \text{PP1657}) = +7.12$ [$2.67\sigma$; continuous $+6.53$, $2.56\sigma$] at $n=4.0$ and $+12.74$ [$3.57\sigma$; continuous $+11.80$, $3.43\sigma$] at $n=5.6$, staying $+4.95$ [$2.23\sigma$] even under `V18+10K+noBBN` and $+4.22$ [$2.06\sigma$] / $+6.79$ [$2.61\sigma$] when profiling $\beta_{\rm SN} \sim \mathcal{N}(6.36, 1.59^2)$; `PP_all` 1701 LCs gives $+11.36/+19.58$).
- **Core (no-Earth) escape corner at $\beta_{\rm SN} = +1.46, B = 4$ (qualified BBN/decoupling condition):**
  - With all 8 red dwarfs, R22 Core gives `exclH0` $= +14.81$ ($3.85\sigma, n=5.6$, `V1`) or $+8.60$ ($2.93\sigma, n=4.0$, `V2`; $+17.66$ [$4.20\sigma$] in Pantheon+1657; $+32.02$ [$5.66\sigma$] at $\sigma_{\rm helio} = 0.12\,\mathrm{Gyr}$).
  - Dropping J2343+29 at $n_\odot = 4.0$ ($\sigma_{\rm helio} = 0.30\,\mathrm{Gyr}$) with coupled CMB+BAO+BBN and nominal red-dwarf radii gives $+4.14$ ($2.04\sigma$, `V24`) on the `161×113` grid (borderline $+3.92$ [$1.98\sigma$] right at $71.06\,\mathrm{Myr}, H_0 = 68.40$ on an exact host-interval grid, rising to $+6.44$ [$2.54\sigma$] for $H_0 \le 68.0$ and $+7.24$ [$2.69\sigma$] at exact $t_t = 73.0\,\mathrm{Myr}$).
  - Core internal tension drops cleanly below $2\sigma$ only when omitting J2343+29 at $n_\odot = 4.0$ (riding R22's $p_{\rm scan} = 0.0462$ intra-calibrator fluctuation) **and** *either* dropping BBN from the coupled CMB+BAO constraint (`V25`: $+2.23, 1.49\sigma$), decoupling $G_{\rm cosmo}$ from $G_{\rm local}$ (`V15`: $+2.41, 1.55\sigma$), *or* adding a $-1\%$ red-dwarf radius shift (`V26`: $+2.23, 1.49\sigma$ with coupled CMB+BAO+BBN; `V14`: $+0.50, 0.70\sigma$ decoupled). Thus decoupling $G_{\rm cosmo}$ is required to drop below $2\sigma$ at nominal red-dwarf radii only when BBN is included.

---

## Folder Contents

| File / Directory | Description |
|---|---|
| `solution.md` | Complete write-up, literature audit, methodology, tables, convergence checks, and caveats |
| `result.json` | Machine-readable verdict, claim, verification log, and open items |
| `physics_models.py` | First-principles solar Lane-Emden $n=3$, 2-shell BM3 Earth EOS, and 1D/2D/nonlinear EBM checks |
| `joint_likelihood.py` | Full joint likelihood (`V1`–`V33`), climate brackets, Core escape corner, $\beta_{\rm SN}$ sweep, high-$\beta_{\rm SN}$ diagnostics, bootstrap, convergence, smooth-blur, and Bayesian checks |
| `make_figures.py` | Generates `fig1_joint_contours.png` through `fig5_high_beta_sn.png` |
| `build_data_cache.py` | Rebuilds the compact exact-covariance caches in `data/` from public releases (`--download`) |
| `data/` | Exact-covariance R22 & Pantheon+ caches, Zenodo `23093223` red-dwarf MESA grids, PhanDA CSV, and manifest |
| `results/` | Generated `physics_checks.json`, `joint_results.json`, `r22_cal_step_lee.json`, and `surfaces_2d.npz` |
| `fig1`–`fig5_*.png` | Publication figures summarizing contours, benchmark breakdowns, $\beta_{\rm SN}$/1D sweeps, R22/PhanDA diagnostics, and $\beta_{\rm SN}=+6.36$ profiles |

---

## Reproduction

Run from inside this folder (~3 min on 1 CPU core using the exact caches in `data/`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 physics_models.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 joint_likelihood.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 make_figures.py
```

To re-download raw SH0ES R22, Pantheon+SH0ES, Zenodo `23093223`, and PhanDA files and rebuild `data/`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 build_data_cache.py --download
```
