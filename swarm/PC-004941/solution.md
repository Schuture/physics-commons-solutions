# PC-004941 — Sightline-Resolved Semi-Analytic Upper Envelope on Microlensing Weakening from Non-Poissonian PBH Clustering

- **Problem ID:** `PC-004941`
- **Claim:** `partial result` (conditional semi-analytic upper-bound envelope across $M_{\rm PBH} \in [10^{-10}, 10^2]\,M_\odot$ with continuous two-body evaporation, dynamical limits on massive compact objects, explicit CMB-accretion brackets, sightline-integrated lensing, Ly-$\alpha$ limits, and Planck 2018 isocurvature + COBE/FIRAS spectral-distortion bounds for single-field local non-Gaussian inflation)
- **Standalone Scripts:**
  - `sightline_resolved.py` (**authoritative** solver: sightline-integrated $R_E(x)$ Branch A headline, CMB-accretion brackets, rate-vs-$\tau$ check, dynamical/evaporation sensitivities, 3-level grid convergence, exact paired Branch B with Planck 2018 isocurvature and scale-dependent $f_{\rm NL}(k_{\rm CMB})=0$ sub-cases, exact Peters 1964 GW-capture and $z=600$ Bondi diagnostics)
  - `solve_pc004941.py` (physics library: `ConstraintCurves`, `HaloModel`, `DisruptionEngine`, `WideClusterLensing`, compaction-function `B_broad_pert`, and all 5 literature benchmarks)
  - `branch_b_and_checks.py` (`B_broad_pert` maximum cluster mass verification, midpoint paired Branch B cross-check with exact Planck 2018 isocurvature and $f_{\rm cl} = \min(1, p(\nu_l)\,\mathrm{enh})$ conservation, and sightline-resolved finite-lens-size `re_factor` sensitivity on the revised headline)
  - `diagnostics_extension.py` ($z=600$ collective CMB accretion thermodynamics for compact `A_headline` optima, local 2D fine-box continuous-grid polish check `dlogM=0.01, dlogR=0.015`, and realistic transient-USR $|f_{\rm NL}|\in\{2.5,5,10\}$ sensitivity on the scale-dependent $f_{\rm NL}(k_{\rm CMB})=0$ Branch B sub-case)
- **Data Directory (`data/`):** `tkachev2026_data.json` (extracted from `arXiv:2607.09918v1`), plus digitized constraint curves from `bradkav/PBHbounds`: `OGLE.txt`, `OGLE-highcadence.txt`, `HSC.txt`, `EROS.txt`, `Microlensing-LongDuration.txt`, `SNe.txt`, `UFdwarfs.txt`, `WideBinaries.txt`, `FRB-Leung2022.txt`, `CMB-Agius2024.txt`, `CMB.txt`, and `CMB_withoutDM.txt`.
- **Output Tables:** `sightline_resolved.csv`, `sightline_resolved.json`, `sensitivity_table.csv`, `benchmarks.json`, `branch_b_exact.csv`, `branch_b_exact.json`, `extra_checks.json`, `diagnostics_extension.json`.

---

## 1. Executive Summary

We compute a **conditional semi-analytic upper-bound envelope** on the microlensing weakening factor
$$W_{\max}(M_{\rm PBH}) \equiv \max\left\{1,\;\sup_{(M_{\rm cl}, R_{\rm cl}, f_{\rm cl})\in\mathcal{A}(M_{\rm PBH})} \frac{f_{\rm PBH}^{\max,\mathrm{clustered}}(M_{\rm PBH}; M_{\rm cl}, R_{\rm cl}, f_{\rm cl})}{f_{\rm PBH}^{\max,\mathrm{smooth}}(M_{\rm PBH})}\right\}$$
for monochromatic PBHs across $M_{\rm PBH} \in [10^{-10}, 10^2]\,M_\odot$, jointly modeling:
1. **Continuous two-body evaporation** (`spitzer_linear` headline $S_{\rm ev}=\max(0,1-t_0/t_{\rm ev})$, cross-checked against exponential $e^{-t_0/t_{\rm ev}}$ and isolated constant-energy $(1-\frac{7}{2}t_0/t_{\rm ev})^{2/7}$), Galactic Jacobi tidal truncation, disk shocking, and cluster–cluster collisional disruption calibrated to Tkachev & Pilipenko (2026, `arXiv:2607.09918`), with exact analytical continuous optimization over $f_{\rm cl}\in[0,1]$;
2. **Sightline-resolved** per-survey compact-vs-wide lensing integration ($f_{\rm comp}^{\rm survey}(M_{\rm cl}, R_{\rm cl}) = \sum_k w_k \Theta(R_E^{\rm survey}(x_k)-R_{\rm cl})$ plus masked wide-cluster $N_{\rm eff,W}$ on the complementary $R_{\rm cl}\ge R_E(x_k)$ nodes) across OGLE-III+IV high-cadence (`2410.06251`), OGLE-III+IV 20-yr (`2403.02386`, relaxed Cautun fiducial), EROS-2 (`astro-ph/0607207`), Subaru-HSC M31 (`1701.02151` / `2007.12697`), Type Ia SNe lensing (`1712.02240`), and VLBI radio millilensing (`astro-ph/0101328`);
3. **Existing dynamical limits on massive compact objects applied in the headline:** Eridanus II star-cluster heating (Brandt 2016, `arXiv:1605.03665`, `UFdwarfs.txt`, applied for $R_{\rm cl}<13\,\mathrm{pc}$) and Galactic halo wide binaries (Monroy-Rodríguez & Allen 2014, `arXiv:1406.5169`, `WideBinaries.txt`, applied for $R_{\rm cl}<0.3\,\mathrm{pc}$);
4. **Explicit CMB accretion comparison:** Because collective baryonic accretion onto compact clusters of $N\sim 10^8\text{--}10^{12}$ planetary-mass PBHs inside $R_{\rm cl}\ll R_{\rm Bondi}(M_{\rm cl},z\sim 600)$ has not yet been simulated with radiative hydrodynamics, the primary headline (`A_headline`) states explicitly next to every value that **no collective CMB accretion limit is applied**, while companion headline columns (`A_CMB_Agius24`, `A_CMB_Serpico20`, `A_CMB_AHK17`, `A_CMB_Agius24_v9`) apply published single-object Planck CMB accretion bounds (`2403.18895`, `2002.10771`, `1612.05644`) whenever $R_{\rm cl} < R_{\rm Bondi}(M_{\rm cl}, z=600)$;
5. **Ly-$\alpha$ forest shot-noise constraint** ($f_{\rm PBH}[(1-f_{\rm cl})M_{\rm PBH}+f_{\rm cl}M_{\rm cl}] \le 860\,M_\odot$ fiducial from `2508.04767` / `2610.30510`; sensitivity to Murgia et al. 2019 `1903.10509` $60\,M_\odot$);
6. **Branch B (single-field local non-Gaussian inflation):** Enforces COBE/FIRAS CMB $\mu$- and $y$-distortion limits (`2502.01617`, `2103.16369`) together with the **exact Planck 2018 dark-matter isocurvature bound** $-0.0327 < b(f_{\rm NL}, M_{\rm PBH}, f_{\rm PBH})\, f_{\rm PBH} < 0.0308$ (`1909.12619`, `2103.16369`, `1502.01124`, `1503.01505`) for scale-independent $f_{\rm NL}$, and reports the explicitly separated **scale-dependent $f_{\rm NL}(k_{\rm CMB})=0$** sub-case (vanishing on CMB scales) alongside PIXIE ($\mu\le 3\times 10^{-8}$) and Voyage2050 ($\mu\le 1.9\times 10^{-9}$) projections.

### Core Findings (Authoritative Sightline-Resolved Revised Envelope)

- **Branch A — Scanned $(M_{\rm cl}, R_{\rm cl})$ phenomenological/defect/multi-field branch (no spectral-distortion limit):**
  - **Headline (`A_headline`: continuous `spitzer_linear` evaporation + Eridanus II & wide-binary dynamical bounds, no CMB accretion limit applied):** $W_{\max}$ peaks at **`11.37`** at $10^{-9}\,M_\odot$ ($M_{\rm cl}=318.2\,M_\odot$, $R_{\rm cl}=1.74\times 10^{-4}\,\mathrm{pc}$, $f_{\rm PBH}=0.0612$, $t_{\rm ev}/t_0=32.4$), with **`4.18`** at $10^{-10}$, **`8.99`** at $3.16\times 10^{-10}$, **`9.87`** at $3.16\times 10^{-9}$, **`5.78`** at $10^{-8}$, **`6.43`** at $10^{-7}$ ($M_{\rm cl}=2.38\times 10^3\,M_\odot$, $f_{\rm PBH}=0.0134$, $t_{\rm ev}/t_0=8.1$), **`3.88`** at $2\times 10^{-6}$ ($M_{\rm cl}=1.16\times 10^4\,M_\odot$, $f_{\rm PBH}=4.87\times 10^{-3}$, $t_{\rm ev}/t_0=4.7$), **`3.33`** at $10^{-5}$, **`2.51`** at $10^{-4}$, **`1.88`** at $10^{-3}$, falling to **`1.13`** at $5\times 10^{-3}\text{--}10^{-2}$, **`1.03`** at $0.25$, **`1.02`** at $1$, **`1.01`** at $30$, and **`1.00`** at $100\,M_\odot$.
  - **Robustness across continuous evaporation laws:** Exponential evaporation (`A_headline_exp`) gives `4.18` ($10^{-10}$), `11.37` ($10^{-9}$), `5.92` ($10^{-8}$), `6.71` ($10^{-7}$), `3.91` ($2\times 10^{-6}$), `2.51` ($10^{-4}$); isolated constant-energy evaporation (`A_headline_constE`, $(1-\frac{7}{2}t_0/t_{\rm ev})^{2/7}$) gives `4.19`, `11.36`, `5.18`, `6.17`, `3.53`, `2.42`. All three continuous laws agree within 1–11% across the full mass range because all viable compact clusters operate in the small-leakage regime $t_0/t_{\rm ev}\ll 1$ where $1-S_{\rm ev}\simeq t_0/t_{\rm ev}$. By contrast, the unphysical step-evaporation approximation (which counted $t_{\rm ev}/t_0=1.0015$ as fully intact) inflated $10^{-7}$ and $2\times 10^{-6}\,M_\odot$ to `20.06` and `7.86` with dynamical bounds (`127.67` and `97.46` without them).
  - **Insensitivity to Ly-$\alpha$ threshold below $10^{-5}\,M_\odot$:** Once Eridanus II and continuous evaporation are enforced, tightening Ly-$\alpha$ from $860\,M_\odot$ to Murgia et al. (2019) $60\,M_\odot$ leaves `A_headline` **identical** for all $M_{\rm PBH}\le 2\times 10^{-6}\,M_\odot$ (since $f_{\rm PBH} M_{\rm cl}\le 56\,M_\odot < 60\,M_\odot$ at the Eridanus II–limited optima), cutting only $10^{-4}\,M_\odot$ (`2.51` to `1.54`) and $5\times 10^{-3}\,M_\odot$ (`1.13` to `1.02`).
  - **With single-object Planck CMB accretion applied whenever $R_{\rm cl} < R_{\rm Bondi}(M_{\rm cl}, z=600)$:**
    - Using **Agius et al. (2024, `2403.18895`, Park-Ricotti + DM mini-halo)** at $c_s=4.4\,\mathrm{km\,s^{-1}}$ (`A_CMB_Agius24`): $W_{\max}$ drops to **`2.09`** ($10^{-10}$), a peak of **`3.57`** at $3.16\times 10^{-10}\,M_\odot$ ($M_{\rm cl}=20\,M_\odot$), **`2.64`** ($10^{-9}$, $M_{\rm cl}=30\,M_\odot$), **`1.20`** ($10^{-8}$), **`1.82`** ($10^{-7}$), **`2.03`** ($2\times 10^{-6}$), **`1.99`** ($10^{-5}$), **`1.83`** ($10^{-4}$), **`1.61`** ($10^{-3}$), **`1.10`** ($5\times 10^{-3}\text{--}10^{-2}$), and **`1.02`** ($1\,M_\odot$). For $M_{\rm PBH}\ge 10^{-7}\,M_\odot$, compact clusters are eliminated and the optimum shifts to wide clusters with $R_{\rm cl} > R_{\rm Bondi}(z=600) \approx 16.8\text{--}26.5\,\mathrm{pc}$.
    - Using **Serpico et al. (2020, `2002.10771`, spherical + DM halo)** (`A_CMB_Serpico20`): nearly identical everywhere (`2.19` at $10^{-10}$, `3.83` at $3.16\times 10^{-10}$, `2.66` at $10^{-9}$, `1.22` at $10^{-8}$, and identical to `A_CMB_Agius24` for $M_{\rm PBH}\ge 10^{-7}\,M_\odot$).
    - Using **supersonic streaming velocity** $v_{\rm eff}=\sqrt{c_s v_L}\simeq 9.1\,\mathrm{km\,s^{-1}}$ for $R_{\rm Bondi}$ with Agius+24 (`A_CMB_Agius24_v9`): unchanged for $\le 10^{-8}\,M_\odot$, rising to **`2.34`** ($10^{-7}$), **`2.95`** ($2\times 10^{-6}$), **`2.83`** ($10^{-5}$), **`2.38`** ($10^{-4}$), **`1.88`** ($10^{-3}$), matching the strict wide-only ceiling `A_wide_ALL`.
    - Using **bare collisional ionization without DM halos** (`A_CMB_AHK17`, Ali-Haïmoud & Kamionkowski 2017 `1612.05644`, active for $M_{\rm cl}\ge 133\,M_\odot$): unchanged at $10^{-10}\text{--}10^{-8}\,M_\odot$ (`4.18, 11.37, 5.78`), **`4.08`** at $10^{-7}$, and **`2.03 / 1.83`** at $2\times 10^{-6} / 10^{-4}\,M_\odot$.
  - **Stellar-to-substellar masses ($M_{\rm PBH}\ge 5\times 10^{-3}\,M_\odot$):** No substantial weakening survives in any clean model: $W_{\max}\le 1.13$ at $5\times 10^{-3}\text{--}10^{-2}\,M_\odot$, **`1.02`** at $1\,M_\odot$ (`1.00` for RD-collapse `2208.01683`), and **`1.01`/`1.00`** at $30/100\,M_\odot$ (where smooth PBHs themselves already face tighter CMB accretion limits than microlensing).
- **Branch B — Single-field local non-Gaussian inflation under COBE/FIRAS $\mu,y$ distortions:**
  - **Scale-independent local non-Gaussianity ($f_{\rm NL}$ constant from CMB to PBH scales, enforcing the exact Planck 2018 dark-matter isocurvature bound $-0.0327 < b f_{\rm PBH} < 0.0308$):** **`W_max = 1.00` across the entire mass range $[10^{-10}, 10^2]\,M_\odot$** in **all three** models — broad flat spectrum (`B_broad_pert`, `2502.01617`, $M_{\rm cl,\max}\le 0.15\,M_\odot$), linear two-scale spectrum (`B_twoscale_lin_FIRAS`, `2103.16369`), AND the non-perturbative rare-patch tail ceiling (`B_nonpert_FIRAS_isocurv`, verified up to $\nu_l\le 7.0$ and even under step evaporation without dynamical MACHO bounds!). Because $|f_{\rm NL}|\gtrsim 1$ requires $f_{\rm PBH}\lesssim 5\times 10^{-4}$ (`2103.16369`), which lies below the smooth microlensing bound $f_{\rm sm}^{\rm best}\ge 1.26\times 10^{-3}$ at every mass, scale-independent local NG cannot weaken microlensing limits.
  - **Scale-dependent local non-Gaussianity with $f_{\rm NL}(k_{\rm CMB})=0$ (explicitly requiring local NG to vanish on CMB scales and turn on only at $k\ge k_{\min}\gg k_{\rm CMB}$):**
    - Under COBE/FIRAS ($\mu\le 4.7\times 10^{-5}$) with continuous `spitzer_linear` evaporation and Eridanus II + wide binaries (**no CMB accretion limit applied**, `B_scaledep_FIRAS_hl`): **`4.04`** ($10^{-10}$), **`10.80`** ($10^{-9}$), **`5.42`** ($10^{-8}$), **`5.47`** ($10^{-7}$), **`3.53`** ($2\times 10^{-6}$), **`2.51`** ($10^{-4}$), and **`1.00`** at $5\times 10^{-3}$ and $1\,M_\odot$.
    - Adding Agius+24 CMB accretion (`B_scaledep_FIRAS_CMB_Agius24`): **`2.04`** ($10^{-10}$), **`2.20`** ($10^{-9}$), **`1.00`** ($10^{-8}$), **`1.73`** ($10^{-7}$), **`1.97`** ($2\times 10^{-6}$), **`1.80`** ($10^{-4}$), and **`1.00`** at $5\times 10^{-3}$ and $1\,M_\odot$.
    - Under **PIXIE ($\mu\le 3\times 10^{-8}$)** or **Voyage2050 ($\mu\le 1.9\times 10^{-9}$)** (`B_scaledep_PIXIE_hl`, `B_scaledep_Voyage_hl`): **`W_max = 1.00` everywhere** ($10^{-10}$ to $1\,M_\odot$) once exact global PBH number conservation in rare patches ($f_{\rm cl} = \min(1, p(\nu_l)\,\mathrm{enh})$) and sightline resolution are enforced.

---

## 2. Headline $W_{\max}(M_{\rm PBH})$ Table (Authoritative Sightline-Resolved)

Every entry below is produced directly by a single run of `sightline_resolved.py` (`sightline_resolved.csv`, `sightline_resolved.json`; `dlogM=0.10, dlogR=0.15` with exact sightline-transition, evaporation, dynamical-cutoff, Bondi, and constraint-intersection ridges, and exact continuous optimization over $f_{\rm cl}\in[0,1]$). `B_broad_pert` (`branch_b_and_checks.py`, `branch_b_exact.json`) gives $M_{\rm cl,\max}\le 0.15\,M_\odot \implies W_{\max}=1.00$ everywhere.

> [!NOTE]
> **CMB accretion disclosure:** `A_headline`, `A_exp`, `A_constE`, `A_murgia60`, `A_wide_ALL`, and `B_sd_FIRAS` apply Eridanus II UFD heating and Galactic wide-binary limits, with **no collective CMB accretion limit applied**. Columns `A_CMB_Ag24`, `A_CMB_AHK17`, `A_CMB_Ag24_v9`, and `B_sd_CMB` apply published single-object Planck CMB accretion limits whenever $R_{\rm cl} < R_{\rm Bondi}(M_{\rm cl}, z=600)$.

| $M_{\rm PBH}/M_\odot$ | $f_{\rm sm}^{\rm best}$ | `A_headline` *(no CMB acc)* | `A_exp` *(no CMB)* | `A_constE` *(no CMB)* | `A_murgia60` *(no CMB)* | `A_CMB_Ag24` *($c_s=4.4$)* | `A_CMB_AHK17` *($c_s=4.4$)* | `A_CMB_Ag24_v9` *($v_{\rm eff}=9.1$)* | `A_wide_ALL` *(no CMB)* | `B_iso_all` *(scale-indep)* | `B_sd_FIRAS` *($f_{\rm NL}^{\rm CMB}=0$, no CMB)* | `B_sd_CMB` *($f_{\rm NL}^{\rm CMB}=0$, Ag24)* | `B_sd_PIXIE` / `Voy` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.0\times 10^{-10}$ | $1.76\times 10^{-2}$ | **4.18** | 4.18 | 4.19 | 4.18 | **2.09** | 4.18 | 2.09 | 1.01 | **1.00** | 4.04 | 2.04 | 1.00 / 1.00 |
| $3.2\times 10^{-10}$ | $7.04\times 10^{-3}$ | **8.99** | 8.99 | 8.99 | 8.99 | **3.57** | 8.99 | 3.57 | 1.03 | — | — | — | — |
| $1.0\times 10^{-9}$ | $5.38\times 10^{-3}$ | **11.37** | 11.37 | 11.36 | 11.37 | **2.64** | 11.37 | 2.64 | 1.03 | **1.00** | 10.80 | 2.20 | 1.00 / 1.00 |
| $3.2\times 10^{-9}$ | $6.31\times 10^{-3}$ | **9.87** | 9.89 | 9.82 | 9.87 | **1.40** | 9.87 | 1.40 | 1.03 | — | — | — | — |
| $1.0\times 10^{-8}$ | $9.71\times 10^{-3}$ | **5.78** | 5.92 | 5.18 | 5.78 | **1.20** | 5.78 | 1.20 | 1.02 | **1.00** | 5.42 | 1.00 | 1.00 / 1.00 |
| $1.0\times 10^{-7}$ | $2.08\times 10^{-3}$ | **6.43** | 6.71 | 6.17 | 6.43 | **1.82** | 4.08 | 2.34 | 2.34 | **1.00** | 5.47 | 1.73 | 1.00 / 1.00 |
| $2.0\times 10^{-6}$ | $1.26\times 10^{-3}$ | **3.88** | 3.91 | 3.53 | 3.88 | **2.03** | 2.03 | 2.95 | 2.95 | **1.00** | 3.53 | 1.97 | 1.00 / 1.00 |
| $1.0\times 10^{-5}$ | $1.36\times 10^{-3}$ | **3.33** | 3.33 | 3.33 | 2.38 | **1.99** | 1.99 | 2.83 | 2.83 | — | — | — | — |
| $1.0\times 10^{-4}$ | $2.00\times 10^{-3}$ | **2.51** | 2.51 | 2.42 | 1.54 | **1.83** | 1.83 | 2.38 | 2.38 | **1.00** | 2.51 | 1.80 | 1.00 / 1.00 |
| $1.0\times 10^{-3}$ | $3.79\times 10^{-3}$ | **1.88** | 1.88 | 1.88 | 1.22 | **1.61** | 1.61 | 1.88 | 1.88 | — | — | — | — |
| $5.0\times 10^{-3}$ | $6.36\times 10^{-3}$ | **1.13** | 1.13 | 1.13 | 1.02 | **1.10** | 1.10 | 1.13 | 1.13 | **1.00** | 1.00 | 1.00 | 1.00 / 1.00 |
| $1.0\times 10^{-2}$ | $6.59\times 10^{-3}$ | **1.13** | 1.13 | 1.13 | 1.01 | **1.10** | 1.10 | 1.13 | 1.13 | — | — | — | — |
| $2.5\times 10^{-1}$ | $1.48\times 10^{-2}$ | **1.03** | 1.03 | 1.03 | 1.00 | **1.03** | 1.03 | 1.03 | 1.03 | — | — | — | — |
| $1.0\times 10^{0}$ | $1.68\times 10^{-2}$ | **1.02** | 1.02 | 1.02 | 1.00 | **1.02** | 1.02 | 1.02 | 1.02 | **1.00** | 1.00 | 1.00 | 1.00 / 1.00 |
| $3.0\times 10^{1}$ | $2.07\times 10^{-2}$ | **1.01** | 1.01 | 1.01 | 1.00 | **1.01** | 1.01 | 1.01 | 1.01 | — | — | — | — |
| $1.0\times 10^{2}$ | $3.16\times 10^{-2}$ | **1.00** | 1.00 | 1.00 | 1.00 | **1.00** | 1.00 | 1.00 | 1.00 | — | — | — | — |

*(Note: `A_CMB_Serpico20` differs from `A_CMB_Ag24` by at most `0.26` at $3.16\times 10^{-10}\,M_\odot$ (`3.83` vs `3.57`), `0.10` at $10^{-10}$ (`2.19` vs `2.09`), and `0.02` at $10^{-9}\text{--}10^{-8}$ (`2.66, 1.22`), and is identical for all $M_{\rm PBH}\ge 10^{-7}\,M_\odot$. `A_headline_fcl1` ($f_{\rm cl}=1$) gives `3.84` ($10^{-10}$), `11.23` ($10^{-9}$), `5.78` ($10^{-8}$), `6.39` ($10^{-7}$), `3.85` ($2\times 10^{-6}$), `2.46` ($10^{-4}$), `1.13` ($5\times 10^{-3}$), `1.02` ($1.0$). For comparison with the superseded step-function / unconstrained models, `A_step_ext` gives `4.17, 11.36, 6.74, 20.06, 7.86, 2.57, 1.14, 1.03`; `A_lin_noext` gives `15.97, 49.82, 27.65, 29.68, 12.03, 2.96, 1.15, 1.02`; and `A_step_noext` gives `15.98, 49.92, 28.11, 127.67, 97.46, 8.91, 1.16, 1.03`.)*

### Headline Optimum Parameters (`sightline_resolved.json`)

- **`A_headline` (continuous `spitzer_linear` evap + Eri II & wide binaries, no CMB accretion limit applied):**
  - $10^{-10}\,M_\odot$: $W=4.18$, $f_{\rm PBH}=7.36\times 10^{-2}$, $M_{\rm cl}=318.2\,M_\odot$, $R_{\rm cl}=1.26\times 10^{-4}\,\mathrm{pc}$, $f_{\rm cl}=0.765$, $S=0.995$, $f_{\rm comp}^{\rm LMC/M31}=0.983/1.000$, $t_{\rm ev}/t_0=183.3$ (binding: HSC + Eri II/OGLE-20yr);
  - $10^{-9}\,M_\odot$: $W=11.37$, $f_{\rm PBH}=6.12\times 10^{-2}$, $M_{\rm cl}=318.2\,M_\odot$, $R_{\rm cl}=1.74\times 10^{-4}\,\mathrm{pc}$, $f_{\rm cl}=0.941$, $S=0.969$, $f_{\rm comp}^{\rm LMC/M31}=0.983/1.000$, $t_{\rm ev}/t_0=32.4$;
  - $10^{-8}\,M_\odot$: $W=5.78$, $f_{\rm PBH}=5.61\times 10^{-2}$, $M_{\rm cl}=475.5\,M_\odot$, $R_{\rm cl}=2.12\times 10^{-4}\,\mathrm{pc}$, $f_{\rm cl}=1.000$, $S=0.827$, $f_{\rm comp}^{\rm LMC/M31}=0.983/1.000$, $t_{\rm ev}/t_0=5.78$;
  - $10^{-7}\,M_\odot$: $W=6.43$, $f_{\rm PBH}=1.34\times 10^{-2}$, $M_{\rm cl}=2.38\times 10^3\,M_\odot$, $R_{\rm cl}=7.08\times 10^{-4}\,\mathrm{pc}$, $f_{\rm cl}=0.993$, $S=0.877$, $f_{\rm comp}^{\rm LMC/M31}=0.948/0.318$, $t_{\rm ev}/t_0=8.11$;
  - $2\times 10^{-6}\,M_\odot$: $W=3.88$, $f_{\rm PBH}=4.87\times 10^{-3}$, $M_{\rm cl}=1.16\times 10^4\,M_\odot$, $R_{\rm cl}=2.06\times 10^{-3}\,\mathrm{pc}$, $f_{\rm cl}=0.993$, $S=0.789$, $f_{\rm comp}^{\rm LMC/M31}=0.882/0.318$, $t_{\rm ev}/t_0=4.74$;
  - $10^{-4}\,M_\odot$: $W=2.51$, $f_{\rm PBH}=5.01\times 10^{-3}$, $M_{\rm cl}=1.89\times 10^5\,M_\odot$, $R_{\rm cl}=8.35\times 10^{-3}\,\mathrm{pc}$, $f_{\rm cl}=0.907$, $S=0.696$, $f_{\rm comp}^{\rm LMC/M31}=0.882/0.318$, $t_{\rm ev}/t_0=3.29$;
  - $10^{-3}\,M_\odot$: $W=1.88$, $M_{\rm cl}=1.19\times 10^5\,M_\odot$, $R_{\rm cl}=13.01\,\mathrm{pc}$, $f_{\rm cl}=1.000$, $S=0.922$, wide ($f_{\rm comp}=0$);
  - $5\times 10^{-3}\,M_\odot$: $W=1.13$, $M_{\rm cl}=1.19\times 10^5\,M_\odot$, $R_{\rm cl}=13.01\,\mathrm{pc}$, $S=0.922$, wide;
  - $1.0\,M_\odot$: $W=1.02$, $M_{\rm cl}=5.00\times 10^4\,M_\odot$, $R_{\rm cl}=13.47\,\mathrm{pc}$, $S=0.844$, wide.
- **`A_CMB_Agius24` (with Agius+24 Park-Ricotti+DM-halo Planck CMB accretion for $R_{\rm cl}<R_{\rm Bondi}(z=600, c_s=4.4\,\mathrm{km\,s^{-1}})$):**
  - $3.16\times 10^{-10}\,M_\odot$ (peak): $W=3.57$, $f_{\rm PBH}=2.51\times 10^{-2}$, $M_{\rm cl}=20.0\,M_\odot$, $R_{\rm cl}=5.73\times 10^{-5}\,\mathrm{pc}$, $f_{\rm cl}=0.924$, $S=0.808$, $t_{\rm ev}/t_0=5.20$;
  - $10^{-9}\,M_\odot$: $W=2.64$, $f_{\rm PBH}=1.42\times 10^{-2}$, $M_{\rm cl}=30.0\,M_\odot$, $R_{\rm cl}=7.04\times 10^{-5}\,\mathrm{pc}$, $f_{\rm cl}=0.996$, $S=0.646$, $t_{\rm ev}/t_0=2.83$;
  - $10^{-7}\text{--}10^{-3}\,M_\odot$: compact clusters are eliminated; optima lie in the wide regime at $M_{\rm cl}=(7.55\text{--}9.49)\times 10^4\,M_\odot$, $R_{\rm cl}=16.8\text{--}21.1\,\mathrm{pc} > R_{\rm Bondi}(z=600)$, $S=0.833\text{--}0.868$ (tidal stripping), giving $W=1.82\text{--}2.03$.

---

## 3. Physics Model & Exact Equations

### 3.1 Dynamical Evolution to $z=0$
For each cluster $(M_{\rm cl}, R_{\rm cl})$ with $N_{\rm cl} = M_{\rm cl}/M_{\rm PBH} \ge 3$ and $R_{\rm cl} > 3 R_S(M_{\rm cl}) = 6GM_{\rm cl}/c^2$:
1. **Continuous two-body evaporation:** Using the Binney & Tremaine (2008) / Spitzer (1987) timescale
   $$t_{\rm ev} = 136\,t_{\rm rh} = \frac{18.77\,N_{\rm cl}}{\ln(0.4\,N_{\rm cl})}\sqrt{\frac{R_{\rm cl}^3}{G M_{\rm cl}}},$$
   the revised headline adopts continuous linear mass loss $S_{\rm ev} = \max(0, 1 - t_0/t_{\rm ev})$ (`spitzer_linear`, exact for tidally limited / constant-density evaporation, $t_0=13.8\,\mathrm{Gyr}$). We cross-check against constant-$t_{\rm rh}$ exponential evaporation $S_{\rm ev} = e^{-t_0/t_{\rm ev}}$ (`exp`) and isolated constant-energy Spitzer evaporation $S_{\rm ev} = \max(0, 1 - \frac{7}{2} t_0/t_{\rm ev})^{2/7}$ (`spitzer_constE`, where $R\propto M^2$ gives lifetime $\frac{2}{7}t_{\rm ev,0}$). All three share the exact leading-order evaporated fraction $1 - S_{\rm ev}\simeq t_0/t_{\rm ev}$ for $t_0\ll t_{\rm ev}$, so they agree within 1–11% everywhere. Sensitivity variants also test `dl14` ($14 N/\ln N \cdot r/v$, `2208.01683` Eq. 30), gravothermal core-collapse gating $\Theta(0.11 t_{\rm ev}-t_0)$, and the unphysical `step` function $\Theta(t_{\rm ev}-t_0)$ for comparison only.
2. **Galactic tidal truncation:** Self-consistent Jacobi fixed point $M_{\rm surv}/M_{\rm cl} = F_{\rm prof}(r_t(M_{\rm surv}))$ along the LMC sightline ($(\ell,b)=(280.5^\circ,-32.9^\circ)$, $D_S=49.5\,\mathrm{kpc}$) in the MW NFW halo of `2607.09918` Eq. (3) ($M_{200}=7.8\times 10^{11}\,M_\odot$, $c_{200}=10.8$) for Dehnen $\gamma=3/2$ ($a=(2^{2/3}-1)R_{\rm cl}\simeq 0.5874\,R_{\rm cl}$).
3. **Disk shocking:** Spitzer (1987) / Gnedin & Ostriker (1997) impulsive heating with adiabatic suppression $A(x)=(1+x^2)^{-3/2}$, $x=(v_c/R_{\rm cl})(300\,\mathrm{pc}/v_z)$, and $\Sigma_d(r)=50\,e^{-(r-8.2\,\mathrm{kpc})/2.5\,\mathrm{kpc}}\,M_\odot\,\mathrm{pc}^{-2}$.
4. **Cluster–cluster collisional disruption (`arXiv:2607.09918`):** Universal dimensionless mass-loss function $\tilde f(\tilde v, \tilde b) = \tilde f_v(\tilde v) g(\tilde b)$ with $g(\tilde b) = [1+(\tilde b/7.4)^{2.2}]^{-1}$ and the 14 N-body head-on knots extracted from `2607.09918v1`, solved self-consistently by 24-step bisection on $f_{\rm PBH}$. Sensitivity verifies the two-epoch assembly-calibrated boost (`coll_assembly`).
5. **Exact continuous $f_{\rm cl}\in[0,1]$ optimization:** Every rate bound at fixed $S_{\rm tot}$ has the linear form $f_{\rm PBH}(a_k + b_k f_{\rm cl})\le 1$, so $\max_{f_{\rm cl}\in[0,1]}\min_k (a_k+b_k f_{\rm cl})^{-1}$ is solved analytically in closed form via pairwise intersections of the piecewise-linear convex envelope (fixing a discrete-grid artifact of the original submission).

### 3.2 Sightline-Resolved Lensing, Dynamical MACHO Limits & CMB Accretion
- **Sightline integration (`sightline_resolved.py`):** $R_E(M_{\rm cl}, x) = R_E(M_{\rm cl}, 0.5)\,2\sqrt{x(1-x)}$ with midpoint values $R_E^{\rm LMC}(0.5) = 4.867\times 10^{-5}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$, $R_E^{\rm M31}(0.5) = 1.920\times 10^{-4}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$, and $R_E^{\rm cosmo}(0.5) = 9.783\times 10^{-3}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$ ($D_S=2\,\mathrm{Gpc}$). Compact fractions $f_{\rm comp}^{\rm survey} = \sum_k w_k \Theta(R_E(x_k)-R_{\rm cl})$ and masked super-Poissonian wide-cluster $N_{\rm eff,W}$ (Petač et al. 2022 `2203.04209`; Morales-Zapien et al. 2026 `2610.30510`) are evaluated on exact complementary sightline nodes for OGLE-HC ($7.0+5.6\,\mathrm{deg}^2$), OGLE-20yr ($105\,\mathrm{deg}^2$, `relC` fiducial), EROS-2 ($88\,\mathrm{deg}^2$), HSC M31 ($1.77\,\mathrm{deg}^2$), SNe (`1712.02240`), and VLBI (`astro-ph/0101328`). Rate-weighted and $\tau$-weighted results agree within $\le 0.10$ everywhere (identical to 2 decimal places for `A_CMB_Agius24`).
- **Dynamical limits on massive compact objects (headline):**
  - *Eridanus II UFD star-cluster heating (`UFdwarfs.txt`, Brandt 2016 `1605.03665`):* Applied to surviving clusters ($f_{\rm PBH} f_{\rm cl} S_{\rm tot} \le f_{\rm UFD}(M_{\rm cl} S_{\rm stat})$) whenever $R_{\rm cl} < r_h = 13\,\mathrm{pc}$ (all compact optima satisfy $R_{\rm cl}\le 8.4\times 10^{-3}\,\mathrm{pc} \ll \min(r_h, G M_{\rm cl}/\sigma^2)$, acting identically to point masses). Above the digitized table endpoint $1.16\times 10^4\,M_\odot$ ($f=3.17\times 10^{-3}$), the headline holds a flat conservative floor representing the combined Eridanus II + 10 compact UFD ensemble (Brandt 2016 §3.2) and Segue 1 (`1704.07368`); sensitivity checks both extending the radius cutoff to $30\,\mathrm{pc}$ (compact UFD half-light radii) and applying the single-galaxy Eridanus II Poisson incredulity turnover $f\sim 3 M_{\rm cl}/M_{\rm Eri\,II}$ above $1.16\times 10^4\,M_\odot$ (`ufd_poisson_turn`, Carr et al. 2021 `2002.12778` Eq. 31).
  - *Galactic halo wide binaries (`WideBinaries.txt`, Monroy-Rodríguez & Allen 2014 `1406.5169`):* Applied for $R_{\rm cl} < 0.3\,\mathrm{pc}$ (halo binary maximum separation $\sim 63{,}000\,\mathrm{AU}$; sensitivity confirms $R_{\rm cl}<10\,\mathrm{pc}$ gives identical results everywhere).
  - *Audit of other published compact-object bounds:* Long-duration microlensing (`Microlensing-LongDuration.txt`, `2202.13819`), CHIME FRB lensing (`FRB-Leung2022.txt`, `2204.06001`), quasar microlensing (`Quasars.txt`), and purely gravitational dynamical-friction gas heating in Leo T (Lu et al. 2021, `2007.02213` Fig. 1 left green curve, entering only at $M\gtrsim 4\times 10^3\,M_\odot$ with $f\gtrsim 2\times 10^{-2}$) are all strictly weaker than `OGLE-20yr` + Eridanus II across every `A_headline` optimum. The stronger total Leo T envelope ($f\sim 2\times 10^{-4}$ at $2.7\times 10^3\,M_\odot$) is driven by black-hole accretion winds and photon emission rather than gravitational drag, and is weaker than the Agius+24 / Serpico+20 Planck CMB accretion bounds already tabulated.
- **CMB accretion limits (`A_CMB_*` columns):** At $z\sim 600$ ($t\approx 0.6\,\mathrm{Myr}\ll t_{\rm ev}$), clusters have not yet evaporated or entered Galactic tides, so their mass is the formation mass $M_{\rm cl}$ and their DM fraction is $f_{\rm PBH} f_{\rm cl}$. Whenever $R_{\rm cl} < R_{\rm Bondi}(M_{\rm cl}, z=600) = G M_{\rm cl}/v_{\rm eff}^2$ (fiducial subsonic $v_{\rm eff}=c_s\simeq 4.4\,\mathrm{km\,s^{-1}}$, plus supersonic streaming sensitivity $v_{\rm eff}=\sqrt{c_s v_L}\simeq 9.1\,\mathrm{km\,s^{-1}}$ from `2002.10771`), we test three published single-object Planck bounds: Agius et al. (2024, `2403.18895`, Park-Ricotti + DM mini-halo, `CMB-Agius2024.txt`), Serpico et al. (2020, `2002.10771`, spherical + DM halo, `CMB.txt`), and Ali-Haïmoud & Kamionkowski (2017, `1612.05644`, bare collisional ionization without DM halo, `CMB_withoutDM.txt`).
- **Non-relativistic & GW-capture diagnostics (exact Peters 1964 / Mouri & Taniguchi 2002 Eq. 5, `24*sqrt(2)` denom):** All `A_headline` and `A_CMB_Agius24` optima are deeply non-relativistic ($v_c/c \le 1.3\times 10^{-3}$) and safe against 2-body GW capture ($t_{\rm gw}/t_0 \ge 4.6\times 10^3$ for `A_headline`, $\ge 1.0\times 10^5$ for `A_CMB_Agius24`).

### 3.3 Branch B: Single-Field Local NG Inflation, Planck 2018 Isocurvature & COBE/FIRAS
Uses $W_\mu(k), W_y(k)$ and $\mu_{\max}=4.7\times 10^{-5}$, $y_{\max}=1.5\times 10^{-5}$ (`2502.01617` Eqs. 53–54) with exact paired $(M_{\rm cl}(k_{\min}), R_{\rm cl}=r_b(M_{\rm cl}, \xi))$ collapse radii (RD collapse `2208.01683` Eq. 28 for $f\xi>1$; MD spherical collapse for $f\xi\le 1$) and exact global PBH number conservation in rare $\nu_l$-patches:
$$f_{\rm cl,\max}(\nu_l) = \min\big(1,\; p(\nu_l)\,\mathrm{enh}(\nu_l)\big), \qquad p(\nu_l)=\tfrac{1}{2}\mathrm{erfc}(\nu_l/\sqrt{2}).$$
*(Correcting a bug in the earlier submission's paired Branch B routine, which assumed $f_{\rm cl}=1$ even when $p(\nu_l)\,\mathrm{enh}\ll 1$; that bug caused spurious non-unit PIXIE `2.68` and Voyage2050 `1.22` wide-cluster values where only $f_{\rm cl}\sim 1.5\times 10^{-4}$ of PBHs actually resided in the enhanced patches.)*

1. **Scale-independent local non-Gaussianity (exact Planck 2018 isocurvature bound):**
   For local NG $\zeta = \zeta_g + \frac{3}{5}f_{\rm NL}\zeta_g^2$ extending to CMB scales, mode coupling induces a correlated/anti-correlated dark-matter isocurvature perturbation $\mathcal{P}_{\rm iso} = b^2 f_{\rm PBH}^2 \mathcal{P}_{\zeta_L}$ (`1502.01124`, `1503.01505`, `1909.12619`, `2103.16369`). Planck 2018 95% CL limits ($100\beta_{\rm iso}<0.095$ correlated / $<0.107$ anti-correlated) enforce
   $$-0.0327 < b(f_{\rm NL}, M_{\rm PBH}, f_{\rm PBH})\, f_{\rm PBH} < 0.0308,$$
   where $b$ is computed with the exact nonlinear bias formula of Bartolo et al. (2020, `1909.12619` Eq. 569; reducing to $b\simeq \frac{6}{5} f_{\rm NL}\nu_s^2$ for small $|f_{\rm NL}|$ and growing as $\sqrt{f_{\rm NL}}\,\nu_s^2$ for large $f_{\rm NL}>0$). Thus $|f_{\rm NL}|\gtrsim 1$ requires $f_{\rm PBH}\lesssim 5\times 10^{-4}$ (and $f_{\rm PBH}=1$ requires $|f_{\rm NL}|\lesssim 4\text{--}6\times 10^{-4}$), which lies **below** $f_{\rm sm}^{\rm best}(M_{\rm PBH})\ge 1.26\times 10^{-3}$ across $[10^{-10}, 10^2]\,M_\odot$. Solving $|b(f_{\rm NL}, \nu_s)\,f_{\rm PBH}|\le 0.0327$ self-consistently at every candidate $f_{\rm PBH}$ yields **`W_max = 1.00` everywhere** for `B_broad_pert`, `B_twoscale_lin_FIRAS`, and `B_nonpert_FIRAS_isocurv` (verified up to $\nu_l\le 7.0$, and even under step evaporation without external astro bounds!).
2. **Scale-dependent local non-Gaussianity ($f_{\rm NL}(k_{\rm CMB})=0$):**
   If $f_{\rm NL}$ vanishes on CMB scales and switches on only at $k\ge k_{\min}\gg k_{\rm CMB}$ (e.g. from a localized ultra-slow-roll / sharp-transition feature, noting `2103.16369`'s caveat that decoupling CMB and PBH scales in single-field inflation is fine-tuned), the Planck isocurvature bound is bypassed. Even then, continuous evaporation + Eridanus II & wide binaries cap `B_scaledep_FIRAS_hl` at `4.04` ($10^{-10}$), `10.80` ($10^{-9}$), `5.42` ($10^{-8}$), `5.47` ($10^{-7}$), `3.53` ($2\times 10^{-6}$), `2.51` ($10^{-4}$), and `1.00` ($\ge 5\times 10^{-3}\,M_\odot$) (all with $\ge 2\times 10^4$ independent patches inside the Milky Way's Lagrangian volume); adding Agius+24 CMB accretion caps it at `1.00`–`2.20`; and PIXIE ($\mu\le 3\times 10^{-8}$) or Voyage2050 ($\mu\le 1.9\times 10^{-9}$) drives it to **`1.00` everywhere**. Moreover, attaining the `10.80` / `5.47` / `3.53` FIRAS ceiling requires large short-scale non-Gaussianity $|f_{\rm NL}|\gtrsim 10$ (`diagnostics_extension.json`): capping $|f_{\rm NL}|\le 2.5$ (canonical sharp-transition single-field USR $f_{\rm NL}=5/2$, Namjoo et al. 2013 `1210.3692`; Cai et al. 2018 `1805.03639`) reduces `B_scaledep_FIRAS_hl` to `1.72` ($10^{-10}$), `1.00` ($10^{-9}\text{--}10^{-8}$), `1.48` ($10^{-7}$), `1.35` ($2\times 10^{-6}$), `1.31` ($10^{-4}$), and `1.00` ($\ge 5\times 10^{-3}\,M_\odot$) with no CMB accretion limit applied (and `1.72, 1.00, 1.00, 1.29, 1.00, 1.00, 1.00, 1.00` with Agius+24 CMB accretion); $|f_{\rm NL}|\le 5$ gives `3.44, 3.93, 1.00, 2.36, 2.86, 2.46, 1.00, 1.00` (already saturating the Agius+24 ceiling `2.04, 2.20, 1.00, 1.73, 1.97, 1.80`).

---

## 4. Benchmarks (All Passed)

Regenerated directly via `solve_pc004941.py --benchmarks-only` (`benchmarks.json`):

| Benchmark | Quantity | Computed | Published | Match |
|---|---|---:|---:|---|
| **B1 (`2607.09918`)** | $\Gamma(r_\odot)$, $10^6, 10^7\,M_\odot$ [Myr$^{-1}$] | $2.889\times 10^{-3},\;1.221\times 10^{-2}$ | $2.9\times 10^{-3},\;1.2\times 10^{-2}$ | $-0.4\%,\,+1.8\%$ |
| | $\bar\Gamma$ ($10^6, 10^7\,M_\odot$) [Myr$^{-1}$] | $4.84\times 10^{-4},\;1.96\times 10^{-3}$ | $4.8\times 10^{-4},\;1.9\times 10^{-3}$ | $+0.9\%,\,+3.3\%$ |
| | LMC $\langle f_{\rm sm}\rangle_{\rm LOS}$ ($10^6, 10^7$) | $0.4863,\;0.9174$ | $0.486,\;0.917$ | $<0.1\%$ |
| | SMC $\langle f_{\rm sm}\rangle_{\rm LOS}$ ($10^6, 10^7$) | $0.4890,\;0.9261$ | $0.489,\;0.926$ | $<0.1\%$ |
| **B2 (`2208.01683`)** | $f_{\rm PBH}\in\{0.1,1\}$, $M\in\{1,10,30\}\,M_\odot$ | all 6 excluded | all 6 excluded | max gap $0.008$ |
| **B3 (`2610.30510`)** | OGLE-HC bench/stress $W_{\rm pub}$ ($2\times 10^{-6}$, $30\,\mathrm{pc}$) | $3.81,\;6.56$ | $3.44,\;6.03$ | $+10.8\%,\,+8.7\%$ |
| | $0.2\,\mathrm{pc}$ / $200\,\mathrm{pc}$ vs $30\,\mathrm{pc}$ shift | $+3.3\%,\;-19.6\%$ | $+3.4\%,\;-12.5\%$ | matches sign & trend |
| | OGLE-20yr ($5\times 10^{-3}\,M_\odot$) weakening | $+16.7\%$ | $\le 16.4\%$ | $+0.3\,\mathrm{pp}$ |
| **B4 (Smooth limit)** | $W(R_{\rm cl}=10^5\,\mathrm{pc})$, $S_{\rm coll}(f_{\rm cl}=0)$ | $1.0000,\;1.0000$ | $1,\;1$ | exact |
| **B5 (`2502.01617`)** | Table 1 bias $b_1$ (`Q_S1, Q_S2, Q_L1, Q_L2`) | $17.3,\;86.7,\;14.8,\;65.3$ | $18,\;80,\;15,\;63$ | $-3.9\%$ to $+8.4\%$ |

---

## 5. Grid Convergence & Sightline-Resolved Sensitivity Summary

### 3-Level Grid Convergence (`sightline_resolved.json`, `(0.20,0.30) -> (0.10,0.15) -> (0.05,0.075)`)
- **`A_headline`:**
  - $10^{-10}\,M_\odot$: `[4.185, 4.185, 4.185]` (finest diff **$0.000\%$**)
  - $10^{-9}\,M_\odot$: `[11.366, 11.366, 11.366]` (finest diff **$0.000\%$**)
  - $10^{-7}\,M_\odot$: `[6.382, 6.429, 6.487]` (finest diff **$0.907\%$**)
  - $2\times 10^{-6}\,M_\odot$: `[3.876, 3.876, 3.904]` (finest diff **$0.712\%$**)
  - $10^{-4}\,M_\odot$: `[2.507, 2.507, 2.511]` (finest diff **$0.164\%$**)
- **`A_CMB_Agius24`:**
  - $10^{-9}\,M_\odot$: `[2.642, 2.642, 2.723]` (finest diff $3.05\%$, narrow cusp near $M_{\rm cl}\approx 28\,M_\odot$)
  - $2\times 10^{-6}\,M_\odot$: `[2.027, 2.028, 2.028]` (finest diff **$0.001\%$**)

### Local 2D Fine-Box Continuous-Grid Polish (`diagnostics_extension.json`, `dlogM=0.01, dlogR=0.015`)
Scanning a local $41\times 35$ fine box ($\pm 0.20\,\mathrm{dex}$ in $M_{\rm cl}$, $\pm 0.25\,\mathrm{dex}$ in $R_{\rm cl}$) around each Table 2 optimum quantifies the residual continuous-grid discretization error:
- **`A_headline`:** $10^{-10}$ (`4.18 -> 4.19`, $+0.08\%$), $3.16\times 10^{-10}$ (`8.99 -> 9.00`, $+0.13\%$), $10^{-9}$ (`11.37 -> 11.46`, $+0.84\%$), $2\times 10^{-6}$ (`3.88 -> 3.93`, $+1.30\%$), and $10^{-4}\,M_\odot$ (`2.51 -> 2.51`, $+0.17\%$) are converged within $\le 1.3\%$; at $10^{-8}$ (`5.78 -> 6.16`, $+6.70\%$, $M_{\rm cl}=395.5\,M_\odot$) and $10^{-7}\,M_\odot$ (`6.43 -> 6.67`, $+3.70\%$, $M_{\rm cl}=2224\,M_\odot$), the surviving-mass cusp $M_{\rm cl}S=318.2\,M_\odot$ shifts the initial mass above the $318.2\,M_\odot$ knot.
- **`A_CMB_Agius24`:** $10^{-10}$ (`2.09 -> 2.11`, $+0.67\%$), $3.16\times 10^{-10}$ (`3.57 -> 3.66`, $+2.48\%$), $10^{-9}$ (`2.64 -> 2.74`, $+3.83\%$, $M_{\rm cl}=29.3\,M_\odot$), $10^{-8}$ (`1.20 -> 1.21`, $+1.03\%$), $10^{-7}$ (`1.82 -> 1.82`, $+0.02\%$), and $2\times 10^{-6}\,M_\odot$ (`2.03 -> 2.03`, $+0.07\%$).

### Sightline-Resolved Sensitivity Table Around `A_headline` (`sensitivity_table.csv` & `extra_checks.json`)

| Parameter Varied (around `A_headline`, no CMB accretion unless noted) | $10^{-10}$ | $10^{-9}$ | $10^{-8}$ | $10^{-7}$ | $2\times 10^{-6}$ | $10^{-4}$ | $5\times 10^{-3}$ | $1$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`A_headline` (`spitzer_linear`, Eri II+WB, no CMB acc)** | **4.18** | **11.37** | **5.78** | **6.43** | **3.88** | **2.51** | **1.13** | **1.02** |
| Evap: `exp` / `spitzer_constE` | 4.18 / 4.19 | 11.37 / 11.36 | 5.92 / 5.18 | 6.71 / 6.17 | 3.91 / 3.53 | 2.51 / 2.42 | 1.13 | 1.02 |
| Evap: `dl14` prefactor / `core_collapse` | 4.19 / 4.17 | 11.39 / 11.36 | 5.02 / 4.24 | 5.75 / 6.62 | 3.54 / 3.53 | 2.42 / 2.38 | 1.13 | 1.02–1.03 |
| Evap: `step` (unphysical, with Eri II+WB) | 4.17 | 11.36 | 6.74 | 20.06 | 7.86 | 2.57 | 1.14 | 1.03 |
| Fixed $f_{\rm cl}=1$ (`A_headline_fcl1`) | 3.84 | 11.23 | 5.78 | 6.39 | 3.85 | 2.46 | 1.13 | 1.02 |
| Ly-$\alpha$: $60\,M_\odot$ (`1903.10509`) | 4.18 | 11.37 | 5.78 | 6.43 | 3.88 | 1.54 | 1.02 | 1.00 |
| UFD radius cutoff $30\,\mathrm{pc}$ / WB cutoff $10\,\mathrm{pc}$ | 4.18 | 11.37 | 5.78 | 6.43 | 3.88 | 2.51 | 1.11 / 1.13 | 1.02 |
| Single-galaxy Eri II incredulity turnover ($>1.16\times 10^4\,M_\odot$) | 4.18 | 11.37 | 5.78 | 7.84 | 11.67 | 2.96 | 1.15 | 1.02 |
| Collisions: assembly-calibrated (`2607.09918`) | 4.18 | 11.37 | 5.78 | 6.43 | 3.88 | 2.51 | 1.13 | 1.02 |
| OGLE-20yr `strict` | 4.18 | 11.23 | 5.78 | 6.43 | 3.88 | 2.51 | 1.33 | 1.15 |
| Finite-lens `re_factor`: `0.5` / `2.0` / `5.0` (`extra_checks.json`) | 4.20–4.17 | 11.44–11.39 | 4.20 / 6.75 / 6.76 | 4.93 / 8.48 / 13.19 | 3.53 / 4.85 / 7.20 | 2.38 / 2.57 / 2.59 | 1.13–1.24 | 1.02 |
| **CMB acc (`Agius24`, $c_s=4.4$)** / **`Serpico20`** | **2.09 / 2.19** | **2.64 / 2.66** | **1.20 / 1.22** | **1.82** | **2.03** | **1.83** | **1.10** | **1.02** |
| **CMB acc (`Agius24`, $v_{\rm eff}=9.1$)** / **`AHK17` (bare)** | 2.09 / 4.18 | 2.64 / 11.37 | 1.20 / 5.78 | 2.34 / 4.08 | 2.95 / 2.03 | 2.38 / 1.83 | 1.13 / 1.10 | 1.02 |
| Unconstrained `A_lin_noext` / `A_step_noext` (no Eri II/WB/CMB) | 15.97 / 15.98 | 49.82 / 49.92 | 27.65 / 28.11 | 29.68 / 127.67 | 12.03 / 97.46 | 2.96 / 8.91 | 1.15 / 1.16 | 1.02 / 1.03 |

---

## 6. Key Limitations, Weakest Steps & Still-Open Items

1. **Collective CMB accretion onto compact planetary-PBH clusters ($R_{\rm cl}\ll R_{\rm Bondi}$):** At $z=600$ ($\rho_b=1.349\,M_\odot\,\mathrm{pc}^{-3}$, $T_{\rm CMB}=1638\,\mathrm{K}$, $c_s\simeq 4.4\,\mathrm{km\,s^{-1}}$, $t_{\rm age}=1.08\times 10^6\,\mathrm{yr}$), all compact `A_headline` optima ($10^{-10}\text{--}10^{-4}\,M_\odot$) sit deep inside their collective Bondi radius ($R_{\rm Bondi}/R_{\rm cl} = 4.1\times 10^2\text{--}1.6\times 10^4$, `diagnostics_extension.json`). Although individual PBH Bondi radii inside the virialized cluster are microscopic ($r_{B,i}/d_{\rm PBH} = N_{\rm cl}^{-2/3} \sim 5\times 10^{-9}\text{--}6\times 10^{-7}$, single-crossing capture fraction $1/N_{\rm cl}\sim 3\times 10^{-13}\text{--}5\times 10^{-10}$), the cluster's collective potential well has virial speeds $v_c = 89\text{--}558\,\mathrm{km\,s^{-1}}$ ($T_{\rm vir}=2.9\times 10^5\text{--}1.1\times 10^7\,\mathrm{K}$, dynamical times $t_{\rm dyn}=1.2\text{--}26\,\mathrm{yr}$), ionized inverse-Compton cooling time $t_{\rm Comp}=35.8\,\mathrm{yr}\ll t_{\rm age}$, collective gravitational-binding radiative efficiency $\epsilon_{\rm grav}=(v_c/c)^2 = 8.8\times 10^{-8}\text{--}3.5\times 10^{-6}$ (approaching spherical-BH bremsstrahlung efficiency at $10^{-5}\text{--}10^{-4}\,M_\odot$ purely from infall into the cluster well without reaching a PBH horizon), and Bondi gas accumulation $\Delta M_{\rm gas}(\lambda=0.1)/M_{\rm cl} = 1.3\times 10^{-4}\text{--}7.7\times 10^{-2}$. Because radiative-hydrodynamic simulations of cooling, gas settling, and feedback inside a planetary-PBH cluster do not yet exist, we bracket the true bound between `A_headline` (no collective CMB accretion limit applied, peak `11.37`) and `A_CMB_Agius24` / `A_CMB_Serpico20` (single-IMBH Planck limit applied for $R_{\rm cl}<R_{\rm Bondi}$, peak `3.57`–`3.83` at $3.16\times 10^{-10}\,M_\odot$ and $\le 2.03$–$2.95$ for $M_{\rm PBH}\ge 10^{-7}\,M_\odot$).
2. **High-mass dynamical heating extrapolation ($M_{\rm cl}>1.16\times 10^4\,M_\odot$):** Above the Eridanus II digitized table edge, `A_headline` retains a flat floor ($f\le 3.17\times 10^{-3}$) reflecting the combined 10-UFD ensemble (`1605.03665` §3.2) and Segue 1 (`1704.07368`). If only single-galaxy Eridanus II with its Poisson incredulity turnover ($f\sim 3 M_{\rm cl}/1.2\times 10^7\,M_\odot$) is imposed without CMB accretion, $W_{\max}(2\times 10^{-6}\,M_\odot)$ rises from `3.88` to `11.67` (`ufd_poisson_turn`).
3. **Extended-lens microlensing near $R_{\rm cl}\sim (0.3\text{--}5)R_E(x)$:** Full ray-tracing magnification maps and survey template injections (`2007.12697`, `2603.23412`) are approximated here by the sharp local sightline transition at $R_E(x)$ (tested via `re_factor` $\in [0.5, 5.0]$ in `extra_checks.json`).
4. **Full $N$-body / Fokker-Planck evolution & CDM dresses:** Gravothermal core collapse, dynamical friction, baryonic disk potentials, CDM dresses for $f_{\rm PBH}<1$, and distant-encounter collisions ($b>4.3 r_h$ beyond `2607.09918`) remain open.
5. **Non-perturbative inflationary cluster mass functions & scale-dependent $f_{\rm NL}$:** `B_scaledep_FIRAS_*` uses a heuristic peak-background-split ceiling with non-perturbative short-mode $f_{\rm NL}\simeq 52.7$ and requires $f_{\rm NL}$ to vanish on CMB scales (`2103.16369` notes this is fine-tuned). Full stochastic-inflation / excursion-set mass functions remain open.
6. **Monochromatic PBHs & separate survey thresholds:** Joint multi-survey likelihood posteriors, quasar microlensing (`2409.04534`), and extended PBH/cluster mass functions remain open.

---

## 7. Exact Reproduction Commands

```bash
# 1. Authoritative sightline-resolved solver (all Branch A headline + CMB + sensitivities
#    + rate/tau + 3-level convergence + exact paired Branch B + GW/Bondi diagnostics)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u sightline_resolved.py

# 2. All 5 published physics benchmarks -> benchmarks.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u solve_pc004941.py --benchmarks-only

# 3. Broad-spectrum compaction check, midpoint Branch B cross-check, & re_factor sweep
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u branch_b_and_checks.py

# 4. Extension diagnostics: z=600 accretion thermodynamics, 2D local polish, & USR |f_NL| caps
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u diagnostics_extension.py
```

*(Single-to-two CPU cores, `<1 GB` RAM; all tables and JSON files in this folder are reproduced directly from these four commands.)*
