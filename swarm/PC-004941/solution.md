# PC-004941 — Extremal Upper Envelope on Microlensing Weakening from Non-Poissonian PBH Clustering

- **Problem ID:** `PC-004941`
- **Draft Verdict:** `result` (semi-analytic upper bound / extremal envelope across $M_{\rm PBH} \in [10^{-10}, 10^2]\,M_\odot$, with all modeling variants, caveats, and sensitivity bands explicitly tabulated; no `result.json` written yet pending independent verification)
- **Standalone Scripts:** [solve_pc004941.py](file://solve_pc004941.py) (benchmarks, midpoint grid convergence, midpoint Branch A, `B_broad_pert`, sensitivity sweep), [branch_b_and_checks.py](file://branch_b_and_checks.py) (exact-paired midpoint Branch B + finite-lens-size `re_factor` + strict wide-all-surveys + GW-capture), and [sightline_resolved.py](file://sightline_resolved.py) (**authoritative** sightline-integrated $R_E(x)$ Branch A & paired Branch B + exact `24*sqrt(2)` GW capture + $z=600$ collective CMB Bondi diagnostics)
- **Data Directory:** `submission/PC-004941/data/` (`tkachev2026_data.json` extracted from the vector SVGs of `arXiv:2607.09918v1`, plus digitized curves from `bradkav/PBHbounds`: `OGLE.txt`, `OGLE-highcadence.txt`, `HSC.txt`, `EROS.txt`, `Microlensing-LongDuration.txt`, `SNe.txt`, `UFdwarfs.txt`, `WideBinaries.txt`, `FRB-Leung2022.txt`)
- **Output Tables:** **`sightline_resolved.{csv,json}` (authoritative)**, `benchmarks.json`, `branch_b_exact.{csv,json}`, `extra_checks.json`, plus midpoint-switch baseline/sensitivity tables `wmax_envelope.csv`, `sensitivity_table.csv`, `results_summary.json` (flagged where superseded; see §§2, 5)

---

## 1. Executive Summary

We compute a **conditional semi-analytic upper-bound envelope** on the microlensing weakening factor
$$W_{\max}(M_{\rm PBH}) \equiv \max\left\{1,\;\sup_{(M_{\rm cl}, R_{\rm cl}, f_{\rm cl})\in\mathcal{A}(M_{\rm PBH})} \frac{f_{\rm PBH}^{\max,\mathrm{clustered}}(M_{\rm PBH}; M_{\rm cl}, R_{\rm cl}, f_{\rm cl})}{f_{\rm PBH}^{\max,\mathrm{smooth}}(M_{\rm PBH})}\right\}$$
for monochromatic PBHs across $M_{\rm PBH} \in [10^{-10}, 10^2]\,M_\odot$, jointly modeling:
1. Two-body evaporation, Galactic Jacobi tidal truncation, disk shocking, and cluster–cluster collisional disruption calibrated to `arXiv:2607.09918` (Tkachev & Pilipenko 2026);
2. **Sightline-resolved** per-survey compact-vs-wide lensing integration ($f_{\rm comp}^{\rm survey}(M_{\rm cl}, R_{\rm cl}) = \sum_k w_k \Theta(R_E^{\rm survey}(x_k)-R_{\rm cl})$ plus masked wide $N_{\rm eff,W}$ on the complementary $R_{\rm cl}\ge R_E(x_k)$ nodes; replacing our initial midpoint $x=0.5$ binary switch after independent audit `#73`!) across OGLE-III+IV high-cadence (`2410.06251`), OGLE-III+IV 20-yr (`2403.02386`, relaxed Cautun fiducial), EROS-2 (`astro-ph/0607207`), Subaru-HSC M31 (`1701.02151` / `2007.12697`), Type Ia SNe lensing (`1712.02240`), and VLBI radio millilensing (`astro-ph/0101328`);
3. Ly-$\alpha$ forest shot-noise constraint ($f_{\rm eff} M_{\rm cl} \le 860\,M_\odot$ fiducial from `2508.04767` / `2610.30510`; sensitivity from $60\,M_\odot$ `1903.10509` / `2208.01683` to $2000\,M_\odot$);
4. For Branch B (single-field local non-Gaussian inflation), COBE/FIRAS CMB $\mu$- and $y$-distortion limits (`2502.01617`, `2103.16369`).

### Core Finding (Two-Regime Dichotomy — Authoritative Sightline-Resolved Envelope)

- **Stellar-to-substellar masses ($M_{\rm PBH} \gtrsim 5\times 10^{-3}\,M_\odot$):** **No substantial weakening survives in any clean model.** In unrestricted sightline-resolved Branch A, $W_{\max} \le 1.15$ at $5\times 10^{-3}$ and $10^{-2}\,M_\odot$, **$1.03$** at $1\,M_\odot$ (`1.02` linear evap), and **$1.01$** at $30$–$100\,M_\odot$ (**$1.00$** for RD-collapse `2208.01683` at $M\ge 1\,M_\odot$, and **$1.00$** in all Branch B variants!).
- **Planetary-to-sub-Earth masses ($10^{-10} \le M_{\rm PBH}/M_\odot \lesssim 10^{-3}$):** **A compact-cluster envelope opens in Branch A, strongly bounded by sightline geometry AND evaporation physics:**
  - **Strict step vs continuous evaporation bracket (never quote `step` alone!):** At $M_{\rm PBH}=2\times 10^{-6}\,M_\odot$, exact sightline integration (eliminating the near/far halo wide-lens tails where $R_E(x)\to 0$) cuts $W_{\max}$ from the midpoint approximation `209.02` down to **`97.46`** under strict step evaporation (`t_ev/t0 = 1.0015`, `f_comp^LMC = 0.983`, `OGLE-HC` binding on the remaining `1.7%` wide tail!), **`23.00`** under gravothermal core-collapse gating ($t_{\rm cc}\simeq 0.11\,t_{\rm ev}$), and **`11.73`** (`exp: 11.83`) under continuous evaporation (`spitzer_linear`, `M_cl = 4.77e4 M_sun`, `t_ev/t0 = 26.1`). Note the midpoint `A_fid@2e-6` optimum (`3275 M_sun, 2.79e-3 pc, t_ev/t0=4.20`) would leak $f_{\rm sm}=0.0625$ under continuous evaporation, violating `OGLE-HC` by **$50\times$**.
  - **True Branch A peak shifts under sightline resolution:** Under `evap_step`, the peak shifts from $2\times 10^{-6}$ to **$10^{-7}\,M_\odot$ (`W = 126.56` step, `97.14` core collapse, `27.52` linear evap)**; under continuous `evap_linear`, it peaks at **$10^{-9}\,M_\odot$ (`49.37`, `M_cl = 3270 M_sun`, `f_comp^LMC = f_comp^M31 = 1.000`, `t_ev/t0 = 98.6`)**!
  - **Ly-$\alpha$ threshold & external dynamical bounds:** Murgia et al. (2019) $60\,M_\odot$ cuts `A_fid_step` to `12.74` at $2\times 10^{-6}$ (`39.87` at $10^{-7}$, `16.05` at $10^{-9}$); adding Eridanus II UFD heating (`1605.03665`) + wide binaries (`1406.5169`) collapses it to **`7.84`** at $2\times 10^{-6}$, **`20.06`** at $10^{-7}$, **`10.76`** at $10^{-9}$, and **`3.48`** at $10^{-10}\,M_\odot$!
  - **Wide-only restriction ($R_{\rm cl}\ge \max_x R_E^{\rm M31}(x)$):** collapses $W_{\max}(2\times 10^{-6}\,M_\odot)$ to **`3.47`** (matching `2610.30510`) and $W_{\max}(\le 10^{-8}\,M_\odot)$ to **`1.00`**.
  - **Critical untested cosmological caveat — collective CMB Bondi accretion:** All compact-cluster optima sit deep inside their collective Bondi radius at $z\sim 600$ ($c_s\sim 4.4\,\mathrm{km\,s^{-1}}$): $R_{\rm Bondi}/R_{\rm cl} = 1.49\times 10^3$ (`step`) / $2.53\times 10^3$ (`linear`) at $2\times 10^{-6}\,M_\odot$, $1.85\times 10^3$–$2.98\times 10^3$ at $10^{-4}$, $6.47\times 10^4$ (`step`) / $4.09\times 10^3$ (`linear`) at $10^{-9}$, and $3.64\times 10^5$ / $1.63\times 10^4$ at $10^{-10}\,M_\odot$ (see §6).
- **Retraction of midpoint `wide_LMC_compact_M31` window ($M_{\rm PBH}\le 3\times 10^{-9}\,M_\odot$):** Along the MW+M31 halo profile, `67.3%` of M31 optical depth lies at $x>0.90$ and `18.6%` at $x<0.10$ (`5.4%` in $0.2<x<0.8$). The old midpoint optima (`M_cl=1965.5, R_cl=8.51e-3 pc` at $10^{-9}$; `0.0973 M_sun, 5.99e-5 pc` at $10^{-10}$) had **`0.0%` compact sightline fraction**, and even shrinking to $R_E^{\rm LMC}(0.5)^+$ leaves `83.1%` of M31 rate (`51.2%` of $\tau$) wide, capping `wide_LMC_compact_M31` at $W\le 1.20$ (rate) / $1.95$ ($\tau$). Our **sightline-resolved** optima at $10^{-10}, 10^{-9}, 10^{-8}\,M_\odot$ (`15.75, 49.37, 27.36`) instead achieve **`f_comp^LMC = f_comp^M31 = 1.000`** using $M_{\rm cl}=3270\,M_\odot$ at $R_{\rm cl}=2.0\times 10^{-6}$–$4.5\times 10^{-5}\,\mathrm{pc}$ (or $4.5\times 10^{-5}$–$5.0\times 10^{-4}\,\mathrm{pc}$ under `evap_linear`, where `A_ext_astro@1e-9` drops from midpoint `77.75` to **`10.76`**).
- **Branch B (single-field local non-Gaussian inflation + COBE/FIRAS $\mu, y$ distortions):**
  - **Broad flat spectrum (`2502.01617`, exact compaction-function bias, $\mu \le 4.7\times 10^{-5}$):** **`W_max = 1.00` everywhere on $[10^{-10}, 10^2]\,M_\odot$** (at looser Fixsen $\mu\le 9\times 10^{-5}$, midpoint gives `24.06` at $10^{-10}$ only, bounded $\le 15.75$ under sightline resolution).
  - **Two-scale spectrum in linear clustering regime ($\xi_0 \le 1$, `2103.16369`):** **`W_max = 1.00` everywhere on $[10^{-10}, 10^2]\,M_\odot$**.
  - **Non-perturbative rare-patch tail ceiling (authoritative sightline-resolved paired model):** Under COBE/FIRAS ($\mu\le 4.7\times 10^{-5}$), `B_nonpert_FIRAS_4p7e5` drops from midpoint `201.43` to **`62.01`** at $2\times 10^{-6}\,M_\odot$ (**`10.87`** under continuous `evap_linear`!), `14.55` at $10^{-10}$, `47.53` (`45.61` linear) at $10^{-9}$, `25.28` at $10^{-8}$, `6.39` (`2.72` linear) at $10^{-4}$, and **`1.00`** for $M_{\rm PBH}\ge 5\times 10^{-3}\,M_\odot$. Imposing **either** Planck isocurvature $|f_{\rm NL}|\le 1$ (`2103.16369`) **or** PIXIE ($\mu\le 3\times 10^{-8}$) caps $W_{\max}(2\times 10^{-6})$ at **`<= 2.68`** (`1.00` at $10^{-8}$); Voyage2050 ($\mu\le 1.9\times 10^{-9}$) caps it at **`<= 1.22`** (`1.00` at $10^{-9}, 10^{-8}$).

---

## 2. Headline $W_{\max}(M_{\rm PBH})$ Table (Authoritative Sightline-Resolved)

All Branch A entries and exact paired Branch B entries (`B_lin`, `B_np_FIRAS`, `B_np_lin`) are from [sightline_resolved.csv](file://sightline_resolved.csv) (`dlogM=0.10, dlogR=0.15` with exact sightline-transition & evaporation ridges; rate-weighted and $\tau$-weighted results agree to 2 decimal places at all 7 tested masses!). `B_broad` is from `wmax_envelope.csv` (`1.00` everywhere). `B_np_fNL1`, `B_np_PIXIE`, `B_np_Voy` report the strict mathematical upper-bound ceiling $\min(W_{\rm mid}^{\rm exact}, W_{\rm FIRAS}^{\rm SR})$ combining `branch_b_exact.csv` and `sightline_resolved.csv` (see §7 provenance note).

| $M_{\rm PBH}/M_\odot$ | $f_{\rm sm}^{\rm best}$ | `A_fid` (step) | `A_evap_lin` | `A_cc` | `A_murgia60` | `A_ext_astro` | `A_RD_coll` | `A_wide_ALL` | `B_broad` / `B_lin` | `B_np_FIRAS` | `B_np_lin` | `B_fNL1` (ub) | `B_PIXIE` (ub) | `B_Voy` (ub) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.0\times 10^{-10}$ | $1.76\times 10^{-2}$ | **15.75** | **15.75** | 15.75 | 5.18 | 3.48 | 15.75 | 1.00 | 1.00 / 1.00 | 14.55 | 14.55 | $\le$14.55 | $\le$14.55 | $\le$14.55 |
| $3.2\times 10^{-10}$ | $7.04\times 10^{-3}$ | **37.74** | **37.74** | 37.74 | 12.27 | 8.68 | 37.74 | 1.00 | 1.00 / — | — | — | — | — | — |
| $1.0\times 10^{-9}$ | $5.38\times 10^{-3}$ | **49.37** | **49.37** | 49.37 | 16.05 | 10.76 | 49.37 | 1.00 | 1.00 / 1.00 | 47.53 | 45.61 | $\le$47.53 | $\le$47.53 | 1.00 |
| $3.2\times 10^{-9}$ | $6.31\times 10^{-3}$ | **42.08** | **42.08** | 42.08 | 13.68 | 9.68 | 42.08 | 1.00 | 1.00 / — | — | — | — | — | — |
| $1.0\times 10^{-8}$ | $9.71\times 10^{-3}$ | **27.36** | **27.36** | 27.36 | 9.39 | 6.30 | 27.36 | 1.00 | 1.00 / 1.00 | 25.28 | 25.28 | 1.00 | 1.00 | 1.00 |
| $1.0\times 10^{-7}$ | $2.08\times 10^{-3}$ | **126.56** | **27.52** | 97.14 | 39.87 | 20.06 | 126.56 | 2.72 | 1.00 / — | — | — | — | — | — |
| $2.0\times 10^{-6}$ | $1.26\times 10^{-3}$ | **97.46** | **11.73** | 23.00 | 12.74 | 7.84 | 97.46 | 3.47 | 1.00 / 1.00 | 62.01 | 10.87 | $\le$2.68 | $\le$2.68 | $\le$1.22 |
| $1.0\times 10^{-5}$ | $1.36\times 10^{-3}$ | **35.14** | **7.34** | 10.55 | 5.90 | 3.86 | 35.14 | 3.33 | 1.00 / — | — | — | — | — | — |
| $1.0\times 10^{-4}$ | $2.00\times 10^{-3}$ | **8.91** | **2.89** | 2.89 | 1.63 | 2.30 | 8.91 | 2.75 | 1.00 / 1.00 | 6.39 | 2.72 | $\le$2.09 | $\le$2.50 | $\le$1.21 |
| $1.0\times 10^{-3}$ | $3.79\times 10^{-3}$ | **2.00** | **1.98** | 2.00 | 1.26 | 1.83 | 2.00 | 2.00 | 1.00 / — | — | — | — | — | — |
| $5.0\times 10^{-3}$ | $6.36\times 10^{-3}$ | **1.15** | **1.15** | 1.15 | 1.01 | 1.13 | 1.15 | 1.15 | 1.00 / 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| $1.0\times 10^{-2}$ | $6.59\times 10^{-3}$ | **1.15** | **1.14** | 1.15 | 1.01 | 1.12 | 1.15 | 1.15 | 1.00 / — | — | — | — | — | — |
| $2.5\times 10^{-1}$ | $1.48\times 10^{-2}$ | **1.04** | **1.03** | 1.04 | 1.00 | 1.03 | 1.03 | 1.04 | 1.00 / — | — | — | — | — | — |
| $1.0\times 10^{0}$ | $1.68\times 10^{-2}$ | **1.03** | **1.02** | 1.03 | 1.00 | 1.02 | 1.00 | 1.03 | 1.00 / 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| $3.0\times 10^{1}$ | $2.07\times 10^{-2}$ | **1.01** | **1.01** | 1.01 | 1.00 | 1.01 | 1.00 | 1.01 | 1.00 / — | — | — | — | — | — |
| $1.0\times 10^{2}$ | $3.16\times 10^{-2}$ | **1.01** | **1.00** | 1.00 | 1.00 | 1.01 | 1.00 | 1.01 | 1.00 / — | — | — | — | — | — |

*(Note on flagged/superseded files: `A_evap_exp` matches `A_evap_linear` within `0.10` everywhere (`11.83` at `2e-6`, `2.96` at `1e-4`). Flagged static Toshchenko et al. (2026, `arXiv:2603.23412`) non-PLPS sensitivity `A_wide_nonPLPS_M5` ($g_{\rm PBH}=0.93$, calibrated only at $4\times 10^4\,M_\odot$, $1\,\mathrm{pc}$, power-law $[10^{-4},10^2]\,M_\odot$, $D_l=25\,\mathrm{kpc}$) is retained separately in `wmax_envelope.csv` (`26.40` at `2e-6`, `8.64` at `1.0`, `M1` $g=0.60$: `6.92`, `2.43`) and is NOT part of the clean baseline. Also note `wmax_envelope.csv` retains two superseded unpaired Branch B columns, and `sensitivity_table.csv` rows `B_np_firas_9e5`, `B_np_pixie_3e8`, `B_np_pert_0p3`, `B_np_pert_3p0` plus `results_summary.json["sensitivity"]` / `["branch_b_max_Mcl_diagnostics"]` reflect that superseded unpaired midpoint run — e.g. showing `209.02` for PIXIE instead of `<=2.68`! Use `branch_b_exact.csv` for paired midpoint and `sightline_resolved.csv` for authoritative sightline-resolved values.)*

**Sightline-resolved optimum parameters (`sightline_resolved.json`):**
- `A_fid_step`: $10^{-10}$ ($M_{\rm cl}=3270\,M_\odot$, $R_{\rm cl}=2.00\times 10^{-6}\,\mathrm{pc}$, $f_{\rm comp}^{\rm LMC/M31}=1.000/1.000$, $t_{\rm ev}/t_0=1.08$, $f_{\rm cl}=0.95$, `Lya`); $10^{-9}$ ($3270\,M_\odot$, $1.12\times 10^{-5}\,\mathrm{pc}$, `1.000/1.000`, $t_{\rm ev}/t_0=1.56$, $f_{\rm cl}=0.99$); $10^{-8}$ ($3270\,M_\odot$, $4.47\times 10^{-5}\,\mathrm{pc}$, `1.000/1.000`, $t_{\rm ev}/t_0=1.35$, $f_{\rm cl}=0.99$); $2\times 10^{-6}$ ($6000\,M_\odot$, $8.92\times 10^{-4}\,\mathrm{pc}$, `0.983/0.965`, $t_{\rm ev}/t_0=1.0015$, `OGLE_HC`); $10^{-4}$ ($4.75\times 10^4\,M_\odot$, $5.71\times 10^{-3}\,\mathrm{pc}$, `0.735/0.318`, $t_{\rm ev}/t_0=1.0015$, `OGLE_HC`); $5\times 10^{-3}$ ($1.19\times 10^5\,M_\odot$, $5.09\times 10^{-2}\,\mathrm{pc}$, `0.000/0.011`, `OGLE_20yr`); $1.0$ ($4.75\times 10^4\,M_\odot$, $1.71\,\mathrm{pc}$, `0.000/0.000`, `OGLE_20yr`).
- `A_evap_linear`: $10^{-9}$ ($3270\,M_\odot$, $1.78\times 10^{-4}\,\mathrm{pc}$, `1.000/1.000`, $t_{\rm ev}/t_0=98.6$, `Lya`); $2\times 10^{-6}$ ($4.77\times 10^4\,M_\odot$, $4.19\times 10^{-3}\,\mathrm{pc}$, `0.882/0.318`, $t_{\rm ev}/t_0=26.1$, `OGLE_HC`); $10^{-4}$ ($1.50\times 10^5\,M_\odot$, $1.12\times 10^{-2}\,\mathrm{pc}$, `0.673/0.318`, $t_{\rm ev}/t_0=4.62$, `Lya`); $5\times 10^{-3}$ ($1.19\times 10^5\,M_\odot$, $0.708\,\mathrm{pc}$, `0.000/0.000`, `Lya`); $1.0$ ($9.49\times 10^4\,M_\odot$, $11.2\,\mathrm{pc}$, `0.000/0.000`, $f_{\rm cl}=0.5$, `OGLE_20yr`).

---

## 3. Physics Model & Exact Equations

### 3.1 Dynamical Evolution to $z=0$
For each cluster $(M_{\rm cl}, R_{\rm cl})$ with $N_{\rm cl} = M_{\rm cl}/M_{\rm PBH} \ge 3$ and $R_{\rm cl} > 3 R_S(M_{\rm cl}) = 6GM_{\rm cl}/c^2$:
1. **Two-body evaporation:** Fiducial Binney & Tremaine (2008) / Spitzer (1987) timescale
   $$t_{\rm ev} = 136\,t_{\rm rh} = \frac{18.77\,N_{\rm cl}}{\ln(0.4\,N_{\rm cl})}\sqrt{\frac{R_{\rm cl}^3}{G M_{\rm cl}}}.$$
   Fiducial upper-bound survival is $S_{\rm ev} = \Theta(t_{\rm ev}-t_0)$ ($t_0=13.8\,\mathrm{Gyr}$, matching `2208.01683`); sensitivity variants test `dl14` ($14 N/\ln N \cdot r/v$, `2208.01683` Eq. 30), `dl_eq31` (omitting $\ln N$), `spitzer_linear` $\max(0,1-t_0/t_{\rm ev})$, `exp` $e^{-t_0/t_{\rm ev}}$, and `core_collapse` $\Theta(0.11 t_{\rm ev}-t_0)$.
   - **Algebra note on `arXiv:2208.01683` Eq. (31):** Substituting Eq. (28) into Eq. (30) yields $N_{\rm crit}\simeq 1.17\times 10^6\,\xi_0^2(C/200)^{1/2}$ (with $\ln N\simeq 13.9$, or $7.9\times 10^5$ for $136\,t_{\rm rh}$); Eq. (31)'s quoted $7.9\times 10^4\,\xi_0^2$ omits the $\ln N$ factor (and Eq. 30's prefactor $10^{11}\,\mathrm{yr}$ is $\approx 2.1\times$ smaller than $14\,\mathrm{pc}/(\mathrm{km\,s^{-1}})/\sqrt{G}$). Our fiducial `bt136` uses the exact Coulomb logarithm.
2. **Galactic tidal truncation:** At Galactocentric radius $r$ along the LMC sightline ($(\ell,b)=(280.5^\circ,-32.9^\circ)$, $D_S=49.5\,\mathrm{kpc}$) in the MW NFW halo of `2607.09918` Eq. (3) ($M_{200}=7.8\times 10^{11}\,M_\odot$, $c_{200}=10.8$), the self-consistent Jacobi fixed point $M_{\rm surv}/M_{\rm cl} = F_{\rm prof}(r_t(M_{\rm surv}))$ with $r_t = r[M_{\rm surv}/((3-d\ln M/d\ln r)M_{\rm MW}(<r))]^{1/3}$ is solved for Dehnen $\gamma=3/2$ ($a = (2^{2/3}-1)R_{\rm cl}\simeq 0.5874\,R_{\rm cl}$), plus Plummer and uniform-sphere sensitivities, baryonic MW bulge+disk, and eccentric pericenter $r_p = 0.5 r$.
3. **Disk shocking:** Spitzer (1987) / Gnedin & Ostriker (1997) impulsive heating with adiabatic suppression $A(x)=(1+x^2)^{-3/2}$, $x=(v_c/R_{\rm cl})(300\,\mathrm{pc}/v_z)$, using $\Sigma_d(r)=50\,e^{-(r-8.2\,\mathrm{kpc})/2.5\,\mathrm{kpc}}\,M_\odot\,\mathrm{pc}^{-2}$.
4. **Cluster–cluster collisional disruption (`arXiv:2607.09918`):** Universal dimensionless mass-loss function $\tilde f(\tilde v, \tilde b) = \tilde f_v(\tilde v) g(\tilde b)$ with $g(\tilde b) = [1+(\tilde b/7.4)^{2.2}]^{-1}$ (Eq. 21) and the 14 exact N-body head-on knots $\tilde f_v(\tilde v)$ extracted from `2607.09918v1/mass_loss_fv.svg` (anchored at $(0,0)$ and $(908/48.5, 0)$; $g\to 1$ for $\tilde v < \tilde v_b = 0.32$). By Newtonian scale invariance, this holds for any $(M_{\rm cl}, R_{\rm cl})$ sharing the Dehnen $\gamma=3/2$ profile shape; the cluster number density scales as $n_{\rm cl} = f_{\rm PBH} f_{\rm cl} \rho_{\rm DM}/M_{\rm cl}$, solved self-consistently by 18-step bisection on $f_{\rm PBH}$.
   - **Domain-of-calibration note:** `2607.09918` calibrated $r_{\log}=4.3 r_h$ and simulated $10^6$–$10^7\,M_\odot$ Carr-radius clusters at $f_{\rm PBH}=1$ (omitting CDM dresses for $f_{\rm PBH}<1$, baryonic dynamical friction, and $b>4.3 r_h$). Fiducial uses $z=0$ smooth-NFW analytic survival at $b_{\max}=4.3 R_{\rm cl}$ (strict upper bound on survival/weakening); sensitivity checks $b\to\infty$ ($\tilde b^{-2.2}$ and impulsive $\tilde b^{-4}$ cutoff), $M_{200}=1.3\times 10^{12}\,M_\odot$, and a two-epoch assembly-calibrated boost (`asm_boost=0.213`, `asm_v_factor=0.25`, yielding $f_{\rm sm,LMC}=0.524, 0.966$ at $10^6,10^7\,M_\odot$).
5. **Line-of-sight weighting:** Fiducial optical-depth kernel $w(s) \propto \rho_{\rm DM}(R(s))\,s(D_S-s)/D_S$ along LMC ($32$ midpoint nodes); density-only weight $\rho_{\rm DM}$ is used for Benchmark 1.

### 3.2 Lensing Regime Switch, Multi-Survey Constraints & Cosmological Bounds
- **Einstein radii & sightline integration (`sightline_resolved.py`):** $R_E(M_{\rm cl}, x) = R_E(M_{\rm cl}, 0.5)\,2\sqrt{x(1-x)}$ with midpoint values $R_E^{\rm LMC}(0.5) = 4.867\times 10^{-5}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$ ($D_S=49.59\,\mathrm{kpc}$), $R_E^{\rm M31}(0.5) = 1.920\times 10^{-4}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$ ($D_S=770\,\mathrm{kpc}$), $R_E^{\rm cosmo}(0.5) = 9.783\times 10^{-3}\,\mathrm{pc}\,\sqrt{M_{\rm cl}/M_\odot}$ ($D_S=2\,\mathrm{Gpc}$). Our authoritative solver integrates $f_{\rm comp}^{\rm survey} = \sum_k w_k\Theta(R_E(x_k)-R_{\rm cl})$ across every MW+LMC/SMC/M31 and cosmological ($x\in(0,1)$) sightline node and evaluates masked wide $N_{\rm eff,W}$ on the exact complementary nodes $R_{\rm cl}\ge R_E(x_k)$ (event-rate vs $\tau$ weights match to 2 decimal places across all 7 tested masses).
- **Compact & wide lensing rules:** Nodes with $R_{\rm cl} < R_E^{\rm survey}(x_k)$ lens as single point objects of mass $M_{\rm cl}S_{\rm tot}$ against OGLE-HC, OGLE-20yr `relC`, EROS-2, HSC, SNe (`1712.02240`, plateau $f\le 0.417$), and VLBI (`astro-ph/0101328`, $f\le 0.0379$ for $[10^6,10^8]\,M_\odot$). Nodes with $R_{\rm cl}\ge R_E^{\rm survey}(x_k)$ use super-Poissonian count statistics (Petač et al. 2022 Eq. 10; Morales-Zapien et al. 2026 Eqs. S22–S25) over contiguous sky patches (OGLE-HC: $7.0+5.6\,\mathrm{deg}^2$; OGLE-20yr: $105\,\mathrm{deg}^2$; EROS-2: $88\,\mathrm{deg}^2$; HSC: $1.77\,\mathrm{deg}^2$). Smooth and clustered rates combine via Carr et al. (2017): $f_{\rm PBH}[f_{\rm sm}/f_{\rm sm}^{\max} + f_{\rm cl}S_{\rm tot}(f_{\rm comp}/f_C + N_{\rm eff,W}/(N_{\rm exp}f_{\rm sm}^{\max}))]\le 1$.
- **Ly-$\alpha$ forest shot noise:** $f_{\rm PBH}[(1-f_{\rm cl})M_{\rm PBH}+f_{\rm cl}M_{\rm cl}] \le (fM_{\rm cl})_{\max}$, fiducial $860\,M_\odot$ (`2508.04767` / `2610.30510`, valid for $f\gtrsim 10^{-3}$).
- **Non-relativistic & GW-capture checks (exact Peters 1964 / Mouri & Taniguchi 2002 Eq. 5, `24*sqrt(2)` denom):** All 14 sightline-resolved headline optima (`A_fid_step`, `A_evap_linear`, `sightline_resolved.json`) remain non-relativistic ($v_c/c\in[2.0\times 10^{-5}, 8.86\times 10^{-3}]$) and safe against 2-body GW capture ($t_{\rm gw}/t_0\in[1.38\times 10^2, 5.92\times 10^6]$). *(Note: our previous midpoint `branch_b_and_checks.py` used `6*sqrt(2)` — $1.486\times$ conservative — now fixed to `24*sqrt(2)`, alongside $\rho_{m,0}=3.913\times 10^{-8}\,M_\odot\,\mathrm{pc}^{-3}$ and `GEV_CM3_TO_MSUN_PC3=0.0263391`.)*

### 3.3 Branch B: Single-Field Local NG Inflation & COBE/FIRAS $\mu, y$ Distortions
Uses $W_\mu(k), W_y(k)$ and $\mu_{\max}=4.7\times 10^{-5}$, $y_{\max}=1.5\times 10^{-5}$ from Crescimbeni et al. (2025, `arXiv:2502.01617` Eqs. 53–54) and exact 2D Gaussian compaction-function threshold statistics (Eqs. 16–22, 46–47):
1. **`B_broad_pert` (`solve_pc004941.py`):** Broad flat curvature spectrum with quadratic local NG $\zeta = \zeta_g + \frac{3}{5} f_{\rm NL}\zeta_g^2$, $(3/5) f_{\rm NL}\sigma_r \le 1$, and exact volume-averaged correlation $\bar\xi_{\rm PBH}(R)$ (Eq. 37; minor `z<1e-2` Taylor branch fixed to `-4/3 + z^2/5 - z^4/105`, zero impact since $z_2=1.0$). Maximum cluster mass is $0.073$–$0.149\,M_\odot$ for $M_{\rm PBH}\le 10^{-2}\,M_\odot \implies W_{\max}=1.00$ everywhere.
2. **`B_twoscale_linear_FIRAS` (`branch_b_and_checks.py` / `sightline_resolved.py`):** Two-scale spectrum (`2103.16369` Eqs. 5–8) in linear validity domain $\xi_0 = \min(1, 4\nu_s^4 f_{\rm NL}^2 A_l)$ with paired $(M_{\rm cl}, r_{\rm vir})$ $\implies W_{\max}=1.00$ everywhere.
3. **`B_nonpert_tail` (`sightline_resolved.py` / `branch_b_and_checks.py`):** Non-perturbative rare-patch peak-background-split ceiling ($p=\frac{1}{2}\mathrm{erfc}(\nu_l/\sqrt{2})$, $1+\delta\le 1/p$), pairing $M_{\rm cl}=M_{\rm bg}(k_{\min})(1+\delta)$ with exact collapse radius $r_b(M_{\rm cl},\delta)$ (RD `2208.01683` Eq. 28 for $f\delta>1$; MD spherical collapse for $f\delta\le 1$). At $M_{\rm PBH}=2\times 10^{-6}\,M_\odot$ under COBE/FIRAS ($\mu\le 4.7\times 10^{-5}$), the **midpoint** optimum sits at $k_{\min}=918\,\mathrm{Mpc}^{-1}$ ($A_l=2.31\times 10^{-5}$, $\nu_l=2.25$, $f_{\rm NL}=52.7$, $\xi=80.8$, $W_{\rm mid}=201.43$; note $0.6 f_{\rm NL}\zeta_{g,c}\simeq 3.74$ makes the *short-mode* collapse itself non-perturbative, though even at $\nu_{s,\rm NG}=3.74$ the enhancement factor $92.0$ exceeds $1/p(2.25)=81.8$, so global conservation still saturates!). Under **exact sightline resolution**, `B_nonpert_FIRAS_4p7e5` drops to **`62.01`** (**`10.87`** under continuous `evap_linear`!). Imposing $|f_{\rm NL}|\le 1$ or PIXIE ($\mu\le 3\times 10^{-8}$) caps $W_{\max}(2\times 10^{-6})$ at **`<=2.68`**; Voyage2050 ($\mu\le 1.9\times 10^{-9}$) caps it at **`<=1.22`**.

---

## 4. Benchmarks (All Passed)

From [benchmarks.json](file://benchmarks.json):

| Benchmark | Quantity | Computed | Published | Match |
|---|---|---:|---:|---|
| **B1 (`2607.09918`)** | $\Gamma(r_\odot)$, $10^6\,M_\odot$ [Myr$^{-1}$] | $2.889\times 10^{-3}$ | $2.9\times 10^{-3}$ | $-0.4\%$ |
| | $\Gamma(r_\odot)$, $10^7\,M_\odot$ [Myr$^{-1}$] | $1.221\times 10^{-2}$ | $1.2\times 10^{-2}$ | $+1.8\%$ |
| | $\bar\Gamma$ ($10^6, 10^7\,M_\odot$) [Myr$^{-1}$] | $4.84\times 10^{-4},\;1.96\times 10^{-3}$ | $4.8\times 10^{-4},\;1.9\times 10^{-3}$ | $+0.9\%,\,+3.3\%$ |
| | $S_{\rm an}(r_\odot)$ ($10^6, 10^7\,M_\odot$) | $0.590,\;0.014$ | $0.63,\;0.02$ | close (sim knots) |
| | $S_{\rm nbody}(r_\odot)$ ($10^6, 10^7\,M_\odot$) | $0.503,\;0.036$ | $0.50,\;0.04$ | SVG verified |
| | LMC $\langle f_{\rm sm}\rangle_{\rm LOS}$ ($10^6, 10^7$) | $0.4863,\;0.9174$ | $0.486,\;0.917$ | $<0.1\%$ |
| | SMC $\langle f_{\rm sm}\rangle_{\rm LOS}$ ($10^6, 10^7$) | $0.4890,\;0.9261$ | $0.489,\;0.926$ | $<0.1\%$ |
| **B2 (`2208.01683`)** | $f_{\rm PBH}\in\{0.1,1\}$, $M\in\{1,10,30\}\,M_\odot$ | all 6 excluded | all 6 excluded | max gap $0.008$ |
| | Full solver RD+Murgia ($1, 30\,M_\odot$) | $W_{\max}=1.00,\;1.00$ | excluded | exact |
| **B3 (`2610.30510`)** | OGLE-HC bench $W_{\rm pub}$ ($2\times 10^{-6}$, $30\,\mathrm{pc}$) | $3.81$ ($f_{\rm cl}/f_{\rm sm}=3.21$) | $3.44$ ($2.89$) | $+10.8\%$ (no LF table) |
| | OGLE-HC stress $W_{\rm pub}$ ($2\times 10^{-6}$, $30\,\mathrm{pc}$) | $6.56$ ($f_{\rm cl}/f_{\rm sm}=2.74$) | $6.03$ ($2.52$) | $+8.7\%$ |
| | $R_{\rm cl}=0.2\,\mathrm{pc}$ vs $30\,\mathrm{pc}$ shift | $+3.3\%$ | $+3.4\%$ | $-0.1\,\mathrm{pp}$ |
| | $R_{\rm cl}=200\,\mathrm{pc}$ vs $30\,\mathrm{pc}$ shift | $-19.6\%$ | $-12.5\%$ | qualitative match |
| | OGLE-20yr ($5\times 10^{-3}\,M_\odot$) weakening | $+16.7\%$ | $\le 16.4\%$ | $+0.3\,\mathrm{pp}$ |
| **B4 (Smooth limit)** | $W(R_{\rm cl}=10^5\,\mathrm{pc})$, $S_{\rm coll}(f_{\rm cl}=0)$ | $1.0000,\;1.0000$ | $1,\;1$ | exact |
| **B5 (`2502.01617`)** | Table 1 bias $b_1$ (`Q_S1, Q_S2, Q_L1, Q_L2`) | $17.3,\;86.7,\;14.8,\;65.3$ | $18,\;80,\;15,\;63$ | $-3.9\%$ to $+8.4\%$ |

---

## 5. Grid Convergence & Sensitivity Summary

### Grid Convergence
**Sightline-resolved (`sightline_resolved.json`, `dlogM, dlogR` = `(0.20,0.30) -> (0.10,0.15) -> (0.05,0.075)` with exact sightline-transition & evaporation ridges):**
- $M_{\rm PBH}=10^{-10}\,M_\odot$: $W = [15.748,\;15.748,\;15.748]$ (finest diff **$0.000\%$**)
- $M_{\rm PBH}=10^{-9}\,M_\odot$: $W = [49.365,\;49.365,\;49.365]$ (finest diff **$0.000\%$**)
- $M_{\rm PBH}=2\times 10^{-6}\,M_\odot$: $W = [97.462,\;97.462,\;97.502]$ (finest diff **$0.041\%$**)
- $M_{\rm PBH}=10^{-4}\,M_\odot$: $W = [8.905,\;8.905,\;8.905]$ (finest diff **$0.000\%$**)

**Midpoint baseline (`results_summary.json`, `(0.40,0.60) -> (0.20,0.30) -> (0.10,0.15) -> (0.05,0.075)`):**
- $10^{-9}$: `[78.319, 78.319, 78.322, 78.322]` (`0.000%`); $2\times 10^{-6}$: `[209.016]*4` (`0.000%`); $10^{-4}$: `[19.970, 19.970, 19.970, 19.969]` (`0.002%`); $10^{-2}$: `[1.143, 1.143, 1.143, 1.146]` (`0.276%`); $1.0$: `[1.030]*4` (`0.000%`).

### Key Sensitivity Bands — Midpoint Baseline ([sensitivity_table.csv](file://sensitivity_table.csv); sightline-resolved equivalents for evaporation, Ly-$\alpha$, external astro, and `wide_ALL` are in Table 2)

| Parameter Varied | $W(10^{-10})$ | $W(10^{-8})$ | $W(2\times 10^{-6})$ | $W(10^{-4})$ | $W(5\times 10^{-3})$ | $W(1)$ |
|---|---:|---:|---:|---:|---:|---:|
| **Midpoint fiducial (`A_fiducial`, superseded)** | 24.06 | 27.31 | **209.02** | 19.97 | 1.25 | 1.03 |
| Ly-$\alpha$: $60\,M_\odot$ (`1903.10509`) | 24.06 | 10.00 | **39.05** | 2.00 | 1.01 | 1.00 |
| Ly-$\alpha$: $300\,M_\odot$ | 24.06 | 18.07 | 132.72 | 7.43 | 1.07 | 1.01 |
| Ly-$\alpha$: $2000\,M_\odot$ | 24.06 | 40.07 | 306.63 | 45.04 | 1.27 | 1.07 |
| Collisions: `off` / `b->inf (b^-4)` / `assembly` / $M_{200}=1.3\times 10^{12}$ | 24.06 | 27.31 | 209.02 | 19.96–19.97 | 1.25 | 1.03 |
| Tides: `off` / Plummer / Uniform / $r_p=0.5r$ / baryons | 24.06 | 27.31 | 209.02 | 19.96–20.00 | 1.25 | 1.03 |
| Evap: `dl14` / `dl_eq31` (no $\ln N$) | 24.06 / 28.04 | 27.31 | 209.02 | 14.55 / 131.38 | 1.15 / 3.01 | 1.03 |
| Evap: `spitzer_linear` / `exp` / `core_collapse` | 24.34 / 24.33 / 23.98 | 27.31 | **34.80 / 34.80 / 88.43** | 5.05 / 5.14 / 3.33 | 1.15 | 1.02–1.03 |
| Compact cutoff `re_factor`: $0.5$ / $2.0$ / $3.0$ / $5.0$ | 23.97–28.04 | 27.31 | 209.02 | 8.80 / 46.90 / 72.98 / 131.38 | 1.15 / 1.25 / 1.98 / 3.01 | 1.03 |
| OGLE-20yr `strict` | 24.06 | 27.23 | 208.39 | 19.97 | 1.39 | 1.19 |
| No SNe / No VLBI | **56.89** | 27.31 | 209.02 | 19.97 | 1.25 | 1.03 |
| External astro (Eri II UFD + Wide Binaries) | 24.06 | **6.30** | **14.88** | **2.28** | 1.25 | 1.02 |
| `wide_only` ($R_{\rm cl}\ge R_E^{\rm LMC}$), Ly-$\alpha$ $60\,M_\odot$ | 24.06 | 1.63 | 1.85 | 1.55 | 1.01 | 1.00 |
| `wide_only` ($R_{\rm cl}\ge R_E^{\rm LMC}$), assembly boost | 24.06 | 1.95 | 3.47 | 2.75 | 1.15 | 1.03 |

*(Warning: the 4 rows `B_np_firas_9e5`, `B_np_pixie_3e8`, `B_np_pert_0p3`, `B_np_pert_3p0` in `sensitivity_table.csv` and `results_summary.json["sensitivity"]`/`["branch_b_max_Mcl_diagnostics"]` reflect the superseded unpaired Branch B parameterization — showing `209.02` at $2\times 10^{-6}$ even for PIXIE! Authoritative paired Branch B values are in `branch_b_exact.csv` and `sightline_resolved.csv`.)*

*(Collisional disruption, tides, and disk shocking shift compact-cluster Branch A optima by $<0.1\%$ because $R_{\rm cl}\sim 10^{-6}\text{--}10^{-2}\,\mathrm{pc}$ shrinks cross-sections by $\sim 10^8\times$ and tidal ratios by $\sim 10^4\times$ relative to Carr-radius clusters. They govern wide clusters with $R_{\rm cl}\gtrsim 10\,\mathrm{pc}$.)*

---

## 6. Key Limitations, Weakest Steps & Still-Open Items

1. **Collective CMB Bondi accretion ($R_{\rm Bondi}\gg R_{\rm cl}$):** At $z\sim 600$ ($c_s\simeq 4.4\,\mathrm{km\,s^{-1}}$), all sightline-resolved planetary-mass compact optima sit deep inside their collective Bondi radius $R_{\rm Bondi}=GM_{\rm cl}/c_s^2$: $R_{\rm Bondi}/R_{\rm cl} = 3.64\times 10^5$ (`1e-10`), $6.47\times 10^4$ (`1e-9`), $1.63\times 10^4$ (`1e-8`), $1.49\times 10^3$ (`2e-6`), $1.85\times 10^3$ (`1e-4`), $520$ (`5e-3`) for `A_fid_step` (and $1.63\times 10^4$, $4.09\times 10^3$, $1.45\times 10^3$, $2.53\times 10^3$, $2.98\times 10^3$, $37.4$ for `A_evap_linear`; $R_{\rm Bondi}=0.726\text{--}33.4\,\mathrm{pc}$). Single IMBHs of $3\times 10^3\text{--}1.5\times 10^5\,M_\odot$ face Planck CMB bounds $f_{\rm PBH}\ll 10^{-3}$; collective gas infall onto $N\sim 10^8\text{--}10^{13}$ light PBHs inside $R_{\rm cl}\ll R_{\rm Bondi}$ has not been simulated and could strongly close the compact window.
2. **Evaporation prescription dominates the Branch A planetary-mass peak:** Continuous evaporation (`spitzer_linear`/`exp`) cuts sightline-resolved $W_{\max}(2\times 10^{-6}\,M_\odot)$ from `97.46` to `11.73`/`11.83` (and $10^{-7}$ from `126.56` to `27.52`; core collapse gives `23.00`/`97.14`), while leaving $10^{-10}\text{--}10^{-8}\,M_\odot$ unchanged (`15.75, 49.37, 27.36`). Full Fokker-Planck / direct $N$-body evolution of ultra-compact planetary-PBH clusters is still open.
3. **Sharp local transition at $R_{\rm cl}=R_E(x)$ & extended-lens lensing:** Although `sightline_resolved.py` eliminates the midpoint-$x=0.5$ artifact, actual extended-lens microlensing near $R_{\rm cl}\sim (0.3\text{--}5)R_E(x)$ (`2007.12697`) and ray-tracing light-curve classification (`2603.23412`) require survey-specific pipeline injections across general $(M_{\rm cl}, R_{\rm cl}, \text{profile})$.
4. **Collisional-disruption extrapolation & CDM dresses:** `2607.09918` omitted $b>4.3 r_h$, baryonic dynamical friction, and ordinary-CDM dresses for $f_{\rm PBH}<1$.
5. **Branch B non-perturbative rare-patch ceiling:** Uses a heuristic peak-background-split modulation bound (with non-perturbative short-mode $f_{\rm NL}\simeq 52.7$ when unconstrained by Planck isocurvature) rather than full stochastic-inflation / excursion-set cluster mass functions for exponential-tail non-Gaussianities at $k\ge 10^3\text{--}10^5\,\mathrm{Mpc}^{-1}$.
6. **Separate threshold combination & monochromatic PBHs:** Following `2610.30510`, microlensing, SNe, VLBI, and Ly-$\alpha$ limits use separate thresholds + Carr et al. (2017) additive lensing rates rather than a joint multi-survey posterior; extended PBH/cluster mass functions remain open. Quasar microlensing (`2409.04534`) constrains $M_{\rm cl}\sim 10^4\text{--}10^5\,M_\odot$, $\sigma\lesssim 15\,\mathrm{pc}$ to $f\le 0.03\text{--}0.18$.
7. **OGLE-20yr wide-cluster approximation:** Uses the zero-event `N_eff` ratio calibrated to `OGLE.txt` `relC` rather than the full 13-event partition likelihood of `2610.30510` (reproduces `2610.30510`'s $16.4\%$ peak within $0.3\,\mathrm{pp}$).

---

## 7. Exact Reproduction Commands

```bash
# 1. Authoritative sightline-resolved solver (Branch A + rate/tau + convergence + Branch B + GW/Bondi)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-004941/sightline_resolved.py

# 2. Benchmarks, midpoint baseline/sensitivity, and B_broad_pert
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004941/solve_pc004941.py

# 3. Midpoint exact-paired Branch B, finite-lens-size re_factor, strict wide-all-surveys, GW-capture
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-004941/branch_b_and_checks.py
```

*(Single CPU core, `<500 MB` RAM. Provenance note: `sightline_resolved.{json,csv}` consolidate clean Secs 1–4 output from `task-278_secs1to4.log`, headline optimum details + exact `B_twoscale_linear_FIRAS`/`B_nonpert_FIRAS_4p7e5`/`B_nonpert_FIRAS_evap_lin` from `task-311_partial.log` (killed in slow `fNL<=1` wide-mask loop ahead of the 21:55 EST deadline; `B_fNL1`/`B_PIXIE`/`B_Voy` entries are strict upper bounds $\min(W_{\rm mid}^{\rm exact}, W_{\rm FIRAS}^{\rm SR})$), and exact `24*sqrt(2)` GW-capture + $z=600$ Bondi diagnostics. `branch_b_exact.csv` matches the current patched `branch_b_and_checks.py` `42/42` verbatim per `#73`.)*
